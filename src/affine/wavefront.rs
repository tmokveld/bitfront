//! Score-ordered sparse rows. Each row stores only its active diagonal range.
//! Singletrack retains all M rows. In rolling storage, readers advance in score
//! order, so the prefix before the oldest reader can be reclaimed together.

use super::Error;

#[derive(Clone, Copy)]
pub(super) struct Band {
    pub lo: i32,
    pub hi: i32,
}

impl Band {
    pub const EMPTY: Self = Self { lo: i32::MAX, hi: i32::MIN };
    pub const ALL: Self = Self { lo: i32::MIN, hi: i32::MAX };

    pub fn union(self, other: Self) -> Self {
        Self { lo: self.lo.min(other.lo), hi: self.hi.max(other.hi) }
    }

    pub fn intersect(self, other: Self) -> Self {
        Self { lo: self.lo.max(other.lo), hi: self.hi.min(other.hi) }
    }

    pub fn contains(self, k: i32) -> bool {
        self.lo <= k && k <= self.hi
    }
}

#[derive(Clone, Copy)]
pub(super) struct Level {
    pub score: usize,
    pub band: Band,
    base: usize,
}

impl Level {
    pub const EMPTY: Self = Self { score: 0, band: Band::EMPTY, base: 0 };

    fn end(self) -> usize {
        if self.band.lo > self.band.hi {
            return self.base;
        }
        self.base + (self.band.hi - self.band.lo + 1) as usize
    }

    pub fn view<T>(self, cells: &[T]) -> Row<'_, T> {
        Row { lo: self.band.lo, cells: &cells[self.base..self.end()] }
    }

    #[inline]
    pub fn window<T>(self, cells: &[T], lo: i32, width: usize) -> &[T] {
        let start = self.base + (lo - self.band.lo) as usize;
        debug_assert!(start + width <= self.end());
        &cells[start..start + width]
    }
}

#[derive(Clone, Copy)]
pub(super) struct Row<'a, T> {
    lo: i32,
    cells: &'a [T],
}

impl<T: Copy> Row<'_, T> {
    #[inline]
    pub fn get(self, k: i32, missing: T) -> T {
        // Negative indices (including lookups on an empty row) miss the slice.
        self.cells.get(k.wrapping_sub(self.lo) as usize).copied().unwrap_or(missing)
    }
}

#[derive(Default)]
pub(super) struct Rows<T> {
    levels: Vec<Level>,
    cells: Vec<T>,
}

impl<T: Copy + Eq> Rows<T> {
    // Levels, not the length of cells, define the live history. Old
    // offsets can remain allocated across searches, even of another shape.
    pub fn clear(&mut self) {
        self.levels.clear();
    }

    // A completed price table may replace the match history. Keep the
    // original rows intact on reservation failure so their search can resume.
    pub fn table(&mut self, len: usize, zero: T) -> Result<&mut [T], Error> {
        if len > self.cells.len() {
            self.cells.try_reserve_exact(len - self.cells.len())?;
            self.cells.resize(len, zero);
        }
        self.clear();
        Ok(&mut self.cells[..len])
    }

    pub fn prices(&self) -> &[T] {
        debug_assert!(self.levels.is_empty());
        &self.cells
    }

    pub fn len(&self) -> usize {
        self.levels.len()
    }

    pub fn level(&self, index: usize) -> Option<Level> {
        self.levels.get(index).copied()
    }

    pub fn view(&self, level: Level) -> Row<'_, T> {
        level.view(&self.cells)
    }

    pub fn at(&self, score: usize) -> Row<'_, T> {
        // Dense traceback stores every score, including unreachable levels.
        if let Some(&level) = self.levels.get(score).filter(|l| l.score == score) {
            return self.view(level);
        }
        let level = self.levels.binary_search_by_key(&score, |l| l.score)
            .map(|i| self.levels[i]).unwrap_or(Level::EMPTY);
        self.view(level)
    }

    /// Return disjoint predecessors and a destination that may contain old
    /// offsets. Overwrite every cell (including holes and guards) before the
    /// next row reads it. An early hit ends the search before any such read.
    /// Never reserve according to a numeric penalty or a caller's cutoff.
    pub fn begin(&mut self, score: usize, band: Band, missing: T) -> Result<(&[T], &mut [T]), Error> {
        self.begin_capped(score, band, missing, usize::MAX)
    }

    pub fn begin_capped(
        &mut self, score: usize, band: Band, missing: T, max_cells: usize,
    ) -> Result<(&[T], &mut [T]), Error> {
        debug_assert!(band.lo <= band.hi);
        let base = self.levels.last().map_or(0, |l| l.end());
        let level = Level { score, band, base };
        let end = level.end();
        debug_assert!(end <= max_cells);
        if end > self.cells.len() {
            if end > self.cells.capacity() && max_cells != usize::MAX {
                // Double from this history's first row, not the previous
                // search's (possibly clipped) capacity. Otherwise a smaller
                // first allocation can inflate the next search's high-water
                // mark. Bounded histories never exceed TRACE_CELLS.
                let root = self.levels.first().map_or(end, |l| l.end());
                let capacity = root * end.div_ceil(root).next_power_of_two();
                self.cells.try_reserve_exact(capacity.min(max_cells) - self.cells.len())?;
            } else {
                self.cells.try_reserve(end - self.cells.len())?;
            }
            self.cells.resize(end, missing);
        }
        self.levels.try_reserve(1)?;
        self.levels.push(level);
        let (old, dest) = self.cells[..end].split_at_mut(base);
        Ok((old, dest))
    }

    /// Unreachable edge cells must not seed subsequent wavefronts. A completely
    /// empty level produces no events, even if its score was affordable.
    pub fn seal(&mut self, missing: T) -> Level {
        let level = self.levels.last_mut().unwrap();
        let row = &self.cells[level.base..level.end()];
        let Some(first) = row.iter().position(|&v| v != missing) else {
            self.levels.pop();
            return Level::EMPTY;
        };
        let last = row.iter().rposition(|&v| v != missing).unwrap();
        level.base += first;
        level.band.hi = level.band.lo + last as i32;
        level.band.lo += first as i32;
        *level
    }

    /// Compact only when the discarded rows pay for moving the live tail.
    /// Return the number of row indices to subtract from each reader.
    pub fn retire(&mut self, expired: usize) -> usize {
        if expired == 0 || expired < self.levels.len() - expired {
            return 0;
        }
        if let Some(first) = self.levels.get(expired) {
            let start = first.base;
            let end = self.levels.last().unwrap().end();
            if start < end - start {
                return 0;
            }
            self.cells.copy_within(start..end, 0);
            for level in &mut self.levels[expired..] {
                level.base -= start;
            }
        }
        self.levels.drain(..expired);
        expired
    }
}
