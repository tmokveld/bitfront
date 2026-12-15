//! A worker emits coordinates only. The caller owns traceback, output and record selection.
use super::{
    Error, Overhang, PreparedText, Query,
    dna::{self, Panel, SeedPolicy, Target},
    hits::{self, CHUNK, Minima, Mode},
};
use crate::endpoints::AnchorLayout;
use rayon::prelude::*;
use std::ops::ControlFlow::{self, Break, Continue};

// Each concurrent long record also fans out into text windows. Keep only
// a handful of outer searches live, sharing a budget of 64 buffered windows.
const LONG_RECORDS: usize = 4;
const WINDOW_BUDGET: usize = 64;

// Forward and reverse are adjacent lanes. Sorting by lane restores the original
// order even for non-consecutive patterns of the same width and palindromes.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct Hit {
    pub lane: usize,
    pub end: usize,
    pub score: usize,
}

struct Group {
    panel: Panel,
    lanes: Vec<usize>,
}

pub(super) struct Panels {
    groups: Vec<Group>,
    singles: Vec<usize>,
    pub(super) classify: bool,
}

pub(super) struct Plan<'a> {
    pub queries: &'a [Query<'a>],
    pub panels: &'a Panels,
    pub k: usize,
    pub overhang: Option<Overhang>,
    // None means filtering only, with neither histogram nor per-hit output.
    pub mode: Option<Mode>,
    pub max_n: Option<f32>,
}

// Fall back to the streaming search *before* writing anything if delaying
// output would require unbounded storage for a repetitive record.
#[derive(Default)]
pub struct Report {
    hits: Vec<Hit>,
    found: bool,
    full: bool,
}

impl Report {
    pub(super) fn buffered_len(&self) -> usize {
        // A capped report is discarded and streamed again at delivery.
        if self.full { 0 } else { self.hits.len() }
    }

    fn store(&mut self, hit: Hit, limit: usize) -> ControlFlow<()> {
        if self.hits.len() >= limit {
            self.full = true;
            return Break(());
        }
        self.hits.push(hit);
        Continue(())
    }
}

/// Reusable scratch space for [`super::Searcher::visit_batch`]. Independent
/// of the patterns and settings; you can reuse it with another searcher.
/// Buffers retain capacity across batches. Drop them to release that storage.
#[derive(Default)]
pub struct Buffers {
    reports: Vec<Report>,
    serial: Scratch,
    workers: Vec<Scratch>,
    waves: Vec<Vec<Hit>>,
}

#[derive(Default)]
struct Scratch {
    minima: Vec<Minima>,
    touched: Vec<usize>,
    best: Vec<Option<Hit>>,
}

impl Scratch {
    fn select(&mut self, hit: Hit, mode: Mode) -> Option<Hit> {
        match mode {
            Mode::All | Mode::Alignments => Some(hit),
            Mode::Minima => {
                let state = &mut self.minima[hit.lane];
                if state.is_empty() {
                    self.touched.push(hit.lane);
                }
                state.push(hit.end, hit.end, hit.score).map(|(end, score)| Hit {
                    lane: hit.lane,
                    end,
                    score,
                })
            }
            Mode::Best => {
                let winner = &mut self.best[hit.lane / 2];
                if winner.is_none_or(|old| (hit.score, hit.lane, hit.end) < (old.score, old.lane, old.end)) {
                    *winner = Some(hit);
                }
                None
            }
        }
    }
}

#[derive(Default)]
struct Width {
    literal: Vec<usize>,
    dense: Vec<usize>,
    anchors: Vec<usize>,
}

impl Width {
    fn split(mut self, n: usize, k: usize, queries: &[Query<'_>]) -> [(SeedPolicy, Vec<usize>); 3] {
        let lanes = self.anchors.iter().map(|&i| 1 + usize::from(queries[i].reverse.is_some())).sum();
        let layout = AnchorLayout::new(n, k, lanes);
        // Uneven partitions can put different bases in the two orientations'
        // seeds. Keep a pattern together if either strand exceeds the cap.
        self.anchors.retain(|&i| {
            let q = &queries[i];
            let fits = layout.accepts(&q.bytes, &dna::MASK)
                && q.reverse.as_deref().is_none_or(|rc| layout.accepts(rc, &dna::MASK));
            if !fits { self.dense.push(i); }
            fits
        });
        [
            (SeedPolicy::Literal, self.literal),
            (SeedPolicy::Dense, self.dense),
            (SeedPolicy::Anchors(layout), self.anchors),
        ]
    }
}

impl Panels {
    pub fn new(queries: &[Query<'_>], k: usize, iupac: bool, overhang: Option<Overhang>) -> Self {
        let mut classify = false;
        let mut singles = Vec::new();
        let mut widths = std::collections::BTreeMap::<_, Width>::new();
        for (i, q) in queries.iter().enumerate() {
            let n = q.bytes.len();
            if n > 64 {
                singles.push(i);
                continue;
            }
            let fixed = if iupac { q.bytes.iter().filter(|&&b| dna::base(b)).count() } else { n };
            let literal = fixed == n;
            // Aim for at least three fixed bases per piece on average
            // (1/64 random background frequency), then check the actual seeds.
            let anchors = !literal && n / (k + 1) >= 5 && fixed >= 3 * (k + 1);
            classify |= iupac && literal;
            if overhang.is_none() && queries.len() == 1 && (!anchors || k == 0) {
                singles.push(i);
                continue;
            }
            let width = widths.entry(n).or_default();
            if literal {
                width.literal.push(i);
            } else if anchors {
                width.anchors.push(i);
            } else {
                width.dense.push(i);
            }
        }
        // Each group embeds a packed profile. Don't reserve one for
        // every distinct length in a collection of individual patterns.
        let min_group = if overhang.is_some() { 1 } else { 2 };
        let mut admitted = Vec::new();
        for (policy, ids) in widths.into_iter().flat_map(|(n, width)| width.split(n, k, queries)) {
            if ids.len() >= min_group || (k > 0 && !ids.is_empty() && matches!(policy, SeedPolicy::Anchors(_))) {
                admitted.push((policy, ids));
            } else {
                singles.extend(ids);
            }
        }
        let mut groups = Vec::with_capacity(admitted.len());
        // Bound concrete alternatives across all widths and both strands.
        let mut remaining = 8 * 1024 * 1024;
        for (policy, ids) in admitted {
            let mut lanes = Vec::with_capacity(ids.len() * 2);
            let mut bytes = Vec::with_capacity(ids.len() * 2);
            for &id in &ids {
                lanes.push(id * 2);
                bytes.push(queries[id].bytes.as_ref());
                if let Some(rc) = queries[id].reverse.as_deref() {
                    lanes.push(id * 2 + 1);
                    bytes.push(rc);
                }
            }
            if let Some(panel) = Panel::new(&bytes, k, iupac, overhang, policy, &mut remaining) {
                classify |= iupac && panel.has_seeds();
                groups.push(Group { panel, lanes });
            } else {
                // Even valid widths can exceed the packed mask capacity.
                // Fall back by pattern, not lane: singles scan both strands.
                singles.extend(ids);
            }
        }
        singles.sort_unstable();
        // Streaming and traceback can also use certificates. In particular
        // a pattern containing U can have a canonical reverse complement.
        if iupac && !classify {
            classify = queries.iter().any(|q| {
                (q.bytes.len() > 64 && dna::canonical(&q.bytes))
                    || q.reverse.as_deref().is_some_and(dna::canonical)
            });
        }
        Self { groups, singles, classify }
    }
}

impl Plan<'_> {
    pub fn target<'t>(&self, record: &'t impl PreparedText) -> Target<'t> {
        Target {
            text: record.bytes(),
            clean: record.canonical_spans(),
            max_n: self.max_n,
        }
    }

    // The same path handles unbatched queries and streaming a dense result.
    fn individual<E: From<Error>>(
        &self,
        ids: impl Iterator<Item = usize>,
        target: &Target<'_>,
        emit: &mut dyn FnMut(Hit) -> Result<(), E>,
    ) -> Result<bool, E> {
        let mut found = false;
        for id in ids {
            let q = &self.queries[id];
            let reverse = q.reverse.as_deref();
            let accept = |strand, end, score| {
                found = true;
                emit(Hit {
                    lane: id * 2 + strand,
                    end,
                    score,
                })
            };
            if let Some(overhang) = self.overhang {
                let mode = self.mode.unwrap_or(Mode::Best);
                hits::clipped(&q.bytes, reverse, target, self.k, overhang, mode, accept)?;
                if self.mode.is_none() && found {
                    return Ok(true);
                }
            } else if let Some(mode) = self.mode {
                hits::visit(&q.bytes, reverse, target, self.k, mode, accept)?;
            } else if hits::contains(&q.bytes, reverse, target, self.k)? {
                return Ok(true);
            }
        }
        Ok(found)
    }

    #[inline]
    pub fn deliver<E: From<Error>>(
        &self,
        target: &Target<'_>,
        report: Option<&Report>,
        mut emit: impl FnMut(Hit) -> Result<(), E>,
    ) -> Result<bool, E> {
        if let Some(r) = report.filter(|r| !r.full) {
            for &hit in &r.hits {
                emit(hit)?;
            }
            return Ok(r.found);
        }
        self.individual(0..self.queries.len(), target, &mut emit)
    }

    pub fn search<'b>(
        &self,
        records: &[impl PreparedText],
        buffers: &'b mut Buffers,
    ) -> Result<&'b [Report], Error> {
        let Buffers {
            reports,
            serial,
            workers,
            waves,
        } = buffers;
        // Single queries on large inputs already stream ordered chunks and do
        // not need a second layer of buffering. Serial input also stays serial.
        if self.panels.groups.is_empty()
            && (records.len() == 1 || records.iter().all(|r| r.bytes().len() > CHUNK))
        {
            return Ok(&[]);
        }
        if reports.len() < records.len() {
            reports.resize_with(records.len(), Report::default);
        }
        let reports = &mut reports[..records.len()];
        let mut start = 0;
        while start < records.len() {
            // Long runs use one record per partition. Keep short runs together
            // even when a caller interleaves chromosomes and ordinary reads.
            let rest = &records[start..];
            let long = rest[0].bytes().len() > CHUNK;
            let max = if long {
                LONG_RECORDS.min(rest.len())
            } else {
                rest.len()
            };
            let len = 1 + rest[1..max]
                .iter()
                .take_while(|r| (r.bytes().len() > CHUNK) == long)
                .count();
            let records = &rest[..len];
            let reports = &mut reports[start..start + len];
            start += len;
            let threads = if long || len >= 16 {
                rayon::current_num_threads()
            } else {
                1
            };
            let text_threads = if long {
                threads.min(WINDOW_BUDGET / (2 * len))
            } else {
                1
            };
            if threads == 1 || len == 1 {
                for (report, record) in reports.iter_mut().zip(records) {
                    self.collect(record, report, serial, waves, text_threads)?;
                }
                continue;
            }
            // Keep one selection scratch per work partition across input batches.
            // A nested text-parallel scan can have large buffers; don't retain
            // a separate high-water mark for those in every short-read slot.
            let size = if long { 1 } else { len.div_ceil(threads * 4).max(8) };
            let count = len.div_ceil(size);
            if workers.len() < count {
                workers.resize_with(count, Scratch::default);
            }
            reports
                .par_chunks_mut(size)
                .zip(records.par_chunks(size))
                .zip(workers.par_iter_mut())
                .try_for_each(|((reports, records), scratch)| {
                    let mut wave = Vec::new();
                    for (report, record) in reports.iter_mut().zip(records) {
                        self.collect(record, report, scratch, &mut wave, text_threads)?;
                    }
                    Ok::<_, Error>(())
                })?;
        }
        Ok(reports)
    }

    fn collect(
        &self,
        record: &impl PreparedText,
        report: &mut Report,
        scratch: &mut Scratch,
        waves: &mut Vec<Vec<Hit>>,
        text_threads: usize,
    ) -> Result<(), Error> {
        report.hits.clear();
        report.found = false;
        report.full = false;
        let target = self.target(record);
        let limit = (target.text.len() / 16).clamp(256, 512 * 1024);
        if !self.panels.groups.is_empty() {
            // Sparse records typically touch zero or one lanes. Retain the
            // backing store and reset only lanes that saw an actual endpoint.
            // Drain before resizing: the previous panel may have had more lanes,
            // even if its scan stopped early and never flushed those minima.
            for lane in scratch.touched.drain(..) {
                scratch.minima[lane] = Minima::default();
            }
            scratch.best.clear();
            match self.mode {
                Some(Mode::Minima) => {
                    scratch.minima.resize(2 * self.queries.len(), Minima::default());
                }
                Some(Mode::Best) => {
                    scratch.best.resize(self.queries.len(), None);
                }
                _ => {}
            }
            let stopped = self.scan(&target, waves, text_threads, |hit| {
                report.found = true;
                let Some(mode) = self.mode else { return Break(()) };
                if let Some(selected) = scratch.select(hit, mode) {
                    report.store(selected, limit)
                } else {
                    Continue(())
                }
            })?;
            if stopped {
                // A capped window or hit buffer requires the ordered stream;
                // a filter with no output details can simply keep its answer.
                report.full = self.mode.is_some();
                return Ok(());
            }
            for &lane in &scratch.touched {
                if let Some((end, score)) = scratch.minima[lane].finish()
                    && report.store(Hit { lane, end, score }, limit).is_break()
                {
                    return Ok(());
                }
            }
            for &hit in scratch.best.iter().flatten() {
                if report.store(hit, limit).is_break() {
                    return Ok(());
                }
            }
        }
        if !self.panels.singles.is_empty() {
            let found = self.individual(self.panels.singles.iter().copied(), &target, &mut |hit| {
                let _ = report.store(hit, limit);
                Ok::<_, Error>(())
            })?;
            report.found |= found;
        }
        if !report.full {
            report.hits.sort_unstable()
        }
        Ok(())
    }

    fn scan(
        &self,
        target: &Target<'_>,
        buffers: &mut Vec<Vec<Hit>>,
        workers: usize,
        mut accept: impl FnMut(Hit) -> ControlFlow<()>,
    ) -> Result<bool, Error> {
        let n = target.text.len();
        // A full-sized chunk per task underfills the pool on medium records.
        // Aim for two tasks per worker without fragmenting short reads.
        let step = if workers > 1 {
            n.div_ceil(2 * workers).clamp(16 * 1024, CHUNK)
        } else {
            CHUNK
        };
        let window = |i: usize, emit: &mut dyn FnMut(Hit) -> ControlFlow<()>| -> Result<bool, Error> {
            let owned = i * step..n.min((i + 1) * step);
            for group in &self.panels.groups {
                let query = |index: usize| {
                    let lane = group.lanes[index];
                    self.queries[lane / 2].oriented(lane % 2 != 0)
                };
                let flow = group.panel.scan(target, owned.clone(), query, |index, end, score| {
                    emit(Hit {
                        lane: group.lanes[index],
                        end,
                        score,
                    })
                })?;
                if flow.is_break() {
                    return Ok(true);
                }
            }
            Ok(false)
        };
        let count = n.div_ceil(step);
        if workers == 1 {
            for i in 0..count {
                if window(i, &mut accept)? {
                    return Ok(true);
                }
            }
            return Ok(false);
        }
        // Parallelize the text only once, not once per query. Drain owned
        // ends in chunk order so a plateau can continue into the next wave.
        let width = count.min(2 * workers);
        if buffers.len() < width {
            buffers.resize_with(width, Vec::new);
        }
        for start in (0..count).step_by(width) {
            let wave = &mut buffers[..width.min(count - start)];
            let stopped = wave
                .par_iter_mut()
                .enumerate()
                .map(|(i, buf)| {
                    buf.clear();
                    window(start + i, &mut |hit| {
                        if buf.len() == 64 * 1024 {
                            return Break(());
                        }
                        buf.push(hit);
                        if self.mode.is_none() {
                            Break(())
                        } else {
                            Continue(())
                        }
                    })
                })
                .try_reduce(|| false, |a, b| Ok(a || b))?;
            if stopped && self.mode.is_some() {
                return Ok(true);
            }
            for buf in wave {
                for &hit in buf.iter() {
                    if accept(hit).is_break() {
                        return Ok(true);
                    }
                }
            }
        }
        Ok(false)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::search::{Detail, Event, Options, Searcher};
    use std::convert::Infallible;

    #[test]
    fn dense_wave_restart_preserves_strand_ties_and_plateaus() {
        use crate::search::Strand::{Forward, Reverse};
        // Three hits per byte exceed the parallel window cap, but selecting
        // on the serial path needs only one winner or two minima per pattern.
        let mut text = vec![b'A'; CHUNK + 1];
        text[0] = b'T';
        let records = [text.as_slice(), b"N", b""];
        let mut buffers = Buffers::default();
        for threads in [1, 2] {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
            pool.install(|| {
                for mode in [Mode::Minima, Mode::Best] {
                    let options = Options { mode, ..Options::default() };
                    let panel = Searcher::new(&[b"A".as_slice(); 3], 0, options).unwrap();
                    let mut hits = Vec::new();
                    let mut ends = Vec::new();
                    panel
                        .visit_batch(&records, &mut buffers, Detail::Endpoints, |i, event| {
                            match event {
                                Event::Endpoint { pattern_index, strand, end, .. } => {
                                    hits.push((i, pattern_index, strand, end));
                                }
                                Event::End { found } => ends.push((i, found)),
                                Event::Match(_) => panic!("unexpected traceback"),
                            }
                            Ok::<_, Infallible>(())
                        })
                        .unwrap();
                    let mut expected = Vec::new();
                    for p in 0..3 {
                        if mode == Mode::Best {
                            expected.push((0, p, Forward, 2));
                        } else {
                            expected.extend([(0, p, Forward, text.len()), (0, p, Reverse, 1)]);
                        }
                    }
                    assert_eq!(hits, expected);
                    assert_eq!(ends, [(0, true), (1, false), (2, false)]);
                }
            });
        }
    }

    #[test]
    fn ordered_endpoints_span_long_waves_and_short_runs() {
        let panel = Searcher::new(&[b"ACG", b"TGC"], 0, Options::literal()).unwrap();
        let mut long = vec![b'X'; CHUNK + 2];
        long[CHUNK - 1..].copy_from_slice(b"TGC");
        let mut records = vec![b"ACG".as_slice(), b""];
        records.extend(std::iter::repeat_n(long.as_slice(), LONG_RECORDS + 1));
        records.push(b"ACG");
        let mut hits = Vec::new();
        let mut ends = Vec::new();
        rayon::ThreadPoolBuilder::new()
            .num_threads(3)
            .build()
            .unwrap()
            .install(|| {
                panel
                    .visit_batch(
                        &records,
                        &mut Buffers::default(),
                        Detail::Endpoints,
                        |index, event| {
                            match event {
                                Event::Endpoint {
                                    pattern_index, end, ..
                                } => hits.push((index, pattern_index, end)),
                                Event::End { found } => ends.push((index, found)),
                                Event::Match(_) => panic!("unexpected traceback"),
                            }
                            Ok::<_, Infallible>(())
                        },
                    )
                    .unwrap();
            });
        let last = records.len() - 1;
        let mut expected = vec![(0, 0, 3)];
        expected.extend((2..last).map(|i| (i, 1, long.len())));
        expected.push((last, 0, 3));
        assert_eq!(hits, expected);
        assert_eq!(ends, (0..=last).map(|i| (i, i != 1)).collect::<Vec<_>>());
    }
}
