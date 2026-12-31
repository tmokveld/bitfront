//! Literal word positions for global alignment. A unique projected
//! hit still needs a byte comparison. A collision between samples
//! gives no information about the sample that lost its slot.

use super::{Decline, Model};

#[derive(Default)]
pub(super) struct Chain {
    word: usize,
    slots: Vec<u32>,
    pub(super) places: Vec<u32>,
    pub(super) tails: Vec<u32>,
    runs: Vec<Run>,
}

// Words of `s` that lie on one diagonal, without another word between them.
#[derive(Clone, Copy)]
struct Run {
    first: u32,
    last: u32,
    diagonal: u32,
    back: u32,
    // What the best chain up to here is worth, and the most of any run so far.
    sum: i64,
    peak: i64,
}

pub(super) const NOWHERE: u32 = u32::MAX;
const UNKNOWN: u32 = u32::MAX - 1;

// Two bits per letter tell the four bases apart. Other letters share codes.
// This can hide that a word is missing or unique, but never invents either.
pub(super) fn letter(b: u8) -> u32 { u32::from(b >> 1 & 3) }

// The codes of eight letters, the last one lowest.
fn packed(bytes: [u8; 8]) -> u32 {
    let x = (u64::from_be_bytes(bytes) >> 1) & 0x0303_0303_0303_0303;
    let x = (x | x >> 6) & 0x000f_000f_000f_000f;
    let x = (x | x >> 12) & 0x0000_00ff_0000_00ff;
    ((x | x >> 24) & 0xffff) as u32
}

// The multiplier has ones at 24, 18, 12 and 6. Of the two-bit
// lane at 8i, only the shift by 24 - 6i puts it in the high byte,
// at 24 + 2i. The lower products occupy disjoint two-bit fields,
// so they cannot carry into that byte.
fn word_key(bytes: &[u8]) -> u32 {
    // Two overlapping loads agree on the letters they share.
    if let (Some(&a), Some(&b), 8..=16) = (bytes.first_chunk(), bytes.last_chunk(), bytes.len()) {
        return packed(a) << (2 * (bytes.len() - 8)) | packed(b);
    }
    // Pairs of up to 1,023 letters have words of seven, and a plain loop
    // over them costs up to a tenth of the whole search.
    let mut key = 0u32;
    let (blocks, tail) = bytes.as_chunks::<4>();
    for &block in blocks {
        let low = (u32::from_be_bytes(block) >> 1) & 0x03030303;
        key = key << 8 | (low.wrapping_mul(0x01041040) >> 24);
    }
    tail.iter().fold(key, |h, &b| h << 2 | letter(b))
}

// An odd multiplier permutes the 32-bit keys.
pub(super) fn hash(key: u32) -> u32 { key.wrapping_mul(0x9e37_79b1) }

fn fill(v: &mut Vec<u32>, len: usize, value: u32) -> Result<(), Decline> {
    v.clear();
    v.try_reserve(len)?;
    v.resize(len, value);
    Ok(())
}

impl Chain {
    // Where does each word of `s` occur in `l`? False if repeats in `s`
    // alone leave fewer than `least` words to find. Then ignore the places.
    pub(super) fn find(&mut self, s: &[u8], l: &[u8], k: usize, least: usize) -> Result<bool, Decline> {
        debug_assert!((2..=16).contains(&k) && k <= l.len());
        let result = self.index(s, l, k, least);
        // Only the positions survive lookup. Release large tables before
        // pricing the gaps between hits, even on an early error.
        if self.slots.capacity() > super::RETAIN / size_of::<u32>() { self.slots = Vec::new(); }
        result
    }

    fn index(&mut self, s: &[u8], l: &[u8], k: usize, least: usize) -> Result<bool, Decline> {
        let words = s.chunks_exact(k);
        let count = words.len();
        debug_assert!(count <= super::MAX_SPAN && l.len() <= super::MAX_SPAN);
        let bits = (4 * count).next_power_of_two().ilog2().max(6);
        // The high bits select the slot, so only the low bits need storing
        // alongside the sample number. No sample can use all ones as its
        // number.
        let shift = 32 - bits;
        let low = u32::MAX >> bits;
        debug_assert!(count < 1 << bits);
        fill(&mut self.slots, 1 << bits, NOWHERE)?;
        fill(&mut self.places, count, NOWHERE)?;
        let mut left = count;
        for (w, word) in words.enumerate() {
            let h = hash(word_key(word));
            // Only the first word in a slot is looked up. Nothing is known
            // about the others.
            let slot = &mut self.slots[(h >> shift) as usize];
            if *slot == NOWHERE {
                *slot = (w as u32) << shift | (h & low);
            } else {
                self.places[w] = UNKNOWN;
                left -= 1;
            }
        }
        if left < least { return Ok(false); }
        self.scan(l, k, bits);
        // The same code from other letters. Then the word itself is missing.
        // Compare words in a row on one diagonal at once.
        let mut w = 0;
        while w < count {
            let place = self.places[w];
            if place >= UNKNOWN { w += 1; continue; }
            let end = w + 1 + self.places[w + 1..].iter().zip(1..).take_while(|&(&p, i)| p == place + i * k as u32).count();
            if s[w * k..end * k] != l[place as usize..][..(end - w) * k] {
                for (word, place) in s[w * k..end * k].chunks_exact(k).zip(&mut self.places[w..end]) {
                    if *word != l[*place as usize..][..k] { *place = NOWHERE; }
                }
            }
            w = end;
        }
        Ok(true)
    }

    // Look every word of `l` up in the slots. Compute eight keys at a
    // time from a window of packed letters, the newest lowest.
    fn scan(&mut self, l: &[u8], k: usize, bits: u32) {
        const N: usize = 8;
        let (shift, unused) = (32 - bits, 32 - 2 * k as u32);
        let low = u32::MAX >> bits;
        let Self { slots, places, .. } = self;
        let last = slots.len() - 1; // Spares the bounds checks.
        let mut hit = |entry: u32, at: usize| if entry != NOWHERE {
            let place = &mut places[(entry >> shift) as usize];
            *place = if *place == NOWHERE { at as u32 } else { UNKNOWN };
        };
        let (head, rest) = l.split_at(k - 1);
        let mut window = head.iter().fold(0u64, |w, &b| w << 2 | u64::from(letter(b)));
        let (blocks, tail) = rest.as_chunks::<N>();
        for (at, &block) in blocks.iter().enumerate() {
            window = window << 16 | u64::from(packed(block));
            let hashes: [u32; N] = std::array::from_fn(|i| {
                hash(((window >> (2 * (N - 1 - i))) as u32) << unused >> unused)
            });
            let entries = hashes.map(|h| slots[(h >> shift) as usize & last]);
            let mut found = 0u8;
            for i in 0..N { found |= u8::from((entries[i] ^ hashes[i]) & low == 0) << i; }
            while found != 0 {
                let i = found.trailing_zeros() as usize;
                hit(entries[i], N * at + i);
                found &= found - 1;
            }
        }
        for (at, &b) in (rest.len() - tail.len()..).zip(tail) {
            window = window << 2 | u64::from(letter(b));
            let h = hash((window as u32) << unused >> unused);
            let entry = slots[(h >> shift) as usize & last];
            if (entry ^ h) & low == 0 { hit(entry, at); }
        }
    }

    // One tail per chain length, at the smallest ending position in
    // the target. Most hits append. Log only replacements, reusing
    // the lookup table once the places of the words are known.
    fn longest(&mut self) -> Result<(), Decline> {
        let Self { places, tails, slots, .. } = self;
        fill(tails, places.len(), NOWHERE)?;
        slots.clear();
        let (mut top, mut count) = (0, 0);
        for (w, &place) in places.iter().enumerate() {
            if place >= top {
                // Avoid a branch on every damaged word.
                tails[count] = w as u32;
                count += usize::from(place < UNKNOWN);
                if place < UNKNOWN { top = place + 1; }
                continue;
            }
            let rank = tails[..count].partition_point(|&v| places[v as usize] < place);
            slots.try_reserve(2)?;
            slots.extend_from_slice(&[rank as u32, tails[rank]]);
            tails[rank] = w as u32;
            if rank + 1 == count { top = place + 1; }
        }
        tails.truncate(count);
        // A selected word needs the preceding tail as it was when
        // that word arrived. Undo newer replacements of that tail.
        // Any later successor has already been settled in this walk.
        for &[rank, previous] in slots.as_chunks::<2>().0.iter().rev() {
            let rank = rank as usize;
            if tails.get(rank + 1).is_some_and(|&next| next < tails[rank]) {
                tails[rank] = previous;
            }
        }
        Ok(())
    }

    // A long chain gives the cut proof plenty of credit. In repeats
    // the gaps to and from a run can cost more than its words save.
    // Drop such a run and reconsider the other hits. The dropped words
    // still occur, so they cannot earn credit as missing words.
    pub(super) fn for_cuts(&mut self, model: Model, k: usize, drift: usize) -> Result<(), Decline> {
        let worth = (2 * k * model.mismatch() / 3) as i64;
        let gap = |a: u32, b: u32| model.gap(a.wrapping_sub(b).cast_signed().unsigned_abs() as usize);
        self.longest()?;
        for _ in 0..8 {
            let Self { places, tails, .. } = self;
            let (mut before, mut first, mut removed) = (0, 0, false);
            while first < tails.len() {
                let diagonal = |&w: &u32| places[w as usize].wrapping_sub(w * k as u32);
                let now = diagonal(&tails[first]);
                let count = tails[first..].iter().take_while(|w| diagonal(w) == now).count();
                let end = first + count;
                let next = tails.get(end).map_or(drift as u32, diagonal);
                if before != now && next != now
                    && gap(before, now) + gap(now, next) > gap(before, next) + count as i64 * worth
                {
                    for &w in &tails[first..end] { places[w as usize] = UNKNOWN; }
                    removed = true;
                } else {
                    before = now;
                }
                first = end;
            }
            if !removed { break; }
            self.longest()?;
        }
        Ok(())
    }

    // The chain of words worth most, less its changes of diagonal. A repeat can
    // hold more unique words on a wrong diagonal than on the right one, but few
    // enough that two gaps cost more. Weigh runs of words on one diagonal. Look
    // back over a few and at the best so far, which any longer detour returns to.
    fn best(&mut self, model: Model, k: usize, drift: usize, trust: usize) -> Result<(), Decline> {
        // Half or twice as many runs change neither time nor chain by much.
        const BACK: usize = 8;
        // Two mismatches in three letters. In noisy text most words are damaged,
        // and one that is left stands for several.
        let worth = (2 * k * model.mismatch() * trust / 3) as i64;
        // Diagonals modulo 2^32. Two of them differ by less than half of it.
        let gap = |a: u32, b: u32| model.gap(a.wrapping_sub(b).cast_signed().unsigned_abs() as usize);
        let Self { places, tails, runs, .. } = self;
        runs.clear();
        let mut w = 0;
        while let Some(&place) = places.get(w) {
            if place >= UNKNOWN { w += 1; continue; }
            let (first, diagonal) = (w, place.wrapping_sub((w * k) as u32));
            let (mut last, mut words) = (w, 0);
            for &p in &places[first..] {
                // Branch only at the end of a run. A damaged word is hard to
                // predict.
                let hit = p == diagonal.wrapping_add((w * k) as u32);
                if !hit && p < UNKNOWN { break; }
                last = if hit { w } else { last };
                words += i64::from(hit);
                w += 1;
            }
            if runs.len() == runs.capacity() { runs.try_reserve(1)?; }
            runs.push(Run { first: first as u32, last: last as u32, diagonal, back: NOWHERE, sum: words * worth, peak: 0 });
        }
        // The far corner is a run without words, so the chain can stay empty.
        if runs.len() == runs.capacity() { runs.try_reserve(1)?; }
        runs.push(Run { first: w as u32, last: w as u32, diagonal: drift as u32, back: NOWHERE, sum: 0, peak: 0 });
        let mut best = 0;
        for r in 0..runs.len() {
            let Run { first, diagonal, .. } = runs[r];
            let place = diagonal.wrapping_add(first * k as u32);
            let mut most = -gap(diagonal, 0);
            for v in (r.saturating_sub(BACK)..r).rev().chain((best + BACK < r).then_some(best)) {
                let run = runs[v];
                // No earlier one is worth more.
                if run.peak <= most { break; }
                if run.sum <= most || places[run.last as usize] >= place { continue; }
                let sum = run.sum - gap(diagonal, run.diagonal);
                if sum > most { (most, runs[r].back) = (sum, v as u32); }
            }
            runs[r].sum += most;
            if runs[r].sum >= runs[best].sum { best = r; }
            runs[r].peak = runs[best].sum;
        }
        // Follow the links down from there and turn them round.
        let (mut r, mut next) = (runs[runs.len() - 1].back, NOWHERE);
        while r != NOWHERE { (r, next) = (std::mem::replace(&mut runs[r as usize].back, next), r); }
        fill(tails, places.len(), NOWHERE)?;
        let mut count = 0;
        while next != NOWHERE {
            let run = runs[next as usize];
            for (w, &place) in (run.first..=run.last).zip(&places[run.first as usize..]) {
                tails[count] = w;
                count += usize::from(place < UNKNOWN);
            }
            next = run.back;
        }
        tails.truncate(count);
        Ok(())
    }

    // Guide anchors propose a feasible path. They need no credit for
    // missing words. Drop workspace before allocating the guide tables.
    pub(super) fn new(model: Model, q: &[u8], t: &[u8], trust: usize) -> Result<Self, Decline> {
        // Shorter words survive more errors and leave smaller tables between
        // them, as long as few occur by chance.
        let word = (t.len().ilog2() as usize / 2 + 2).clamp(8, 12);
        let mut hits = Self { word, ..Self::default() };
        hits.find(q, t, word, 0)?;
        hits.slots = Vec::new();
        hits.best(model, word, t.len().wrapping_sub(q.len()), trust)?;
        hits.runs = Vec::new();
        Ok(hits)
    }

    pub(super) fn anchors(&self) -> impl ExactSizeIterator<Item = (usize, usize)> + Clone + '_ {
        let k = self.word;
        self.tails.iter().map(move |&w| (w as usize * k + k / 2, self.places[w as usize] as usize + k / 2))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_empty_slot_must_reject_an_all_ones_remainder() {
        // At 4,096 samples, 14 bits select the slot. This product
        // ends in 18 ones, but its slot is empty on the first call.
        let t = [0, 0, 0, 0, 0, 0, 0, 0, 6, 2, 0, 0, 4, 4, 6, 6];
        assert_eq!(word_key(&t).wrapping_mul(0x9e37_79b1), 0x3acb_ffff);
        let mut s = vec![0; 4096 * 16];
        let mut words = Chain::default();
        assert!(words.find(&s, &t, 16, 0).unwrap());
        assert_eq!(words.places[0], NOWHERE);
        assert!(words.places[1..].iter().all(|&p| p == UNKNOWN));
        // The last sample is still representable with that remainder.
        s[4095 * 16..].copy_from_slice(&t);
        assert!(words.find(&s, &t, 16, 0).unwrap());
        assert_eq!(words.places[4095], 0);
    }

    #[test]
    fn every_slot_winner_agrees_with_an_unpacked_table() {
        use std::collections::BTreeMap;
        let mut words = Chain::default();
        let mut state = 3415u32;
        let q: Vec<_> = (0..2049).map(|_| {
            state ^= state << 13;
            state ^= state >> 17;
            state ^= state << 5;
            state as u8
        }).collect();
        let mut t = q.clone();
        t[900..1100].iter_mut().for_each(|x| *x ^= 128);
        t.copy_within(400..720, 1200);
        let key = |s: &[u8]| s.iter().fold(0u32, |key, b| key * 4 + u32::from(b / 2 % 4));
        for k in (2..=16).rev() {
            let mut found = BTreeMap::new();
            for (i, word) in t.windows(k).enumerate() {
                found.entry(key(word)).and_modify(|x| *x = UNKNOWN).or_insert(i as u32);
            }
            for from in [0, 3] {
                let q = &q[from..];
                assert!(words.find(q, &t, k, 0).unwrap());
                let slots = (4 * (q.len() / k)).next_power_of_two().max(64);
                let mut used = vec![false; slots];
                assert_eq!(words.places.len(), q.len() / k);
                for (word, &place) in q.chunks_exact(k).zip(&words.places) {
                    let h = (u64::from(key(word)) * 0x9e37_79b1) as u32;
                    let slot = ((u64::from(h) * slots as u64) >> 32) as usize;
                    let expected = if std::mem::replace(&mut used[slot], true) {
                        UNKNOWN
                    } else {
                        match found.get(&key(word)) {
                            Some(&UNKNOWN) => UNKNOWN,
                            Some(&j) if &t[j as usize..][..k] == word => j,
                            _ => NOWHERE,
                        }
                    };
                    assert_eq!(place, expected, "k={k}, from={from}");
                }
            }
        }
    }

    #[test]
    fn undoing_tail_replacements_recovers_a_longest_chain() {
        let mut chain = Chain::default();
        let mut state = 377u32;
        for trial in 0..6000 {
            let n = trial % 77;
            // Aliases, long runs in order and successive reversals.
            chain.places = (0..n).map(|i| {
                state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                match state >> 28 {
                    0 => UNKNOWN,
                    1 => NOWHERE,
                    2..=5 => i as u32,
                    _ if trial % 3 == 0 => (n - i) as u32,
                    _ => (state >> 16) % 37,
                }
            }).collect();
            let p = chain.places.clone();
            let mut lengths = vec![0; n];
            for (i, &x) in p.iter().enumerate() {
                if x < UNKNOWN {
                    lengths[i] = 1 + (0..i).filter(|&j| p[j] < x).map(|j| lengths[j]).max().unwrap_or(0);
                }
            }
            chain.longest().unwrap();
            assert_eq!(chain.places, p);
            assert_eq!(chain.tails.len(), lengths.into_iter().max().unwrap_or(0));
            assert!(chain.tails.iter().all(|&w| p[w as usize] < UNKNOWN));
            assert!(chain.tails.is_sorted_by(|&a, &b| a < b && p[a as usize] < p[b as usize]));
        }
    }

    #[test]
    fn dropping_a_detour_never_earns_missing_word_credit() {
        let model = Model::new(&crate::affine::Aligner::new(4, 6, 2).unwrap()).unwrap();
        let mut chain = Chain { places: vec![0, 10, 20, 400, NOWHERE, 500, 510], ..Chain::default() };
        chain.for_cuts(model, 10, 440).unwrap();
        // A detour that helps pay the final displacement can stay.
        assert_eq!(chain.places[3], 400);
        chain.for_cuts(model, 10, 0).unwrap();
        assert_eq!(chain.places, [0, 10, 20, UNKNOWN, NOWHERE, UNKNOWN, UNKNOWN]);
        assert_eq!(chain.tails, [0, 1, 2]);
    }

    #[test]
    fn a_chain_is_worth_as_much_as_any() {
        let mut state = 977u32;
        let mut below = |n: u32| {
            state ^= state << 13;
            state ^= state >> 17;
            state ^= state << 5;
            state % n
        };
        // Words of four letters are worth 10 each. Reuse one workspace, so
        // that old links are around.
        let model = Model::new(&crate::affine::Aligner::new(4, 2, 1).unwrap()).unwrap();
        let mut words = Chain::default();
        let mut few = 0;
        for round in 0..3000 {
            let n = below(60);
            let stray = [0, 5, 20, 100][round % 4];
            words.places = (0..n).map(|w| match below(100) {
                r if r < stray => below(4 * n),
                r if r < stray + 8 => if r % 2 == 0 { NOWHERE } else { UNKNOWN },
                _ => 4 * w,
            }).collect();
            let drift = [0, below(20)][round / 4 % 2] as i64;
            words.best(model, 4, drift as usize, 1).unwrap();
            let places = &words.places;
            let at: Vec<_> = words.tails.iter().map(|&w| places[w as usize]).collect();
            assert!(at.iter().all(|&p| p < UNKNOWN) && at.is_sorted_by(|a, b| a < b));
            assert!(words.tails.is_sorted_by(|a, b| a < b));
            let gap = |a: i64, b: i64| model.gap(a.abs_diff(b) as usize);
            let diagonal = |w: u32| i64::from(places[w as usize]) - 4 * i64::from(w);
            let mut worth = 10 * at.len() as i64;
            let mut last = 0;
            for &w in &words.tails { worth -= gap(last, diagonal(w)); last = diagonal(w); }
            worth -= gap(last, drift);

            // Any chain of whole runs, if none is out of reach.
            let known: Vec<_> = (0..n).filter(|&w| places[w as usize] < UNKNOWN).collect();
            let runs: Vec<_> = known.chunk_by(|&v, &w| diagonal(v) == diagonal(w)).collect();
            if runs.is_empty() || runs.len() > 9 { continue; }
            few += 1;
            let mut most = Vec::<i64>::new();
            for (r, run) in runs.iter().enumerate() {
                let before = (0..r).filter(|&v| places[*runs[v].last().unwrap() as usize] < places[run[0] as usize])
                    .map(|v| most[v] - gap(diagonal(runs[v][0]), diagonal(run[0])));
                most.push(before.chain([-gap(0, diagonal(run[0]))]).max().unwrap() + 10 * run.len() as i64);
            }
            let most = runs.iter().zip(most).map(|(run, sum)| sum - gap(diagonal(run[0]), drift));
            assert_eq!(worth, most.max().unwrap().max(-gap(0, drift)));
        }
        assert!(few > 1000, "{few}");
    }

    #[test]
    fn a_detour_is_left_out_if_its_words_do_not_pay_for_it() {
        // Words of ten letters are worth 26 each. A detour by 200 costs 812.
        let model = Model::new(&crate::affine::Aligner::new(4, 6, 2).unwrap()).unwrap();
        let mut words = Chain::default();
        let mut run = |away: std::ops::Range<u32>, kept: std::ops::Range<u32>, drift: usize| {
            words.places = (0..200).map(|w| 10 * w + if away.contains(&w) { 200 } else { 0 }).collect();
            // The way back skips as many letters.
            for w in away.end..(away.end + 20).min(200) { if !away.is_empty() { words.places[w as usize] = NOWHERE; } }
            for w in kept.clone() { words.places[w as usize] = 10 * w; }
            words.best(model, 10, drift, 1).unwrap();
            (words.tails.len(), kept.filter(|w| words.tails.contains(w)).count())
        };
        // Only the usual diagonal, a detour that pays, and one that does not.
        assert_eq!(run(0..0, 0..0, 0), (200, 0));
        assert_eq!(run(80..140, 0..0, 0), (180, 0));
        assert_eq!(run(80..108, 90..93, 0), (155, 3));
        // A stretch up to the far corner, on the diagonal of the corner or not.
        assert_eq!(run(190..200, 0..0, 200), (200, 0));
        assert_eq!(run(190..200, 0..0, 0), (190, 0));
    }

    #[test]
    fn packed_key_agrees_with_the_rolling_search() {
        let key = |bytes: &[u8]| bytes.iter().fold(0, |h, &b| h << 2 | letter(b));
        // Every projected four-byte block, including unrelated bits.
        for pattern in 0..=255u8 {
            let block = [6, 4, 2, 0].map(|i| ((pattern >> i & 3) << 1) | 0xf9);
            assert_eq!(word_key(&block), pattern as u32);
        }
        // Every byte in every lane, word tails and unaligned starts.
        let bytes: Vec<_> = (0..272).map(|i| (149 * i) as u8).collect();
        for k in 1..=16 {
            for word in bytes.windows(k) { assert_eq!(word_key(word), key(word)); }
        }
    }

    #[test]
    fn only_literal_matches_can_be_unique_and_only_missing_words_get_credit() {
        let model = Model::new(&crate::affine::Aligner::new(4, 6, 2).unwrap()).unwrap();
        let mut words = Chain::default();
        for k in (2..=16).rev() {
            // All low-bit aliases of zero. The second word loses its slot,
            // and one projected hit is not a literal hit for the first.
            let s = [vec![0; k], vec![1; k]].concat();
            let t = [vec![1; k], vec![6; k]].concat();
            assert!(words.find(&s, &t, k, 0).unwrap());
            assert_eq!(words.places, [NOWHERE, UNKNOWN]);
            assert!(words.find(&s, &s, k, 0).unwrap());
            assert_eq!(words.places, [UNKNOWN, UNKNOWN]);

            // Exercise an occupied slot with a different key, stale slots,
            // repeats, both ends and arbitrary high bytes on the same scratch.
            let s: Vec<u8> = (0..137 * k).map(|i| (i * 37 + i / 13 + i * i / 17) as u8).collect();
            let t = [&s[3 * k..7 * k], &s[97..], &s[..k]].concat();
            assert!(words.find(&s, &t, k, 0).unwrap());
            for (word, &place) in s.chunks_exact(k).zip(&words.places) {
                if place == UNKNOWN { continue; }
                let mut hits = t.windows(k).enumerate().filter(|(_, bytes)| *bytes == word);
                assert_eq!(hits.next().map_or(NOWHERE, |(j, _)| j as u32), place);
                assert!(hits.next().is_none());
            }
            words.best(model, k, 0, 1).unwrap();
            for pair in words.tails.windows(2) {
                assert!(pair[0] < pair[1]);
                assert!(words.places[pair[0] as usize] < words.places[pair[1] as usize]);
            }
        }
    }
}
