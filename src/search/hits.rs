use super::{Error, Overhang, dna, overhang};
use crate::{infix, infix_distance_at_most};
use rayon::prelude::*;
use std::ops::Range;

/// Which qualifying alignments to report for each pattern and target.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Mode {
    /// Lowest cost, then forward strand, then earliest end.
    Best,
    /// Rightmost position of each local minimum, separately per strand.
    Minima,
    /// One optimal path per qualifying end, including overlaps.
    All,
    /// Distinct paths up to the cutoff, including nonoptimal alternatives.
    Alignments,
}

pub const CHUNK: usize = 128 * 1024;
// The paired endpoint callback can't stop mid-window. Keep the unit of
// work small for filter and --best, where one hit can finish a record.
const PROBE_CHUNK: usize = 16 * 1024;

fn use_literal_chunks(query: &[u8], target: &dna::Target<'_>, k: usize) -> bool {
    crate::endpoints::literal_run(query.len(), target.text.len(), k).is_some()
        && (target.max_n.is_none() || dna::canonical(query))
}

// Chunk i owns exclusive ends in (i*step, (i+1)*step]. Its first end
// can consume m+k bytes, one of which already belongs to this chunk.
struct Chunks<'a> {
    target: &'a dna::Target<'a>,
    overlap: usize,
    step: usize,
    count: usize,
    workers: usize,
}

impl<'a> Chunks<'a> {
    fn new(target: &'a dna::Target<'a>, span: usize, size: usize) -> Self {
        let step = size.max(span);
        let count = target.text.len().div_ceil(step);
        let workers = if count > 1 {
            rayon::current_num_threads()
        } else {
            1
        };
        Self {
            target,
            overlap: span - 1,
            step,
            count,
            workers,
        }
    }

    fn window(&self, i: usize) -> Range<usize> {
        let base = i * self.step;
        base.saturating_sub(self.overlap)..self.target.text.len().min(base + self.step)
    }

    fn scan(
        &self,
        i: usize,
        query: &[u8],
        reverse: Option<&[u8]>,
        k: usize,
        mut accept: impl FnMut(usize, usize, usize),
    ) -> Result<(), Error> {
        let window = self.window(i);
        let start = window.start;
        let owned_after = i * self.step;
        self.target
            .scan(query, reverse, window, k, |strand, end, score| {
                if start + end > owned_after {
                    accept(strand, start + end, score);
                }
            })
            .map_err(Error::from)
    }

    fn minimum<T: Copy + Ord + Send + Sync>(
        &self,
        mut winner: T,
        score: impl Fn(usize, T) -> Result<T, Error> + Sync,
        done: impl Fn(T) -> bool,
    ) -> Result<T, Error> {
        let batch = if self.workers == 1 { 1 } else { 2 * self.workers };
        for first in (0..self.count).step_by(batch) {
            winner = if self.workers == 1 {
                winner.min(score(first, winner)?)
            } else {
                (first..self.count.min(first + batch))
                    .into_par_iter()
                    .map(|i| score(i, winner))
                    .try_reduce(|| winner, |a, b| Ok(a.min(b)))?
            };
            if done(winner) {
                break;
            }
        }
        Ok(winner)
    }

    // Rank by score, then strand (forward wins ties), then earliest end.
    fn best(
        &self,
        query: &[u8],
        reverse: Option<&[u8]>,
        k: usize,
    ) -> Result<Option<(usize, usize, usize)>, Error> {
        let text = self.target.text;
        if reverse.is_some() || self.target.iupac(query, 0..text.len()).is_some() {
            // Filter N-rich spans before selecting a winner. A reverse hit
            // leaves forward ties in play, even when its score is zero.
            let best = self.minimum(
                (k + 1, 0, 0),
                |i, previous| {
                    let mut hit = previous;
                    let limit = previous.0 - usize::from(previous.1 == 0);
                    let rc = reverse.filter(|_| previous.0 != 0);
                    self.scan(i, query, rc, limit, |strand, end, score| {
                        hit = hit.min((score, strand, end));
                    })?;
                    Ok(hit)
                },
                |(score, strand, _)| score == 0 && strand == 0,
            )?;
            return Ok((best.0 <= k).then_some(best));
        }

        // A hit wholly inside the overlap is also in its owner's window,
        // at no greater cost there. Breaking distance ties by chunk index
        // therefore picks the owner of the earliest optimal end. This needs
        // span-independent scoring: a truncated tie can change the N fraction.
        let (start, window, limit) = if self.count <= 1 {
            (0, text, k)
        } else {
            let (score, index) = self.minimum(
                (k + 1, 0),
                |i, (score, _)| {
                    infix_distance_at_most(query, &text[self.window(i)], score - 1)
                        .map(|d| (d.unwrap_or(k + 1), i))
                        .map_err(Error::from)
                },
                |(score, _)| score == 0,
            )?;
            if score > k {
                return Ok(None);
            }
            let window = self.window(index);
            (window.start, &text[window], score)
        };
        infix::best_endpoint(query, window, limit)
            .map(|hit| hit.map(|h| (h.score, 0, start + h.consumed)))
            .map_err(Error::from)
    }

    fn contains(&self, query: &[u8], reverse: Option<&[u8]>, k: usize) -> Result<bool, Error> {
        let probe = |i| {
            let window = self.window(i);
            // A truncated overlap can change the optimal span and its N fraction.
            // Only the owning chunk may admit such an endpoint.
            if reverse.is_some()
                || self.target.max_n.is_some()
                    && (i != 0 || self.target.iupac(query, window.clone()).is_some())
            {
                let mut hit = None;
                self.scan(i, query, reverse, k, |_, _, score| hit = Some(score))
                    .map(|_| hit)
                    .transpose()
            } else {
                infix_distance_at_most(query, &self.target.text[window], k)
                    .map_err(Error::from)
                    .transpose()
            }
        };
        let found = if self.workers == 1 {
            (0..self.count).find_map(probe)
        } else {
            (0..self.count).into_par_iter().find_map_any(probe)
        };
        found.transpose().map(|score| score.is_some())
    }
}

pub fn contains(
    query: &[u8],
    reverse: Option<&[u8]>,
    target: &dna::Target<'_>,
    k: usize,
) -> Result<bool, Error> {
    let pair = reverse.filter(|_| use_literal_chunks(query, target, k));
    let size = if pair.is_some() { PROBE_CHUNK } else { CHUNK };
    let chunks = Chunks::new(target, query.len() + k, size);
    if chunks.contains(query, pair, k)? {
        return Ok(true);
    }
    if let Some(rc) = reverse
        && pair.is_none()
    {
        return chunks.contains(rc, None, k);
    }
    Ok(false)
}

pub fn visit<E: From<Error>>(
    query: &[u8],
    reverse: Option<&[u8]>,
    target: &dna::Target<'_>,
    k: usize,
    mode: Mode,
    mut emit: impl FnMut(usize, usize, usize) -> Result<(), E>,
) -> Result<(), E> {
    if target.text.len() < query.len() - k {
        return Ok(());
    }
    let literal = reverse.filter(|_| use_literal_chunks(query, target, k));
    let size = if literal.is_some() && mode == Mode::Best {
        PROBE_CHUNK
    } else if literal.is_some() && target.text.len() > CHUNK && rayon::current_num_threads() > 1 {
        // Give workers smaller units to steal when a repeat or ambiguity
        // makes one part of an otherwise sparse scan much more expensive.
        CHUNK / 4
    } else {
        CHUNK
    };
    let chunks = Chunks::new(target, query.len() + k, size);
    if mode == Mode::Best {
        let best = chunks.best(query, literal, k)?;
        // When the strands were not scanned together, only a strict
        // improvement can displace the forward winner.
        if literal.is_none()
            && let Some(rc) = reverse
            && let Some(limit) = best.map_or(Some(k), |(score, _, _)| score.checked_sub(1))
            && let Some((score, _, end)) = chunks.best(rc, None, limit)?
        {
            return emit(1, end, score);
        }
        if let Some((score, strand, end)) = best {
            emit(strand, end, score)?;
        }
        return Ok(());
    }

    // Delaying reverse plateaus (and possibly rescanning them) only
    // buys something when a single probe covers both orientations.
    let pair = literal.filter(|_| crate::endpoints::shares_probes(query.len(), target.text.len(), k));
    let mut delayed = None;
    for (strand, q) in std::iter::once(query).chain(reverse).enumerate() {
        let mut report = |end, score| emit(strand, end, score);
        let mut minima = Minima::default();
        let mut accept = |Plateau { first, last, score }| -> Result<(), E> {
            if mode == Mode::All {
                for end in first..=last {
                    report(end, score)?;
                }
                return Ok(());
            }
            if let Some((end, cost)) = minima.push(first, last, score) {
                report(end, cost)?;
            }
            Ok(())
        };
        if let Some(runs) = delayed.take() {
            for run in runs {
                accept(run)?;
            }
        } else {
            delayed = scan_ordered(q, pair.filter(|_| strand == 0), &chunks, k, accept)?;
        }
        if let Some((end, cost)) = minima.finish() {
            report(end, cost)?;
        }
    }
    Ok(())
}

// Only the first m+k columns can be reached from a clipped left edge.
// The ordinary scan owns all later real ends. Right clips extend that
// same stream so a plateau can cross either seam without a duplicate.
pub(super) fn clipped<E: From<Error>>(
    query: &[u8],
    reverse: Option<&[u8]>,
    target: &dna::Target<'_>,
    k: usize,
    overhang: Overhang,
    mode: Mode,
    mut emit: impl FnMut(usize, usize, usize) -> Result<(), E>,
) -> Result<(), E> {
    let mut best = None;
    for (strand, q) in std::iter::once(query).chain(reverse).enumerate() {
        let mut minima = Minima::default();
        let mut accept = |end, score| -> Result<(), E> {
            match mode {
                Mode::Best => {
                    // Already in strand/end order, so the first tie wins.
                    if best.is_none_or(|(prev, _, _)| score < prev) {
                        best = Some((score, strand, end));
                    }
                }
                Mode::Minima => {
                    if let Some((e, d)) = minima.push(end, end, score) {
                        emit(strand, e, d)?;
                    }
                }
                Mode::All | Mode::Alignments => emit(strand, end, score)?,
            }
            Ok(())
        };
        overhang::prefix(q, target, k, overhang, &mut accept)?;
        if target.text.len() > q.len() + k {
            visit(q, None, target, k, Mode::All, |_, end, score| {
                if end > q.len() + k { accept(end, score) } else { Ok(()) }
            })?;
        }
        overhang::suffix(q, target, k, overhang, accept)?;
        if let Some((end, score)) = minima.finish() {
            emit(strand, end, score)?;
        }
    }
    if let Some((score, strand, end)) = best {
        emit(strand, end, score)?;
    }
    Ok(())
}

// Only qualifying ends arrive here. A gap acts like a score above k.
// Keep the rightmost end of a descending plateau, including across chunks.
#[derive(Clone, Copy, Default)]
pub struct Minima {
    previous: usize,
    cost: usize,
    descending: bool,
}

impl Minima {
    pub(super) fn is_empty(&self) -> bool {
        self.previous == 0
    }

    pub fn push(&mut self, first: usize, last: usize, score: usize) -> Option<(usize, usize)> {
        let gap = self.previous == 0 || first != self.previous + 1;
        let report = self.finish().filter(|_| gap || score > self.cost);
        self.descending = gap || score < self.cost || (self.descending && score == self.cost);
        self.previous = last;
        self.cost = score;
        report
    }

    pub fn finish(self) -> Option<(usize, usize)> {
        self.descending.then_some((self.previous, self.cost))
    }

    #[cfg(feature = "cli")]
    pub(super) fn advance(&mut self, cut: usize, advance: Option<usize>) -> Option<(usize, usize)> {
        if self.previous == cut && let Some(step) = advance {
            self.previous -= step;
            None
        } else {
            std::mem::take(self).finish()
        }
    }
}

// A constant-score run needs only its two ends, even for --all. Do not
// coalesce across a gap: missing ends have scores above the cutoff.
struct Plateau {
    first: usize,
    last: usize,
    score: usize,
}

// Once this many reverse plateaus accumulate, stop collecting them and
// rescan the reverse strand after all forward output. No prefix is emitted.
const DELAY_LIMIT: usize = 4096;

fn append(runs: &mut Vec<Plateau>, run: Plateau, limit: usize) {
    if runs.len() == limit {
        return;
    }
    if let Some(last) = runs.last_mut()
        && last.last + 1 == run.first
        && last.score == run.score
    {
        last.last = run.last;
    } else {
        runs.push(run);
    }
}

fn scan_ordered<E: From<Error>>(
    query: &[u8],
    reverse: Option<&[u8]>,
    chunks: &Chunks<'_>,
    k: usize,
    mut accept: impl FnMut(Plateau) -> Result<(), E>,
) -> Result<Option<Vec<Plateau>>, E> {
    let mut delayed = Vec::new();
    if chunks.workers == 1 {
        for i in 0..chunks.count {
            let mut result = Ok(());
            let rc = reverse.filter(|_| delayed.len() < DELAY_LIMIT);
            let scanned = chunks.scan(i, query, rc, k, |strand, end, score| {
                if result.is_ok() {
                    let run = Plateau {
                        first: end,
                        last: end,
                        score,
                    };
                    if strand == 0 {
                        result = accept(run);
                    } else {
                        append(&mut delayed, run, DELAY_LIMIT);
                    }
                }
            });
            // The scanner may finish the window after the visitor stops.
            // A later scan failure must not replace the first visitor error.
            result?;
            scanned?;
        }
    } else {
        // Small literal jobs cover both strands, either together or in
        // two passes. In the latter case give each worker twice as many
        // single-strand jobs so we don't also double the barrier count.
        let work = if chunks.step < CHUNK && reverse.is_none() { 4 } else { 2 };
        let per_worker = work * (CHUNK / chunks.step).max(1);
        let batch = chunks.count.min(per_worker * chunks.workers);
        let mut buffers: Vec<_> = (0..batch).map(|_| [Vec::new(), Vec::new()]).collect();
        for first in (0..chunks.count).step_by(batch) {
            let buffers = &mut buffers[..batch.min(chunks.count - first)];
            let rc = reverse.filter(|_| delayed.len() < DELAY_LIMIT);
            buffers.par_iter_mut().enumerate().try_for_each(|(i, runs)| {
                chunks.scan(first + i, query, rc, k, |strand, end, score| {
                    let run = Plateau {
                        first: end,
                        last: end,
                        score,
                    };
                    let limit = if strand == 0 { usize::MAX } else { DELAY_LIMIT };
                    append(&mut runs[strand], run, limit);
                })
            })?;
            for [forward, backward] in buffers {
                for run in forward.drain(..) {
                    accept(run)?;
                }
                for run in backward.drain(..) {
                    append(&mut delayed, run, DELAY_LIMIT);
                }
            }
        }
    }
    Ok(reverse.filter(|_| delayed.len() < DELAY_LIMIT).map(|_| delayed))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::CigarFormat;
    use rayon::ThreadPoolBuilder;

    fn parallel(test: impl FnOnce() + Send) {
        ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap()
            .install(test);
    }

    fn literal(text: &[u8]) -> dna::Target<'_> {
        dna::Target {
            text,
            clean: &[],
            max_n: None,
        }
    }

    fn check_exact(target: &dna::Target<'_>, query: &[u8], expected: Option<usize>) {
        assert_eq!(contains(query, None, target, 0).unwrap(), expected.is_some());
        for mode in [Mode::All, Mode::Minima, Mode::Best] {
            let mut hits = Vec::new();
            visit(query, None, target, 0, mode, |strand, end, score| {
                let hit = target.traceback(query, end, score).unwrap();
                hits.push((strand, hit.target, score));
                Ok::<_, Error>(())
            })
            .unwrap();
            let expected = expected.map(|end| (0, end - query.len()..end, 0));
            assert_eq!(hits, expected.as_slice());
        }
    }

    #[test]
    fn clean_target_does_not_make_ambiguous_patterns_literal() {
        let text = b"ACGT";
        let span = 0..text.len();
        let mut target = dna::Target {
            text,
            clean: std::slice::from_ref(&span),
            max_n: Some(0.0),
        };
        check_exact(&target, b"ACGT", Some(4));
        check_exact(&target, b"AYGT", Some(4));
        check_exact(&target, b"ACGU", Some(4));
        target.max_n = None;
        check_exact(&target, b"AYGT", None);
    }

    #[test]
    fn clean_chunk_body_cannot_hide_an_n_in_the_left_overlap() {
        let mut text = vec![b'C'; CHUNK - 3];
        text.extend_from_slice(b"ANGT");
        // Leave some canonical bytes unclassified as well as the N itself.
        let mut clean: Vec<_> = (0..CHUNK).step_by(256).map(|i| i..i + 64).collect();
        clean.push(CHUNK - 1..text.len());
        let mut target = dna::Target {
            text: &text,
            clean: &clean,
            max_n: Some(0.25),
        };
        parallel(|| {
            check_exact(&target, b"AAGT", Some(CHUNK + 1));
            target.max_n = Some(0.24);
            check_exact(&target, b"AAGT", None);
        });
    }

    #[test]
    fn first_owned_end_can_use_the_entire_overlap() {
        let mut text = vec![b'X'; CHUNK - 6];
        text.extend_from_slice(b"ACGXTTA");
        parallel(|| {
            let target = literal(&text);
            assert!(contains(b"ACGTTA", None, &target, 1).unwrap());
            assert!(!contains(b"ACGTTA", None, &target, 0).unwrap());
            for mode in [Mode::All, Mode::Minima, Mode::Best] {
                let mut hits = Vec::new();
                visit(b"ACGTTA", None, &target, 1, mode, |_, end, score| {
                    let hit = target.traceback(b"ACGTTA", end, score).unwrap();
                    assert_eq!(hit.cigar(CigarFormat::Extended).to_string(), "3=1D3=");
                    hits.push((hit.target.start, hit.target.end));
                    Ok::<_, Error>(())
                })
                .unwrap();
                assert_eq!(hits, [(CHUNK - 6, CHUNK + 1)]);
            }
        });
    }

    #[test]
    fn shared_ends_are_emitted_only_once_in_reference_order() {
        let mut text = vec![b'N'; CHUNK - 4];
        text.extend_from_slice(b"ACGTACGT");
        parallel(|| {
            let mut ends = Vec::new();
            visit(b"ACGT", None, &literal(&text), 1, Mode::All, |_, end, _| {
                ends.push(end);
                Ok::<_, Error>(())
            })
            .unwrap();
            assert_eq!(ends, [CHUNK - 1, CHUNK, CHUNK + 1, CHUNK + 3, CHUNK + 4]);
        });
    }

    #[test]
    fn plateau_direction_survives_multiple_batches() {
        let mut text = vec![b'A'; 5 * CHUNK + 3];
        text[0] = b'C';
        parallel(|| {
            // CAA rises from an exact hit to a long plateau at one edit.
            // AAA descends to a plateau at zero that extends to EOF.
            for (query, expected) in [(b"CAA", 3), (b"AAA", text.len())] {
                let mut ends = Vec::new();
                visit(query, None, &literal(&text), 1, Mode::Minima, |_, end, _| {
                    ends.push(end);
                    Ok::<_, Error>(())
                })
                .unwrap();
                assert_eq!(ends, [expected]);
            }
        });
    }

    const QUERY: &[u8] = b"ACCTAATGCACGGAACTTGACGA";
    const REVERSE: &[u8] = b"TCGTCAAGTTCCGTGCATTAGGT";

    fn compare_strands(text: &[u8], k: usize, max_n: Option<f32>, clean: &[Range<usize>]) {
        for threads in [1, 2] {
            ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| {
                    for mode in [Mode::All, Mode::Minima, Mode::Best] {
                        let collect = |query: &[u8], reverse: Option<&[u8]>| {
                            let mut hits = Vec::new();
                            let target = dna::Target {
                                text,
                                clean: if reverse.is_some() { clean } else { &[] },
                                max_n,
                            };
                            visit(query, reverse, &target, k, mode, |strand, end, score| {
                                assert!(strand == 0 || (strand == 1 && reverse.is_some()));
                                hits.push((strand, end, score));
                                Ok::<_, Error>(())
                            })
                            .unwrap();
                            hits
                        };
                        let mut expected = collect(QUERY, None);
                        expected.extend(
                            collect(REVERSE, None)
                                .into_iter()
                                .map(|(_, end, score)| (1, end, score)),
                        );
                        if mode == Mode::Best {
                            expected.sort_by_key(|&(strand, end, score)| (score, strand, end));
                            expected.truncate(1);
                        }
                        assert_eq!(collect(QUERY, Some(REVERSE)), expected);
                    }
                });
        }
    }

    #[test]
    fn dense_reverse_runs_preserve_every_score_and_minimum() {
        for (n, k, gap, copies) in [(23, 10, 11, 256), (36, 12, 36, 200)] {
            let query = vec![b'A'; n];
            let reverse = vec![b'T'; n];
            let text = [reverse.as_slice(), &vec![b'C'; gap]].concat().repeat(copies);
            for mode in [Mode::All, Mode::Minima] {
                let mut got = Vec::new();
                visit(&query, Some(&reverse), &literal(&text), k, mode, |strand, end, score| {
                    got.push((strand, end, score));
                    Ok::<_, Error>(())
                }).unwrap();
                let radius = if mode == Mode::All { k } else { 0 };
                let expected: Vec<_> = (0..copies).flat_map(|i| {
                    let center = i * (n + gap) + n;
                    (center - radius..=center + radius).map(move |end| (1, end, center.abs_diff(end)))
                }).collect();
                assert_eq!(got, expected);
            }
        }
    }

    #[test]
    fn paired_chunks_preserve_strand_order_and_forward_ties() {
        let mut text = vec![b'C'; 3 * CHUNK + 256];
        // The first exact hit is reverse, right at a chunk boundary.
        text[CHUNK - REVERSE.len()..CHUNK].copy_from_slice(REVERSE);
        text[CHUNK + 50..CHUNK + 300].fill(b'N');
        text[CHUNK + 400..][..QUERY.len()].copy_from_slice(QUERY);
        text[CHUNK + 410] = b'N';
        text[CHUNK + 500..][..REVERSE.len()].copy_from_slice(REVERSE);
        text[CHUNK + 500] = b'Y';
        // A forward hit needs overlap from the ambiguous chunk, then a
        // reverse hit straddles the next two canonical chunks.
        text[2 * CHUNK + 1 - QUERY.len()..=2 * CHUNK].copy_from_slice(QUERY);
        text[3 * CHUNK - 8..][..REVERSE.len()].copy_from_slice(REVERSE);
        let clean = [0..CHUNK + 50, CHUNK + 501..text.len()];
        compare_strands(&text, 3, Some(0.05), &clean);
        compare_strands(&text, 6, Some(0.05), &clean);
        compare_strands(&text, 10, Some(0.05), &clean);
        compare_strands(&text, QUERY.len().div_ceil(2), Some(0.05), &clean);
        compare_strands(&text, 2, None, &[]);
    }

    #[test]
    fn paired_best_keeps_searching_after_a_forward_near_match() {
        let mut text = vec![b'C'; 5 * PROBE_CHUNK];
        text[..QUERY.len()].copy_from_slice(QUERY);
        text[10] = b'T';
        text.extend_from_slice(REVERSE);
        compare_strands(&text, 3, Some(0.0), &[]);
    }

    #[test]
    fn dense_reverse_fallback_never_replays_a_prefix_twice() {
        let mut text = REVERSE.repeat(DELAY_LIMIT + 1);
        text.resize(text.len() + CHUNK, b'C');
        text.extend_from_slice(QUERY);
        text.extend_from_slice(REVERSE);
        compare_strands(&text, 3, None, &[]);
    }

    #[test]
    fn failed_output_stops_even_with_more_ends_in_the_same_scan() {
        use std::io;
        let mut calls = 0;
        let err = visit(b"A", None, &literal(b"AAA"), 0, Mode::All, |_, _, _| {
            calls += 1;
            Err(io::Error::from(io::ErrorKind::BrokenPipe))
        })
        .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::BrokenPipe);
        assert_eq!(calls, 1);
    }
}
