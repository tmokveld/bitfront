//! Scalar batch slots and path replay shared with the differential fuzz targets.

use super::{
    affine_oracle::{self, Costs},
    local_oracle,
    unit::{self, Anchor},
};
use crate::{
    AlignmentStats, AlignmentSteps, Op, Run, Step,
    affine::{self, Gap, Mode},
    batch::{Alignment, Error, Location, Scoring},
    local,
};

pub type Score = Result<Option<usize>, Error>;

fn pieces(gap: Gap, second: Option<Gap>) -> [(usize, usize); 2] {
    [gap, second.unwrap_or(gap)].map(|g| (g.open, g.extend))
}

fn similarity(scoring: Scoring) -> [usize; 6] {
    match scoring {
        Scoring::Local { .. } => local_oracle::single_piece([2, 1, 0, 2]),
        Scoring::LocalAffine {
            reward,
            mismatch,
            gap,
            second_gap,
            ..
        } => {
            let [(o, e), (p, f)] = pieces(gap, second_gap);
            [reward, mismatch, o, e, p, f]
        }
        _ => unreachable!(),
    }
}

pub fn score(scoring: Scoring, q: &[u8], t: &[u8]) -> Score {
    match scoring {
        Scoring::Levenshtein { mode, max_distance } => {
            let d = match mode {
                Mode::Global => unit::scalar(q, t),
                Mode::Prefix => *unit::scalar_row(q, t).iter().min().unwrap(),
                Mode::Suffix => unit::scalar_from(q, t, vec![0; t.len() + 1])[t.len()],
                Mode::Infix => unit::scalar_infix(q, t),
                Mode::EndsFree { .. } => return Err(Error::InvalidMode),
            };
            Ok((d <= max_distance.unwrap_or(usize::MAX)).then_some(d))
        }
        Scoring::Affine {
            mode,
            mismatch,
            gap,
            second_gap,
            max_score,
        } => {
            if let Mode::EndsFree {
                query_prefix,
                query_suffix,
                target_prefix,
                target_suffix,
            } = mode
                && (query_prefix.max(query_suffix) > q.len()
                    || target_prefix.max(target_suffix) > t.len())
            {
                return Err(Error::Affine(affine::Error::InvalidFreeEnds));
            }
            let costs = Costs {
                mismatch,
                gaps: &pieces(gap, second_gap),
            };
            match affine_oracle::optimum(q, t, mode, costs) {
                Some(hit) => {
                    Ok((hit.score <= max_score.unwrap_or(usize::MAX)).then_some(hit.score))
                }
                None if max_score.is_some() => Ok(None),
                None => Err(Error::Affine(affine::Error::ScoreOverflow)),
            }
        }
        Scoring::Local { min_score } => {
            let best = local_oracle::smith_waterman(q, t);
            Ok((best >= min_score).then_some(best))
        }
        Scoring::LocalAffine { min_score, .. } => {
            let best = local_oracle::two_piece_score::<false>(q, t, similarity(scoring));
            let best = usize::try_from(best)
                .map_err(|_| Error::Local(local::AffineError::ScoreOverflow))?;
            Ok((best >= min_score).then_some(best))
        }
    }
}

// A location need not be the span picked by traceback. Check the selected
// rectangle globally, except where the affine oracle also knows the tie rule.
pub fn location(
    scoring: Scoring,
    q: &[u8],
    t: &[u8],
    expected: Score,
    hit: Result<Option<Location>, Error>,
) {
    let found = hit.map(|h| {
        h.map(|h| {
            let (x, y) = (&q[h.query.clone()], &t[h.target.clone()]);
            match scoring {
                Scoring::Levenshtein { mode, .. } => {
                    assert_eq!(h.query, 0..q.len());
                    if matches!(mode, Mode::Global | Mode::Prefix) {
                        assert_eq!(h.target.start, 0);
                    }
                    if matches!(mode, Mode::Global | Mode::Suffix) {
                        assert_eq!(h.target.end, t.len());
                    }
                    assert_eq!(unit::scalar(x, y), h.score);
                }
                Scoring::Affine {
                    mode,
                    mismatch,
                    gap,
                    second_gap,
                    ..
                } => {
                    let costs = Costs {
                        mismatch,
                        gaps: &pieces(gap, second_gap),
                    };
                    let best = affine_oracle::optimum(q, t, mode, costs).unwrap();
                    assert_eq!((h.query, h.target), (best.query, best.target));
                }
                Scoring::Local { .. } | Scoring::LocalAffine { .. } => {
                    if h.score == 0 {
                        assert_eq!((h.query, h.target), (0..0, 0..0));
                    }
                    assert_eq!(
                        local_oracle::two_piece_score::<true>(x, y, similarity(scoring)),
                        h.score as i128
                    );
                }
            }
            h.score
        })
    });
    assert_eq!(found, expected);
}

// Count one column at a time, including transitions between opposing gaps.
// Use bytes and consumed coordinates, not the path score or reported lengths.
pub fn columns(q: &[u8], t: &[u8], path: &Alignment) {
    let (mut i, mut j) = (path.query.start, path.target.start);
    let (mut matches, mut mismatches, mut insertions, mut deletions) = (0, 0, 0, 0);
    let (mut insertion_runs, mut deletion_runs, mut aligned_columns) = (0, 0, 0);
    let mut previous = None;
    let mut steps = path.steps();
    for &Run { op, len } in &path.runs {
        let (start_i, start_j) = (i, j);
        for _ in 0..len {
            match op {
                Op::Insert => {
                    insertion_runs += usize::from(previous != Some(op));
                    insertions += 1;
                    i += 1;
                }
                Op::Delete => {
                    deletion_runs += usize::from(previous != Some(op));
                    deletions += 1;
                    j += 1;
                }
                Op::Match | Op::Mismatch => {
                    if q[i] == t[j] {
                        matches += 1;
                    } else {
                        mismatches += 1;
                    }
                    i += 1;
                    j += 1;
                }
            }
            previous = Some(op);
            aligned_columns += 1;
        }
        assert_eq!(
            steps.next(),
            Some(Step {
                op,
                query: start_i..i,
                target: start_j..j
            })
        );
    }
    assert_eq!(steps.next(), None);
    assert_eq!((i, j), (path.query.end, path.target.end));
    let ratio = |n: usize, d: usize| (d != 0).then(|| n as f64 / d as f64);
    let expected = AlignmentStats {
        matches,
        mismatches,
        insertions,
        deletions,
        insertion_runs,
        deletion_runs,
        aligned_columns,
        edits: aligned_columns - matches,
        gap_opens: insertion_runs + deletion_runs,
        identity: ratio(matches, aligned_columns),
        query_coverage: ratio(i - path.query.start, q.len()),
        target_coverage: ratio(j - path.target.start, t.len()),
    };
    assert_eq!(
        AlignmentStats::from_runs(&path.runs, q.len(), t.len()),
        expected
    );
    assert_eq!(path.stats(q.len(), t.len()), expected);
}

pub fn replay(scoring: Scoring, q: &[u8], t: &[u8], path: Alignment) {
    columns(q, t, &path);
    // Move the owned runs into the existing per-model validators. They check
    // legal clipping, every aligned byte, coalescing and whole-gap prices.
    let Alignment {
        score,
        query,
        target,
        runs,
    } = path;
    match scoring {
        Scoring::Levenshtein { mode, .. } => {
            assert_eq!(query, 0..q.len());
            let anchor = match mode {
                Mode::Global => Anchor::Global,
                Mode::Prefix => Anchor::Prefix,
                Mode::Suffix => Anchor::Suffix,
                Mode::Infix => Anchor::Infix,
                Mode::EndsFree { .. } => unreachable!(),
            };
            unit::replay(
                anchor,
                q,
                t,
                &crate::Alignment {
                    score,
                    target,
                    runs,
                },
                score,
            );
        }
        Scoring::Affine {
            mode,
            mismatch,
            gap,
            second_gap,
            ..
        } => {
            let costs = Costs {
                mismatch,
                gaps: &pieces(gap, second_gap),
            };
            affine_oracle::replay(
                q,
                t,
                mode,
                costs,
                &affine::Alignment {
                    score,
                    query,
                    target,
                    runs,
                },
            );
        }
        Scoring::Local { .. } | Scoring::LocalAffine { .. } => {
            if score == 0 {
                assert_eq!((&query, &target), (&(0..0), &(0..0)));
            }
            local_oracle::replay_two_piece(
                &q[query],
                &t[target],
                similarity(scoring),
                score,
                runs.iter().map(|r| (r.op, r.len)),
            );
        }
    }
}

pub fn paths(
    scoring: Scoring,
    pairs: &[(&[u8], &[u8])],
    expected: &[Score],
    mut hits: impl Iterator<Item = Result<Option<Alignment>, Error>>,
) {
    assert_eq!(pairs.len(), expected.len());
    for (&(q, t), &best) in pairs.iter().zip(expected) {
        let hit = hits.next().expect("missing batch slot");
        let found = hit.map(|h| {
            h.map(|path| {
                let value = path.score;
                replay(scoring, q, t, path);
                value
            })
        });
        assert_eq!(
            found,
            best,
            "{scoring:?}, query length {}, target length {}",
            q.len(),
            t.len()
        );
    }
    assert!(hits.next().is_none(), "extra batch slot");
}
