use super::{Model, Workspace};
use crate::affine::{Alignment, Location, Mode::{self, EndsFree, Global, Infix, Prefix, Suffix}};
use crate::affine::tests::oracle::{Costs, check, check_global, global_score, optimum, replay};

// Exercise the kernel even on inputs that normal dispatch proves at the root.
fn compare(ws: &mut Workspace, q: &[u8], t: &[u8], costs: Costs<'_>, expected: usize) {
    let a = costs.aligner();
    let model = Model::new(&a).unwrap();
    let k = expected / a.unit;
    let saved = (ws.saved.capacity(), ws.history.capacity());
    assert_eq!(ws.compute::<false>(model, q, t, usize::MAX, usize::MAX), Ok(Some(k)));
    assert_eq!((ws.saved.capacity(), ws.history.capacity()), saved);
    if !q.is_empty() && !t.is_empty() && super::direct(q.len(), t.len()) {
        // Scoring normally integrates the right edge. Check the bottom
        // independently, particularly the last live lane of a short strip.
        let bottom = &ws.edges[q.len()..q.len() + t.len()];
        let score = model.gap(q.len()) + bottom.iter().map(|e| i64::from(e.delta)).sum::<i64>();
        assert_eq!(score as usize, k);
    }
    if k > 0 {
        assert_eq!(ws.compute::<true>(model, q, t, k - 1, usize::MAX), Ok(None));
    }
    assert_eq!(ws.compute::<true>(model, q, t, k, usize::MAX), Ok(Some(k)));
    let mut runs = Vec::new();
    let mut summary = ws.trace(model, super::Region::Global { prefix: 0, suffix: 0 }, q, t, k, Some(&mut runs)).unwrap();
    runs.reverse();
    summary.score *= a.unit;
    let path = Alignment { query: 0..q.len(), target: 0..t.len(), score: expected, runs };
    assert_eq!(replay(q, t, Global, costs, &path), summary);
}

const TARIFFS: &[Costs<'_>] = &[
    Costs { mismatch: 1, gaps: &[(0, 1)] },
    Costs { mismatch: 6, gaps: &[(4, 3)] },
    Costs { mismatch: 127, gaps: &[(0, 3), (6, 1)] },
    Costs { mismatch: 4, gaps: &[(20, 3), (0, 1)] },
    Costs { mismatch: 6, gaps: &[(4, 3), (24, 2)] },
    Costs { mismatch: 12, gaps: &[(48, 4), (8, 6)] },
    Costs { mismatch: 127, gaps: &[(0, 63), (63, 1)] },
    Costs { mismatch: 127, gaps: &[(125, 1), (0, 1)] },
    Costs { mismatch: 128, gaps: &[(0, 1)] },
];

#[test]
fn binary_pairs_and_byte_limits() {
    let mut ws = Workspace::default();
    let words: Vec<_> = (1..32u32).map(|k| {
        (0..k.ilog2()).map(|bit| if k >> bit & 1 == 0 { 0 } else { 255 }).collect::<Vec<_>>()
    }).collect();
    for &costs in TARIFFS {
        for q in &words {
            for t in &words {
                let price = optimum(q, t, Global, costs).unwrap().score;
                assert_eq!(global_score(q, t, costs), price);
                compare(&mut ws, q, t, costs, price);
            }
        }
    }
    for costs in [
        Costs { mismatch: 127, gaps: &[(0, 63), (64, 1)] },
        Costs { mismatch: 128, gaps: &[(63, 1)] },
        Costs { mismatch: 128, gaps: &[(0, 1), (127, 1)] },
        Costs { mismatch: usize::MAX, gaps: &[(usize::MAX, 1), (0, 1)] },
    ] {
        assert!(Model::new(&costs.aligner()).is_none());
    }
}

#[test]
fn clipped_mismatches_still_lose_to_opposing_gaps() {
    // The two starts sum to 127. At 126 the diagonal really ties;
    // clipping a dearer mismatch to 126 would invent an optimal run.
    let mut ws = Workspace::default();
    for scale in [1, usize::MAX / 128] {
        for mismatch in [125, 126, 127, 128] {
            let costs = Costs {
                mismatch: mismatch * scale, gaps: &[(0, 63 * scale), (63 * scale, scale)],
            };
            let mut a = costs.aligner();
            assert_eq!((a.unit, a.mismatch), (scale, mismatch));
            compare(&mut ws, b"a", b"b", costs, mismatch.min(126) * scale);
            check(&mut a, b"a", b"b", Global, costs);
            // Two length-two gaps cost 130 units, too much at the large scale.
            check(&mut a, b"aa", b"bb", Global, costs);
        }
    }
}

#[test]
fn large_mismatches_do_not_wrap_shortcuts_or_forecasts() {
    let q = b"0123456789abcdef";
    let mut ws = Workspace::default();
    for costs in [
        Costs { mismatch: u32::MAX as usize, gaps: &[(5, 1)] },
        Costs { mismatch: usize::MAX / 2 + 1, gaps: &[(5, 1)] },
        Costs { mismatch: usize::MAX, gaps: &[(4, 3), (24, 2)] },
    ] {
        let mut a = costs.aligner();
        // Repeated charges, then two bytes of drift with and without
        // a split placement of the mandatory gap.
        for t in [&[255; 16][..], &[255; 18], b"_0123456789abcdef_"] {
            compare(&mut ws, q, t, costs, optimum(q, t, Global, costs).unwrap().score);
            check(&mut a, q, t, Global, costs);
            check(&mut a, t, q, Global, costs);
        }
    }
}

#[test]
fn neighboring_strips_and_partial_lanes() {
    let mut ws = Workspace::default();
    let mut state = 0x7da6_60edu32;
    let mut bytes = |n, mask| (0..n).map(|_| {
        state ^= state << 13;
        state ^= state >> 17;
        state ^= state << 5;
        state as u8 & mask
    }).collect::<Vec<_>>();
    for &costs in TARIFFS {
        for (i, n) in [1, 2, 7, 8, 9, 15, 16, 17, 31, 32, 33, 47, 63, 64, 65].into_iter().enumerate() {
            let mask = [0xff, 3, 1][i % 3];
            let q = bytes(n, mask);
            let t = bytes((i * 19) % 69 + 1, mask);
            let score = optimum(&q, &t, Global, costs).unwrap().score;
            compare(&mut ws, &q, &t, costs, score);
            compare(&mut ws, &t, &q, costs, score);
        }
    }
}

#[test]
fn wrapped_direct_history_across_strips_and_price_limits() {
    // This is about the full rectangle's history, so don't restrict it.
    super::corridor::DISABLED.set(true);
    let mut ws = Workspace::default();
    // Uneven strip tails and gaps on both sides of the diagonal. Even
    // H(1,1) - H(0,1) is negative, and later prices wrap many times.
    let q: Vec<_> = (0..223).map(|i| ((i * 17 + i / 3) % 251) as u8).collect();
    let mut t = q.clone();
    for i in (5..t.len()).step_by(7) { t[i] = 255; }
    t.splice(47..47, [253; 23]);
    t.drain(164..175);

    // Include a tie at 2u, losing prices that would alias a possible
    // step, and a return to packed storage after a byte history.
    for (mismatch, open) in [(4, 5), (3, 5), (14, 6), (15, 6), (16, 6), (17, 6), (128, 6), (1, 7), (2, 5)] {
        let costs = Costs { mismatch, gaps: &[(open, 1)] };
        let mut a = costs.aligner();
        for (q, t) in [(&q, &t), (&t, &q)] {
            let score = global_score(q, t, costs);
            let packed = super::W == 32 && open < 7;
            assert_eq!(Model::new(&a).unwrap().packed(), packed);
            let vectors = super::kernel::vectors(q.len(), t.len());
            let needed = if packed { vectors.div_ceil(2) } else { vectors };
            let retained = ws.history.len();
            compare(&mut ws, q, t, costs, score);
            assert_eq!(ws.history.len(), retained.max(needed));
            if packed && retained == 0 {
                assert!(ws.history.capacity() * super::W < q.len() * t.len());
            }
            check_global(&mut a, q, t, costs);
            let path = a.align(q, t, Global).unwrap();
            let summary = replay(q, t, Global, costs, &path);
            let loose = 2 * score + 1;
            assert_eq!(a.summary_at_most(q, t, Global, loose), Ok(Some(summary)));
            assert_eq!(a.align_at_most(q, t, Global, loose), Ok(Some(path)));
        }
    }
}

#[test]
fn losing_mismatch_cannot_wrap_to_a_diagonal_tie() {
    // H(1,2) = H(0,1) = 1, but (1,2) ends in a gap.
    let mut ws = Workspace::default();
    for mismatch in [16, 32, 64] {
        compare(&mut ws, &[0], &[0, 1], Costs { mismatch, gaps: &[(0, 1)] }, 1);
    }
}

#[test]
fn paid_gaps_cross_tiles_in_both_directions() {
    let mut ws = Workspace::default();
    let q = [0; 1105];
    for &costs in TARIFFS {
        for n in [255, 256, 257, 801] {
            let mut t = q.to_vec();
            t.splice(248..248, std::iter::repeat_n(3, n));
            compare(&mut ws, &q, &t, costs, costs.gap(n));
            compare(&mut ws, &t, &q, costs, costs.gap(n));
        }
    }
    // A substitution costs more than two opposing single-byte gaps.
    let costs = TARIFFS[2];
    compare(&mut ws, &q, &[255; 1108], costs, costs.gap(q.len()) + costs.gap(1108));
    compare(&mut ws, b"", b"x", costs, costs.gap(1));
}

// Two paths cost the same. Inside a tile the trace takes the shorter last
// gap. With the edge of a tile one byte before the corner it first follows
// the longer one, which is already open there. A deliberate change to these
// rules may change the scripts below, but not what they cost.
#[test]
fn an_open_gap_goes_first_at_the_edge_of_a_tile() {
    const EDGE: usize = 5 * super::TILE;
    let ties = [
        (b"0010".as_slice(), b"111001".as_slice(), 11, "3D3=1I", "2X2=2D"),
        (b"110021", b"02110", 13, "3I3=2D", "2D3=3I"),
    ];
    let mut ws = Workspace::default();
    for gaps in [[(1, 2), (3, 1)], [(3, 1), (1, 2)]] {
        let costs = Costs { mismatch: 2, gaps: &gaps };
        let model = Model::new(&costs.aligner()).unwrap();
        for (a, b, score, inside, across) in ties {
            for shift in 0..5 {
                // The first bytes differ, so that nothing is trimmed.
                let len = EDGE - 8 + shift;
                let q = [b"x", vec![b'A'; len].as_slice(), a].concat();
                let t = [b"y", vec![b'A'; len].as_slice(), b].concat();
                assert!(!super::direct(q.len(), t.len()));
                assert_eq!(global_score(&q, &t, costs), score);
                ws.begin_global();
                ws.load(&t).unwrap();
                super::grow(&mut ws.edges, super::TILE + t.len() + super::PAD).unwrap();
                assert_eq!(ws.banded::<true>(model, &q, &t, 100), Ok(score as i64));
                let mut runs = Vec::new();
                let region = super::Region::Global { prefix: 0, suffix: 0 };
                let summary = ws.trace(model, region, &q, &t, score, Some(&mut runs)).unwrap();
                runs.reverse();
                let path = Alignment { query: 0..q.len(), target: 0..t.len(), score, runs };
                assert_eq!(replay(&q, &t, Global, costs, &path), summary);
                let edge = (len + a.len().max(b.len())) == EDGE;
                let script = path.cigar(crate::CigarFormat::Extended).to_string();
                assert!(script.ends_with(if edge { across } else { inside }), "{shift} {script}");
            }
        }
    }
}

#[test]
fn a_cutoff_keeps_the_path_that_a_tile_edge_picked() {
    if !super::SIMD { return; }
    let costs = Costs { mismatch: 2, gaps: &[(1, 2), (3, 1)] };
    let mut state = 1;
    let mut below = |n: usize| {
        state = (state * 48_271) % 0x7fff_ffff_u64;
        state as usize % n
    };
    let mut reused = costs.aligner();
    for (len, last) in [(1274, "2X2=2D"), (1275, "3D3=1I"), (2042, "2X2=2D")] {
        // Enough changes to need tiles, then matches before the tie.
        let mut q = vec![b'x'];
        q.extend((0..len).map(|_| b"ACGT"[below(4)]));
        let mut t = q.clone();
        t[0] = b'y';
        for b in &mut t[1..len - 40] { if below(5) < 2 { *b = b"ACGT"[below(4)]; } }
        q.extend(b"0010");
        t.extend(b"111001");
        let path = costs.aligner().align(&q, &t, Global).unwrap();
        assert_eq!(path.score, global_score(&q, &t, costs));
        let script = path.cigar(crate::CigarFormat::Extended).to_string();
        assert!(script.ends_with(last), "{len} no longer reaches the edge of a tile: {script}");
        let summary = replay(&q, &t, Global, costs, &path);
        assert_eq!(costs.aligner().align_at_most(&q, &t, Global, path.score - 1), Ok(None));
        for k in [path.score, path.score + 1, 2 * path.score, 4 * path.score, usize::MAX] {
            for a in [&mut costs.aligner(), &mut reused] {
                assert_eq!(a.align_at_most(&q, &t, Global, k).unwrap().as_ref(), Some(&path));
                assert_eq!(a.summary_at_most(&q, &t, Global, k).unwrap().as_ref(), Some(&summary));
            }
        }
    }
}

#[test]
fn tight_cutoff_preserves_tied_gaps_after_a_long_shift() {
    // The first and last substitutions prevent cancellation. Opposing
    // shifts exceed the fast script's reach, even though a cheap path
    // exists. Each gap can slide within a repeated byte run: a rolling
    // search that establishes affordability must not choose either gap.
    let costs = Costs { mismatch: 3, gaps: &[(5, 1)] };
    let mut a = costs.aligner();
    let mut q: Vec<_> = (0..321).map(|i| (i % 239) as u8).collect();
    q[42..72].fill(240);
    q[258..281].fill(241);
    let mut t = [&q[..42], &q[59..258], &[241; 17], &q[258..]].concat();
    t[0] = 252;
    t[320] = 253;
    for (q, t) in [(&q, &t), (&t, &q)] {
        check_global(&mut a, q, t, costs);
        let path = a.align(q, t, Global).unwrap();
        let summary = replay(q, t, Global, costs, &path);
        for budget in [path.score * 2, path.score * 4, usize::MAX] {
            assert_eq!(a.summary_at_most(q, t, Global, budget).unwrap().as_ref(), Some(&summary));
            assert_eq!(a.align_at_most(q, t, Global, budget).unwrap().as_ref(), Some(&path));
        }
    }
}

#[test]
fn expensive_middle_after_a_cheap_start_then_reuse() {
    let q: Vec<_> = (0..1071).map(|i| ((i * 73 + i / 29) % 211) as u8).collect();
    let mut t = q.clone();
    t[0] = 255;
    t[370..981].fill(254);
    t[1070] = 255;
    t.splice(611..617, [1, 0, 128]);
    for &costs in &[TARIFFS[1], TARIFFS[4]] {
        let mut a = costs.aligner();
        let price = global_score(&q, &t, costs);
        assert_eq!(a.score(&q, &t, Global), Ok(price));
        assert!(a.workspace.grid.saved.is_empty() && a.workspace.grid.history.is_empty());
        assert_eq!(a.score_at_most(&q, &t, Global, 72), Ok(None));
        check_global(&mut a, &q, &t, costs);
        if cfg!(any(
            all(target_arch = "aarch64", target_feature = "neon"),
            all(target_arch = "x86_64", target_feature = "sse2"),
        )) {
            // A subsequent locate can clear the live checkpoints.
            let path = a.align(&q, &t, Global).unwrap();
            assert_eq!(path.score, price);
            assert!(!a.workspace.grid.saved.is_empty());
            assert!(a.workspace.grid.history.len() < q.len() * t.len() / super::W);
        }
        check(&mut a, b"\x80a", b"a\x80", Global, costs);
        check(&mut a, b"abc", b"abc", Global, costs);
    }
}

#[test]
fn displaced_middle_and_a_false_pilot_match() {
    let mut state = 0xa322_716du32;
    let q: Vec<_> = (0..2197).map(|_| {
        state ^= state << 13;
        state ^= state >> 17;
        state ^= state << 5;
        state as u8
    }).collect();
    let mut t = [&q[..439], &[255; 161], &q[439..1527], &q[1688..]].concat();
    t[0] ^= 1;
    t[2196] ^= 1;

    let mut ws = Workspace::default();
    let costs = TARIFFS[4];
    for decoy in [false, true] {
        if decoy {
            // This sampled word is outside the diagonal pilot. Matching
            // it would force a needless excursion in the opposite direction.
            t[57..73].copy_from_slice(&q[512..528]);
        }
        let expected = global_score(&q, &t, costs);
        let mut a = costs.aligner();
        let model = Model::new(&a).unwrap();
        for (q, t) in [(&q, &t), (&t, &q)] {
            compare(&mut ws, q, t, costs, expected);
            for k in [expected - 1, expected, expected + 1] {
                let result = (k >= expected).then_some(expected);
                assert_eq!(ws.compute::<false>(model, q, t, k, usize::MAX), Ok(result));
            }
            let path = a.align(q, t, Global).unwrap();
            assert_eq!(path.score, expected);
            assert_eq!(a.align_at_most(q, t, Global, expected).unwrap().as_ref(), Some(&path));
            assert_eq!(a.summary(q, t, Global).unwrap(), replay(q, t, Global, costs, &path));
        }
    }
}

#[test]
fn cheap_shift_can_finish_inside_a_trial() {
    let costs = TARIFFS[4];
    let q: Vec<_> = (0..601).map(|i| ((i * 19 + i / 31) % 251) as u8).collect();
    let mut t = [&q[..147], &[255; 5], &q[147..448], &q[453..]].concat();
    t[0] = 254;
    t[600] = 254;
    let mut a = costs.aligner();
    check_global(&mut a, &q, &t, costs);
    // A caller's small budget can end before the trial's own ceiling.
    assert_eq!(a.align_at_most(&q, &t, Global, 20), Ok(None));
    assert_eq!(a.align(&q, &t, Global).unwrap().score, 50);
}

#[test]
fn competing_splits_of_the_mandatory_gap() {
    for costs in [
        TARIFFS[1], TARIFFS[4], Costs { mismatch: 10, gaps: &[(7, 4), (21, 1)] },
        Costs { mismatch: 6, gaps: &[(4, 3), (4, 3)] }, Costs { mismatch: 7, gaps: &[(0, 3)] },
    ] {
        let mut a = costs.aligner();
        for gap in [2, 3, 4, 19, 20, 21, 37] {
            let short = b"aaaabaaaaa";
            let mut t = [b"x", short.as_slice(), &vec![b'y'; gap - 1]].concat();
            for i in [0, 1, 5, 9, gap + 9] {
                t[i] = b'a';
                check(&mut a, short, &t, Global, costs);
                check(&mut a, &t, short, Global, costs);
            }
        }
    }
}

#[test]
fn free_word_screen_preserves_density_and_cutoff() {
    // Literal bytes, a displaced first word, incomplete last word,
    // both parities and every subset of the remaining words.
    for n in 6..=10 {
        let a: Vec<u8> = (0..8 * n + 5).map(|i| (i ^ 0x80) as u8).collect();
        for mask in 0..1usize << n {
            let mut b = vec![0xff; 13];
            b.extend_from_slice(&a);
            for i in 0..n {
                if mask >> i & 1 == 0 { b[13 + 8 * i] ^= 0x80; }
            }
            let (missing, words) = super::disjoint(&a, &b);
            let cutoff = (n / 2) * 9;
            let skip = super::skip_index(&a, &b, 9, cutoff);
            assert_eq!(skip, mask & 1 != 0 && 2 * mask.count_ones() as usize >= n);
            assert!(!super::skip_index(&a, &b, 9, cutoff - 1));
            if skip {
                assert!(2 * missing <= words && 9 * missing <= cutoff);
            }
        }
    }
}

#[test]
fn free_axes_and_competing_endpoints() {
    let mut ws = Workspace::default();
    let words: Vec<_> = (2..16u32).map(|k| {
        (0..k.ilog2()).map(|bit| if k >> bit & 1 == 0 { 0 } else { 255 }).collect::<Vec<_>>()
    }).collect();
    for costs in [
        TARIFFS[0], TARIFFS[2], TARIFFS[5], TARIFFS[6], Costs { mismatch: usize::MAX, ..TARIFFS[6] },
    ] {
        let a = costs.aligner();
        let model = Model::new(&a).unwrap();
        for q in &words {
            for t in &words {
                let (n, m) = (q.len(), t.len());
                let rev = |w: &[u8]| w.iter().copied().rev().collect::<Vec<_>>();
                let (rq, rt) = (rev(q), rev(t));
                for limits @ [qp, qs, tp, ts] in [
                    [0, 0, 0, m], [0, 0, m, 0], [0, 0, m, m], [n, n, m, m],
                    [n, 0, 0, m], [1, 1, 1, 1], [n / 2, n - 1, m - 1, m / 2],
                ] {
                    let mode = EndsFree {
                        query_prefix: qp, query_suffix: qs, target_prefix: tp, target_suffix: ts,
                    };
                    let expected = optimum(q, t, mode, costs).unwrap();
                    let end = [expected.query.end, expected.target.end];
                    let hit = (expected.score / a.unit, end[0], end[1]);
                    assert_eq!(ws.free::<false, true>(model, &rq, &rt, limits), Ok(hit));
                    assert_eq!(ws.free::<true, false>(model, q, t, limits), Ok(hit));
                    let region = super::Region::Free { starts: [qp, tp], end };
                    let mut runs = Vec::new();
                    let mut summary = ws.trace(model, region, q, t, hit.0, Some(&mut runs)).unwrap();
                    runs.reverse();
                    summary.score *= a.unit;
                    let path = Alignment {
                        query: summary.query.clone(), target: summary.target.clone(),
                        score: expected.score, runs,
                    };
                    assert_eq!(replay(q, t, mode, costs, &path), summary);
                }
            }
        }
    }
}

#[test]
fn free_end_checkpoints_and_reverse_locations() {
    fn exercise(costs: Costs<'_>, mode: Mode, m: usize, expected: Location) {
        let q = [0; 1057];
        let t = vec![255; m];
        let mut a = costs.aligner();
        let k = expected.score;
        assert_eq!(a.score(&q, &t, mode), Ok(k));
        assert_eq!(a.locate(&q, &t, mode), Ok(expected.clone()));
        assert!(a.workspace.grid.saved.is_empty() && a.workspace.grid.history.is_empty());
        assert_eq!(a.align_at_most(&q, &t, mode, k - 1), Ok(None));
        let path = a.align(&q, &t, mode).unwrap();
        assert_eq!((path.score, path.query.end, path.target.end), (k, expected.query.end, expected.target.end));
        let summary = replay(&q, &t, mode, costs, &path);
        for limit in [k, k + 1] {
            assert_eq!(a.locate_at_most(&q, &t, mode, limit).unwrap().as_ref(), Some(&expected));
            assert_eq!(a.align_at_most(&q, &t, mode, limit).unwrap().as_ref(), Some(&path));
            assert_eq!(a.summary_at_most(&q, &t, mode, limit).unwrap().as_ref(), Some(&summary));
        }
        check(&mut a, b"ab", b"ba", Infix, costs);
    }
    let costs = Costs { mismatch: 1, gaps: &[(0, 3)] };
    for mode in [Prefix, Infix, Suffix] {
        let start = if mode == Suffix { 64 } else { 0 };
        exercise(costs, mode, 1121, Location { query: 0..1057, target: start..start + 1057, score: 1057 });
    }
    // Two opposing gaps beat every pairing. Skip 37 target bytes on
    // each side to win both tie breaks in locate.
    let mode = EndsFree { query_prefix: 37, query_suffix: 37, target_prefix: 37, target_suffix: 37 };
    for costs in [TARIFFS[2], Costs { mismatch: usize::MAX, ..TARIFFS[2] }] {
        exercise(costs, mode, 1057, Location { query: 0..1057, target: 37..1020, score: 2052 });
    }
}

#[test]
fn certified_edges_with_a_shift_and_an_open_gap() {
    // Both suffix tables are active. Leave a tile in an expensive gap,
    // catch up after a long match, then pay for a dense divergent tail.
    let mut rng = 0x8549_79ddu32;
    let q: Vec<_> = (0..2113).map(|_| {
        rng ^= rng << 13;
        rng ^= rng >> 17;
        rng ^= rng << 5;
        (rng & 63) as u8
    }).collect();
    let mut t = q.clone();
    t.splice(240..240, std::iter::repeat_n(254, 298));
    t.drain(1331..1588);
    t[0] ^= 128;
    for b in t[1692..].iter_mut().step_by(5) { *b ^= 128; }

    let mut ws = Workspace::default();
    for costs in [TARIFFS[4], Costs { mismatch: 128, ..TARIFFS[4] }] {
        let k = global_score(&q, &t, costs);
        let model = Model::new(&costs.aligner()).unwrap();
        for (q, t) in [(&q, &t), (&t, &q)] {
            assert_eq!(ws.compute::<false>(model, q, t, k - 1, usize::MAX), Ok(None));
            assert_eq!(ws.compute::<false>(model, q, t, k, usize::MAX), Ok(Some(k)));
            let rest = super::floors::Rest::missing(model, q, t, super::TILE, model.band(q.len(), t.len(), k as i64)).unwrap();
            assert!((1..q.len()).step_by(super::TILE).any(|i| rest.down(i / super::TILE) > 0 || rest.across(i) > 0));
            assert_eq!(ws.compute::<true>(model, q, t, k + 1, k), Ok(Some(k)));
            let mut runs = Vec::new();
            let region = super::Region::Global { prefix: 0, suffix: 0 };
            let summary = ws.trace(model, region, q, t, k, Some(&mut runs)).unwrap();
            runs.reverse();
            let path = Alignment { score: k, query: 0..q.len(), target: 0..t.len(), runs };
            assert_eq!(replay(q, t, Global, costs, &path), summary);
        }
    }
}

// A pilot need not contain any unrestricted optimum. Opening a gap
// on the first forbidden axis cell saves one unit here, but leaves
// no attaining predecessor inside the band at the other wall.
#[test]
fn pilot_axes_stop_at_both_walls() {
    let costs = Costs { mismatch: 4, gaps: &[(6, 2), (24, 1)] };
    let model = Model::new(&costs.aligner()).unwrap();
    let mut ws = Workspace::default();
    let width = 2 * super::W;
    for (n, m, left) in [(7, width, 6), (width, 8, width - 8)] {
        let (q, t) = (vec![1; n], vec![2; m]);
        let band = super::corridor::Band::new(left, width - 1 - left);
        let k = global_score(&q, &t, costs) + 1;
        assert_eq!(ws.slide::<false>(model, &q, &t, band), Ok(k as i64));
        assert_eq!(ws.slide::<true>(model, &q, &t, band), Ok(k as i64));
        let mut runs = Vec::new();
        let region = super::Region::Global { prefix: 0, suffix: 0 };
        let summary = ws.trace(model, region, &q, &t, k, Some(&mut runs)).unwrap();
        runs.reverse();
        let path = Alignment { query: 0..n, target: 0..m, score: k, runs };
        assert_eq!(replay(&q, &t, Global, costs, &path), summary);
    }
}

#[test]
fn pilot_axes_with_opposing_gaps() {
    let costs = Costs { mismatch: 4, gaps: &[(24, 1), (6, 2)] };
    let mut seed = 1u32;
    let mut q = [0; 384];
    for b in &mut q {
        seed ^= seed << 13;
        seed ^= seed >> 17;
        seed ^= seed << 5;
        *b = (seed >> 24) as u8;
    }
    let mut t = q;
    q[..145].fill(1);
    t[..145].fill(2);
    t[383] ^= 1;
    let mut a = costs.aligner();
    check_global(&mut a, &q, &t, costs);
    check_global(&mut a, &t, &q, costs);
}

// Every affordable price must give the unrestricted answer and script,
// including ties. Walls move with the strip, so sweep displacements,
// partial strips and slack between the price and the optimum.
#[test]
fn restricted_strips_keep_the_full_script() {
    let mut seed = 0x2545_f491_4f6c_dd1du64;
    let mut next = |n: u64| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed % n
    };
    let (mut full, mut thin) = (Workspace::default(), Workspace::default());
    let (mut used, mut total) = (0, 0);
    // The scalar comparison is slow without optimization.
    for round in 0..if cfg!(debug_assertions) { 600 } else { 6000 } {
        let costs = TARIFFS[round % TARIFFS.len()];
        let a = costs.aligner();
        let model = Model::new(&a).unwrap();
        let letters = [2, 4][next(2) as usize];
        let n = 1 + next(if round % 7 == 0 { 700 } else { 260 }) as usize;
        let q: Vec<u8> = (0..n).map(|_| b"ACGT"[next(letters) as usize]).collect();
        let rate = [0, 20, 60, 120, 250][next(5) as usize];
        let mut t = Vec::new();
        for &b in &q {
            match next(1000) {
                x if x < rate => t.push(b"ACGT"[next(letters) as usize]),
                x if x < 3 * rate / 2 => {}
                x if x < 2 * rate => t.extend([b, b"ACGT"[next(letters) as usize]]),
                _ => t.push(b),
            }
        }
        if next(3) == 0 {
            let at = next(t.len() as u64 + 1) as usize;
            let len = next(40) as usize;
            if next(2) == 0 { t.drain(at..(at + len).min(t.len())); } else {
                t.splice(at..at, (0..len).map(|k| b"ACGT"[k % letters as usize]));
            }
        }
        if t.is_empty() { continue; }
        let region = || super::Region::Global { prefix: 0, suffix: 0 };
        let trace = |ws: &mut Workspace, k| {
            let mut runs = Vec::new();
            let summary = ws.trace(model, region(), &q, &t, k, Some(&mut runs)).unwrap();
            (summary, runs)
        };
        super::corridor::DISABLED.set(true);
        let k = full.compute::<true>(model, &q, &t, usize::MAX, usize::MAX).unwrap().unwrap();
        let path = trace(&mut full, k);
        super::corridor::DISABLED.set(false);
        for slack in [0, 1, next(40) as usize, k / 4, k] {
            total += 1;
            assert_eq!(thin.compute::<false>(model, &q, &t, usize::MAX, k + slack), Ok(Some(k)));
            assert_eq!(thin.compute::<true>(model, &q, &t, usize::MAX, k + slack), Ok(Some(k)));
            used += usize::from(thin.band.active());
            assert_eq!(trace(&mut thin, k), path, "{costs:?} {slack} {q:?} {t:?}");
        }
        if k > 0 { assert_eq!(thin.compute::<true>(model, &q, &t, k - 1, usize::MAX), Ok(None)); }
        assert_eq!(thin.compute::<true>(model, &q, &t, usize::MAX, usize::MAX), Ok(Some(k)));
        assert_eq!(trace(&mut thin, k), path);
    }
    // A tiled path right after a restricted one, in the same workspace.
    let q: Vec<u8> = (0..1500).map(|_| b"ACGT"[next(4) as usize]).collect();
    let mut t = q.clone();
    for i in (7..1500).step_by(19) { t[i] = b'N'; }
    let costs = TARIFFS[4];
    let model = Model::new(&costs.aligner()).unwrap();
    let k = global_score(&q[..200], &t[..200], costs);
    assert_eq!(thin.compute::<true>(model, &q[..200], &t[..200], k, k), Ok(Some(k)));
    assert!(thin.band.active());
    compare(&mut thin, &q, &t, costs, global_score(&q, &t, costs));
    eprintln!("restricted {used} of {total}");
    assert!(used > total / 5);
}
