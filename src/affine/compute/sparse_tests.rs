use super::{Gap, Mode, Scoring, Search};
use crate::affine::tests::oracle::{Costs, check_global};

#[test]
fn global_price_tables_keep_singletrack_predecessors() {
    use super::{Goal, Path};
    use crate::affine::tests::oracle::global_score;
    // Recover disables the optional table. Compare the entire sequence
    // of emitted runs against the original search in the same workspace.
    let q: Vec<_> = (0..67).map(|i| [0, 0, 1, 255][(i * 13 + i / 7) % 4]).collect();
    let mut changed = q.clone();
    changed[1..57].fill(254);
    let mut tables = 0;
    for (x, pieces) in [(31, [(3, 41), (71, 24)]), (88, [(71, 24), (3, 41)]),
                        (129, [(0, 65), (88, 3)]), (99, [(5, 3), (81, 1)])] {
        let costs = Costs { mismatch: x, gaps: &pieces };
        let mut a = costs.aligner();
        assert_eq!(a.unit, 1);
        let gaps = pieces.map(|(open, extend)| Gap { open, extend });
        for v in [&changed[..], &[255; 61], &[254; 84], &q[3..]] {
            for (u, w) in [(&q[..], v), (v, &q[..])] {
                let d = global_score(u, w, costs);
                let s = Search::new(u, w, Mode::Global).unwrap();
                let scoring = Scoring::new(x, gaps, d + 700);
                assert!(s.table_budget::<2, i16>(&scoring) > 0);
                let old = Search { goal: Goal::Recover, ..s };
                let hit = a.workspace.run::<2, true, false>(&old, scoring, d).unwrap().unwrap();
                let mut expected = Vec::new();
                let summary = a.trace(u, w, hit, Some(&mut expected)).unwrap();
                assert_eq!(summary.score, d);
                assert!(a.workspace.run::<2, true, false>(&s, scoring, d - 1).unwrap().is_none());
                for k in [d, d + 700] {
                    let h = a.workspace.run::<2, true, false>(&s, scoring, k).unwrap().unwrap();
                    tables += usize::from(matches!(h.path, Path::Wavefront { prices: true, .. }));
                    let mut runs = Vec::new();
                    assert_eq!(a.trace(u, w, h, Some(&mut runs)).unwrap(), summary);
                    assert_eq!(runs, expected);
                }
            }
        }
    }
    assert!(tables > 0);
}

#[test]
fn global_price_tables_require_the_whole_rectangle_and_a_spare_sentinel() {
    let q = [1; 64];
    let gap = Gap { open: 65, extend: 1 };
    let eligible = |n, m, mode, x, k| {
        let search = Search::new(&q[..n], &q[..m], mode).unwrap();
        search.table_budget::<1, i16>(&Scoring::new(x, [gap], k)) != 0
    };
    assert!(eligible(32, 64, Mode::Global, 65535, 32766));
    assert!(!eligible(32, 64, Mode::Prefix, 65535, 32766));
    assert!(!eligible(31, 64, Mode::Global, 65535, 32766));
    assert!(!eligible(32, 64, Mode::Global, 65536, 32766));
    assert!(!eligible(32, 64, Mode::Global, 65535, 32767));
}

#[test]
fn sparse_trial_preserves_cutoffs_ties_and_reused_history() {
    let q: Vec<_> = (0..97).map(|i| (i % 19) as u8).collect();
    let mut t = q.clone();
    t.splice(60..60, [255; 96]);
    t.splice(27..27, [254; 64]);
    let costs = Costs { mismatch: 129, gaps: &[(0, 1)] };
    let mut aligner = costs.aligner();
    let scoring = Scoring::new(129, [Gap { open: 0, extend: 1 }], usize::MAX);
    let global = Search::new(&q, &t, Mode::Global).unwrap();
    assert_eq!(scoring.sparse_trial(&global, usize::MAX), Some(168));
    assert_eq!(scoring.sparse_trial(&global, 168), None);
    let free = Search::new(&q, &t, Mode::Prefix).unwrap();
    assert_eq!(scoring.sparse_trial(&free, usize::MAX), None);
    // Each absent query symbol needs two extra gap bytes. Four exhaust
    // the trial. Five require a full retry on a previously used workspace.
    for n in [4, 5, 1, 8, 2] {
        let mut missing = q.clone();
        missing[..n].fill(253);
        assert_eq!(aligner.score(&missing, &t, Mode::Global), Ok(160 + n * 2));
        check_global(&mut aligner, &missing, &t, costs);
        check_global(&mut aligner, &t, &missing, costs);
    }
}

#[test]
fn sparse_trial_accounts_for_the_cheaper_whole_gap() {
    let mut q = [0; 79];
    q[27] = 255;
    let t = [0; 241];
    for gaps in [&[(0, 3), (19, 1)], &[(19, 1), (0, 3)]] {
        let costs = Costs { mismatch: 128, gaps };
        let mut a = costs.aligner();
        check_global(&mut a, &q, &t, costs);
        check_global(&mut a, &t, &q, costs);
    }
    let huge = Scoring::new(usize::MAX, [Gap { open: 0, extend: usize::MAX }], usize::MAX);
    let global = Search::new(&q, &t, Mode::Global).unwrap();
    assert_eq!(huge.sparse_trial(&global, usize::MAX), None);
}

#[test]
fn sparse_storage_widens_after_the_last_representable_target() {
    use super::{TraceRows, Workspace};
    let mut work = Workspace::default();
    let max = i16::MAX as usize;
    // The last substitution would advance one past the stored target.
    // Reject it before narrowing. An extra query byte then opens a gap.
    for (n, compact) in [(max - 1, true), (max, true), (max + 1, false), (max, false)] {
        let q = vec![0; n + 1];
        let t = vec![0; n];
        let s = Search::new(&q, &t, Mode::Global).unwrap();
        let prices = Scoring::new(129, [Gap { open: 258, extend: 1 }], usize::MAX);
        assert!(work.run::<1, true, false>(&s, prices, 258).unwrap().is_none());
        let hit = work.run::<1, true, false>(&s, prices, 259).unwrap().unwrap();
        assert_eq!(hit.score, 259);
        assert_eq!(matches!(work.history(), TraceRows::Compact(_)), compact);
    }
}

#[test]
fn sparse_trace_keeps_wide_prices_separate_from_offsets() {
    let x = i16::MAX as usize + 2;
    let costs = Costs { mismatch: x, gaps: &[(x + 1, x - 1)] };
    let mut a = costs.aligner();
    for n in [32767, 32768, 32766] {
        let q = vec![0; n];
        let mut t = q.clone();
        t[0] = 255;
        t[n - 1] = 1;
        let path = a.align(&q, &t, Mode::Global).unwrap();
        assert_eq!(path.score, 2 * x);
        assert_eq!(a.summary(&q, &t, Mode::Global).unwrap().matches, n - 2);
        assert_eq!(a.align_at_most(&q, &t, Mode::Global, 2 * x), Ok(Some(path)));
        assert_eq!(a.align_at_most(&q, &t, Mode::Global, 2 * x - 1), Ok(None));
    }
}

#[test]
fn sparse_openings_can_exclude_every_gap_below_a_paired_script() {
    let x = 32769;
    let n = 32767;
    let q = vec![0; n];
    let mut t = q.clone();
    t[0] = 255;
    t[n - 1] = 1;
    // An unrestricted sparse search would retain a quadratic number
    // of reach cells for a gap that can never return to the diagonal.
    let mut a = Costs { mismatch: x, gaps: &[(x + 1, 1)] }.aligner();
    assert_eq!(a.score(&q, &t, Mode::Global), Ok(2 * x));
    assert_eq!(a.locate(&q, &t, Mode::Global).unwrap().score, 2 * x);
    assert_eq!(a.summary(&q, &t, Mode::Global).unwrap().matches, n - 2);
    let path = a.align(&q, &t, Mode::Global).unwrap();
    assert_eq!(a.align_at_most(&q, &t, Mode::Global, 2 * x), Ok(Some(path)));
    assert_eq!(a.align_at_most(&q, &t, Mode::Global, 2 * x - 1), Ok(None));
    assert_eq!(a.workspace.history_len(), 0);
}

#[test]
fn sparse_single_run_strict_price_and_ambiguous_cuts() {
    let q = b"aaaabbbaaaaabbabaaaaaab";
    for x in [1, 7, 64, 65, 127, 128] {
        for gaps in [&[(63, 1)][..], &[(64, 1)], &[(63, 5), (91, 1)], &[(91, 1), (63, 5)]] {
            let costs = Costs { mismatch: x, gaps };
            let mut a = costs.aligner();
            for d in [0, 1, 2, 6, 7, 8, 15] {
                let mut t = q.to_vec();
                t[0] = 255;
                t[q.len() - 1] = 254;
                t.splice(9..9, std::iter::repeat_n(b'a', d));
                for (u, v) in [(&q[..], t.as_slice()), (t.as_slice(), &q[..])] {
                    check_global(&mut a, u, v, costs);
                }
            }
        }
    }
}

#[test]
fn sparse_placement_handles_an_unrepresentable_rival() {
    let mut a = Costs { mismatch: usize::MAX, gaps: &[(usize::MAX, 1)] }.aligner();
    assert_eq!(a.align(&[0], &[1], Mode::Global).unwrap().score, usize::MAX);
    assert_eq!(a.score_at_most(&[0], &[1], Mode::Global, usize::MAX - 1), Ok(None));
    assert_eq!(a.align_at_most(&[0, 0], &[1, 1], Mode::Global, usize::MAX), Ok(None));
}
