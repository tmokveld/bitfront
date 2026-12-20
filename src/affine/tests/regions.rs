use super::*;

fn placement(
    a: &mut Aligner, q: &[u8], t: &[u8], costs: Costs, score: usize, target: Range<usize>,
) {
    let mode = Mode::Infix;
    let expected = Location { score, query: 0..q.len(), target };
    assert_eq!(a.score(q, t, mode), Ok(score));
    assert_eq!(a.locate(q, t, mode).unwrap(), expected);
    let path = a.align(q, t, mode).unwrap();
    assert_eq!((path.score, path.target.end), (score, expected.target.end));
    let summary = replay(q, t, mode, costs, &path);
    if score > 0 {
        assert_eq!(a.score_at_most(q, t, mode, score - 1), Ok(None));
        assert_eq!(a.locate_at_most(q, t, mode, score - 1), Ok(None));
        assert_eq!(a.align_at_most(q, t, mode, score - 1), Ok(None));
    }
    for k in [score, score + 1] {
        assert_eq!(a.score_at_most(q, t, mode, k), Ok(Some(score)));
        assert_eq!(a.locate_at_most(q, t, mode, k).unwrap().as_ref(), Some(&expected));
        assert_eq!(a.align_at_most(q, t, mode, k).unwrap().as_ref(), Some(&path));
        assert_eq!(a.summary_at_most(q, t, mode, k).unwrap().as_ref(), Some(&summary));
    }
}

#[test]
fn a_better_supported_late_hit_can_win_tie_or_lose() {
    let q: Vec<u8> = (0..128).collect();
    let mut t = [254; 2400];
    for costs in [WGS, DUAL] {
        let mut a = costs.aligner();
        for edits in [3, 4, 2, 0] {
            for start in [31, 991, 2055] { t[start..start + q.len()].copy_from_slice(&q); }
            // The middle copy loses just one seed. The rightmost decoy
            // loses two, so its failed trial can overwrite a winning trace.
            for i in 0..edits { t[31 + 16 * i + 1] = 255; }
            for i in [17, 18, 19] { t[991 + i] = 255; }
            for i in [17, 18, 33, 34] { t[2055 + i] = 255; }
            let start = if edits > 3 { 991 } else { 31 };
            placement(&mut a, &q, &t, costs, edits.min(3) * costs.mismatch, start..start + q.len());
        }
    }
}

#[test]
fn distant_seed_preserves_pinned_recovery_ties() {
    let anchor: Vec<_> = (128..=243).collect();
    let q = [b"0123456701234567##234567XYXZ".as_slice(), &anchor].concat();
    let pad: Vec<_> = (0..6230).flat_map(|i| [255, 255, 255, 255, 255, 255, 255, i as u8]).collect();
    let costs = Costs { mismatch: 8, gaps: &[(46, 1), (47, 1)] };
    let mut a = costs.aligner();
    // Both starts cost 64 and end at 144. A distant occurrence of the
    // last seed puts the enclosing band over budget, so pinned recovery
    // tries a radius of eight. Without it Singletrack prefers the 10I tie.
    for (tail, start, matches, cigar) in [
        (&anchor[100..], 2, 140, "16=2X8=2I116="),
        (&[255; 16][..], 10, 133, "16=10I1=1X116="),
    ] {
        let t = [b"67012345670123456701234567XY".as_slice(), &anchor, &pad, tail].concat();
        let path = a.align(&q, &t, Mode::Infix).unwrap();
        assert_eq!((path.score, &path.target), (64, &(start..144)));
        assert_eq!(path.cigar(CigarFormat::Extended).to_string(), cigar);
        let summary = replay(&q, &t, Mode::Infix, costs, &path);
        assert_eq!(summary.matches, matches);
        assert_eq!(a.summary(&q, &t, Mode::Infix).unwrap(), summary);
        for k in [64, 65] {
            assert_eq!(a.align_at_most(&q, &t, Mode::Infix, k).unwrap().as_ref(), Some(&path));
            assert_eq!(a.summary_at_most(&q, &t, Mode::Infix, k).unwrap().as_ref(), Some(&summary));
        }
        // With optional query flanks the original search always pinned
        // recovery here, even when only one region had any support.
        let mode = Mode::EndsFree {
            query_prefix: 1, target_prefix: t.len(), query_suffix: 1, target_suffix: t.len(),
        };
        let free = a.align(&q, &t, mode).unwrap();
        assert_eq!((free.score, &free.target), (64, &(2..144)));
        assert_eq!(free.cigar(CigarFormat::Extended).to_string(), "16=2X8=2I116=");
        assert_eq!(a.align_at_most(&q, &t, mode, 64).unwrap().as_ref(), Some(&free));
        assert_eq!(a.locate(&q, &t, mode).unwrap().target, 10..144);
    }
}

#[test]
fn tightening_drift_can_remove_the_only_root_at_the_far_edge() {
    let q: Vec<u8> = (0..96).collect();
    let mut a = UNIT.aligner();
    for tail in [5, 2, 3] {
        let t = [&q[3..], &[255; 1234], &q[..q.len() - tail]].concat();
        let target = if tail < 3 { t.len() - (q.len() - tail)..t.len() } else { 0..q.len() - 3 };
        placement(&mut a, &q, &t, UNIT, tail.min(3), target);
    }
}

#[test]
fn a_gap_straddling_two_seeds_and_a_gap_covering_whole_seeds() {
    let q: Vec<u8> = (0..192).collect();
    let costs = Costs { mismatch: 10, gaps: &[(2, 1)] };
    // The score is one past the coarse probe's budget. A two-byte
    // deletion breaks two eight-byte seeds, an 18-byte one breaks four.
    let core = [&q[..7], &q[9..31], &q[49..]].concat();
    let t = [&q[..64], &[254; 1280], &core, &[255; 11], &q[80..]].concat();
    let score = costs.gap(2) + costs.gap(18);
    placement(&mut costs.aligner(), &q, &t, costs, score, 1344..1344 + core.len());
}

#[test]
fn a_late_winner_survives_many_repeated_partial_hits_and_capacity_overflow() {
    let q: Vec<u8> = (0..64).collect();
    let mut a = WGS.aligner();
    let mut core = q.clone();
    core[7] = 255;
    for copies in [40, 80] {
        let mut t = [&q[..16], &[254; 80]].concat().repeat(copies);
        let start = t.len();
        t.extend_from_slice(&core);
        placement(&mut a, &q, &t, WGS, WGS.mismatch, start..t.len());
    }
}

#[test]
fn separated_and_overlapping_seed_clusters_match_complete_gap_dp() {
    let mut byte = random_byte(0x4173_6b1b);
    let mut dna = || b"ACGT"[byte() as usize % 4];
    for costs in [WGS, DUAL, CROSS, UNIT] {
        let q: Vec<_> = (0..48).map(|_| dna()).collect();
        let mut t: Vec<_> = (0..320).map(|_| dna()).collect();
        for start in [3, 257] { t[start..start + q.len()].copy_from_slice(&q); }
        t[3 + 8] = b'X';
        t[257 + 24] = b'Y';
        // Different seed occurrences suggest adjacent diagonals. Their
        // intervals overlap despite the intervening inserted target base.
        t.insert(3 + 32, b'Z');
        t.insert(258 + 16, b'Z');
        check(&mut costs.aligner(), &q, &t, Mode::Infix, costs);
    }
}

#[test]
fn exact_middle_requires_both_flanks_on_the_same_diagonal() {
    let q: Vec<u8> = (0..48).collect();
    let mut t = [255; 320];
    let mode = Mode::EndsFree {
        query_prefix: 5, target_prefix: t.len(), query_suffix: 2, target_suffix: t.len(),
    };
    // The first exact middle cannot use both free allowances from
    // inside the target. A later copy reaches the target end instead.
    t[18..59].copy_from_slice(&q[5..46]);
    t[274..].copy_from_slice(&q[..46]);
    let mut a = DUAL.aligner();
    check(&mut a, &q, &t, mode, DUAL);
    t[300] = 254;
    check(&mut a, &q, &t, mode, DUAL);
}

#[test]
fn asymmetric_query_flanks_keep_both_outermost_seed_diagonals() {
    let q: Vec<u8> = (0..48).collect();
    let mut t = [255; 320];
    let mode = Mode::EndsFree {
        query_prefix: 3, target_prefix: t.len(), query_suffix: 7, target_suffix: t.len(),
    };
    t[..45].copy_from_slice(&q[3..]);
    t[279..].copy_from_slice(&q[..41]);
    t[19] = 254;
    t[301] = 254;
    for costs in [WGS, CROSS] {
        let mut a = costs.aligner();
        check(&mut a, &q, &t, mode, costs);
        // Another disrupted seed makes the last feasible diagonal win.
        t[4] = 253;
        check(&mut a, &q, &t, mode, costs);
        t[4] = q[7];
    }
}

#[test]
fn partial_target_limits_can_require_a_gap_around_an_exact_query() {
    let mut q: Vec<u8> = (0..48).collect();
    let mut t = [255; 320];
    // Starts and ends share diagonals 64 through 200. A literal query
    // on diagonal 63 needs a final target-only byte. Reversal instead
    // needs an initial one. The expanded seed interval admits both.
    t[63..111].copy_from_slice(&q);
    for (a, b) in [(200, 208), (208, 200)] {
        for (p, s) in [(0, 0), (5, 3)] {
            let mode = Mode::EndsFree {
                query_prefix: p, target_prefix: a, query_suffix: s, target_suffix: b,
            };
            let mut aligner = CROSS.aligner();
            assert_eq!(aligner.score(&q, &t, mode), Ok(CROSS.gap(1)));
            check(&mut aligner, &q, &t, mode, CROSS);
        }
        q.reverse();
        t.reverse();
    }
}

#[test]
fn a_cheaper_copy_outside_the_endpoint_cone_cannot_win() {
    let q: Vec<u8> = (0..48).collect();
    let mut t = [255; 320];
    let mode = Mode::EndsFree {
        query_prefix: 7, target_prefix: 217, query_suffix: 5, target_suffix: 203,
    };
    t[4..52].copy_from_slice(&q);
    t[165..213].copy_from_slice(&q);
    t[189] ^= 1;
    let mut a = DUAL.aligner();
    assert_eq!(a.locate(&q, &t, mode).unwrap().target, 165..213);
    check(&mut a, &q, &t, mode, DUAL);
}

#[test]
fn repeated_middle_hits_cannot_hide_a_late_winner() {
    let q: Vec<u8> = (0..96).collect();
    let mut t = [255; 960];
    let mode = Mode::EndsFree {
        query_prefix: 8, target_prefix: t.len(), query_suffix: 8, target_suffix: t.len(),
    };
    // Five copies exceed the seed hit allowance. Their flanks all fail.
    for j in 0..5 {
        let start = 16 + 128 * j;
        t[start..start + 80].copy_from_slice(&q[8..88]);
    }
    t[801..897].copy_from_slice(&q);
    let mut a = WGS.aligner();
    for score in [0, WGS.mismatch] {
        t[840] ^= u8::from(score != 0);
        let k = score + 1;
        let hit = Location { score, query: 0..q.len(), target: 801..897 };
        assert_eq!(a.locate_at_most(&q, &t, mode, k), Ok(Some(hit)));
        let path = a.align(&q, &t, mode).unwrap();
        assert_eq!(a.align_at_most(&q, &t, mode, k).unwrap().as_ref(), Some(&path));
        assert_eq!(replay(&q, &t, mode, WGS, &path).score, score);
        if score > 0 { assert_eq!(a.score_at_most(&q, &t, mode, score - 1), Ok(None)); }
    }
}
