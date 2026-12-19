use super::{
    Location, distance, distance_at_most, flank, prefix_distance, prefix_distance_at_most,
    prefix_locate, prefix_locate_at_most, suffix_distance, suffix_distance_at_most, suffix_locate,
    suffix_locate_at_most, wavefront,
};

mod alignment;
mod batch;
mod endpoints;
pub(crate) mod local;
mod mapping;
pub(crate) mod oracle;

use oracle::{scalar, scalar_from, scalar_infix, scalar_row};

fn check(a: &[u8], b: &[u8], d: usize) {
    assert_eq!(distance(a, b), Ok(d));
    if let Some(k) = d.checked_sub(1) {
        assert_eq!(distance_at_most(a, b, k), Ok(None));
    }
    assert_eq!(distance_at_most(a, b, d), Ok(Some(d)));
    assert_eq!(distance_at_most(a, b, d + 1), Ok(Some(d)));
}

fn check_anchor<const REVERSE: bool>(query: &[u8], target: &[u8], d: usize) {
    let public = if REVERSE { suffix_distance } else { prefix_distance };
    assert_eq!(public(query, target), Ok(d));
    for cap in [0, d.saturating_sub(1), d, d + 1] {
        assert_eq!(flank::with_cap::<REVERSE>(query, target, cap), Ok(d));
    }
    let at_most = if REVERSE { suffix_distance_at_most } else { prefix_distance_at_most };
    for k in [0, d.saturating_sub(1), d, d + 1, usize::MAX] {
        assert_eq!(at_most(query, target, k), Ok((d <= k).then_some(d)), "reverse={REVERSE}, k={k}");
    }
}

#[test]
fn global_worker_survives_an_unsupported_profile_and_a_large_handoff() {
    use crate::batch::{Aligner, Scoring};
    for (len, alphabet, stride) in [(32_773, 4, 12), (132_000, 7, 24)] {
        let q: Vec<_> = (0..len).map(|i| (i % alphabet) as u8).collect();
        let mut t = q.clone();
        for byte in t.iter_mut().step_by(stride) { *byte = 255; }
        *t.last_mut().unwrap() = 255;
        let d = t.iter().filter(|&&x| x == 255).count();
        for max_distance in [None, Some(d)] {
            let mut worker = Aligner::new(Scoring::Levenshtein {
                mode: crate::affine::Mode::Global, max_distance,
            }).unwrap();
            for (x, y, z) in [(&q[..], &t[..], d), (b"aa", b"a", 1), (&t, &q, d), (b"x\0", b"\xff\0", 1)] {
                assert_eq!(worker.score(x, y).unwrap(), Some(z));
                let hit = worker.align(x, y).unwrap().unwrap();
                assert_eq!(hit.query, 0..x.len());
                let owned = crate::Alignment { target: hit.target, score: hit.score, runs: hit.runs };
                oracle::replay(oracle::Anchor::Global, x, y, &owned, z);
            }
        }
    }
}

#[test]
fn global_handoff_honors_the_original_bound_in_both_directions() {
    // None of the marked bytes occurs in the source. Each costs one edit,
    // and the substitutions and adjacent insertion attain that lower bound.
    let mut seed = 0x3759_a0b1u32;
    let q: Vec<_> = (0..70_103).map(|_| {
        seed ^= seed << 13;
        seed ^= seed >> 17;
        seed ^= seed << 5;
        (seed & 3) as u8
    }).collect();
    let mut t = q.clone();
    for b in t[41..69_997].iter_mut().step_by(19) { *b = 255; }
    t.splice(31_417..31_417, [254; 127]);
    let d = t.iter().filter(|&&b| b >= 254).count();
    for (a, b) in [(&q, &t), (&t, &q)] {
        check(a, b, d);
        oracle::check_paths(oracle::Anchor::Global, a, b, d, &[d - 1, d, d + 1, usize::MAX]);
    }
}

#[test]
fn dense_flanks_keep_the_full_cutoff_after_the_probe() {
    let query = [b'A'; 129];
    let bad = [b'C'; 24];
    let good = [b'A'; 105];
    let free = [b'G'; 80];
    // Only 105 query bytes can match. Substituting the other 24 attains the
    // bound, even though the first 16 edit levels cannot consume the query.
    let left = [bad.as_slice(), &good, &free].concat();
    let right = [free.as_slice(), &good, &bad].concat();
    check_anchor::<false>(&query, &left, 24);
    check_anchor::<true>(&query, &right, 24);
}

#[test]
fn shifted_flanks_finish_after_a_dense_first_front() {
    let core: Vec<_> = (0..2049).map(|i| (i % 251) as u8).collect();
    let mut query = [b"pin".as_slice(), &core].concat();
    let mut target = [b"pin".as_slice(), &[255; 23], &core, &[254; 91]].concat();
    // Any competitive span must consume all 23 markers. Substituting
    // even one leaves a nonzero shift smaller than the core's period,
    // so only deleting them all can finish at cost 23.
    let end = query.len() + 23;
    check_anchor::<false>(&query, &target, 23);
    assert_eq!(prefix_locate_at_most(&query, &target, 23), Ok(Some(Location { score: 23, target: 0..end })));
    query.reverse();
    target.reverse();
    check_anchor::<true>(&query, &target, 23);
    assert_eq!(suffix_locate(&query, &target), Ok(Location { score: 23, target: 91..target.len() }));
}

#[test]
fn anchored_location_restores_the_pinned_end_after_dense_edits() {
    let mut q = [b"pin".as_slice(), &[0; 80], &[1; 80]].concat();
    let mut t = [b"pin".as_slice(), &[2; 80], &[1; 80], &[3; 512]].concat();
    // Every zero needs an edit; attaining 80 requires matching every 1 in the core.
    assert_eq!(prefix_locate(&q, &t).unwrap(), Location { score: 80, target: 0..q.len() });
    q.reverse();
    t.reverse();
    assert_eq!(suffix_locate_at_most(&q, &t, 79).unwrap(), None);
    assert_eq!(suffix_locate_at_most(&q, &t, 80).unwrap(), Some(Location { score: 80, target: t.len() - q.len()..t.len() }));
}

#[test]
fn bounded_flanks_cover_full_and_clipped_inline_rows() {
    for d in [15, 16, 17] {
        let mut query = [b'A'; 96];
        query[..d].fill(b'C');
        let mut reverse = query;
        reverse.reverse();
        // Each C must be edited. Vary substitutions vs. deletions to cover
        // a single diagonal, a width that plateaus, and the full 2k+1 strip.
        for substituted in [0, 1, d / 2, d] {
            let mut target = vec![b'G'; substituted];
            target.extend_from_slice(&query[d..]);
            if substituted == d {
                target.extend_from_slice(&[b'T'; 32]);
            }
            check_anchor::<false>(&query, &target, d);
            target.reverse();
            check_anchor::<true>(&reverse, &target, d);
        }
    }
}

#[test]
fn bounded_flanks_can_finish_on_either_outermost_diagonal() {
    let query: [u8; 240] = std::array::from_fn(|i| i as u8);
    let mut reverse = query;
    reverse.reverse();
    for k in [31, 32, 33] {
        let mut longer = vec![255; k];
        longer.extend_from_slice(&query);
        longer.extend_from_slice(&[254; 80]); // Free end after the optimal endpoint.
        // Inserting the k leading bytes or deleting the k missing bytes is
        // necessary and sufficient. The optimal endpoints are n+k and n-k.
        for mut target in [longer, query[k..].to_vec()] {
            check_anchor::<false>(&query, &target, k);
            target.reverse();
            check_anchor::<true>(&reverse, &target, k);
        }
    }
}

fn check_anchor_row<const REVERSE: bool>(query: &[u8], target: &[u8], row: &[usize]) {
    let d = *row.iter().min().unwrap();
    check_anchor::<REVERSE>(query, target, d);
    let locate = if REVERSE { suffix_locate } else { prefix_locate };
    let bounded = if REVERSE { suffix_locate_at_most } else { prefix_locate_at_most };
    let check = |hit: Location| {
        let len = target.get(hit.target.clone()).unwrap().len();
        if REVERSE { assert_eq!(hit.target.end, target.len()); } else { assert_eq!(hit.target.start, 0); }
        assert_eq!((hit.score, row[len]), (d, d));
    };
    check(locate(query, target).unwrap());
    for k in [0, d.saturating_sub(1), d, usize::MAX] {
        let hit = bounded(query, target, k).unwrap();
        assert_eq!(hit.is_some(), d <= k);
        if let Some(hit) = hit { check(hit); }
    }
}

fn check_anchors(query: &[u8], target: &[u8]) {
    // Minimum in the last DP row includes the empty target prefix. Reverse
    // copies here, in the oracle only, make its suffix implementation simple.
    check_anchor_row::<false>(query, target, &scalar_row(query, target));
    let rev = |s: &[u8]| s.iter().rev().copied().collect::<Vec<_>>();
    check_anchor_row::<true>(query, target, &scalar_row(&rev(query), &rev(target)));
}

#[test]
fn exhaustive_binary_strings_through_six_bytes() {
    let mut words = Vec::new();
    for len in 0..=6 {
        for bits in 0..(1 << len) {
            let word = (0..len)
                .map(|i| if bits & (1 << i) == 0 { 0 } else { 255 })
                .collect::<Vec<_>>();
            words.push(word);
        }
    }
    for a in &words {
        for b in &words {
            check(a, b, scalar(a, b));
            check_anchors(a, b);
        }
    }
}

#[test]
fn word_boundaries_and_unequal_patterns_in_both_orders() {
    for m in [63, 64, 65] {
        let a: Vec<_> = (0..m).map(|i| (17 * i) as u8).collect();
        for n in [63, 64, 65] {
            let mut b: Vec<_> = (0..n).map(|i| (17 * i) as u8).collect();
            for i in (0..n - 1).step_by(3) {
                b[i] ^= 0xff;
            }
            b[n - 1] ^= 0xff; // Keep the word boundary intact after trimming.
            let d = scalar(&a, &b);
            check(&a, &b, d);
            check(&b, &a, d);
        }
    }
}

#[test]
fn global_extension_after_a_gap_hits_each_word_lane_and_tail() {
    let a: Vec<_> = (0..137).map(|i| (37 * i) as u8).collect();
    for mismatch in 0..a.len() - 1 {
        let mut b = vec![0xff];
        b.extend_from_slice(&a);
        b[mismatch + 1] ^= 0x80;
        b[a.len()] ^= 1; // Keep the right edge in the wavefront, not in trim.
        let d = scalar(&a, &b);
        check(&a, &b, d);
        check(&b, &a, d);
    }
}

#[test]
fn trim_shared_ends_without_overlap() {
    let flank: Vec<u8> = (0..=255).cycle().take(4097).collect();
    let pad = |middle: &[u8]| [flank.as_slice(), middle, flank.as_slice()].concat();
    let a = pad(b"\0abababab\xff");
    let b = pad(b"\xffbabababa\0");
    let d = scalar(b"\0abababab\xff", b"\xffbabababa\0");
    check(&a, &b, d);
    check(&a, &a, 0);
    check(&a, &a[1..], 1);
    check(b"aaaa", b"aaaaaaaaa", 5);
    assert_eq!(distance_at_most(&a, &b, usize::MAX), Ok(Some(d)));

    // Exercise every mismatch position within a block, on both traversal ends.
    let (x, y) = (&b"\x80"[..], &b"\x81\xfe"[..]);
    for tail in 0..=129 {
        let padded = |middle: &[u8]| [&flank[1..130 - tail], middle, &flank[..tail]].concat();
        let (a, b) = (padded(x), padded(y));
        assert_eq!(wavefront::trim(&a, &b), (x, y));
        assert_eq!(wavefront::trim(&b, &a), (y, x));
        check(&a, &b, 2);
        check(&b, &a, 2);
    }
}

#[test]
fn public_answers_after_hit_miss_and_length_gap_skip() {
    let a: Vec<_> = (0..=255).collect();
    let mut near = a.clone();
    near[0] ^= 1;
    near[255] ^= 1;
    let k = 16;
    assert_eq!(distance_at_most(&a, &near, k), Ok(Some(2)));
    assert_eq!(distance(&a, &near), Ok(2));

    // Interior matches are tempting false restart points on the losing probe.
    let mut far = a.clone();
    far[..96].fill(255);
    far[160..].fill(0);
    assert_eq!(distance_at_most(&a, &far, k), Ok(None));
    check(&a, &far, scalar(&a, &far));

    let short = [0xff; 65];
    let long = [0; 192];
    check(&short, &long, long.len());
    check(&long, &short, long.len());
}

#[test]
fn large_gap_needs_an_ordered_subsequence() {
    let short: Vec<u8> = (0..80).map(|i| 255 - i).collect();
    let mut long: Vec<u8> = short.iter().flat_map(|&b| [0, b, 1]).collect();
    for swapped in [false, true] {
        if swapped {
            // Same byte counts, but these two unique bytes no longer occur in order.
            long.swap(1 + 3 * 39, 1 + 3 * 40);
        }
        let d = scalar(&short, &long);
        assert_eq!(d == long.len() - short.len(), !swapped);
        check(&short, &long, d);
        for k in [long.len(), usize::MAX] {
            assert_eq!(distance_at_most(&short, &long, k), Ok(Some(d)));
            assert_eq!(distance_at_most(&long, &short, k), Ok(Some(d)));
        }
        check(&long, &short, d);
    }
}

#[test]
fn wide_gap_with_edits_beyond_insertions() {
    let source: Vec<u8> = (0..80).collect();
    let target = [source.as_slice(), &[255; 97]].concat();
    let mut deleted = vec![254];
    deleted.extend_from_slice(&source);
    let mut queries = vec![(deleted, 2)];
    for extra in 1..=3 {
        let mut query = source.clone();
        query[..extra].fill(254);
        queries.push((query, extra));
    }
    for (q, extra) in queries {
        let d = target.len() - q.len() + extra;
        assert_eq!(d, scalar(&q, &target));
        assert_eq!(distance(&q, &target), Ok(d));
        assert_eq!(distance(&target, &q), Ok(d));
    }
}

#[test]
fn near_miss_path_leaves_the_first_endpoint_band() {
    let a: Vec<u8> = (0..192).collect();
    let mut b = [&a[..80], &[255; 9], &a[80..160], &a[169..]].concat();
    b[0] = 254;
    b[191] = 253;
    // The path crosses diagonal 9 after score 9. It is outside the
    // cap-16 band there, but competitive in the larger search.
    let d = scalar(&a, &b);
    assert_eq!(d, 20);
    check(&a, &b, d);
    check(&b, &a, d);
}

#[test]
fn bounded_scores_for_candidate_overlaps() {
    // Successive suffix/prefix windows, as in TRGT's overlap search. A miss
    // rules out the current window, not a shorter one with different ends.
    let (left, right) = (b"ACGT", b"CTAA");
    let score = |len, k| distance_at_most(&left[left.len() - len..], &right[..len], k);
    assert_eq!(score(4, 3), Ok(None));
    assert_eq!(score(3, 3), Ok(Some(2)));
    assert_eq!(score(2, 1), Ok(Some(1)));
}

#[test]
fn bounded_global_rows_expand_spill_and_shrink() {
    let a: Vec<_> = (0..128).map(|i| (29 * i) as u8).collect();
    for gap in [0, 7, 31] {
        let mut b = a.clone();
        for x in b.iter_mut().step_by(3) {
            *x ^= 0x80;
        }
        b[127] ^= 0x40;
        b.splice(57..57, (0..gap).map(|i| (157 * i) as u8));
        let d = scalar(&a, &b);
        // A tight bound spills both ping-pong rows at scores 17 and 18,
        // then puts both back inline before reaching the endpoint.
        assert!(d - gap >= 36);
        for (x, y) in [(&a, &b), (&b, &a)] {
            check(x, y, d);
            assert_eq!(distance_at_most(x, y, usize::MAX), Ok(Some(d)));
            // The corresponding anchored optima can end away from `m - n`.
            check_anchors(x, y);
        }
    }
}

#[test]
fn wavefront_coordinate_limit_without_giant_allocations() {
    let max = i32::MAX as usize;
    assert!(wavefront::coordinates_fit(max - 2, 1));
    assert!(!wavefront::coordinates_fit(max - 1, 1));
    assert!(!wavefront::coordinates_fit(usize::MAX, 1));

    // The uncut endpoint cone crosses i32::MAX or i32::MIN, but the
    // intersection with the reachable diagonals has just two cells.
    let long = i32::MAX - 2;
    let wide = wavefront::Shape { n: 1, m: long, limit: long };
    let tall = wavefront::Shape { n: long, m: 1, limit: long };
    assert_eq!(wide.band::<false>(1), (0, 1));
    assert_eq!(tall.band::<false>(1), (-1, 0));
    assert_eq!(tall.band::<true>(long - 1), (1 - long, 2 - long));
}

#[test]
fn only_the_pinned_end_can_be_trimmed() {
    // Stripping the shared byte at the *free* end would change 1 to 0.
    assert_eq!(prefix_distance(b"BA", b"BXBA"), Ok(1));
    assert_eq!(suffix_distance(b"AB", b"ABXB"), Ok(1));
    check_anchors(b"ABC", b"AXBCxxxxxxxx");
    check_anchors(b"xxxxxABCxxxxxxxx", b"AXBC");
    let repeat: Vec<u8> = [0, 255, 1].into_iter().cycle().take(4097).collect();
    let observation = [&repeat[..], b"xy"].concat();
    let allele = [&repeat[..], b"xBy", &repeat[..]].concat();
    assert_eq!(prefix_distance(&observation, &allele), Ok(1));
    let reverse = |s: &[u8]| s.iter().rev().copied().collect::<Vec<_>>();
    assert_eq!(suffix_distance(&reverse(&observation), &reverse(&allele)), Ok(1));
}

#[test]
fn flank_optima_cross_words_and_probe_budgets() {
    for n in [63, 64, 65, 127, 128, 129, 256] {
        let query: Vec<u8> = (0..n).map(|i| (29 * i) as u8).collect();
        let mut target = query.clone();
        target.insert(n / 2, 0xff);
        target[0] ^= 0x80;
        target[n] ^= 0x40;
        let near = [&target[..], b"unobserved"].concat();
        check_anchors(&query, &near);
        for x in target.iter_mut().step_by(2) { *x ^= 0xff; }
        check_anchors(&query, &target);
        check_anchors(&query, &target[..n / 2]);
    }
}

#[test]
fn global_fronts_meet_across_diagonals_and_score_parities() {
    // No shared ends to trim. Long insertions and deletions on opposite
    // sides put the join away from both end diagonals, in spilled rows.
    let a: Vec<u8> = (0..600).map(|i| ((i * 37 + i / 7) % 251) as u8).collect();
    for inserted in [30, 31, 37] {
        let mut b = [&a[..140], &[255; 37][..inserted], &a[140..430], &a[461..]].concat();
        b[0] = 253;
        *b.last_mut().unwrap() = 254;
        let d = scalar(&a, &b);
        assert_eq!(d, 2 + inserted + 31);
        for (q, t) in [(&a, &b), (&b, &a)] {
            check(q, t, d);
            oracle::check_paths(oracle::Anchor::Global, q, t, d, &[d - 1, d]);
        }
    }
}

#[test]
fn sparse_anchored_indels_reach_a_free_endpoint_after_the_initial_probe() {
    let query: Vec<u8> = (0..600).map(|i| (i % 251) as u8).collect();
    let mut core = query.clone();
    for i in (0..600).step_by(21).rev() {
        core.insert(i, 255);
    }
    let edge = [254; 83];
    let prefix = [core.as_slice(), &edge].concat();
    let suffix = [&edge, core.as_slice()].concat();
    check_anchors(&query, &prefix);
    check_anchors(&query, &suffix);
}

#[test]
fn dense_handoff_does_not_treat_a_missed_prediction_as_a_score() {
    let a = [0; 2048];
    let mut b = a;
    for (i, byte) in b.iter_mut().enumerate() {
        if (320..1728).contains(&i) || i % 8 == 0 || i == 2047 {
            *byte = 255;
        }
    }
    // Every nonzero byte requires one edit, and substitutions suffice.
    let d = b.iter().filter(|&&byte| byte != 0).count();
    check(&a, &b, d);
    check(&b, &a, d);
}
