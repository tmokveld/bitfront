use super::scalar_from;
use crate::{
    InfixBatch, infix_align_at_most, infix_distance_at_most, infix_endpoints_at_most, infix_locate_at_most,
    infix_pair_endpoints_at_most,
};
use std::ops::ControlFlow::{Break, Continue};

fn check(query: &[u8], target: &[u8], k: usize) -> Vec<(usize, usize)> {
    let scores = scalar_from(query, target, vec![0; target.len() + 1]);
    let want: Vec<_> = scores.into_iter().enumerate().filter(|&(_, d)| d <= k).collect();
    let mut actual = Vec::new();
    infix_endpoints_at_most(query, target, k, |end, score| actual.push((end, score))).unwrap();
    assert_eq!(
        actual,
        want,
        "query={}, target={}, cutoff={k}",
        query.len(),
        target.len()
    );
    want
}

fn check_pair(queries: [&[u8]; 2], target: &[u8], k: usize) {
    let mut actual = [Vec::new(), Vec::new()];
    infix_pair_endpoints_at_most(queries, target, k, |i, end, score| actual[i].push((end, score))).unwrap();
    for (i, query) in queries.into_iter().enumerate() {
        let want = check(query, target, k);
        assert_eq!(actual[i], want, "index={i}, length={}, cutoff={k}", query.len());
        let best = want.iter().map(|&(_, score)| score).min();
        assert_eq!(infix_distance_at_most(query, target, k), Ok(best));
    }
}

#[test]
fn infix_endpoints_cover_empty_overlapping_and_wide_scores() {
    for q in [b"".as_slice(), b"a", b"aba", b"aaaa", b"\0\xff\0"] {
        for t in [b"".as_slice(), b"abababaa", b"a", b"\xff\0\xff\0\xff\0"] {
            for k in [0, 1, 2, q.len(), usize::MAX] {
                check(q, t, k);
            }
        }
    }
    for n in [63, 64, 65, 127, 128, 129, 191, 193] {
        let q: Vec<u8> = (0..n).map(|i| (17 * i % 23) as u8).collect();
        let mut t = [vec![255; 279], q.clone(), q.clone()].concat();
        t.insert(279 + 63, 254);
        t.remove(279 + n + 57);
        for k in [0, 2, 7, n / 5, n / 3, usize::MAX] {
            check(&q, &t, k);
        }
    }
}

#[test]
fn exact_endpoints_keep_overlaps_in_the_last_partial_block() {
    for n in [1, 2, 3, 4, 5, 6, 15, 16, 64, 65, 128, 129, 256, 257] {
        let query = &b"\0\xff".repeat(n)[..n];
        for starts in [1, 15, 16, 17, 31, 32, 33, 255, 256] {
            let mut target = b"\0\xff".repeat(n + starts);
            target.truncate(n + starts - 1);
            target[starts - 1..].copy_from_slice(query);
            check(query, &target, 0);
        }
    }
}

#[test]
fn exact_endpoints_resume_after_periodic_false_candidates() {
    let query = b"ACATACACACACACAC";
    let mut target = [query.as_slice(), &b"AC".repeat(256), query].concat();
    check(query, &target, 0);
    target[32..48].copy_from_slice(query);
    check(query, &target, 0);
    let mut runs = [b'A'; 129];
    runs[17] = b'T';
    runs[64] = b'C';
    check(b"AAAAAAA", &runs, 0);
}

#[test]
fn short_endpoints_keep_disjoint_and_overlapping_verification_windows() {
    for k in 1..=3 {
        let n = 8 * (k + 1);
        let query: Vec<_> = (0..n as u8).collect();
        for m in [n + 62 - k, n + 63 - k, 255, 256, 384, 385, 512, 513] {
            let mut target = vec![255; m];
            for start in [0, n + 1, m - n] {
                target[start..start + n].copy_from_slice(&query);
            }
            check(&query, &target, k);
        }
    }
}

#[test]
fn short_endpoints_keep_the_only_intact_seed_after_indels() {
    for k in 1..=3 {
        let n = 5 * (k + 1) + k;
        let query: Vec<_> = (0..n as u8).collect();
        for saved in 0..=k {
            for insert in [false, true] {
                let mut text = query.clone();
                for i in (0..=k).rev().filter(|&i| i != saved) {
                    if insert { text.insert(5 * i + 2, 255); } else { text.remove(5 * i + 2); }
                }
                for m in [text.len(), 64, 254, 255, 256] {
                    let mut target = vec![254; m];
                    target[m - text.len()..].copy_from_slice(&text);
                    check(&query, &target, k);
                }
            }
        }
    }
}

#[test]
fn multiword_one_edit_pairs_keep_both_seed_sides_and_last_phase() {
    use super::oracle::{Anchor, replay};

    // Every seed but one is damaged. The surviving seed's partner may
    // require either indel, at the first or last byte of that partner.
    for (width, extra) in [(5, 3), (6, 0), (6, 7), (7, 5), (8, 0), (9, 0)] {
        let count = 16;
        let k = count - 1;
        let q: Vec<_> = (0..(width * count + extra) as u8).collect();
        for intact in [0, 1, 6, 7, 14, 15] {
            for insert in [false, true] {
                let mut core = q.clone();
                for seed in (0..count).rev() {
                    if seed == intact { continue; }
                    let start = seed * width + seed.min(extra);
                    if seed == (intact ^ 1) {
                        let edge = if seed < intact { start + width - 1 } else { start };
                        if insert { core.insert(edge, 255); } else { core.remove(edge); }
                    } else {
                        core[start + 2] = 255;
                    }
                }
                let mut t = vec![254; 8 * q.len() + intact % 4];
                t.extend_from_slice(&core);
                let want = check(&q, &t, k);
                assert_eq!(want.iter().map(|&(_, s)| s).min(), Some(k));
                assert_eq!(infix_distance_at_most(&q, &t, k - 1), Ok(None));
                assert_eq!(infix_distance_at_most(&q, &t, k), Ok(Some(k)));
                let path = infix_align_at_most(&q, &t, k).unwrap().unwrap();
                replay(Anchor::Infix, &q, &t, &path, k);
            }
        }
    }
}

#[test]
fn multiword_tied_windows_recover_the_first_end_and_longest_suffix() {
    use super::oracle::{Anchor, replay};

    // No exact 16-byte stretch survives. A mismatch or insertion at
    // the left edge costs the same; the original location uses the
    // longer span. End with many unsupported exact short anchors.
    let q: Vec<u8> = (0..136).collect();
    let mut core = q.clone();
    for x in core.iter_mut().step_by(7) { *x = 255; }
    let mut t = vec![254; 600];
    let start = t.len();
    t.extend_from_slice(&core);
    let end = t.len();
    t.extend_from_slice(&[254; 512]);
    t.extend_from_slice(&core);
    for _ in 0..40 { t.extend_from_slice(&q[..7]); }
    for k in [20, 21] {
        check(&q, &t, k);
        let hit = infix_locate_at_most(&q, &t, k).unwrap().unwrap();
        assert_eq!((hit.score, hit.target), (20, start..end));
        let path = infix_align_at_most(&q, &t, k).unwrap().unwrap();
        assert_eq!(path.target, start..end);
        replay(Anchor::Infix, &q, &t, &path, 20);
    }
}

#[test]
fn multiword_partner_burst_never_replays_accepted_ends() {
    let mut q: Vec<_> = (0..120u8).collect();
    q.extend_from_slice(&[250; 12]);
    let mut t = q.clone();
    t.extend_from_slice(&[255; 640]);
    t.extend_from_slice(&[250; 1024]);
    t.extend_from_slice(&q);
    // A run of intact pairs forces a restart after the first window.
    let hits = check(&q, &t, 20);
    let exact: Vec<_> = hits.into_iter().filter(|&(_, s)| s == 0).collect();
    assert_eq!(exact, [(q.len(), 0), (t.len(), 0)]);
}

#[test]
fn infix_endpoints_keep_the_last_seed_phase_and_the_first_unfiltered_cutoff() {
    // Every target prefix is a subsequence: the length difference is exact.
    // The 256th seed alone survives at k=255, and starts at 15*255 = 1
    // modulo 8, so only its last indexed phase lands on a probe.
    let mut query = Vec::new();
    let mut target = Vec::new();
    for byte in 0..255u8 {
        let mut block = [byte; 16];
        block[7] = 255;
        query.extend_from_slice(&block);
        target.extend_from_slice(&[byte; 15]);
    }
    query.extend_from_slice(&[0; 16]);
    target.extend_from_slice(&[0; 16]);
    for k in [254, 255, 256, usize::MAX] {
        let mut ends = query.len().saturating_sub(k)..=target.len();
        infix_endpoints_at_most(&query, &target, k, |end, score| {
            assert_eq!(ends.next(), Some(end));
            assert_eq!(score, query.len() - end);
        }).unwrap();
        assert_eq!(ends.next(), None);
    }
}

#[test]
fn infix_endpoints_resume_after_a_multiword_collision_burst() {
    // All eight seeds have identical keys at all eight phases. The gap
    // lets the first window emit before the long run exhausts the scan
    // budget. Fallback must neither replay that window nor miss EOF.
    let mut query = [b'A'; 129];
    query[128] = b'C';
    let mut target = vec![b'A'; 384 + 2048];
    target[128..384].fill(b'G');
    target.push(b'C');
    check(&query, &target, 7);
}

#[test]
fn suffix_filter_keeps_full_span_indels_at_stripe_and_tile_seams() {
    let pattern = b"ACGCTAGCTTGCAGCTGATATCCGACGATAGGTTGCCAAGTTGTAACTCCGAGGCAGTACGTCA";
    let pattern = pattern.repeat(2);
    for (n, k) in [(31, 8), (32, 8), (36, 10), (48, 8), (64, 12), (65, 8), (65, 11), (65, 12)] {
        let query = &pattern[..n];
        let mut inserted = query.to_vec();
        let mut deleted = query.to_vec();
        for i in 1..=k {
            inserted.insert(n - 2 * i, 255);
            deleted.remove(n - 2 * i);
        }
        let mut text = vec![0; 32_831];
        text[..deleted.len()].copy_from_slice(&deleted);
        // Three history bins leave 976 new bytes in each full stripe.
        // The suffix filter needs less history than full verification.
        for end in [1025, 2000, 15_664, 16_641, text.len()] {
            text[end - inserted.len()..end].copy_from_slice(&inserted);
        }
        check(query, &text, k);
    }
}

#[test]
fn suffix_filter_verifies_collisions_and_resumes_after_a_dense_tile() {
    let query = [b'A'; 36];
    let mut text = vec![b'C'; 34_513];
    text[1010..1050].fill(b'A');
    // Same projection, different bytes. Force a dense handoff between
    // two sparse regions and put literal overlaps inside the dense tile.
    text[16_000..31_000].fill(b'a');
    text[20_000..20_100].fill(b'A');
    text[32_000..32_036].fill(b'A');
    let hits = check(&query, &text, 10);
    assert_eq!(hits.iter().filter(|&&(_, score)| score == 0).count(), 5 + 65 + 1);
}

#[test]
fn striped_distances_keep_word_carries_and_full_span_indels_at_seams() {
    for (n, k, stripes) in [
        (48, 15, 12), (64, 24, 12), (65, 25, 8), (128, 48, 8),
        (129, 49, 6), (192, 72, 6), (193, 73, 4), (256, 87, 4),
    ] {
        let query: Vec<_> = (0..n).map(|i| (i % 251) as u8).collect();
        let mut longer = query.clone();
        let mut shorter = query.clone();
        for i in (1..=k).rev() {
            longer.insert(2 * i, 255);
            shorter.remove(2 * i);
        }
        let tile = 1024 * stripes;
        let mut target = vec![254; tile + 513];
        target[..shorter.len()].copy_from_slice(&shorter);
        for end in [1025, tile + 1, target.len()] {
            target[end - longer.len()..end].copy_from_slice(&longer);
        }
        let hits = check(&query, &target, k);
        assert!(hits.contains(&(tile + 1, k)));
    }
}

#[test]
fn striped_dense_ends_include_zero_only_at_saturation() {
    for n in [3, 32, 64, 65, 128, 129, 193, 256] {
        let query = &b"\0\xff".repeat(n)[..n];
        let target = &b"\xff\0\xff".repeat(1366)[..4097];
        for k in [n - 1, n, usize::MAX] {
            check(query, target, k);
        }
    }
}

#[test]
fn striped_suffix_checks_full_bytes_and_never_replays_a_sparse_prefix() {
    for (n, k) in [(65, 24), (96, 21), (128, 20), (160, 32), (256, 55), (320, 73)] {
        let mut query = vec![b'A'; n];
        query[..n / 6].fill(b'G');
        let mut text = vec![b'C'; 8213];
        text[10..10 + n].copy_from_slice(&query);
        text[3000..5100].fill(b'A');
        text[4080..4080 + n].copy_from_slice(&query);
        text[8213 - n..].copy_from_slice(&query);
        check(&query, &text, k);
    }
}

#[test]
fn uniform_literal_ends_saturate_when_matching_query_bytes_run_out() {
    let query = b"ACGGGT".repeat(8);
    for byte in [b'G', b'N', 0xff] {
        let target = vec![byte; 2048];
        for k in [23, 24, 25, 47, 48, usize::MAX] {
            check(&query, &target, k);
        }
    }
}

#[test]
fn mixed_infix_seeds_keep_every_single_survivor_through_indels() {
    // Exercise all key phases, including the last key ending at EOF.
    for (n, k) in [
        (12usize, 2), (15, 2), (17, 2), (20, 2), (23, 2),
        (16, 3), (20, 3), (23, 3), (26, 3), (31, 3),
        (21, 4), (29, 5), (35, 6), (36, 6), (40, 7), (63, 7),
    ] {
        let q: Vec<u8> = (0..n as u8).collect();
        let width = n / (k + 1);
        let short = k + 1 - n % (k + 1);
        for intact in 0..=k {
            for phase in 0..4 {
                for op in 0..3 {
                    let mut core = q.clone();
                    for seed in (0..=k).rev() {
                        if seed == intact {
                            continue;
                        }
                        let i = seed * width + seed.saturating_sub(short) + 2;
                        match op {
                            0 => core[i] = 255,
                            1 => core.insert(i, 255),
                            _ => {
                                core.remove(i);
                            }
                        }
                    }
                    let start = 256 + phase;
                    let mut text = vec![254; start];
                    text.extend_from_slice(&core);
                    check(&q, &text, k);
                    assert_eq!(infix_distance_at_most(&q, &text, k), Ok(Some(k)));
                    assert_eq!(infix_distance_at_most(&q, &text, k - 1), Ok(None));
                    let hit = infix_locate_at_most(&q, &text, k).unwrap().unwrap();
                    let path = infix_align_at_most(&q, &text, k).unwrap().unwrap();
                    assert_eq!((hit.score, hit.target), (k, start..text.len()));
                    assert_eq!((path.score, path.target), (k, start..text.len()));
                }
            }
        }
    }
}

#[test]
fn infix_endpoints_merge_reordered_seeds_and_never_replay_after_density_fallback() {
    let mut q = [1; 23];
    q[22] = 2;
    let mut t = vec![3; 280];
    t.extend_from_slice(&q);
    t.extend_from_slice(&[3; 200]);
    t.extend_from_slice(&[1; 2048]);
    t.extend_from_slice(&q);
    for k in [0, 2, 3, 4] {
        check(&q, &t, k);
    }

    // A later probe can be from a seed near the query's end, placing its
    // endpoint before the one predicted by an earlier prefix hit.
    let q: Vec<_> = (0..23u8).collect();
    let mut t = vec![254; 260];
    for pos in 0..16 {
        t.extend_from_slice(&q[..6]);
        t.extend_from_slice(&q[18..]);
        t.extend_from_slice(&q);
        t.extend_from_slice(&q[pos..]);
        t.push(255);
    }
    for k in 0..=4 {
        check(&q, &t, k);
    }
}

#[test]
fn infix_pair_keeps_both_indices_for_empty_unequal_and_identical_queries() {
    check_pair([b"", b"\0\xff"], b"", usize::MAX);
    check_pair([b"longer", b""], b"\xff\0", 0);
    check_pair([b"\xff", b"\0\xff"], b"\xff\0\xff", usize::MAX);

    let q = b"ACGCTAGCTTGCAGCTGATATCC";
    let mut t = vec![b'N'; 256];
    t.extend_from_slice(q);
    check_pair([q, &q[3..]], &t, 3);
    check_pair([q, q], &t, 3);
}

#[test]
fn infix_pair_distinguishes_binary_seeds_at_every_start_phase() {
    for (n, k) in [
        (12usize, 2), (15, 2), (19, 2), (23, 2), (20, 3), (23, 3), (26, 3), (31, 3),
        (25, 4), (30, 5), (36, 6), (32, 7), (39, 7), (48, 7), (63, 7),
    ] {
        // The queries and their substitutions have identical low-bit fingerprints.
        let a: Vec<_> = (0..n as u8).map(|i| i.wrapping_mul(73)).collect();
        let b: Vec<_> = a.iter().map(|&x| x ^ 0x20).collect();
        let mut t = vec![0x55; 15 * 81 + n];
        for phase in 0..16 {
            // Only the first seed is intact. Slide it across a 16-byte boundary,
            // with the first hit flush left and the last one ending at EOF.
            let start = phase * 81;
            t[start..start + n].copy_from_slice(if phase % 2 == 0 { &a } else { &b });
            for i in 1..=k {
                t[start + i * n / (k + 1) + 2] ^= 0x80;
            }
        }
        check_pair([&a, &b], &t, k);
    }
}

#[test]
fn infix_pair_keeps_indels_on_either_side_of_seed_boundaries() {
    let a = b"ACGCTAGCTTGCAGCTGATATCC";
    let b = b"GGATATCAGCTGCAAGCTAGCGT";
    let mut t = Vec::new();
    for cut in [5, 6, 11, 12, 17, 18] {
        for (q, insert) in [(a, false), (b, true)] {
            // Damage both seeds in the opposite half. The other half must
            // survive with one edit even when the adjacent seed has shifted.
            let mut hit = q.to_vec();
            for i in if cut < 12 { [14, 20] } else { [2, 8] } {
                hit[i] = b'N';
            }
            if insert {
                hit.insert(cut, b'N');
            } else {
                hit.remove(cut);
            }
            if !t.is_empty() {
                t.extend_from_slice(&[b'X'; 75]);
            }
            t.extend_from_slice(&hit);
        }
    }
    check_pair([a, b], &t, 3);
}

#[test]
fn infix_pair_dense_matches_do_not_replay_or_hide_sparse_hits() {
    let sparse = b"ACGCTAGCTTGCAGCTGATATCC";
    let mut t = vec![b'N'; 1536];
    t[..sparse.len()].copy_from_slice(sparse);
    t[128..1408].fill(b'A');
    t.extend_from_slice(sparse);
    check_pair([sparse, &[b'A'; 23]], &t, 3);
}

#[test]
fn infix_pair_keeps_max_span_indels_at_first_end_after_a_dense_tile() {
    let q = b"ACGCTAGCTTGCAGCTGATATCC";
    let r = b"GGATATCAGCTGCAAGCTAGCGT";
    let mut t = vec![b'X'; 65536 + 1 - (q.len() + 3)];
    t[..q.len()].copy_from_slice(q);
    for block in t[512..2048].chunks_exact_mut(q.len()) {
        block.copy_from_slice(q);
    }
    let mut spanning = q.to_vec();
    for at in [20, 14, 8] {
        spanning.insert(at, b'N');
    }
    t.extend_from_slice(&spanning);
    t.extend_from_slice(r);
    check_pair([q, r], &t, 3);
}

fn batch_hits(batch: &InfixBatch<'_>, count: usize, target: &[u8]) -> Vec<Vec<(usize, usize)>> {
    let mut actual = vec![Vec::new(); count];
    let flow = batch.endpoints(target, |i, end, score| {
        actual[i].push((end, score));
        Continue(())
    });
    assert_eq!(flow, Ok(Continue(())));
    actual
}

fn check_batch(queries: &[&[u8]], target: &[u8], k: usize) {
    let batch = InfixBatch::new(queries, k).unwrap();
    let actual = batch_hits(&batch, queries.len(), target);
    for (i, &query) in queries.iter().enumerate() {
        let want = check(query, target, k);
        assert_eq!(actual[i], want, "index={i}, length={}, cutoff={k}", query.len());
    }
}

#[test]
fn infix_batch_rejects_empty_or_incompatible_queries() {
    assert!(InfixBatch::new(&[], 0).is_none());
    assert!(InfixBatch::new(&[b""], 0).is_none());
    assert!(InfixBatch::new(&[b"a", b"ab"], 1).is_none());
    assert!(InfixBatch::new(&[&[0; 65]], 0).is_none());
}

#[test]
fn infix_batch_keeps_duplicate_and_colliding_queries_across_lane_boundaries() {
    for (n, count) in [
        (1, 3),
        (8, 17),
        (15, 9),
        (23, 15),
        (31, 16),
        (32, 17),
        (33, 7),
        (63, 8),
        (64, 9),
    ] {
        // All queries share the same two-bit fingerprints, but not the same bytes.
        let patterns: Vec<Vec<_>> = (0..count - 1)
            .map(|i| (0..n).map(|j| ((73 * j) ^ (32 * i)) as u8).collect())
            .collect();
        let mut queries: Vec<_> = patterns.iter().map(Vec::as_slice).collect();
        queries.push(queries[0]);
        let mut target = [queries[0], queries[1], queries[count / 2], queries[0]].concat();
        target[n + n / 2] ^= 0x80;
        for k in [0, 1, 3, n - 1, n, usize::MAX] {
            check_batch(&queries, &target, k);
        }
        check_batch(&queries, b"", usize::MAX);
        check_batch(&queries, &target[..n - 1], 0);
    }
}

#[test]
fn infix_batch_keeps_single_surviving_seeds_at_every_stride_phase() {
    let source = b"ACGCTAGCTTGCAGCTGATATCCGACGATAGGTTGCTCCGTCTTACAGGATAGCATGCTGTCGATGTG";
    for (n, k) in [(23usize, 3), (38, 2), (64, 3)] {
        let q = &source[..n];
        let width = n / (k + 1);
        let stride = width.saturating_sub(8) + 1;
        let mut t = Vec::new();
        for intact in 0..=k {
            for phase in 0..stride {
                let mut hit = q.to_vec();
                for i in (0..=k).rev() {
                    if i == intact {
                        continue;
                    }
                    let at = i * width + i.min(n % (k + 1)) + 2;
                    match (i + intact + phase) % 3 {
                        0 => hit[at] = b'N',
                        1 => hit.insert(at, b'N'),
                        _ => {
                            hit.remove(at);
                        }
                    }
                }
                if !t.is_empty() {
                    t.resize((t.len() + 160).next_multiple_of(stride) + phase, b'X');
                }
                t.extend_from_slice(&hit);
            }
        }
        let other = vec![b'G'; n];
        check_batch(&[q, &other, &other, &other], &t, k);
    }
}

#[test]
fn exact_batch_preserves_close_ends_and_duplicates_across_fallbacks() {
    for n in [100, 351, 352, 703, 704] {
        let mut text = vec![b'C'; n];
        text[5..11].copy_from_slice(b"AATAAA");
        text[n - 10..].copy_from_slice(b"AATAAATAAA");
        check_batch(&[b"AATAAA", b"ATTAAA", b"AATAAA"], &text, 0);
    }
    let mut text = vec![b'C'; 8700];
    text[503..528].fill(b'A');
    text[4080..8260].fill(b'A');
    text[8511..8528].fill(b'A');
    // Overlaps within one strided bucket, a dense tile and sparse tails.
    for n in [6, 9, 13] {
        let a = &[b'A'; 13][..n];
        check_batch(&[a, a, &[b'T'; 13][..n]], &text, 0);
    }
}

#[test]
fn dense_prefix_does_not_lose_later_exact_hits() {
    let panel: &[&[u8]] = &[b"AAAAAA", b"AAAAAA", b"GGGGGG"];
    for len in [4095, 4096, 4097] {
        let mut target = vec![b'C'; len];
        // The duplicate lanes exhaust the first tile. Include an overlap
        // at its right seam and a different lane that matches only at EOF.
        target[..70].fill(b'A');
        target[124..132].fill(b'A');
        target[len - 6..].fill(b'G');
        check_batch(panel, &target, 0);
        target.fill(b'A');
        check_batch(panel, &target, 0);
    }
}

#[test]
fn infix_batch_keeps_shifted_triads_and_complementary_edges() {
    let mut state = 17u32;
    let mut base = || {
        state = state.wrapping_mul(1664525).wrapping_add(1013904223);
        b"ACGT"[(state >> 30) as usize]
    };
    let panel: [[u8; 29]; 129] = std::array::from_fn(|_| std::array::from_fn(|_| base()));
    // Exercise the two-edit lookbehind and lookahead on a ten-byte record.
    let queries = panel.each_ref().map(|q| &q[..12]);
    for (a, b) in [(2, 4), (5, 6), (7, 9)] {
        let mut hit = queries[64].to_vec();
        hit.remove(b);
        hit.remove(a);
        check_panel(&queries, &hit, 2, (64, 10));
    }
    for (n, k, edits) in [
        (12, 2, &[3, 7][..]),
        // Three edits inside both overlapping blocks: only the edges survive.
        (16, 3, &[5, 7, 9]),
        (20, 4, &[3, 9, 10, 16]),
        (24, 5, &[2, 6, 9, 15, 20]),
        (29, 5, &[3, 8, 19, 23, 25]),
    ] {
        let mut queries = panel.each_ref().map(|q| &q[..n]);
        queries[128] = queries[63];
        let mut target: Vec<_> = (0..4097).map(|_| base()).collect();
        for (end, insert) in [(513, false), (4097, true)] {
            let mut hit = queries[63].to_vec();
            for &at in edits.iter().rev() {
                if insert {
                    hit.insert(at, b'N');
                } else {
                    hit.remove(at);
                }
            }
            target[end - hit.len()..end].copy_from_slice(&hit);
        }
        check_panel(&queries, &target, k, (128, target.len()));
    }
}

#[test]
fn infix_batch_never_replays_ends_across_sparse_and_dense_tiles() {
    let q = b"ACGCTAGCTTGCAGCTGATATCC";
    let mut spanning = q.to_vec();
    for at in [20, 14, 8] {
        spanning.insert(at, b'N');
    }
    let mut t = vec![b'C'; 10_240];
    t[..q.len()].copy_from_slice(q);
    t[4400..7800].fill(b'A');
    // Maximum-length alignments ending at the first owned byte after each seam.
    for end in [4097, 8193] {
        t[end - spanning.len()..end].copy_from_slice(&spanning);
    }
    t.extend_from_slice(q);
    check_batch(&[q, &[b'A'; 23], q], &t, 3);
}

#[test]
fn infix_batch_break_stops_all_streams_including_later_tiles() {
    let q = b"ACGCTAGCTTGCAGCTGATATCC";
    let mut t = vec![b'C'; 8500];
    for at in [100, 400, 8200] {
        t[at..at + q.len()].copy_from_slice(q);
    }
    let dense = vec![b'A'; t.len()];
    for (target, k) in [(&t, 0), (&t, 3), (&dense, 3), (&t, usize::MAX)] {
        let batch = InfixBatch::new(&[q, q, &[b'A'; 23]], k).unwrap();
        let mut calls = 0;
        let flow = batch.endpoints(target, |_, _, _| {
            calls += 1;
            Break(())
        });
        assert_eq!(flow, Ok(Break(())));
        assert_eq!(calls, 1);
    }
}

// Use independent single-query searches instead of a full DP matrix per panel member.
fn check_panel(queries: &[&[u8]], target: &[u8], k: usize, stop: (usize, usize)) {
    let batch = InfixBatch::new(queries, k).unwrap();
    let actual = batch_hits(&batch, queries.len(), target);
    let mut want = Vec::new();
    for (i, &query) in queries.iter().enumerate() {
        want.clear();
        infix_endpoints_at_most(query, target, k, |end, score| want.push((end, score))).unwrap();
        assert_eq!(actual[i], want, "index={i}, length={}, cutoff={k}", query.len());
    }

    // Stop inside a stream, without assuming how different queries interleave.
    let mut stopped = false;
    let flow = batch.endpoints(target, |i, end, _| {
        assert!(!stopped);
        if (i, end) == stop {
            stopped = true;
            Break(())
        } else {
            Continue(())
        }
    });
    assert!(stopped);
    assert_eq!(flow, Ok(Break(())));
}

#[test]
fn infix_batch_large_dna_panels_keep_shifted_blocks_at_seams_and_eof() {
    let mut state = 42u32;
    let mut base = || {
        state = state.wrapping_mul(1664525).wrapping_add(1013904223);
        b"ACGT"[(state >> 30) as usize]
    };
    let panel: [[u8; 35]; 129] = std::array::from_fn(|_| std::array::from_fn(|_| base()));
    // A one-block deletion can consume the entire target without ever
    // supplying a full query-width word to the rolling scan.
    for n in [11, 14] {
        let queries = panel.each_ref().map(|p| &p[..n]);
        let mut target = queries[64].to_vec();
        target.remove(n / 2);
        check_panel(&queries, &target, 1, (64, n - 1));
    }
    for (n, k) in [(22, 3), (23, 3), (24, 3), (33, 5), (35, 5)] {
        let q = &b"ACGCTAGCTTGCAGCTGATATCCGACGATAGGTTG"[..n];
        let mut queries = panel.each_ref().map(|p| &p[..n]);
        queries[0] = q;
        queries[128] = q;
        let mut target: Vec<_> = (0..4096 + 73).map(|_| base()).collect();
        target[..n].copy_from_slice(queries[127]);

        // Two substitutions in each other block leave only the second block
        // within one edit. Move that edit across both sides of the split.
        let mut second = q.to_vec();
        second[3] = b'G';
        second[8] = b'G';
        let mut suffix = second.clone();
        if k == 5 {
            second[25] = b'G';
            second[28] = b'G';
            suffix[14] = b'G';
            suffix[19] = b'G';
        }
        let mut start = 2200;
        for cut in 10..n.min(25) {
            for insert in [false, true] {
                let mut hit = second.clone();
                if insert {
                    hit.insert(cut, b'A');
                } else {
                    hit.remove(cut);
                }
                target[start..start + hit.len()].copy_from_slice(&hit);
                start += 48;
            }
        }

        // Exact ends on the seam, or maximum-span hits at the first end after it.
        let mut spanning = q.to_vec();
        let shift = n % 2;
        if shift != 0 {
            for &at in [3, 8, 14, 19, 25][..k].iter().rev() {
                spanning.insert(at, b'G');
            }
        }
        for seam in [512, 1024, 2048, 4096] {
            let end = seam + shift;
            target[end - spanning.len()..end].copy_from_slice(&spanning);
        }

        // The final block alone survives, one byte short, with no padding to read.
        suffix.remove(n - 5);
        let start = target.len() - suffix.len();
        target[start..].copy_from_slice(&suffix);
        check_panel(&queries, &target, k, (0, 512 + shift));
    }
}

#[test]
fn infix_batch_large_binary_panel_rejects_projection_collisions_across_dense_tiles() {
    // Query zero uses raw two-bit symbols. Vary all but bits 1 and 2 so
    // the other 128 byte strings have exactly the same projected digits.
    let raw = [
        0u8, 3, 1, 2, 0, 2, 2, 3, 1, 0, 1, 3, 0, 0, 2, 1, 3, 2, 0, 3, 3, 1, 2,
    ];
    let panel: Vec<[u8; 23]> = (0u8..=128)
        .map(|i| std::array::from_fn(|j| raw[j] ^ (i.rotate_left(j as u32) & !6)))
        .collect();
    let mut queries: Vec<_> = panel.iter().map(|p| p.as_slice()).collect();
    queries.push(&[255; 23]);
    let mut target = vec![0x55; 4096 + 37];
    target[1100..3900].fill(255);
    for (i, start) in [(0, 0), (1, 196), (64, 970), (127, 4081), (128, 4110)] {
        target[start..start + 23].copy_from_slice(queries[i]);
    }
    check_panel(&queries, &target, 3, (129, 2049));
}

#[test]
fn infix_batch_large_index_keeps_first_and_last_query() {
    let q = [b'G'; 64];
    let other = [b'A'; 64];
    let mut queries = vec![other.as_slice(); 1200];
    queries[0] = &q;
    queries[1199] = &q;
    let batch = InfixBatch::new(&queries, 0).unwrap();
    let mut hits = Vec::new();
    let flow = batch.endpoints(&q, |i, end, score| {
        hits.push((i, end, score));
        Continue(())
    });
    assert_eq!(flow, Ok(Continue(())));
    hits.sort_unstable();
    assert_eq!(hits, [(0, 64, 0), (1199, 64, 0)]);
}
