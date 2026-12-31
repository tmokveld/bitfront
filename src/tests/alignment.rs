use super::oracle::{Anchor, check_paths, replay};
use super::{scalar, scalar_infix, scalar_row};
use crate::{
    align_at_most, infix_align, infix_align_at_most, infix_distance, infix_distance_at_most,
    infix_locate, infix_locate_at_most, prefix_align_at_most,
};

#[test]
fn exhaustive_binary_alignment_paths_through_four_bytes() {
    let mut words = Vec::new();
    for len in 0..=4 {
        for bits in 0..(1 << len) {
            let word: Vec<u8> = (0..len)
                .map(|i| if bits & (1 << i) == 0 { 0 } else { 255 })
                .collect();
            let reversed = word.iter().rev().copied().collect::<Vec<_>>();
            words.push((word, reversed));
        }
    }
    // Includes empty queries and spans. A tied endpoint or script can be any optimum.
    for (query, rev_query) in &words {
        for (target, rev_target) in &words {
            let row = scalar_row(query, target);
            let global = row[target.len()];
            let prefix = row.into_iter().min().unwrap();
            let suffix = scalar_row(rev_query, rev_target).into_iter().min().unwrap();
            // `prefix` covers start zero. Each remaining row scores all prefixes
            // of that suffix, including the empty one.
            let infix = (1..=target.len())
                .flat_map(|start| scalar_row(query, &target[start..]))
                .fold(prefix, usize::min);
            assert_eq!(infix_distance(query, target).unwrap(), infix);
            let check_location = |hit: crate::Location| {
                assert_eq!(hit.score, infix);
                assert_eq!(scalar(query, &target[hit.target]), infix);
            };
            check_location(infix_locate(query, target).unwrap());
            for k in 0..=query.len() {
                assert_eq!(infix_distance_at_most(query, target, k).unwrap(), (infix <= k).then_some(infix));
                let hit = infix_locate_at_most(query, target, k).unwrap();
                assert_eq!(hit.is_some(), infix <= k);
                if let Some(hit) = hit { check_location(hit); }
            }
            for (anchor, score) in [
                (Anchor::Global, global),
                (Anchor::Prefix, prefix),
                (Anchor::Suffix, suffix),
                (Anchor::Infix, infix),
            ] {
                check_paths(anchor, query, target, score, &[0, score.saturating_sub(1), score, usize::MAX]);
            }
        }
    }
}

#[test]
fn bounded_infix_prefers_the_later_exact_match() {
    let query = b"ab";
    let target = b"_ax_ab_";
    assert_eq!(infix_distance_at_most(query, target, 1).unwrap(), Some(0));
    let hit = infix_align_at_most(query, target, 1).unwrap().unwrap();
    assert_eq!(hit.target, 4..6);
    replay(Anchor::Infix, query, target, &hit, 0);
}

#[test]
fn cigar_merges_by_output_code_without_expanding_or_wrapping_runs() {
    use crate::{Cigar, CigarFormat, Op, Run};

    let runs = [
        Run { op: Op::Match, len: usize::MAX },
        Run { op: Op::Mismatch, len: 1 },
        Run { op: Op::Insert, len: 2 },
        Run { op: Op::Insert, len: 1 },
        Run { op: Op::Delete, len: 4 },
    ];
    assert_eq!(
        Cigar::from_runs(&runs, CigarFormat::Standard).to_string(),
        format!("{}M3I4D", usize::MAX as u128 + 1)
    );
    assert_eq!(
        Cigar::from_runs(&runs, CigarFormat::Extended).to_string(),
        format!("{}=1X3I4D", usize::MAX)
    );
    assert_eq!(Cigar::from_runs(&[], CigarFormat::Extended).to_string(), "");
}

#[test]
fn run_cigar_formats_only_the_selected_span() {
    use crate::{Cigar, CigarFormat};

    let hit = infix_align(b"abcXef", b"__abcdef__").unwrap();
    assert_eq!(hit.target, 2..8);
    assert_eq!(hit.cigar(CigarFormat::Extended).to_string(), "3=1X2=");
    assert_eq!(Cigar::from_runs(&hit.runs, CigarFormat::Standard).to_string(), "6M");

    // The two private bytes are too far apart to align to each other in
    // two edits. Matching all sixteen shared letters forces both gap codes.
    let (q, t) = (b"ABCDEFxGHIJKLMNOP", b"__ABCDEFGHIJKL!MNOP__");
    let hit = infix_align(q, t).unwrap();
    replay(Anchor::Infix, q, t, &hit, 2);
    assert_eq!(hit.cigar(CigarFormat::Extended).to_string(), "6=1I6=1D4=");
    assert_eq!(hit.cigar(CigarFormat::Standard).to_string(), "6M1I6M1D4M");
}

fn check_infix(query: &[u8], target: &[u8]) {
    let d = scalar_infix(query, target);
    let check = |hit: crate::Location| {
        assert_eq!(hit.score, d);
        assert_eq!(scalar(query, &target[hit.target]), d);
    };
    assert_eq!(infix_distance(query, target).unwrap(), d);
    check(infix_locate(query, target).unwrap());
    let cutoffs = [0, d.saturating_sub(1), d, d + 1, usize::MAX];
    for k in cutoffs {
        assert_eq!(infix_distance_at_most(query, target, k).unwrap(), (d <= k).then_some(d));
        let hit = infix_locate_at_most(query, target, k).unwrap();
        assert_eq!(hit.is_some(), d <= k);
        if let Some(hit) = hit { check(hit); }
    }
    check_paths(Anchor::Infix, query, target, d, &cutoffs);
}

#[test]
fn infix_exact_match_after_a_false_prefix_seed() {
    let query: Vec<u8> = (0..65).collect();
    let mut target = [&query[..16], &query[..]].concat();
    target.resize(4096, 255);
    check_infix(&query, &target);
    assert_eq!(infix_locate(&query, &target).unwrap().target, 16..81);
}

#[test]
fn exact_infix_handles_overlapping_candidates_in_a_narrow_window() {
    let mut query = vec![0; 8192];
    query[8191] = 255;
    let mut target = vec![0; query.len() + 512];
    assert_eq!(infix_distance_at_most(&query, &target, 0), Ok(None));
    assert_eq!(infix_locate_at_most(&query, &target, 0), Ok(None));
    assert_eq!(infix_align_at_most(&query, &target, 0), Ok(None));
    *target.last_mut().unwrap() = 255;
    assert_eq!(infix_distance_at_most(&query, &target, 0), Ok(Some(0)));
    let hit = infix_align_at_most(&query, &target, 0).unwrap().unwrap();
    assert_eq!(hit.target, 512..target.len());
    replay(Anchor::Infix, &query, &target, &hit, 0);
}

#[test]
fn infix_indels_move_both_edges_of_the_candidate_window() {
    let query: Vec<u8> = (0..192).collect();
    // Only one intact 16-byte block. Inserting before or after it can
    // require the full cutoff on either side of the inferred diagonal.
    for intact in [0, 5, 11] {
        let mut target = vec![253; 191];
        for (i, block) in query.as_chunks::<16>().0.iter().enumerate() {
            target.extend_from_slice(&block[..8]);
            if i != intact { target.push(255); }
            target.extend_from_slice(&block[8..]);
        }
        target.extend_from_slice(&[254; 253]);
        check_infix(&query, &target);
    }
    // A shorter target leaves a single feasible start at the length gap.
    let shorter = [&query[..81], &query[84..]].concat();
    check_infix(&query, &shorter);
    check_infix(&query, &[&[255; 23][..], &shorter, &[254; 17]].concat());
}

#[test]
fn infix_restarts_keep_all_starts_and_the_original_cutoff() {
    let query: Vec<u8> = (0..192).collect();
    let mut dense = query.clone();
    dense[..24].fill(255);
    check_infix(&query, &dense);
    // Every block is disrupted. A miss at a smaller probe bound cannot
    // rule out the optimum at the caller's bound.
    let mut core = query.clone();
    for byte in core.iter_mut().step_by(16) { *byte = 255; }
    check_infix(&query, &[&[254; 211][..], &core, &[253; 97]].concat());
    // Two separated clusters: the first is close, the last is better.
    let target = [&dense[..], &[254; 321], &query[..]].concat();
    check_infix(&query, &target);
}

#[test]
fn infix_keeps_the_only_intact_seed_at_every_target_word_phase() {
    // Every seed shares its first word. Only the first seed survives, so
    // overwriting a colliding entry can incorrectly reject the inclusive hit.
    let query: Vec<_> = (0..128).map(|i| if i % 16 < 8 { 0 } else { i as u8 }).collect();
    let mut core = query.clone();
    for i in (26..128).step_by(16) { core[i] = 255; }
    for phase in 0..8 {
        let mut target = vec![253; 184 + phase];
        target.extend_from_slice(&core);
        target.extend_from_slice(&[254; 163]);
        check_infix(&query, &target);
    }
}

#[test]
fn infix_keeps_a_single_intact_seed_through_indels_and_partial_blocks() {
    // Force all k edits to one side of the only intact seed. With the
    // last seed intact, its start is the last valid start in the target.
    for (len, k) in [
        (6, 2), (6, 3), (8, 2), (8, 7), (9, 6), (16, 3),
        (8, 15), (10, 10), (12, 9), (14, 8),
    ] {
        let query: Vec<u8> = (0..(k + 1) * len).map(|i| i as u8).collect();
        for intact in [0, k] {
            for insert in [false, true] {
                let mut core = Vec::new();
                for (i, seed) in query.chunks_exact(len).enumerate() {
                    core.extend_from_slice(&seed[..3]);
                    if i == intact || insert { core.push(seed[3]); }
                    if i != intact && insert { core.push(255); }
                    core.extend_from_slice(&seed[4..]);
                }
                for phase in 0..16 {
                    let prefix = if len >= 9 || query.len() > 64 { 256 } else { 32 };
                    let mut target = vec![254; prefix + phase];
                    target.extend_from_slice(&core);
                    check_infix(&query, &target);
                }
            }
        }
    }
}

#[test]
fn infix_paired_retry_recovers_a_gap_only_span_at_either_edge() {
    // No 16-byte seed survives. At cutoff 17 the last six-byte seed
    // and its one-edit partner are the only witness for the retry.
    // At the left edge the winning end is exactly query.len() - 17.
    let query: Vec<u8> = (0..108).collect();
    let core: Vec<_> = query.iter().copied().filter(|&b| b >= 102 || b % 6 != 3).collect();
    for start in [0, 1024 - core.len()] {
        let mut target = [255; 1024];
        target[start..start + core.len()].copy_from_slice(&core);
        check_infix(&query, &target);
    }
}

#[test]
fn short_infix_checks_each_offset_of_a_repeated_seed() {
    // The middle copy is the only intact seed. Both other diagonals miss.
    let query = b"abcdefghabcdefghabcdefgh";
    let mut target = [255; 79];
    target[29..53].copy_from_slice(query);
    target[31] = 0;
    target[50] = 0;
    check_infix(query, &target);
    assert_eq!(infix_locate_at_most(query, &target, 2).unwrap().unwrap().target, 29..53);
}

#[test]
fn infix_restarts_after_decoys_without_losing_a_better_match() {
    for (n, k) in [(18, 2), (24, 2), (64, 3), (128, 8), (128, 9)] {
        let query: Vec<u8> = (0..n as u8).collect();
        let mut target = query.clone();
        target[3] = 255;
        for _ in 0..20 {
            target.extend_from_slice(&query[..n / (k + 1)]);
            target.extend_from_slice(&[254; 16]);
        }
        // Keep the incumbent if nothing improves it, but not if a later
        // exact match was still unseen when the scan became too expensive.
        for score in [1, 0] {
            if score == 0 { target.extend_from_slice(&query); }
            assert_eq!(infix_distance_at_most(&query, &target, k), Ok(Some(score)));
            let hit = infix_locate_at_most(&query, &target, k).unwrap().unwrap();
            assert_eq!(hit.score, score);
            assert_eq!(scalar(&query, &target[hit.target]), score);
            check_paths(Anchor::Infix, &query, &target, score, &[k]);
        }
    }
}

#[test]
fn infix_cutoff_survives_decoys_and_damage_to_every_sixteen_byte_block() {
    let query: Vec<u8> = (0..128).collect();
    // Eight edits leave one 14-byte seed, but none of the longer seeds.
    // A dense prefix must not turn the reduced probe's miss into a rejection.
    let mut target = vec![254; 256];
    for decoys in [0, 8, 9, 20] {
        target.truncate(256);
        for _ in 0..decoys {
            target.extend_from_slice(&query[..14]);
            target.extend_from_slice(&[254; 16]);
        }
        let start = target.len();
        target.extend_from_slice(&query);
        for j in (3..128).step_by(16) { target[start + j] = 255; }
        check_infix(&query, &target);
        target[start + 100] = 255;
        check_infix(&query, &target);
    }
}

fn check_streamed_hit(q: &[u8], t: &[u8], k: usize, score: usize, span: std::ops::Range<usize>) {
    assert_eq!(infix_distance_at_most(q, t, k), Ok(Some(score)));
    let loc = infix_locate_at_most(q, t, k).unwrap().unwrap();
    assert_eq!(loc.score, score);
    assert_eq!(loc.target, span);
    let path = infix_align_at_most(q, t, k).unwrap().unwrap();
    assert_eq!(path.target, span);
    replay(Anchor::Infix, q, t, &path, score);
}

#[test]
fn short_infix_distinguishes_full_seeds_with_the_same_six_byte_key() {
    // Every seed has the same leading key. The first is the sole intact
    // seed and is last in its collision chain. Exercise both table sizes.
    for len in [8, 9] {
        let q: Vec<u8> = (0..7 * len).map(|i| if i % len < 6 { 0 } else { i as u8 }).collect();
        for size in [255, 256, 257, 258, 16383, 16384, 16385, 16386] {
            let start = size - q.len();
            let mut t = vec![255; start];
            t.extend_from_slice(&q);
            for i in 1..7 { t[start + i * len + 6] = 254; }
            check_streamed_hit(&q, &t, 6, 6, start..size);
            t[start + 6] = 254;
            assert_eq!(infix_distance_at_most(&q, &t, 6), Ok(None));
            assert_eq!(infix_locate_at_most(&q, &t, 6), Ok(None));
            assert_eq!(infix_align_at_most(&q, &t, 6), Ok(None));
        }
    }
}

#[test]
fn short_infix_constant_seed_keeps_the_hit_crossing_a_tile_boundary() {
    let mut q: Vec<u8> = (0..64).collect();
    q[18..31].fill(127);
    let mut core = q.clone();
    for j in [44, 36, 28, 20, 12, 4] { core.insert(j, 254); }
    let start = 64 * 1024 - 1;
    let mut t = vec![127; start];
    t.extend_from_slice(&core);
    t.extend_from_slice(&[255; 80]);
    check_streamed_hit(&q, &t, 6, 6, start..start + core.len());
}

#[test]
fn streamed_infix_includes_the_last_byte_of_the_overlap() {
    const TILE: usize = 64 * 1024;
    let q: Vec<u8> = (0..64).collect();
    let mut core = q.clone();
    for j in [39, 23, 7] { core.insert(j, 255); }
    // The only intact seed is in the next tile. Starting one byte later
    // would lose the first query byte and exceed the inclusive cutoff.
    let mut t = vec![254; TILE - 1];
    t.extend_from_slice(&core);
    t.extend_from_slice(&[253; 100]);
    check_streamed_hit(&q, &t, 3, 3, TILE - 1..TILE + 66);
    assert_eq!(infix_distance_at_most(&q, &t, 2), Ok(None));
    assert_eq!(infix_locate_at_most(&q, &t, 2), Ok(None));
    assert_eq!(infix_align_at_most(&q, &t, 2), Ok(None));
}

#[test]
fn streamed_infix_dense_tile_can_miss_win_or_be_improved_later() {
    const TILE: usize = 64 * 1024;
    let q: Vec<u8> = (0..64).collect();
    let mut t = vec![255; 2 * TILE + 1024];
    t[100..164].copy_from_slice(&q);
    t[103] = 254;
    t[119] = 254;
    // Repeated partial matches exhaust the second tile's work budget.
    for pos in (TILE + 512..TILE + 4096).step_by(32) {
        t[pos..pos + 16].copy_from_slice(&q[..16]);
    }
    check_streamed_hit(&q, &t, 3, 2, 100..164);
    let second = TILE + 8000..TILE + 8064;
    t[second.clone()].copy_from_slice(&q);
    t[second.start + 5] = 254;
    check_streamed_hit(&q, &t, 3, 1, second);
    let third = t.len() - q.len()..t.len();
    t[third.clone()].copy_from_slice(&q);
    check_streamed_hit(&q, &t, 3, 0, third);
}

#[test]
fn streamed_infix_finds_the_only_good_hit_after_many_scattered_decoys() {
    let q: Vec<u8> = (0..128).collect();
    let mut t = vec![255; 90_000];
    for start in (0..60_000).step_by(600) {
        t[start..start + 16].copy_from_slice(&q[..16]);
    }
    let span = 80_000..80_128;
    t[span.clone()].copy_from_slice(&q);
    for j in (3..96).step_by(16) { t[span.start + j] = 254; }
    check_streamed_hit(&q, &t, 6, 6, span);
}

#[test]
fn infix_regions_rank_equal_and_improving_distant_windows() {
    let query: Vec<u8> = (0..112).collect();
    let mut t = [254; 1450];
    for edits in [2, 3, 1] {
        for start in [35, 921] { t[start..start + query.len()].copy_from_slice(&query); }
        for i in 0..edits { t[35 + i * 16 + 1] = 255; }
        // The later copy keeps more distinct seeds when the two tie.
        t[921 + 6..921 + 8].fill(255);
        check_infix(&query, &t);
        let hit = infix_locate(&query, &t).unwrap();
        assert_eq!(hit.score, edits.min(2));
        // Pairwise location, unlike best-hit panel search, permits either tie.
        assert!((edits <= 2 && hit.target.start == 35) || (edits >= 2 && hit.target.start == 921));
    }
}

#[test]
fn infix_only_the_seed_beyond_the_support_mask_survives() {
    let query: Vec<u8> = (0..65 * 16).map(|i| (i / 16 * 3 + i % 16) as u8).collect();
    let mut core = query.clone();
    for i in 0..64 { core[16 * i + 1] = 255; }
    let t = [&query[..16], &[254; 1024], &core].concat();
    assert_eq!(infix_distance_at_most(&query, &t, 63), Ok(None));
    let hit = infix_align_at_most(&query, &t, 64).unwrap().unwrap();
    assert_eq!(hit.target, t.len() - core.len()..t.len());
    replay(Anchor::Infix, &query, &t, &hit, 64);
}

#[test]
fn infix_substitution_bound_must_cover_bytes_outside_the_seed_window() {
    let core: Vec<u8> = (1..=192).collect();
    let mut query = core.clone();
    for i in (0..160).step_by(5) { query[i] = if i % 2 == 0 { 0 } else { 255 }; }
    let mut target = [&[253; 153][..], &core, &[253; 201]].concat();
    check_infix(&query, &target);
    // The first candidate needs 32 substitutions. The better placement
    // contains both missing symbols, but has no intact 16-byte seed.
    let mut better = query.clone();
    for i in (7..192).step_by(16) { better[i] = 254; }
    target.extend_from_slice(&better);
    check_infix(&query, &target);
}

#[test]
fn infix_full_width_and_one_more_start_preserve_inclusive_hits() {
    for (n, d) in [(1024, 16), (1025, 64), (8192, 128)] {
        let mut state = 0x0866_8df1_8276_773bu64;
        let core: Vec<u8> = (0..n).map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state % 251) as u8
        }).collect();
        let mut query = core.clone();
        // Each 255 is absent from every possible target span. Substituting
        // them on the core attains the lower bound without a quadratic oracle.
        for i in 0..d { query[i * n / d] = 255; }
        for padding in [3 * d, 3 * d + 1] {
            let mut target = vec![254; padding];
            target.extend_from_slice(&core);
            let cutoffs = [d - 1, d, n, usize::MAX];
            for k in cutoffs {
                let expected = (k >= d).then_some(d);
                assert_eq!(infix_distance_at_most(&query, &target, k).unwrap(), expected);
                let location = infix_locate_at_most(&query, &target, k).unwrap();
                assert_eq!(location.as_ref().map(|h| h.score), expected);
                if let Some(hit) = location {
                    assert_eq!(crate::distance(&query, &target[hit.target]), Ok(d));
                }
            }
            check_paths(Anchor::Infix, &query, &target, d, &cutoffs);
        }
    }
}

#[test]
fn neighboring_seed_diagonals_cover_drift_and_still_allow_a_later_winner() {
    let mut state = 0x8ae2_b7d4_8826_445b_u64;
    for edits in [7, 8, 9, 16, 64, 128] {
        let n = if edits > 64 { 8192 } else { 2048 };
        let mut q: Vec<_> = (0..n).map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 57) as u8
        }).collect();
        // Each missing marker must be edited. Deleting alternate markers
        // moves the intact 16-byte seeds across several diagonals.
        let mut core = q.clone();
        for j in (0..edits).rev() {
            let i = 19 + j * n / edits;
            q[i] = 255;
            if j % 2 == 0 { core.remove(i); }
        }
        let mut target = [&[254; 768][..], &core, &[254; 768]].concat();
        let end = 768 + core.len();
        assert_eq!(infix_distance_at_most(&q, &target, edits - 1), Ok(None));
        check_streamed_hit(&q, &target, edits, edits, 768..end);
        let start = target.len();
        target.extend_from_slice(&q);
        check_streamed_hit(&q, &target, edits, 0, start..start + n);
    }
}

#[test]
fn seeded_infix_finds_an_exact_copy_despite_a_long_prefix_decoy() {
    let query = b"ACGT".repeat(256);
    let mut target = query.repeat(16);
    for &byte in b"TN" {
        target[query.len() - 1] = byte;
        let k = query.len();
        assert_eq!(infix_distance_at_most(&query, &target, k), Ok(Some(0)));
        let hit = infix_locate_at_most(&query, &target, k).unwrap().unwrap();
        assert_eq!(hit.score, 0);
        assert_eq!(&target[hit.target], &query);
        check_paths(Anchor::Infix, &query, &target, 0, &[0, k]);
    }
}

#[test]
fn infix_across_word_and_cutoff_boundaries() {
    for len in [63, 64, 65, 127, 128, 129, 257] {
        let query: Vec<u8> = (0..len).map(|i| (i % 251) as u8).collect();
        for stride in [1, 3, 37] {
            let mut core = query.clone();
            for b in core.iter_mut().step_by(stride) { *b = 255; }
            core.insert(len / 2, 254);
            core.remove(len / 4);
            // A poorer earlier match, then two tied copies of the edited core.
            let target = [[255; 31].as_slice(), &query[..len / 3], &[254; 67], &core, &[255; 19], &core].concat();
            for (q, t) in [(query.as_slice(), target.as_slice()), (target.as_slice(), query.as_slice())] {
                check_infix(q, t);
            }
        }
    }
}

#[test]
fn skewed_global_paths_replay_in_both_directions_at_the_length_bound() {
    // Matching trim on both ends, several separated gap runs, and tied A's.
    let target = [b"head".as_slice(), &[b'x'; 241], b"AABA", &[b'y'; 193], b"BCz", b"tail"].concat();
    for (query, extra) in [(b"headAABCtail".as_slice(), 0), (b"headAAB\xfftail", 1)] {
        // The absent byte is reached late; it requires one substitution beyond the gap.
        let gap = target.len() - query.len();
        let score = gap + extra;
        assert_eq!(scalar(query, &target), score);
        for (q, t) in [(query, target.as_slice()), (target.as_slice(), query)] {
            check_paths(Anchor::Global, q, t, score, &[gap - 1, gap, gap + 1, usize::MAX]);
        }
    }
}

#[test]
fn global_trace_crosses_a_long_gap_at_the_inline_history_boundary() {
    let q = [b'A'; 513];
    // Two substitutions beyond the gap give a three-diagonal strip.
    // At 174 edits its guarded rows exactly fill the short trace; one
    // more requires checkpoint replay with the split inside the gap.
    for d in [174, 175] {
        let mut t = [&q[..256], &[255; 173][..d - 2], &q[256..]].concat();
        t[0] = 255;
        *t.last_mut().unwrap() = 255;
        // Every 255 needs an edit, and removing the middle block then
        // substituting both ends attains that lower bound.
        for (q, t) in [(&q[..], &t[..]), (&t[..], &q[..])] {
            check_paths(Anchor::Global, q, t, d, &[d - 1, d, d + 1]);
        }
    }
}

#[test]
fn clustered_edits_around_a_shifted_or_repetitive_interior() {
    // The first extra mismatch can hide the entire matching run at a
    // density sample. A free tail must not move the pinned end of the hit.
    for (left, right, shift) in [(16, 0, 0), (17, 0, 1), (32, 33, 0), (33, 33, 0), (65, 64, 9)] {
        let middle: Vec<_> = (0..1152).map(|i| (i % if shift == 0 { 7 } else { 241 }) as u8).collect();
        let mut q = [&vec![250; left][..], &middle, &vec![251; right]].concat();
        let mut t = [&vec![252; left + shift][..], &middle, &vec![253; right + 1]].concat();
        let row = scalar_row(&q, &t);
        let d = row[t.len()];
        super::check(&q, &t, d);
        check_paths(Anchor::Global, &q, &t, d, &[d - 1, d, 512]);
        t.extend_from_slice(&[254; 173]);
        let d = *row.iter().min().unwrap();
        super::check_anchor::<false>(&q, &t, d);
        check_paths(Anchor::Prefix, &q, &t, d, &[d - 1, d]);
        q.reverse();
        t.reverse();
        super::check_anchor::<true>(&q, &t, d);
        check_paths(Anchor::Suffix, &q, &t, d, &[d - 1, d]);
    }
}

#[test]
fn global_trace_after_matching_islands_checks_the_diagonal() {
    // Both fronts cross the same islands before hitting a dense middle.
    // One middle needs every substitution; the other hides a cheap shift.
    let island: Vec<_> = (0..95).map(|i| (i % 29) as u8).collect();
    let strand = |end: &[u8], guard: u8, center: &[u8]| {
        [&b"pre"[..], end, &island, &[guard; 30], center, &[guard; 30], &island, end, b"post"].concat()
    };
    let q = strand(b"AC", b'G', &b"AC".repeat(33));
    for center in [b"GT".repeat(33), b"CA".repeat(33)] {
        let t = strand(b"CA", b'T', &center);
        let d = scalar(&q, &t);
        super::check(&q, &t, d);
        check_paths(Anchor::Global, &q, &t, d, &[d - 1, d, 130]);
    }
}

#[test]
fn matching_interior_does_not_certify_a_score_or_limit_a_restart() {
    // A real exact island in otherwise unrelated inputs can look like an
    // easy middle. Neither the diagonal nor the apparent shift is binding.
    let q: Vec<_> = (0..1100).map(|i| (i % 29) as u8).collect();
    let mut t: Vec<_> = (0..1101).map(|i| (i % 31) as u8).collect();
    t[157..957].copy_from_slice(&q[150..950]);
    let row = scalar_row(&q, &t);
    let d = row[t.len()];
    super::check(&q, &t, d);
    check_paths(Anchor::Global, &q, &t, d, &[d - 1, d]);
    let d = *row.iter().min().unwrap();
    super::check_anchor_row::<false>(&q, &t, &row);
    check_paths(Anchor::Prefix, &q, &t, d, &[d - 1, d]);
}

#[test]
fn long_gap_strips_preserve_the_full_bound_after_a_speculative_miss() {
    let q: Vec<_> = (0..4096).map(|i| (i % 251) as u8).collect();
    for gap in [129, 320, 1500] {
        for extra in [1, 4, 5, 17, 36] {
            let mut t = q.clone();
            for i in 0..extra { t[11 + i * 198 % 4000] = 255; }
            t.splice(2048..2048, std::iter::repeat_n(254, gap));
            // Keep both ends of the gap in the core after trimming.
            t[q.len() + gap - 13] = 255;
            let d = gap + extra + 1;
            assert_eq!(rust_edlib::distance(&q, &t), Ok(d));
            for (a, b) in [(&q, &t), (&t, &q)] {
                super::check(a, b, d);
                check_paths(Anchor::Global, a, b, d, &[d - 1, d, gap + 32, gap + 33, usize::MAX]);
            }
        }
    }
}

#[test]
fn thin_anchored_trace_restores_the_pinned_match_across_checkpoints() {
    // One edit of slack over the gap. Both sides of the old dense
    // storage limit must restore the pinned match in input coordinates.
    for d in [10_718, 10_719] {
        let mut q = b"pin".to_vec();
        q.resize(q.len() + d, 255);
        q.extend_from_slice(b"AB");
        let mut t = *b"pinCAB";
        let row = scalar_row(&q, &t);
        assert_eq!(row.iter().min(), Some(&d));
        super::check_anchor_row::<false>(&q, &t, &row);
        check_paths(Anchor::Prefix, &q, &t, d, &[d - 1, d, d + 1]);
        q.reverse();
        t.reverse();
        super::check_anchor_row::<true>(&q, &t, &row);
        check_paths(Anchor::Suffix, &q, &t, d, &[d - 1, d, d + 1]);
    }
}

#[test]
fn alignment_trims_only_the_ends_it_pins() {
    // Both ends match globally, but retaining the match at the free end of
    // either anchored alignment would require consuming the intervening bytes.
    let query = b"BA";
    let target = b"BXBXXA";
    check_paths(Anchor::Global, query, target, 4, &[3, 4]);
    check_paths(Anchor::Prefix, query, target, 1, &[0, 1]);
    check_paths(Anchor::Suffix, query, target, 1, &[0, 1]);
}

#[test]
fn suffix_indels_replay_in_forward_order() {
    // The optimum drops Q from the query and X from the target at distinct places.
    let query = b"abcQdefgh";
    let target = b"ZZZZabcdeXfgh";
    let score = (0..=target.len()).map(|i| scalar(query, &target[i..])).min().unwrap();
    assert_eq!(score, 2);
    check_paths(Anchor::Suffix, query, target, score, &[score - 1, score]);
}

fn check_with_free_flanks(query: &[u8], core: &[u8], score: usize) {
    let flank = [b'G'; 4096];
    let target = [&flank[..], core, &flank].concat();
    let cutoffs = [score - 1, score, query.len(), usize::MAX];
    check_paths(Anchor::Global, query, core, score, &cutoffs);
    check_paths(Anchor::Prefix, query, &target[flank.len()..], score, &cutoffs);
    check_paths(Anchor::Suffix, query, &target[..flank.len() + core.len()], score, &cutoffs);
}

#[test]
fn anchored_extensions_stop_at_each_chunk_boundary_in_both_directions() {
    // Stop before, on and after the extension sample. Neither free
    // flank can supply a missing zero, so every 255 costs one edit.
    for edits in [15, 16, 17, 33] {
        for gap in [7, 8, 9, 39, 40, 41, 71, 72, 73] {
            let query = vec![0; (edits - 1) * (gap + 1) + 1];
            let mut core = query.clone();
            for x in core.iter_mut().step_by(gap + 1) {
                *x = 255;
            }
            check_with_free_flanks(&query, &core, edits);
        }
    }
}

#[test]
fn sparse_indels_replay_across_long_free_flanks() {
    let edits = 40;
    let mut core = vec![b'A'; 128];
    for _ in 0..edits {
        core.extend_from_slice(&[b'A'; 24]);
        core.push(b'C');
    }
    core.extend_from_slice(&[b'A'; 128]);
    let query = vec![b'A'; core.len() - edits];
    // Every C needs an edit. Dropping even one C at the free end would
    // shorten the span by more than 2 * edits, leaving it too short to tie.
    check_with_free_flanks(&query, &core, edits);
}

#[test]
fn dense_edits_still_give_exact_paths_at_the_cutoff() {
    let query = [b'A'; 1665];
    let mut core = query;
    // Sparse progress before a dense patch, with shared bytes at both ends.
    for (i, byte) in core[64..query.len() - 64].iter_mut().enumerate() {
        if i % 24 == 0 || (384..1152).contains(&i) {
            *byte = b'C';
        }
    }
    // Each C requires an edit. Any omitted C also shortens the span by one
    // relative to the query, costing at least as much as consuming it.
    let score = core.iter().filter(|&&byte| byte == b'C').count();
    check_with_free_flanks(&query, &core, score);
}

#[test]
fn many_spaced_substitutions_still_give_an_exact_path() {
    // Exercise disjoint mismatch alphabets on both sides of the old
    // checkpoint limit and the denser spacing that favors Myers.
    for (edits, spacing) in [(1408, 12), (1409, 12), (1537, 8)] {
        let query = vec![b'A'; spacing * (edits - 1) + 1];
        let mut target = query.clone();
        for byte in target.iter_mut().step_by(spacing) {
            *byte = b'C';
        }
        // Each C needs an edit, and substitutions suffice. Both ends
        // mismatch so trimming cannot move the checkpoint boundary.
        check_paths(Anchor::Global, &query, &target, edits, &[edits - 1, edits]);
    }
}

#[test]
fn replay_at_both_checkpoint_strides_and_the_history_ceiling() {
    for d in [127, 128, 129, 255, 256, 257, 319, 320, 321, 512, 513, 2560, 2561] {
        let mut q: Vec<_> = (0..(d - 1) * 17 + 1).map(|i| (i % 251) as u8).collect();
        let mut t = q.clone();
        for x in q.iter_mut().step_by(17) { *x = 255; }
        t.remove(17);
        // The unequal lengths rule out a diagonal certificate. Deleting
        // one marker and substituting the others attains the lower bound
        // in every span mode: no target byte can match a marker.
        assert_eq!(rust_edlib::distance(&q, &t), Ok(d));
        check_paths(Anchor::Global, &q, &t, d, &[d - 1, d]);
        if d <= 513 {
            check_paths(Anchor::Prefix, &q, &t, d, &[d - 1, d]);
            check_paths(Anchor::Suffix, &q, &t, d, &[d - 1, d]);
        }
    }
}

#[test]
fn global_forecasts_restart_with_the_original_cutoff() {
    let q = vec![b'A'; 10_000];
    // At spacing 5 the path exceeds history; at 8 it fits but is costly.
    // Each C costs an edit; all but one can be substituted, with one gap.
    // Unequal lengths rule out the diagonal shortcut on bounded calls.
    for (spacing, d) in [(5, 2001), (8, 1251)] {
        let mut t = vec![b'A'; 10_001];
        for byte in t.iter_mut().step_by(spacing) { *byte = b'C'; }
        for (q, t) in [(&q, &t), (&t, &q)] {
            check_paths(Anchor::Global, q, t, d, &[d - 1, d, d + 1, usize::MAX]);
        }
    }
}

#[test]
fn underestimated_myers_band_retries_a_dense_middle() {
    let q = vec![b'A'; 10_000];
    let mut t = vec![b'A'; q.len() + 1];
    let last = t.len() - 1;
    for (i, byte) in t.iter_mut().enumerate() {
        let edge = i.min(last - i);
        let spacing = if edge < 640 { 8 } else { 2 };
        if edge % spacing == 0 { *byte = b'C'; }
    }
    // The ends predict far fewer edits than the dense middle needs. Every C
    // costs one edit, and one of them absorbs the one-byte length gap.
    let d = t.iter().filter(|&&x| x == b'C').count();
    for (q, t) in [(&q, &t), (&t, &q)] {
        check_paths(Anchor::Global, q, t, d, &[d - 1, d, d + 1, usize::MAX]);
    }
}

fn bytes_without_ff(len: usize) -> Vec<u8> {
    let mut state = 17u32;
    (0..len).map(|_| {
        state ^= state << 13;
        state ^= state >> 17;
        state ^= state << 5;
        (state % 255) as u8
    }).collect()
}

#[test]
fn certified_global_pieces_restore_flanks_and_cross_strip_boundaries() {
    let mut q = bytes_without_ff(82_301);
    let mut t = q.clone();
    // Each new 255 costs at least one edit. The construction attains it.
    for i in (0..t.len() - 2).step_by(31) { t[i..i + 3].fill(255); }
    for i in [256, 8192, 20_573, 65_536] { t.insert(i, 255); }
    let d = t.iter().filter(|&&x| x == 255).count();
    for (a, b) in [(&q, &t), (&t, &q)] {
        assert_eq!(crate::partition::score(a, b, d), Some(d));
        let crate::dispatch::Probe::Hit(path) = crate::partition::align(a, b, d) else {
            panic!("expected a certified path");
        };
        replay(Anchor::Global, a, b, &path, d);
        assert!(matches!(crate::partition::align(a, b, d - 1),
            crate::dispatch::Probe::Exhausted { through } if through == d - 1));
    }
    for bytes in [&mut q, &mut t] {
        bytes.splice(..0, [0, 255, 0]);
        bytes.extend_from_slice(&[0, 255]);
    }
    for (a, b) in [(&q, &t), (&t, &q)] {
        check_paths(Anchor::Global, a, b, d, &[0, d - 1, d, d + 1, usize::MAX]);
        assert_eq!(crate::distance(a, b), Ok(d));
        assert_eq!(crate::distance_at_most(a, b, d - 1), Ok(None));
        assert_eq!(crate::distance_at_most(a, b, d), Ok(Some(d)));
    }
}

#[test]
fn repetitive_global_strip_refusal_is_not_a_cutoff_miss() {
    // The early pieces have valid cuts. An index over the repetitive
    // suffix runs out of work; no partial score or runs may escape.
    let mut q = bytes_without_ff(68_928);
    q.resize(72_000, 0);
    let mut t = q.clone();
    for i in (0..t.len()).step_by(20) { t[i..i + 2].fill(255); }
    assert_eq!(crate::partition::score(&q, &t, 7200), None);
    assert!(matches!(crate::partition::align(&q, &t, 7200), crate::dispatch::Probe::Switch(_)));
    check_paths(Anchor::Global, &q, &t, 7200, &[7199, 7200]);
    assert_eq!(crate::distance_at_most(&q, &t, 7200), Ok(Some(7200)));
}

#[test]
fn bounded_global_substitutions_and_a_cheaper_indel_path() {
    // No globally novel byte. At changed sites {0, 65} and {130, 255} are
    // disjoint, then a rotation introduces overlapping symbols and cheaper gaps.
    let q: Vec<_> = [0u8, 65, 130, 255].into_iter().cycle().take(1536).collect();
    let mut t = q.clone();
    for i in (16..1520).step_by(8) {
        t[i..i + 2].copy_from_slice(&[130, 255]);
    }
    let check = |a: &[u8], b: &[u8], d: usize| {
        for (a, b) in [(a, b), (b, a)] {
            for k in [d - 1, d] {
                assert_eq!(crate::distance_at_most(a, b, k).unwrap(), (k >= d).then_some(d));
                let path = align_at_most(a, b, k).unwrap();
                assert_eq!(path.is_some(), k >= d);
                if let Some(hit) = path { replay(Anchor::Global, a, b, &hit, d); }
            }
        }
    };
    let substitutions = q.iter().zip(&t).filter(|(x, y)| x != y).count();
    check(&q, &t, substitutions);
    t[512..1312].rotate_left(1);
    let d = scalar(&q, &t);
    assert!(d < q.iter().zip(&t).filter(|(x, y)| x != y).count());
    check(&q, &t, d);
}

#[test]
fn inconclusive_global_proof_can_fall_back_to_an_exact_path() {
    let mut query = [b'A'; 1536];
    let mut target = query;
    target[..240].fill(b'C');
    target[1296..].fill(b'C');
    // Both mismatch directions occur immediately, and dense edits at both
    // ends leave too little progress for native checkpoint traceback.
    query[0] = b'C';
    target[0] = b'A';
    let query = [b"head".as_slice(), &query, b"tail"].concat();
    let target = [b"head".as_slice(), &target, b"tail"].concat();
    let score = scalar(&query, &target);
    check_paths(Anchor::Global, &query, &target, score, &[score - 1, score]);
}

#[test]
fn mixed_indels_replay_with_slack_at_either_anchor() {
    let mut query = Vec::new();
    let mut core = Vec::new();
    let mut state = 0x0866_8df1_8276_773b_u64;
    for i in 0..288 {
        // The first and second halves drift in opposite directions. Each
        // edit is separated by a variable-length, pseudorandom match stretch.
        match (i < 144, i % 4) {
            (true, 0 | 1) | (false, 0) => query.push(250),
            (true, 2) | (false, 1 | 2) => core.push(251),
            _ => {
                query.push(250);
                core.push(251);
            }
        }
        if i == 287 {
            break;
        }
        for _ in 0..(15 + i % 5) {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            let byte = (state >> 57) as u8;
            query.push(byte);
            core.push(byte);
        }
    }

    let row = scalar_row(&query, &core);
    let global = row[core.len()];
    let prefix = row.iter().copied().min().unwrap();
    // Ending before or after the last target marker ties, with no preference
    // required of the public path API.
    assert_eq!((row[core.len() - 1], global), (prefix, prefix));
    let rev_query: Vec<_> = query.iter().rev().copied().collect();
    let rev_core: Vec<_> = core.iter().rev().copied().collect();
    let suffix = scalar_row(&rev_query, &rev_core).into_iter().min().unwrap();
    // No flank byte can match. Removing a free-end flank column either
    // discards a deletion or exchanges a substitution for an insertion,
    // so the scalar row over the core suffices for the flanked oracle.
    let flank = [255; 8192];
    let prefix_target = [&core[..], &flank].concat();
    let suffix_target = [&flank[..], &core].concat();
    for (anchor, target, score) in [
        (Anchor::Global, &core[..], global),
        (Anchor::Prefix, &prefix_target, prefix),
        (Anchor::Suffix, &suffix_target, suffix),
    ] {
        assert!(score > 256, "{anchor:?}: {score}");
        check_paths(anchor, &query, target, score, &[score - 1, score, score + 37, usize::MAX]);
    }
}

#[test]
fn anchored_hit_can_use_the_last_byte_allowed_by_the_cutoff() {
    let query = b"0123456789abcdefGHIJKLMNOPQRSTUV";
    let core = b"0123456789abcdefXYZGHIJKLMNOPQRSTUV";
    let flank = [255; 4096];
    let prefix_target = [&core[..], &flank].concat();
    let suffix_target = [&flank[..], core].concat();
    // The three nonmatching bytes occur too far from either edge to avoid
    // with fewer edits. At that score the whole core is the unique span.
    let score = core.len() - query.len();
    let rev_query: Vec<_> = query.iter().rev().copied().collect();
    let rev_core: Vec<_> = core.iter().rev().copied().collect();
    for (anchor, target, row) in [
        (Anchor::Prefix, &prefix_target, scalar_row(query, core)),
        (Anchor::Suffix, &suffix_target, scalar_row(&rev_query, &rev_core)),
    ] {
        assert_eq!(row[core.len()], score);
        assert!(row[..core.len()].iter().all(|&earlier| earlier > score));
        check_paths(anchor, query, target, score, &[score - 1, score, score + 1, usize::MAX]);
    }
}

#[test]
fn one_edit_above_the_length_gap_can_choose_a_shorter_span() {
    // The full target needs four edits; dropping the free-end C needs just three.
    check_paths(Anchor::Prefix, b"xxxAB", b"ABC", 3, &[2, 3]);
    check_paths(Anchor::Suffix, b"BAxxx", b"CBA", 3, &[2, 3]);
}

#[test]
fn high_score_two_run_anchored_path_does_not_reserve_per_edit() {
    const EDITS: usize = 512;
    let mut query = [b'C'; EDITS + 1];
    query[EDITS] = b'A';
    // At the exact gap only the whole target fits; one extra edit also admits
    // the empty span. Both searches must return the compact two-run optimum.
    for k in [EDITS, EDITS + 1] {
        let hit = prefix_align_at_most(&query, b"A", k).unwrap().unwrap();
        replay(Anchor::Prefix, &query, b"A", &hit, EDITS);
        assert_eq!(hit.runs.len(), 2);
        assert!(hit.runs.capacity() < EDITS / 8, "retained capacity should follow runs, not edits");
    }
}
