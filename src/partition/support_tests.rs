use super::*;
use crate::tests::oracle::{Anchor, replay, scalar_row};

// Exhaust every nonnegative per-seed cost vector of sum <= s-4, not just
// binary disruption masks. Spare budget can be spent on a partial tail.
#[test]
fn last_visits_are_ordered_even_after_downward_jumps() {
    fn visit(s: usize, cost: &mut [usize; 13], j: usize) {
        if j < s {
            for total in cost[j]..=s-GROUP {
                cost[j+1] = total;
                visit(s, cost, j+1);
            }
            return;
        }
        let mut prev = None;
        for r in 0..=s-cost[s]-GROUP {
            let a = (0..=s).rfind(|&i| i == cost[i]+r).unwrap();
            assert!(a+GROUP <= s);
            for h in 1..=s-a { assert!(cost[a+h]-cost[a] < h); }
            if let Some(b) = prev {
                assert!(a > b);
                assert_eq!(a-b-1, cost[a]-cost[b]);
            }
            prev = Some(a);
        }
    }
    for s in GROUP..=12 { visit(s, &mut [0; 13], 0); }
}

// Bypass the production length, density and wide gates. Use the actual
// strip index and independently enumerate ALL target ranges, not one DP end.
fn ranges(piece: &[u8], target: &[u8], i: usize, n: usize, budget: usize, k: usize) -> usize {
    let m = target.len();
    let mut q = vec![0x9c; n];
    q[i..i+piece.len()].copy_from_slice(piece);
    let seeds = witnesses(&q, target, i, i+piece.len(), budget).unwrap();
    let cone = (-(((budget+n-m)/2) as i32), ((budget+m-n)/2) as i32);
    let support = supported(&seeds, k, cone);
    let mut count = 0;
    for a in 0..=m-(piece.len()-k) {
        let stop = m.min(a+piece.len()+k);
        let row = scalar_row(piece, &target[a..stop]);
        for (len, &cost) in row.iter().enumerate().skip(piece.len()-k) {
            let b = a+len;
            if cost > k || a.abs_diff(i) + cost + (m-b).abs_diff(n-i-piece.len()) > budget { continue; }
            let (lo, hi) = support.expect("legal placement lost all support");
            assert!(i as i32 + lo <= a as i32 && b as i32 <= (i+piece.len()) as i32 + hi,
                    "{a}..{b}, k={k}, support={lo}..={hi}");
            count += 1;
        }
    }
    count
}

#[test]
fn all_placements_after_indels_tails_and_crossings() {
    // Follows all match/substitute/query-only/target-only scripts through
    // two edits on six full seeds. Opposing and boundary indels are legal.
    fn scripts(q: &[u8], i: usize, t: &mut Vec<u8>, left: usize) {
        if i == q.len() {
            assert!(ranges(q, t, 0, q.len(), 6, 2) > 0);
        } else {
            t.push(q[i]);
            scripts(q, i+1, t, left);
            t.pop();
            if left > 0 {
                t.push(q[i]^255);
                scripts(q, i+1, t, left-1);
                t.pop();
                scripts(q, i+1, t, left-1);
            }
        }
        if left > 0 {
            t.push(0xff);
            scripts(q, i, t, left-1);
            t.pop();
        }
    }
    let q: Vec<u8> = (0u8..96).map(|x| x.wrapping_mul(197)).collect();
    scripts(&q[..48], 0, &mut Vec::new(), 2);
    for tail in 0..8 {
        let a = &q[..64+tail];
        let mut b = [&[255,0,128][..], a, &[17,0]].concat();
        b.insert(3+16, 0);
        b.remove(3+49);
        for i in 0..=5 { assert!(ranges(a, &b, i, b.len(), 12, 4) > 0); }
    }
    // Two disjoint compatible chains and a crossing, partial decoy.
    let t = [&q[..], &q[32..64], &q[..32], &q[..]].concat();
    assert!(ranges(&q, &t, 80, t.len(), 160, 0) >= 2);
}

#[test]
fn support_does_not_confuse_row_extrema_with_occurrences() {
    // Middle is the only complete placement. The two isolated copies of
    // its first four seeds give the first row misleading extrema.
    let q: Vec<u8> = (0..96).collect();
    let t = [&q[..32], &[255; 40], &q, &[255; 40], &q[..32]].concat();
    assert_eq!(ranges(&q, &t, 72, t.len(), 150, 0), 1);
    let mut full = vec![254; t.len()];
    full[72..168].copy_from_slice(&q);
    let rows = witnesses(&full, &t, 72, 168, 150).unwrap();
    assert_eq!((rows[0].lo, rows[0].hi), (-72, 136));
    assert_eq!(supported(&rows, 0, (-75,75)), Some((0,0)));
    assert_eq!(cheaper(&q, &t, &rows, 72, 0, full.len()), Some(true));
    // L=1 at the last possible start, with negative diagonal and tied
    // inclusive boundaries. A missing earlier row isn't a reason to prune.
    let make = |lo,hi| Seed { next:0, lo, hi };
    let empty = || make(i32::MAX, i32::MIN);
    let last = [empty(), empty(), make(-4,-4)];
    assert_eq!(supported(&last, 2, (-4,4)), Some((-6,-2)));
    assert_eq!(supported(&last, 2, (-3,4)), None);
    let tied = [make(-2,-2), make(0,0), empty()];
    assert_eq!(supported(&tied, 1, (-2,0)), Some((-1,-1)));
    // An arbitrarily wide set of ties must decline, never select one copy.
    let copies = [&q[..], &[0xff; 128], &q].concat();
    let n = 4096;
    let mut global = vec![0; n];
    global[112..208].copy_from_slice(&q);
    let mut text = vec![255; n];
    text[..copies.len()].copy_from_slice(&copies);
    let seeds = witnesses(&global, &text, 112, 208, n/8).unwrap();
    assert_eq!(cheaper(&q, &text, &seeds, 112, 0, n), None);
}

#[test]
fn replace_left_boundary_without_leaving_a_stale_run_or_cost() {
    // One extra A after the right flank of a clean cut. Every right-hand
    // piece can start one byte later for free. The joined prefix pays it.
    let mut state = 91u32;
    let mut q: Vec<_> = (0..MIN_LEN).map(|_| {
        state ^= state << 13; state ^= state >> 17; state ^= state << 5; state as u8
    }).collect();
    q[TILE..TILE+SEED].fill(b'A');
    q[TILE-1] = b'C';
    q[TILE+SEED] = b'G';
    let mut t = q.clone();
    t.insert(TILE+SEED, b'A');
    let seeds = witnesses(&q, &t, 0, MIN_LEN/4, MIN_LEN/8).unwrap();
    assert_eq!(cut(&q, &t, &seeds, (0,0), TILE), Some((TILE,TILE)));
    assert_eq!(score(&q, &t, usize::MAX), Some(1));
    let mut cuts = Vec::new();
    assert_eq!(solve(&q, &t, usize::MAX, Some(&mut cuts)), Some(1));
    assert!(cuts[0].0.0 >= 2*TILE);
    assert_eq!(cuts.iter().map(|p| p.1).sum::<usize>(), 1);
    let path = super::replay(&q, &t, 1, cuts).unwrap();
    replay(Anchor::Global, &q, &t, &path, 1);
}

fn bytes_without_ff() -> Vec<u8> {
    let mut x = 91273u32;
    (0..MIN_LEN + MAX_TILE).map(|_| {
        x ^= x << 13;
        x ^= x >> 17;
        x ^= x << 5;
        (x % 255) as u8
    }).collect()
}

#[test]
fn successive_reopenings_replace_only_their_own_cuts() {
    let mut q = bytes_without_ff();
    // Twice, the piece to the right of the cut can skip the extra A for
    // free. The second repair must not discard the first one's cost.
    for i in [TILE, 5 * TILE] {
        q[i - 1] = b'C';
        q[i..i + SEED].fill(b'A');
        q[i + SEED] = b'G';
    }
    let mut t = q.clone();
    for i in [5 * TILE, TILE] { t.insert(i + SEED, b'A'); }
    let mut cuts = Vec::new();
    assert_eq!(solve(&q, &t, usize::MAX, Some(&mut cuts)), Some(2));
    assert!(cuts.iter().all(|&((i, _), _)| i != TILE && i != 5 * TILE));
    assert_eq!(cuts.iter().filter(|(_, d)| *d == 1).count(), 2);
    replay(Anchor::Global, &q, &t, &super::replay(&q, &t, 2, cuts).unwrap(), 2);
}

#[test]
fn an_unprovable_early_or_late_piece_restarts_at_the_original_cutoff() {
    use crate::batch::{Aligner, Scoring};
    let q = bytes_without_ff();
    let mut worker = Aligner::new(Scoring::Levenshtein {
        mode: crate::affine::Mode::Global, max_distance: None,
    }).unwrap();
    for at in [4 * TILE, q.len() - 2 * MAX_TILE] {
        let mut t = q.clone();
        // Keep both ends untrimmable. Every 255 costs an edit, and
        // substitutions attain that lower bound.
        t[0] = 255;
        *t.last_mut().unwrap() = 255;
        t[at..at + MAX_TILE / 2].fill(255);
        let d = MAX_TILE / 2 + 2;
        assert!(matches!(align(&q, &t, usize::MAX), Probe::Switch(None)));
        for k in [0, d - 1, d, usize::MAX] {
            let want = (k >= d).then_some(d);
            assert_eq!(crate::distance_at_most(&q, &t, k).unwrap(), want);
            let path = crate::align_at_most(&q, &t, k).unwrap();
            assert_eq!(path.as_ref().map(|a| a.score), want);
            if let Some(a) = path { replay(Anchor::Global, &q, &t, &a, d); }
        }
        for (a, b, cost) in [(&q[..], &t[..], d), (b"x\0", b"\xff\0", 1)] {
            assert_eq!(worker.score(a, b).unwrap(), Some(cost));
            let path = worker.align(a, b).unwrap().unwrap();
            replay(Anchor::Global, a, b, &crate::Alignment {
                score: path.score, target: path.target, runs: path.runs,
            }, cost);
        }
    }
}

#[test]
fn duplicated_prefix_requires_repricing_several_cuts_together() {
    // The free start of any interior piece can skip a complete copy.
    // Only the prefix pays for it. Several apparent zero-cost pieces
    // must therefore disappear together, from both the score and path.
    let mut x = 0x325ac2b7u32;
    let q: Vec<_> = (0..MIN_LEN).map(|_| {
        x ^= x << 13;
        x ^= x >> 17;
        x ^= x << 5;
        x as u8
    }).collect();
    let d = 3 * TILE + SEED * GROUP;
    let t = [&q[..d], &q].concat();
    assert_eq!(score(&q, &t, usize::MAX), Some(d));
    let Probe::Hit(hit) = align(&q, &t, usize::MAX) else { panic!() };
    replay(Anchor::Global, &q, &t, &hit, d);
}

#[test]
fn literal_collisions_and_strip_edges() {
    // One bucket, many different words. A hash alone is never a witness.
    let q: Vec<_> = (0u8..32).collect();
    let mut t = q.clone();
    t[..8].copy_from_slice(&(1u64..).map(u64::to_le_bytes)
        .find(|x| x[..] != q[..8] && bucket(x,62) == bucket(&q,62)).unwrap());
    let seeds = witnesses(&q, &t, 0, 32, 4).unwrap();
    assert_eq!(supported(&seeds, 0, (-2,2)), None);
    // j=s-4; both directions of the global cone, including its endpoints.
    let q: Vec<u8> = (0..80).collect();
    let mut text = vec![128; 96];
    text[16..].copy_from_slice(&q);
    for j in 0..6 { text[16+8*j+3] ^= 1; }
    assert!(ranges(&q, &text, 8, 96, 22, 6) > 0);
    text.rotate_left(16);
    assert!(ranges(&q, &text, 8, 96, 22, 6) > 0);
    // A long gap can wipe out many groups; do not join the islands.
    let q: Vec<u8> = (0..=255).collect();
    let t = [&q[..80], &[0xff;24], &q[80..]].concat();
    assert!(ranges(&q, &t, 0, q.len(), 32, 24) > 0);
    // At capacity a final seed row must still be inspected.
    let mut rows: Vec<_> = (0..(MAX_TILE+TILE)/SEED+1-GROUP)
        .map(|_| Seed { next:0, lo:0, hi:0 }).collect();
    assert_eq!(supported(&rows, 0, (-1,1)), Some((0,0)));
    rows.last_mut().unwrap().lo = 1;
    assert!(supported(&rows, 0, (-1,1)).is_none());
}

#[test]
fn packed_dna_buckets_still_require_literal_matches() {
    // The prefix selects the packed hash. A and @ have the same two
    // address bits, so even a perfect look-ahead cannot certify this hit.
    let mut s = 185u32;
    let q: Vec<_> = (0..(4096 + GROUP) * SEED).map(|_| {
        s ^= s << 13;
        s ^= s >> 17;
        s ^= s << 5;
        b"ACGT"[s as usize % 4]
    }).collect();
    let mut t = q.clone();
    let i = q.iter().position(|&b| b == b'A').unwrap();
    t[i] = b'@';
    let rows = witnesses(&q, &t, 0, q.len(), 0).unwrap();
    let row = &rows[i / SEED];
    assert!(row.lo > row.hi);
    assert_eq!(rows.last().unwrap().lo, 0);
}

#[test]
fn collision_exhaustion_and_failed_proof_restart_instead_of_missing() {
    // A nonrepeat prefix with a dense strip of identical words defeats
    // the aggregate visit allowance even when the global sketch passes.
    let mut state = 7u32;
    let mut q: Vec<_> = (0..MIN_LEN+4096).map(|_| {
        state ^= state << 13; state ^= state >> 17; state ^= state << 5; state as u8
    }).collect();
    q[1024..3072].fill(0xff);
    let mut t = q.clone();
    for i in (0..q.len()).step_by(17) { t[i] ^= 1; }
    *t.last_mut().unwrap() ^= 1;
    assert!(!repetitive(&q));
    assert!(witnesses(&q, &t, 0, q.len()/4, q.len()/8).is_none());
    assert!(matches!(align(&q, &t, usize::MAX), Probe::Switch(None)));
    let d = rust_edlib::distance(&q, &t).unwrap();
    for k in [0, d-1, d, usize::MAX] {
        let want = (k >= d).then_some(d);
        assert_eq!(crate::distance_at_most(&q, &t, k).unwrap(), want);
        let path = crate::align_at_most(&q, &t, k).unwrap();
        assert_eq!(path.as_ref().map(|p| p.score), want);
        if let Some(path) = path { replay(Anchor::Global, &q, &t, &path, d); }
    }
}

#[test]
fn full_sample_needs_less_headroom_than_a_first_projection() {
    let q = bytes_without_ff();
    let mut t = q.clone();
    t[0] = 255;
    *t.last_mut().unwrap() = 255;
    let at = |depth, width| {
        match sampled_score(&q, &t, MIN_SLACK, depth, true, || width, &mut None) {
            Some(Probe::Hit(d)) => Some(d),
            None => None,
            _ => panic!("unexpected cutoff miss"),
        }
    };
    // Identical projected price. Only the mature sample pays for a cut.
    assert_eq!(at(256, 10_000), None);
    assert_eq!(at(512, 20_000), Some(2));
    assert_eq!(at(512, 24_576), None);
}

#[test]
fn paired_seed_dispatch_keeps_cutoffs_even_on_a_misleading_sample() {
    let mut q = bytes_without_ff();
    for c in &mut q[..128] { *c &= 1; }
    q[..5].copy_from_slice(&[0, 1, 1, 0, 1]);
    let mut t = q.clone();
    t.swap(0, 1);
    for c in t.iter_mut().step_by(32).skip(1) { *c = 255; }
    *t.last_mut().unwrap() = 255;
    // Target 1010 costs two from every prefix of 01101: no single
    // insertion in 011 or deletion from 01101 suffices. Each later
    // 255 needs another edit. A substitution script meets this bound.
    let d = t.len().div_ceil(32) + 2;
    assert!(binary_prefix(&q));
    assert!(!binary_prefix(&t));
    let mut proof = None;
    for k in [d - 1, d, usize::MAX] {
        let result = sampled_score(&q, &t, k, 512, false, || 1000, &mut proof);
        if k < d {
            assert!(matches!(result, Some(Probe::Exhausted { through }) if through == k));
        } else {
            assert!(matches!(result, Some(Probe::Hit(score)) if score == d));
        }
        assert!(proof.as_ref().unwrap().diagonal_score().is_none());
    }
}
