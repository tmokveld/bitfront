use super::*;
use crate::graph::{Aligner, Alignment, SINK, SOURCE, adaptive::Worker, tests::oracle::Input};

// Called on the script enumeration panels. No dispatch and no retry
// can hide a bad narrow answer or an unnecessary refusal. Move the
// limit of a mask through the best price. Report the full placement.
pub(in crate::graph) fn both_widths<const N: usize, const F: usize>(
    core: &Worker<N, F>, ends: Ends, dag: &Dag, q: &[u8], (start, end): (usize, usize), want: &Alignment,
) {
    let p = core.prices;
    let path = Some(want.score);
    let mut cache = Vec::new();
    let req = Request { prices: p, ends, query: q, dag, cutoff: want.score };
    let lengths = Lengths::new(dag).unwrap().unwrap();
    let progress = (N == 1 && ends == Ends::Global)
        .then(|| Progress::new(dag, p.extend[0] as usize).unwrap());
    let mut trials = vec![(true, Trial::FULL)];
    for limit in [want.score.saturating_sub(1), want.score, want.score + 1, want.score + 7] {
        if !ends.anchored() { continue; }
        // No mask means that even the necessary gaps cost too much.
        match Envelope::new(&lengths, q.len(), p.gaps(limit), ends) {
            Some(mask) => {
                trials.push((limit >= want.score, Trial { limit, mask: Some(mask) }));
                if let Some(p) = &progress {
                    let mask = mask.moving(p, limit);
                    trials.push((limit >= want.score, Trial { limit, mask: Some(mask) }));
                }
            }
            None => assert!(limit < want.score),
        }
    }
    for (found, trial) in trials {
        for path in [path, None] {
            let byte = attempt::<u8, N, F>(req, path, trial, &mut cache).unwrap();
            let word = attempt::<u16, N, F>(req, path, trial, &mut cache).unwrap();
            for answer in [byte, word] {
                assert_eq!(answer.as_ref().map(|a| a.score), found.then_some(want.score));
                let Some(Answer { hit, .. }) = answer else { continue };
                let hit = hit.as_ref().map(|p| (p.start, p.end, &p.alignment));
                assert_eq!(hit, path.map(|_| (start, end, want)));
            }
        }
    }
}

fn fields<T: Lane>(input: &Input, q: &[u8], p: Prices, k: Option<usize>) {
    scatter::<T, 1, 3>(input, q, p, k, Ends::Global);
}

// Scatter through the original outgoing arcs in query-major order.
// Permit no incoming step at a masked destination. Keep every paid
// field even at vertices which never occur on a minimum walk.
fn scatter<T: Lane, const N: usize, const F: usize>(
    input: &Input, q: &[u8], p: Prices<N>, k: Option<usize>, ends: Ends,
) {
    let mut dag = Dag::new(&input.nodes, &input.edges).unwrap();
    dag.reverse_incoming();
    let w = dag.width();
    let c = Fees::<T, N>::new(p).unwrap();
    let cap = c.limit().unwrap() as u128 + 1;
    let mut next = vec![vec![]; w];
    let rank = |id| (0..w).find(|&v| dag.id(v) == id).unwrap();
    for &(u, v) in &input.edges {
        if v != SINK { next[rank(u)].push(rank(v)); }
    }
    let lengths = Lengths::new(&dag).unwrap().unwrap();
    let mask = k.map(|k| Envelope::new(&lengths, q.len(), p.gaps(k), ends).unwrap());
    let span = |j: usize| mask.as_ref().map_or(0..w, |b| {
        b.span(j * STRIP + 1, q.len().min((j + 1) * STRIP))
    });
    let dead = [u128::MAX / 2; F];
    let mut rows = vec![vec![dead; w]; q.len() + 1];
    rows[0][0][H] = 0;
    for i in 0..=q.len() {
        let active = if i == 0 { 0..w } else { span((i - 1) / STRIP) };
        for v in 0..w {
            if !active.contains(&v) { rows[i][v] = dead; continue; }
            let free = i == 0 && ends == Ends::Infix;
            let here = rows[i][v];
            let best = if free { 0 } else { *here.iter().min().unwrap() };
            rows[i][v][H] = best;
            if i < q.len() {
                for f in 0..N {
                    let k = 1 + 2 * f;
                    rows[i + 1][v][k] = (best + p.first[f]).min(here[k] + p.extend[f]);
                }
            }
            for &u in &next[v] {
                if !free {
                    for f in 0..N {
                        let k = 2 + 2 * f;
                        let d = &mut rows[i][u][k];
                        *d = (*d).min(best + p.first[f]).min(here[k] + p.extend[f]);
                    }
                }
                if i < q.len() {
                    let pair = &mut rows[i + 1][u][H];
                    let fee = if q[i] == dag.byte(u) { 0 } else { p.mismatch };
                    *pair = (*pair).min(best + fee);
                }
            }
        }
    }

    let mut border = vec![[T::default(); F]; w];
    c.start(ends, &dag, &mut border);
    let mut tiles = vec![[[T::default(); STRIP]; F]; w];
    for (j, part) in q.chunks(STRIP).enumerate() {
        let active = span(j);
        let base = Border { first: 0, cells: &border };
        T::fill(c, &dag, &lanes(part), base, &mut tiles[..active.len()], Flat(active.start), active.clone());
        for row in 0..=part.len() {
            let view = Layer { border: base, tiles: &tiles, lo: active.start, hi: active.end, row };
            for (v, expected) in rows[j * STRIP + row].iter().enumerate() {
                let a: Cell<N> = view.at(v);
                let mut prices = [a.best.min(cap); F];
                for f in 0..N {
                    prices[1 + 2 * f] = a.insert[f].min(cap);
                    prices[2 + 2 * f] = a.delete[f].min(cap);
                }
                let want = expected.map(|x| x.min(cap));
                assert_eq!(prices, want, "strip {j}, row {row}, rank {v}, cap {cap}");
            }
        }
        border.fill([T::TOP; F]);
        for (v, tile) in active.zip(&tiles) {
            border[v] = std::array::from_fn(|f| tile[f][STRIP - 1]);
        }
    }
}

#[test]
fn hidden_fields_and_partial_strips() {
    let q = (0..=255).rev().collect::<Vec<_>>();
    let mut input = Input::chain(&q);
    input.edges.extend([(SOURCE, 6), (32, 61), (11, 17), (240, SINK)]);
    for n in [1, 8, 15, 16, 17, 63, 64, 65, 129, 251, 256] {
        for (x, o, e) in [(1, 0, 1), (249, 4, 7), (2, 5, 1), (255, 238, 17), (40, 238, 16)] {
            let p = Aligner::new(x, o, e).unwrap().core.prices;
            if e < 17 { fields::<u8>(&input, &q[..n], p, None); }
            fields::<u16>(&input, &q[..n], p, None);
        }
    }
    // A cheap deletion on a shorter branch should keep extending
    // through the join, even when the first parent has another price.
    let mut join = Input::chain(&[0; 128]);
    join.edges.extend([(3, 128), (16, 125), (126, SINK)]);
    let hard = Aligner::new(100, 5, 1).unwrap().core.prices;
    fields::<u8>(&join, &[255; 145], hard, None);
    fields::<u16>(&join, &[255; 145], hard, None);

    let p = Aligner::new(5, 2, 1).unwrap().core.prices;
    for budget in [0, 1, 31, 32, 88, 239] {
        fields::<u8>(&input, &q[..251], p, Some(budget));
        fields::<u16>(&input, &q, p, Some(budget));
    }
}

#[test]
fn consecutive_edges_across_moving_spans() {
    // Each shifted span starts with a chain edge from outside it.
    // Nearby joins also need the tile from a nonconsecutive rank.
    let q: Vec<_> = (0..273).map(|i| (i * 73) as u8).collect();
    let mut input = Input::chain(&q);
    input.edges.extend([(62, 65), (124, 130), (191, 194), (249, 258)]);
    let p = Aligner::new(3, 1, 1).unwrap().core.prices;
    for budget in [0, 2, 17] {
        fields::<u8>(&input, &q, p, Some(budget));
        fields::<u16>(&input, &q, p, Some(budget));
    }
    // Both children of the fork have the same sole parent. At
    // least one of them must read a tile other than the last one.
    let diamond = Input {
        nodes: vec![(11, b'A'), (2, b'C'), (9, b'G'), (5, b'T')],
        edges: vec![(SOURCE, 11), (11, 2), (11, 9), (2, 5), (9, 5), (5, SINK)],
    };
    fields::<u8>(&diamond, b"AGT", p, None);
    fields::<u16>(&diamond, b"ACT", p, None);
}

fn compare(input: &Input, q: &[u8], (x, o, e): (usize, usize, usize)) -> Alignment {
    let mut dag = Dag::new(&input.nodes, &input.edges).unwrap();
    dag.reverse_incoming();
    let mut a = Aligner::new(x, o, e).unwrap();
    let want = a.with_stride(q, &dag, q.len().isqrt().max(1)).unwrap();
    assert_eq!(a.score(q, &dag), Ok(want.score));
    if want.score != 0 {
        assert_eq!(a.score_at_most(q, &dag, want.score - 1), Ok(None));
        assert_eq!(a.align_at_most(q, &dag, want.score - 1), Ok(None));
    }
    assert_eq!(a.align_at_most(q, &dag, want.score).unwrap().as_ref(), Some(&want));
    assert_eq!(a.align(q, &dag).as_ref(), Ok(&want));
    want
}

#[test]
fn ceilings_are_exclusive_and_retries_are_exact() {
    let input = Input::chain(&[b'A'; 18]);
    let dag = Dag::new(&input.nodes, &input.edges).unwrap();
    let p = Aligner::new(2, 5, 1).unwrap().core.prices;
    for n in [239, 240, 255, 256, 65_527, 65_528, 65_535, 65_536] {
        let q = vec![b'A'; n + 13];
        let want = compare(&input, &q, (2, 5, 1));
        assert_eq!(want.score, n);
        let req = Request { prices: p, ends: Ends::Global, query: &q, dag: &dag, cutoff: n };
        let byte = attempt::<u8, 1, 3>(req, Some(n), Trial::FULL, &mut Vec::new()).unwrap();
        let word = attempt::<u16, 1, 3>(req, Some(n), Trial::FULL, &mut Vec::new()).unwrap();
        assert_eq!(byte.and_then(|a| a.hit).map(|p| p.alignment).as_ref(), (n < 240).then_some(&want));
        assert_eq!(word.and_then(|a| a.hit).map(|p| p.alignment).as_ref(), (n < 65_528).then_some(&want));
    }
    for fees in [(255, 239, 16), (256, 238, 17), (65_535, 0, 9_362), (65_536, 0, 9_363)] {
        compare(&input, &[b'A'; 24], fees);
    }
}

#[test]
fn joins_and_gaps_across_checkpoints() {
    let mut input = Input::chain(&[b'X'; 300]);
    input.edges.extend([(SOURCE, 54), (270, SINK), (SOURCE, SINK)]);
    for i in 1..=145 { input.edges.push((i, 222)); }
    for n in [23, 24, 127, 128, 129, 191, 192, 193, 257, 299, 385] {
        let mut q = vec![b'X'; n];
        q[n / 4..3 * n / 4].fill(0);
        for fees in [(2, 5, 1), (25, 3, 1), (255, 0, 2)] { compare(&input, &q, fees); }
    }
}

// Store every possible number of strips per slab and poison the unused
// end of each row. On replay even a full checkpoint can have a shorter
// logical view when the winning path ends before the last rank.
fn refills<T: Lane>(dag: &Dag, q: &[u8], p: Prices, want: &Alignment) {
    let fees = Fees::<T>::new(p).unwrap();
    let count = q.len().div_ceil(STRIP);
    let lengths = Lengths::new(dag).unwrap().unwrap();
    let progress = Progress::new(dag, p.extend[0] as usize).unwrap();
    let mut narrowed = false;
    for groups in 1..=count {
        let saved = count.div_ceil(groups);
        let mask = Envelope::new(&lengths, q.len(), p.gaps(want.score), Ends::Global).unwrap();
        let pitch = (0..count).map(|j| {
            mask.span(j * STRIP + 1, q.len().min((j + 1) * STRIP)).len()
        }).max().unwrap();
        assert!(pitch < dag.width());
        let mut borders = vec![[T::default(); 3]; dag.width() + (saved + groups - 2) * pitch];
        let mut tiles = vec![[[T::default(); STRIP]; 3]; groups * pitch];
        for envelope in [mask, mask.moving(&progress, want.score)] {
            let mut table = Table {
                dag, query: q, fees, envelope: Some(envelope), spans: Vec::new(), limit: want.score,
                groups, saved, pitch, borders: &mut borders, tiles: &mut tiles,
            };
            let answer = table.solve(Ends::Global, p, want.score).unwrap().unwrap();
            assert_eq!(answer.hit.as_ref().map(|p| &p.alignment), Some(want));
            assert_eq!(table.spans.len(), if envelope.changes() { count } else { 0 });
            for (j, span) in table.spans.iter().enumerate() {
                let before = envelope.strip(j, q.len());
                assert!(before.start <= span.start && span.end <= before.end);
                narrowed |= span.len() < before.len();
            }
        }
    }
    assert!(narrowed);
}

#[test]
fn shifted_rows_and_uneven_refills() {
    let seq = (0..508).map(|i| (i * 43) as u8).collect::<Vec<_>>();
    let mut input = Input::chain(&seq);
    input.edges.extend([(51, 55), (302, 307), (409, 421), (500, SINK)]);
    let dag = Dag::new(&input.nodes, &input.edges).unwrap();
    let mut a = Aligner::new(2, 5, 1).unwrap();
    for n in [447, 448, 449, 500, 508] {
        let q = [&seq[..123], &[0xff; 19], &seq[123..n]].concat();
        let want = a.with_stride(&q, &dag, 17).unwrap();
        refills::<u8>(&dag, &q, a.core.prices, &want);
        refills::<u16>(&dag, &q, a.core.prices, &want);
        assert_eq!(a.score(&q, &dag), Ok(want.score));
        assert_eq!(a.align(&q, &dag), Ok(want));
    }
}

#[test]
fn reverse_matches_stop_at_joins_and_open_gaps() {
    let seq: Vec<_> = (0..513).map(|i| ((i * 37) % 251) as u8).collect();
    let mut input = Input::chain(&seq);
    input.edges.extend([(13, 17), (185, 191), (255, 257), (380, 387), (469, SINK)]);
    let mut dag = Dag::new(&input.nodes, &input.edges).unwrap();
    dag.reverse_incoming();
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let mut inserted = [255; 65];
    // Row 128 looks like a match at the sole-parent rank 127.
    // The open gap crossing that boundary must keep its first
    // inserted byte instead of turning it into a pair.
    inserted[0] = seq[126];
    let split = [&seq[..127], &inserted, &seq[127..]].concat();
    // Also cross a boundary at a join.
    inserted[0] = seq[190];
    let mut mid = seq.clone();
    mid[193] ^= 1;
    for q in [
        seq.clone(), seq[1..].to_vec(), seq[..469].to_vec(), mid, split,
        // Use the second incoming edge in physical order.
        [&seq[..185], &seq[190..]].concat(),
        [&seq[..191], &inserted, &seq[191..]].concat(),
        [&seq[..191], &seq[256..]].concat(),
    ] {
        let want = a.with_stride(&q, &dag, 13).unwrap();
        refills::<u8>(&dag, &q, a.core.prices, &want);
        refills::<u16>(&dag, &q, a.core.prices, &want);
        assert_eq!(a.align(&q, &dag), Ok(want));
    }
}

#[test]
fn packed_reservation_limit_and_refusal() {
    fn check<const F: usize>() {
        let max = KEEP_BYTES / size_of::<State<u16, F>>();
        let mut kept = Vec::<State<u16, F>>::new();
        let mut spill = vec![];
        storage(&mut kept, &mut spill, max - 1).unwrap();
        storage(&mut kept, &mut spill, max).unwrap();
        assert_eq!(kept.capacity(), max);
        assert_eq!(spill.capacity(), 0);
        storage(&mut kept, &mut spill, max + 1).unwrap();
        assert_eq!((kept.capacity(), spill.capacity()), (max, max + 1));
        let mut failed = Vec::new();
        assert_eq!(storage(&mut kept, &mut failed, usize::MAX), Err(Error::InputTooLong));
        assert_eq!(failed.capacity(), 0);
        assert_eq!(storage(&mut kept, &mut failed, 9).unwrap().len(), 9);
        assert_eq!(kept.capacity(), max);
    }
    check::<3>();
    check::<5>();
}

#[test]
fn a_topological_order_can_still_require_unmasked_strips() {
    use crate::graph::adaptive::{Engine, Route};
    let mut g = Input::chain(&[b'A'; 128]);
    g.nodes.push((129, b'Y'));
    g.edges.extend([(SOURCE, 129), (129, SINK)]);
    let original = Dag::new(&g.nodes, &g.edges).unwrap();
    // Put the one-byte arm first. Its remaining length is zero.
    // The next rank can still consume another 127 graph bytes.
    let level = (0..original.width()).map(|v| match original.id(v) {
        SOURCE => 0, 129 => 1, id => id + 1,
    }).collect::<Vec<_>>();
    let (dag, _) = original.by_level(&level).unwrap();
    assert_eq!((dag.id(1), dag.id(2)), (129, 1));
    let mut q = [b'A'; 128];
    q[64] = b'X';
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let want = a.align(&q, &original).unwrap();
    assert_eq!(want.score, 2);
    assert!(Lengths::new(&original).unwrap().is_some());
    assert!(Lengths::new(&dag).unwrap().is_none());
    let direct = Route { wave: None, strips: true, engine: Some(Engine::Strips) };
    for k in [1, 2, 3] {
        assert_eq!(a.score_at_most(&q, &dag, k), Ok((k >= 2).then_some(2)));
        assert_eq!(a.core.control.last, direct);
        assert_eq!(a.align_at_most(&q, &dag, k).unwrap().as_ref(), (k >= 2).then_some(&want));
        assert_eq!(a.core.control.last, direct);
    }
}

#[test]
fn reuse_across_widths_and_placements() {
    let chain = |n| {
        let input = Input::chain(&vec![b'Z'; n]);
        Dag::new(&input.nodes, &input.edges).unwrap()
    };
    let small = chain(128);
    let medium = chain(384);
    let outlier = chain(12_000);
    let mut worker = Aligner::new(2, 5, 1).unwrap();
    let mut reference = Aligner::new(2, 5, 1).unwrap();
    reference.core.control.force = super::super::adaptive::Force::Wide;
    let warm = worker.align(&[b'Z'; 127], &small).unwrap();
    let capacity = worker.core.capacities();
    assert!(capacity.0 == 0 && capacity.1 > 0);

    // Neither a byte trial nor a full word retry on this input fits
    // the retention cap. The old allocation is still usable afterwards.
    let q = [b'Z'; 63];
    assert_eq!(worker.align_at_most(&q, &outlier, 100), Ok(None));
    let long = worker.align(&q, &outlier).unwrap();
    assert_eq!(long.score, 12_000 - q.len() + 5);
    assert!(long.walk.iter().copied().eq(1..=12_000));
    assert_eq!(worker.core.capacities(), capacity);
    assert_eq!(worker.align(&[b'Z'; 127], &small), Ok(warm));
    assert_eq!(worker.core.capacities(), capacity);

    for (i, (g, n, byte)) in [
        (&medium, 384, 0), (&small, 128, b'Z'), (&medium, 47, 255),
        (&medium, 381, b'Z'), (&small, 190, 0), (&small, 128, b'Z'),
    ].into_iter().enumerate() {
        let q = vec![byte; n];
        let want = reference.with_stride(&q, g, 9).unwrap();
        worker.core.packed().fill([0, u16::MAX, i as u16]);
        assert_eq!(worker.score(&q, g), Ok(want.score));
        worker.core.packed().fill([0; 3]);
        assert_eq!(worker.align_at_most(&q, g, want.score), Ok(Some(want)));
        let (wide, packed) = worker.core.capacities();
        assert!(packed > 0 && packed * size_of::<State<u16>>() <= KEEP_BYTES);
        assert_eq!(wide, 0);
        if i == 2 {
            assert_eq!(worker.align_prefix(&q, g), reference.align_prefix(&q, g));
            assert!(matches!(worker.core.capacities(), (0, 1..)));
            assert_eq!(worker.score_infix(&q, g), reference.score_infix(&q, g));
            assert!(matches!(worker.core.capacities(), (0, 1..)));
        }
    }
    assert_eq!(worker.score(b"Z", &small), Ok(132));
    let (wide, packed) = worker.core.capacities();
    assert_eq!(packed, 0);
    assert!(wide > 0 && wide * size_of::<Cell>() <= KEEP_BYTES);
}

#[test]
fn inclusive_cutoff_survives_width_changes() {
    let mut input = Input::chain(&[b'C'; 275]);
    input.edges.extend([(2, 237), (SOURCE, 18), (151, SINK)]);
    let dag = Dag::new(&input.nodes, &input.edges).unwrap();
    let mut a = Aligner::new(2, 5, 1).unwrap();
    for n in [127, 128, 256, 275, 276, 512, 2047, 2048, 2049] {
        let q = vec![b'C'; n];
        let want = a.with_stride(&q, &dag, 31).unwrap();
        assert_eq!(a.align_at_most(&q, &dag, want.score).unwrap().as_ref(), Some(&want));
        if let Some(k) = want.score.checked_sub(1) {
            assert_eq!(a.score_at_most(&q, &dag, k), Ok(None));
            assert_eq!(a.align_at_most(&q, &dag, k), Ok(None));
        }
        assert_eq!(a.score_at_most(&q, &dag, want.score), Ok(Some(want.score)));
    }
}

#[test]
fn mask_covers_every_affordable_walk_cut() {
    // Enumerate complete paths on raw IDs. Charge only the unavoidable
    // gap bytes on each side of a cut. Include calls that could start
    // or finish at an internal vertex and the direct empty path. A
    // prefix may stop after any byte of a path.
    let mut cuts = [0; 2];
    for n in 0..=4 {
        crate::graph::tests::exhaustive::ordered(n, |input| {
            let Some(paths) = input.paths() else { return };
            let dag = Dag::new(&input.nodes, &input.edges).unwrap();
            let lengths = Lengths::new(&dag).unwrap().unwrap();
            let mut rank = vec![0; n + 1];
            for v in 1..dag.width() { rank[dag.id(v)] = v; }
            for m in 1..=5 {
                for gaps in 0..=5 {
                    for (ends, cuts) in [Ends::Global, Ends::Prefix].into_iter().zip(&mut cuts) {
                        let mask = Envelope::new(&lengths, m, gaps, ends);
                        for i in 1..=m {
                            let active = mask.as_ref().map_or(0..0, |h| h.span(i, i));
                            for path in &paths {
                                let len = path.ids.len();
                                for (j, v) in [SOURCE].into_iter().chain(path.ids.iter().copied()).enumerate() {
                                    let stop = if ends == Ends::Global { len..=len } else { j..=len };
                                    if stop.into_iter().any(|end| i.abs_diff(j) + (m - i).abs_diff(end - j) <= gaps) {
                                        assert!(active.contains(&rank[v]));
                                        *cuts += 1;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        });
    }
    assert_eq!(cuts, [2_937_439, 3_387_339]);
}

#[test]
fn moving_bounds_cover_walks_from_every_border_cut() {
    // At row 64 give just one rank the full prefix price. A live
    // insertion there can continue across the border without opening.
    // For the suffix count only unavoidable gap bytes, even if several
    // separate gaps would actually be needed.
    let mut checked = 0;
    for n in 0..=4 {
        crate::graph::tests::exhaustive::ordered(n, |input| {
            let Some(paths) = input.paths() else { return };
            let dag = Dag::new(&input.nodes, &input.edges).unwrap();
            let lengths = Lengths::new(&dag).unwrap().unwrap();
            let progress = Progress::new(&dag, 3).unwrap();
            let mut rank = vec![0; n + 1];
            for v in 1..dag.width() { rank[dag.id(v)] = v; }
            for path in paths {
                let cuts: Vec<_> = [SOURCE].into_iter().chain(path.ids).map(|v| rank[v]).collect();
                for (j, &u) in cuts.iter().enumerate() {
                    let prefix = STRIP - j;
                    let paid = 7 + 3 * prefix;
                    let cell = [paid as u16, paid as u16, u16::MAX];
                    let row = Border { first: u, cells: &[cell] };
                    for (k, &v) in cuts.iter().enumerate().skip(j) {
                        let tail = cuts.len() - 1 - k;
                        for (used, left) in [(1usize, 1usize), (1, 3), (2, 4), (5, 5), (64, 67), (64, 129)] {
                            let gaps = prefix + used.abs_diff(k - j) + (left - used).abs_diff(tail);
                            let m = STRIP + left;
                            let mask = Envelope::new(&lengths, m, gaps, Ends::Global).unwrap()
                                .moving(&progress, 7 + 3 * gaps);
                            let span = mask.next(1, m, row);
                            assert!(span.contains(&v), "{cuts:?} through {u} to {v}, {used}/{left}, {span:?}");
                            checked += 1;
                        }
                    }
                }
            }
        });
    }
    assert_eq!(checked, 781_446);
}

#[test]
fn moving_trials_restart_at_both_price_limits() {
    use crate::graph::adaptive::Engine;
    // The query has d letters absent everywhere, each costing at least
    // one. Pairing the long arm achieves this price without any gap.
    let text = (0..2048).map(|i| (i % 251) as u8).collect::<Vec<_>>();
    let mut input = Input::chain(&text);
    input.edges.extend([(401, 1223), (679, 998), (950, 1260)]);
    let dag = Dag::new(&input.nodes, &input.edges).unwrap();
    let mut a = Aligner::new(1, 5, 1).unwrap();
    let prices = a.core.prices;
    let lengths = Lengths::new(&dag).unwrap().unwrap();
    let progress = Progress::new(&dag, 1).unwrap();
    let (byte, word) = (prices.limit::<u8>(), text.len() / 8);
    assert!(lengths.spread() >= word && byte < word);
    let mut cache = Vec::new();
    for d in [byte, byte + 1, word, word + 1] {
        let mut query = text.clone();
        query[1541..1541 + d].fill(255);
        let req = Request { prices, ends: Ends::Global, query: &query, dag: &dag, cutoff: d };
        for (narrow, limit) in [(true, byte), (false, word)] {
            let mask = Envelope::new(&lengths, query.len(), prices.gaps(limit), Ends::Global).unwrap();
            let trial = Trial { limit, mask: Some(mask.moving(&progress, limit)) };
            let answer = probe::<1, 3>(req, Some(d), (narrow, trial), &mut cache);
            assert_eq!(answer.map(|a| a.score), (d <= limit).then_some(d));
        }
        assert_eq!(a.score_at_most(&query, &dag, d - 1), Ok(None));
        let hit = a.align_at_most(&query, &dag, d).unwrap().unwrap();
        assert_eq!(hit.score, d);
        assert!(hit.walk.into_iter().eq(1..=text.len()));
        assert_eq!(a.core.control.last.engine, Some(Engine::Strips));
    }
}

#[test]
fn abrupt_score_changes_on_one_worker() {
    let mut input = Input::chain(&[b'A'; 512]);
    let mut a = Aligner::new(2, 5, 1).unwrap();
    for i in 0..8 {
        input.edges.reverse();
        let dag = Dag::new(&input.nodes, &input.edges).unwrap();
        let mut q = [b'A'; 512];
        if i % 2 == 0 { q[0] = 0; } else { q.fill(255); }
        let price = if i % 2 == 0 { 2 } else { 1024 };
        assert_eq!(a.score(&q, &dag), Ok(price));
        assert_eq!(a.align(&q, &dag), a.with_stride(&q, &dag, 31));
    }
}

#[test]
fn losing_insertion_can_reopen_from_the_other_line() {
    use crate::affine::Gap;
    fn check<T: Lane>(dag: &Dag, gaps: [Gap; 2], want: [usize; 5]) {
        let fees = Fees::<T, 2>::new(Prices::new(31, gaps).unwrap()).unwrap();
        let mut cells = [[T::TOP; 5]; 2];
        fees.start(Ends::Global, dag, &mut cells);
        let border = Border { first: 0, cells: &cells };
        let mut tiles = [[[T::TOP; STRIP]; 5]; 2];
        T::fill(fees, dag, &lanes(b"AXXXXXX"), border, &mut tiles, Flat(0), 0..2);
        // H at row six is 9. Opening the steep line there gives
        // 12 at row seven. Its independent scan would give 16.
        let earlier: usize = tiles[1][H][5].into();
        assert_eq!(earlier, 9);
        let row: [usize; 5] = tiles[1].map(|field| field[6].into());
        assert_eq!(row, want);
    }
    let dag = Dag::new(&[(1, b'A')], &[(SOURCE, 1), (1, SINK)]).unwrap();
    let a = Gap { open: 0, extend: 3 };
    let b = Gap { open: 4, extend: 1 };
    for (gaps, want) in [([a, b], [10, 12, 14, 10, 16]), ([b, a], [10, 10, 16, 12, 14])] {
        check::<u8>(&dag, gaps, want);
        check::<u16>(&dag, gaps, want);
    }
}

#[test]
fn paid_fields_across_crossovers_saturation_and_free_borders() {
    use crate::affine::Gap;
    let text = (0..153).map(|i| (i * 37 % 11) as u8).collect::<Vec<_>>();
    let mut input = Input::chain(&text);
    input.edges.extend([(SOURCE, 17), (3, 28), (61, 68), (103, 138), (139, SINK)]);
    let q = [&text[11..31], &[255; 78], &text[31..146]].concat();
    for n in [17, 64, 65, 127, q.len()] {
        for (x, o, e, a, b) in [
            (4, 0, 3, 4, 1), (21, 4, 1, 0, 3), (1, 0, 2, 0, 2),
            (31, 0, 1, 5, 7), (245, 238, 16, 226, 15), (240, 2, 7, 4, 8),
        ] {
            let p = Prices::new(x, [Gap { open: o, extend: e }, Gap { open: a, extend: b }]).unwrap();
            for ends in [Ends::Global, Ends::Prefix, Ends::Infix] {
                scatter::<u8, 2, 5>(&input, &q[..n], p, None, ends);
                scatter::<u16, 2, 5>(&input, &q[..n], p, None, ends);
            }
        }
        for ends in [Ends::Prefix, Ends::Infix] {
            let p = Prices::new(13, [Gap { open: 3, extend: 2 }]).unwrap();
            scatter::<u8, 1, 3>(&input, &q[..n], p, None, ends);
            scatter::<u16, 1, 3>(&input, &q[..n], p, None, ends);
        }
    }
}

// Which trial is available after a refusal, and does it finish? Every
// answer must match the wide engine at the original cutoff.
fn after_a_refusal<const N: usize, const F: usize>(
    core: &mut Worker<N, F>, ends: Ends, dag: &Dag, q: &[u8], (narrow, masked, found): (bool, bool, bool),
) {
    use crate::graph::adaptive::{Engine, Force, Route};
    core.control.force = Force::Wide;
    let want = core.place(ends, q, dag, usize::MAX).unwrap().unwrap();
    let best = want.alignment.score;
    core.control.force = Force::Auto;
    let req = Request { prices: core.prices, ends, query: q, dag, cutoff: usize::MAX };
    let lengths = Lengths::new(dag).unwrap().filter(|_| ends.anchored());
    let (bytes, trial) = retry(req, lengths.as_ref()).unwrap();
    assert_eq!((bytes, trial.mask.is_some(), best <= trial.limit), (narrow, masked, found));
    if bytes { assert_eq!(trial.limit, 255 - 15 * *core.prices.extend.iter().max().unwrap() as usize - 1); }
    if let Some(mask) = trial.mask {
        let all = dag.width() * q.len().div_ceil(STRIP);
        assert!(mask.tiles(q.len()) <= if bytes { all } else { all / 2 });
    }
    for path in [None, Some(usize::MAX)] {
        let mut cache = Vec::new();
        let answer = if bytes {
            attempt::<u8, N, F>(req, path, trial, &mut cache)
        } else {
            attempt::<u16, N, F>(req, path, trial, &mut cache)
        };
        assert_eq!(answer.unwrap().map(|a| a.score), found.then_some(best));
    }
    for k in [best - 1, best, usize::MAX] {
        assert_eq!(core.score(ends, q, dag, k), Ok((k >= best).then_some(best)));
        assert!(matches!(core.control.last, Route { wave: Some(Err(_)), engine: Some(Engine::Strips), .. }));
        assert_eq!(core.place(ends, q, dag, k).unwrap().as_ref(), (k >= best).then_some(&want));
        assert!(matches!(core.control.last, Route { wave: Some(Err(_)), engine: Some(Engine::Strips), .. }));
    }
}

#[test]
fn one_narrow_trial_follows_a_refused_front() {
    use crate::affine::Gap;
    use crate::graph::TwoPieceAligner;
    let mut one = Aligner::new(2, 5, 2).unwrap();
    let mut two = TwoPieceAligner::new(2, Gap { open: 5, extend: 2 }, Gap { open: 20, extend: 1 }).unwrap();
    // On the longer graph half of the ranks can hold over twice the
    // price of a byte. Few edits fit in either trial. When all later
    // bytes differ, only the whole table can answer.
    for (n, narrow) in [(512, true), (1152, false)] {
        let text: Vec<u8> = (0..n).map(|i| (i * 73 % 251) as u8).collect();
        let mut input = Input::chain(&text);
        input.nodes.push((n + 1, 252));
        input.edges.extend([(150, n + 1), (n + 1, 152)]);
        let dag = Dag::new(&input.nodes, &input.edges).unwrap();
        for (step, found) in [(12, true), (1, false)] {
            let mut q = text.clone();
            q[150] = 252;
            for i in (100..n).step_by(step) { q[i] = 254; }
            after_a_refusal(&mut one.core, Ends::Prefix, &dag, &q, (narrow, true, found));
            after_a_refusal(&mut two.core, Ends::Global, &dag, &q, (narrow, true, found));
            // The low second slope and free suffix admit more tiles.
            after_a_refusal(&mut two.core, Ends::Prefix, &dag, &q, (true, true, found));
            // The length mask for this retry requires a common start.
            after_a_refusal(&mut one.core, Ends::Infix, &dag, &q, (true, false, found));
            after_a_refusal(&mut two.core, Ends::Infix, &dag, &q, (true, false, found));
        }
    }
}

#[test]
fn an_expensive_estimate_can_hide_a_cheap_shifted_walk() {
    let input = Input::chain(&b"AG".repeat(256));
    let dag = Dag::new(&input.nodes, &input.edges).unwrap();
    let mut a = Aligner::new(1, 0, 1).unwrap();
    let mut q = b"GA".repeat(256);
    // Shift one byte and change every seventh byte through position
    // 483. That erases 484 overlapping words. Adding a substitution
    // near the end and then one at the end crosses the byte ceiling.
    for i in (0..484).step_by(7) { q[i] = b'C'; }
    for (i, price) in [(0, 238), (500, 239), (511, 240)] {
        q[i] = b'C';
        let req = Request { prices: a.core.prices, ends: Ends::Infix, query: &q, dag: &dag, cutoff: usize::MAX };
        let (_, trial) = retry(req, None).unwrap();
        assert_eq!(estimate(req, trial.limit), price);
        let mut chosen = Vec::<State<u16>>::new();
        let mut full = Vec::<State<u16>>::new();
        let got = solve(req, true, true, &mut chosen, None).unwrap();
        let want = solve(req, true, false, &mut full, None).unwrap();
        assert_eq!(got.hit, want.hit);
        assert!(got.score < trial.limit);
        // On equality we still want the byte trial. Above the limit
        // the full solve must keep even a much cheaper placement.
        assert_eq!(chosen.capacity() < full.capacity(), price <= 239);
        after_a_refusal(&mut a.core, Ends::Infix, &dag, &q, (true, false, true));
    }
}

#[test]
fn cheap_substitutions_can_disrupt_every_word() {
    let text = b"AG".repeat(256);
    let input = Input::chain(&text);
    let dag = Dag::new(&input.nodes, &input.edges).unwrap();
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let mut q = text;
    for i in (0..q.len()).step_by(7) { q[i] = b'C'; }
    for overhang in [0, 3] {
        let mut query = vec![b'T'; overhang];
        query.extend_from_slice(&q);
        let req = Request { prices: a.core.prices, ends: Ends::Prefix, query: &query, dag: &dag, cutoff: usize::MAX };
        let lengths = Lengths::new(&dag).unwrap();
        let (_, trial) = retry(req, lengths.as_ref()).unwrap();
        assert!(estimate(req, trial.limit) <= trial.limit);
        after_a_refusal(&mut a.core, Ends::Prefix, &dag, &query, (true, true, true));
    }
}

#[test]
fn a_failed_trial_leaves_no_storage_beside_a_larger_table() {
    let n = 6000;
    let input = Input::chain(&vec![b'A'; n]);
    let dag = Dag::new(&input.nodes, &input.edges).unwrap();
    // Insert the entire query. That exceeds what bytes can report, and
    // the halfword table for traceback exceeds the retained size.
    // @ and A collide in the word estimate, so the trial starts.
    let q = [b'@'; 128];
    let prices = Aligner::new(9, 5, 2).unwrap().core.prices;
    let req = Request { prices, ends: Ends::Infix, query: &q, dag: &dag, cutoff: usize::MAX };
    let (_, trial) = retry(req, None).unwrap();
    assert!(estimate(req, trial.limit) <= trial.limit);
    let mut cache = Vec::new();
    assert!(attempt::<u8, 1, 3>(req, Some(usize::MAX), trial, &mut cache).unwrap().is_none());
    let used = cache.capacity();
    assert!(used > 0 && 66 * (n + 1) * size_of::<State<u16>>() > KEEP_BYTES);
    // Storage from an earlier call stays if the trial can use it.
    for (before, after) in [(0, 0), (10, 0), (used, used)] {
        let mut cache = Vec::<State<u16>>::with_capacity(before);
        assert_eq!(solve(req, true, true, &mut cache, None).map(|a| a.score), Some(5 + 2 * 128));
        assert_eq!(cache.capacity(), after);
    }
}
