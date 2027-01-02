#![no_main]

use bitfront::{CigarFormat, Op, Run, affine::Gap, graph::{self, Aligner, Dag, DagBuilder, Error, TwoPieceAligner}};
use bitfront_fuzz::affine_oracle::{Costs, global_score};
use bitfront_fuzz::graph_oracle::{
    Input, Model, Path, S, T, cheapest, fixed_price, minimum, replay, replay_costs,
};
use libfuzzer_sys::fuzz_target;
use bitfront_fuzz::{affine_oracle, graph_oracle as oracle};
#[path = "../../src/graph/tests/scripts.rs"]
mod scripts;
#[path = "shared/modes.rs"]
mod modes;

fn check(mut g: Input, q: &[u8], model: Model, expected: Option<usize>) {
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    let mut a = Aligner::new(model.0, model.1, model.2).unwrap();
    assert_eq!(a.score(q, &dag), expected.ok_or(Error::ScoreOverflow));
    let path = a.align(q, &dag);
    if let Some(price) = expected {
        let hit = path.unwrap();
        assert_eq!(hit.query, 0..q.len());
        assert_eq!(hit.score, price);
        if g.nodes.len() + q.len() <= 7 {
            let paths = g.paths().unwrap();
            let all = paths.iter().map(|p| scripts::tiny(q, &p.text, model)).collect::<Vec<_>>();
            let (p, s) = scripts::winner(&paths, all.iter());
            assert_eq!(hit.walk, p.ids);
            assert_eq!(hit.runs, s.runs());
            competitor(&dag, q, model, &hit, &paths, &all);
        }
        assert_eq!(replay(q, &g.spell(&hit.walk), model, &hit.runs), price as u128);
        if price > 0 {
            assert_eq!(a.score_at_most(q, &dag, price - 1), Ok(None));
            assert_eq!(a.align_at_most(q, &dag, price - 1), Ok(None));
        }
        g.nodes.reverse();
        g.edges.reverse();
        let reordered = Dag::new(&g.nodes, &g.edges).unwrap();
        for k in price..=price.saturating_add(1) {
            assert_eq!(a.score_at_most(q, &reordered, k), Ok(Some(price)));
            assert_eq!(a.align_at_most(q, &reordered, k).unwrap().as_ref(), Some(&hit));
        }
    } else {
        assert_eq!(path, Err(Error::ScoreOverflow));
        assert_eq!(a.score_at_most(q, &dag, usize::MAX), Ok(None));
        assert_eq!(a.align_at_most(q, &dag, usize::MAX), Ok(None));
    }
    let empty = Dag::new(&[], &[(S, T)]).unwrap();
    assert_eq!(a.align_at_most(b"", &empty, 0).unwrap().unwrap().score, 0);
}

// Global, forward-only. Every complete spelling is already a group of
// histories on one walk. Keep duplicate texts at distinct IDs, discard
// the entire winning group and compare the remaining backward keys.
fn competitor(
    dag: &Dag, q: &[u8], (mismatch, open, extend): Model, first: &graph::Alignment,
    paths: &[Path], all: &[scripts::Script],
) {
    use graph::{OverlapError, StrandError, StrandPolicy::Forward, WalkOutcome, batch};
    let other = paths.iter().zip(all)
        .filter(|(p, _)| p.ids != first.walk)
        .min_by(|(a, x), (b, y)| x.price.cmp(&y.price).then_with(|| {
            scripts::compare((S, &a.ids, &x.steps), (S, &b.ids, &y.steps))
        }));
    let mut a = batch::Aligner::new(batch::Scoring {
        mismatch, gap: Gap { open, extend }, ..Default::default()
    }).unwrap();
    let mut view = a.strands(Forward).alternatives();
    for k in [None, Some(first.score), Some(usize::MAX)] {
        let result = view.align(batch::Request::new(q, k), dag);
        if k.is_none() && other.is_some_and(|(_, s)| s.price > usize::MAX as u128) {
            assert_eq!(result, Err(StrandError::Alignment(OverlapError::Alignment(Error::ScoreOverflow))));
            continue;
        }
        let row = result.unwrap();
        assert_eq!(&row.winner().unwrap().oriented.alignment, first);
        if let Some((p, s)) = other.filter(|(_, s)| s.price <= k.unwrap_or(usize::MAX) as u128) {
            let h = &row.alternative().unwrap().oriented;
            assert_eq!((h.start, h.end), (S, p.ids.last().copied().unwrap_or(S)));
            assert_eq!(h.alignment.query, 0..q.len());
            assert_eq!(h.alignment.score as u128, s.price);
            assert_eq!(h.alignment.walk, p.ids);
            assert_eq!(h.alignment.runs, s.runs());
        } else {
            assert!(row.alternative().is_none());
            assert_eq!(row.walks().outcome(), if k.is_some() { WalkOutcome::Miss } else { WalkOutcome::Absent });
        }
    }
}

fn placements(g: &Input, paths: &[Path], q: &[u8], model: Model) {
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    let mut a = Aligner::new(model.0, model.1, model.2).unwrap();
    for infix in [false, true] {
        let spans = || paths.iter().flat_map(Path::intervals).filter(|p| infix || p.start == S);
        let score = if infix { Aligner::score_infix } else { Aligner::score_prefix };
        let align = if infix { Aligner::align_infix } else { Aligner::align_prefix };
        let bounded = if infix { Aligner::score_infix_at_most } else { Aligner::score_prefix_at_most };
        let trace = if infix { Aligner::align_infix_at_most } else { Aligner::align_prefix_at_most };
        let expected = cheapest(spans(), q, model);
        let cost = expected.map(|p| p.0);
        assert_eq!(score(&mut a, q, &dag), cost.ok_or(Error::ScoreOverflow));
        if let Some((price, end)) = expected {
            let hit = align(&mut a, q, &dag).unwrap();
            let path = &hit.alignment;
            assert_eq!((hit.end, path.score), (end, price));
            assert_eq!(path.query, 0..q.len());
            let span = spans().find(|s| s.start == hit.start && s.ids == path.walk).unwrap();
            assert_eq!(span.end(), end);
            if g.nodes.len() + q.len() <= 7 {
                let offers = spans().map(|s| scripts::tiny(q, s.text, model)).collect::<Vec<_>>();
                let (best, script) = scripts::placed(spans().zip(&offers));
                assert_eq!((hit.start, hit.end, &hit.alignment.runs), (best.start, best.end(), &script.runs()));
            }
            assert_eq!(replay(q, span.text, model, &path.runs), price as u128);
            if price > 0 {
                assert_eq!(bounded(&mut a, q, &dag, price - 1), Ok(None));
                assert_eq!(trace(&mut a, q, &dag, price - 1), Ok(None));
            }
            assert_eq!(bounded(&mut a, q, &dag, price), Ok(Some(price)));
            assert_eq!(trace(&mut a, q, &dag, price), Ok(Some(hit)));
        } else {
            assert_eq!(align(&mut a, q, &dag), Err(Error::ScoreOverflow));
            assert_eq!(bounded(&mut a, q, &dag, usize::MAX), Ok(None));
            assert_eq!(trace(&mut a, q, &dag, usize::MAX), Ok(None));
        }
    }
}

fn pieces(g: &Input, q: &[u8], costs: Costs<'_>, expected: Option<usize>) {
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    let [a, b] = costs.gaps else { unreachable!() };
    let gap = |&(open, extend)| Gap { open, extend };
    let mut x = TwoPieceAligner::new(costs.mismatch, gap(a), gap(b)).unwrap();
    let mut y = TwoPieceAligner::new(costs.mismatch, gap(b), gap(a)).unwrap();
    assert_eq!(x.score(q, &dag), expected.ok_or(Error::ScoreOverflow));
    let path = x.align(q, &dag);
    assert_eq!(path, y.align(q, &dag));
    if let Some(price) = expected {
        let hit = path.unwrap();
        assert_eq!(hit.score, price);
        assert_eq!(hit.query, 0..q.len());
        assert_eq!(replay_costs(q, &g.spell(&hit.walk), costs, &hit.runs), price as u128);
        if price > 0 {
            assert_eq!(x.score_at_most(q, &dag, price - 1), Ok(None));
            assert_eq!(x.align_at_most(q, &dag, price - 1), Ok(None));
        }
        assert_eq!(x.score_at_most(q, &dag, price), Ok(Some(price)));
        assert_eq!(y.align_at_most(q, &dag, price), Ok(Some(hit)));
    } else {
        assert_eq!(path, Err(Error::ScoreOverflow));
        assert_eq!(x.score_at_most(q, &dag, usize::MAX), Ok(None));
        assert_eq!(x.align_at_most(q, &dag, usize::MAX), Ok(None));
    }
}

// Scaling all fees by a positive constant preserves every path tie. A
// factor of 65536 forces wide prices. These lengths keep even a complete
// deletion and insertion representable on 32-bit targets.
fn adaptive(flags: u8, count: u8, edits: u8, limit: u8, bytes: &[u8], bands: bool) {
    // Long global masks move with the previous border. An infix
    // needs room for at least four query lengths to try graph words.
    let mode = if bands { flags & 2 } else { flags % 4 };
    let moving = bands && mode == 0;
    let words = bands && mode == 2;
    let copies = words && flags & 8 != 0;
    // A central substring in a graph with many bubbles gives the
    // wavefront widely separated starts and little space per segment.
    let middle = !words && mode == 2 && flags & 4 != 0;
    let base = match mode {
        0 if moving => 2048,
        2 if copies => 2304,
        2 if words => 1280,
        2 if middle => 768,
        2 => 1056,
        _ => 384,
    };
    let n = base + usize::from(count);
    let shift = 16 * usize::from(flags >> 4);
    let mut state = 1u32;
    // In a repeat a long gap could shrink to less than one period.
    let mut q: Vec<_> = if shift == 0 { bytes.iter().copied().cycle().take(n).collect() } else {
        (0..n).map(|_| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            bytes[(state >> 16) as usize % bytes.len()]
        }).collect()
    };
    let mut g = Input::chain(&q);
    let forks = if middle { n / 48 } else if words && !copies { n / 81 } else { 1 + usize::from(bytes[0] % 4) };
    let spacing = if middle || words { forks + 1 } else { 5 };
    for j in 0..forks {
        let v = (j + 1) * n / spacing;
        let id = T - 1 - j;
        q[v] ^= 1;
        g.nodes.push((id, q[v]));
        g.edges.extend([(v, id), (id, v + 2)]);
    }
    if moving || edits & 16 != 0 { g.edges.push((n / 4, n / 2)); }
    if edits & 32 != 0 { g.edges.push((n - 7, T)); }
    if words {
        let keep = 240 + usize::from(bytes[5] % 65);
        let start = (n - keep) * usize::from(bytes[6]) / 255;
        q.drain(..start);
        q.truncate(keep);
        if copies {
            // Keep the original walk. Copy its spelling to the farther
            // end before editing the query. Vary price and ID order.
            let at = if start <= (n - keep) / 2 { n - keep } else { 0 };
            for (node, &b) in g.nodes[at..at + keep].iter_mut().zip(&q) { node.1 = b; }
            if flags & 4 != 0 { g.nodes[at + usize::from(bytes[7]) % keep].1 ^= 1; }
            if flags & 1 != 0 {
                let flip = |v| if (1..=n).contains(&v) { n + 1 - v } else { v };
                for (v, _) in &mut g.nodes { *v = flip(*v); }
                for (u, v) in &mut g.edges { (*u, *v) = (flip(*u), flip(*v)); }
            }
        }
    } else if middle {
        let keep = n / 2 + 64;
        q.drain(..(n - keep) / 2);
        q.truncate(keep);
    } else {
        if mode == 1 || mode == 2 { q.truncate(n - 11); }
        if mode == 2 { q.drain(..17); }
    }
    for (i, &b) in bytes.iter().take(usize::from(edits & 15)).enumerate() {
        let at = (i * 97 + usize::from(b)) % q.len();
        q[at] ^= b | 1;
    }
    if edits & 64 != 0 {
        let at = if words { q.len() / 3 } else { n / 3 };
        q.splice(at..at, [bytes[1]; 8]);
    }
    // Swap a block with the bytes beside it. Two long gaps then lead the
    // path away from the diagonal and back. If few bytes lie between them,
    // a path inside a table that is too narrow costs only a little more.
    if shift != 0 {
        let len = (shift + usize::from(bytes[3])).min(q.len());
        let at = (q.len() - len) * usize::from(bytes[2]) / 256;
        let part = &mut q[at..at + len];
        if bytes[4] & 1 == 0 { part.rotate_left(shift); } else { part.rotate_right(shift); }
    }
    if edits & 128 != 0 { q.reverse(); }
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    if !bands && flags & 8 != 0 {
        modes::scaled([&dag; 2], &q, [flags, edits, limit, count]);
    }
    // Bypass the global front even for an exact copy.
    let mismatch = if moving { 33 } else { 2 };
    let solve = |scale| {
        let mut a = Aligner::new(mismatch * scale, 5 * scale, scale).unwrap();
        let (start, end, mut hit) = match mode {
            0 => (S, T, a.align(&q, &dag).unwrap()),
            1 | 2 => {
                let p = if mode == 1 { a.align_prefix(&q, &dag) } else { a.align_infix(&q, &dag) }.unwrap();
                (p.start, p.end, p.alignment)
            }
            _ => {
                let mut dual = TwoPieceAligner::new(6 * scale, Gap { open: 0, extend: 3 * scale },
                    Gap { open: 4 * scale, extend: scale }).unwrap();
                (S, T, dual.align(&q, &dag).unwrap())
            }
        };
        assert_eq!(hit.score % scale, 0);
        hit.score /= scale;
        (start, end, hit)
    };
    let expected = solve(65536);
    assert_eq!(solve(1), expected);
    // A factor of 33 is too much for a wavefront. Smaller ones can
    // still require a wider table than an unscaled trial.
    let factor = if shift == 0 { 33 } else if mode < 2 { 5 } else { 2 };
    assert_eq!(solve(factor), expected);

    // Reuse the worker for a full bounded recovery after the score.
    // Small bounds can change the set of infix starts.
    let price = expected.2.score;
    let k = match limit % 4 {
        0 => price.saturating_sub(1),
        1 => price,
        2 => price + 1,
        _ => usize::from(limit >> 2),
    };
    let mut one = Aligner::new(mismatch, 5, 1).unwrap();
    let (score, path) = match mode {
        0 => (
            one.score_at_most(&q, &dag, k),
            one.align_at_most(&q, &dag, k).unwrap().map(|hit| (S, T, hit)),
        ),
        1 => (
            one.score_prefix_at_most(&q, &dag, k),
            one.align_prefix_at_most(&q, &dag, k).unwrap().map(|p| (p.start, p.end, p.alignment)),
        ),
        2 => (
            one.score_infix_at_most(&q, &dag, k),
            one.align_infix_at_most(&q, &dag, k).unwrap().map(|p| (p.start, p.end, p.alignment)),
        ),
        _ => {
            let mut dual = TwoPieceAligner::new(6, Gap { open: 0, extend: 3 }, Gap { open: 4, extend: 1 }).unwrap();
            (dual.score_at_most(&q, &dag, k), dual.align_at_most(&q, &dag, k).unwrap().map(|hit| (S, T, hit)))
        }
    };
    assert_eq!(score.unwrap(), (price <= k).then_some(price));
    assert_eq!(path.as_ref(), (price <= k).then_some(&expected));
}

// Compare arbitrary sequence connections against a byte-level graph.
// The raw walk enumerator rejects cycles, including disconnected cycles.
fn segments(labels: &[u8], cuts: u8, raw: &[u8], empty: bool) {
    let mut b = DagBuilder::new();
    let mut input = Input::new(labels, &[]);
    let mut pieces = Vec::new();
    let mut left = 0;
    for right in 1..=labels.len() {
        if right == labels.len() || cuts >> (right - 1) & 1 != 0 {
            let part = b.sequence(&labels[left..right]);
            assert_eq!(part.ids(), left + 1..right + 1);
            pieces.push((part, left + 1, right));
            input.edges.extend((left + 1..right).map(|i| (i, i + 1)));
            left = right;
        }
    }
    if empty { b.allow_empty(); }
    if empty || pieces.is_empty() { input.edges.push((S, T)); }
    if !pieces.is_empty() {
        for pair in raw.chunks_exact(2).take(32) {
            let (a, _, last) = pieces[usize::from(pair[0]) % pieces.len()];
            let (z, first, _) = pieces[usize::from(pair[1]) % pieces.len()];
            b.connect(a, z);
            input.edges.push((last, first));
        }
    }
    for v in 1..=labels.len() {
        if !input.edges.iter().any(|e| e.1 == v) { input.edges.push((S, v)); }
        if !input.edges.iter().any(|e| e.0 == v) { input.edges.push((v, T)); }
    }
    let result = b.build().map_err(Error::from);
    if input.paths().is_none() {
        assert_eq!(result.unwrap_err(), Error::InvalidGraph);
        return;
    }
    let dag = result.unwrap();
    let mut edges = dag.edges().collect::<Vec<_>>();
    let mut nodes = dag.nodes().collect::<Vec<_>>();
    nodes.sort_unstable();
    edges.sort_unstable();
    input.edges.sort_unstable();
    assert_eq!(nodes, input.nodes);
    assert_eq!(edges, input.edges);
}

fuzz_target!(|data: &[u8]| {
    let Some((&[flags, count, x, o, e], bytes)) = data.split_first_chunk::<5>() else { return };
    if matches!(flags, 252 | 253) && bytes.len() >= 8 {
        adaptive(x, count, e, o, bytes, flags == 252);
        return;
    }
    if flags == 255 && bytes.len() >= 8 {
        // Trigger automatic checkpointing and a partial final slab. Avoid
        // the exponential enumerator on a chain with a known single walk.
        let n = 224 + usize::from(count);
        let t: Vec<_> = bytes.iter().copied().cycle().take(n).collect();
        let q: Vec<_> = bytes.iter().rev().copied().cycle().take(224 + usize::from(x)).collect();
        let price = global_score(&q, &t, Costs { mismatch: 2, gaps: &[(5, 1)] });
        let g = Input::chain(&t);
        let dual = Costs { mismatch: 4, gaps: &[(0, 3), (4, 1)] };
        pieces(&g, &q, dual, Some(global_score(&q, &t, dual)));
        check(g, &q, (2, 5, 1), Some(price));
        return;
    }
    if flags == 254 && bytes.len() >= 8 {
        // More than 255 distinct incoming edges. Each spelling consists
        // of one choice followed by a common byte.
        let degree = 256 + usize::from(count);
        let text = bytes.iter().copied().cycle().take(degree + 1).collect::<Vec<_>>();
        let mut g = Input::new(&text, &[(degree + 1, T)]);
        for i in 1..=degree { g.edges.extend([(S, i), (i, degree + 1)]); }
        let q = &bytes[..usize::from(x % 9)];
        let price = minimum(&g.paths().unwrap(), q, (2, 5, 1));
        check(g, q, (2, 5, 1), price);
        return;
    }
    // Limit arbitrary walks to eight nodes. Mix raw, potentially malformed
    // edge lists with a connected chain plus normalized forward skip edges.
    let n = usize::from(count % 9).min(bytes.len());
    let (labels, rest) = bytes.split_at(n);
    let (q, raw) = rest.split_at(usize::from(flags >> 4).min(rest.len()));
    segments(labels, x, raw, flags & 1 != 0);
    let arbitrary = flags & 3 == 0;
    let mut g = if arbitrary {
        Input::new(labels, &[])
    } else if flags & 3 == 2 && n >= 2 {
        let mut branches = Input::new(labels, &[(n, T)]);
        for i in 1..n { branches.edges.extend([(S, i), (i, n)]); }
        branches
    } else {
        Input::chain(labels)
    };
    let id = |v: u8| match usize::from(v) % (n + 2) {
        i if i == n + 1 => T,
        i => i,
    };
    for edge in raw.chunks_exact(2).take(32) {
        let (a, b) = (id(edge[0]), id(edge[1]));
        if arbitrary {
            g.edges.push((a, b));
        } else {
            let edge = (a.min(b), a.max(b));
            if a != b && !g.edges.contains(&edge) { g.edges.push(edge); }
        }
    }
    if count & 128 != 0 {
        let flip = |v| if v == S || v == T { v } else { T - v };
        for (id, _) in &mut g.nodes { *id = flip(*id); }
        for (a, b) in &mut g.edges { *a = flip(*a); *b = flip(*b); }
    }
    if flags & 7 == 7 {
        match o % 4 {
            0 => g.edges.push((S, n + 1)),
            1 => g.edges.push(g.edges[0]),
            2 => g.nodes.push((S, x)),
            _ => g.edges.push((T, S)),
        }
    }
    let Some(paths) = g.paths() else {
        assert_eq!(Dag::new(&g.nodes, &g.edges).unwrap_err(), Error::InvalidGraph);
        return;
    };
    let penalty = |v: u8| if v >= 250 { usize::MAX - usize::from(255 - v) } else { usize::from(v) };
    let model = match flags & 12 {
        0 => (2, 5, 1),
        4 => (1, 0, 1),
        8 => (15, 5, 1),
        _ => (penalty(x).max(1), penalty(o), penalty(e).max(1)),
    };
    if n <= 6 && q.len() <= 10 { placements(&g, &paths, q, model); }
    if n + q.len() <= 7 {
        let dag = Dag::new(&g.nodes, &g.edges).unwrap();
        let mut flipped = g.clone();
        flipped.nodes.reverse();
        flipped.edges.reverse();
        let other = Dag::new(&flipped.nodes, &flipped.edges).unwrap();
        modes::tiny([&dag, &other], &paths, q, model, [x ^ flags, o, e, count]);
    }
    let other = if flags & 2 == 0 { (0, 3) } else { (usize::from(count % 12), 1) };
    let costs = Costs { mismatch: model.0, gaps: &[(model.1, model.2), other] };
    pieces(&g, q, costs, paths.iter().filter_map(|p| fixed_price(q, &p.text, costs)).min());
    check(g, q, model, minimum(&paths, q, model));
});
