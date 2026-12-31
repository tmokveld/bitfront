use super::*;
use crate::graph::{SINK as T, SOURCE as S, tests::{
    exhaustive::{ordered, words}, oracle::{Input, Model},
}};

// Enumerate edit scripts on the original arcs, without ranks, outgoing
// buckets or DP. Charge an opening by inspecting the previous operation.
// Index zero denotes the initial point or a pair, 1 insertion, 2 deletion.
struct Scripts<'a> {
    input: &'a Input,
    query: &'a [u8],
    fees: Model,
    width: usize,
    tails: Vec<Range<usize>>,
    prices: Vec<Vec<[u128; 3]>>,
    exits: Vec<Vec<u128>>,
}

impl Scripts<'_> {
    fn inside(&self, id: usize, i: usize) -> bool {
        let n = self.input.nodes.len();
        let center = if id == S { 0 } else { (2 * id * self.query.len() + n) / (2 * n) };
        i.abs_diff(center) <= self.width
    }

    fn visit(&mut self, u: usize, i: usize, price: u128, last: usize) {
        let field = &mut self.prices[i][u][last];
        *field = (*field).min(price);
        let input = self.input;
        let m = self.query.len();
        let mut offer = |v: usize, j: usize, op: usize| {
            let (x, o, e) = self.fees;
            let add = if op == 0 {
                usize::from(input.nodes[v - 1].1 != self.query[i]) * x
            } else {
                e + usize::from(last != op) * o
            };
            let cost = price + add as u128;
            if self.inside(v, j) {
                self.visit(v, j, cost, op);
            } else {
                let lengths = &self.tails[v];
                let left = m - j;
                let closest = left.clamp(lengths.start, lengths.end - 1);
                let floor = cost + (left.abs_diff(closest) * e) as u128;
                self.exits[i][u] = self.exits[i][u].min(floor);
            }
        };
        if i < m { offer(u, i + 1, 1); }
        for &(from, v) in &input.edges {
            if from == u && v != T {
                offer(v, i, 2);
                if i < m { offer(v, i + 1, 0); }
            }
        }
    }
}

fn check(input: &Input, q: &[u8], fees: Model, width: usize) -> [usize; 4] {
    let paths = input.paths().unwrap();
    let mut dag = Dag::new(&input.nodes, &input.edges).unwrap();
    dag.reverse_incoming();
    let levels = [0].into_iter().chain(dag.nodes().map(|(id, _)| id)).collect::<Vec<_>>();
    let m = q.len();
    let b = Band::new(&dag, m, &levels, width).unwrap();
    let n = dag.width();
    let mut a = Aligner::new(fees.0, fees.1, fees.2).unwrap();
    let mut reference = Scripts {
        input, query: q, fees, width, tails: vec![],
        prices: vec![vec![[INF; 3]; n]; m + 1], exits: vec![vec![INF; n]; m + 1],
    };
    assert_eq!(b.rows.len(), m + 1);
    for u in 0..n {
        let lengths = paths.iter().filter_map(|p| {
            let consumed = if u == S { 0 } else { p.ids.iter().position(|&v| v == u)? + 1 };
            Some(p.ids.len() - consumed)
        });
        let (min, max) = (lengths.clone().min().unwrap(), lengths.max().unwrap());
        reference.tails.push(min..max + 1);
        assert_eq!(b.graph.id(u), u);
        assert_eq!((b.vertices[u].shortest, b.vertices[u].longest), (min, max));
        for (i, row) in b.rows.iter().enumerate() {
            assert_eq!(row.contains(&u), reference.inside(u, i));
        }
    }
    reference.visit(S, 0, 0, 0);
    let mut counts = [1, 0, 0, 0];
    let mut prev = vec![DEAD; b.width];
    let mut row = prev.clone();
    for i in 0..=m {
        b.fill(a.core.prices, q, i, &prev, &mut row);
        for u in b.rows[i].clone() {
            let cell = b.row(i, &row).at(u);
            let [pair, ins, del] = reference.prices[i][u];
            assert_eq!((cell.best, cell.insert[0], cell.delete[0]), (pair.min(ins).min(del), ins, del));
            // Isolate every retained source. A cheaper exit elsewhere
            // must not conceal a missed edge or an overcharged extension.
            let mut one = vec![DEAD; b.width];
            one[u - b.rows[i].start] = cell;
            let floor = b.exits(a.core.prices, q, i, &one);
            assert_eq!(floor, reference.exits[i][u], "{input:?} {q:?} {fees:?} {u} {i}");
            counts[1] += usize::from(floor < INF);
        }
        std::mem::swap(&mut prev, &mut row);
    }
    let exact = a.align(q, &dag).unwrap();
    let floor = reference.exits.iter().flatten().copied().min().unwrap();
    for stride in 1..=m.max(1) {
        let found = b.solve(a.core.prices, q, stride).unwrap();
        if floor > exact.score as u128 {
            assert_eq!(found.as_ref(), Some(&exact));
            counts[2] += 1;
        } else {
            assert_eq!(found, None);
            counts[3] += 1;
        }
    }
    counts
}

fn panel(through: usize) -> [usize; 4] {
    let mut counts = [0; 4];
    for n in 0..=through {
        ordered(n, |shape| {
            if shape.paths().is_none() { return; }
            for text in words(n) {
                let g = Input::new(&text, &shape.edges);
                for q in (0..=3).flat_map(words) {
                    for fees in [(2, 5, 1), (1, 0, 1), (15, 5, 1)] {
                        for w in [0, 1, 3] {
                            for (total, count) in counts.iter_mut().zip(check(&g, &q, fees, w)) {
                                *total += count;
                            }
                        }
                    }
                }
            }
        });
    }
    assert!(counts[1..].iter().all(|&v| v > 0));
    eprintln!("trials, finite exit minima, certified, restarted {counts:?}");
    counts
}

#[test]
fn first_departures() { assert_eq!(panel(2)[0], 45 * 15 * 3 * 3); }

#[test]
#[ignore = "all tiny three-vertex retained states and first departures"]
fn through_three_vertices() { assert_eq!(panel(3)[0], 1021 * 15 * 3 * 3); }

#[test]
fn an_equal_exit_can_hide_the_lowest_id() {
    let g = Dag::new(&[(1, b'A'), (2, b'C'), (3, b'A')],
        &[(S, 1), (1, T), (S, 2), (2, T), (S, 3), (3, T)]).unwrap();
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let levels = [0].into_iter().chain(g.nodes().map(|(id, _)| id)).collect::<Vec<_>>();
    let narrow = Band::new(&g, 1, &levels, 0).unwrap();
    assert!(!narrow.rows[1].contains(&1) && narrow.rows[1].contains(&3));
    assert_eq!(narrow.solve(a.core.prices, b"A", 1), Ok(None));
    let full = a.align(b"A", &g).unwrap();
    assert_eq!(full.walk, [1]);
    let wide = Band::new(&g, 1, &levels, 1).unwrap();
    assert_eq!(wide.solve(a.core.prices, b"A", 1), Ok(Some(full)));
}

#[test]
fn extremes_and_refused_hints() {
    let z = usize::MAX;
    let only = Dag::new(&[], &[(S, T)]).unwrap();
    let band = Band::new(&only, 1, &[0], z).unwrap();
    let mut a = Aligner::new(z, z - 1, 1).unwrap();
    let expected = a.align(b"A", &only).unwrap();
    assert_eq!(expected.score, z);
    assert_eq!(band.solve(a.core.prices, b"A", 1), Ok(Some(expected)));
    let too_much = Aligner::new(z, z, 1).unwrap();
    assert_eq!(band.solve(too_much.core.prices, b"A", 1), Ok(None));
    assert!(matches!(Band::new(&only, z, &[0], 1), Err(Error::InputTooLong)));

    let q = vec![b'A'; 512];
    let input = Input::chain(&q);
    let g = Dag::new(&input.nodes, &input.edges).unwrap();
    let hit = a.align(&q, &g).unwrap();
    assert_eq!(hit.score, 0);
    for bad in [Ok(0), Ok(z), Err(Error::InvalidGraph), Err(Error::InputTooLong)] {
        let called = std::cell::Cell::new(false);
        let next = a.align_columns(&q, &g, 512, |_| { called.set(true); bad });
        assert!(called.get());
        assert_eq!(next.as_ref(), Ok(&hit));
    }
    assert_eq!(a.align_columns(&q, &g, 512, |id| Ok(id - 1)), Ok(hit));
    assert_eq!(a.align_columns(&q[..511], &g, 512, |_| unreachable!()).unwrap().score, z);
}

#[test]
fn gaps_through_saved_rows_and_wide_joins() {
    let input = Input::chain(b"AAAACCCC");
    let g = Dag::new(&input.nodes, &input.edges).unwrap();
    let mut worker = Aligner::new(20, 5, 1).unwrap();
    // The fourth A can also pair later. Opening an insertion again
    // at a saved row would move that pair and split the optimal run.
    for q in [b"AAAAGGGGGGGGCCCC".as_slice(), b"AAAAAAAAGCCCC", b"AAAA", b"T", b""] {
        let full = worker.align(q, &g).unwrap();
        assert_eq!(full.walk, [1, 2, 3, 4, 5, 6, 7, 8]);
        if q == b"AAAAAAAAGCCCC" {
            use crate::{Op, Run};
            assert_eq!(full.score, 10);
            assert_eq!(full.runs, [
                Run { op: Op::Match, len: 4 },
                Run { op: Op::Insert, len: 5 },
                Run { op: Op::Match, len: 4 },
            ]);
        }
        let levels = [0].into_iter().chain(g.nodes().map(|(id, _)| id)).collect::<Vec<_>>();
        let band = Band::new(&g, q.len(), &levels, 16).unwrap();
        for stride in 1..=q.len().max(1) {
            assert_eq!(band.solve(worker.core.prices, q, stride).unwrap().as_ref(), Some(&full));
        }
    }
    let mut nodes = vec![(T - 1, b'C')];
    let mut edges = vec![(T - 1, T), (S, T)];
    for id in 1..=300 {
        nodes.push((id, b'A'));
        edges.extend([(S, id), (id, T - 1)]);
    }
    let dag = Dag::new(&nodes, &edges).unwrap();
    let full = worker.align(b"AC", &dag).unwrap();
    assert_eq!(full.walk, [1, T - 1]);
    let mut levels = vec![0];
    for (id, _) in dag.nodes() { levels.push(if id == T - 1 { 2 } else { 1 }); }
    let band = Band::new(&dag, 2, &levels, 0).unwrap();
    assert_eq!(band.solve(worker.core.prices, b"AC", 1), Ok(Some(full)));
}

#[test]
fn reversed_physical_ids() {
    let dag = Dag::new(&[(9, b'A'), (1, b'A'), (3, b'C')],
        &[(S, 1), (S, 9), (1, 3), (9, 3), (3, T)]).unwrap();
    let mut levels = vec![0];
    for (id, _) in dag.nodes() {
        levels.push(match id { 9 => 1, 1 => 2, _ => 3 });
    }
    let band = Band::new(&dag, 2, &levels, 3).unwrap();
    assert_eq!(band.graph.id(1), 9);
    let a = Aligner::new(2, 5, 1).unwrap();
    let hit = band.solve(a.core.prices, b"AC", 1).unwrap().unwrap();
    assert_eq!(hit.walk, [1, 3]);
}

#[test]
fn eligibility_limits_both_dimensions() {
    assert!(eligible(512, 384, 4 * 385, 256));
    assert!(!eligible(512, 384, 4 * 385 + 1, 256));
    assert!(eligible(512, 1536, 4 * 513, 1024));
    assert!(!eligible(512, 1536, 4 * 513 + 1, 1024));
    assert!(!eligible(513, 512, 513, 256));
    assert!(!eligible(512, 1025, 1026, 1025));
    assert!(!eligible(512, 383, 384, 383));
}
