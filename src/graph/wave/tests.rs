use super::*;
use crate::affine::Gap;
use crate::graph::{Cell, Dag, Prices, scalar::Row, tests::oracle::{Input, S, T}};

const LIMITS: Limits = Limits {
    price: 200, probe: None, work: 200_000, comparisons: 1 << 20,
    slots: 8192, queued: 32768, records: 32768,
};

fn tails(dag: &Dag) -> Vec<usize> {
    // Compute remaining lengths independently of the compacted segments.
    let mut remaining = vec![0; dag.width()];
    for v in (1..dag.width()).rev() {
        for &u in dag.incoming(v) { remaining[u] = remaining[u].max(1 + remaining[v]); }
    }
    remaining
}

fn whole<const N: usize>(p: Prices<N>, n: u128) -> u128 {
    if n == 0 { return 0; }
    (0..N).map(|f| p.first[f] - p.extend[f] + n * p.extend[f]).min().unwrap()
}

fn fields<const N: usize, const F: usize>(req: Request<'_, N>, ceilings: &[u16]) {
    let Request { dag, query, ends, .. } = req;
    let free = ends == Ends::Infix;
    let mut prev = vec![Cell::DEAD; dag.width()];
    let mut next = prev.clone();
    let layout = Layout::new(dag).unwrap();
    let remaining = tails(dag);
    for &ceiling in ceilings {
        for (full, probe) in [(false, None), (false, Some(4095)), (true, None)] {
            // The first two trials use the real fees, including usize::MAX.
            // For a third, require *every* field through ceiling. Clipping
            // unaffordable fees to ceiling + 1 preserves that sublevel and
            // lets even a small trial pay the largest possible reserve.
            let mut prices = req.prices;
            let mut price = ceiling;
            if full {
                let clip = |x: u128| x.min(u128::from(ceiling) + 1);
                prices.first = prices.first.map(clip);
                prices.extend = prices.extend.map(clip);
                price += u16::try_from(whole(prices, query.len() as u128)).unwrap();
                assert!(price <= 4095);
            }
            let req = Request { prices, ..req };
            let limits = Limits { price, probe, ..LIMITS };
            let need = if full { 0 } else { required(req, price) };
            let mut reach = Reach::<F>::new(&layout, limits, query.len(), free).unwrap();
            let end = collect::<N, F, true>(req, limits, &layout, &mut reach, need).unwrap();
            let cap = u128::from(ceiling).min(end.map_or(u128::MAX, |(w, _)| w as u128));
            ends.start(prices, dag, &mut prev);
            for i in 0..=query.len() {
                if i > 0 {
                    prices.layer(dag, Some((&prev, query[i - 1])), &mut next);
                    std::mem::swap(&mut prev, &mut next);
                }
                for (v, want) in prev.iter().enumerate() {
                    let got: Cell<N> = reach.row(i).at(v);
                    let d = (query.len() - i).saturating_sub(remaining[v]) as u128;
                    let fresh = if full { 0 } else { whole(prices, d) };
                    let check = |a: u128, b: u128, reserve| {
                        assert!(a >= b, "row {i}, vertex {v}, price {price}");
                        if b.saturating_add(reserve) <= cap {
                            assert_eq!(a, b, "row {i}, vertex {v}, price {price}, full {full}");
                        }
                    };
                    if i == 0 && free { assert_eq!(got.best == 0, fresh <= u128::from(price)); }
                    check(got.best, want.best, fresh);
                    for f in 0..N {
                        let paid = fresh.min(prices.extend[f] * d);
                        check(got.insert[f], want.insert[f], paid);
                        check(got.delete[f], want.delete[f], fresh);
                    }
                }
            }
            assert_eq!(end, ends.finish(dag, prev.as_slice(), price as usize));
        }
    }
}

#[test]
fn every_live_line_before_and_after_a_join() {
    let mut g = Input::chain(&(0..50).map(|j| (j % 4) as u8).collect::<Vec<_>>());
    g.edges.extend([(S, 6), (7, 11), (8, 16), (12, 16), (33, 36), (44, T), (S, T)]);
    g.nodes.push((T - 1, 0));
    g.edges.extend([(4, T - 1), (T - 1, 23)]);
    let mut dag = Dag::new(&g.nodes, &g.edges).unwrap();
    dag.reverse_incoming();
    let ceilings = &[0, 1, 5, 17, 60, 200];
    for q in [&[0, 1, 1, 3, 2, 0, 3, 2, 3][..], &[7; 61], &[0; 37], b""] {
        let x = 13;
        let a = Gap { open: 0, extend: 3 };
        let b = Gap { open: 4, extend: 1 };
        for ends in [Ends::Global, Ends::Prefix, Ends::Infix] {
            fields::<1, 3>(Request {
                prices: Prices::new(x, [a]).unwrap(), ends, dag: &dag, query: q, cutoff: usize::MAX,
            }, ceilings);
            for lines in [[a, b], [b, a], [a, a]] {
                fields::<2, 5>(Request {
                    prices: Prices::new(x, lines).unwrap(), ends,
                    dag: &dag, query: q, cutoff: usize::MAX,
                }, ceilings);
            }
        }
    }
}

#[test]
fn a_blocked_tip_offers_only_the_required_previous_gap() {
    let prices = Prices::new(2, [Gap { open: 5, extend: 1 }]).unwrap();
    for (text, query, i, j) in [
        (b"AAA".as_slice(), b"AA".as_slice(), 2, 1),
        (b"AA", b"AAA", 1, 2),
    ] {
        let input = Input::chain(text);
        let dag = Dag::new(&input.nodes, &input.edges).unwrap();
        let layout = Layout::new(&dag).unwrap();
        for price in [6, 12, 13] {
            let req = Request { prices, ends: Ends::Global, dag: &dag, query, cutoff: price as usize };
            let limits = Limits { price, ..LIMITS };
            let mut reach = Reach::<3>::new(&layout, limits, query.len(), false).unwrap();
            let end = collect::<1, 3, true>(req, limits, &layout, &mut reach, 0).unwrap();
            assert_eq!(end, Some((6, text.len())));
            // Only a clip from (2,2) through (1,1) can offer this field
            // at six. D(1,2) would still need two inserted bytes.
            let here: Cell<1> = reach.row(i).at(j);
            if i > j {
                assert_eq!(here.insert[0], 6);
            } else {
                assert_eq!(here.delete[0], if price < 13 { u128::MAX } else { 6 });
            }
        }
    }
}

#[test]
fn a_cheap_but_unusable_deletion_can_disappear() {
    let g = Input::chain(b"BA");
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    let layout = Layout::new(&dag).unwrap();
    let prices = Prices::new(1, [Gap { open: 0, extend: 1 }]).unwrap();
    let req = Request { prices, ends: Ends::Global, dag: &dag, query: b"AB", cutoff: usize::MAX };
    for price in [2, 3, 4] {
        let l = Limits { price, ..LIMITS };
        let mut reach = Reach::<3>::new(&layout, l, 2, false).unwrap();
        assert_eq!(collect::<1, 3, true>(req, l, &layout, &mut reach, 0).unwrap(), Some((2, 2)));
        let tip: Cell<1> = reach.row(1).at(2);
        let clip: Cell<1> = reach.row(0).at(2);
        assert_eq!(tip.best, 1);
        assert_eq!(clip.delete[0], if price < 4 { u128::MAX } else { 2 });
    }
}

#[test]
fn a_deletion_clip_can_decide_the_final_pair_at_a_fork() {
    use crate::{Op, Run};
    let g = Input::new(b"ABBC", &[(S, 1), (1, 2), (2, 3), (2, 4), (3, T), (4, T)]);
    let mut dag = Dag::new(&g.nodes, &g.edges).unwrap();
    let prices = Prices::new(2, [Gap { open: 5, extend: 1 }]).unwrap();
    for _ in 0..2 {
        let req = Request { prices, ends: Ends::Global, dag: &dag, query: b"AB", cutoff: 6 };
        let hit = attempt::<1, 3, true>(req, LIMITS).unwrap().unwrap().hit.unwrap();
        assert_eq!((hit.alignment.score, hit.alignment.walk), (6, vec![1, 2, 3]));
        // Greedy pairing reaches (2,2), but pairing the last B wins
        // the tie. Its only predecessor is the clipped deletion (1,2).
        let pair = Run { op: Op::Match, len: 1 };
        assert_eq!(hit.alignment.runs, [pair, Run { op: Op::Delete, len: 1 }, pair]);
        dag.reverse_incoming();
    }
}

#[test]
fn paying_an_opening_neither_loses_credit_nor_forces_that_line() {
    let a = Gap { open: 0, extend: 3 };
    let b = Gap { open: 4, extend: 1 };
    let empty = Dag::new(&[], &[(S, T)]).unwrap();
    let one = Dag::new(&[(1, b'A')], &[(S, 1), (1, T)]).unwrap();
    for lines in [[a, b], [b, a]] {
        let prices = Prices::new(13, lines).unwrap();
        let req = Request { prices, ends: Ends::Global, dag: &empty, query: b"XX", cutoff: 6 };
        // The first byte costs three or five. Both paid lines can
        // finish at six, even though another opening would be too dear.
        let l = Limits { price: 6, ..LIMITS };
        let layout = Layout::new(&empty).unwrap();
        let mut reach = Reach::<5>::new(&layout, l, 2, false).unwrap();
        assert_eq!(collect::<2, 5, true>(req, l, &layout, &mut reach, 0).unwrap(), Some((6, 0)));
        let tip: Cell<2> = reach.row(2).at(0);
        assert_eq!(tip.insert, [6, 6]);

        // After X, continuing on its tariff for the remaining deficit
        // costs nine. Closing, matching A, and opening the other costs seven.
        let change = Request { dag: &one, query: b"XAYYY", cutoff: 10, ..req };
        let hit = attempt::<2, 5, true>(change, LIMITS).unwrap().unwrap().hit.unwrap();
        assert_eq!(hit.alignment.score, 10);
        assert_eq!(hit.alignment.walk, [1]);
        assert_eq!(hit.alignment.runs, [
            crate::Run { op: crate::Op::Insert, len: 1 },
            crate::Run { op: crate::Op::Match, len: 1 },
            crate::Run { op: crate::Op::Insert, len: 3 },
        ]);
        let low = Request { cutoff: 9, ..change };
        assert!(attempt::<2, 5, false>(low, LIMITS).unwrap().is_none());
    }
}

#[test]
fn clipped_fees_compare_like_full_precision_whole_gaps() {
    let rates = [
        Gap { open: 0, extend: 3 },
        Gap { open: 4, extend: 1 },
        Gap { open: usize::MAX, extend: 1 },
        Gap { open: usize::MAX, extend: usize::MAX },
        Gap { open: 1, extend: 4094 },
    ];
    for a in rates {
        for b in rates {
            let p = Prices::new(1, [a, b]).unwrap();
            for budget in [0, 1, 6, 7, 8, 31, 4095] {
                let clip = |x: u128| x.min(u128::from(budget) + 1) as u16;
                let (first, extend) = (p.first.map(clip), p.extend.map(clip));
                for d in [0, 1, 2, 3, 4, 31, 4094, 4095, 65534] {
                    let fresh = whole(p, u128::from(d));
                    for field in [H, ins(0), del(0), ins(1), del(1)] {
                        let mut want = fresh;
                        for (f, &rate) in p.extend.iter().enumerate() {
                            if field == ins(f) { want = want.min(rate * u128::from(d)); }
                        }
                        for left in [0, budget / 2, budget] {
                            assert_eq!(affordable(d, left, field, first, extend), want <= u128::from(left));
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn narrow_infix_intervals_keep_the_first_address_on_overlap() {
    let g = Input::chain(&[42; 64]);
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    let layout = Layout::new(&dag).unwrap();
    let (s, j) = layout.position(17);
    // Eight slots per segment, fewer than all or the predicted span.
    // Distant arrivals can use two four-slot intervals. Their physical
    // storage never overlaps, even when some diagonal keys do.
    for (p, q) in [(0, 2), (0, -3), (0, -13), (14, -9), (-13, 14)] {
        let mut reach = Reach::<3>::new(&layout, Limits { slots: 16, ..LIMITS }, 40, true).unwrap();
        let intervals = [p - 2..p + 2, q - 2..q + 2];
        let row = |k: i32| (k + i32::from(j)) as u16;
        let mut head = std::collections::BTreeMap::new();
        for k in [p, q].into_iter().chain(-16..=22).chain((-16..=22).rev()) {
            let got = reach.slot(s, row(k), j);
            if !intervals.iter().any(|r| r.contains(&k)) {
                assert_eq!(got, Err(Stop::Width));
                let cell: Cell<1> = reach.row(row(k) as usize).at(17);
                assert_eq!(cell.best, u128::MAX);
                continue;
            }
            let slot = got.unwrap();
            assert_eq!(*head.entry(k).or_insert(slot), slot);
            if !reach.covered::<true>(slot, H, j) {
                reach.record::<true>(slot, H, j, row(k)).unwrap();
            }
            for (&key, &old) in &head {
                let cell: Cell<1> = reach.row(row(key) as usize).at(17);
                assert_eq!(cell.best, u128::from(row(key)));
                assert_eq!(slot == old, key == k);
            }
        }
    }
}

#[test]
fn a_third_infix_arrival_can_invalidate_a_zero_price_winner() {
    fn check<const N: usize, const F: usize>(dag: &Dag, first: u8, lines: [Gap; N]) {
        let prices = Prices::new(2, lines).unwrap();
        let req = Request { prices, ends: Ends::Infix, dag, query: b"A", cutoff: 0 };
        for slots in [4, 6] {
            let l = Limits { slots, ..LIMITS };
            let score = attempt::<N, F, false>(req, l);
            let trace = attempt::<N, F, true>(req, l);
            // Two single-slot intervals suffice for starts after 1
            // and 9. A free match from the source takes one of them
            // first, so we can run out before seeing the best end.
            if slots == 4 && first == b'A' {
                assert_eq!(score.err(), Some(Stop::Width));
                assert_eq!(trace.err(), Some(Stop::Width));
            } else {
                let answer = score.unwrap().unwrap();
                assert_eq!(answer.score, 0);
                assert!(answer.hit.is_none());
                let hit = trace.unwrap().unwrap().hit.unwrap();
                assert_eq!((hit.start, hit.end, hit.alignment.score), (9, 1, 0));
                assert_eq!(hit.alignment.walk, [1]);
            }
        }
    }
    let a = Gap { open: 5, extend: 1 };
    let b = Gap { open: 0, extend: 3 };
    for first in *b"BA" {
        let dag = Dag::new(
            &[(9, first), (1, b'A'), (8, b'A')], &[(S, 9), (9, 1), (1, 8), (8, T)],
        ).unwrap();
        check::<1, 3>(&dag, first, [a]);
        check::<2, 5>(&dag, first, [a, b]);
    }
}

#[test]
fn only_good_anchored_progress_can_extend_the_queue_once() {
    // One source, one jump, then exactly one event per mismatch.
    // The first drain enqueues the first mismatch as its third event.
    let solve = |query: &[u8], ends, cutoff, work, queued| {
        let g = Input::chain(&vec![b'A'; query.len()]);
        let dag = Dag::new(&g.nodes, &g.edges).unwrap();
        let prices = Prices::new(1, [Gap { open: 5, extend: 1 }]).unwrap();
        let req = Request { prices, ends, dag: &dag, query, cutoff };
        let limits = Limits { price: 5, probe: Some(1), work, queued, ..LIMITS };
        attempt::<1, 3, false>(req, limits).map(|answer| answer.unwrap().score)
    };
    let q = b"AAAAAABBB";
    let unbounded = usize::MAX;
    for ends in [Ends::Global, Ends::Prefix] {
        assert_eq!(solve(q, ends, unbounded, 3, 100), Ok(3));
        assert_eq!(solve(q, ends, 3, 3, 100), Err(Stop::Work));
        assert_eq!(solve(b"AAAAABBBB", ends, unbounded, 3, 100), Err(Stop::Work));
        // Six events fit. A seventh cannot get a second extension.
        assert_eq!(solve(b"AAAAAAAABBBB", ends, unbounded, 3, 100), Ok(4));
        assert_eq!(solve(b"AAAAAAAAAABBBBB", ends, unbounded, 3, 100), Err(Stop::Work));
        // Ten bucket slots cover prices zero and one before progress.
        assert_eq!(solve(q, ends, unbounded, 100, 10), Ok(3));
        assert_eq!(solve(q, ends, 3, 100, 10), Err(Stop::Queue));
        assert_eq!(solve(q, ends, unbounded, 100, 8), Err(Stop::Queue));
    }
    assert_eq!(solve(q, Ends::Infix, unbounded, 3, 100), Err(Stop::Work));
}

#[test]
fn diagonal_windows_separate_keys_on_both_sides_of_a_join() {
    let mut g = Input::chain(&[b'A'; 27]);
    g.edges.extend([(S, T), (S, 17), (2, 12), (9, 21), (19, T)]);
    g.nodes.extend([(T - 3, 1), (T - 2, 2)]);
    g.edges.extend([(4, T - 3), (T - 3, T - 2), (T - 2, 23)]);
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    let layout = Layout::new(&dag).unwrap();
    let remaining = tails(&dag);
    let longest = remaining[S];
    for m in [0, 1, 12, 26, 27, 28, 58] {
        for price in [0, 1, 2, 7, 18, 4095] {
            for (probe, scale) in [(None, 1), (Some(4095), 2)] {
                let mut reach = Reach::<3>::new(&layout, Limits { price, probe, ..LIMITS }, m, true).unwrap();
                let lower = m.min(longest).saturating_sub(scale * usize::from(price));
                let upper = longest + usize::from(price);
                let mut keys = vec![None; LIMITS.slots];
                let mut slots = std::collections::BTreeMap::new();
                for (v, &tail) in remaining.iter().enumerate() {
                    let (s, j) = layout.position(v);
                    for i in (0..=m).rev() {
                        // Allow even losing arrivals, on either edge of
                        // the interval. Compute tails on the raw byte DAG.
                        if !(lower..=upper).contains(&(i + tail)) { continue; }
                        let key = (s, i as i32 - i32::from(j));
                        let at = reach.slot(s, i as u16, j).unwrap();
                        assert_eq!(*slots.entry(key).or_insert(at), at);
                        assert_eq!(*keys[at].get_or_insert(key), key);
                    }
                }
            }
        }
    }
}

#[test]
fn a_paid_deletion_from_a_free_start_can_reach_the_last_diagonal() {
    let g = Input::chain(b"AA");
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    let layout = Layout::new(&dag).unwrap();
    let prices = Prices::new(1, [Gap { open: 0, extend: 1 }]).unwrap();
    for (cutoff, probe, price, kept) in [
        (1, None, 1, false),
        (usize::MAX, Some(1), 1, true),
        (3, None, 3, true),
    ] {
        let req = Request { dag: &dag, query: b"CA", prices, ends: Ends::Infix, cutoff };
        let l = Limits { price, probe, ..LIMITS };
        let hit = attempt::<1, 3, true>(req, l).unwrap().unwrap().hit.unwrap();
        assert_eq!((hit.start, hit.end, hit.alignment.score), (S, 1, 1));
        assert_eq!(hit.alignment.walk, [1]);
        assert_eq!(hit.alignment.runs, [
            crate::Run { op: crate::Op::Insert, len: 1 },
            crate::Run { op: crate::Op::Match, len: 1 },
        ]);
        // A row-zero deletion is hidden from the traceback cursor.
        // Inspect the actual write at diagonal -2 before that mask.
        let mut r = Reach::<3>::new(&layout, l, 2, true).unwrap();
        let starts = required(req, price);
        assert_eq!(collect::<1, 3, true>(req, l, &layout, &mut r, starts).unwrap(), Some((1, 1)));
        let (s, j) = layout.position(2);
        let at = r.slot(s, 0, j);
        assert_eq!(at.is_ok_and(|slot| r.covered::<true>(slot, del(0), j)), kept);
    }
}

#[test]
fn infix_starts_match_every_raw_suffix_through_four_bytes() {
    use crate::graph::tests::exhaustive::ordered;
    let mut valid = 0;
    for n in 0..=4 {
        ordered(n, |g| {
            let Some(paths) = g.paths() else { return; };
            valid += 1;
            let dag = Dag::new(&g.nodes, &g.edges).unwrap();
            let layout = Layout::new(&dag).unwrap();
            for minimum in 0..=n + 1 {
                // All cuts of each complete walk, with their actual
                // remaining lengths. No topological order or compaction.
                let mut want = vec![false; n + 1];
                for path in &paths {
                    for (i, v) in [S].into_iter().chain(path.ids.iter().copied()).enumerate() {
                        want[v] |= path.ids.len() - i >= minimum;
                    }
                }
                let mut got = vec![false; n + 1];
                layout.infix_starts(minimum as u16, |s, j| {
                    let v = layout.rank(layout.segments[s as usize], j);
                    assert_eq!(layout.position(v), (s, j));
                    assert!(!got[dag.id(v)]);
                    got[dag.id(v)] = true;
                    Ok(())
                }).unwrap();
                assert_eq!(got, want, "{g:?}, need {minimum}");
            }
        });
    }
    assert_eq!(valid, 3481);
}

#[test]
fn exit_and_terminal_order_on_unequal_arms() {
    // The two spellings are AB and A. Only AB can finish the infix at
    // zero. Both A cuts can finish the prefix, with ID 1 preferred.
    let input = Input::new(b"AAB", &[(S, 1), (1, 3), (3, T), (S, 2), (2, T)]);
    let dag = Dag::new(&input.nodes, &input.edges).unwrap();
    let prices = Prices::new(2, [Gap { open: 5, extend: 1 }]).unwrap();
    for order in [[S, 1, 2, 3], [S, 2, 1, 3]] {
        let levels = (0..dag.width()).map(|v| order[dag.id(v)]).collect::<Vec<_>>();
        let (graph, _) = dag.by_level(&levels).unwrap();
        for (ends, query, walk) in [
            (Ends::Infix, b"AB".as_slice(), [1, 3].as_slice()),
            (Ends::Prefix, b"A", &[1]),
        ] {
            let req = Request { prices, ends, dag: &graph, query, cutoff: 0 };
            if ends == Ends::Prefix {
                // The source and the first terminal fit. Refusing the
                // last tie must invalidate even a score-zero endpoint.
                let small = Limits { records: 2, ..LIMITS };
                assert_eq!(attempt::<1, 3, true>(req, small).err(), Some(Stop::History));
            }
            let hit = attempt::<1, 3, true>(req, LIMITS).unwrap().unwrap().hit.unwrap();
            assert_eq!((hit.start, hit.end, hit.alignment.score), (S, *walk.last().unwrap(), 0));
            assert_eq!(hit.alignment.walk, walk);
        }
    }
}

#[test]
fn filtered_advances_cover_affordable_suffixes() {
    let mut g = Input::chain(b"ABABABAAAAA");
    g.edges.extend([(S, T), (3, T), (1, 5), (6, 8)]);
    g.nodes.extend([(T - 1, b'A'), (T - 3, b'B')]);
    g.edges.extend([(2, T - 3), (T - 3, T - 1), (T - 1, 9)]);
    let mut dag = Dag::new(&g.nodes, &g.edges).unwrap();
    dag.reverse_incoming();
    let ceilings = (0..=16).collect::<Vec<_>>();
    for (open, extend) in [(0, 3), (4, 1), (usize::MAX, 1), (0, usize::MAX)] {
        let prices = Prices::new(2, [Gap { open, extend }]).unwrap();
        for query in [b"".as_slice(), b"ABA", b"BCABAAA", b"ABABABAAAAAAAA"] {
            fields::<1, 3>(Request {
                prices, ends: Ends::Infix, dag: &dag, query, cutoff: usize::MAX,
            }, &ceilings);
            let a = Gap { open, extend };
            let b = Gap { open: 4, extend: 1 };
            for lines in [[a, b], [b, a]] {
                fields::<2, 5>(Request {
                    prices: Prices::new(2, lines).unwrap(), ends: Ends::Infix, dag: &dag, query,
                    cutoff: usize::MAX,
                }, &ceilings);
            }
        }
    }
}

#[test]
fn a_missing_word_can_be_an_exact_match_across_a_bubble() {
    const WORD: usize = 10;
    let mut text = [b'A'; 1536];
    text[1019] = b'C';
    text[1020..].fill(b'T');
    let mut g = Input::chain(&text);
    g.nodes.push((T - 1, b'G'));
    g.edges.extend([(1019, T - 1), (T - 1, 1021)]);
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    let mut layout = Layout::new(&dag).unwrap();
    layout.pack_chain().unwrap();
    let mut q = text[..1024].to_vec();
    let n = q.len();
    // The last word of the query matches on the C arm but the
    // packed labels place C and G next to each other in some order.
    assert_eq!(layout.segments.len(), 5);
    assert!(!layout.unlikely_infix(&q, 0));
    for k in 1..=2 {
        q[n - 1 - k * WORD] = b'X';
        assert!(!layout.unlikely_infix(&q, k as u16));
    }
    // Count enough absent words, even after two isolated hits.
    q[n - 1 - 5 * WORD] = b'X';
    assert!(layout.unlikely_infix(&q, 2));
}

#[test]
fn no_start_can_certify_only_the_actual_cutoff() {
    let input = Input::chain(b"AAAA");
    let dag = Dag::new(&input.nodes, &input.edges).unwrap();
    let prices = Prices::new(2, [Gap { open: 5, extend: 1 }]).unwrap();
    let req = Request { prices, ends: Ends::Infix, dag: &dag, query: b"AAAAZZ", cutoff: 6 };
    let none = Limits { queued: 0, ..LIMITS };
    // The caller's six rules out every cut without a single queue slot.
    assert!(attempt::<1, 3, true>(req, none).unwrap().is_none());
    let exact = Request { cutoff: 7, ..req };
    assert_eq!(attempt::<1, 3, true>(exact, none).err(), Some(Stop::Queue));
    assert_eq!(attempt::<1, 3, false>(exact, Limits { price: 6, ..none }).err(), Some(Stop::Price));
    let hit = attempt::<1, 3, true>(exact, LIMITS).unwrap().unwrap().hit.unwrap();
    assert_eq!((hit.start, hit.end, hit.alignment.score), (S, 4, 7));
}

#[test]
fn refusals_are_distinct_from_a_drained_miss() {
    let input = Input::chain(b"AAAA");
    let dag = Dag::new(&input.nodes, &input.edges).unwrap();
    let prices = Prices::new(2, [Gap { open: 3, extend: 1 }]).unwrap();
    let req = Request { prices, ends: Ends::Global, dag: &dag, query: b"AAAC", cutoff: 2 };
    for (change, reason) in [
        (Limits { work: 0, ..LIMITS }, Stop::Work),
        (Limits { comparisons: 2, ..LIMITS }, Stop::Work),
        (Limits { slots: 1, ..LIMITS }, Stop::Width),
        (Limits { price: 1, ..LIMITS }, Stop::Price),
        (Limits { price: 4096, ..LIMITS }, Stop::Size),
        (Limits { queued: 0, ..LIMITS }, Stop::Queue),
        (Limits { records: 0, ..LIMITS }, Stop::History),
    ] {
        assert_eq!(attempt::<1, 3, true>(req, change).err(), Some(reason));
    }
    assert_eq!(filled(usize::MAX, 0u8), Err(Stop::Allocation));
    // Score-only must be able to run with no history allowance.
    let score = attempt::<1, 3, false>(req, Limits { records: 0, ..LIMITS }).unwrap().unwrap();
    assert_eq!(score.score, 2);
    assert!(score.hit.is_none());
    let lower = Request { cutoff: 1, ..req };
    assert!(attempt::<1, 3, true>(lower, Limits { price: 1, ..LIMITS }).unwrap().is_none());
    assert!(attempt::<1, 3, true>(req, LIMITS).unwrap().unwrap().hit.is_some());
}

#[test]
fn chain_matches_stop_at_the_first_difference_query_limit_or_end() {
    let text: Vec<u8> = (0..=255).collect();
    let input = Input::chain(&text);
    let dag = Dag::new(&input.nodes, &input.edges).unwrap();
    let mut layout = Layout::new(&dag).unwrap();
    for packed in [false, true] {
        if packed { layout.pack_chain().unwrap(); }
        let chain = layout.segments[1];
        for j in 0..=text.len() {
            let rest = &text[j..];
            let mut q = rest.to_vec();
            q.push(0);
            for available in 0..=q.len() {
                let matched = layout.matches(chain, j as u16, &q[..available]);
                assert_eq!(matched, available.min(rest.len()));
            }
            for k in 0..rest.len() {
                q[k] ^= 1;
                for available in [0, k / 2, k, k + 1, q.len()] {
                    let matched = layout.matches(chain, j as u16, &q[..available]);
                    assert_eq!(matched, k.min(available), "packed={packed} j={j} k={k}");
                }
                q[k] ^= 1;
            }
        }
    }
}

#[test]
fn last_representable_vertex_and_query_length() {
    let m = usize::from(u16::MAX) - 1;
    let text = vec![219; m + 1];
    let make = |len| {
        let input = Input::chain(&text[..len]);
        Dag::new(&input.nodes, &input.edges).unwrap()
    };
    let prices = Prices::new(2, [Gap { open: 3, extend: 1 }]).unwrap();
    let dag = make(m);
    let req = Request { prices, ends: Ends::Global, dag: &dag, query: &text[..m], cutoff: 0 };
    let outcome = attempt::<1, 3, true>(req, LIMITS).unwrap().unwrap().hit.unwrap();
    assert_eq!((outcome.end, outcome.alignment.score), (m, 0));
    assert!(outcome.alignment.walk.iter().copied().eq(1..=m));
    let longer = Request { query: &text, ..req };
    assert_eq!(attempt::<1, 3, false>(longer, LIMITS).err(), Some(Stop::Size));
    let bigger = make(m + 1);
    let wider = Request { dag: &bigger, ..req };
    assert_eq!(attempt::<1, 3, false>(wider, LIMITS).err(), Some(Stop::Size));
}

#[test]
fn maximum_source_degree_counts_the_empty_path() {
    // Every byte forms its own chain. Source outdegree and segment
    // count both reach u16::MAX. Stable IDs stay full width.
    let n = usize::from(u16::MAX) - 1;
    let nodes = (T - n..T).map(|id| (id, b'A')).collect::<Vec<_>>();
    let mut edges = vec![(S, T)];
    for &(id, _) in &nodes { edges.extend([(S, id), (id, T)]); }
    let dag = Dag::new(&nodes, &edges).unwrap();
    let prices = Prices::new(2, [Gap { open: 3, extend: 1 }]).unwrap();
    let req = Request { prices, ends: Ends::Global, dag: &dag, query: b"A", cutoff: 0 };
    let limits = Limits {
        price: 0, slots: 3 * (n + 1), queued: n, records: n + 1, work: n + 1, ..LIMITS
    };
    let hit = attempt::<1, 3, true>(req, limits).unwrap().unwrap().hit.unwrap();
    assert_eq!((hit.start, hit.end, hit.alignment.score), (S, T - n, 0));
    assert_eq!(hit.alignment.walk, [T - n]);
    let empty = Request { query: b"", ..req };
    let hit = attempt::<1, 3, true>(empty, limits).unwrap().unwrap().hit.unwrap();
    assert_eq!((hit.start, hit.end, hit.alignment.score), (S, S, 0));
    assert!(hit.alignment.walk.is_empty());
}

#[test]
fn a_forced_insertion_can_spend_the_entire_budget_at_maximum_width() {
    // Each complete spelling is short by one, including both tied
    // alternatives. The jump reaches its first byte before we pay for X.
    let n = usize::from(u16::MAX) - 2;
    let mut q = vec![b'A'; n + 1];
    let mut g = Input::chain(&q[..n]);
    g.nodes.push((T - 1, b'A'));
    g.edges.extend([(47, T - 1), (T - 1, 49), (32, 60000)]);
    let dag = Dag::new(&g.nodes, &g.edges).unwrap();
    q[n - 1] = b'X';
    let cheap = Gap { open: 0, extend: 1 };
    let other = Gap { open: 0, extend: 3 };
    let limits = Limits { price: 8, slots: 1 << 20, ..LIMITS };
    // At zero, allow just the source event. Even the first matching
    // jump must account for the byte it just consumed.
    let only_source = Limits { work: 1, ..limits };
    let check = |hit: crate::graph::Placement| {
        assert_eq!((hit.start, hit.end, hit.alignment.score), (S, n, 1));
        assert!(hit.alignment.walk.iter().copied().eq(1..=n));
        let runs = &hit.alignment.runs;
        assert_eq!(runs.len(), 3);
        assert_eq!((runs[0].len, runs[1].op, runs[1].len, runs[2].len),
                   (n - 1, crate::Op::Insert, 1, 1));
    };
    for ends in [Ends::Global, Ends::Prefix, Ends::Infix] {
        let prices = Prices::new(4, [cheap]).unwrap();
        let req = Request { prices, ends, dag: &dag, query: &q, cutoff: 1 };
        let zero = Request { cutoff: 0, ..req };
        assert!(attempt::<1, 3, false>(zero, only_source).unwrap().is_none());
        check(attempt::<1, 3, true>(req, limits).unwrap().unwrap().hit.unwrap());
    }
    for order in [[cheap, other], [other, cheap]] {
        let prices = Prices::new(4, order).unwrap();
        let req = Request { prices, ends: Ends::Global, dag: &dag, query: &q, cutoff: 1 };
        let zero = Request { cutoff: 0, ..req };
        assert!(attempt::<2, 5, false>(zero, only_source).unwrap().is_none());
        check(attempt::<2, 5, true>(req, limits).unwrap().unwrap().hit.unwrap());
    }
}

#[test]
fn an_open_deletion_can_cross_a_join_at_the_cutoff() {
    // Two X vertices lead to the same Y. Both Xs have to survive the
    // fork, and both open deletions can extend across the join. The
    // smaller stable predecessor wins even if it was visited second.
    let mut g = Input::chain(b"AAAXYBBB");
    g.nodes.push((T - 1, b'X'));
    g.edges.extend([(3, T - 1), (T - 1, 5)]);
    let mut dag = Dag::new(&g.nodes, &g.edges).unwrap();
    fn check<const N: usize, const F: usize>(dag: &Dag, ends: Ends, gaps: [Gap; N], cutoff: usize) {
        let prices = Prices::new(13, gaps).unwrap();
        let req = Request { prices, ends, dag, query: b"AAABBB", cutoff };
        let low = Request { cutoff: cutoff - 1, ..req };
        assert!(attempt::<N, F, false>(low, LIMITS).unwrap().is_none());
        let hit = attempt::<N, F, true>(req, LIMITS).unwrap().unwrap().hit.unwrap();
        assert_eq!((hit.start, hit.end, hit.alignment.score), (S, 8, cutoff));
        assert_eq!(hit.alignment.walk, [1, 2, 3, 4, 5, 6, 7, 8]);
        let runs = &hit.alignment.runs;
        assert_eq!(runs.len(), 3);
        assert_eq!((runs[1].op, runs[1].len), (crate::Op::Delete, 2));
        fields::<N, F>(req, &[cutoff as u16 - 1, cutoff as u16]);
    }
    for _ in 0..2 {
        for ends in [Ends::Global, Ends::Prefix, Ends::Infix] {
            check::<1, 3>(&dag, ends, [Gap { open: 5, extend: 1 }], 7);
        }
        // The two charges tie for a run of length two.
        let a = Gap { open: 0, extend: 3 };
        let b = Gap { open: 4, extend: 1 };
        for ends in [Ends::Global, Ends::Prefix, Ends::Infix] {
            check::<2, 5>(&dag, ends, [a, b], 6);
            check::<2, 5>(&dag, ends, [b, a], 6);
        }
        dag.reverse_incoming();
    }
}

#[test]
fn longest_affordable_launch_keeps_the_second_line_and_the_last_cut() {
    let input = Input::chain(b"ZABCD");
    let dag = Dag::new(&input.nodes, &input.edges).unwrap();
    let a = Gap { open: 0, extend: 3 };
    let b = Gap { open: 4, extend: 1 };
    for lines in [[a, b], [b, a]] {
        let prices = Prices::new(15, lines).unwrap();
        let req = Request { prices, ends: Ends::Infix, dag: &dag, query: b"ABxxxxxCD", cutoff: 9 };
        // At nine, exactly five missing bytes can be inserted.
        for price in 0..=20 {
            let n = (0..=9).filter(|&i| whole(prices, i) <= u128::from(price)).max().unwrap();
            assert_eq!(required(req, price), 9 - n as u16);
        }
        let none = Limits { queued: 0, ..LIMITS };
        let low = Request { cutoff: 7, ..req };
        assert!(attempt::<2, 5, false>(low, none).unwrap().is_none());
        assert_eq!(attempt::<2, 5, true>(req, none).err(), Some(Stop::Queue));
        let short = Limits { price: 7, ..none };
        assert_eq!(attempt::<2, 5, false>(req, short).err(), Some(Stop::Price));
        let hit = attempt::<2, 5, true>(req, LIMITS).unwrap().unwrap().hit.unwrap();
        assert_eq!((hit.start, hit.end, hit.alignment.score), (1, 5, 9));
        assert_eq!(hit.alignment.walk, [2, 3, 4, 5]);
    }
}
