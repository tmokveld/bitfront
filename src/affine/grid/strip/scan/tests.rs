use super::*;
use super::super::witness::packed;
use crate::affine::tests::oracle::{Costs, global_score, replay};
use crate::affine::{Alignment, Mode::Global};

const DUAL: Costs<'_> = Costs { mismatch: 4, gaps: &[(6, 2), (24, 1)] };

struct Rng(u64);
impl Rng {
    fn pick(&mut self, n: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 as usize) % n
    }
    fn bases(&mut self, n: usize) -> Vec<u8> {
        (0..n).map(|_| b"ACGT"[self.pick(4)]).collect()
    }
}

// Absolute Gotoh costs, even on and beyond the proposed strip's walls.
// Use the low bit to break every tie in favour of touching an artificial
// wall. At the end an odd cost means that *all* optima are strictly inside.
fn with_touch<const ROWS: usize>(q: &[u8], t: &[u8], costs: Costs<'_>, rows: &[Walls]) -> (usize, bool) {
    let m = t.len();
    let gap = |r| costs.gaps.iter().map(|&(o, e)| o + r * e).min().unwrap();
    let mut row = vec![1usize; m + 1];
    let mut down = vec![[usize::MAX / 4; 2]; m + 1];
    let wall = |i: usize| {
        let a = rows[(i / ROWS).min(rows.len() - 2)].lo;
        let b = rows[i.saturating_sub(1) / ROWS].hi;
        move |j: usize| if (a > 0 && j <= a) || (b < m && j >= b) { !1 } else { usize::MAX }
    };
    let mask = wall(0);
    for j in 1..=m {
        row[j] = (2 * gap(j) + (row[j - 1] & 1)) & mask(j);
    }
    for i in 1..=q.len() {
        let mask = wall(i);
        let mut diag = row[0];
        row[0] = (2 * gap(i) + (row[0] & 1)) & mask(0);
        let mut right = [usize::MAX / 4; 2];
        for j in 1..=m {
            let keep = mask(j);
            let mut h = (diag + 2 * costs.mismatch * usize::from(q[i - 1] != t[j - 1])) & keep;
            diag = row[j];
            for (k, &(open, e)) in costs.gaps.iter().enumerate() {
                down[j][k] = (down[j][k].min(row[j] + 2 * open) + 2 * e) & keep;
                right[k] = (right[k].min(row[j - 1] + 2 * open) + 2 * e) & keep;
                h = h.min(down[j][k]).min(right[k]);
            }
            row[j] = h;
        }
    }
    (row[m] / 2, row[m] & 1 == 0)
}

fn straight(model: Model, q: &[u8], t: &[u8]) -> Guide {
    let mut g = Guide { paired: vec![u32::MAX; q.len()], ..Guide::default() };
    for (&x, &y) in q.iter().zip(t) {
        g.extend(model, if x == y { Op::Match } else { Op::Mismatch }, 1);
    }
    g.extend(model, Op::Delete, t.len() - g.j);
    g.extend(model, Op::Insert, q.len() - g.i);
    g
}

#[test]
fn omitting_the_refund_can_exclude_every_optimum() {
    let model = Model::new(&DUAL.aligner()).unwrap();
    let mut rng = Rng(0x9af1);
    let unit = rng.bases(300);
    let mut q: Vec<_> = unit.iter().copied().cycle().take(1025).collect();
    let edits = rng.bases(q.len());
    for (x, &y) in q.iter_mut().zip(&edits) {
        if rng.pick(14) == 0 {
            *x = y;
        }
    }
    let mut t = q.clone();
    t.rotate_left(unit.len());
    let rate = Rate { k: 4, short_cap: false };
    for (q, t) in [(&q, &t), (&t, &q)] {
        let g = straight(model, q, t);
        let rows = envelope::<HEIGHT>(&g, model, q, t, rate).unwrap().unwrap();
        assert_eq!(with_touch::<HEIGHT>(q, t, DUAL, &rows), (648, false));
        // Equalities in the guide remain the same. Suppress every other
        // seed while keeping the true guide prices and real grid.
        let bad = envelope::<HEIGHT>(&g, model, &vec![0; q.len()], &vec![2; t.len()], rate).unwrap().unwrap();
        assert_eq!(with_touch::<HEIGHT>(q, t, DUAL, &bad), (648, true));
        let mut ws = Workspace::default();
        let price = ws.fill_strip::<true>(model, q, t, &bad, &mut []).unwrap();
        assert!(price > 648, "accepted {price}");
    }
}

fn check_recovery(ws: &mut Workspace, model: Model, q: &[u8], t: &[u8], costs: Costs<'_>, score: usize) {
    let mut runs = Vec::new();
    let region = Region::Global { prefix: 0, suffix: 0 };
    let summary = ws.trace(model, region, q, t, score, Some(&mut runs)).unwrap();
    runs.reverse();
    let path = Alignment { query: 0..q.len(), target: 0..t.len(), score, runs };
    assert_eq!(replay(q, t, Global, costs, &path), summary);
}

#[test]
fn repair_an_overpayment_or_recover_from_checkpoints() {
    let mut ws = Workspace::default();
    let mut rng = Rng(11231);
    let q = rng.bases(2501);
    let mut t = q.clone();
    t[0] = 0;
    t.splice(1900..1900, [251; 17]);
    for costs in [DUAL, Costs { mismatch: 4, gaps: &[(5, 3), (10, 1)] }] {
        let model = Model::new(&costs.aligner()).unwrap();
        let expected = global_score(&q, &t, costs);
        for (q, t) in [(&q, &t), (&t, &q)] {
            let rows: Vec<_> = (0..=q.len().div_ceil(HEIGHT)).map(|k| Walls {
                lo: (k * HEIGHT).saturating_sub(96).min(t.len()),
                hi: ((k + 1) * HEIGHT + 96).min(t.len()),
            }).collect();
            for (faults, small) in [(1, false), (5, true), (5, false), (1, true)] {
                ws.begin_global();
                ws.rows.room = small.then_some(1024);
                let mut g = Guide { paired: vec![u32::MAX; q.len()], ..Guide::default() };
                g.extend(model, Op::Mismatch, 1);
                // Every detour crosses a sample inside a gap. One
                // overpayment fits the budget, five together do not.
                for k in 0..faults {
                    g.extend(model, Op::Match, 511 + k * 256 - g.i);
                    g.bridge::<true>(model, 31, 31);
                }
                g.extend(model, Op::Match, 1900 - g.i);
                g.extend(model, if q.len() > t.len() { Op::Insert } else { Op::Delete }, 17);
                g.extend(model, Op::Match, q.len() - g.i);
                assert!(g.price > expected);
                assert_eq!(ws.with_pilot(model, q, t, &rows, g), Ok(expected as i64));
                assert_eq!(ws.guide.known(), faults == 1);
                assert_eq!(ws.rows.active, faults != 1);
                check_recovery(&mut ws, model, q, t, costs, expected);
            }
        }
    }
}

#[test]
fn false_prefix_hints_can_only_delay_or_defeat_a_repair() {
    use super::super::Sample;
    let model = Model::new(&DUAL.aligner()).unwrap();
    let q = Rng(217).bases(16_384);
    for lag in [0, 2, 12] {
        let mut g = Guide { paired: vec![u32::MAX; q.len()], ..Guide::default() };
        g.extend(model, Op::Match, 1800);
        g.bridge::<true>(model, 31, 31);
        g.extend(model, Op::Match, q.len() - g.i);
        // The true price of every prefix on the diagonal is zero.
        // Hide this saving for up to twelve sample intervals.
        let samples: Vec<_> = (HEIGHT..q.len()).step_by(HEIGHT).map(|column| Sample {
            column,
            price: if (1831..1831 + HEIGHT * lag).contains(&column) { g.price as i64 } else { 0 },
        }).collect();
        let script = g.correct(model, &q, &q, 0, &samples).unwrap();
        assert_eq!(script.is_some(), lag <= 2);
        if let Some(script) = script {
            let mut ws = Workspace { guide: script, ..Workspace::default() };
            check_recovery(&mut ws, model, &q, &q, DUAL, 0);
        }
    }
}

#[test]
fn sorted_and_linked_events_agree_as_both_walls_advance() {
    use super::super::fine::Triplets;
    let mut rng = Rng(1181);
    let mut hits = 0;
    for n in [0, 4, 5, 6, 15, 16, 17, 40, 511, 1025, 8192] {
        let mut target = rng.bases(n);
        for (i, v) in target.iter_mut().enumerate() {
            if i % 30 < 12 { *v = 0xff; }
        }
        for short in [false, true] {
            let mut sorted = Triplets::<true>::new(&target, usize::MAX, short).unwrap();
            let mut linked = Triplets::<false>::new(&target, usize::MAX, short).unwrap();
            let (mut lo, mut hi) = (0, 0);
            for step in 0..96 {
                hi = (hi + rng.pick(n / 24 + 1)).min(n);
                lo = (lo + rng.pick(n / 48 + 1)).min(hi);
                let a = if step % 4 == 0 { vec![7; 17] } else { rng.bases(32) };
                let words = packed(&a).unwrap();
                let (mut x, mut y) = (Vec::new(), Vec::new());
                assert!(linked.mark(&words, lo, hi, |i, j, p, q| x.push((i, j, p, q))));
                assert!(sorted.mark(&words, lo, hi, |i, j, p, q| y.push((i, j, p, q))));
                x.sort_unstable();
                y.sort_unstable();
                assert_eq!(x, y);
                hits += x.len();
            }
        }
    }
    assert!(hits > 10_000);
    // A partial list cannot certify the strip, even at the last hit.
    for limit in [0, 1, 31, 32, 33] {
        let mut events = Triplets::<true>::new(&[0; 37], limit, false).unwrap();
        let mut seen = 0;
        assert_eq!(events.mark(&[0], 0, 37, |_, _, _, _| seen += 1), limit >= 32);
        assert_eq!(seen, limit.min(32));
    }
}

#[test]
fn masks_cover_overflows_at_the_axis_and_after_any_prefix() {
    // Check actual hit lists against the scalar balance. Short suffixes
    // start at zero at an axis. At length 16 also give the diagonal the
    // largest possible incoming credit. Monotonicity covers any prefix.
    use super::super::fine::Triplets;
    let target = [0; 16];
    for (x, k) in [2, 4].into_iter().flat_map(|x| [3, 4, 5, 6, 8].map(|k| (x, k))) {
        let short_cap = x == 2;
        let cap = (2 * x - 1) * k as i32 / x * x;
        let indexes = if k == 3 { Vec::new() } else { Rate { k, short_cap }.indexes(&target).unwrap() };
        let mut events = Triplets::<false>::new(&target, usize::MAX, short_cap).unwrap();
        for len in 1..=16 {
            let mut due = Vec::new();
            for bits in 0..1u32 << len {
                let mut word = 0;
                let mut d = if len == 16 { cap } else { 0 };
                for i in 0..len {
                    let miss = bits >> i & 1;
                    word = (word << 2) | (miss * (1 + i as u32 % 3));
                    let next = d + x - x * k as i32 * miss as i32;
                    if i + 1 == len && next > cap { due.push(word); }
                    d = next.clamp(0, cap);
                }
            }
            if k == 3 {
                let mut found = vec![false; due.len()];
                assert!(events.mark(&due, len - 1, len, |i, j, _, _| {
                    assert_eq!(j + 1, len);
                    found[i] = true;
                }));
                assert!(found.into_iter().all(|v| v), "x={x} len={len}");
            } else {
                for word in due {
                    assert!(indexes.iter().any(|index| index.hits(word).contains(&(len as u32 - 1))),
                        "x={x} len={len} k={k} word={word}");
                }
            }
        }
    }
}

#[test]
fn only_traced_searches_build_or_recover_a_pilot_path() {
    use crate::affine::tests::observe;
    let mut rng = Rng(7043);
    let mut a = DUAL.aligner();
    let model = Model::new(&a).unwrap();
    let mut ws = Workspace::default();
    for n in [1243, THIN + 1859] {
        let q = rng.bases(n);
        let mut t = Vec::new();
        for &c in &q {
            match rng.pick(30) {
                0 => t.push(c ^ 1),
                1 => t.extend([b'C', c]),
                2 => {}
                _ => t.push(c),
            }
        }
        let (price, work) = observe(|| ws.try_scan::<true>(model, &q, &t).unwrap().unwrap());
        assert!(work > 0);
        ws.release();
        assert_eq!(observe(|| ws.try_scan::<false>(model, &q, &t)), (Ok(Some(price)), 0));
        assert_eq!(observe(|| a.score(&q, &t, Global)), (Ok(price as usize), 0));
        assert_eq!(observe(|| a.locate(&q, &t, Global).unwrap().score), (price as usize, 0));
    }
}

#[test]
fn an_attaining_guide_can_be_read_and_discarded() {
    let mut ws = Workspace::default();
    let mut rng = Rng(0xcc123);
    let q = rng.bases(THIN + 81);
    let mut t = q.clone();
    t[370] = 0;
    t[600] = 1;
    t.splice(1744..1744, [251; 21]);
    for costs in [DUAL, Costs { mismatch: 4, gaps: &[(5, 3), (10, 1)] }] {
        let model = Model::new(&costs.aligner()).unwrap();
        for (q, t) in [(&q, &t), (&t, &q)] {
            let expected = global_score(q, t, costs);
            let price = ws.try_scan::<true>(model, q, t).unwrap();
            assert_eq!(price, Some(expected as i64));
            assert!(ws.guide.known());
            let region = Region::Global { prefix: 0, suffix: 0 };
            let mut runs = Vec::new();
            let summary = ws.trace(model, region, q, t, expected, Some(&mut runs)).unwrap();
            runs.reverse();
            let path = Alignment { query: 0..q.len(), target: 0..t.len(), score: expected, runs };
            assert_eq!(replay(q, t, Global, costs, &path), summary);
            let region = Region::Global { prefix: 0, suffix: 0 };
            assert_eq!(ws.trace(model, region, q, t, expected, None).unwrap(), summary);
            assert_eq!(ws.compute::<true>(model, b"bad", b"ab", 0, usize::MAX), Ok(None));
            assert!(!ws.guide.known());
        }
    }
}

#[test]
fn sparse_rows_restore_a_shifted_strip_across_both_gap_orientations() {
    let mut rng = Rng(8373);
    let q = rng.bases(5233);
    let mut t = q.clone();
    t.drain(1720..2117);
    t.splice(3589..3589, [0; 613]);
    let mut ws = Workspace::default();
    let model = Model::new(&DUAL.aligner()).unwrap();
    for (q, t) in [(&q, &t), (&t, &q)] {
        let g = Guide::make::<true>(model, q, t).unwrap().unwrap();
        let rate = Rate { k: 4, short_cap: false };
        let mut rows = envelope::<HEIGHT>(&g, model, q, t, rate).unwrap().unwrap();
        assert!(refine::<16, false>(&g, model, q, t, &mut rows, true).unwrap());
        let (price, touches) = with_touch::<HEIGHT>(q, t, DUAL, &rows);
        assert!(!touches);
        let mut paths = Vec::new();
        for small in [true, false, true] {
            ws.rows.room = small.then_some(512);
            assert_eq!(ws.fill_strip::<true>(model, q, t, &rows, &mut []), Ok(price as i64));
            assert_eq!(ws.rows.every > 8, small);
            let mut runs = Vec::new();
            let region = Region::Global { prefix: 0, suffix: 0 };
            let stats = ws.trace(model, region, q, t, price, Some(&mut runs)).unwrap();
            runs.reverse();
            let path = Alignment { query: 0..q.len(), target: 0..t.len(), score: price, runs };
            assert_eq!(replay(q, t, Global, DUAL, &path), stats);
            paths.push(path.runs);
        }
        // How many rows fit in memory must not decide between ties.
        assert!(paths[0] == paths[1] && paths[1] == paths[2]);
    }
}

#[test]
fn projected_aliases_cannot_create_literal_anchors() {
    let q = Rng(4108).bases(16_384);
    let mut t: Vec<_> = q.iter().map(|&b| b ^ 128).collect();
    let model = Model::new(&DUAL.aligner()).unwrap();
    let hits = |q: &[u8], t: &[u8]| super::super::anchors::Chain::new(model, q, t, 1).unwrap().anchors().len();
    assert_eq!(hits(&q, &t), 0);
    for i in (0..t.len()).step_by(1024) { t[i..i + 36].copy_from_slice(&q[i..i + 36]); }
    // Enough hits for the first screen but excessive pilot work.
    assert!(hits(&q, &t) * 1024 >= q.len());
    assert!(Guide::make::<true>(model, &q, &t).unwrap().is_none());
    assert!(Guide::make::<true>(model, &t, &q).unwrap().is_none());
    assert_eq!(Guide::make::<true>(model, &q, &q).unwrap().unwrap().price, 0);
}

#[test]
fn every_projected_copy_in_a_moving_window_is_reported() {
    copies::<true>();
    copies::<false>();
}

fn copies<const SMALL: bool>() {
    // Include byte aliases, repetitions, windows narrower than a
    // pattern, and a far corner exactly at a bin boundary.
    let mut text = Rng(19).bases(4 * BIN);
    text.copy_within(4..140, 183);
    text[330..450].fill(0xff);
    text[233] ^= 0x80;
    let raw = packed(&text).unwrap();
    for (k, short_cap) in [(4, false), (5, false), (6, false), (8, false), (4, true)] {
        let rate = Rate { k, short_cap };
        let all = rate.indexes(&text).unwrap();
        let mut windows = rate.windows::<SMALL>(text.len()).unwrap();
        let (mut words, mut known) = (Rolling::new(&text), 0);
        for (lo, hi) in [(0, 0), (0, 6), (0, 7), (0, 8), (6, 9), (30, 128), (95, 256),
            (127, 330), (329, 384), (383, 384), (409, 512), (512, 512)] {
            while known < hi {
                let len = 100.min(hi - known);
                let block = words.next(len);
                assert_eq!(block, &raw[known..known + len]);
                for window in &mut windows { window.advance(block, known); }
                known += len;
            }
            for (full, window) in all.iter().zip(&windows) {
                for &word in &raw {
                    let want = full.hits(word).iter().copied().filter(|&j| (lo..hi).contains(&(j as usize)));
                    assert!(window.hits(word, lo).eq(want), "k={k} range={lo}..{hi}");
                }
            }
        }
    }
}

// Enumerate all whole gaps and compute the unsparsified balance. The
// seed and lookback tests may grant more events but cannot omit any
// positive overflow. A diagonal-only balance is a deliberate fault.
fn check_carry(model: Model, q: &[u8], t: &[u8]) -> (usize, bool) {
    use super::super::fine::Triplets;
    let (n, m) = (q.len(), t.len());
    let mut hit = vec![false; n * m];
    let mut events = Triplets::<false>::new(t, usize::MAX, false).unwrap();
    assert!(events.mark(&packed(q).unwrap(), 0, m, |i, j, x, y| {
        hit[i * m + j] = carry::possible(x, y);
    }));
    let mut d = vec![vec![0; m + 1]; n + 1];
    let mut broken = d.clone();
    let mut overflows = 0;
    let mut last_missed = false;
    let fee = |len| 3 * (model.gap(len) as i32 - len as i32);
    for i in 1..=n {
        for j in 1..=m {
            let gain = if q[i - 1] == t[j - 1] { 4 } else { -8 };
            let paid = d[i - 1][j - 1] + gain;
            let wrong = broken[i - 1][j - 1] + gain;
            if paid > 28 {
                assert!(hit[(i - 1) * m + j - 1], "overflow at ({i},{j})");
                overflows += 1;
                last_missed |= i == n && j == m && wrong <= 28;
            }
            let a = (1..=i).map(|k| d[i - k][j] - fee(k)).max().unwrap();
            let b = (1..=j).map(|k| d[i][j - k] - fee(k)).max().unwrap();
            d[i][j] = a.max(b).max(paid).clamp(0, 28);
            broken[i][j] = wrong.clamp(0, 28);
        }
    }
    (overflows, last_missed)
}

#[test]
fn a_short_gap_can_carry_credit_between_diagonals() {
    let model = Model::new(&DUAL.aligner()).unwrap();
    assert!(carry::eligible(model));
    // Seven matches earn 28. The opening uses 21 and six more
    // matches give 31. A reset would miss the final event.
    let a = b"ACGTACGTACGTAC";
    let b = b"ACGTACGACGTAC";
    assert!(check_carry(model, a, b).1);
    assert!(check_carry(model, b, a).1);
    let single = Costs { mismatch: 4, gaps: &[(7, 1)] };
    assert!(!carry::eligible(Model::new(&single.aligner()).unwrap()));
    let mut rng = Rng(816);
    let mut count = 0;
    for _ in 0..128 {
        let q = rng.bases(32);
        let mut t = q.clone();
        let at = rng.pick(28);
        let len = 1 + rng.pick(4);
        t.drain(at..at + len);
        for _ in 0..3 {
            let place = rng.pick(t.len());
            t[place] ^= 1 << rng.pick(8);
        }
        count += check_carry(model, &q, &t).0;
        count += check_carry(model, &t, &q).0;
    }
    assert!(count > 1000);
}

#[test]
fn a_crowded_short_strip_leaves_the_full_cutoff_to_the_next_search() {
    let mut rng = Rng(1901);
    let q: Vec<_> = (0..1536).map(|_| b"AC"[rng.pick(2)]).collect();
    let mut t = q.clone();
    t.splice(672..682, [b'C'; 29]);
    for c in t.iter_mut().step_by(9) { *c ^= b'A' ^ b'C'; }
    let hits = super::super::pairs(&q, &t).unwrap() / q.len() as u64;
    assert!(hits > 2 * FEW && hits < CROWD);

    let model = Model::new(&DUAL.aligner()).unwrap();
    let score = global_score(&q, &t, DUAL);
    let mut ws = Workspace::default();
    for (q, t) in [(&q, &t), (&t, &q)] {
        assert_eq!(ws.scan::<true>(model, q, t, usize::MAX), Ok(None));
        assert_eq!(ws.compute::<true>(model, q, t, score - 1, usize::MAX), Ok(None));
        assert_eq!(ws.compute::<false>(model, q, t, score, usize::MAX), Ok(Some(score)));
        assert_eq!(ws.compute::<true>(model, q, t, score, usize::MAX), Ok(Some(score)));
        check_recovery(&mut ws, model, q, t, DUAL, score);
    }
}

#[test]
fn dispatch_uses_the_script_ceiling_and_clears_the_previous_trace() {
    let q = Rng(117).bases(12_289);
    let mut t = q.clone();
    t[1000] ^= 128;
    t.splice(7000..7000, [255; 21]);
    let model = Model::new(&DUAL.aligner()).unwrap();
    let mut ws = Workspace::default();
    let price = 4 + 24 + 21;
    for (q, t) in [(&q, &t), (&t, &q)] {
        assert_eq!(ws.scan::<true>(model, q, t, q.len() / 12 - 1), Ok(None));
        assert_eq!(ws.scan::<true>(model, q, t, usize::MAX), Ok(Some(price as i64)));
        assert!(ws.guide.known());
        check_recovery(&mut ws, model, q, t, DUAL, price);
        assert_eq!(ws.compute::<false>(model, q, t, price, usize::MAX), Ok(Some(price)));
        assert!(!ws.guide.known());
        assert_eq!(ws.compute::<true>(model, q, t, price - 1, usize::MAX), Ok(None));
        for limit in [price, usize::MAX] {
            assert_eq!(ws.compute::<true>(model, q, t, limit, usize::MAX), Ok(Some(price)));
            assert!(ws.guide.known());
            check_recovery(&mut ws, model, q, t, DUAL, price);
            ws.release();
            assert!(!ws.guide.known());
        }
    }
    for costs in [
        Costs { mismatch: 4, gaps: &[(6, 1)] },
        Costs { mismatch: 2, gaps: &[(4, 1), (2, 3)] },
        Costs { mismatch: 3, gaps: &[(6, 1)] },
        Costs { mismatch: 4, gaps: &[(7, 2), (24, 3)] },
    ] {
        assert_eq!(ws.scan::<true>(Model::new(&costs.aligner()).unwrap(), &q, &t, usize::MAX), Ok(None));
    }
    // The second piece here never wins. Its extension still prevents
    // normalization, so the certificate reserves two per gap byte.
    let costs = Costs { mismatch: 4, gaps: &[(6, 2), (24, 3)] };
    let projected = Model::new(&costs.aligner()).unwrap();
    assert_eq!(Balance::units(projected), (2, 4));
    ws.begin_global();
    assert_eq!(ws.scan::<true>(projected, &q, &t, usize::MAX), Ok(Some(52)));
    check_recovery(&mut ws, projected, &q, &t, costs, 52);
    assert_eq!(ws.scan::<true>(model, &q[..MIN - 1], &t, usize::MAX), Ok(None));
    assert_eq!(ws.scan::<true>(model, &q, &t[..MIN / 2], usize::MAX), Ok(None));
    let repeat = vec![0xff; MIN];
    assert_eq!(ws.scan::<true>(model, &repeat, &repeat, usize::MAX), Ok(None));
}

#[test]
#[ignore = "full global tables on long pairs, use release mode"]
fn public_cutoffs_and_ties_on_trimmed_inputs() {
    let mut rng = Rng(0x1d97);
    let mut ws = Workspace::default();
    for rate in [5, 10, 15] {
        let q = rng.bases(13_021);
        let mut t = q.clone();
        for x in &mut t[79..12_879] {
            if rng.pick(100) < rate { *x ^= 1 << rng.pick(8); }
        }
        t.drain(3400..3453);
        t.splice(8192..8192, [0xff; 91]);
        for (q, t) in [(&q, &t), (&t, &q)] {
            let expected = global_score(q, t, DUAL);
            let mut a = DUAL.aligner();
            let model = Model::new(&a).unwrap();
            let (prefix, suffix) = matching_ends(q, t);
            let core = (&q[prefix..q.len() - suffix], &t[prefix..t.len() - suffix]);
            ws.begin_global();
            assert_eq!(ws.scan::<true>(model, core.0, core.1, usize::MAX), Ok(Some(expected as i64)));
            let path = a.align(q, t, Global).unwrap();
            assert_eq!(path.score, expected);
            let summary = replay(q, t, Global, DUAL, &path);
            assert_eq!(a.align_at_most(q, t, Global, expected - 1).unwrap(), None);
            for cutoff in [expected, expected + 1, usize::MAX] {
                assert_eq!(a.summary_at_most(q, t, Global, cutoff).unwrap().as_ref(), Some(&summary));
                assert_eq!(a.align_at_most(q, t, Global, cutoff).unwrap().as_ref(), Some(&path));
            }
        }
    }
}

// Letters that share a projection, arbitrary bytes and tandem repeats.
fn noisy(rng: &mut Rng, n: usize) -> [Vec<u8>; 2] {
    let wide = rng.pick(2) == 0;
    let letter = |rng: &mut Rng| if wide { rng.pick(256) as u8 } else { b"ACGT"[rng.pick(4)] };
    let mut q: Vec<u8> = (0..n).map(|_| letter(rng)).collect();
    if rng.pick(4) == 0 {
        let (at, period) = (rng.pick(n / 2), 1 + rng.pick(40));
        for i in at + period..at + n / 4 { q[i] = q[i - period]; }
    }
    let rate = 2 + rng.pick(14);
    let mut t = Vec::new();
    for &x in &q {
        match rng.pick(300) {
            r if r >= 3 * rate => t.push(x),
            r if r % 3 == 0 => t.push(letter(rng)),
            r if r % 3 == 1 => t.extend((0..=rng.pick(5)).map(|_| letter(rng))),
            _ => {}
        }
    }
    if rng.pick(3) == 0 {
        let (at, len) = (rng.pick(t.len() / 2), rng.pick(n / 20));
        t.drain(at..at + len);
    }
    [q, t]
}

fn setting(name: &str, usual: usize) -> usize {
    std::env::var(name).ok().and_then(|v| v.parse().ok()).unwrap_or(usual)
}

const PRICES: [Costs<'_>; 11] = [
    DUAL,
    Costs { mismatch: 2, gaps: &[(3, 1)] },
    Costs { mismatch: 4, gaps: &[(5, 3), (10, 1)] },
    Costs { mismatch: 2, gaps: &[(2, 2), (6, 1)] },
    Costs { mismatch: 4, gaps: &[(7, 1)] },
    Costs { mismatch: 5, gaps: &[(5, 3)] },
    Costs { mismatch: 6, gaps: &[(4, 3), (24, 2)] },
    Costs { mismatch: 4, gaps: &[(5, 2)] },
    Costs { mismatch: 8, gaps: &[(5, 3)] },
    Costs { mismatch: 7, gaps: &[(5, 3), (13, 2)] },
    Costs { mismatch: 4, gaps: &[(3, 5)] },
];

#[test]
fn cost_only_contacts_leave_room_for_tied_paths() {
    let mut rng = Rng(0x615c + setting("STRIP_SEED", 0) as u64);
    let trials = setting("CONTACT_TRIALS", 25);
    let (mut checked, mut holes, mut finer) = (0, 0, 0);
    for trial in 0..trials {
        let costs = PRICES[trial % PRICES.len()];
        let model = Model::new(&costs.aligner()).unwrap();
        let n = 512 + rng.pick(512);
        let [q, t] = noisy(&mut rng, n);
        let Some(g) = Guide::make::<false>(model, &q, &t).unwrap() else { continue };
        assert!(g.steps.is_empty());
        let best = global_score(&q, &t, costs);
        assert!(g.price >= best);
        let r = Rate { k: [8, 6, 5, 4][trial % 4], short_cap: short(model) };
        let Some(mut rows) = envelope::<HEIGHT>(&g, model, &q, &t, r).unwrap() else { continue };
        checked += 1;
        holes += usize::from(g.flanks.iter().map(|f| f.len as usize).sum::<usize>() < n);
        assert_eq!(with_touch::<HEIGHT>(&q, &t, costs, &rows), (best, false), "trial {trial}");
        let dense = (trial / 4) % 2 == 0;
        let done = if (trial / 8) % 2 == 0 {
            refine::<32, true>(&g, model, &q, &t, &mut rows, dense)
        } else {
            refine::<16, false>(&g, model, &q, &t, &mut rows, dense)
        };
        if done.unwrap() {
            finer += 1;
            assert_eq!(with_touch::<HEIGHT>(&q, &t, costs, &rows), (best, false), "fine trial {trial}");
        }
    }
    println!("{checked} price guides, {holes} with unprescribed rows, {finer} refinements");
    assert!(holes > trials / 2 && finer > trials / 2);
}

// Permit all gap arrivals and exclude only the marked pairs. Test the
// stronger exclusion against the resulting balance at every vertex.
#[test]
fn a_missing_contact_can_delay_the_next_overflow() {
    let mut rng = Rng(8961);
    let (mut skipped, mut events) = (0, 0);
    for trial in 0..60 {
        let model = Model::new(&PRICES[trial % PRICES.len()].aligner()).unwrap();
        let q = rng.bases(28);
        let mut t = q.clone();
        let drift = rng.pick(5);
        t.splice(10..10, rng.bases(drift));
        for _ in 0..rng.pick(5) {
            let i = 1 + rng.pick(25);
            if !(14..=15).contains(&i) { t[i + drift] ^= 128; }
        }
        let mut g = Guide { paired: vec![u32::MAX; q.len()], ..Guide::default() };
        let first = trial % 2;
        g.flank::<false>(model, first).unwrap();
        g.pay(14 - first, 14 + drift - first, 40);
        g.flank::<false>(model, 2).unwrap();
        g.pay(12, 12, 40);
        g.flank::<false>(model, 0).unwrap();
        let marked = g.paired.clone();
        g.exclude_after_flanks(model, &q, &t);
        let (b, x) = Balance::units(model);
        let dense = carry::eligible(model).then_some(carry::RATE);
        for Balance { scale: k, cap } in [3, 4, 5, 6, 8].map(|k| Balance::diagonal(model, k)).into_iter().chain(dense) {
            let mut d = vec![vec![0; t.len() + 1]; q.len() + 1];
            let fee = |len| k * (model.gap(len) as i32 - b * len as i32);
            for i in 1..=q.len() {
                for j in 1..=t.len() {
                    let top = (1..=i).map(|r| d[i - r][j] - fee(r)).max().unwrap();
                    let left = (1..=j).map(|r| d[i][j - r] - fee(r)).max().unwrap();
                    let mut credit = top.max(left);
                    if marked[i - 1] != (j - 1) as u32 {
                        credit = credit.max(d[i - 1][j - 1] + if q[i - 1] == t[j - 1] { x } else { (1 - k) * x });
                        if g.paired[i - 1] == (j - 1) as u32 {
                            assert!(credit <= cap, "trial {trial} at ({i},{j}), k={k}");
                            skipped += 1;
                        }
                        events += usize::from(credit > cap);
                    }
                    d[i][j] = credit.clamp(0, cap);
                }
            }
        }
    }
    assert!(skipped > 1000 && events > 100);
}

#[test]
fn a_wrapped_local_word_position_still_needs_a_literal_match() {
    let mut words = price::Words::default();
    let mut pilot = Workspace::default();
    let mut rng = Rng(119);
    let q = rng.bases(128);
    let model = Model::new(&DUAL.aligner()).unwrap();
    // Use the same slots for a true hit, projection aliases, then a
    // shifted pair. The first and last target intervals cross a wrap.
    for trial in 0..3 {
        let origin = ((trial + 1) << 16) - 45;
        let mut t = q.clone();
        if trial == 1 { for c in &mut t { *c ^= 128; } }
        if trial == 2 { t.drain(28..31); }
        t[0] = 0;
        *t.last_mut().unwrap() = 1;
        let mut g = Guide { paired: vec![u32::MAX; q.len()], j: origin, ..Guide::default() };
        g.flank::<false>(model, 0).unwrap();
        let (_, paths) = crate::affine::tests::observe(|| {
            words.price(&mut g, &mut pilot, model, &q, &t).unwrap();
            g.flank::<false>(model, 0).unwrap();
        });
        assert_eq!((paths, g.i, g.j), (0, q.len(), origin + t.len()));
        assert!(g.price >= global_score(&q, &t, DUAL));
        let mut known = 0;
        for f in &g.flanks {
            let (i, j, n) = (f.i as usize, f.j as usize - origin, f.len as usize);
            assert_eq!(q[i..i + n], t[j..j + n]);
            known += n;
        }
        assert_eq!(known == 0, trial == 1);
    }
}

// One long stretch on another diagonal. It repeats with the length of the
// shift, except for just enough letters that two gaps beat the main diagonal
// by about `extra`. Then the bounds hold little credit apart from the events
// along the stretch. Rounding to a slab hides up to 128 rows, so a much
// shorter one would prove little.
fn balanced(rng: &mut Rng, model: Model, extra: usize) -> [Vec<u8>; 2] {
    let (len, d) = (2500 + rng.pick(1000), 150 + rng.pick(500));
    let (head, tail) = (rng.pick(300), rng.pick(300));
    let mut differs = vec![false; len];
    let mut left = (2 * model.gap(d) as usize + extra).div_ceil(model.mismatch());
    while left > 0 {
        let i = rng.pick(len);
        if !differs[i] { differs[i] = true; left -= 1; }
    }
    let mut stretch = rng.bases(d);
    for (i, &differs) in differs.iter().enumerate() {
        let x = stretch[i];
        stretch.push(if differs { b"ACTG"[(x >> 1 & 3) as usize ^ 1] } else { x });
    }
    let (head, tail) = (rng.bases(head), rng.bases(tail));
    let q = [&head[..], &stretch, &tail].concat();
    let t = [&head[..], &stretch[..d], &stretch[..len], &tail].concat();
    [q, t]
}

// The same inequality for short slabs and exact columns of the events. The
// usual rounding can hide a wall that is a few cells too tight.
fn sharp<const ROWS: usize>(g: &Guide, model: Model, q: &[u8], t: &[u8], rate: Rate) -> Vec<Walls> {
    let q = packed(q).unwrap();
    let indexes = rate.indexes(t).unwrap();
    bounds::<1, ROWS>(g, model, t.len(), Balance::diagonal(model, rate.k), |start, stop, marks| {
        for (&word, &paired) in q[start..stop].iter().zip(&g.paired[start..stop]) {
            for &j in indexes.iter().flat_map(|x| x.hits(word)) {
                if j != paired { marks[j as usize] = 1; }
            }
        }
        Some(0..marks.len())
    }).unwrap().unwrap()
}

// The walls of the envelope with every contact looked up in an index. Walls
// alone rarely show that the moving window reports a wrong position.
fn indexed<const ROWS: usize>(g: &Guide, model: Model, q: &[u8], t: &[u8], rate: Rate) -> Vec<Walls> {
    let (left, right) = model.band(q.len(), t.len(), g.price as i64);
    let q = packed(q).unwrap();
    let indexes = rate.indexes(t).unwrap();
    bounds::<BIN, ROWS>(g, model, t.len(), Balance::diagonal(model, rate.k), |start, stop, marks| {
        let (lo, hi) = (start.saturating_sub(left), (stop + right).min(t.len()));
        for (&word, &paired) in q[start..stop].iter().zip(&g.paired[start..stop]) {
            for &j in indexes.iter().flat_map(|x| x.hits(word)) {
                if (lo..hi).contains(&(j as usize)) { witness(marks, paired, j); }
            }
        }
        Some(lo / BIN..hi / BIN + 1)
    }).unwrap().unwrap()
}

// Shift stretches of the target by nearly as much as two gaps can pay
// for. A guide that stays on the diagonal overpays a little, and every
// optimum leaves it. None of their vertices may touch a wall.
#[test]
fn walls_leave_room_around_every_optimum_beside_the_guide() {
    let trials = setting("WALL_TRIALS", if cfg!(debug_assertions) { 10 } else { 40 });
    let mut rng = Rng(0x51f3 + setting("STRIP_SEED", 0) as u64);
    let (mut narrow, mut away) = (0, 0);
    for trial in 0..trials {
        let costs = PRICES[trial % PRICES.len()];
        let model = Model::new(&costs.aligner()).unwrap();
        let n = 600 + rng.pick(900);
        let mut q = rng.bases(n);
        let (mut t, mut i) = (Vec::with_capacity(n), 0);
        let long = trial / PRICES.len() % 4 == 3;
        if long { [q, t] = balanced(&mut rng, model, trial % 7); }
        while !long && i < n {
            let len = 8 + rng.pick(120);
            if rng.pick(3) == 0 && i + 2 * len < n {
                // Three in four letters differ on the diagonal.
                let spare = len * model.mismatch() * 3 / 4;
                let most = (1..len).take_while(|&d| 2 * model.gap(d) as usize <= spare).count();
                let d = most - most * rng.pick(4) / 8;
                let word = rng.bases(d);
                if rng.pick(2) == 0 {
                    t.extend(&word);
                    t.extend(&q[i..i + len]);
                } else {
                    t.extend(&q[i + d..i + d + len]);
                    t.extend(&word);
                }
                i += len + d;
            } else {
                let end = n.min(i + len);
                t.extend(&q[i..end]);
                i = end;
            }
        }
        let n = q.len();
        let rate = if long { 0 } else { rng.pick(5) };
        for x in &mut t { if rng.pick(100) < rate { *x = b"ACGT"[rng.pick(4)]; } }
        let best = global_score(&q, &t, costs);
        for k in [8, 6, 5, 4] {
            let g = straight(model, &q, &t);
            away += usize::from(g.price > best);
            let rate = Rate { k, short_cap: short(model) };
            let rows = sharp::<1>(&g, model, &q, &t, rate);
            assert_eq!(with_touch::<1>(&q, &t, costs, &rows), (best, false), "trial {trial} k={k}");
            // A slab may not be tighter than any of its rows.
            for (slab, rows) in sharp::<16>(&g, model, &q, &t, rate).iter().zip(rows[..n].chunks(16)) {
                assert!(rows.iter().all(|r| slab.lo <= r.lo && r.hi <= slab.hi), "trial {trial} k={k}");
            }
            if let Some(rows) = envelope::<16>(&g, model, &q, &t, rate).unwrap() {
                let ends = |rows: &[Walls]| rows.iter().map(|r| (r.lo, r.hi)).collect::<Vec<_>>();
                assert_eq!(ends(&rows), ends(&indexed::<16>(&g, model, &q, &t, rate)), "trial {trial} k={k}");
                assert_eq!(with_touch::<16>(&q, &t, costs, &rows), (best, false), "trial {trial} k={k}");
                let joined = merge(&rows, n).unwrap();
                assert_eq!(with_touch::<HEIGHT>(&q, &t, costs, &joined), (best, false), "trial {trial} k={k}");
                let (left, right) = drift::<16>(&rows, n);
                for i in 0..=n {
                    let above = rows[(i / 16).min(rows.len() - 2)].lo;
                    let below = rows[i.saturating_sub(1) / 16].hi;
                    assert!(i <= above + left && below <= i + right);
                }
            }
            let Some(mut rows) = envelope::<HEIGHT>(&g, model, &q, &t, rate).unwrap() else { continue };
            for fine in [false, true] {
                if fine {
                    let done = if trial % 2 == 0 {
                        refine::<32, true>(&g, model, &q, &t, &mut rows, k == 4)
                    } else {
                        refine::<16, false>(&g, model, &q, &t, &mut rows, k == 4)
                    };
                    if !done.unwrap() { continue; }
                }
                assert_eq!(with_touch::<HEIGHT>(&q, &t, costs, &rows), (best, false), "trial {trial} k={k} fine={fine}");
                narrow += usize::from(mean_width(&rows, n) < n as u64 / 2);
            }
        }
    }
    println!("{trials} pairs, {away} dear guides, {narrow} narrow strips");
    assert!(narrow > trials / 2 && away > trials);
}

#[test]
fn short_strips_match_full_tables() {
    let trials = setting("STRIP_TRIALS", 12);
    let mut rng = Rng(0x7a31 + setting("STRIP_SEED", 0) as u64);
    let mut ws = Workspace::default();
    let (mut solved, mut slabs, mut priced, mut different) = (0, 0, 0, 0);
    for trial in 0..trials {
        let costs = PRICES[trial % PRICES.len()];
        let mut a = costs.aligner();
        let model = Model::new(&a).unwrap();
        // Shorter pairs mostly get one band.
        let n = rng.pick(2 * MIN) + if trial % 2 == 0 { MIN } else { THIN };
        let [q, t] = noisy(&mut rng, n);
        let expected = global_score(&q, &t, costs);
        for (q, t) in [(&q, &t), (&t, &q)] {
            ws.begin_global();
            let score = ws.scan::<false>(model, q, t, usize::MAX).unwrap();
            assert!(!ws.guide.known());
            let price = ws.scan::<true>(model, q, t, usize::MAX).unwrap();
            // A cost guide has fewer contacts. Either scan may decline,
            // but each accepted price must agree with the full table.
            if let Some(score) = score {
                assert_eq!(score, expected as i64, "trial {trial}");
                priced += 1;
            }
            if score.is_some() != price.is_some() {
                if different == 0 { println!("trial {trial} {}x{} cost {score:?}, traced {price:?}, full {expected}", q.len(), t.len()); }
                different += 1;
            }
            if let Some(price) = price {
                assert_eq!(price, expected as i64, "trial {trial}");
                slabs += usize::from(!ws.band.active());
                check_recovery(&mut ws, model, q, t, costs, expected);
                solved += 1;
            }
            let path = a.align(q, t, Global).unwrap();
            assert_eq!(path.score, expected, "trial {trial}");
            replay(q, t, Global, costs, &path);
            assert_eq!(a.score(q, t, Global).unwrap(), expected);
            assert_eq!(a.locate(q, t, Global).unwrap().score, expected);
            assert_eq!(a.score_at_most(q, t, Global, expected - 1).unwrap(), None);
            assert_eq!(a.score_at_most(q, t, Global, expected).unwrap(), Some(expected));
            assert_eq!(a.align_at_most(q, t, Global, expected - 1).unwrap(), None);
            assert_eq!(a.align_at_most(q, t, Global, expected).unwrap(), Some(path));
        }
    }
    println!("{solved} traced, {priced} priced strips on {} rectangles, {slabs} in slabs, {different} different decisions", 2 * trials);
    assert!(priced > trials / 2 && solved > trials / 2 && slabs > trials / 4);
}

#[test]
fn a_narrowed_envelope_must_reach_the_last_corner() {
    let mut rng = Rng(51213);
    let q = rng.bases(1800);
    let mut t = q.clone();
    t.splice(900..900, rng.bases(200));
    let model = Model::new(&DUAL.aligner()).unwrap();
    let mut ws = Workspace::default();
    // A path with one gap attains the length bound, but the final
    // displacement alone is too wide to take the slim band.
    assert!(!Band::new(0, 200).slim());
    for (q, t) in [(&q, &t), (&t, &q)] {
        let band = ws.narrow::<true>(model, q, t).unwrap().unwrap();
        assert!(band.right + q.len() >= t.len() && band.left + t.len() >= q.len());
        assert_eq!(ws.slide::<false>(model, q, t, band).unwrap(), model.gap(200));
    }
}

// The full table is the reference for both the price and the choice of a
// path, on every pair that gets a band.
#[test]
fn a_band_keeps_the_path_of_a_whole_table() {
    let trials = setting("BAND_TRIALS", 25);
    let mut rng = Rng(0x2c95 + setting("STRIP_SEED", 0) as u64);
    let (mut ws, mut table) = (Workspace::default(), Workspace::default());
    let (mut bands, mut thin, mut known) = (0, 0, 0);
    for trial in 0..trials {
        let costs = PRICES[trial % PRICES.len()];
        let model = Model::new(&costs.aligner()).unwrap();
        let [mut q, mut t] = if trial % 7 == 6 {
            let [q, t] = balanced(&mut rng, model, trial % 5);
            let at = rng.pick(1500);
            [q[at..at + 1000].to_vec(), t[at..at + 1000].to_vec()]
        } else {
            let n = NARROW + rng.pick(700);
            noisy(&mut rng, n)
        };
        q.truncate(1024);
        t.truncate(1024);
        let expected = global_score(&q, &t, costs);
        for (q, t) in [(&q, &t), (&t, &q)] {
            let Some(band) = ws.narrow::<true>(model, q, t).unwrap() else { continue };
            let mut paths = [Vec::new(), Vec::new()];
            assert_eq!(ws.slide::<false>(model, q, t, band).unwrap(), expected as i64, "trial {trial}");
            for (narrow, runs) in [true, false].into_iter().zip(&mut paths) {
                let ws = if narrow { &mut ws } else { &mut table };
                ws.begin_global();
                let cost = if narrow {
                    ws.slide::<true>(model, q, t, band).unwrap() as usize
                } else {
                    super::super::super::corridor::DISABLED.set(true);
                    ws.compute::<true>(model, q, t, usize::MAX, usize::MAX).unwrap().unwrap()
                };
                assert_eq!((cost, ws.band.active()), (expected, narrow), "trial {trial}");
                ws.trace(model, Region::Global { prefix: 0, suffix: 0 }, q, t, expected, Some(runs)).unwrap();
            }
            super::super::super::corridor::DISABLED.set(false);
            assert_eq!(paths[0], paths[1], "trial {trial}");
            bands += 1;
            thin += usize::from(band.left + band.right < 128);
            let guide = Guide::make::<true>(model, q, t).unwrap().unwrap();
            let (left, right) = model.band(q.len(), t.len(), guide.price as i64);
            known += usize::from(Band::new(left, right).slim());
        }
    }
    println!("{bands} bands on {} rectangles, {thin} below 128 diagonals, {known} from a price", 2 * trials);
    assert!(bands > trials / 2 && thin > 0 && known > 0);
}

#[test]
fn paired_edges_need_no_opening_allowance() {
    let q: Vec<_> = (0..=250).collect();
    let model = Model::new(&DUAL.aligner()).unwrap();
    let g = straight(model, &q, &q);
    // No off-guide matching pair exists. Use the exact empty event
    // set. The 56 units of credit with scale eight allow at most
    // three columns beyond a slab before rounding to groups of four.
    let balance = Balance::diagonal(model, 8);
    let rows = bounds::<BIN, HEIGHT>(&g, model, q.len(), balance, |_, _, marks| Some(0..marks.len())).unwrap().unwrap();
    assert_eq!((rows[0].hi, rows[1].lo), (132, 123));
    // A column costs 12, and 4 more for a match of the guide that is left
    // out, so 56 pays for 3.5. Then only groups of four columns round.
    let single = bounds::<1, 1>(&g, model, q.len(), balance, |_, _, marks| Some(0..marks.len())).unwrap().unwrap();
    let walls: Vec<_> = single[100..105].iter().map(|r| (r.lo, r.hi)).collect();
    assert_eq!(walls, [(95, 108), (95, 108), (95, 108), (99, 108), (99, 112)]);
    assert_eq!(with_touch::<HEIGHT>(&q, &q, DUAL, &rows), (0, false));
}
