use super::{Chain, LEAST, Outcome, Rest, TILE};
use crate::Run;
use crate::affine::grid::{Model, Region, Workspace, direct, grow, PAD};
use crate::affine::{Mode, Summary, tests::oracle::{Costs, global_score, replay}};

fn lead(model: Model, q: &[u8], t: &[u8]) -> Vec<usize> {
    super::guide(&Chain::new(model, q, t, 3).unwrap(), q.len(), t.len()).unwrap()
}

// Everything here has a mismatch of at least two extensions.
const TARIFFS: &[Costs<'_>] = &[
    Costs { mismatch: 4, gaps: &[(6, 2)] },
    Costs { mismatch: 6, gaps: &[(4, 3), (24, 2)] },
    Costs { mismatch: 2, gaps: &[(0, 1)] },
    Costs { mismatch: 9, gaps: &[(24, 2), (0, 5)] },
    Costs { mismatch: 7, gaps: &[(11, 3)] },
];

struct Random(u64);

impl Random {
    fn below(&mut self, n: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 33) as usize % n
    }

    fn word(&mut self, n: usize, letters: &[u8]) -> Vec<u8> { (0..n).map(|_| letters[self.below(letters.len())]).collect() }

    // About one error in every `every` bytes.
    fn noisy(&mut self, x: &[u8], every: usize) -> Vec<u8> {
        let mut out = Vec::new();
        for &b in x {
            match self.below(3 * every) {
                0 => out.push(b"ACGT"[self.below(4)]),
                1 => {
                    let n = 1 + self.below(3);
                    out.extend(self.word(n, b"ACGT"));
                    out.push(b);
                }
                2 => {}
                _ => out.push(b),
            }
        }
        out
    }

    // Repeats, long gaps, moved or missing parts and unrelated ends all
    // make a piece fit somewhere far from the guide, or nowhere.
    fn pair(&mut self, kind: usize, n: usize) -> (Vec<u8>, Vec<u8>) {
        let letters: &[u8] = [&b"ACGT"[..], b"AC", b"ACGTN\0\xff"][[0, 0, 0, 0, 1, 2][self.below(6)]];
        let every = [5, 7, 10, 20, 60][self.below(5)];
        let mut a = self.word(n, letters);
        let place = self.below(n / 2);
        let len = 60 + self.below(n / 3);
        match kind {
            1 => {
                let copy = a[place..(place + len).min(n)].to_vec();
                let copy = self.noisy(&copy, 30);
                let at = self.below(n);
                a.splice(at..at, copy);
            }
            2 => {
                let unit = 2 + self.below(60);
                let unit = self.word(unit, letters);
                a.splice(place..place, unit.iter().cycle().take(len).copied());
            }
            _ => {}
        }
        let mut b = self.noisy(&a, every);
        let len = len.min(b.len() / 3);
        match kind {
            3 => { b.drain(place..place + len); }
            4 => { let x = self.word(len, letters); b.splice(place..place, x); }
            5 => {
                let cut: Vec<u8> = b.drain(place..place + len).collect();
                let at = self.below(b.len());
                b.splice(at..at, cut);
            }
            6 => {
                let x = self.word(len, letters);
                b.splice(..len, x);
                let x = self.word(len, letters);
                b.extend(x);
            }
            7 => { b.drain(..len); }
            8 => b.truncate(b.len() - len),
            _ => {}
        }
        if self.below(2) == 0 { (a, b) } else { (b, a) }
    }
}

const KINDS: usize = 9;

// Five states per vertex: any, then inside a query or a target gap of either
// piece. A state includes the opening price once it is entered.
type Line = Vec<[i64; 5]>;
const FAR: i64 = 1 << 40;

fn pieces(model: Model) -> [(i64, i64); 2] {
    [model.first, model.second].map(|p| (i64::from(p.start - p.extend), i64::from(p.extend)))
}

// What a script pays up to every vertex of a row, from the row above.
fn before(prev: Option<(&Line, u8)>, t: &[u8], model: Model) -> Line {
    let g = pieces(model);
    let mut row = vec![[FAR; 5]; t.len() + 1];
    for j in 0..row.len() {
        let mut v = [FAR; 5];
        if let Some((up, a)) = prev {
            if j > 0 { v[0] = up[j - 1][0] + if a == t[j - 1] { 0 } else { i64::from(model.mismatch) }; }
            for p in 0..2 { v[1 + p] = up[j][1 + p] + g[p].1; }
        } else if j == 0 {
            v[0] = 0;
        }
        if j > 0 { for p in 0..2 { v[3 + p] = row[j - 1][3 + p] + g[p].1; } }
        v[0] = *v.iter().min().unwrap();
        for p in 0..2 {
            v[1 + p] = v[1 + p].min(v[0] + g[p].0);
            v[3 + p] = v[3 + p].min(v[0] + g[p].0);
        }
        row[j] = v;
    }
    row
}

// What it still has to pay from there, from the row below.
fn after(next: Option<(&Line, u8)>, t: &[u8], model: Model) -> Line {
    let g = pieces(model);
    let mut row = vec![[FAR; 5]; t.len() + 1];
    for j in (0..row.len()).rev() {
        let mut v = [FAR; 5];
        if let Some((down, a)) = next {
            if j < t.len() { v[0] = down[j + 1][0] + if a == t[j] { 0 } else { i64::from(model.mismatch) }; }
            for p in 0..2 { v[1 + p] = down[j][1 + p] + g[p].1; }
        } else if j == t.len() {
            v[0] = 0;
        }
        if j < t.len() { for p in 0..2 { v[3 + p] = row[j + 1][3 + p] + g[p].1; } }
        for p in 0..2 { v[0] = v[0].min(v[1 + p] + g[p].0).min(v[3 + p] + g[p].0); }
        for z in 1..5 { v[z] = v[z].min(v[0]); }
        row[j] = v;
    }
    row
}

// The walls trust these bounds at every vertex and in every gap state, for any
// script within the ceiling. A slightly high bound rarely changes an answer,
// so compare each one with the price that is really left.
#[test]
fn no_bound_exceeds_the_rest_of_an_affordable_script() {
    let mut r = Random(0x6a09_e667_f3bc_c909);
    let (mut useful, mut joined) = ([0; 2], 0);
    for round in 0..if cfg!(debug_assertions) { 3 } else { 12 * KINDS } {
        let model = Model::new(&TARIFFS[round / 3 % TARIFFS.len()].aligner()).unwrap();
        // On few pieces nothing hides a single floor that is too high.
        let n = 400 + r.below(700);
        let (q, t) = r.pair(round % KINDS, n);
        let (n, m) = (q.len(), t.len());
        let mut left = vec![after(None, &t, model)];
        for &b in q.iter().rev() { let row = after(Some((left.last().unwrap(), b)), &t, model); left.push(row); }
        left.reverse();
        let best = left[0][0][0];

        let mut guide = lead(model, &q, &t);
        assert_eq!((guide[0], guide[guide.len() - 1], guide.len()), (0, m, n.div_ceil(TILE) + 1));
        assert!(guide.is_sorted());
        // Any guide is safe, only a good one is useful. A small shift leaves
        // the true place partly inside the window.
        let inner = 1..guide.len() - 1;
        match round % 4 {
            1 | 2 => {
                let (right, by) = (r.below(2) == 0, r.below(1200));
                for x in &mut guide[inner] { *x = if right { (*x + by).min(m) } else { x.saturating_sub(by) }; }
            }
            3 => {
                for x in &mut guide[inner] { *x = r.below(m + 1); }
                guide.sort_unstable();
            }
            _ => {}
        }
        let upper = best + r.below(1 + best as usize / 4) as i64;
        for places in [false, true] {
            let rest = Rest::new(model, &q, &t, &guide, model.band(n, m, upper), upper, Some(places)).unwrap();
            assert!(rest.total() <= best);
            joined += usize::from(rest.joined() > 1);
            if round % 4 == 0 { useful[usize::from(places)] += 100 * rest.total() / best; }
            let mut paid = before(None, &t, model);
            for i in 0..=n {
                if i > 0 { paid = before(Some((&paid, q[i - 1])), &t, model); }
                // A side wall looks up the row where its tile ends.
                let k = i.div_ceil(TILE);
                let back = (k * TILE).min(n) - i;
                for j in 0..=m {
                    let bound = rest.at(k, j + back);
                    for (paid, left) in paid[j].iter().zip(&left[i][j]) {
                        assert!(paid + left > upper || bound <= *left, "{round} {places} {i} {j}: {bound} > {left}");
                    }
                }
            }
        }
    }
    // A bound of zero would be safe too. Expect a good share of the price.
    if cfg!(not(debug_assertions)) {
        assert!(useful.iter().all(|&share| share > 40 * 3 * KINDS as i64), "{useful:?}");
        assert!(joined > KINDS, "{joined}");
    }
}

// The same for missing words, on top of the drift. They count below a slab
// while the target is in excess, and beside a column while the query is.
// Return how many states had a use for them.
fn missing_words(model: Model, q: &[u8], t: &[u8], more: usize, height: usize) -> usize {
    let (n, m, e) = (q.len(), t.len(), model.extend() as i64);
    let mut left = vec![after(None, t, model)];
    for &b in q.iter().rev() { let row = after(Some((left.last().unwrap(), b)), t, model); left.push(row); }
    left.reverse();
    let upper = left[0][0][0] + more as i64;
    let (down, across) = crate::affine::grid::missing::suffixes(model, q, t, height, model.band(n, m, upper)).unwrap();
    let mut paid = before(None, t, model);
    let mut useful = 0;
    for i in 0..=n {
        if i > 0 { paid = before(Some((&paid, q[i - 1])), t, model); }
        for j in 0..=m {
            let d = (m - j) as i64 - (n - i) as i64;
            // Only a gap that is already open spares its opening.
            for (z, (paid, left)) in paid[j].iter().zip(&left[i][j]).enumerate() {
                let open = if d > 0 { z > 2 } else { z == 1 || z == 2 };
                assert!(open || paid + left > upper || model.gap(d.unsigned_abs() as usize) <= *left, "{i} {j} {z}");
            }
            let mut bound = 0;
            if d >= 0 && i % height == 0 { bound = down.get(i / height).copied().unwrap_or(0); }
            if d <= 0 && j % TILE == 0 { bound = bound.max(across.get(j / TILE).copied().unwrap_or(0)); }
            if bound == 0 { continue; }
            for (paid, left) in paid[j].iter().zip(&left[i][j]) {
                if paid + left > upper { continue; }
                assert!(bound + e * d.abs() <= *left, "{i} {j}: {bound} for words and {d} letters, {left} is left");
                useful += 1;
            }
        }
    }
    useful
}

#[test]
fn missing_words_and_the_drift_never_exceed_the_rest() {
    let mut r = Random(0xbb67_ae85_84ca_a73b);
    let mut useful = 0;
    for round in 0..if cfg!(debug_assertions) { 3 } else { 12 * KINDS } {
        let model = Model::new(&TARIFFS[round / 3 % TARIFFS.len()].aligner()).unwrap();
        if model.disruption() == 0 { continue; }
        let n = 400 + r.below(700);
        let (q, t) = r.pair(round % KINDS, n);
        let more = r.below(n / 4);
        useful += missing_words(model, &q, &t, more, TILE >> (round % 3));
    }
    assert!(useful > if cfg!(debug_assertions) { 0 } else { 10_000 }, "{useful}");
    // A gap that ends one byte past a row or column breaks a word there for
    // one more extension, less than the charge. Another gap makes up for it.
    let model = Model::new(&Costs { mismatch: 4, gaps: &[(4, 1)] }.aligner()).unwrap();
    let t = r.word(700, b"ACGT");
    let mut q = t.clone();
    q.remove(500);
    let gap = r.word(20, b"NRYK");
    q.splice(TILE - 19..TILE - 19, gap);
    for (q, t) in [(&q, &t), (&t, &q)] { missing_words(model, q, t, 0, TILE); }
}

// Two placements that touch a window but do not fit into it, each on five
// pieces of random text. The guide is wrong by a chosen distance.
#[test]
fn a_window_only_prices_what_it_can_hold() {
    let mut r = Random(0x510e_527f_ade6_82d1);
    let model = Model::new(&TARIFFS[0].aligner()).unwrap();
    let q = r.word(2560, b"ACGT");
    let rest = |t: &[u8], guide: &[usize], upper, places| {
        let band = model.band(q.len(), t.len(), upper);
        Rest::new(model, &q, t, guide, band, upper, Some(places)).unwrap().total()
    };
    // Every piece matches 800 columns before the guide. It ends within the
    // reach of the window, but starts outside.
    let guide: Vec<_> = (0..=10).map(|k| if k < 2 { k * TILE } else { (k * TILE + 800).min(2560) }).collect();
    for places in [false, true] { assert_eq!(rest(&q, &guide, 40, places), 0); }

    // The second piece spans a gap of 100 bytes. It starts just before the
    // guide's last column and ends just past the window.
    let x = r.word(100, b"ACGT");
    let t = [&q[..768], &x, &q[768..]].concat();
    let best = model.gap(100);
    let mut guide: Vec<_> = (0..=10).map(|k| k * TILE + if k > 3 { 100 } else { 0 }).collect();
    guide[3..5].copy_from_slice(&[527, 542]);
    for places in [false, true] {
        let bound = rest(&t, &guide, best, places);
        assert!(bound <= best, "{bound} > {best}");
    }
}

// A table never outgrows the target, however much longer the query is.
#[test]
fn cells_join_until_the_table_fits() {
    let mut r = Random(0x5be0_cd19_137e_2179);
    let model = Model::new(&TARIFFS[0].aligner()).unwrap();
    let (q, t) = (r.word(40_000, b"ACGT"), r.word(300, b"ACGT"));
    let guide = lead(model, &q, &t);
    let upper = model.gap(q.len()) + model.gap(t.len());
    let rest = Rest::new(model, &q, &t, &guide, model.band(q.len(), t.len(), upper), upper, Some(true)).unwrap();
    assert!(rest.joined() > 1 && rest.total() <= upper);
}

#[test]
fn a_guide_survives_any_length_and_no_match() {
    let mut r = Random(0x9b05_688c_2b3e_6c1f);
    let model = Model::new(&TARIFFS[0].aligner()).unwrap();
    let q = r.word(34_000, b"ACGT");
    let mut t = q[..15_000].to_vec();
    t.extend(r.word(3000, b"ACGT"));
    for n in (24_000..34_000).step_by(if cfg!(debug_assertions) { 2500 } else { 500 }) {
        let at = lead(model, &q[..n], &t);
        assert_eq!((at.len(), at[at.len() - 1]), (n.div_ceil(TILE) + 1, t.len()));
        assert!(at.is_sorted());
    }
}

type Script = (Summary, Vec<Run>);

fn trace(ws: &mut Workspace, model: Model, q: &[u8], t: &[u8], price: i64) -> Script {
    let mut runs = Vec::new();
    let region = Region::Global { prefix: 0, suffix: 0 };
    let summary = ws.trace(model, region, q, t, price as usize, Some(&mut runs)).unwrap();
    (summary, runs)
}

// The same grid with walls that nothing can reach.
fn full(ws: &mut Workspace, model: Model, q: &[u8], t: &[u8]) -> (i64, Script) {
    ws.load(t).unwrap();
    grow(&mut ws.edges, TILE + t.len() + PAD).unwrap();
    ws.rows.active = false;
    let price = ws.banded::<true>(model, q, t, i64::from(i32::MAX)).unwrap();
    (price, trace(ws, model, q, t, price))
}

fn exact(outcome: Outcome) -> i64 {
    let Outcome::Exact(price) = outcome else { panic!("the corridor gave up") };
    price
}

#[test]
fn saved_slabs_stay_regular_when_room_runs_out() {
    use super::{Edge, Rows};
    let mut rows = Rows { room: Some(24), ..Rows::default() };
    rows.begin((100, 100));
    // Four edges per row. Half the room holds three checkpoints.
    for slab in 0..=64 {
        let edge = Edge { delta: slab as i8, ..Edge::default() };
        rows.record(slab, slab, slab as i64, [edge; 2], &[edge; 4]).unwrap();
        let every = match slab { 0..=23 => 8, 24..=47 => 16, _ => 32 };
        assert_eq!(rows.every, every);
        assert_eq!(rows.rows.len(), 1 + slab / every);
        for (i, row) in rows.rows.iter().enumerate() {
            assert_eq!((row.slab, row.front.lo, row.offset), (i * every, i * every, 4 * i));
            assert!(rows.edges[row.offset..][..4].iter().all(|e| e.delta == row.slab as i8));
        }
    }
}

#[test]
fn leaving_the_right_edge_requires_a_new_query_gap() {
    let model = Model::new(&Costs { mismatch: 2, gaps: &[(3, 1)] }.aligner()).unwrap();
    let bytes = [0; 2 * TILE];
    let mut ws = Workspace::default();
    ws.load(&bytes).unwrap();
    ws.height = TILE / 4;
    let ahead = TILE - ws.height;
    // The corner has paid g(ahead). A step right closes any query
    // gap, so getting back requires another opening. Earlier rows
    // cost even more. Only the second ceiling admits that corner.
    for extra in [0, 3] {
        let upper = model.gap(ahead) + ahead as i64 + extra;
        ws.rows.begin(model.band(bytes.len(), bytes.len(), upper));
        ws.sweep(model, &bytes, bytes.len(), 0, super::Front::default(), (bytes.len(), bytes.len()),
                 upper, &Rest::default(), super::Save::Until(1)).unwrap();
        assert_eq!(ws.rows.rows[0].front.hi, if extra == 0 { TILE } else { 2 * TILE });
    }
}

#[test]
fn corridors_keep_the_price_the_script_and_the_cutoff() {
    let mut r = Random(0xbb67_ae85_84ca_a73b);
    let (mut wide, mut thin) = (Workspace::default(), Workspace::default());
    let (mut split, mut capped) = (0, 0);
    for round in 0..if cfg!(debug_assertions) { 2 } else { 6 * KINDS } {
        let costs = TARIFFS[round / 3 % TARIFFS.len()];
        let a = costs.aligner();
        let model = Model::new(&a).unwrap();
        let n = 1700 + r.below(if cfg!(debug_assertions) { 500 } else { 6000 });
        let (q, t) = r.pair(round % KINDS, n);
        if direct(q.len(), t.len()) { continue; }
        let (best, path) = full(&mut wide, model, &q, &t);
        if round % 5 == 0 { assert_eq!(best as usize * a.unit, global_score(&q, &t, costs)); }
        let mut runs = path.1.clone();
        runs.reverse();
        let score = best as usize * a.unit;
        let whole = crate::affine::Alignment { query: 0..q.len(), target: 0..t.len(), score, runs };
        assert_eq!(replay(&q, &t, Mode::Global, costs, &whole), Summary { score, ..path.0.clone() });

        // Without floors and with too many tiles for memory.
        thin.rows.room = Some(500 + r.below(20_000));
        thin.load(&t).unwrap();
        assert_eq!(thin.settle::<true>(model, &q, t.len(), best + r.below(60) as i64, &Rest::default()), Ok(best));
        assert_eq!(trace(&mut thin, model, &q, &t, best), path, "{round}");
        assert_eq!(thin.compute::<true>(model, &q, &t, usize::MAX, usize::MAX), Ok(Some(best as usize)));
        capped += usize::from(thin.rows.active);
        let reused = thin.guide.known();
        let found = trace(&mut thin, model, &q, &t, best);
        if reused {
            // A strip can keep its guide, another path at the same price.
            let mut runs = found.1;
            runs.reverse();
            let path = crate::affine::Alignment { runs, ..whole };
            assert_eq!(replay(&q, &t, Mode::Global, costs, &path), Summary { score, ..found.0 });
        } else {
            assert_eq!(found, path, "{round}");
        }
        thin.begin_global();
        thin.rows.room = None;

        for places in [false, true].map(Some) {
            for limit in [i64::MAX, best, best + r.below(60) as i64] {
                assert_eq!(exact(thin.certify::<false>(model, &q, &t, &lead(model, &q, &t), limit, usize::MAX, places).unwrap()), best);
                // Too little memory for all rows, or for a whole block.
                thin.rows.room = (r.below(3) > 0).then(|| 200 + r.below(30_000));
                assert_eq!(exact(thin.certify::<true>(model, &q, &t, &lead(model, &q, &t), limit, usize::MAX, places).unwrap()), best);
                split += usize::from(thin.rows.every > 8);
                assert_eq!(trace(&mut thin, model, &q, &t, best), path, "{round} {places:?} {limit}");
                thin.rows.room = None;
            }
            // Below the optimum any answer must stay above the limit.
            for limit in [best - 1, best - 1 - r.below(1 + best as usize / 3) as i64] {
                let price = exact(thin.certify::<false>(model, &q, &t, &lead(model, &q, &t), limit, usize::MAX, places).unwrap());
                assert!(price > limit, "{round} {places:?} {limit} {price}");
            }
        }
    }
    assert!(cfg!(debug_assertions) || capped > 0 && split > 0);
}

#[test]
fn a_tail_gap_and_a_free_opening_leave_exact_ties() {
    let mut r = Random(0x1f83_d9ab_fb41_bd6b);
    let (mut wide, mut thin) = (Workspace::default(), Workspace::default());
    let q = r.word(6000, b"ACGT");
    // One extension below the optimum, the sweep stops in front of a long
    // gap at the end. The price at that column is no answer.
    let t = [&q[..], &r.word(900, b"ACGT")].concat();
    for costs in TARIFFS {
        let model = Model::new(&costs.aligner()).unwrap();
        let best = model.gap(900);
        for limit in [best - 1, best - model.extend() as i64] {
            let price = exact(thin.certify::<false>(model, &q, &t, &lead(model, &q, &t), limit, usize::MAX, Some(false)).unwrap());
            assert!(price > limit, "{price} {limit}");
        }
    }
    // Without an opening price the length bound is exact. At the saved row
    // 2048 the optimum lies in the first of two tiles, at column 2148.
    let (x, y) = (r.word(100, b"ACGT"), r.word(300, b"ACGT"));
    let t = [&q[..500], &x, &q[500..3000], &y, &q[3000..]].concat();
    let model = Model::new(&TARIFFS[2].aligner()).unwrap();
    let (best, path) = full(&mut wide, model, &q, &t);
    assert_eq!(best, 400);
    for places in [false, true] {
        assert_eq!(exact(thin.certify::<true>(model, &q, &t, &lead(model, &q, &t), best, usize::MAX, Some(places)).unwrap()), best);
        assert_eq!(trace(&mut thin, model, &q, &t, best), path);
    }
}

#[test]
fn a_long_noisy_pair_moves_and_leaves_no_state_behind() {
    if !super::super::SIMD { return; }
    let mut r = Random(0x3c6e_f372_fe94_f82b);
    let q = r.word(LEAST + 700, b"ACGT");
    let mut t = r.noisy(&q, 5);
    let x = r.word(1500, b"ACGT");
    t.splice(9000..9000, x);
    let costs = TARIFFS[1];
    let mut a = costs.aligner();
    let model = Model::new(&a).unwrap();

    let mut ws = Workspace::default();
    let best = exact(ws.moving::<false>(model, &q, &t, usize::MAX).unwrap());
    assert!(ws.edges.len() < t.len());
    if cfg!(not(debug_assertions)) {
        assert_eq!(best, full(&mut ws, model, &q, &t).0);
        assert_eq!(a.score(&q, &t, Mode::Global), Ok(best as usize));
        assert_eq!(a.score_at_most(&q, &t, Mode::Global, best as usize - 1), Ok(None));
        assert_eq!(a.score_at_most(&q, &t, Mode::Global, best as usize), Ok(Some(best as usize)));
    }
    let path = a.align(&q, &t, Mode::Global).unwrap();
    assert_eq!(path.score, best as usize);
    replay(&q, &t, Mode::Global, costs, &path);
    assert!(a.workspace.grid.rows.active);

    if cfg!(not(debug_assertions)) {
        assert_eq!(a.align_at_most(&q, &t, Mode::Global, path.score).unwrap().as_ref(), Some(&path));
    }

    // Free ends and ordinary grids share the buffers. A miss leaves saved
    // rows that no trace has used.
    let (u, w) = (&q[..1500], &t[..1400]);
    let free = Mode::EndsFree { query_prefix: 30, query_suffix: 30, target_prefix: 30, target_suffix: 30 };
    for mode in [free, Mode::Global] {
        let ws = &mut a.workspace.grid;
        assert_eq!(ws.compute::<true>(model, &q, &t, path.score - 1, usize::MAX), Ok(None));
        assert!(ws.rows.active);
        assert_eq!(a.align(u, w, mode), costs.aligner().align(u, w, mode));
        assert!(!a.workspace.grid.rows.active);
        // One round is enough without optimization.
        if cfg!(debug_assertions) { return; }
    }

    // Decline a cheap mismatch, unrelated bytes and a short side.
    let cheap = Model::new(&Costs { mismatch: 3, gaps: &[(6, 2)] }.aligner()).unwrap();
    assert!(matches!(ws.moving::<false>(cheap, &q, &t, usize::MAX), Ok(Outcome::Skipped)));
    assert!(matches!(ws.moving::<false>(model, &q[..LEAST - 1], &t, usize::MAX), Ok(Outcome::Skipped)));
    let other = r.word(LEAST, b"ACGT");
    assert!(matches!(ws.moving::<false>(model, &q, &other, usize::MAX), Ok(Outcome::Skipped)));
    // In a tandem repeat every piece fits everywhere.
    let unit = r.word(37, b"ACGT");
    let tandem: Vec<u8> = unit.iter().cycle().take(LEAST + 500).copied().collect();
    let (u, w) = (r.noisy(&tandem, 60), r.noisy(&tandem, 40));
    assert!(matches!(ws.moving::<false>(model, &u, &w, usize::MAX), Ok(Outcome::Skipped)));
    // With other ends missing, or halves swapped, the walls would stay wide.
    let whole = r.word(3 * LEAST / 2, b"ACGT");
    let (first, last) = (r.noisy(&whole[..LEAST], 40), &whole[LEAST / 2..]);
    assert!(matches!(ws.moving::<false>(model, &first, last, usize::MAX), Ok(Outcome::Skipped | Outcome::Ceiling(_))));
    let swapped = [&whole[LEAST / 2..], &whole[..LEAST / 2]].concat();
    assert!(matches!(ws.moving::<false>(model, &whole, &swapped, usize::MAX), Ok(Outcome::Skipped | Outcome::Ceiling(_))));
    assert_eq!(super::detour(&[0, 356, 612, 900], 700, 900), 0);
    assert_eq!(super::detour(&[0, 100, 812, 900], 700, 900), 156);
    assert_eq!(super::detour(&[0, 100, 768, 500], 700, 500), 256);
    // A nearly equal pair needs no floors.
    let near = r.noisy(&q, 200);
    let Outcome::Ceiling(price) = ws.moving::<false>(model, &q, &near, usize::MAX).unwrap() else { panic!() };
    assert!(price >= costs.aligner().score(&q, &near, Mode::Global).unwrap() as i64);
}
