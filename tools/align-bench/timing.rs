//! Built by timing.py, which links a base revision and the working tree as
//! crates `a` and `b`, in either order.

use std::{hint::black_box, time::{Duration, Instant}};

type Seq = Vec<u8>;
type Pair = (Seq, Seq);
const ROUNDS: usize = 9;
const MINIMUM: Duration = Duration::from_millis(3);
const OPS: [&str; 11] = [
    "levenshtein score", "levenshtein path", "prefix path", "infix score", "affine score", "affine path",
    "two-piece path", "local score", "local path", "local two-piece score", "two-piece score",
];
// Global operations with affine or two-piece gaps.
const GAPS: [usize; 4] = [4, 10, 5, 6];

struct Rng(u64);

impl Rng {
    fn below(&mut self, n: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as usize % n
    }

    fn sequence(&mut self, n: usize, letters: &[u8]) -> Seq {
        (0..n).map(|_| letters[self.below(letters.len())]).collect()
    }

    // Each base is hit with probability rate/10,000. Half are substitutions.
    fn edited(&mut self, s: &[u8], rate: usize, longest: usize, letters: &[u8]) -> Seq {
        let mut out = vec![];
        let mut skip = 0;
        for &b in s {
            if skip > 0 { skip -= 1; continue; }
            if self.below(10_000) >= rate { out.push(b); continue; }
            match self.below(4) {
                0 | 1 => {
                    let other: Seq = letters.iter().copied().filter(|&c| c != b).collect();
                    out.push(if other.is_empty() { b } else { other[self.below(other.len())] });
                }
                2 => { let n = 1 + self.below(longest); out.push(b); out.extend(self.sequence(n, letters)); }
                _ => skip = self.below(longest),
            }
        }
        out
    }
}

// Score, plus the alignment itself for the path operations.
macro_rules! engine {
    ($name:ident, $lib:ident) => {
        fn $name(op: usize, costs: [usize; 4]) -> Box<dyn FnMut(&[u8], &[u8]) -> (usize, Option<String>)> {
            use $lib::{CigarFormat::Extended, affine::{self, Gap, Mode::Global}, local};
            let [reward, mismatch, open, extend] = costs;
            let (short, long) = (Gap { open, extend: extend + 1 }, Gap { open: open + 20, extend });
            macro_rules! text { ($hit:expr) => {{ let a = $hit.unwrap(); (a.score, Some(a.cigar(Extended).to_string())) }} }
            match op {
                0 => Box::new(|q, t| ($lib::distance(q, t).unwrap(), None)),
                1 => Box::new(|q, t| text!($lib::align(q, t))),
                2 => Box::new(|q, t| text!($lib::prefix_align(q, t))),
                3 => Box::new(|q, t| ($lib::infix_distance(q, t).unwrap(), None)),
                4 => { let mut a = affine::Aligner::new(mismatch, open, extend).unwrap(); Box::new(move |q, t| (a.score(q, t, Global).unwrap(), None)) }
                5 => { let mut a = affine::Aligner::new(mismatch, open, extend).unwrap(); Box::new(move |q, t| text!(a.align(q, t, Global))) }
                6 => { let mut a = affine::Aligner::two_piece(mismatch, short, long).unwrap(); Box::new(move |q, t| text!(a.align(q, t, Global))) }
                7 => { let mut a = local::Aligner::new(reward, mismatch, open, extend).unwrap(); Box::new(move |q, t| (a.score(q, t).unwrap(), None)) }
                8 => { let mut a = local::Aligner::new(reward, mismatch, open, extend).unwrap(); Box::new(move |q, t| text!(a.align(q, t))) }
                9 => { let mut a = local::Aligner::two_piece(reward, mismatch, short, long).unwrap(); Box::new(move |q, t| (a.score(q, t).unwrap(), None)) }
                _ => { let mut a = affine::Aligner::two_piece(mismatch, short, long).unwrap(); Box::new(move |q, t| (a.score(q, t, Global).unwrap(), None)) }
            }
        }
    };
}

engine!(a, a_lib);
engine!(b, b_lib);

fn panel(pairs: usize) -> Vec<(usize, String, Vec<Pair>)> {
    let mut cases = vec![];
    let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
    for n in [150, 1000, 5000] {
        for rate in [100, 500, 1000, 2000, 3000, 6000] {
            let inputs: Vec<Pair> = (0..pairs).map(|_| {
                let t = rng.sequence(n, b"ACGT");
                (rng.edited(&t, rate, 1, b"ACGT"), t)
            }).collect();
            for op in 0..OPS.len() {
                let mut inputs = inputs.clone();
                if op == 2 || op == 3 {
                    for (_, t) in &mut inputs { t.extend(rng.sequence(3 * n, b"ACGT")); }
                }
                cases.push((op, format!("{n} bp {}%", rate / 100), inputs));
            }
        }
    }
    // One local hit anywhere in a longer, unrelated target.
    for (n, m, hit) in [(250, 2000, 100), (1000, 8000, 300), (1000, 8000, 0)] {
        let inputs: Vec<Pair> = (0..pairs).map(|_| {
            let (mut q, mut t) = (rng.sequence(n, b"ACGT"), rng.sequence(m, b"ACGT"));
            let (i, j) = (rng.below(n - hit + 1), rng.below(m - hit + 1));
            t[j..j + hit].copy_from_slice(&q[i..i + hit]);
            q.truncate(n);
            (q, t)
        }).collect();
        for op in [7, 8] { cases.push((op, format!("{n}x{m} hit {hit}"), inputs.clone())); }
    }
    cases
}

// One pair each, since a single call can take a second. Both sides are long
// enough for the affine corridor, which should win on some rows, cost little
// on others and lose where half of a sequence is missing.
fn long() -> Vec<(usize, String, Vec<Pair>)> {
    let mut rng = Rng(0x6a09_e667_f3bc_c909);
    let mut shapes = vec![];
    for (n, rate) in [(20_000, 1200), (40_000, 1200), (55_000, 1200), (70_000, 200), (70_000, 1200), (200_000, 800)] {
        let t = rng.sequence(n, b"ACGT");
        shapes.push((format!("{} kb {}%", n / 1000, rate / 100), (rng.edited(&t, rate, 4, b"ACGT"), t)));
    }
    let t = rng.sequence(90_000, b"ACGT");
    let q = rng.edited(&t[..60_000], 600, 4, b"ACGT");
    shapes.push(("60 kb, other ends missing".into(), (q, t[30_000..].to_vec())));
    let q = rng.edited(&[&t[30_000..60_000], &t[..30_000]].concat(), 600, 4, b"ACGT");
    shapes.push(("60 kb, halves swapped".into(), (q, t[..60_000].to_vec())));
    shapes.push(("40 kb unrelated".into(), (rng.sequence(40_000, b"ACGT"), rng.sequence(40_000, b"ACGT"))));
    let mut cases = vec![];
    for (label, pair) in shapes {
        for op in GAPS {
            // These paths took earlier releases many seconds.
            if (pair.1.len() > 100_000 || label.contains("swapped")) && OPS[op].ends_with("path") { continue; }
            cases.push((op, format!("long {label}"), vec![pair.clone()]));
        }
    }
    cases
}

fn time(only: &str, pairs: usize, base: &str) {
    println!("operation\tinput\tbase_ns\thead_ns\tslower_rounds");
    let cases = if only.contains("long") { long() } else { panel(pairs) };
    for (op, label, inputs) in cases {
        if !format!("{} {label}", OPS[op]).contains(only) { continue; }
        let mut engines = [a(op, [2, 4, 6, 2]), b(op, [2, 4, 6, 2])];
        if base == "b" { engines.swap(0, 1); }
        for (q, t) in &inputs {
            let [x, y] = engines.each_mut().map(|run| run(q, t).0);
            assert_eq!(x, y, "scores differ: {} {label}", OPS[op]);
        }
        let mut sweep = |i: usize, count: usize| {
            let start = Instant::now();
            for _ in 0..count {
                for (q, t) in &inputs { black_box(engines[i](black_box(q), black_box(t))); }
            }
            start.elapsed()
        };
        let mut count = 1;
        while sweep(0, count) < MINIMUM { count *= 2; }
        let mut rows = [[0.; ROUNDS]; 2];
        for round in 0..ROUNDS {
            for i in [round % 2, 1 - round % 2] {
                rows[i][round] = sweep(i, count).as_nanos() as f64 / (count * inputs.len()) as f64;
            }
        }
        let slower = (0..ROUNDS).filter(|&i| rows[1][i] > rows[0][i]).count();
        let [old, new] = rows.map(|mut row| { row.sort_by(f64::total_cmp); row[ROUNDS / 2] });
        println!("{}\t{label}\t{old:.1}\t{new:.1}\t{slower}", OPS[op]);
    }
}

// Random lengths, alphabets, penalties and block edits. Equal scores are
// required. Another equally good alignment is only counted.
fn check(seconds: u64, seed: u64) {
    let end = Instant::now() + Duration::from_secs(seconds);
    let mut rng = Rng(0xdead_beef_cafe ^ (seed << 20) | 1);
    let (mut spent, mut calls, mut ties) = ([Duration::ZERO; OPS.len()], [0; OPS.len()], [0; OPS.len()]);
    let mut lengthy = 0;
    while Instant::now() < end {
        // Give each operation equal time, or the slowest would crowd out the rest.
        let op = (0..OPS.len()).min_by_key(|&op| spent[op]).unwrap();
        let start = Instant::now();
        let size = [40, 300, 1500, 1500, 6000][rng.below(5)];
        let letters: Seq = { let n = 1 + rng.below(8); let first = [0, 60, 248][rng.below(3)]; (0..n).map(|i| first + i as u8).collect() };
        // Now and then both sides are long enough for the affine corridor.
        // Little is added around them, or one call could take many seconds.
        let long = GAPS.contains(&op) && rng.below(150) == 0;
        let spread = [6000, 36_000][rng.below(2)];
        let len = if long { 18_000 + rng.below(spread) } else { 1 + rng.below(size) };
        let around = if long { len / 8 } else { len };
        let q = rng.sequence(len, &letters);
        let (i, n) = (rng.below(len), 1 + rng.below(len));
        let mut t = { let n = if rng.below(2) == 0 { 0 } else { rng.below(around) }; rng.sequence(n, &letters) };
        let (rate, longest) = (rng.below(if long { 2000 } else { 5000 }), [1, 4, 90][rng.below(3)]);
        let block = if rng.below(2) == 0 { &q[..] } else { &q[i..(i + n).min(len)] };
        t.extend(rng.edited(block, rate, longest, &letters));
        // Unrelated sequence around the hit on both sides.
        let extra = if rng.below(2) == 0 { 0 } else { rng.below(2 * around) };
        t.extend(rng.sequence(extra, &letters));
        if t.is_empty() { t.push(letters[0]); }
        // The grid declines very high prices, so they would only be slow here.
        let most = if !long && rng.below(8) == 0 { 60 } else { 5 };
        let extend = 1 + rng.below(most);
        let most = if rng.below(6) == 0 { 90 } else { 6 };
        let reward = 1 + rng.below(most);
        let mismatch = if long { 2 * extend } else { 1 } + rng.below(2 * extend);
        let costs = [reward, mismatch, rng.below(12), extend];
        // One long local path with a large reward can take seconds.
        if op == 8 && q.len() * t.len() > 1_000_000 { continue; }
        let (mut one, mut two) = (a(op, costs), b(op, costs));
        for (q, t) in [(&q, &t), (&t, &q)] {
            let (want, got) = (one(q, t), two(q, t));
            assert_eq!(want.0, got.0, "{} {costs:?}\n{q:?}\n{t:?}", OPS[op]);
            ties[op] += usize::from(want.1 != got.1);
            calls[op] += 1;
            lengthy += usize::from(q.len().min(t.len()) >= 16_384);
        }
        spent[op] += start.elapsed();
    }
    println!("{} random calls score the same, {lengthy} of them on long pairs", calls.iter().sum::<usize>());
    for op in 0..OPS.len() {
        print!("  {}: {} calls", OPS[op], calls[op]);
        if ties[op] > 0 { print!(", {} with another equally good alignment", ties[op]); }
        println!();
    }
}

fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    match args.iter().map(String::as_str).collect::<Vec<_>>()[..] {
        ["time", pairs, only, base] => time(only, pairs.parse().unwrap(), base),
        ["check", seconds, seed] => check(seconds.parse().unwrap(), seed.parse().unwrap()),
        _ => panic!("run timing.py instead"),
    }
}
