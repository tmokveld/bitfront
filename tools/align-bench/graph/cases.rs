//! Deterministic graphs, queries and read streams. A case is fully
//! described by its fields, so the same ID means the same bytes on
//! every revision and machine.

use bitfront::graph::{SINK, SOURCE};

pub struct Rng(u64);

impl Rng {
    // The shape and size enter the seed. Neighboring rows of the
    // schedule would otherwise share their first random bytes.
    pub fn new(seed: u64, salt: &str) -> Self {
        let mut h = 0xcbf2_9ce4_8422_2325 ^ seed.wrapping_mul(0x9e37_79b9_7f4a_7c15);
        for b in salt.bytes() { h = (h ^ u64::from(b)).wrapping_mul(0x100_0000_01b3); }
        Self(h | 1)
    }

    pub fn below(&mut self, n: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 20) as usize % n
    }

    fn within(&mut self, lo: usize, hi: usize) -> usize { lo + self.below(hi - lo + 1) }

    fn text(&mut self, n: usize, letters: usize) -> Vec<u8> {
        (0..n).map(|_| self.letter(letters)).collect()
    }

    fn letter(&mut self, letters: usize) -> u8 {
        let c = self.below(letters);
        if letters <= 4 { b"ACGT"[c] } else { c as u8 }
    }

    fn other(&mut self, old: u8, letters: usize) -> u8 {
        loop {
            let b = self.letter(letters.max(2));
            if b != old { return b; }
        }
    }

    fn shuffle<T>(&mut self, items: &mut [T]) {
        for i in (1..items.len()).rev() { items.swap(i, self.below(i + 1)); }
    }

    // Substitutions, insertions and deletions of up to three bytes.
    // The rate counts events per 10,000 bytes.
    fn mutate(&mut self, text: &[u8], rate: usize, indels: bool, letters: usize) -> Vec<u8> {
        let mut out = Vec::with_capacity(text.len() + 16);
        let mut skip = 0;
        for &b in text {
            if skip > 0 { skip -= 1; continue; }
            if self.below(10_000) >= rate { out.push(b); continue; }
            match if indels { self.below(4) } else { 0 } {
                0 | 1 => out.push(self.other(b, letters)),
                2 => {
                    out.push(b);
                    let n = self.within(1, 3);
                    out.extend(self.text(n, letters));
                }
                _ => skip = self.below(3),
            }
        }
        out
    }
}

/// The original description, with no use of a prepared graph.
pub struct Input {
    pub nodes: Vec<(usize, u8)>,
    pub edges: Vec<(usize, usize)>,
}

// A walk through the graph alternates shared text and choices. An empty
// arm is a shortcut. Arms can contain further choices.
enum Part {
    Text(Vec<u8>),
    Fork(Vec<Vec<Part>>),
}
use Part::{Fork, Text};

struct Builder {
    input: Input,
    truth: Vec<u8>,
    sparse: bool,
}

impl Builder {
    fn node(&mut self, byte: u8, tails: &[usize]) -> usize {
        let k = self.input.nodes.len() + 1;
        // Sparse IDs run against the topological order on every third node.
        let id = match k % 3 {
            _ if !self.sparse => k,
            0 => SINK - k,
            _ => 7 * k + 5,
        };
        self.input.nodes.push((id, byte));
        self.input.edges.extend(tails.iter().map(|&p| (p, id)));
        id
    }

    // Return every place where the next byte can attach. `live` marks
    // the walk that spells the hidden source of the query.
    fn emit(&mut self, parts: &[Part], mut tails: Vec<usize>, live: bool, rng: &mut Rng) -> Vec<usize> {
        for part in parts {
            match part {
                Text(text) => {
                    for &b in text { tails = vec![self.node(b, &tails)]; }
                    if live { self.truth.extend(text); }
                }
                Fork(arms) => {
                    let pick = rng.below(arms.len());
                    let mut ends = vec![];
                    for (i, arm) in arms.iter().enumerate() {
                        for v in self.emit(arm, tails.clone(), live && i == pick, rng) {
                            if !ends.contains(&v) { ends.push(v); }
                        }
                    }
                    tails = ends;
                }
            }
        }
        tails
    }
}

fn snp(rng: &mut Rng, letters: usize) -> Part {
    let a = rng.letter(letters);
    let b = rng.other(a, letters);
    Fork(vec![vec![Text(vec![a])], vec![Text(vec![b])]])
}

// Shared text of about `n` bytes with a choice every `gap` bytes.
fn sites(
    rng: &mut Rng, n: usize, gap: usize, letters: usize, mut choice: impl FnMut(&mut Rng, usize) -> Part,
) -> Vec<Part> {
    let mut parts = vec![];
    let mut left = n;
    let mut k = 0;
    while left > gap {
        parts.push(Text(rng.text(gap - 1, letters)));
        parts.push(choice(rng, k));
        left -= gap;
        k += 1;
    }
    parts.push(Text(rng.text(left.max(1), letters)));
    parts
}

fn parts(shape: &str, n: usize, letters: usize, rng: &mut Rng) -> Vec<Part> {
    let l = letters;
    match shape {
        "chain" | "dense" => vec![Text(rng.text(n, l))],
        "fork" => vec![Text(rng.text(n / 3, l)), snp(rng, l), Text(rng.text(n - n / 3 - 1, l))],
        "ladder" => sites(rng, n, 96, l, |r, _| snp(r, l)),
        "ports" => sites(rng, n, 150, l, |r, _| snp(r, l)),
        "skip" => sites(rng, n, 101, l, |r, _| Fork(vec![vec![Text(r.text(21, l))], vec![]])),
        "arms" => sites(rng, n, 160, l, |r, _| {
            let (a, b) = (r.within(1, 40), r.within(1, 10));
            Fork(vec![vec![Text(r.text(a, l))], vec![Text(r.text(b, l))]])
        }),
        "repeat" => {
            let mut all = sites(rng, n, 128, l, |r, _| snp(r, l));
            let mut i = 0;
            for part in &mut all {
                if let Text(text) = part {
                    for b in text { *b = b"ACAG"[i % 4]; i += 1; }
                }
            }
            all
        }
        // Several related sequences merged at every shared byte.
        "haplo" => {
            let mut all = vec![];
            let mut left = n;
            while left > 140 {
                let gap = rng.within(8, 132);
                all.push(Text(rng.text(gap, l)));
                all.push(match rng.below(10) {
                    0 => { let k = rng.within(1, 12); Fork(vec![vec![], vec![Text(rng.text(k, l))]]) }
                    1 => { let k = rng.within(1, 9); Fork(vec![vec![Text(rng.text(k, l))], vec![]]) }
                    2 => Fork((0..3).map(|i| vec![Text(vec![b"ACG"[i]])]).collect()),
                    _ => snp(rng, l),
                });
                left -= gap;
            }
            all.push(Text(rng.text(left, l)));
            all
        }
        "nested" => sites(rng, n, 230, l, |r, _| {
            let inner = snp(r, l);
            let tail = Fork(vec![vec![], vec![Text(r.text(6, l))]]);
            Fork(vec![
                vec![Text(r.text(20, l)), inner, Text(r.text(15, l))],
                vec![Text(r.text(8, l)), tail, Text(r.text(25, l))],
            ])
        }),
        // Copies of one motif with their own differences. Every fifth
        // copy can be skipped.
        "tandem" => {
            let len = rng.within(17, 37);
            let motif = rng.text(len, l);
            (0..n / motif.len()).map(|i| {
                let copy = rng.mutate(&motif, 300, false, l);
                if i % 5 == 2 { Fork(vec![vec![Text(copy)], vec![]]) } else { Text(copy) }
            }).collect()
        }
        "twin" => {
            let a = rng.text(n / 2, l);
            let b = rng.mutate(&a, 600, true, l);
            vec![Text(rng.text(n / 4, l)), Fork(vec![vec![Text(a)], vec![Text(b)]]), Text(rng.text(n / 4, l))]
        }
        "dups" => {
            let len = rng.within(120, 300);
            let unit = rng.text(len, l);
            let mut all = vec![];
            for i in 0..n.div_ceil(2 * unit.len()) {
                all.push(Text(rng.mutate(&unit, 200, true, l)));
                if i % 2 == 0 { all.push(snp(rng, l)); }
                all.push(Text(rng.text(unit.len(), l)));
            }
            all
        }
        "splice" => {
            let mut all = vec![];
            let mut left = n;
            let mut i = 0;
            while left > 200 {
                let len = rng.within(60, 200);
                let exon = Text(rng.text(len, l));
                all.push(if i % 2 == 1 { Fork(vec![vec![exon], vec![]]) } else { exon });
                left -= len;
                i += 1;
            }
            all.push(Text(rng.text(left, l)));
            all
        }
        "runs" => sites(rng, n, 120, l, |r, _| snp(r, l)).into_iter().map(|part| match part {
            Text(text) => {
                let mut out = vec![];
                while out.len() < text.len() {
                    let (b, k) = (rng.letter(l), rng.within(3, 30));
                    out.extend(std::iter::repeat_n(b, k));
                    let k = rng.within(10, 40);
                    out.extend(rng.text(k, l));
                }
                out.truncate(text.len());
                Text(out)
            }
            fork => fork,
        }).collect(),
        "stair" => sites(rng, n, 150, l, |r, _| {
            let k = r.within(2, 10);
            Fork((1..=3).map(|i| vec![Text(r.text(i * k, l))]).collect())
        }),
        "novel" => {
            let mut all = vec![];
            for _ in 0..4 {
                all.push(Text(rng.text(n / 4, l)));
                all.push(Fork(vec![vec![], vec![Text(rng.text(n / 8, l))]]));
            }
            all.push(Text(rng.text(16, l)));
            all
        }
        _ => panic!("unknown graph shape {shape}"),
    }
}

/// A graph and the spelling of one hidden complete walk.
pub fn graph(shape: &str, n: usize, seed: u64) -> (Input, Vec<u8>) {
    // A suffix sets the alphabet, as in chain:256.
    let (name, letters) = shape.split_once(':').map_or((shape, 4), |(s, l)| (s, l.parse().unwrap()));
    let rng = &mut Rng::new(seed, &format!("{shape}/{n}"));
    let all = parts(name, n, letters, rng);
    let input = Input { nodes: vec![], edges: vec![] };
    let mut b = Builder { input, truth: vec![], sparse: seed % 2 == 1 };
    let ends = b.emit(&all, vec![SOURCE], true, rng);
    b.input.edges.extend(ends.iter().map(|&v| (v, SINK)));
    let Builder { mut input, truth, .. } = b;
    let ids: Vec<_> = input.nodes.iter().map(|x| x.0).collect();
    match name {
        "dense" => for i in 0..ids.len() {
            for d in 2..=9 { if i + d < ids.len() { input.edges.push((ids[i], ids[i + d])); } }
        },
        // Whole-query alignments may also enter and leave inside.
        "ports" => for i in (5..ids.len().saturating_sub(3)).step_by(127) {
            input.edges.extend([(SOURCE, ids[i]), (ids[i + 1], SINK)]);
        },
        _ => {}
    }
    input.edges.sort_unstable();
    input.edges.dedup();
    rng.shuffle(&mut input.nodes);
    rng.shuffle(&mut input.edges);
    (input, truth)
}

/// Turn the hidden walk into a query. `edits` names one error process
/// and its size, joined by `+` for several in a row.
pub fn query(mut q: Vec<u8>, edits: &str, seed: u64) -> Vec<u8> {
    let rng = &mut Rng::new(seed, edits);
    for edit in edits.split('+') {
        let at = edit.find(|c: char| c.is_ascii_digit()).unwrap_or(edit.len());
        let (kind, k) = (&edit[..at], edit[at..].parse::<usize>().unwrap_or(0));
        let n = q.len();
        let mut hit = |q: &mut [u8], lo: usize, hi: usize| {
            for _ in 0..k {
                let i = rng.within(lo, hi - 1);
                q[i] = rng.other(q[i], 4);
            }
        };
        match kind {
            "exact" => {}
            "sub" => q = rng.mutate(&q, k, false, 4),
            "mix" => q = rng.mutate(&q, k, true, 4),
            // A clean first half and a noisy second half, or the reverse.
            "rise" => { let b = rng.mutate(&q[n / 2..], k, true, 4); q.truncate(n / 2); q.extend(b); }
            "fall" => { let mut a = rng.mutate(&q[..n / 2], k, true, 4); a.extend(&q[n / 2..]); q = a; }
            "one" => q[2 * n / 3] = rng.other(q[2 * n / 3], 4),
            "early" => hit(&mut q, 0, n / 10),
            "late" => hit(&mut q, 2 * n / 3, n),
            "burst" => { let i = n / 3 + k; hit(&mut q, i, (i + 5 * k).min(n)); }
            "ins" => { let i = rng.within(n / 4, 3 * n / 4); let s = rng.text(k, 4); q.splice(i..i, s); }
            "del" => { let i = rng.within(n / 4, 3 * n / 4 - k); q.drain(i..i + k); }
            "tail" => { let i = n - n * k / 100; let s = rng.text(n - i, 4); q[i..].copy_from_slice(&s); }
            "head" => { let i = n * k / 100; let s = rng.text(i, 4); q[..i].copy_from_slice(&s); }
            // Change the length of runs, as a sequencing error does.
            "runs" => {
                let mut out = vec![];
                for run in q.chunk_by(|a, b| a == b) {
                    let mut len = run.len();
                    if len >= 3 && rng.below(100) < k { len = if rng.below(2) == 0 { len + 1 } else { len - 1 }; }
                    out.extend(std::iter::repeat_n(run[0], len));
                }
                q = out;
            }
            "apart" => q.fill(b'#'),
            "island" => {
                // Keep exactly k central bytes of the hidden spelling.
                let start = (n - k) / 2;
                q[..start].fill(b'#');
                q[start + k..].fill(b'#');
            }
            "left" => { q.rotate_right(k); q[..k].fill(b'#'); }
            "right" => { q.rotate_left(k); q[n - k..].fill(b'#'); }
            "cross" => {
                // The two gap slopes win on different runs.
                q.splice(2 * n / 3..2 * n / 3, [b'#'; 19]);
                q.insert(n / 3, b'#');
            }
            "cut" => q.truncate((n * k / 100).max(1)),
            "over" => { let extra = n * k / 100; let s = rng.text(extra, 4); q.extend(s); }
            // Keep exactly k bytes. Pins a dispatch boundary.
            "len" => q.truncate(k),
            // Append random bytes up to exactly k.
            "pad" => { let s = rng.text(k.saturating_sub(n), 4); q.extend(s); }
            // Drop k percent from the front and from the back.
            "inner" => { let c = n * k / 100; q.drain(..c); q.truncate(n - 2 * c); }
            "front" => { let c = n * k / 100; q.truncate(n - c); }
            _ => panic!("unknown edit {edit}"),
        }
    }
    q
}

/// An ordered stream. `copies` reads follow the seed read.
pub fn reads(shape: &str, n: usize, edits: &str, copies: usize, seed: u64) -> Vec<Vec<u8>> {
    let rng = &mut Rng::new(seed, &format!("stream/{shape}/{n}"));
    let base = rng.text(n, 4);
    let twin = rng.mutate(&base, 150, true, 4);
    let mut all = vec![base.clone()];
    for i in 1..=copies {
        let source = match shape {
            "same" => base.clone(),
            "pair" => if i % 2 == 0 { base.clone() } else { twin.clone() },
            // Reads of different lengths, some short and one unrelated.
            "odd" => match i % 5 {
                0 => rng.text(n / 2, 4),
                1 => base[..n - n / 7].to_vec(),
                2 => base[n / 6..].to_vec(),
                3 => [&base[..n / 2], &twin[..n / 5], &base[n / 2..]].concat(),
                _ => twin.clone(),
            },
            // Every read brings its own long insertion, so the graph grows.
            "grow" => {
                let (at, len) = (rng.within(n / 5, 4 * n / 5), rng.within(20, 60));
                let extra = rng.text(len, 4);
                [&base[..at], &extra, &base[at..]].concat()
            }
            _ => panic!("unknown stream shape {shape}"),
        };
        all.push(query(source, edits, seed * 1000 + i as u64));
    }
    all
}
