use super::{
    model::{DUAL, SINGLE, Scheme},
    native::{APPROX, EXACT, EXT, Params, REV, RIGHT},
};
use crate::workload::{Case, HELD_OUT, Mode, SplitMix64};
use std::{
    collections::BTreeMap,
    fs::File,
    io::{self, BufRead, BufReader},
    path::Path,
};

pub(super) struct Capture {
    pub id: usize,
    pub cfg: Params,
    pub fields: [i32; 8],
    pub cigar: String,
}

pub(super) struct Pair {
    pub query: Vec<u8>,
    pub target: Vec<u8>,
    pub encoded: Vec<u8>,
    pub scheme: Scheme,
    pub capture: Option<Capture>,
}

const NT4: [u8; 256] = {
    let mut nt = [4; 256];
    nt[b'A' as usize] = 0;
    nt[b'C' as usize] = 1;
    nt[b'G' as usize] = 2;
    nt[b'T' as usize] = 3;
    nt
};

impl Pair {
    pub fn new(query: Vec<u8>, target: Vec<u8>, scheme: Scheme) -> Self {
        assert!(!query.is_empty() && !target.is_empty() && query.len() + target.len() <= 1_000_000);
        assert!(query.iter().chain(&target).all(|v| b"ACGTN".contains(v)));
        let mut encoded = Vec::with_capacity(query.len() + target.len());
        Self::encode(&query, &target, &mut encoded);
        Self { query, target, encoded, scheme, capture: None }
    }
    pub fn encode(q: &[u8], t: &[u8], out: &mut Vec<u8>) {
        out.clear();
        for seq in [q, t] {
            out.extend(seq.iter().map(|&b| NT4[b as usize]));
        }
    }
    pub fn total(&self) -> usize {
        self.encoded.len()
    }
    pub fn cells(&self) -> usize {
        self.query.len() * self.target.len()
    }
    pub fn ambiguous(&self) -> bool {
        self.encoded.contains(&4)
    }
}

pub(super) struct Group {
    pub label: String,
    pub kind: String,
    pub bin: String,
    pub length: usize,
    pub rate: u32,
    pub seed: usize,
    pub events: usize,
    pub inputs: Vec<Pair>,
}

impl Group {
    pub fn real(&self) -> bool {
        self.label != "synth"
    }
    pub fn scheme(&self) -> Scheme {
        self.inputs[0].scheme
    }
    pub fn local(&self) -> bool {
        self.kind.starts_with("ll_")
    }
    pub fn global(&self) -> bool {
        self.inputs[0].capture.as_ref().is_none_or(|c| c.cfg.flags & EXT == 0)
    }
    pub fn id(&self, path: bool) -> String {
        let model = if self.scheme().dual() { "dual" } else { "affine" };
        let op = if path { "path" } else { "score" };
        format!(
            "{},{},{},{},{},{},{},{},{}",
            self.label, self.kind, self.bin, self.length, self.rate, self.seed, self.events, model, op
        )
    }
}

pub(super) fn synthetic(n: usize, mut emit: impl FnMut(Group) -> io::Result<()>) -> io::Result<()> {
    for seed in [0, HELD_OUT[0]] {
        for rate in [0, 10, 50, 100, 200, 500, 1000, 1500, 2000, 3000] {
            let (q, t) = Case::seeded(Mode::Global, n, rate, 0, None).pair(seed);
            let events = ((n * rate as usize + 5000) / 10000).max(usize::from(rate > 0));
            for s in [SINGLE, DUAL] {
                emit(Group {
                    label: "synth".into(),
                    kind: "mixed".into(),
                    bin: "grid".into(),
                    length: n,
                    rate,
                    seed,
                    events,
                    inputs: vec![Pair::new(q.clone(), t.clone(), s)],
                })?;
            }
        }
        if !matches!(n, 64 | 256 | 1000 | 2000) {
            continue;
        }
        let mut rng = SplitMix64::held_out(if seed == 0 { 1 } else { 2 });
        let dna = b"ACGT";
        let source = rng.sequence(n, dna);
        let mut stress = |kind: &str, q: Vec<u8>, t: Vec<u8>, events| {
            emit(Group {
                label: "synth".into(),
                kind: kind.into(),
                bin: "stress".into(),
                length: n,
                rate: ((events * 10000 + n / 2) / n) as u32,
                seed,
                events,
                inputs: vec![Pair::new(q, t, DUAL)],
            })
        };
        let k = n.div_ceil(10);
        for kind in ["substitution", "cluster", "homopolymer", "repeat"] {
            let t = match kind {
                "homopolymer" => vec![b'A'; n],
                "repeat" => rng.sequence(9, dna).into_iter().cycle().take(n).collect(),
                _ => source.clone(),
            };
            let mut q = t.clone();
            for j in 0..k {
                let i = if kind == "cluster" { n / 2 + j } else { j * n / k };
                q[i] = if q[i] == b'A' { b'C' } else { b'A' };
            }
            stress(kind, q, t, k)?;
        }
        for (kind, gap) in [("short-indel", 3), ("long-indel", n / 4)] {
            let mut q = source.clone();
            q.drain(n / 2..n / 2 + gap);
            stress(kind, q, source.clone(), gap)?;
        }
        // Matching flanks, equal total lengths but a large internal excursion.
        let gap = n / 5;
        let mut q = source.clone();
        q.drain(n / 4..n / 4 + gap);
        q.splice(3 * n / 4 - gap..3 * n / 4 - gap, rng.sequence(gap, dna));
        stress("structural", q, source.clone(), 2 * gap)?;
        stress("unrelated", rng.sequence(n, dna), source, n)?;
    }
    Ok(())
}

pub(super) fn read_calls(file: &Path, label: &str) -> io::Result<Vec<Group>> {
    let mut groups = BTreeMap::new();
    let mut lines = BufReader::new(File::open(file)?).lines();
    let header = lines.next().unwrap()?;
    assert_eq!(header.split('\t').collect::<Vec<_>>(), "id kind qlen tlen a b q e q2 e2 amb w zdrop bonus flag score dropped max max_q max_t mqe mqe_t reach cigar query target".split_whitespace().collect::<Vec<_>>());
    for line in lines {
        let line = line?;
        let f: Vec<_> = line.split('\t').collect();
        let int = |i: usize| f[i].parse::<i32>().unwrap();
        let s = Scheme(std::array::from_fn(|i| int(i + 4)));
        assert!(
            matches!(
                s.0,
                [2, 4, 4, 2, 24, 1, 1]
                    | [1, 4, 6, 2, 26, 1, 1]
                    | [2, 8, 12, 2, 24, 1, 1]
                    | [2, 4, 4, 2, 4, 2, 1]
                    | [1, 4, 6, 2, 6, 2, 1]
                    | [2, 8, 12, 2, 12, 2, 1]
            ),
            "unsupported captured scheme {s:?}"
        );
        let mut p = Pair::new(f[24].as_bytes().to_vec(), f[25].as_bytes().to_vec(), s);
        assert_eq!((int(2), int(3)), (p.query.len() as i32, p.target.len() as i32));
        let cfg = Params { w: int(11), z: int(12), bonus: int(13), flags: int(14) };
        let local = f[1].starts_with("ll_");
        assert!(
            (cfg.w == -1 && local || (0..=1_000_000).contains(&cfg.w) && !local)
                && cfg.flags & !(APPROX | EXT | RIGHT | REV) == 0
        );
        let fields = std::array::from_fn(|i| int(i + 15));
        let size = p.query.len().max(p.target.len());
        let bin = match size {
            0..=128 => "1-128",
            129..=256 => "129-256",
            257..=512 => "257-512",
            _ => "513+",
        };
        let budget = if p.ambiguous() {
            "N"
        } else if !local && cfg.flags & EXT == 0 && (fields[1] != 0 || s.cost(p.total(), fields[0]) > 4500) {
            "high-cost"
        } else {
            "standard"
        };
        let bin = format!("{bin}:{budget}");
        p.capture = Some(Capture { id: f[0].parse().unwrap(), cfg, fields, cigar: f[23].into() });
        let kind = f[1];
        let group = groups.entry((kind.to_owned(), bin.clone(), s.0)).or_insert_with(|| Group {
            label: label.into(),
            kind: kind.into(),
            bin,
            length: 0,
            rate: 0,
            seed: 0,
            events: 0,
            inputs: vec![],
        });
        group.inputs.push(p);
    }
    Ok(groups.into_values().collect())
}

pub(super) fn mapper(w: i32) -> Params {
    Params { w, z: 400, flags: APPROX, ..EXACT }
}
