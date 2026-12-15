//! Shared inputs for the timing and heap processes. Held-out pairs change
//! both seeds and workload dimensions, not just the order of the sweeps.

use super::Template;
use crate::{Mode, workload::{Case, HELD_OUT, SplitMix64}};

#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind {
    Seeded, DnaEnds, ShortGap, LongGap, MixedGaps, Unrelated, Repeat, SharedEnds, Tight, Loose, Miss,
}
use Kind::*;

#[derive(Clone, Copy)]
pub(super) struct Workload {
    pub panel: &'static str,
    pub template: Template,
    kind: Kind,
    seed_offset: usize,
}

const RATES: &[u32] = &[
    0, 10, 20, 30, 50, 75, 100, 150, 200, 300, 400, 500, 750, 1000, 1500, 2000, 2500, 3000, 6000, 10000,
];
const LENGTHS: &[usize] = &[32, 64, 128, 256, 512, 1000, 2048, 4096, 10000];
const CLIPS: &[usize] = &[0, 8, 16, 32, 64, 128, 256];
const EXTRA: &[(Kind, Template)] = &[
    (Seeded, (1000, 100, 32, 32)), (DnaEnds, (1000, 100, 32, 32)),
    (DnaEnds, (1000, 50, 8, 128)), (DnaEnds, (128, 78, 0, 4032)),
    (DnaEnds, (288, 0, 30, 0)), (DnaEnds, (768, 0, 0, 112)),
    (ShortGap, (1000, 0, 0, 0)), (LongGap, (1000, 0, 0, 0)), (MixedGaps, (1000, 0, 0, 0)),
    (Unrelated, (1000, 0, 0, 0)), (Repeat, (1000, 500, 0, 0)), (SharedEnds, (1000, 0, 0, 0)),
    (Tight, (1000, 500, 0, 0)), (Loose, (1000, 500, 0, 0)), (Miss, (1000, 500, 0, 0)),
];
const HELD: &[(Kind, Template)] = &[
    (Seeded, (1531, 70, 0, 0)), (Seeded, (911, 1340, 0, 0)),
    (DnaEnds, (1511, 40, 95, 13)), (DnaEnds, (193, 104, 3000, 0)),
    (ShortGap, (577, 120, 0, 0)), (LongGap, (877, 90, 0, 0)), (MixedGaps, (1237, 80, 0, 0)),
    (Unrelated, (659, 0, 0, 0)), (Repeat, (787, 275, 0, 0)), (SharedEnds, (1207, 0, 0, 0)),
    (Tight, (839, 775, 0, 0)), (Loose, (839, 775, 0, 0)), (Miss, (839, 775, 0, 0)),
];

// A second hold-out for offset hits, with a separate stream of pairs.
// Vary the ratio, which input is longer, and how much similarity survives.
const OFFSET: &[(Kind, Template)] = &[
    (DnaEnds, (157, 180, 0, 2160)), (DnaEnds, (246, 350, 1370, 0)),
    (DnaEnds, (381, 80, 0, 2110)), (DnaEnds, (553, 1100, 908, 36)),
    (DnaEnds, (187, 8250, 2000, 0)), (DnaEnds, (315, 10000, 7, 1209)),
];

pub(super) fn select(names: &str) -> Option<Vec<Workload>> {
    let names = if names == "all" { "rate,length,clip,extra,held,offset,validation,short" } else { names };
    let mut cases = Vec::new();
    let mut panels = names.split(',');
    while let Some(name) = panels.next() {
        if panels.clone().any(|next| next == name) { return None; }
        let mut add = |panel, rows: &[(Kind, Template)]| {
            for &(kind, template) in rows {
                let mut work = Workload { panel, template, kind, seed_offset: 0 };
                if name == "validation" {
                    work.template.0 = template.0 * 9 / 8;
                    work.seed_offset = 10_000;
                }
                cases.push(work);
            }
        };
        match name {
            "rate" => cases.extend(RATES.iter().map(|&r| Workload::seeded("rate", (1000, r, 0, 0)))),
            "length" => cases.extend(LENGTHS.iter().map(|&n| Workload::seeded("length", (n, 500, 0, 0)))),
            "clip" => cases.extend(CLIPS.iter().map(|&c| Workload::seeded("clip", (1000, 0, c, c)))),
            "extra" => add("extra", EXTRA),
            "held" => add("held", HELD),
            "offset" => add("offset", OFFSET),
            "validation" => {
                add("held", HELD);
                add("offset", OFFSET);
            }
            "short" => {
                for n in [32, 48, 64, 80, 96, 128, 160, 192, 256] {
                    for rate in [100, 500, 1000, 2500, 10000] {
                        cases.push(Workload::seeded("short", (n, rate, 0, 0)));
                    }
                }
            }
            _ => return None,
        }
    }
    Some(cases)
}

#[test]
fn panels_have_unique_csv_keys() {
    assert!(select("rate,short,rate").is_none());
    let mut keys = std::collections::BTreeSet::new();
    for work in select("all").unwrap() {
        assert!(keys.insert((work.panel, work.template, work.label())));
    }
}

impl Workload {
    pub fn seeded(panel: &'static str, template: Template) -> Self {
        Self { panel, template, kind: Seeded, seed_offset: 0 }
    }

    pub fn label(self) -> &'static str {
        match self.kind {
            Seeded => "seeded", DnaEnds => "dna-ends", ShortGap => "short-gap", LongGap => "long-gap",
            MixedGaps => "mixed-gaps", Unrelated => "unrelated", Repeat => "repeat", SharedEnds => "shared-ends",
            Tight => "tight", Loose => "loose", Miss => "miss",
        }
    }

    pub fn bounded(self) -> bool { matches!(self.kind, Tight | Loose | Miss) }

    pub fn minimum(self, score: usize) -> Option<usize> {
        match self.kind {
            Tight => Some(score), Loose => Some(score / 2), Miss => Some(score + 1), _ => None,
        }
    }

    // Incompatible X/Y padding cannot contribute a match. The identical
    // core attains the upper bound of one match per template byte.
    pub fn exact_core(self) -> bool { self.kind == Seeded && self.template.1 == 0 }

    pub fn pair(self, i: usize) -> (Vec<u8>, Vec<u8>) {
        let (n, rate, qp, tp) = self.template;
        let seed = self.seed_offset + match self.panel {
            "held" => HELD_OUT[i],
            "offset" => 71 + i,
            "short" => 32_768 + i,
            _ => i,
        };
        let mut rng = SplitMix64(0x45cb_19ca_38e6_7cb1 ^ seed as u64);
        let dna = b"ACGT";
        if self.kind == Repeat {
            let motif = rng.sequence(8, dna);
            let t: Vec<_> = motif.into_iter().cycle().take(n).collect();
            let q = rng.edited(&t, (n * rate as usize + 5000) / 10000, false);
            return (q, t);
        }
        let (mut q, mut t) = Case::seeded(Mode::Global, n, rate, 0, None).pair(seed);
        match self.kind {
            Seeded | DnaEnds => {
                let mut pad = |s: &mut Vec<u8>, clip, byte| {
                    if clip == 0 { return; }
                    let end = s.len() + clip;
                    s.resize(end + clip, byte);
                    s.copy_within(..end - clip, clip);
                    if self.kind == DnaEnds {
                        s[..clip].fill_with(|| dna[rng.below(4)]);
                        s[end..].fill_with(|| dna[rng.below(4)]);
                    } else {
                        s[..clip].fill(byte);
                    }
                };
                pad(&mut q, qp, b'X');
                pad(&mut t, tp, b'Y');
            }
            ShortGap | LongGap | MixedGaps => {
                if self.kind != LongGap { q.splice(q.len() / 3..q.len() / 3, [b'X'; 3]); }
                if self.kind != ShortGap { t.splice(2 * n / 3..2 * n / 3, [b'Y'; 96]); }
            }
            Unrelated | SharedEnds => {
                let keep = if self.kind == SharedEnds { n / 16 } else { 0 };
                q[keep..n - keep].fill_with(|| dna[rng.below(4)]);
            }
            Tight | Loose | Miss => {}
            Repeat => unreachable!(),
        }
        (q, t)
    }
}
