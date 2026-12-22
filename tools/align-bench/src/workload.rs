#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mode {
    Global,
    Prefix,
    Suffix,
    Infix,
}

const DNA: &[u8; 4] = b"ACGT";
// Planted edits per 10,000 bases for the matched 1 kb timing plots.
pub(super) const RATES: &[u32] = &[
    0, 10, 20, 30, 50, 75, 100, 150, 200, 300, 400, 500, 750, 1000, 1500, 2000, 2500, 3000, 6000, 10000,
];
// Enough pairs per rate that one lucky band doesn't decide a point.
pub(super) const RATE_PAIRS: usize = 48;
const GLOBAL_RATES: &[(usize, &[u32])] = &[
    (64, &[0, 100, 500, 2_000]),
    (256, &[0, 100, 500, 2_000]),
    (1_000, &[0, 100, 500, 2_000]),
    (10_000, &[0, 10, 100, 500, 1_000]),
    (100_000, &[0, 10, 100]),
    (1_000_000, &[0, 1]),
];
const BOUNDED_LENGTH: usize = 256;
const BOUNDED_RATE_BP: u32 = 1_250;
const BOUNDED_EDITS: usize = edit_count(BOUNDED_LENGTH, BOUNDED_RATE_BP);
pub(crate) const HELD_OUT: [usize; 4] = [0x28ba, 0x7319, 0xab71, 0xed09];
const CONTROL_LENGTH: usize = 10_000;
const SPARSE_EDITS: usize = 8;

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Scenario {
    Seeded(Option<usize>),
    MixedBelow,
    MixedAt,
    SparseLoose,
    NoisyEnds,
    PlacementEnds,
    PlacementProbe,
    PlacementEven,
    PlacementMiddle,
    Head16,
    Head17,
    Ends32,
    Ends33,
    RandomEnds,
    RandomHead,
    InfixEarly,
    InfixLate,
    InfixRepeat,
    InfixUnbounded,
    InfixVacuous,
    InfixMixedBelow,
    InfixMixedAt,
}

impl Scenario {
    pub(crate) fn name(self) -> Option<&'static str> {
        match self {
            Self::Seeded(_) => None,
            Self::MixedBelow => Some("mixed-below"),
            Self::MixedAt => Some("mixed-at"),
            Self::SparseLoose => Some("sparse-loose"),
            Self::NoisyEnds => Some("noisy-ends"),
            Self::PlacementEnds => Some("placement-ends"),
            Self::PlacementProbe => Some("placement-probe"),
            Self::PlacementEven => Some("placement-even"),
            Self::PlacementMiddle => Some("placement-middle"),
            Self::Head16 => Some("head-16"),
            Self::Head17 => Some("head-17"),
            Self::Ends32 => Some("ends-32-gap1"),
            Self::Ends33 => Some("ends-33-gap1"),
            Self::RandomEnds => Some("global-random-ends"),
            Self::RandomHead => Some("prefix-random-ends"),
            Self::InfixEarly => Some("infix-early"),
            Self::InfixLate => Some("infix-late"),
            Self::InfixRepeat => Some("infix-repeat"),
            Self::InfixUnbounded => Some("infix-unbounded"),
            Self::InfixVacuous => Some("infix-vacuous"),
            Self::InfixMixedBelow => Some("infix-mixed-below"),
            Self::InfixMixedAt => Some("infix-mixed-at"),
        }
    }

    pub(crate) fn cutoff(self, distance: usize) -> Option<usize> {
        match self {
            Self::Seeded(k) => k,
            Self::MixedBelow | Self::InfixMixedBelow | Self::InfixRepeat => {
                Some(distance.checked_sub(1).expect("boundary miss needs a nonzero distance"))
            }
            Self::MixedAt | Self::InfixMixedAt => Some(distance),
            Self::SparseLoose | Self::NoisyEnds => Some(4_096),
            Self::PlacementEnds | Self::PlacementProbe | Self::PlacementEven | Self::PlacementMiddle
            | Self::Head16 | Self::Head17 | Self::Ends32 | Self::Ends33 | Self::RandomEnds | Self::RandomHead => None,
            Self::InfixEarly | Self::InfixLate | Self::InfixUnbounded => None,
            Self::InfixVacuous => Some(RESTART_LENGTH),
        }
    }
}

pub(crate) const MIXED_AT: Case = Case::control(Scenario::MixedAt, 1000);
pub(crate) const SPARSE_LOOSE: Case =
    Case::control(Scenario::SparseLoose, (SPARSE_EDITS * 10_000 / CONTROL_LENGTH) as u32);
const RESTART_LENGTH: usize = 2048;
const INTERIOR: usize = 16_384;
pub(crate) const REGRESSIONS: [Case; 21] = [
    Case::control(Scenario::MixedBelow, 1000),
    MIXED_AT,
    SPARSE_LOOSE,
    Case::control(Scenario::NoisyEnds, 182),
    Case::cluster(Scenario::PlacementEnds, Mode::Global, 4096, 1, 81),
    Case::cluster(Scenario::PlacementProbe, Mode::Global, 4096, 1, 81),
    Case::cluster(Scenario::PlacementEven, Mode::Global, 4096, 1, 81),
    Case::cluster(Scenario::PlacementMiddle, Mode::Global, 4096, 1, 81),
    Case::cluster(Scenario::Head16, Mode::Prefix, INTERIOR + 17, 0, 16),
    Case::cluster(Scenario::Head17, Mode::Prefix, INTERIOR + 17, 0, 17),
    Case::cluster(Scenario::Ends32, Mode::Global, INTERIOR + 66, 1, 66),
    Case::cluster(Scenario::Ends33, Mode::Global, INTERIOR + 66, 1, 67),
    Case::cluster(Scenario::RandomEnds, Mode::Global, INTERIOR + 128, 0, 128),
    Case::cluster(Scenario::RandomHead, Mode::Prefix, INTERIOR + 48, 0, 48),
    Case::infix(Scenario::InfixEarly, 256, 0, 16_384),
    Case::infix(Scenario::InfixLate, 256, 0, 16_384),
    Case::infix(Scenario::InfixRepeat, 256, 312, 1024),
    Case::infix(Scenario::InfixUnbounded, RESTART_LENGTH, 5, 8192),
    Case::infix(Scenario::InfixVacuous, RESTART_LENGTH, 5, 8192),
    Case::infix(Scenario::InfixMixedBelow, 256, BOUNDED_RATE_BP, 1024),
    Case::infix(Scenario::InfixMixedAt, 256, BOUNDED_RATE_BP, 1024),
];

pub(crate) struct Case {
    pub(crate) mode: Mode,
    pub(crate) length: usize,
    pub(crate) rate_bp: u32,
    pub(crate) flank: usize,
    pub(crate) scenario: Scenario,
    pub(crate) swap: bool,
}

pub(crate) fn cases(smoke: bool) -> Vec<Case> {
    let mut cases = Vec::new();
    for &(length, rates) in GLOBAL_RATES {
        for &rate_bp in rates {
            if !smoke
                || matches!(
                    (length, rate_bp),
                    (64, 0 | 100 | 2_000) | (1_000, 500) | (1_000_000, 1)
                )
            {
                cases.push(Case::seeded(Mode::Global, length, rate_bp, 0, None));
            }
        }
    }

    // Only the query contains N. Each of its N bytes costs exactly one edit.
    for mode in [Mode::Global, Mode::Prefix, Mode::Suffix, Mode::Infix] {
        let flank = if mode == Mode::Global { 0 } else { 3 * BOUNDED_LENGTH };
        for k in [BOUNDED_EDITS, BOUNDED_EDITS - 1] {
            cases.push(Case::seeded(mode, BOUNDED_LENGTH, BOUNDED_RATE_BP, flank, Some(k)));
        }
    }
    // Bracket a smaller optimum on the same target lengths as the 31/32 controls.
    for k in [7, 8] {
        cases.push(Case::seeded(Mode::Infix, 256, 312, 768, Some(k)));
    }
    if !smoke {
        let (length, rate_bp) = (10_000, 1_000);
        let edits = edit_count(length, rate_bp);
        for k in [edits - 1, edits] {
            cases.push(Case::seeded(Mode::Global, length, rate_bp, 0, Some(k)));
        }
        cases.extend(REGRESSIONS);
    }

    // Also score one identical flanked panel both globally and with the tail free.
    for (length, rate_bp) in [(256, 500), (10_000, 100)] {
        if !smoke || length == 256 {
            if length == 256 {
                cases.push(Case::seeded(Mode::Global, length, rate_bp, 3 * length, None));
            }
            for mode in [Mode::Prefix, Mode::Suffix, Mode::Infix] {
                cases.push(Case::seeded(mode, length, rate_bp, 3 * length, None));
            }
        }
    }
    cases
}

impl Case {
    pub(crate) const fn seeded(mode: Mode, length: usize, rate_bp: u32, flank: usize, cutoff: Option<usize>) -> Self {
        Self { mode, length, rate_bp, flank, scenario: Scenario::Seeded(cutoff), swap: false }
    }

    const fn control(scenario: Scenario, rate_bp: u32) -> Self {
        Self { mode: Mode::Global, length: CONTROL_LENGTH, rate_bp, flank: 0, scenario, swap: false }
    }

    const fn cluster(scenario: Scenario, mode: Mode, length: usize, flank: usize, edits: usize) -> Self {
        let rate_bp = ((edits * 10_000 + length / 2) / length) as u32;
        Self { scenario, mode, length, rate_bp, flank, swap: false }
    }

    const fn infix(scenario: Scenario, length: usize, rate_bp: u32, target: usize) -> Self {
        Self { mode: Mode::Infix, length, rate_bp, flank: target - length, scenario, swap: false }
    }

    pub(crate) fn pair(&self, index: usize) -> (Vec<u8>, Vec<u8>) {
        let (index, marked) = match self.scenario {
            Scenario::Seeded(cutoff) => (index, cutoff.is_some()),
            Scenario::PlacementEnds | Scenario::PlacementProbe | Scenario::PlacementEven | Scenario::PlacementMiddle => {
                // No T in the template: 80 substitutions and one insertion
                // raise the T count by 81, certifying the same distance for all placements.
                let n = self.length;
                let q = SplitMix64::held_out(index).sequence(n, b"ACG");
                let mut t = Vec::with_capacity(n + 1);
                t.extend_from_slice(&q[..n / 2]);
                t.push(b'T');
                t.extend_from_slice(&q[n / 2..]);
                for j in 0..80 {
                    let pos = match self.scenario {
                        Scenario::PlacementEven => j * (n - 1) / 79,
                        Scenario::PlacementMiddle => n / 2 - 40 + j,
                        // Spoil the second interior sample without changing either front at depth 32.
                        Scenario::PlacementProbe if j == 39 => 362,
                        _ if j < 40 => j,
                        _ => n - 80 + j,
                    };
                    t[pos + usize::from(pos >= n / 2)] = b'T';
                }
                return (q, t);
            }
            Scenario::Head16 | Scenario::Head17 | Scenario::Ends32 | Scenario::Ends33 => {
                // Identical interiors and lengths on either side of each
                // checkpoint. Only the byte before the interior changes.
                let middle = SplitMix64(42 + index as u64).sequence(INTERIOR, DNA);
                let (head, tail) = if self.mode == Mode::Prefix { (17, 0) } else { (33, 33) };
                let mut q = vec![b'A'; head];
                let mut t = vec![b'C'; head];
                if matches!(self.scenario, Scenario::Head16 | Scenario::Ends32) {
                    t[head - 1] = b'A';
                }
                q.extend_from_slice(&middle);
                t.extend_from_slice(&middle);
                q.resize(q.len() + tail, b'T');
                t.resize(t.len() + tail + self.flank, b'G');
                return (q, t);
            }
            Scenario::RandomEnds | Scenario::RandomHead => {
                let mut rng = SplitMix64::held_out(index);
                let middle = rng.sequence(INTERIOR, DNA);
                let (left, right) = if self.mode == Mode::Prefix { (48, 0) } else { (64, 64) };
                let mut make = || [rng.sequence(left, DNA).as_slice(), &middle, &rng.sequence(right, DNA)].concat();
                return (make(), make());
            }
            Scenario::MixedBelow | Scenario::MixedAt | Scenario::InfixMixedBelow | Scenario::InfixMixedAt
            | Scenario::InfixEarly | Scenario::InfixLate => (HELD_OUT[index], false),
            Scenario::InfixRepeat => {
                let mut rng = SplitMix64::held_out(index);
                let motif = rng.sequence(32, DNA);
                let target: Vec<_> = motif.into_iter().cycle().take(self.length + self.flank).collect();
                let query = self.edit_query(&target[..self.length], rng, true);
                return (query, target);
            }
            Scenario::InfixUnbounded | Scenario::InfixVacuous => {
                // Identical pairs, including the long unrelated prefix. Repeating
                // one seed leaves the multiword search to the backend.
                let motif = SplitMix64::held_out(index).sequence(16, b"ACG");
                let query: Vec<_> = motif.into_iter().cycle().take(self.length).collect();
                let mut target = vec![b'T'; self.flank];
                target.extend_from_slice(&query);
                target[self.flank + self.length / 2] = b'T';
                return (query, target);
            }
            Scenario::SparseLoose | Scenario::NoisyEnds => {
                let mut rng = SplitMix64::held_out(index);
                let mut target = rng.sequence(self.length, DNA);
                let mut query = target.clone();
                let mut change = |site| {
                    target[site] = b'T';
                    query[site] = b'A';
                };
                if self.scenario == Scenario::NoisyEnds {
                    // A shifted middle keeps a substitution-only diagonal
                    // from resolving this case before the progress checks.
                    for i in (0..400).step_by(5) {
                        change(i);
                        change(self.length - 1 - i);
                    }
                    for i in 1..=SPARSE_EDITS { change(i * self.length / (SPARSE_EDITS + 1)); }
                    target[400..self.length - 400].rotate_left(7);
                } else {
                    for j in 0..SPARSE_EDITS { change(j * (self.length - 1) / (SPARSE_EDITS - 1)); }
                }
                return (query, target);
            }
        };
        // Rate and mode are excluded so rows of the same length share a source.
        let seed = 0x243f_6a88_85a3_08d3 ^ ((self.length as u64) << 32) ^ index as u64;
        let mut seeds = SplitMix64(seed);
        let mut source_rng = SplitMix64(seeds.next());
        let mut flank_rng = SplitMix64(seeds.next());
        let edit_rng = SplitMix64(seeds.next());

        // Keep the same template and total target length for all free-end
        // modes. For infix the extra base of an odd flank goes on the right.
        let leading = match self.mode {
            Mode::Global | Mode::Prefix => 0,
            Mode::Suffix => self.flank,
            Mode::Infix => match self.scenario {
                Scenario::InfixEarly => 7,
                Scenario::InfixLate => self.flank - 7,
                _ => self.flank / 2,
            },
        };
        let trailing = self.flank - leading;
        let source_end = leading + self.length;
        let mut target = Vec::with_capacity(source_end + trailing);
        target.extend((0..leading).map(|_| flank_rng.base()));
        target.extend((0..self.length).map(|_| source_rng.base()));
        target.extend((0..trailing).map(|_| flank_rng.base()));
        let query = self.edit_query(&target[leading..source_end], edit_rng, marked);
        if self.swap { (target, query) } else { (query, target) }
    }

    fn edit_query(&self, source: &[u8], mut edit_rng: SplitMix64, marked: bool) -> Vec<u8> {
        edit_rng.edited(source, edit_count(self.length, self.rate_bp), marked)
    }
}

impl SplitMix64 {
    pub(super) fn edited(&mut self, source: &[u8], edits: usize, marked: bool) -> Vec<u8> {
        if edits == 0 {
            return source.to_vec();
        }

        let mut edits_left = edits;
        let capacity = if marked { source.len() } else { source.len() + edits };
        let mut query = Vec::with_capacity(capacity);
        for (i, &base) in source.iter().enumerate() {
            // Sample exactly `edits` distinct sites without a position buffer.
            if edits_left != 0 && self.below(source.len() - i) < edits_left {
                edits_left -= 1;
                if marked {
                    query.push(b'N');
                    continue;
                }
                match self.below(3) {
                    0 => query.push(DNA[(base_index(base) + 1 + self.below(3)) % DNA.len()]),
                    1 => {
                        query.push(self.base());
                        query.push(base);
                    }
                    _ => {} // Delete the source base.
                }
            } else {
                query.push(base);
            }
        }
        query
    }
}

const fn edit_count(length: usize, rate_bp: u32) -> usize {
    if rate_bp == 0 {
        return 0;
    }
    let rounded = ((length as u64 * rate_bp as u64 + 5_000) / 10_000) as usize;
    if rounded == 0 { 1 } else { rounded }
}

fn base_index(base: u8) -> usize {
    match base {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => unreachable!(),
    }
}

pub(crate) struct SplitMix64(pub(crate) u64);

impl SplitMix64 {
    pub(crate) fn held_out(index: usize) -> Self {
        Self(0x4e6a_1d35_0cb7_84f0 ^ HELD_OUT[index] as u64)
    }

    pub(crate) fn sequence(&mut self, length: usize, alphabet: &[u8]) -> Vec<u8> {
        (0..length).map(|_| alphabet[self.below(alphabet.len())]).collect()
    }

    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub(crate) fn below(&mut self, limit: usize) -> usize {
        (self.next() % limit as u64) as usize
    }

    fn base(&mut self) -> u8 {
        DNA[self.below(DNA.len())]
    }
}
