use super::{BASELINE, Mode, Model, Pair, Pass, Phase, Row, Task, oracle, release, tree};
use crate::workload::{Case, Scenario, SplitMix64};
use std::hint::black_box;

const PROFILE: &[Phase] = &[Phase::Compile, Phase::Cold, Phase::Steady];

struct Dataset {
    name: &'static str,
    length: usize,
    rate: Option<u32>,
    pairs: Vec<Pair>,
}

impl Dataset {
    fn new(name: &'static str, length: usize, rate: Option<u32>, count: usize,
           mut generate: impl FnMut(usize) -> (Vec<u8>, Vec<u8>)) -> Self {
        let pairs = (0..count).map(|i| {
            let (query, target) = generate(i);
            Pair { query, target, cutoff: None }
        }).collect();
        Self { name, length, rate, pairs }
    }

    fn mixed(mode: Mode, length: usize, rate: u32, count: usize) -> Self {
        let flank = if mode == Mode::Global { 0 } else { 3 * length };
        let case = Case::seeded(mode, length, rate, flank, None);
        Self::new("mixed", length, Some(rate), count, |i| case.pair(i))
    }

    fn measure(&mut self, pass: &mut Pass<'_>, model: Model, bounded: bool) {
        match model {
            Model::Edit(mode) => self.compare(pass, model, bounded, || release::unit(mode), || tree::unit(mode)),
            Model::Fixed => self.compare(pass, model, bounded, || release::fixed, || tree::fixed),
            Model::Affine(_) | Model::Dual(_) => self.compare(pass, model, bounded, || release::affine(model), || tree::affine(model)),
            Model::Local | Model::LocalDual => self.compare(pass, model, bounded, || release::local(model), || tree::local(model)),
        }
    }

    fn compare<A, B>(&mut self, pass: &mut Pass<'_>, model: Model, bounded: bool, old: impl Fn() -> A, new: impl Fn() -> B)
    where A: FnMut(&Pair, Task, bool) -> Option<usize>, B: FnMut(&Pair, Task, bool) -> Option<usize> {
        let name = match model {
            Model::Edit(_) => "levenshtein",
            Model::Affine(_) | Model::Local => "affine",
            Model::Dual(_) | Model::LocalDual => "dual",
            Model::Fixed => "fixed",
        };
        let mode = model.placement().map_or_else(|| "local".into(), |m| format!("{m:?}").to_lowercase());
        let mut baseline = old();
        let mut candidate = new();
        let scores: Vec<_> = self.pairs.iter_mut().map(|p| {
            p.cutoff = None;
            let score = baseline(p, Task::Score, true).unwrap();
            assert_eq!(candidate(p, Task::Score, true), Some(score), "{model:?} {}", self.name);
            if matches!(pass, Pass::Time { .. }) { reference(model, p, score); }
            score
        }).collect();
        let target_bp = self.pairs[0].target.len();
        assert!(self.pairs.iter().all(|p| p.target.len() == target_bp));
        let count = self.pairs.len();
        let rate = self.rate.map(|r| r.to_string()).unwrap_or_default();
        let case = format!("{},{name},{mode},{},{rate},1,{target_bp},{count}", self.name, self.length);
        let profile = self.name == "mixed" && self.length == 1000 && self.rate == Some(100);
        let phases: &[Phase] = match model {
            Model::Edit(_) | Model::Fixed => &[Phase::Direct],
            _ if profile && !bounded => PROFILE,
            _ => &[Phase::Steady],
        };
        let details = profile || bounded || model.placement() == Some(Mode::Infix);
        let tasks: &[Task] = match model {
            Model::Edit(Mode::Global) => &[Task::Score, Task::Path],
            Model::Affine(_) | Model::Dual(_) if details => &[Task::Score, Task::Locate, Task::Summary, Task::Path],
            _ if details => &[Task::Score, Task::Locate, Task::Path],
            _ => &[Task::Score, Task::Path],
        };
        for bound in if bounded { &["hit", "miss"][..] } else { &["unbounded"][..] } {
            if bounded {
                for (p, &s) in self.pairs.iter_mut().zip(&scores) {
                    p.cutoff = Some(match *bound {
                        "hit" => s,
                        _ if model.local() => s + 1,
                        _ => s.checked_sub(1).expect("a miss needs positive distance"),
                    });
                }
            }
            let cutoffs = list(self.pairs.iter().filter_map(|p| p.cutoff));
            for &task in tasks {
                let id = format!("{case},{bound},{cutoffs},{},{task:?}", list(scores.iter())).to_lowercase();
                // Verify the actual calls (including misses), not just the two unbounded scorers.
                for (p, &s) in self.pairs.iter().zip(&scores) {
                    let expected = (*bound != "miss").then_some(s);
                    assert_eq!(baseline(p, task, true), expected, "{BASELINE} {id}");
                    assert_eq!(candidate(p, task, true), expected, "working {id}");
                }
                pass.compare(Row { id: &id, calls: count, target_bp, search: false }, phases, &old, &new,
                    |a, i| { black_box(a(&self.pairs[i], task, false)); },
                    |a, i| { black_box(a(&self.pairs[i], task, false)); });
            }
        }
    }
}

fn list(values: impl Iterator<Item = impl ToString>) -> String {
    values.map(|n| n.to_string()).collect::<Vec<_>>().join(";")
}

// Use direct rust-edlib for edit costs and scalar Gotoh/Smith-Waterman on
// tractable inputs. Never run quadratic DP over long reads to generate a plot.
fn reference(model: Model, pair: &Pair, score: usize) {
    let (q, t, _) = pair.inputs();
    if let Model::Edit(mode) = model {
        let distance = match mode {
            Mode::Global => rust_edlib::distance(q, t),
            Mode::Prefix => rust_edlib::prefix_distance(q, t),
            Mode::Suffix => rust_edlib::suffix_distance(q, t),
            Mode::Infix => rust_edlib::infix_distance(q, t),
        };
        assert_eq!(score, distance.unwrap());
    } else if model.placement().is_none_or(|m| m == Mode::Global) && q.len() * t.len() <= 1_500_000 {
        let expected = if model.local() { oracle::two_piece_score::<false>(q, t, model.costs()) }
            else { -oracle::two_piece_score::<true>(q, t, model.costs()) };
        assert_eq!(score as i128, expected);
    }
}

// Use the same batch API on both sides since v0.3.0. The historical v0.2.0
// comparison collects equivalent ordered results in a single-pair loop.
fn ordered_batch(pass: &mut Pass<'_>, count: usize) {
    let model = Model::Affine(Mode::Global);
    let [_, mismatch, open, extend, _, _] = model.costs();
    let inputs = Dataset::mixed(Mode::Global, 256, 500, count);
    let pairs: Vec<_> = inputs.pairs.iter().map(|p| (p.query.as_slice(), p.target.as_slice())).collect();
    macro_rules! worker {
        ($lib:ident) => {{
            use $lib::{affine, batch};
            let make = || batch::Aligner::new(batch::Scoring::Affine {
                mode: affine::Mode::Global, mismatch, gap: affine::Gap { open, extend },
                second_gap: None, max_score: None,
            }).unwrap();
            let scores = |a: &mut batch::Aligner| a.score_batch(black_box(&pairs));
            let paths = |a: &mut batch::Aligner| a.align_batch(black_box(&pairs));
            (make, scores, paths)
        }};
    }
    let (new, new_scores, new_paths) = worker!(bitfront);
    #[cfg(not(feature = "legacy"))]
    let (old, old_scores, old_paths) = worker!(previous);
    #[cfg(feature = "legacy")]
    let (old, old_scores, old_paths) = {
        use previous::affine::{Aligner, Mode::Global};
        let make = || Aligner::new(mismatch, open, extend).unwrap();
        let scores = |a: &mut Aligner| black_box(&pairs).iter()
            .map(|&(q, t)| a.score(q, t, Global).map(Some)).collect::<Vec<_>>();
        let paths = |a: &mut Aligner| black_box(&pairs).iter()
            .map(|&(q, t)| a.align(q, t, Global).map(Some)).collect::<Vec<_>>();
        (make, scores, paths)
    };

    let scores = {
        let (mut a, mut b) = (old(), new());
        let expected: Vec<_> = old_scores(&mut a).into_iter().map(|s| s.unwrap().unwrap()).collect();
        assert!(new_scores(&mut b).into_iter().map(|s| s.unwrap().unwrap()).eq(expected.iter().copied()));
        let (left, right) = (old_paths(&mut a), new_paths(&mut b));
        assert_eq!((left.len(), right.len()), (count, count));
        for (i, &(q, t)) in pairs.iter().enumerate() {
            let l = left[i].as_ref().unwrap().as_ref().unwrap();
            let r = right[i].as_ref().unwrap().as_ref().unwrap();
            assert_eq!((l.score, r.score), (expected[i], expected[i]));
            assert_eq!((&l.query, &l.target), (&(0..q.len()), &(0..t.len())));
            assert_eq!((&r.query, &r.target), (&l.query, &l.target));
            release::replay(model, q, t, l.score, &l.runs);
            tree::replay(model, q, t, r.score, &r.runs);
            if matches!(pass, Pass::Time { .. }) { reference(model, &inputs.pairs[i], l.score); }
        }
        list(expected.iter())
    };
    let id = format!("ordered,affine,global,256,500,1,256,{count},unbounded,,{scores}");
    let (score_id, path_id) = (format!("{id},score"), format!("{id},path"));
    let row = |id| Row { id, calls: count, target_bp: 256, search: false };
    pass.compare(row(&score_id), &[Phase::Batch], old, new,
        |a, _| { black_box(old_scores(a)); }, |a, _| { black_box(new_scores(a)); });
    pass.compare(row(&path_id), &[Phase::Batch], old, new,
        |a, _| { black_box(old_paths(a)); }, |a, _| { black_box(new_paths(a)); });
}

// Repeat one sparse pair so every traceback outgrows the inline history
// and the warmed worker can reuse the same spill capacity.
fn prefix_batch(pass: &mut Pass<'_>, count: usize) {
    const LENGTH: usize = 10_000;
    let query = [b'A'; LENGTH];
    let mut target = [b'A'; LENGTH];
    for b in target.iter_mut().step_by(100) { *b = b'C'; }
    let pairs = vec![(query.as_slice(), target.as_slice()); count];
    macro_rules! worker {
        ($lib:ident) => {{
            use $lib::{affine, batch};
            let make = || batch::Aligner::new(batch::Scoring::Levenshtein {
                mode: affine::Mode::Prefix, max_distance: None,
            }).unwrap();
            let paths = |a: &mut batch::Aligner| a.align_batch(black_box(&pairs));
            (make, paths)
        }};
    }
    let (new, new_paths) = worker!(bitfront);
    #[cfg(not(feature = "legacy"))]
    let (old, old_paths) = worker!(previous);
    #[cfg(feature = "legacy")]
    let (old, old_paths) = (|| (), |_: &mut ()| black_box(&pairs).iter()
        .map(|&(q, t)| previous::prefix_align(q, t).map(Some)).collect::<Vec<_>>());

    let score = rust_edlib::prefix_distance(&query, &target).unwrap();
    assert_eq!(score, 100);
    let model = Model::Edit(Mode::Prefix);
    let (left, right) = (old_paths(&mut old()), new_paths(&mut new()));
    assert_eq!((left.len(), right.len()), (count, count));
    for (l, r) in left.into_iter().zip(right) {
        let l = l.unwrap().unwrap();
        let r = r.unwrap().unwrap();
        assert_eq!((l.score, r.score), (score, score));
        #[cfg(not(feature = "legacy"))]
        assert_eq!(l.query, 0..LENGTH);
        assert_eq!(r.query, 0..LENGTH);
        assert_eq!((l.target.start, r.target.start), (0, 0));
        release::replay(model, &query, &target[l.target], score, &l.runs);
        tree::replay(model, &query, &target[r.target], score, &r.runs);
    }
    let scores = list(std::iter::repeat_n(score, count));
    let id = format!("ordered-prefix,levenshtein,prefix,{LENGTH},100,1,{LENGTH},{count},unbounded,,{scores},path");
    let row = Row { id: &id, calls: count, target_bp: LENGTH, search: false };
    pass.compare(row, &[Phase::Batch], old, new,
        |a, _| { black_box(old_paths(a)); }, |a, _| { black_box(new_paths(a)); });
}

fn search(pass: &mut Pass<'_>, case: &str, patterns: &[&[u8]], records: &[&[u8]], k: usize) {
    let old = || release::panel(patterns, k);
    let new = || tree::panel(patterns, k);
    let (a, b) = (old(), new());
    let mut visit_old = release::endpoints(patterns, k);
    let mut visit_new = tree::endpoints(patterns, k);
    let target_bp = records[0].len();
    let mut scores = Vec::new();
    for &t in records {
        assert_eq!(t.len(), target_bp);
        let hits = release::hits(&a, t);
        assert_eq!(hits, tree::hits(&b, t), "search {case}");
        let mut endpoints = Vec::new();
        visit_old(t, Some(&mut endpoints));
        assert_eq!(hits, endpoints);
        endpoints.clear();
        visit_new(t, Some(&mut endpoints));
        assert_eq!(hits, endpoints);
        scores.extend(hits.into_iter().map(|(_, _, _, score)| score));
    }
    assert!(!scores.is_empty());
    let calls = records.len();
    let id = format!("{case},search,minima,{},,{},{target_bp},{calls},at-most,{k},{}",
        patterns[0].len(), patterns.len(), list(scores.iter()));
    pass.compare(Row { id: &format!("{id},path"), calls, target_bp, search: true }, PROFILE, old, new,
        |a, i| { black_box(a.search(black_box(records[i])).unwrap()); },
        |a, i| { black_box(a.search(black_box(records[i])).unwrap()); });
    pass.compare(Row { id: &format!("{id},endpoints"), calls, target_bp, search: true }, PROFILE,
        || release::endpoints(patterns, k), || tree::endpoints(patterns, k),
        |visit, i| visit(records[i], None), |visit, i| visit(records[i], None));
}

fn globin(fasta: &str) -> Vec<&[u8]> {
    // These checked-in fixtures use one sequence line per record.
    fasta.lines().filter(|s| !s.starts_with('>')).map(str::as_bytes).collect()
}

pub(super) fn run(pass: &mut Pass<'_>, smoke: bool) {
    use Mode::{Global, Infix, Prefix, Suffix};
    use Model::{Affine, Dual, Edit, Fixed, Local, LocalDual};
    let count = if smoke { 1 } else { 4 };
    // The intersection of the two sweeps is measured just once.
    for length in [64, 256, 1000, 5000, 20_000, 100_000] {
        if smoke && !matches!(length, 64 | 1000 | 5000) { continue; }
        let mut inputs = Dataset::mixed(Global, length, 100, if length >= 20_000 { 1 } else { count });
        for model in [Edit(Global), Affine(Global)] { inputs.measure(pass, model, false); }
        if length == 1000 {
            for model in [Dual(Global), Fixed, Local, LocalDual] { inputs.measure(pass, model, false); }
        }
    }
    for rate in [0, 10, 50, 200, 500, 1000, 2000, 5000, 10_000] {
        if smoke && !matches!(rate, 0 | 2000 | 10_000) { continue; }
        let mut inputs = Dataset::mixed(Global, 1000, rate, count);
        for model in [Edit(Global), Affine(Global)] { inputs.measure(pass, model, false); }
        if rate == 2000 {
            for model in [Dual(Global), Fixed, Local, LocalDual] { inputs.measure(pass, model, false); }
        }
    }
    // Match the native rate sweep: 1 kb templates against 4 kb targets.
    if !cfg!(feature = "legacy") {
        for rate in [750, 1000, 1500, 2000] {
            Dataset::mixed(Prefix, 1000, rate, count).measure(pass, Edit(Prefix), false);
        }
    }
    for mode in [Global, Prefix, Suffix, Infix] {
        let mut inputs = Dataset::mixed(mode, 256, 1250, count);
        inputs.measure(pass, Edit(mode), true);
        if mode == Global {
            for model in [Affine(Global), Dual(Global), Local] { inputs.measure(pass, model, true); }
        }
    }
    let mut short = Dataset::mixed(Global, 128, 2000, count);
    for model in [Fixed, Local, LocalDual] { short.measure(pass, model, false); }
    let mut free = Dataset::mixed(Infix, 1024, 500, count);
    for model in [Affine(Infix), Dual(Infix)] { free.measure(pass, model, false); }
    let repeat = Case { scenario: Scenario::InfixRepeat, ..Case::seeded(Infix, 256, 312, 768, None) };
    Dataset::new("repeat", 256, Some(312), count, |i| repeat.pair(i)).measure(pass, Edit(Infix), true);
    Dataset::new("homopolymer", 1024, None, 1, |_| (vec![b'A'; 1024], vec![b'A'; 16_384]))
        .measure(pass, Edit(Infix), false);
    let gap = 1500;
    let n = 4 * gap;
    let mut structural = Dataset::new("structural", n, None, 1, |i| {
        let target = SplitMix64::held_out(i).sequence(n, b"ACGT");
        let mut query = target.clone();
        query.drain(2 * gap..3 * gap);
        query[gap] = b'N';
        query[5 * gap / 2] = b'N';
        (query, target)
    });
    for model in [Edit(Global), Affine(Global), Dual(Global)] { structural.measure(pass, model, true); }
    for mode in [Prefix, Suffix] {
        Dataset::mixed(mode, 16_000, 300, 1).measure(pass, Edit(mode), false);
    }
    Dataset::mixed(Global, 50_000, 350, 1).measure(pass, Edit(Global), false);
    if !smoke {
        Dataset::mixed(Infix, 10_000, 100, 1).measure(pass, Affine(Infix), false);
        Dataset::mixed(Global, 1_000_000, 1, 1).measure(pass, Edit(Global), false);
    }
    let references = globin(include_str!("../../../examples/globin-grch38.fa"));
    let patterns = globin(include_str!("../../../examples/globin-patterns.fa"));
    Dataset::new("globin", references[0].len(), None, 1, |_| (references[0].to_vec(), references[1].to_vec()))
        .measure(pass, Edit(Global), false);
    search(pass, "globin", &patterns, &references, 2);
    let mut rng = SplitMix64::held_out(0);
    let length = if smoke { 4096 } else { 65_536 };
    let targets: Vec<_> = (0..count).map(|_| rng.sequence(length, b"ACGT")).collect();
    let records: Vec<_> = targets.iter().map(Vec::as_slice).collect();
    let patterns: Vec<_> = records.iter().cycle().take(if smoke { 8 } else { 128 }).map(|t| {
        let start = rng.below(t.len() - 23 + 1);
        &t[start..start + 23]
    }).collect();
    for n in [1, 8, 128] {
        if n <= patterns.len() { search(pass, "panel", &patterns[..n], &records, 3); }
    }
    // Sample canonical patterns before masking one base every 4 KiB.
    let mut text = SplitMix64::held_out(1).sequence(65_536, b"ACGT");
    let queries: [[u8; 23]; 64] = std::array::from_fn(|i| text[i * 1024..][..23].try_into().unwrap());
    for i in (0..text.len()).step_by(4096) { text[i] = b'N'; }
    search(pass, "sparse-n", &queries.each_ref().map(|q| q.as_slice()), &[&text], 3);

    let motif = rng.sequence(64, b"ACGT");
    let periodic = motif.repeat(16);
    let queries: Vec<_> = (0..8).map(|i| &motif[i..i + 23]).collect();
    search(pass, "periodic", &queries, &[&periodic], 3);
    if BASELINE != "v0.1.0" {
        for count in [8, 64, 256] {
            if !smoke || count == 8 {
                ordered_batch(pass, count);
                prefix_batch(pass, count);
            }
        }
    }
}
