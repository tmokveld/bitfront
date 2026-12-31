use super::{Pieces, Search};
use crate::affine::grid::{Model, Plan, Rule, SIMD};
use crate::affine::{Aligner, Alignment, Mode, tests::oracle::{Costs, check_global, global_score, replay}};
use crate::wavefront::matching_ends;
use std::ops::ControlFlow::Break;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

pub(in crate::affine::compute) const TARIFFS: &[Costs<'_>] = &[
    Costs { mismatch: 4, gaps: &[(6, 2)] },
    Costs { mismatch: 4, gaps: &[(6, 2), (24, 1)] },
    Costs { mismatch: 5, gaps: &[(5, 3)] },
    Costs { mismatch: 6, gaps: &[(4, 3), (24, 2)] },
    Costs { mismatch: 7, gaps: &[(11, 3)] },
    Costs { mismatch: 9, gaps: &[(24, 2), (3, 5)] },
    Costs { mismatch: 1, gaps: &[(3, 1)] },
];

pub(in crate::affine::compute) struct Random(u64);

impl Random {
    pub(in crate::affine::compute) fn new(seed: usize) -> Self { Self((seed as u64 + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15)) }

    pub(in crate::affine::compute) fn below(&mut self, n: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 33) as usize % n
    }

    pub(in crate::affine::compute) fn word(&mut self, n: usize, letters: &[u8]) -> Vec<u8> {
        (0..n).map(|_| letters[self.below(letters.len())]).collect()
    }

    // Two copies with about one change in every `every` bytes: other
    // letters, short and long gaps, and copied or moved stretches.
    pub(in crate::affine::compute) fn pair(&mut self, n: usize, every: usize, long: usize) -> (Vec<u8>, Vec<u8>) {
        let letters: &[u8] = [&b"ACGT"[..], b"ACGT", b"ACGT", b"ACG", b"ACGTNacgt", b"\0\x01\x7f\x80\xfe\xffAQ"][self.below(6)];
        let mut a = self.word(n, letters);
        if self.below(4) == 0 && n >= 8 {
            // A repeat in both inputs.
            let (from, len) = (self.below(n / 2), 1 + self.below(n / 4));
            let copy = a[from..from + len].to_vec();
            let to = self.below(a.len());
            for _ in 0..=self.below(3) { a.splice(to..to, copy.iter().copied()); }
        }
        let mut b = Vec::new();
        let mut i = 0;
        while i < a.len() {
            match self.below(8 * every) {
                0..=3 => { b.push(letters[self.below(letters.len())]); i += 1; }
                4 => {
                    let len = 1 + self.below(3);
                    b.extend(self.word(len, letters));
                }
                5 => i += 1 + self.below(3),
                6 => {
                    let len = 1 + self.below(long);
                    if self.below(2) == 0 { i += len; } else { b.extend(self.word(len, letters)); }
                }
                7 => {
                    let from = self.below(a.len());
                    let to = a.len().min(from + 1 + self.below(long));
                    b.extend_from_slice(&a[from..to]);
                }
                _ => { b.push(a[i]); i += 1; }
            }
        }
        if self.below(2) == 0 { (a, b) } else { (b, a) }
    }

    // A repeat with mutated copies. Where neighbouring copies differ, the
    // other input agrees with one of them, so that the diagonal of the
    // script and the one a copy further compete at nearly the same price.
    pub(in crate::affine::compute) fn rivals(&mut self, unit: usize, copies: usize) -> (Vec<u8>, Vec<u8>) {
        let (unit, every, copies) = (1 + self.below(unit), 6 + self.below(30), 3 + self.below(copies));
        let mut a = self.word(unit, b"ACGT");
        let mut b = a.clone();
        let mut bias = self.below(5);
        for j in unit..unit * copies {
            let old = a[j - unit];
            let new = if self.below(every) == 0 { b"ACGT"[self.below(4)] } else { old };
            if self.below(80) == 0 { bias = self.below(5); }
            a.push(new);
            b.push(if self.below(4) < bias { old } else { new });
        }
        for end in 0..2 {
            let n = self.below(40);
            let extra = self.word(n, b"ACGT");
            for x in [&mut a, &mut b] { if end == 0 { x.splice(0..0, extra.iter().copied()); } else { x.extend(&extra); } }
        }
        for _ in 0..self.below(3) {
            let at = self.below(b.len());
            if self.below(2) == 0 { b.remove(at); } else { b.insert(at, b'A'); }
        }
        if self.below(2) == 0 { (a, b) } else { (b, a) }
    }

    // Shifted stretches with runs of about one word in between. A path that
    // stays shifted pays one substitution per run, the least that a word can
    // charge, so one word too few between two cuts shows in the price.
    pub(in crate::affine::compute) fn runs(&mut self, word: usize) -> (Vec<u8>, Vec<u8>) {
        let (mut a, mut b) = (Vec::new(), Vec::new());
        let shift = 1 + self.below(2);
        for _ in 0..2 + self.below(5) {
            for _ in 0..self.below(9) {
                let letter = b"ACGT"[self.below(4)];
                let n = word - self.below(2) + self.below(3);
                for x in [&mut a, &mut b] { x.resize(x.len() + n, letter); }
            }
            if self.below(8) == 0 {
                // Two blocks without a common letter.
                let (n, m) = (1 + self.below(16), 1 + self.below(40));
                a.extend(self.word(n, b"AC"));
                b.extend(self.word(m, b"GT"));
            }
            let n = 6 + self.below(20);
            let (same, extra, other) = (self.word(n, b"ACGT"), self.word(shift, b"ACGT"), self.word(shift, b"ACGT"));
            let (x, y) = if self.below(4) == 0 { (&mut b, &mut a) } else { (&mut a, &mut b) };
            x.extend(&same);
            y.extend(&extra);
            y.extend(&same);
            if self.below(8) != 0 { x.extend(&other); }
        }
        if self.below(2) == 0 { (a, b) } else { (b, a) }
    }
}

// No pair is long enough.
const NEVER: Rule = Rule { least: usize::MAX / 8, ..Rule::USUAL };

fn aligner(costs: Costs<'_>, rule: Rule) -> Aligner {
    let mut a = costs.aligner();
    a.rule = rule;
    a
}

fn pieces(a: &mut Aligner, q: &[u8], t: &[u8]) -> Option<Pieces> {
    let model = Model::new(a)?;
    let rule = a.rule;
    match a.workspace.grid.plan::<true>(model, q, t, rule, false).unwrap() {
        Plan::None => None,
        Plan::Solved(_) => panic!("no strip to try"),
        Plan::Pieces { cuts, flip } => Some(Pieces { cuts, flip, prefix: 0, suffix: 0, score: 0, matches: 0 }),
    }
}

// The joined answer and the number of cuts, or None without a cut.
fn joined(a: &mut Aligner, q: &[u8], t: &[u8]) -> Option<(usize, Alignment)> {
    let first = pieces(a, q, t)?;
    let again = pieces(a, q, t);
    let cuts = first.cuts.len() - 2;
    let whole = || Search::new(q, t, Mode::Global).unwrap();
    let limit = usize::MAX / a.unit;
    let score = a.assemble::<false>(whole(), limit, first, None).unwrap().unwrap().score * a.unit;
    let mut runs = Vec::new();
    let hit = a.assemble::<true>(whole(), limit, again.unwrap(), Some(&mut runs)).unwrap().unwrap();
    assert_eq!(hit.score * a.unit, score);
    let summary = a.trace(q, t, hit, Some(&mut runs)).unwrap();
    runs.reverse();
    Some((cuts, Alignment { score, query: summary.query, target: summary.target, runs }))
}

struct Small { word: usize, levels: usize, careful: bool, q: Vec<u8>, t: Vec<u8>, mismatch: usize, gaps: Vec<(usize, usize)> }

fn small(seed: usize) -> Small {
    let mut r = Random::new(seed);
    let (word, n) = (2 + r.below(4), 6 + r.below(43));
    let (every, long) = ([4, 7, 12, 20][r.below(4)], 1 + r.below(12));
    let (q, t) = match r.below(8) {
        0 => r.rivals(8, 5),
        1 => r.runs(word),
        _ => r.pair(n, every, long),
    };
    let mut mismatch = 1 + r.below(12);
    let mut gaps = vec![(r.below(13), 1 + r.below(4))];
    if r.below(2) == 0 { gaps.push((r.below(30), 1 + r.below(4))); }
    if r.below(3) == 0 {
        let costs = TARIFFS[r.below(TARIFFS.len())];
        mismatch = costs.mismatch;
        gaps = costs.gaps.to_vec();
    }
    Small { word, levels: seed % 3, careful: r.below(4) != 0, q, t, mismatch, gaps }
}

// Some(true) if the pieces add up to the optimum.
fn try_small(s: &Small, credit: i64, slack: i64) -> Option<(usize, bool)> {
    let costs = Costs { mismatch: s.mismatch, gaps: &s.gaps };
    let rule = Rule { word: s.word, least: 0, work: 1, start: 0, weigh: 0, careful: s.careful, again: 0, levels: s.levels, credit, slack };
    let (cuts, path) = joined(&mut aligner(costs, rule), &s.q, &s.t)?;
    replay(&s.q, &s.t, Mode::Global, costs, &path);
    Some((cuts, path.score == global_score(&s.q, &s.t, costs)))
}

fn campaign(trials: usize, threads: usize, credit: i64, slack: i64) -> (usize, usize, Vec<usize>) {
    let (next, pairs, cuts) = (AtomicUsize::new(0), AtomicUsize::new(0), AtomicUsize::new(0));
    let mut wrong = std::thread::scope(|scope| {
        let work = || {
            let mut wrong = Vec::new();
            loop {
                let from = next.fetch_add(256, Relaxed);
                if from >= trials { return wrong; }
                for seed in from..trials.min(from + 256) {
                    let Some((found, right)) = try_small(&small(seed), credit, slack) else { continue };
                    pairs.fetch_add(1, Relaxed);
                    cuts.fetch_add(found, Relaxed);
                    if !right { wrong.push(seed); }
                }
            }
        };
        let handles: Vec<_> = (0..threads).map(|_| scope.spawn(work)).collect();
        handles.into_iter().flat_map(|h| h.join().unwrap()).collect::<Vec<_>>()
    });
    wrong.sort_unstable();
    (pairs.into_inner(), cuts.into_inner(), wrong)
}

#[test]
fn pieces_between_cuts_add_up_to_the_optimum() {
    if !SIMD { return; }
    let (pairs, cuts, wrong) = campaign(if cfg!(debug_assertions) { 20_000 } else { 200_000 }, 4, 0, 0);
    assert_eq!(wrong, []);
    assert!(pairs > 1000 && cuts > pairs, "{pairs} pairs, {cuts} cuts");
}

// CUT_TRIALS=4000000 CUT_CREDIT=1 cargo test --release cut_campaign -- --ignored --nocapture
#[test]
#[ignore = "long campaign, with settings from the environment"]
fn cut_campaign() {
    let get = |name| std::env::var(name).ok().map_or(0, |v| v.parse().unwrap());
    let (credit, slack) = (get("CUT_CREDIT"), get("CUT_SLACK"));
    let (pairs, cuts, wrong) = campaign(get("CUT_TRIALS") as usize, 6, credit, slack);
    println!("credit +{credit} slack {slack}: {pairs} pairs with a cut, {cuts} cuts, {} wrong", wrong.len());
    for &seed in wrong.iter().take(400) {
        let s = small(seed);
        println!("{seed} {} {} {:?} {:?}", s.word, s.mismatch, s.gaps, (s.q.escape_ascii().to_string(), s.t.escape_ascii().to_string()));
    }
    assert!(credit + slack != 0 || wrong.is_empty());
}

// Long pairs with and without a search for cuts, at the public API.
fn long(seed: usize) -> bool {
    let mut r = Random::new(seed);
    let sizes: &[usize] = if cfg!(debug_assertions) { &[2100, 3000] } else { &[2100, 3000, 5000, 9000, 17000] };
    let n = sizes[r.below(sizes.len())] + r.below(500);
    let (every, span) = ([15, 40, 100, 300][r.below(4)], [10, 100, 700][r.below(3)]);
    let (q, t) = r.pair(n, every, span);
    let costs = TARIFFS[r.below(TARIFFS.len())];
    let on = Rule { work: 1, start: 0, careful: r.below(2) == 0, ..Rule::USUAL };
    let (mut old, mut new) = (aligner(costs, NEVER), aligner(costs, on));
    let score = old.score(&q, &t, Mode::Global).unwrap();
    assert_eq!(new.score(&q, &t, Mode::Global), Ok(score), "{seed}");
    assert_eq!(new.locate(&q, &t, Mode::Global), old.locate(&q, &t, Mode::Global), "{seed}");
    let path = new.align(&q, &t, Mode::Global).unwrap();
    assert_eq!(path.score, score, "{seed}");
    let summary = replay(&q, &t, Mode::Global, costs, &path);
    assert_eq!(new.summary(&q, &t, Mode::Global), Ok(summary), "{seed}");
    pieces(&mut new, &q, &t).is_some()
}

#[test]
fn long_pairs_keep_their_price() {
    if !SIMD { return; }
    let trials = if cfg!(debug_assertions) { 8 } else { 48 };
    let found = (0..trials).filter(|&seed| long(seed)).count();
    assert!((trials / 5..trials).contains(&found), "{found}");
}

#[test]
#[ignore = "long campaign, with settings from the environment"]
fn long_campaign() {
    let trials = std::env::var("CUT_TRIALS").map_or(500, |v| v.parse().unwrap());
    let next = AtomicUsize::new(1000);
    let found = AtomicUsize::new(0);
    std::thread::scope(|scope| for _ in 0..6 {
        scope.spawn(|| loop {
            let seed = next.fetch_add(1, Relaxed);
            if seed >= 1000 + trials { break; }
            found.fetch_add(usize::from(long(seed)), Relaxed);
        });
    });
    println!("{trials} long pairs, {} with a cut", found.into_inner());
}

// Gaps of every length right before, inside and right after a word that
// becomes a cut, in either input and with unrelated flanks.
#[test]
fn gaps_may_touch_a_cut() {
    if !SIMD { return; }
    let mut r = Random::new(7);
    let mut found = 0;
    for costs in TARIFFS {
        for len in [1, 2, 3, 9, 30] {
            for shift in 0..=8 {
                let base = r.word(96, b"ACGT");
                let extra = r.word(len, b"ACGT");
                let mut other = base.clone();
                other.splice(40 + shift..40 + shift, extra);
                let mut a = aligner(*costs, Rule { word: 8, least: 0, work: 1, start: 0, weigh: 0, again: 0, levels: 2, careful: true, credit: 0, slack: 0 });
                for (q, t) in [(&base, &other), (&other, &base)] {
                    let Some((_, path)) = joined(&mut a, q, t) else { continue };
                    replay(q, t, Mode::Global, *costs, &path);
                    assert_eq!(path.score, global_score(q, t, *costs));
                    found += 1;
                }
            }
        }
    }
    assert!(found > 300, "{found}");
}

#[test]
fn no_cut_keeps_the_usual_path() {
    if !SIMD { return; }
    let mut r = Random::new(11);
    let q = r.word(3000, b"ACGT");
    let t = r.word(3000, b"ACGT");
    for &costs in &TARIFFS[..2] {
        let on = Rule { work: 1, start: 0, ..Rule::USUAL };
        let mut new = aligner(costs, on);
        assert!(pieces(&mut new, &q, &t).is_none());
        assert_eq!(new.align(&q, &t, Mode::Global), aligner(costs, NEVER).align(&q, &t, Mode::Global));
        check_global(&mut new, &q, &t, costs);
    }
}

// Found by the campaign above. The rule has no room to spare.
#[test]
fn a_larger_credit_or_smaller_threshold_is_wrong() {
    if !SIMD { return; }
    let cases = [
        (1, 1, 3, Costs { mismatch: 3, gaps: &[(3, 1)] }, "TATAGT", "TAAGTTACT"),
        (1, 0, 3, Costs { mismatch: 4, gaps: &[(6, 2)] }, "AAGATAATTTGCTGC", "AAAATTGC"),
        (1, 0, 2, Costs { mismatch: 5, gaps: &[(1, 1), (9, 4)] }, "CGATCCAA", "CGATCA"),
        (1, 0, 3, Costs { mismatch: 1, gaps: &[(1, 2)] }, "CGATCG", "CGATCTCGG"),
        (0, 1, 2, Costs { mismatch: 12, gaps: &[(1, 2)] }, "TCGT", "TTCCGT"),
        (0, 1, 2, Costs { mismatch: 4, gaps: &[(2, 2)] }, "CCGGTGAG", "CGTGAG"),
    ];
    for (credit, slack, word, Costs { mismatch, gaps }, q, t) in cases {
        for (q, t, listed) in [(q, t, true), (t, q, false)] {
            let s = Small { word, levels: 1, careful: true, q: q.into(), t: t.into(), mismatch, gaps: gaps.to_vec() };
            // The shorter input is split. Swapping equal lengths can hide the flaw.
            if listed || q.len() != t.len() {
                assert_eq!(try_small(&s, credit, slack).map(|(_, right)| right), Some(false), "{q} {t}");
            }
            assert!(try_small(&s, 0, 0).is_none_or(|(_, right)| right), "{q} {t}");
        }
    }
}

// Found with forgotten words counted as missing. They occur in the other
// input, so a script can match them, and they must earn nothing.
#[test]
fn words_of_a_wrong_turn_earn_no_credit() {
    if !SIMD { return; }
    let cases = [
        (3, 0, Costs { mismatch: 4, gaps: &[(4, 1), (7, 4)] }, "CGTGTATACATTCCCGCGCCTGCAAAACTGAGGTTA", "CGGGTGTACACATTCCCGCGCATCTGCAAAACTGAGGTTA"),
        (4, 2, Costs { mismatch: 6, gaps: &[(6, 3), (12, 3)] }, "GTaGgacatcgaTaCaGATGAgctNGCccaCcaNGTCNggNA", "GTaaGgacatcgTaCaCaGATGAgctNGCccaCGaNGTCNggNA"),
        (3, 1, Costs { mismatch: 6, gaps: &[(6, 2), (29, 3)] }, "CCGATGTGCTTCTAAGGAAAGACGTCGACCATAGAGAACT", "CCGATGTGCTTAGAGATCTAAGAAAAGACGTACCATAGCGACCATTAAAGAACT"),
    ];
    for (word, levels, Costs { mismatch, gaps }, q, t) in cases {
        for careful in [false, true] {
            let s = Small { word, levels, careful, q: q.into(), t: t.into(), mismatch, gaps: gaps.to_vec() };
            assert!(try_small(&s, 0, 0).is_none_or(|(_, right)| right), "{q} {t}");
        }
    }
}

#[test]
fn only_a_caller_with_room_for_the_pieces_can_stop_at_a_split() {
    if !SIMD { return; }
    let q = Random::new(5).word(2048, b"ACGT");
    let mut t = q.clone();
    for i in 0..64 { t[i * 2047 / 63] ^= 1; }
    let costs = Costs { mismatch: 2, gaps: &[(3, 1)] };
    let mut a = aligner(costs, Rule { work: 1, start: 0, ..Rule::USUAL });
    let search = || Search::new(&q, &t, Mode::Global).unwrap();
    let hit = a.solve::<false, false>(&search(), usize::MAX).unwrap().unwrap();
    assert_eq!(hit.score, 128);
    // This input does split if the caller takes responsibility for joining.
    let mut plan = None;
    let hit = a.solve_or_split::<false, false>(&search(), usize::MAX, 0, None, Some(&mut plan));
    assert!(hit.unwrap().is_none());
    let hit = a.assemble::<false>(search(), usize::MAX, plan.unwrap(), None).unwrap().unwrap();
    assert_eq!(hit.score, 128);
    assert_eq!(a.locate(&q, &t, Mode::Global).unwrap().score, 128);
}

#[test]
fn summed_pieces_obey_the_public_limit_before_rescaling() {
    if !SIMD { return; }
    // The shortest admissible rectangle. Each piece fits in 127 units,
    // but the combined price of the 64 substitutions does not.
    let q = Random::new(5).word(2048, b"ACGT");
    let mut t = q.clone();
    for i in 0..64 { t[i * 2047 / 63] ^= 1; }
    let unit = usize::MAX / 127;
    let mut a = Aligner::new(2 * unit, 3 * unit, unit).unwrap();
    assert_eq!(global_score(&q, &t, Costs { mismatch: 2, gaps: &[(3, 1)] }), 128);
    assert!(pieces(&mut a, &q, &t).is_some());
    assert_eq!(a.score_at_most(&q, &t, Mode::Global, usize::MAX), Ok(None));
    use crate::affine::Error::ScoreOverflow;
    assert_eq!(a.score(&q, &t, Mode::Global), Err(ScoreOverflow));
    assert_eq!(a.locate_at_most(&q, &t, Mode::Global, usize::MAX), Ok(None));
    assert_eq!(a.locate(&q, &t, Mode::Global), Err(ScoreOverflow));
    assert_eq!(a.summary_at_most(&q, &t, Mode::Global, usize::MAX), Ok(None));
    assert_eq!(a.summary(&q, &t, Mode::Global), Err(ScoreOverflow));
    assert_eq!(a.align_at_most(&q, &t, Mode::Global, usize::MAX), Ok(None));
    assert_eq!(a.align(&q, &t, Mode::Global), Err(ScoreOverflow));
    t[0] = q[0];
    assert_eq!(a.score(&q, &t, Mode::Global), Ok(126 * unit));
    assert_eq!(a.align(&q, &t, Mode::Global).unwrap().score, 126 * unit);
}

// Lengths on both sides of the least one that is tried in this way.
#[test]
fn one_long_gap_with_a_few_changes_is_exact_at_every_cutoff() {
    if !SIMD { return; }
    let mut random = Random::new(91);
    for i in 0..600 {
        let costs = TARIFFS[i % TARIFFS.len()];
        let mut a = costs.aligner();
        let n = 4 + random.below(160);
        let letters: &[u8] = [&b"ACGT"[..], b"AC"][random.below(2)];
        let q = random.word(n, letters);
        let mut t = q.clone();
        for _ in 0..random.below(5) { let at = random.below(n); t[at] = letters[random.below(letters.len())]; }
        let mut gap = 122 + random.below(12);
        if random.below(3) == 0 { let at = random.below(n); let c = random.word(2, letters); t.splice(at..at, c); gap -= 1; }
        let (at, extra) = (random.below(t.len() + 1), random.word(gap, letters));
        t.splice(at..at, extra);
        for (q, t) in [(&q, &t), (&t, &q)] {
            let path = a.align(q, t, Mode::Global).unwrap();
            assert_eq!(path.score, global_score(q, t, costs), "{q:?} {t:?} {costs:?}");
            replay(q, t, Mode::Global, costs, &path);
            assert_eq!(a.score(q, t, Mode::Global).unwrap(), path.score);
            for k in path.score.saturating_sub(12)..path.score + 90 {
                let hit = a.align_at_most(q, t, Mode::Global, k).unwrap();
                assert_eq!(hit.as_ref(), (k >= path.score).then_some(&path), "{q:?} {t:?} {costs:?} {k}");
            }
        }
    }
}

// Whether the first probe alone settles the score at this cutoff, next to
// a matching suffix and where only a tight cutoff allows it to.
fn settled(a: &Aligner, q: &[u8], t: &[u8], cutoff: usize) -> bool {
    let (x, y) = matching_ends(q, t);
    let search = Search::new(q, t, Mode::Global).unwrap();
    let (u, v) = (&q[x..q.len() - y], &t[x..t.len() - y]);
    let drift = u.len().abs_diff(v.len());
    let model = Model::new(a).unwrap();
    let Some(slack) = cutoff.checked_sub(model.gap(drift) as usize) else { return false };
    y > 0 && !u.is_empty() && !v.is_empty() && slack <= 2 * model.gap(1) as usize
        && (drift > 2 || x + y < u.len().min(v.len()))
        && matches!(a.simple::<false>(&search, model, cutoff, x, u, v), Break(Some(_)))
}

#[test]
fn a_tight_cutoff_settles_a_score_but_never_picks_a_path() {
    let mut random = Random::new(17);
    let mut count = [0; 2];
    let free = Mode::EndsFree { query_prefix: 0, query_suffix: 0, target_prefix: 0, target_suffix: 0 };
    for i in 0..if cfg!(debug_assertions) { 700 } else { 14_000 } {
        let costs = TARIFFS[i % TARIFFS.len()];
        let mut a = costs.aligner();
        let n = 6 + random.below(90);
        let letters: &[u8] = [&b"ACGT"[..], b"AC"][random.below(2)];
        let q = random.word(n, letters);
        let mut t = q.clone();
        let (at, len) = (random.below(n + 1), 1 + random.below(12));
        t.splice(at..at, random.word(len, letters));
        for _ in 0..random.below(4) { let at = random.below(t.len()); t[at] = letters[random.below(letters.len())]; }
        for (q, t) in [(&q, &t), (&t, &q)] {
            let best = global_score(q, t, costs);
            let path = a.align(q, t, Mode::Global).unwrap();
            replay(q, t, Mode::Global, costs, &path);
            count[costs.gaps.len() - 1] += usize::from(settled(&a, q, t, best / a.unit));
            for k in [best.saturating_sub(1), best, best + 1, best + a.unit, best + 2 * costs.gap(1)] {
                let context = || format!("{q:?} {t:?} {costs:?} {k}");
                let score = (k >= best).then_some(best);
                assert_eq!(a.score_at_most(q, t, Mode::Global, k), Ok(score), "{}", context());
                // Pinned ends need no path either.
                let hit = a.locate_at_most(q, t, free, k).unwrap();
                assert_eq!(hit.map(|h| (h.score, h.query, h.target)), score.map(|s| (s, 0..q.len(), 0..t.len())), "{}", context());
                assert_eq!(a.align_at_most(q, t, Mode::Global, k).unwrap().as_ref(), score.map(|_| &path), "{}", context());
            }
        }
    }
    assert!(count.iter().all(|&c| c > 100), "{count:?}");
}

#[test]
fn successful_cutoffs_keep_the_unbounded_script() {
    if !SIMD { return; }
    let trials = std::env::var("CUTOFF_TRIALS").map_or(if cfg!(debug_assertions) { 40 } else { 2000 }, |v| v.parse().unwrap());
    let first = std::env::var("CUTOFF_SEED").map_or(0, |v| v.parse::<usize>().unwrap());
    for seed in first..first + trials {
        let mut r = Random::new(seed);
        // From few errors to many. The solver may depend on the estimated
        // price, but not on the cutoff.
        let (least, every) = [(3000, 100), (500, 30), (80, 12), (500, 100), (150, 40), (800, 300), (2000, 1000)][seed % 7];
        let n = least + r.below(2 * least);
        let (q, t) = r.pair(n, every, 30);
        // Strips take the first two prices, cuts take them all.
        let costs = TARIFFS[if r.below(2) == 0 { r.below(2) } else { r.below(TARIFFS.len()) }];
        let mut a = costs.aligner();
        let path = a.align(&q, &t, Mode::Global).unwrap();
        let summary = replay(&q, &t, Mode::Global, costs, &path);
        let limited = a.align_at_most(&q, &t, Mode::Global, path.score).unwrap().unwrap();
        assert_eq!(limited, path, "seed {seed}");
        assert_eq!(a.summary_at_most(&q, &t, Mode::Global, path.score + 1), Ok(Some(summary)));
        assert_eq!(a.align_at_most(&q, &t, Mode::Global, path.score + a.unit), Ok(Some(path.clone())));
        if path.score != 0 {
            assert_eq!(a.align_at_most(&q, &t, Mode::Global, path.score - 1), Ok(None));
        }
        assert_eq!(a.align(&q, &t, Mode::Global), Ok(path));
    }
}

// A whole-gap table prices every possible gap length, including dominated
// pieces, without a wavefront, clipped costs, or an affine recurrence.
#[test]
fn full_table_at_production_word_lengths() {
    use crate::affine::tests::oracle::optimum;
    if !SIMD { return; }
    let prices = [
        TARIFFS[0], TARIFFS[1], TARIFFS[3],
        Costs { mismatch: 12, gaps: &[(18, 3), (24, 6)] },
        Costs { mismatch: 8, gaps: &[(0, 3), (8, 1)] },
        Costs { mismatch: usize::MAX, gaps: &[(3, 1)] },
    ];
    let mut r = Random::new(127);
    for k in 8..=15 {
        let mut found = 0;
        for costs in prices {
            let rule = Rule { word: k, least: 0, work: 1, start: 0, weigh: 0, again: 0, levels: 2, careful: true, credit: 0, slack: 0 };
            let mut a = aligner(costs, rule);
            let q = r.word(6 * k, b"\x00\x02\x04\xff");
            let mut t = q.clone();
            t[k + 1] ^= 1; // projected match with a literal difference
            t.insert(3 * k, 0x80);
            for (q, t) in [(&q, &t), (&t, &q), (&q, &q)] {
                let expected = optimum(q, t, Mode::Global, costs).unwrap().score;
                if let Some((_, path)) = joined(&mut a, q, t) {
                    replay(q, t, Mode::Global, costs, &path);
                    assert_eq!(path.score, expected, "k={k}, {costs:?}");
                    found += 1;
                }
            }
        }
        assert!(found >= 8, "k={k}, {found}");

        // The credit-plus-one mutant must also be caught at *each* k.
        // The unshifted path substitutes twice, the forced shift opens two gaps.
        let q = [vec![b'A'; k], vec![b'C'], vec![b'G'; k - 1]].concat();
        let t = [vec![b'C'], vec![b'A'; k], vec![b'G'; k - 1]].concat();
        let costs = Costs { mismatch: 1, gaps: &[(1, 1)] };
        assert_eq!(optimum(&q, &t, Mode::Global, costs).unwrap().score, 2);
        let small = Small { word: k, levels: 1, careful: true, q, t, mismatch: 1, gaps: costs.gaps.to_vec() };
        assert_eq!(try_small(&small, 1, 1).map(|(_, right)| right), Some(false), "k={k}");
        assert!(try_small(&small, 0, 0).is_none_or(|(_, right)| right), "k={k}");
    }
}

#[test]
#[ignore = "full rectangular scalar DP on thousands of larger pairs"]
fn production_word_campaign() {
    if !SIMD { return; }
    let trials = std::env::var("CUT_TRIALS").map_or(1024, |v| v.parse().unwrap());
    let next = AtomicUsize::new(0);
    let found: [AtomicUsize; 8] = std::array::from_fn(|_| AtomicUsize::new(0));
    let large = AtomicUsize::new(0);
    std::thread::scope(|scope| for _ in 0..6 {
        scope.spawn(|| loop {
            let seed = next.fetch_add(1, Relaxed);
            if seed >= trials { break; }
            let word = 8 + seed % 8;
            let mut r = Random::new(seed + 2_000_000);
            let big = (seed / 8).is_multiple_of(20);
            let n = if big { 2048 + r.below(2048) } else { 8 * word + r.below(256) };
            let every = [12, 25, 60, 100][r.below(4)];
            let (q, t) = r.pair(n, every, 30);
            let mut s = small(seed + 3_000_000);
            s.word = word;
            s.q = q;
            s.t = t;
            if let Some((_, right)) = try_small(&s, 0, 0) {
                assert!(right, "seed {seed}, k={word}");
                found[word - 8].fetch_add(1, Relaxed);
                large.fetch_add(usize::from(big), Relaxed);
            }
        });
    });
    let counts = found.map(AtomicUsize::into_inner);
    println!("{trials} trials, {} cut-positive by k=8..15: {counts:?}, {} on large trials",
        counts.iter().sum::<usize>(), large.into_inner());
    assert!(counts.into_iter().all(|n| n > 0));
}

#[test]
fn noisy_pairs_may_go_to_a_strip_first() {
    if !SIMD { return; }
    use super::{Break, Continue, Path};
    let costs = TARIFFS[1];
    let mut old = aligner(costs, NEVER);
    let mut a = costs.aligner();
    let model = Model::new(&a).unwrap();
    let mut seen = [0; 3];
    let trials = if cfg!(debug_assertions) { 6 } else { 48 };
    for seed in 0..trials {
        let mut r = Random::new(seed);
        // From 2.5% to 5% events. A strip declines the long repeat.
        let (rate, repeated) = (25 + 5 * (seed % 6), seed % 8 == 7);
        let n = 13_000 + r.below(4000);
        let mut q = r.word(n, b"ACGT");
        if repeated { q[1200..2700].fill(b'G'); }
        // Runs of up to four cost more than their few missing words.
        let (mut t, mut i) = (Vec::new(), 0);
        while i < n {
            match if r.below(1000) < rate { r.below(3) } else { 3 } {
                0 => { let len = 1 + r.below(4); t.extend(r.word(len, b"NRYK")); i += len; }
                1 => { let len = 1 + r.below(4); t.extend(r.word(len, b"ACGT")); }
                2 => i += 1 + r.below(4),
                _ => { t.push(q[i]); i += 1; }
            }
        }
        let price = old.score(&q, &t, Mode::Global).unwrap();
        for (s, l) in [(&q, &t), (&t, &q)] {
            let mut plan = None;
            let kind = match a.split::<true>(model, (s, l), (0, 0), price, price, &mut plan) {
                Break(Ok(Some(hit))) => {
                    assert!(!repeated && plan.is_none() && matches!(hit.path, Path::Grid { .. }));
                    assert_eq!(hit.score, price);
                    // The same decision, then a miss.
                    assert!(matches!(a.split::<true>(model, (s, l), (0, 0), price - 1, price, &mut plan), Break(Ok(None))));
                    assert!(plan.is_none());
                    0
                }
                Break(Ok(None)) => { assert!(plan.is_some()); 1 }
                Continue(()) => { assert!(plan.is_none()); 2 }
                Break(Err(e)) => panic!("{e}"),
            };
            seen[kind] += 1;
            // The price alone follows the same plan and keeps no path.
            let mut plan = None;
            match a.split::<false>(model, (s, l), (0, 0), price, price, &mut plan) {
                Break(Ok(Some(hit))) => assert!(kind == 0 && plan.is_none() && hit.score == price),
                Break(Ok(None)) => assert!(kind == 1 && plan.is_some()),
                Continue(()) => assert!(kind == 2 && plan.is_none()),
                Break(Err(e)) => panic!("{e}"),
            }
            let mode = Mode::Global;
            assert_eq!(a.align_at_most(s, l, mode, price - 1), Ok(None));
            let path = a.align(s, l, mode).unwrap();
            assert_eq!(path.score, price);
            let summary = replay(s, l, mode, costs, &path);
            assert_eq!(a.score_at_most(s, l, mode, price - 1), Ok(None));
            assert_eq!(a.score(s, l, mode), Ok(price));
            assert_eq!(a.summary_at_most(s, l, mode, price), Ok(Some(summary)));
            assert_eq!(a.align_at_most(s, l, mode, price), Ok(Some(path)));
        }
    }
    if !cfg!(debug_assertions) {
        assert!(seen[0] > 5 && seen[1] > 5 && seen[2] > 5, "{seen:?}");
    }
}

#[test]
fn a_long_piece_need_not_double_later_trace_rows() {
    use super::{Node, Pieces};
    use crate::affine::compute::TraceRows;
    let costs = TARIFFS[1];
    let mut a = costs.aligner();
    let split = 513;
    let n = split + i16::MAX as usize;
    let q = Random::new(13).word(n, b"ACGT");
    let mut t = q.clone();
    // No '!' occurs in q. A gap touching r of them costs at
    // least 4r, so these eight substitutions attain the optimum.
    for i in [0, 101, 500, 568, 1024, 8123, 20315, n - 1] { t[i] = b'!'; }
    for (q, t) in [(&q, &t), (&t, &q)] {
        let make = || {
            let mut cuts = vec![Node::default(); 3];
            cuts[1].at = [split; 2];
            cuts[1].sum = 12;
            cuts[2].at = [n; 2];
            cuts[2].sum = 32;
            Pieces { cuts, flip: false, prefix: 0, suffix: 0, score: 0, matches: 0 }
        };
        // Begin with a promoted workspace. The right child runs
        // first. Only the left child can return to compact rows.
        let _ = a.workspace.scratch.sparse(n);
        assert!(matches!(a.workspace.history(), TraceRows::Wide(_)));
        let search = || Search::new(q, t, Mode::Global).unwrap();
        assert!(a.assemble::<true>(search(), 31, make(), None).unwrap().is_none());
        let mut runs = Vec::new();
        let hit = a.assemble::<true>(search(), 32, make(), Some(&mut runs)).unwrap().unwrap();
        let s = a.trace(q, t, hit, None).unwrap();
        runs.reverse();
        assert_eq!((s.score, s.matches), (32, n - 8));
        let path = Alignment { score: 32, query: 0..n, target: 0..n, runs };
        assert_eq!(replay(q, t, Mode::Global, costs, &path), s);
        assert!(matches!(a.workspace.history(), TraceRows::Compact(_)));
    }
}
