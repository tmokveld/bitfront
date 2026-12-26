//! Places that some optimal global script passes without an open gap.
//!
//! A script that avoids a word of the known one damages every word between
//! its neighbouring contacts, at `Model::disruption` each. If the known
//! script is no dearer for every such pair around a word, it can replace the
//! detour, and the word is a safe cut. The argument is written out in
//! docs/proofs/contacts.md. It is not machine-checked.

use super::{Decline, MAX_SPAN, Model, Workspace, anchors::{Chain, NOWHERE}, strip::costly};

/// When to look for cuts. Only tests change these, also to break the rule.
#[derive(Clone, Copy)]
pub(in crate::affine) struct Rule {
    /// Letters per word, or zero to choose by length.
    pub word: usize,
    /// Least length of the longer input worth a search, for two gap pieces.
    pub least: usize,
    /// Search if the estimated price squared is at least this many times
    /// the longer input, in units of an extension.
    pub work: usize,
    /// Letters that take as long as the fixed costs of a search.
    pub start: usize,
    /// Up to this length compare the price with the credit of all words
    /// first. A failed search would cost much of what a good one saves.
    pub weigh: usize,
    /// Shortest piece worth a search with its own words.
    pub again: usize,
    /// How often to search the pieces of a piece.
    pub levels: usize,
    /// Never give up early, and price every stretch in a corridor.
    pub careful: bool,
    /// Added to the credit of each damaged word. Anything above zero is wrong.
    pub credit: i64,
    /// Taken from the threshold. Anything above zero is wrong.
    pub slack: i64,
}

impl Rule {
    /// Is a pair long enough? One table settles a short pair, and with a
    /// single gap piece it is faster. A long gap makes up for a short side.
    pub fn fits(&self, model: Model, shorter: usize, longer: usize) -> bool {
        let least = if model.dual() { self.least } else { self.least * 8 / 5 };
        longer >= least && shorter >= self.least * 2 / 5
    }

    // Chance repeats of a word should be rare in the longer input.
    fn length(&self, longer: usize) -> usize {
        if self.word != 0 { self.word } else { (longer.ilog2() as usize / 2 + 3).clamp(7, 15) }
    }

    /// Does a script cost too much for the words to make up for it? No path
    /// avoids the drift, and some credit has to be left over.
    pub fn hopeless(&self, model: Model, shorter: usize, longer: usize, price: usize) -> bool {
        let excess = price.saturating_sub((longer - shorter) * model.extend());
        longer <= self.weigh && 6 * excess > 5 * model.disruption() * (shorter / self.length(longer))
    }

    /// From which price is a pair worth a search for cuts?
    pub fn enough(&self, model: Model, longer: usize) -> usize {
        let square = (longer + self.start).saturating_mul(self.work * model.extend());
        let root = square.isqrt();
        root + usize::from(root * root < square)
    }

    pub const USUAL: Self = Self {
        word: 0, least: 320, work: 2, start: 2000, weigh: 2048, again: 256, levels: 3, careful: false, credit: 0, slack: 0,
    };
}

#[derive(Clone, Copy, Default)]
pub(in crate::affine) struct Node {
    /// Offsets in the shorter and the longer input.
    pub at: [usize; 2],
    /// Price of the known scripts up to here.
    pub sum: i64,
}

// Words of the chain in a row on one diagonal. They match end to end, so
// their middles are nodes at one price.
#[derive(Clone, Copy)]
struct Stretch {
    /// The first of them.
    node: Node,
    words: usize,
    /// Its price less the credit so far and the drift, P in the rule. P
    /// falls by the charge from each word to the next.
    rest: i64,
    /// The largest P of any later node.
    later: i64,
}

/// What a search for cuts came to.
pub(in crate::affine) enum Plan {
    /// No cut, or none worth looking for.
    None,
    /// The whole pair at this price, with its trace still in the workspace.
    Solved(usize),
    /// Solve these pieces. The query is the longer input if `flip` is set.
    Pieces { cuts: Vec<Node>, flip: bool },
}

#[derive(Default)]
pub(super) struct Words {
    chain: Chain,
    stretches: Vec<Stretch>,
}

impl Workspace {
    /// Look for safe cuts, or solve the pair at once where that is likely
    /// to take less time than its pieces. With a `strip` to fall back on,
    /// leave noisy pairs to it as early as possible.
    pub(in crate::affine) fn plan<const TRACE: bool>(
        &mut self, model: Model, q: &[u8], t: &[u8], rule: Rule, strip: bool,
    ) -> Result<Plan, Decline> {
        let flip = q.len() > t.len();
        let (s, l) = if flip { (t, q) } else { (q, t) };
        let Some(coarse) = self.cuts(model, s, l, rule, strip)? else { return Ok(Plan::None) };
        // Refining cannot save a plan this expensive.
        let early = strip && costly(model, &coarse, 512);
        if early && let Some(price) = self.whole::<TRACE>(model, q, t, &coarse)? { return Ok(Plan::Solved(price)); }
        let cuts = self.refine(model, s, l, rule, coarse, rule.levels)?;
        if strip && !early && costly(model, &cuts, 256)
            && let Some(price) = self.whole::<TRACE>(model, q, t, &cuts)?
        {
            return Ok(Plan::Solved(price));
        }
        Ok(Plan::Pieces { cuts, flip })
    }

    // A piece is a global problem of its own. Words that repeat in the
    // whole input are often unique there, and shorter ones suffice.
    fn refine(
        &mut self, model: Model, s: &[u8], l: &[u8], rule: Rule, coarse: Vec<Node>, levels: usize,
    ) -> Result<Vec<Node>, Decline> {
        if levels == 0 { return Ok(coarse); }
        let mut cuts = Vec::new();
        cuts.try_reserve(coarse.len())?;
        cuts.push(coarse[0]);
        for (k, piece) in coarse.windows(2).enumerate() {
            let [from, to] = [piece[0], piece[1]];
            let [i, j] = [0, 1].map(|k| from.at[k]..to.at[k]);
            let (a, b) = (&s[i.clone()], &l[j.clone()]);
            let base = cuts[cuts.len() - 1].sum;
            let price = to.sum - from.sum;
            // The shorter side can change.
            let swap = a.len() > b.len();
            let (a, b) = if swap { (b, a) } else { (a, b) };
            // Nearly the same words would give nearly the same cuts.
            if a.len() >= rule.again && 4 * a.len() <= 3 * s.len()
                && price as usize >= (Rule { start: 0, ..rule }).enough(model, 4 * b.len())
                && let Some(inner) = self.cuts(model, a, b, rule, false)?
            {
                let inner = self.refine(model, a, b, rule, inner, levels - 1)?;
                cuts.try_reserve(inner.len() + coarse.len() - k)?;
                cuts.extend(inner[1..].iter().map(|c| {
                    let [x, y] = if swap { [c.at[1], c.at[0]] } else { c.at };
                    Node { at: [i.start + x, j.start + y], sum: base + c.sum }
                }));
            } else {
                cuts.push(Node { sum: base + price, ..to });
            }
        }
        Ok(cuts)
    }

    // Safe cuts between two inputs, `s` the shorter, with both corners. The
    // first and last node are the corners. None if there is no cut.
    fn cuts(
        &mut self, model: Model, s: &[u8], l: &[u8], rule: Rule, strip: bool,
    ) -> Result<Option<Vec<Node>>, Decline> {
        let (n, m) = (s.len(), l.len());
        // In particular no position or word number can equal either u32
        // sentinel. Guard the test entry point as well as adaptive dispatch.
        if n < 4 || n > m || n.saturating_add(m) > MAX_SPAN { return Ok(None); }
        let charge = model.disruption() as i64 + rule.credit;
        let k = rule.length(m);
        if model.disruption() == 0 || !(2..=16).contains(&k) || n < 2 * k { return Ok(None); }
        let mut words = std::mem::take(&mut self.words);
        let found = (|| {
            // Very few unique hits means either repeats or too much
            // damage. Avoid pricing long stretches on a failed probe.
            let least = if rule.careful { 1 } else { (n / k).div_ceil(3).max(1) };
            if !words.chain.find(s, l, k, least)? { return Ok(None); }
            // With two in five words missing, cuts rarely pay. A strip is
            // faster from about 4% events, close to 3% missing words per
            // letter. This abandons the probe, never the alignment.
            let missing = words.chain.places.iter().filter(|&&p| p == NOWHERE).count();
            let most = if strip { 40.min(3 * k) } else { 40 };
            if !rule.careful && 100 * missing > most * words.chain.places.len() { return Ok(None); }
            // A wrong turn makes the known script expensive, and that blocks
            // the cuts far around it.
            words.chain.for_cuts(model, k, m - n)?;
            if words.chain.tails.len() < least { return Ok(None); }
            self.certify_cuts(model, s, l, rule, charge, k, &mut words)
        })();
        if words.stretches.capacity() > super::RETAIN / size_of::<Stretch>() { words.stretches = Vec::new(); }
        self.words = words;
        found
    }

    #[allow(clippy::too_many_arguments)]
    fn certify_cuts(
        &mut self, model: Model, s: &[u8], l: &[u8], rule: Rule, charge: i64, k: usize, words: &mut Words,
    ) -> Result<Option<Vec<Node>>, Decline> {
        let (n, m) = (s.len(), l.len());
        let e = model.extend() as i64;
        let Words { chain: Chain { places, tails, .. }, stretches } = words;
        stretches.clear();
        let (mut credit, mut next, mut sum) = (0, 0, 0);
        let mut last = [0, 0];
        let mut step = 0;
        loop {
            let (w, count, at) = if let Some(&w) = tails.get(step) {
                let w = w as usize;
                let place = places[w] as usize;
                let more = tails[step + 1..].iter().zip(&places[w + 1..]).zip(1..);
                let count = 1 + more.take_while(|&((&v, &p), i)| v as usize == w + i && p as usize == place + i * k).count();
                (w, count, [w * k + k / 2, place + k / 2])
            } else {
                (places.len(), 1, [n, m])
            };
            // The far corner is credited like a matched word.
            credit += charge * (places[next..w].iter().filter(|&&p| p == NOWHERE).count() as i64 + 1);
            // The second half of the previous word and the first half of
            // this one match literally. Strip them before pricing. The two
            // words can overlap on the longer input, in which case price
            // the entire interval as before.
            let left = if step == 0 { 0 } else { k - k / 2 };
            let right = if w == places.len() { 0 } else { k / 2 };
            let (left, right) = if left + right <= at[1] - last[1] { (left, right) } else { (0, 0) };
            let a = &s[last[0] + left..at[0] - right];
            let b = &l[last[1] + left..at[1] - right];
            if a != b {
                sum += self.between_words(model, a, b, rule.careful)?;
            }
            let rest = sum - credit - e * (at[1] as i64 - at[0] as i64);
            if stretches.len() == stretches.capacity() { stretches.try_reserve(1)?; }
            stretches.push(Stretch { node: Node { at, sum }, words: count, rest, later: 0 });
            if w == places.len() { break; }
            credit += charge * (count - 1) as i64;
            last = at.map(|x| x + (count - 1) * k);
            (next, step) = (w + count, step + count);
        }

        // Keep word h if min P_a over a < h is at least max P_b over b > h,
        // plus the charge.
        let threshold = charge - rule.slack;
        let mut later = i64::MIN / 2;
        for x in stretches.iter_mut().rev() {
            x.later = later;
            later = later.max(x.rest);
        }
        let mut cuts = Vec::new();
        cuts.try_reserve(2)?;
        cuts.push(Node::default());
        let mut before = 0;
        for x in &stretches[..stretches.len() - 1] {
            let end = x.words as i64 - 1;
            if before >= x.later + threshold {
                // Compare the next word with those before the stretch, and
                // the previous word with those after it. Its cuts are then
                // the words from `lo` to `hi`.
                let lo = (-1 - (before - x.rest - threshold).div_euclid(charge)).clamp(0, end);
                let hi = (1 + (x.rest - x.later - threshold).div_euclid(charge)).clamp(0, end);
                for i in [lo, hi] {
                    if lo > hi { break; }
                    let node = Node { at: x.node.at.map(|at| at + i as usize * k), ..x.node };
                    // Several free pieces in a row form one exact run.
                    // Keep both ends and omit the interior boundaries.
                    let len = cuts.len();
                    if len >= 2 && cuts[len - 2].sum == node.sum {
                        cuts[len - 1] = node;
                    } else if cuts[len - 1].at != node.at {
                        cuts.try_reserve(2)?; // Keep a place for the far corner.
                        cuts.push(node);
                    }
                }
            }
            before = before.min(x.rest - end * charge);
        }
        if cuts.len() == 1 { return Ok(None); }
        cuts.push(Node { at: [n, m], sum });
        Ok(Some(cuts))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::affine::{Aligner, Gap};

    #[test]
    fn adjacent_free_pieces_collapse_to_one_run() {
        if !super::super::SIMD { return; }
        let mut ws = Workspace::default();
        let model = Model::new(&Aligner::new(4, 6, 2).unwrap()).unwrap();
        let q = b"ACGTACTGTCGACAGGGCATTACGTAGCACTGTACC";
        let rule = Rule { word: 6, careful: true, ..Rule::USUAL };
        let cuts = ws.cuts(model, q, q, rule, false).unwrap().unwrap();
        assert!(ws.words.chain.tails.len() >= 3);
        assert_eq!(cuts.len(), 3); // The two corners and the last unique word.
        assert!(cuts.iter().all(|c| c.sum == 0 && c.at[0] == c.at[1]));
        assert!(ws.symbols.is_empty() && ws.edges.is_empty());
    }

    // The rule for one word at a time, as it is written above.
    fn by_words(
        ws: &mut Workspace, model: Model, s: &[u8], l: &[u8], rule: Rule, k: usize, words: &Words,
    ) -> Option<Vec<Node>> {
        let charge = model.disruption() as i64 + rule.credit;
        let e = model.extend() as i64;
        let Chain { places, tails, .. } = &words.chain;
        let missing = |range: std::ops::Range<usize>| places[range].iter().filter(|&&p| p == NOWHERE).count() as i64;
        let mut nodes = vec![(Node::default(), 0)];
        let (mut credit, mut sum, mut next, mut last) = (0, 0, 0, [0, 0]);
        let ends = tails.iter().map(|&w| w as usize).chain([places.len()]);
        for (step, w) in ends.enumerate() {
            let corner = w == places.len();
            let at = if corner { [s.len(), l.len()] } else { [w * k + k / 2, places[w] as usize + k / 2] };
            credit += charge * (missing(next..w) + 1);
            if step == 0 || corner || w != next || at[1] - last[1] != k {
                let left = if step == 0 { 0 } else { k - k / 2 };
                let right = if corner { 0 } else { k / 2 };
                let (left, right) = if left + right <= at[1] - last[1] { (left, right) } else { (0, 0) };
                let (a, b) = (&s[last[0] + left..at[0] - right], &l[last[1] + left..at[1] - right]);
                if a != b { sum += ws.between_words(model, a, b, rule.careful).unwrap(); }
            }
            nodes.push((Node { at, sum }, sum - credit - e * (at[1] as i64 - at[0] as i64)));
            (next, last) = (w + 1, at);
        }
        let mut cuts = vec![nodes[0].0];
        for h in 1..nodes.len() - 1 {
            let before = nodes[..h].iter().map(|x| x.1).min().unwrap();
            let after = nodes[h + 1..].iter().map(|x| x.1).max().unwrap();
            if before < after + charge - rule.slack { continue; }
            let len = cuts.len();
            if len >= 2 && cuts[len - 2].sum == nodes[h].0.sum { cuts[len - 1] = nodes[h].0; } else { cuts.push(nodes[h].0); }
        }
        if cuts.len() == 1 { return None; }
        cuts.push(nodes[nodes.len() - 1].0);
        Some(cuts)
    }

    #[test]
    fn stretches_have_the_cuts_of_their_words() {
        if !super::super::SIMD { return; }
        let mut state = 6151u64;
        let mut below = |n: u64| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) % n
        };
        let models = [
            Aligner::new(4, 6, 2).unwrap(),
            Aligner::new(3, 1, 2).unwrap(),
            Aligner::two_piece(4, Gap { open: 4, extend: 2 }, Gap { open: 24, extend: 1 }).unwrap(),
        ].map(|a| Model::new(&a).unwrap());
        let mut ws = Workspace::default();
        let (mut found, mut inner) = (0, 0);
        for round in 0..1500 {
            let n = 60 + below(500);
            let s: Vec<_> = (0..n).map(|_| b"ACGT"[below(4) as usize]).collect();
            let rate = [0, 2, 5, 12, 40][below(5) as usize];
            let mut l = Vec::new();
            for &x in &s {
                match below(1000) {
                    r if r < rate * 6 => l.push(b"ACGT"[below(4) as usize]),
                    r if r < rate * 8 => {}
                    r if r < rate * 10 => l.extend([x, b"ACGT"[below(4) as usize]]),
                    _ => l.push(x),
                }
            }
            if below(4) == 0 { l.splice(20..20, (0..below(90)).map(|i| b"ACGT"[i as usize % 3])); }
            let (s, l) = if s.len() <= l.len() { (s, l) } else { (l, s) };
            let k = 5 + below(6) as usize;
            let (credit, slack) = [(0, 0), (0, 0), (2, 0), (0, 3), (0, 9)][below(5) as usize];
            let rule = Rule { word: k, careful: below(2) == 0, credit, slack, ..Rule::USUAL };
            let cuts = ws.cuts(models[round % 3], &s, &l, rule, false).unwrap();
            // Without the early exits for poor words, which come before.
            if !rule.careful && cuts.is_none() { continue; }
            let words = std::mem::take(&mut ws.words);
            if words.chain.tails.is_empty() { continue; }
            let expected = by_words(&mut ws, models[round % 3], &s, &l, rule, k, &words);
            let list = |cuts: &Option<Vec<Node>>| cuts.as_ref().map(|c| c.iter().map(|c| (c.at, c.sum)).collect::<Vec<_>>());
            assert_eq!(list(&cuts), list(&expected), "round {round}");
            found += usize::from(cuts.is_some());
            inner += usize::from(words.stretches.iter().any(|x| x.words > 2 && cuts.iter().flatten().any(|c| {
                c.at[1] > x.node.at[1] && c.at[1] < x.node.at[1] + (x.words - 1) * k && c.at[0] + x.node.at[1] == c.at[1] + x.node.at[0]
            })));
        }
        assert!(found > 500 && inner > 50, "{found} {inner}");
    }

    #[test]
    fn overlapping_target_words_do_not_lose_two_halves() {
        if !super::super::SIMD { return; }
        let mut ws = Workspace::default();
        let model = Model::new(&Aligner::new(12, 6, 2).unwrap()).unwrap();
        // The second word is worth more than the way there and back.
        for k in 4..=15 {
            let mut t = b"ACGTACGTTTGGAACA"[..k + 1].to_vec();
            let s = [&t[..k], &t[1..]].concat();
            t.resize(s.len(), b'T');
            for careful in [false, true] {
                let rule = Rule { word: k, careful, ..Rule::USUAL };
                // The two centres in t are only one position apart.
                assert!(ws.cuts(model, &s, &t, rule, false).unwrap().is_none());
                assert_eq!(ws.words.chain.places, [0, 1]);
                assert_eq!(ws.words.chain.tails, [0, 1]);
            }
        }
    }

    #[test]
    fn credit_is_in_common_units_even_with_a_dominated_piece() {
        let a = Aligner::two_piece(12, Gap { open: 24, extend: 6 }, Gap { open: 18, extend: 3 }).unwrap();
        let b = Aligner::two_piece(12, Gap { open: 18, extend: 3 }, Gap { open: 24, extend: 6 }).unwrap();
        for aligner in [a, b] {
            let model = Model::new(&aligner).unwrap();
            assert_eq!(aligner.unit, 3);
            assert_eq!(model.disruption(), 4);
            assert_eq!(model.gap(1), 7);
            assert_eq!(model.extend(), 1);
        }
        let mut ws = Workspace::default();
        let no_charge = Model::new(&Aligner::new(2, 0, 1).unwrap()).unwrap();
        let model = Model::new(&Aligner::new(2, 3, 1).unwrap()).unwrap();
        assert!(ws.cuts(no_charge, &[0; 32], &[0; 32], Rule::USUAL, false).unwrap().is_none());
        assert!(ws.cuts(model, &[], &[], Rule::USUAL, false).unwrap().is_none());
        for word in [1, 17, usize::MAX] {
            assert!(ws.cuts(model, &[0; 32], &[0; 32], Rule { word, ..Rule::USUAL }, false).unwrap().is_none());
        }
    }
}
