//! Solve a long global pair piece by piece between safe cuts. No gap is
//! open at a cut, so the prices add up and the scripts join.

use super::{Aligner, Error, Flanks, Goal, Hit, Path, Search, near::LONG, proof::changes};
use crate::affine::grid::{self, Model, Node, Plan, Rule};
use crate::affine::Mode;
use crate::alignment::push_run;
use crate::wavefront::matching_ends;
use crate::{Op, Run};
use std::ops::{ControlFlow::{self, Break, Continue}, Range};

/// Least number of matching letters at both ends together to try `near`.
pub(super) const ENDS: usize = 32;

/// What is left between cuts, last piece first, and what is done. This is
/// not an answer. Only a caller that passes room for it can receive it.
pub(super) struct Pieces {
    /// Both corners and the cuts in between, within the matching flanks.
    cuts: Vec<Node>,
    /// The query is the longer input.
    flip: bool,
    prefix: usize,
    suffix: usize,
    score: usize,
    matches: usize,
}

type Piece = ([Range<usize>; 2], usize);

impl Pieces {
    fn matched(&mut self, len: usize, runs: Option<&mut Vec<Run>>) -> Result<(), Error> {
        self.matches += len;
        if let Some(out) = runs { push_run(out, Op::Match, len).map_err(|_| Error::InputTooLong)?; }
        Ok(())
    }

    // The next piece that costs anything and the price of a known script.
    // A free one is a matched stretch.
    fn next(&mut self, mut runs: Option<&mut Vec<Run>>) -> Result<Option<Piece>, Error> {
        while let Some(to) = self.cuts.pop() {
            let Some(from) = self.cuts.last() else { break };
            if from.sum == to.sum {
                debug_assert_eq!(to.at[0] - from.at[0], to.at[1] - from.at[1]);
                self.matched(to.at[0] - from.at[0], runs.as_deref_mut())?;
                continue;
            }
            let [s, l] = [0, 1].map(|k| self.prefix + from.at[k]..self.prefix + to.at[k]);
            return Ok(Some((if self.flip { [l, s] } else { [s, l] }, (to.sum - from.sum) as usize)));
        }
        Ok(None)
    }
}

impl Aligner {
    fn rule(&self) -> Rule {
        #[cfg(test)]
        return self.rule;
        #[cfg(not(test))]
        Rule::USUAL
    }

    /// The least price at which `split` looks for cuts, if it ever does.
    pub(super) fn enough(&self, model: Model, n: usize, m: usize) -> usize {
        let rule = self.rule();
        if rule.fits(model, n.min(m), n.max(m)) { rule.enough(model, n.max(m)) } else { usize::MAX }
    }

    /// The price from which a forecast can stop, because it has decided
    /// for a search. A short pair needs the whole price.
    pub(super) fn decisive(&self, model: Model, n: usize, m: usize) -> usize {
        if n.max(m) <= self.rule().weigh { usize::MAX } else { self.enough(model, n, m) }
    }

    /// Look for cuts before a solver whose work grows as the square of the
    /// estimated price. Clean pairs finish sooner than a search for words.
    /// Like the forecasts this only picks a solver. A break without an
    /// answer or an error has left the pieces in `plan`.
    pub(super) fn split<const TRACE: bool>(
        &mut self, model: Model, (q, t): (&[u8], &[u8]), (prefix, suffix): Flanks,
        cutoff: usize, estimate: usize, plan: &mut Option<Pieces>,
    ) -> ControlFlow<Result<Option<Hit>, Error>> {
        let (n, m) = (q.len(), t.len());
        let rule = self.rule();
        // A successful cutoff must not change traceback ties. For score
        // and location alone a small budget can favour a single search.
        let price = if TRACE { estimate } else { estimate.min(cutoff) };
        if price < self.enough(model, n, m) || rule.hopeless(model, n.min(m), n.max(m), price) { return Continue(()); }
        let strip = grid::rivals(model, n, m);
        match self.workspace.grid.plan::<TRACE>(model, q, t, rule, strip) {
            Ok(Plan::None) => Continue(()),
            Ok(Plan::Solved(score)) => {
                if score > cutoff { self.workspace.grid.release(); return Break(Ok(None)); }
                Break(Ok(Some(Hit::global_grid::<TRACE>(score, model, (n, m), (prefix, suffix)))))
            }
            Ok(Plan::Pieces { cuts, flip }) => {
                *plan = Some(Pieces { cuts, flip, prefix, suffix, score: 0, matches: 0 });
                Break(Ok(None))
            }
            Err(reason) => super::adaptive::declined::<TRACE>(reason),
        }
    }

    // The one search that may stop at certified cuts, because it goes on
    // to join the pieces. Reverse, pinned and recovery calls cannot.
    #[inline(always)]
    pub(super) fn joined<const TRACE: bool>(
        &mut self, search: Search<'_>, cutoff: usize, runs: Option<&mut Vec<Run>>,
    ) -> Result<Option<Hit>, Error> {
        match self.trivial::<false>(&search, cutoff) {
            Break(hit) => Ok(hit),
            Continue((required, flanks)) => self.join::<TRACE>(search, cutoff, required, flanks, runs),
        }
    }

    #[inline(always)]
    fn join<const TRACE: bool>(
        &mut self, search: Search<'_>, cutoff: usize, required: usize, mut flanks: Option<Flanks>,
        mut runs: Option<&mut Vec<Run>>,
    ) -> Result<Option<Hit>, Error> {
        if search.starts.lo == 0 && search.starts.hi == 0 && search.ends.lo == search.ends.hi {
            if search.query.len() == search.target.len() && let Some(score) = self.substitutions(&search) {
                return Ok((score <= cutoff).then_some(Hit { score, path: Path::Substitutions { start: 0 } }).map(|hit| {
                    if TRACE { hit } else { Hit::wavefront(score, search.query.len(), search.target.len()) }
                }));
            }
            let (query, target) = (search.query, search.target);
            let ends = *flanks.get_or_insert_with(|| matching_ends(query, target));
            let (q, t) = (&query[ends.0..query.len() - ends.1], &target[ends.0..target.len() - ends.1]);
            // One long gap with a few changes is proved at once. So is the
            // score of a few changes close together, unless a longer gap has
            // to be found, and what a tight cutoff decides. A path still needs
            // the usual solver there, or the cutoff could pick another one.
            let drift = q.len().abs_diff(t.len());
            let few = drift >= LONG as usize || (!TRACE && drift <= 2 && ends.0 + ends.1 >= q.len().min(t.len()));
            if let Some(model) = Model::new(self) && (few || cutoff - required <= 2 * model.gap(1) as usize)
                && let Break(hit) = self.simple::<TRACE>(&search, model, cutoff, ends.0, q, t)
                && (few || !TRACE || hit.is_none())
            {
                return Ok(hit);
            }
            // Few matching letters at the ends are a sign of many changes.
            // Then the first call need not even load the code of `near`.
            if ends.0 + ends.1 >= ENDS
                && let Break(hit) = self.near::<TRACE>(&search, cutoff, required, ends, runs.as_deref_mut())
            {
                return Ok(hit?.map(|(score, matches)| if TRACE {
                    Hit { score, path: Path::Joined { matches } }
                } else {
                    Hit::wavefront(score, search.query.len(), search.target.len())
                }));
            }
        }
        self.cut_or_solve::<TRACE>(search, cutoff, required, flanks, runs)
    }

    // Without drift, substitutions win up to the price of two gaps.
    fn substitutions(&self, search: &Search<'_>) -> Option<usize> {
        let most = self.gap_cost(1)?.saturating_mul(2) / self.mismatch;
        Some(changes(search.query, search.target, most)? * self.mismatch)
    }

    /// The other solvers, for a part of a pair.
    pub(super) fn other<const TRACE: bool>(
        &mut self, search: Search<'_>, cutoff: usize, runs: Option<&mut Vec<Run>>,
    ) -> Result<Option<Hit>, Error> {
        match self.trivial::<false>(&search, cutoff) {
            Break(hit) => Ok(hit),
            Continue((required, flanks)) => self.cut_or_solve::<TRACE>(search, cutoff, required, flanks, runs),
        }
    }

    #[inline(always)]
    fn cut_or_solve<const TRACE: bool>(
        &mut self, search: Search<'_>, cutoff: usize, required: usize, flanks: Option<Flanks>,
        runs: Option<&mut Vec<Run>>,
    ) -> Result<Option<Hit>, Error> {
        let mut plan = None;
        let hit = self.solve_or_split::<TRACE, false>(&search, cutoff, required, flanks, Some(&mut plan))?;
        match plan {
            Some(pieces) => self.assemble::<TRACE>(search, cutoff, pieces, runs),
            None => Ok(hit),
        }
    }

    fn assemble<const TRACE: bool>(
        &mut self, whole: Search<'_>, cutoff: usize, mut p: Pieces, mut runs: Option<&mut Vec<Run>>,
    ) -> Result<Option<Hit>, Error> {
        let (query, target) = (whole.query, whole.target);
        let mut wide = false;
        p.matched(p.suffix, runs.as_deref_mut())?;
        while let Some(([a, b], script)) = p.next(runs.as_deref_mut())? {
            if a.len().max(b.len()) >= i16::MAX as usize {
                wide = true;
            } else if TRACE && wide {
                // The previous trace is complete. A wide trial should
                // not double the history of all the smaller pieces.
                self.workspace.scratch.discard_wide();
            }
            let mut search = Search::new(&query[a], &target[b], Mode::Global)?;
            search.script = script;
            if !TRACE { search.goal = Goal::Score; }
            // Even usize::MAX in caller units is a finite normalized budget.
            // A miss in a certified piece is a miss for the whole pair.
            let left = cutoff - p.score;
            let Some(hit) = self.solve::<TRACE, false>(&search, left)? else { return Ok(None) };
            debug_assert!(hit.score <= left.min(script));
            p.score += hit.score;
            if TRACE {
                p.matches += self.trace(search.query, search.target, hit, runs.as_deref_mut())?.matches;
            }
        }
        p.matched(p.prefix, runs)?;
        let score = p.score;
        Ok(Some(if TRACE {
            Hit { score, path: Path::Joined { matches: p.matches } }
        } else {
            Hit::wavefront(score, query.len(), target.len())
        }))
    }
}

#[cfg(test)]
pub(super) mod tests;
