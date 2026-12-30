//! Price-ordered affine wavefront on forced chains of a DAG. A key is
//! (segment, query prefix - local offset, field), never an absolute
//! distance from the source. All work and storage are local to one try.

use super::{Ends, Error, adaptive::{Answer, Request}, reserved, trace::Cursor};
use layout::Layout;
use reach::Reach;
use std::collections::TryReserveError;

mod layout;
mod reach;
#[cfg(test)]
mod tests;

const H: u16 = 0;
// H is shared. An open gap can only extend on its original line.
fn ins(f: usize) -> u16 { 1 + 2 * f as u16 }
fn del(f: usize) -> u16 { 2 + 2 * f as u16 }

#[derive(Clone, Copy)]
pub(super) struct Limits {
    pub price: u16,
    pub probe: Option<u16>,
    pub work: usize,
    pub comparisons: usize,
    pub slots: usize,
    pub queued: usize,
    pub records: usize,
}

impl Limits {
    // A caller's own limit or a second tariff warrants testing every
    // destination. Use the same choice when sizing the diagonal table.
    fn interior<const F: usize>(self) -> bool { F == 5 || self.probe.is_none() }
}

// None of these is a statement about the optimum or the caller's cutoff.
#[derive(Debug, PartialEq, Eq, Clone, Copy)]
pub(crate) enum Stop { Size, Price, Progress, Words, Work, Width, Queue, History, Allocation }

impl From<TryReserveError> for Stop {
    fn from(_: TryReserveError) -> Self { Self::Allocation }
}

impl From<Error> for Stop {
    fn from(_: Error) -> Self { Self::Allocation }
}

fn filled<T: Clone>(len: usize, value: T) -> Result<Vec<T>, Stop> {
    let mut buffer = reserved(len)?;
    buffer.resize(len, value);
    Ok(buffer)
}

#[derive(Clone, Copy)]
struct Event {
    s: u16,
    i: u16,
    j: u16,
    field: u16,
}

struct Queue {
    buckets: Vec<Vec<Event>>,
    mask: usize,
    space: usize,
    work: usize,
    pending: usize,
}

impl Queue {
    fn new(max_fee: u16, l: Limits) -> Result<Self, Stop> {
        // No outstanding price can alias the price being drained.
        let size = (usize::from(max_fee) + 1).next_power_of_two();
        Ok(Self {
            buckets: filled(size, Vec::new())?, mask: size - 1, space: l.queued,
            work: l.work, pending: 0,
        })
    }

    fn send(&mut self, price: u16, event: Event) -> Result<(), Stop> {
        self.work = self.work.checked_sub(1).ok_or(Stop::Work)?;
        let bin = &mut self.buckets[price as usize & self.mask];
        if bin.len() == bin.capacity() {
            let extra = bin.len().max(8).min(self.space);
            if extra == 0 { return Err(Stop::Queue); }
            bin.try_reserve_exact(extra)?;
            self.space = self.space.checked_sub(bin.capacity() - bin.len()).ok_or(Stop::Queue)?;
        }
        bin.push(event);
        self.pending += 1;
        Ok(())
    }

    fn pop(&mut self, price: u16) -> Option<Event> {
        let event = self.buckets[price as usize & self.mask].pop()?;
        self.pending -= 1;
        Some(event)
    }
}

// A complete infix must insert every query byte beyond the longest
// remaining spelling. One nonempty gap is the cheapest way to pay for
// those bytes. This applies to starts only, before any opening is paid.
fn required<const N: usize>(req: Request<'_, N>, price: u16) -> u16 {
    if req.ends.anchored() || N != 1 { return 0; }
    let p = req.prices;
    let open = p.first[0] - p.extend[0];
    // A positive extension bounds the quotient by the trial price.
    let inserts = u128::from(price).saturating_sub(open) / p.extend[0];
    (req.query.len() as u16).saturating_sub(inserts as u16)
}

// Only an insertion can continue an already paid insertion. A
// different line might still be cheaper after a crossover. Test both.
// With positive deficit, first byte plus extensions is bounded by
// 65534 * 4096 after capping fees at one past the trial price.
fn affordable<const N: usize>(
    deficit: u16, left: u16, field: u16, first: [u16; N], extend: [u16; N],
) -> bool {
    deficit == 0 || (0..N).any(|f| {
        let fee = if field == ins(f) { extend[f] } else { first[f] };
        u32::from(fee) + u32::from(deficit - 1) * u32::from(extend[f]) <= u32::from(left)
    })
}

fn collect<const N: usize, const F: usize, const TRACE: bool>(
    req: Request<'_, N>, l: Limits, layout: &Layout<'_>, reach: &mut Reach<'_, F>, minimum: u16,
) -> Result<Option<(usize, usize)>, Stop> {
    // Keep the choice out of the event loop and its local offers.
    if l.interior::<F>() {
        expand::<N, F, TRACE, true>(req, l, layout, reach, minimum)
    } else {
        expand::<N, F, TRACE, false>(req, l, layout, reach, minimum)
    }
}

fn expand<const N: usize, const F: usize, const TRACE: bool, const LOCAL: bool>(
    req: Request<'_, N>, l: Limits, layout: &Layout<'_>, reach: &mut Reach<'_, F>, minimum: u16,
) -> Result<Option<(usize, usize)>, Stop> {
    let Request { dag, query: q, ends, prices: p, .. } = req;
    let m = q.len() as u16;
    // A fee above the horizon can never be used. Even the largest
    // temporary sum below is at most 2 * 4095 + 1.
    let narrow = |fee: u128| fee.min(u128::from(l.price) + 1) as u16;
    let (x, first, extend) = (narrow(p.mismatch), p.first.map(narrow), p.extend.map(narrow));
    let mut queue = Queue::new(first.into_iter().fold(x, u16::max), l)?;
    let mut arcs = l.work;
    let mut comparisons = l.comparisons;
    let mut start = |s, j| queue.send(0, Event { s, i: 0, j, field: H });
    if ends.anchored() {
        start(0, 0)?;
    } else {
        layout.infix_starts(minimum, start)?;
    }

    let mut can_grow = ends.anchored() && l.probe.is_some();
    let mut progress = 0;
    for price in 0..=l.price {
        let mut terminal = None;
        // Free pairs on exits and gap closures add to this same bucket.
        // Even after finding a stop, a smaller stable ID can still win.
        while let Some(Event { s, mut i, mut j, field }) = queue.pop(price) {
            let slot = reach.slot(s, i, j)?;
            if reach.covered::<TRACE>(slot, field, j) { continue; }
            let part = layout.segments[s as usize];
            if field == H && i < m && j < part.len {
                let n = usize::from((m - i).min(part.len - j));
                let available = n.min(comparisons);
                let matched = layout.matches(part, j, &q[i as usize..][..available]);
                let cost = matched + usize::from(matched < n);
                comparisons = comparisons.checked_sub(cost).ok_or(Stop::Work)?;
                i += matched as u16;
                j += matched as u16;
            }
            progress = progress.max(i);
            reach.record::<TRACE>(slot, field, j, price)?;
            let mut offer = |to: u16, i: u16, j, field, charge| {
                let paid = price + charge;
                if paid > l.price { return Ok(()); }
                if LOCAL || to != s {
                    // Use the actual destination, including a consumed
                    // first byte on a jump or a step back for a clip.
                    let total = layout.segments[to as usize].longest;
                    let deficit = (m - i).saturating_sub(total - j);
                    if !affordable(deficit, l.price - paid, field, first, extend) { return Ok(()); }
                }
                queue.send(paid, Event { s: to, i, j, field })
            };
            let exits = if j == part.len && field % 2 == 0 {
                let edges = layout.exits(part);
                arcs = arcs.checked_sub(edges.len()).ok_or(Stop::Work)?;
                edges
            } else { &[] };
            if field != H {
                offer(s, i, j, H, 0)?;
            } else if i == m {
                if ends != Ends::Global || (j == part.len && part.stop) {
                    let v = layout.rank(part, j);
                    if terminal.is_none_or(|u| dag.id(v) < dag.id(u)) { terminal = Some(v); }
                }
            } else if j < part.len {
                offer(s, i + 1, j + 1, H, x)?;
            } else {
                for &next in exits {
                    let fee = if q[i as usize] == layout.first(next) { 0 } else { x };
                    offer(next, i + 1, 1, H, fee)?;
                }
            }
            // A blocked tip can hide the last legal launch one diagonal
            // step earlier. Clips stay within real offsets. I cannot
            // retreat to query row zero, D cannot retreat to the source.
            for f in 0..N {
                let gap = if field == H { first[f] } else { extend[f] };
                if field == H || field == ins(f) {
                    if i < m {
                        offer(s, i + 1, j, ins(f), gap)?;
                    } else if j > 1 && i > u16::from(field == ins(f)) {
                        offer(s, i, j - 1, ins(f), gap)?;
                    }
                }
                if field == H || field == del(f) {
                    if j < part.len {
                        offer(s, i, j + 1, del(f), gap)?;
                    } else {
                        if i > 0 && j > 1 { offer(s, i - 1, j, del(f), gap)?; }
                        for &next in exits {
                            // Open deletions cross even multi-parent joins.
                            offer(next, i, 1, del(f), gap)?;
                        }
                    }
                }
            }
        }
        if let Some(v) = terminal { return Ok(Some((price as usize, v))); }
        if queue.pending == 0 { break; }
        // A promising anchored trial can afford one more batch of
        // events. Do not increase the arc, comparison or trace caps.
        if can_grow && m - progress <= m / 3 {
            can_grow = false;
            queue.work += l.work.min(400_000usize.saturating_sub(l.work));
            queue.space += l.queued.min((32 * 1024usize).saturating_sub(l.queued));
        }
        // An internal start may still pay a gap near the beginning.
        // A costly prefix can fool either forecast. The only consequence
        // is a restart at the original limit.
        let need = if ends.anchored() { m / 3 } else { m / 8 };
        if l.probe == Some(price) && price < l.price && progress < need {
            return Err(Stop::Progress);
        }
    }
    Ok(None)
}

// Ok(None) is reserved for a *drained* inclusive caller limit. Every
// refusal, even during the winning price, drops the complete attempt.
#[inline(never)]
pub(super) fn attempt<const N: usize, const F: usize, const TRACE: bool>(
    req: Request<'_, N>, mut l: Limits,
) -> Result<Option<Answer>, Stop> {
    let Request { dag, query: q, prices: p, ends, cutoff } = req;
    if q.len() >= u16::MAX as usize || l.price > 4095 || l.records > 1 << 20
        || l.slots > 1 << 20 || l.queued > 1 << 20
    {
        return Err(Stop::Size);
    }
    // A caller's own small limit can settle a miss. Suppress the
    // progress forecast there, keeping all work and storage limits.
    if cutoff <= usize::from(l.price) {
        l.price = cutoff as u16;
        l.probe = None;
    }
    let mut layout = Layout::new(dag)?;
    if !ends.anchored() {
        layout.pack_chain()?;
        // Only decline a speculative trial. A small caller cutoff
        // can still finish here, including a certified miss.
        if l.probe.is_some() && layout.unlikely_infix(q, l.price) {
            return Err(Stop::Words);
        }
    }
    let mut reach = Reach::<F>::new(&layout, l, q.len(), !ends.anchored())?;
    let minimum = required(req, l.price);
    let Some((score, rank)) = collect::<N, F, TRACE>(req, l, &layout, &mut reach, minimum)? else {
        return if cutoff == l.price as usize { Ok(None) } else { Err(Stop::Price) };
    };
    let hit = if TRACE {
        // The full DP cursor tests incoming equalities at affordable
        // suffixes. No omitted start or offer can attain such an
        // equality, even if the prefix itself would have been cheap.
        let mut cursor = Cursor::for_compact(q.len(), score, rank);
        cursor.trace(p, dag, q, ends.anchored(), |i| reach.row(i))?;
        Some(cursor.placement(dag, rank))
    } else { None };
    Ok(Some(Answer { score, hit }))
}
