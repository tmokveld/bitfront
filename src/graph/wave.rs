//! Price-ordered affine wavefront on forced chains of a DAG. A key is
//! (segment, query prefix - local offset, field), never an absolute
//! distance from the source. All work and storage are local to one try.

use super::{Dag, Error, Prices, reserved, strip::Answer, trace::Cursor};
use layout::Layout;
use reach::Reach;
use std::collections::TryReserveError;

mod layout;
mod reach;

const H: u16 = 0;
const I: u16 = 1;
const D: u16 = 2;

#[derive(Clone, Copy)]
pub(super) struct Limits {
    pub price: u16,
    pub work: usize,
    pub comparisons: usize,
    pub slots: usize,
    pub queued: usize,
    pub records: usize,
}

// None of these is a statement about the optimum or the caller's cutoff.
#[derive(Debug, PartialEq, Eq, Clone, Copy)]
pub(crate) enum Stop { Size, Price, Work, Width, Queue, History, Allocation }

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

fn collect<const TRACE: bool>(
    dag: &Dag, q: &[u8], p: Prices, l: Limits, layout: &Layout<'_>, reach: &mut Reach<'_>,
) -> Result<Option<(usize, usize)>, Stop> {
    let m = q.len() as u16;
    // A fee above the horizon can never be used. Even the largest
    // temporary sum below is at most 2 * 4095 + 1.
    let narrow = |fee: u128| fee.min(u128::from(l.price) + 1) as u16;
    let (x, first, extend) = (narrow(p.mismatch), narrow(p.first[0]), narrow(p.extend[0]));
    let mut queue = Queue::new(x.max(first), l)?;
    let mut arcs = l.work;
    let mut comparisons = l.comparisons;
    queue.send(0, Event { s: 0, i: 0, j: 0, field: H })?;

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
            reach.record::<TRACE>(slot, field, j, price)?;
            let mut offer = |s, i, j, field, charge| {
                if price + charge <= l.price {
                    queue.send(price + charge, Event { s, i, j, field })
                } else { Ok(()) }
            };
            if field != H {
                offer(s, i, j, H, 0)?;
            } else {
                if i == m && j == part.len && part.stop {
                    let v = layout.rank(part, j);
                    if terminal.is_none_or(|u| dag.id(v) < dag.id(u)) { terminal = Some(v); }
                }
                if i < m && j < part.len { offer(s, i + 1, j + 1, H, x)?; }
            }
            // A blocked tip can hide the last legal launch one diagonal
            // step earlier. Clips stay within real offsets. I cannot
            // retreat to query row zero, D cannot retreat to the source.
            let gap = if field == H { first } else { extend };
            if field != D {
                if i < m {
                    offer(s, i + 1, j, I, gap)?;
                } else if j > 1 && i > u16::from(field == I) {
                    offer(s, i, j - 1, I, gap)?;
                }
            }
            if field != I {
                if j < part.len {
                    offer(s, i, j + 1, D, gap)?;
                } else {
                    if i > 0 && j > 1 { offer(s, i - 1, j, D, gap)?; }
                    let exits = layout.exits(part);
                    arcs = arcs.checked_sub(exits.len()).ok_or(Stop::Work)?;
                    for &next in exits {
                        // An open deletion crosses even a multi-parent join.
                        offer(next, i, 1, D, gap)?;
                        if field == H && i < m {
                            let fee = if q[i as usize] == layout.first(next) { 0 } else { x };
                            offer(next, i + 1, 1, H, fee)?;
                        }
                    }
                }
            }
        }
        if let Some(v) = terminal { return Ok(Some((price as usize, v))); }
        if queue.pending == 0 { break; }
    }
    Ok(None)
}

// Ok(None) is reserved for a *drained* inclusive caller limit. Every
// refusal, even during the winning price, drops the complete attempt.
#[inline(never)]
pub(super) fn attempt<const TRACE: bool>(
    dag: &Dag, q: &[u8], p: Prices, cutoff: usize, mut l: Limits,
) -> Result<Option<Answer>, Stop> {
    if q.len() >= u16::MAX as usize || l.price > 4095 || l.records > 1 << 20
        || l.slots > 1 << 20 || l.queued > 1 << 20
    {
        return Err(Stop::Size);
    }
    l.price = cutoff.min(l.price as usize) as u16;
    let layout = Layout::new(dag)?;
    let extend = p.extend[0].min(u128::from(l.price) + 1) as u16;
    let mut reach = Reach::new(&layout, l, extend, q.len())?;
    let Some((score, rank)) = collect::<TRACE>(dag, q, p, l, &layout, &mut reach)? else {
        return if cutoff == l.price as usize { Ok(None) } else { Err(Stop::Price) };
    };
    let hit = if TRACE {
        // The same ordered cursor as full DP. An entry missing above the
        // drained price cannot attain a step of this optimal suffix.
        let mut cursor = Cursor::for_strip(q.len(), score, rank);
        cursor.trace(p, dag, q, true, |i| reach.row(i))?;
        Some(cursor.finish())
    } else { None };
    Ok(Some(Answer { score, hit }))
}
