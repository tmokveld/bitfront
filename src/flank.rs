use crate::dispatch::{self, Endpoint, Probe};
use crate::wavefront::{self, Front, Shape, UNREACHABLE};
use crate::{Error, Location};

pub(crate) fn trimmed_window<'q, 't, const REVERSE: bool>(
    query: &'q [u8], target: &'t [u8], k: usize,
) -> (&'q [u8], &'t [u8]) {
    // A span shorter than the pinned match costs more on length alone
    // than stopping at that match. In every longer span, cancelling the
    // identical pinned bytes preserves its global distance.
    let matched = wavefront::matching_words::<REVERSE>(query, target);
    let n = query.len() - matched;
    let m = target.len() - matched;
    // Deleting the remaining query costs n. Beyond n + min(k, n) target
    // bytes, the length difference alone exceeds k or that deletion cost.
    let extent = m.min(n.saturating_add(k.min(n)));
    if REVERSE {
        (&query[..n], &target[m - extent..m])
    } else {
        (&query[matched..], &target[matched..matched + extent])
    }
}

/// Score the whole query against a prefix (or, in reverse, suffix). Never swap
/// query and target: only the unpinned target end is free. A positive cap
/// starts the density checks; zero goes directly to Myers.
pub(crate) fn with_cap<const REVERSE: bool>(query: &[u8], target: &[u8], cap: usize) -> Result<usize, Error> {
    Ok(at_most::<REVERSE>(query, target, query.len(), cap)?
        .expect("the empty flank is within the query-length bound"))
}

pub(crate) fn at_most<const REVERSE: bool>(
    query: &[u8], target: &[u8], k: usize, checkpoint: usize,
) -> Result<Option<usize>, Error> {
    search::<REVERSE, _>(query, target, k, checkpoint, |score, _| score, |q, t, _| {
        if REVERSE {
            rust_edlib::suffix_distance_at_most(q, t, k)
        } else {
            rust_edlib::prefix_distance_at_most(q, t, k)
        }.map_err(Error::from_edlib)
    })
}

pub(crate) fn locate_at_most<const REVERSE: bool>(
    query: &[u8], target: &[u8], k: usize,
) -> Result<Option<Location>, Error> {
    let n = target.len();
    let location = |score, consumed| Location {
        score,
        target: if REVERSE { n - consumed..n } else { 0..consumed },
    };
    search::<REVERSE, _>(query, target, k, dispatch::ANCHOR_CHECK, location, |q, t, pinned| {
        let hit = if REVERSE {
            rust_edlib::suffix_locate_at_most(q, t, k)
        } else {
            rust_edlib::prefix_locate_at_most(q, t, k)
        }.map_err(Error::from_edlib)?;
        Ok(hit.map(|h| location(h.score, pinned + h.target.len())))
    })
}

fn search<const REVERSE: bool, T>(
    query: &[u8], target: &[u8], k: usize, checkpoint: usize,
    hit: impl FnOnce(usize, usize) -> T,
    myers: impl FnOnce(&[u8], &[u8], usize) -> Result<Option<T>, Error>,
) -> Result<Option<T>, Error> {
    let gap = query.len().saturating_sub(target.len());
    if gap > k {
        return Ok(None);
    }
    if gap != 0 && k == gap {
        // A shorter span would already exceed k on length alone.
        let score = rust_edlib::distance_at_most(query, target, k).map_err(Error::from_edlib)?;
        return Ok(score.map(|d| hit(d, target.len())));
    }
    let (q, t) = trimmed_window::<REVERSE>(query, target, k);
    let pinned = query.len() - q.len();
    if q.is_empty() || t.is_empty() {
        return Ok(Some(hit(q.len(), pinned)));
    }
    if k == 0 {
        return Ok(None); // The first remaining bytes at the pinned end differ.
    }
    let limit = k.min(q.len());
    anchored::<REVERSE>(q, t, limit, checkpoint).finish(limit,
        |end| Ok(Some(hit(end.score, pinned + end.consumed))),
        |_| myers(q, t, pinned),
    )
}

// At score s, lo = -s and hi = min(s, end + limit - s). The width
// never shrinks, so newly exposed slots are still unreachable.
fn anchored_inline<const REVERSE: bool, const WIDTH: usize>(
    a: &[u8], b: &[u8], limit: usize,
) -> Probe<Endpoint> {
    let mut row = [UNREACHABLE; WIDTH];
    row[0] = 0; // The pinned match was already trimmed.
    let max_width = b.len() + limit - a.len() + 1;
    for score in 1..=limit {
        let width = (2 * score + 1).min(max_width);
        if let Some(h) = wavefront::inline_step::<REVERSE>(a, b, score as i32, &mut row[..width]) {
            return Probe::Hit(Endpoint { score, consumed: h as usize });
        }
    }
    Probe::Exhausted { through: limit }
}

/// Both remainders begin at a mismatch in traversal order and the one-sided
/// length gap fits the limit. Return score and target bytes consumed.
fn anchored<const REVERSE: bool>(
    a: &[u8], b: &[u8], limit: usize, checkpoint: usize,
) -> Probe<Endpoint> {
    const SMALL_WIDTH: usize = 33;
    const TIGHT_WIDTH: usize = 65;
    if checkpoint == 0 || !wavefront::coordinates_fit(a.len(), b.len()) {
        return Probe::Switch(None);
    }
    if limit <= SMALL_WIDTH / 2 {
        return anchored_inline::<REVERSE, SMALL_WIDTH>(a, b, limit);
    }
    if limit <= TIGHT_WIDTH / 2 && dispatch::finish_anchor(a.len(), b.len(), limit, checkpoint) {
        return anchored_inline::<REVERSE, TIGHT_WIDTH>(a, b, limit);
    }
    let gap = a.len().saturating_sub(b.len());
    if dispatch::skip_anchor(gap, limit, checkpoint) && !dispatch::matching_interior::<REVERSE>(a, b, gap as u64) {
        return Probe::Switch(None);
    }
    let shape = Shape { n: a.len() as i32, m: b.len() as i32, limit: limit as i32 };
    let mut through = checkpoint.min(limit) as i32;
    let mut front = Front::new();
    let mut first = 1;
    loop {
        for score in first..=through {
            let (lo, hi) = shape.band::<true>(score);
            match front.step::<true, REVERSE>(a, b, lo, hi, None) {
                Ok(Some(h)) => return Probe::Hit(Endpoint { score: score as usize, consumed: h as usize }),
                Ok(None) => {}
                Err(_) => return Probe::Switch(None),
            }
        }
        if through == shape.limit {
            return Probe::Exhausted { through: limit };
        }
        if dispatch::switch_anchor::<false, REVERSE>(a, b, limit, through, front.offsets()) {
            return Probe::Switch(None);
        }
        first = through + 1;
        through = through.saturating_mul(2).min(shape.limit);
    }
}
