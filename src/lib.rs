//! Exact byte alignments. Use [`search`] for compiled multi-pattern and DNA
//! searches with strand selection, clipping and alternative paths.
//! Use [`affine`] for affine or two-piece gap penalties and configurable free
//! ends, or [`local`] to maximize similarity between two substrings. Import
//! [`AlignmentSteps`] to walk paths, compute statistics or map positions in the
//! original inputs. Use [`batch`] for ordered streams of independent pairs or
//! many queries against one reference. Use [`graph`] for exact global, prefix, infix,
//! overlap or local alignment to a byte-labelled DAG and [`poa`] to add reads
//! progressively. For a byte string inferred from noisy copies, use
//! [`estimate_template`]. For independent DNA reads, select a query strand with
//! [`graph::batch::Aligner::strands`] on the same forward DAG.
//!
//! The unit-cost Levenshtein functions below consume the entire query.
//! Global alignment consumes the entire target, prefix and
//! suffix alignment pin one end, and infix alignment allows any contiguous
//! target substring, including an empty one. Use [`distance`], [`prefix_distance`],
//! [`suffix_distance`], or [`infix_distance`] for a score without constructing a
//! path or endpoint list. [`prefix_locate`], [`suffix_locate`], and [`infix_locate`]
//! also return one optimal target range without constructing an edit path.
//!
//! Cutoffs are inclusive. A miss is `Ok(None)`, not an error. Tied unit-cost
//! paths and spans are not canonical, even between bounded and unbounded calls.
//! [`Alignment`] and [`Location`] own their results, independent of the
//! scoring backend. [`Cigar`] and [`Steps`] borrow runs from any of the paths.
#![forbid(unsafe_code)]

pub mod affine;
mod alignment;
pub mod batch;
mod dispatch;
mod endpoints;
mod flank;
mod global;
pub mod graph;
mod infix;
pub mod local;
mod partition;
mod path;
pub mod poa;
pub mod search;
mod seed;
mod stats;
mod steps;
mod wavefront;
mod witness;

pub use alignment::{
    align, align_at_most, infix_align, infix_align_at_most, prefix_align, prefix_align_at_most,
    suffix_align, suffix_align_at_most,
};
pub use endpoints::{InfixBatch, infix_endpoints_at_most, infix_pair_endpoints_at_most};
pub use global::{distance, distance_at_most};
pub use path::{Alignment, Cigar, CigarFormat, Error, Location, Op, Run};
pub use poa::estimate_template;
pub use stats::AlignmentStats;
pub use steps::{AlignmentSteps, MappedPosition, Step, Steps};

/// Minimum global edit distance from the entire `query` to any prefix of
/// `target`, including its empty prefix. The unconsumed target suffix is free.
/// Swapping the arguments changes the question.
///
/// # Errors
/// Returns [`Error::InputTooLong`] if the required Myers dimensions or buffers cannot be accommodated.
///
/// ```
/// assert_eq!(bitfront::prefix_distance(b"CAGCAG", b"CAGCAGCAA")?, 0);
/// assert_eq!(bitfront::prefix_distance(b"CAGCAGCAA", b"CAGCAG")?, 3);
/// # Ok::<(), bitfront::Error>(())
/// ```
pub fn prefix_distance(query: &[u8], target: &[u8]) -> Result<usize, Error> {
    flank::with_cap::<false>(query, target, dispatch::ANCHOR_CHECK)
}

/// Returns the exact [`prefix_distance`] if it is at most `k` (inclusive).
/// `Ok(None)` means every target prefix, including the empty one, costs more.
///
/// # Errors
/// Returns [`Error::InputTooLong`] if the required scoring dimensions or
/// buffers cannot be accommodated.
///
/// ```
/// assert_eq!(bitfront::prefix_distance_at_most(b"ACCT", b"ACGTTAGC", 1)?, Some(1));
/// assert_eq!(bitfront::prefix_distance_at_most(b"ACCT", b"ACGTTAGC", 0)?, None);
/// # Ok::<(), bitfront::Error>(())
/// ```
pub fn prefix_distance_at_most(query: &[u8], target: &[u8], k: usize) -> Result<Option<usize>, Error> {
    flank::at_most::<false>(query, target, k, dispatch::ANCHOR_CHECK)
}

/// Returns the score and one optimal target prefix as a half-open range,
/// without traceback. The range can be empty; tied ranges are not canonical.
///
/// # Errors
/// Returns [`Error::InputTooLong`] if required dimensions or buffers cannot be accommodated.
pub fn prefix_locate(query: &[u8], target: &[u8]) -> Result<Location, Error> {
    Ok(prefix_locate_at_most(query, target, query.len())?.expect("the empty prefix is within the bound"))
}

/// Returns one [`prefix_locate`] hit at or below `k` (inclusive), or `None` if every prefix costs more.
///
/// # Errors
/// Returns [`Error::InputTooLong`] if required dimensions or buffers cannot be accommodated.
///
/// ```
/// let hit = bitfront::prefix_locate_at_most(b"ACGT", b"ATCGTzz", 1)?.unwrap();
/// assert_eq!((hit.score, hit.target), (1, 0..5));
/// # Ok::<(), bitfront::Error>(())
/// ```
pub fn prefix_locate_at_most(query: &[u8], target: &[u8], k: usize) -> Result<Option<Location>, Error> {
    flank::locate_at_most::<false>(query, target, k)
}

/// Minimum global edit distance from the entire `query` to any suffix of
/// `target`, including its empty suffix. The unconsumed target prefix is free.
///
/// # Errors
/// Returns [`Error::InputTooLong`] if the required Myers dimensions or buffers cannot be accommodated.
///
/// ```
/// assert_eq!(bitfront::suffix_distance(b"CAA", b"CAGCAGCAA")?, 0);
/// # Ok::<(), bitfront::Error>(())
/// ```
pub fn suffix_distance(query: &[u8], target: &[u8]) -> Result<usize, Error> {
    flank::with_cap::<true>(query, target, dispatch::ANCHOR_CHECK)
}

/// Returns the exact [`suffix_distance`] if it is at most `k` (inclusive).
/// `Ok(None)` means every target suffix, including the empty one, costs more.
///
/// # Errors
/// Returns [`Error::InputTooLong`] if the required scoring dimensions or
/// buffers cannot be accommodated.
///
/// ```
/// assert_eq!(bitfront::suffix_distance_at_most(b"TAGC", b"ACGTTAGC", 0)?, Some(0));
/// # Ok::<(), bitfront::Error>(())
/// ```
pub fn suffix_distance_at_most(query: &[u8], target: &[u8], k: usize) -> Result<Option<usize>, Error> {
    flank::at_most::<true>(query, target, k, dispatch::ANCHOR_CHECK)
}

/// Returns the score and one optimal target suffix in forward, half-open byte
/// coordinates, without traceback. The range can be empty; ties are not canonical.
///
/// # Errors
/// Returns [`Error::InputTooLong`] if required dimensions or buffers cannot be accommodated.
pub fn suffix_locate(query: &[u8], target: &[u8]) -> Result<Location, Error> {
    Ok(suffix_locate_at_most(query, target, query.len())?.expect("the empty suffix is within the bound"))
}

/// Returns one [`suffix_locate`] hit at or below `k` (inclusive), or `None` if every suffix costs more.
///
/// # Errors
/// Returns [`Error::InputTooLong`] if required dimensions or buffers cannot be accommodated.
///
/// ```
/// let hit = bitfront::suffix_locate_at_most(b"TAGC", b"ACGTTAGC", 0)?.unwrap();
/// assert_eq!((hit.score, hit.target), (0, 4..8));
/// # Ok::<(), bitfront::Error>(())
/// ```
pub fn suffix_locate_at_most(query: &[u8], target: &[u8], k: usize) -> Result<Option<Location>, Error> {
    flank::locate_at_most::<true>(query, target, k)
}

/// Minimum distance from the entire `query` to any contiguous substring of
/// `target`, including the empty one. Both target flanks are free.
///
/// # Errors
/// Returns [`Error::InputTooLong`] if required dimensions or buffers cannot be accommodated.
///
/// ```
/// assert_eq!(bitfront::infix_distance(b"abc", b"__axc__")?, 1);
/// assert_eq!(bitfront::infix_distance(b"abc", b"")?, 3);
/// # Ok::<(), bitfront::Error>(())
/// ```
pub fn infix_distance(query: &[u8], target: &[u8]) -> Result<usize, Error> {
    Ok(infix_distance_at_most(query, target, query.len())?.expect("the empty substring is within the bound"))
}

/// Returns the exact [`infix_distance`] if it is at most `k` (inclusive).
/// `Ok(None)` means every target substring costs more.
///
/// # Errors
/// Returns [`Error::InputTooLong`] if required dimensions or buffers cannot be accommodated.
pub fn infix_distance_at_most(query: &[u8], target: &[u8], k: usize) -> Result<Option<usize>, Error> {
    infix::search(query, target, k, |score, _| Ok(Some(score)), |known| {
        if let Some(end) = known { return Ok(Some(end.score)); }
        rust_edlib::infix_distance_at_most(query, target, k).map_err(Error::from_edlib)
    })
}

/// Returns the score and one optimal half-open range in the original target,
/// without traceback. The range can be empty; ties are not canonical.
///
/// # Errors
/// Returns [`Error::InputTooLong`] if required dimensions or buffers cannot be accommodated.
pub fn infix_locate(query: &[u8], target: &[u8]) -> Result<Location, Error> {
    Ok(infix_locate_at_most(query, target, query.len())?.expect("the empty substring is within the bound"))
}

/// Returns one [`infix_locate`] hit at or below `k` (inclusive), or `None` if every substring costs more.
///
/// # Errors
/// Returns [`Error::InputTooLong`] if required dimensions or buffers cannot be accommodated.
///
/// ```
/// let hit = bitfront::infix_locate_at_most(b"abc", b"axc__abc", 1)?.unwrap();
/// assert_eq!((hit.score, hit.target), (0, 5..8));
/// # Ok::<(), bitfront::Error>(())
/// ```
pub fn infix_locate_at_most(query: &[u8], target: &[u8], k: usize) -> Result<Option<Location>, Error> {
    infix::search(query, target, k, |score, end| {
        if score == 0 {
            return Ok(Some(Location { score, target: end - query.len()..end }));
        }
        // Fixing an optimal end turns start recovery into a suffix search.
        suffix_locate_at_most(query, &target[..end], score)
    }, |known| {
        let hit = match known {
            Some(end) => rust_edlib::suffix_locate_at_most(query, &target[..end.consumed], end.score),
            None => rust_edlib::infix_locate_at_most(query, target, k),
        }.map_err(Error::from_edlib)?;
        Ok(hit.map(|h| Location { score: h.score, target: h.target }))
    })
}

#[cfg(test)]
mod tests;
