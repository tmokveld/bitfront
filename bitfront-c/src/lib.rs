//! Bitfront ABI 1. All exports follow the pointer, aliasing and ownership
//! contracts in include/bitfront.h. No Rust type is exported by value unless
//! it has a matching, frozen C representation. No public Rust interface.
#![deny(unsafe_op_in_unsafe_fn, clippy::undocumented_unsafe_blocks)]

#[cfg(panic = "abort")]
compile_error!("bitfront-c requires panic=unwind to report BITFRONT_PANIC");

mod abi_v1;
mod ffi;
mod graph;
mod pair;
mod results;
mod search;

use ffi::Bytes;
use pair::{Options, Plan, ScoreResult};
use rayon::prelude::*;
use results::{Hit, Location, Results};
use search::{SearchOptions, Searcher};
use std::ffi::{CStr, c_char};

type Status = i32;
type Result<T, E = Error> = std::result::Result<T, E>;

const OK: Status = 0;

// Keep the returned discriminant and its diagnostic together. Foreign status
// values are arbitrary integers and must never be cast to a Rust enum.
macro_rules! errors {
    ($($name:ident = $code:literal => $message:literal,)+) => {
        #[repr(i32)]
        #[derive(Clone, Copy, Debug)]
        enum Error {
            $($name = $code,)+
        }

        fn status_message(status: Status) -> &'static CStr {
            match status {
                OK => c"success",
                $($code => $message,)+
                _ => c"unknown Bitfront status",
            }
        }
    };
}

errors! {
    Miss = 1 => c"optimum outside cutoff",
    Argument = -1 => c"null or misaligned argument",
    Options = -2 => c"invalid options size, mode, scoring, flags or free ends",
    Overflow = -3 => c"input, buffer dimensions or score exceed limits",
    Pattern = -4 => c"empty panel, invalid pattern for alphabet or cutoff not below every pattern length",
    Index = -5 => c"result index out of range",
    Panic = -6 => c"internal panic",
    Graph = -7 => c"invalid graph data, topology or vertex ID",
    Dna = -8 => c"invalid graph query byte for reverse complement (expected IUPAC DNA, no U)",
    Evidence = -9 => c"missing or incompatible graph evidence, policy or placement",
}

fn flag(value: u32) -> Result<bool> {
    match value {
        0 => Ok(false),
        1 => Ok(true),
        _ => Err(Error::Options),
    }
}

fn word(value: u64) -> Result<usize> {
    value.try_into().map_err(|_| Error::Overflow)
}

#[unsafe(no_mangle)]
extern "C" fn bitfront_abi_version() -> u32 {
    1
}

#[unsafe(no_mangle)]
extern "C" fn bitfront_version() -> *const c_char {
    concat!(env!("CARGO_PKG_VERSION"), "\0").as_ptr().cast()
}

#[unsafe(no_mangle)]
extern "C" fn bitfront_status_message(status: Status) -> *const c_char {
    status_message(status).as_ptr()
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_options_init(options: *mut Options, size: usize) -> Status {
    // SAFETY: caller supplies size writable bytes, checked before writing.
    unsafe { ffi::initialize(options, size) }
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_search_options_init(
    options: *mut SearchOptions,
    size: usize,
) -> Status {
    // SAFETY: same sized-prefix contract as bitfront_options_init.
    unsafe { ffi::initialize(options, size) }
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_score(
    q: Bytes,
    t: Bytes,
    options: *const Options,
    out: *mut u64,
) -> Status {
    // SAFETY: caller lends both inputs and options and grants exclusive output.
    unsafe {
        ffi::output(out, || {
            let (q, t) = (q.view()?, t.view()?);
            // No configuration or scratch object is needed for plain distance.
            if options.is_null() {
                return Ok(bitfront::distance(q, t)? as u64);
            }
            let mut plan = ffi::options(options)?.plan()?;
            Ok(plan.score(q, t)?.ok_or(Error::Miss)? as u64)
        })
    }
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_locate(
    q: Bytes,
    t: Bytes,
    options: *const Options,
    out: *mut Location,
) -> Status {
    // SAFETY: caller lends inputs for this call and supplies a fresh output.
    unsafe {
        ffi::output(out, || {
            let mut plan = ffi::options(options)?.plan()?;
            plan.locate(q.view()?, t.view()?)?.ok_or(Error::Miss)
        })
    }
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_align(
    q: Bytes,
    t: Bytes,
    options: *const Options,
    out: *mut *mut Results,
) -> Status {
    // SAFETY: borrowed inputs last through traceback. Results own all data.
    unsafe {
        ffi::handle(out, || {
            let mut plan = ffi::options(options)?.plan()?;
            let trace = plan.align(q.view()?, t.view()?)?.ok_or(Error::Miss)?;
            Ok(Results::single(trace))
        })
    }
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_score_many(
    q: Bytes,
    targets: *const Bytes,
    count: usize,
    options: *const Options,
    out: *mut ScoreResult,
) -> Status {
    ffi::guard(|| {
        // SAFETY: output slots are disjoint from all inputs. Workers borrow
        // only checked byte slices and their own slots, and join before return.
        let (out, q, targets, options) = unsafe {
            (
                ffi::outputs(out, count)?,
                q.view()?,
                ffi::views(targets, count)?,
                ffi::options(options)?,
            )
        };
        pair::batch(q, &targets, options, Plan::score)?
            .zip(out.par_iter_mut())
            .try_for_each(|(score, slot)| {
                slot.write(score?.into());
                Ok(())
            })
    })
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_align_many(
    q: Bytes,
    targets: *const Bytes,
    count: usize,
    options: *const Options,
    out: *mut *mut Results,
) -> Status {
    // SAFETY: caller inputs remain live until all workers finish. No partial
    // result escapes on failure, including an error in a later target.
    unsafe {
        ffi::handle(out, || {
            let targets = ffi::views(targets, count)?;
            let traces = pair::batch(q.view()?, &targets, ffi::options(options)?, Plan::align)?
                .collect::<Result<Vec<_>>>()?;
            Ok(Results::batch(traces))
        })
    }
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_searcher_new(
    patterns: *const Bytes,
    count: usize,
    options: *const SearchOptions,
    out: *mut *mut Searcher,
) -> Status {
    // SAFETY: patterns are borrowed only during compilation; compile returns
    // an owned 'static panel and retains no foreign pointers.
    unsafe {
        ffi::handle(out, || {
            ffi::options(options)?.compile(&ffi::views(patterns, count)?)
        })
    }
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_searcher_free(searcher: *mut Searcher) {
    // SAFETY: caller returns a new() handle after its last use, or NULL.
    unsafe { ffi::release(searcher) }
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_contains(
    searcher: *const Searcher,
    text: Bytes,
    out: *mut u32,
) -> Status {
    // SAFETY: caller borrows a live handle and text; output is exclusive.
    unsafe {
        ffi::output(out, || {
            Ok(u32::from(ffi::borrow(searcher)?.contains(text.view()?)?))
        })
    }
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_search(
    searcher: *const Searcher,
    text: Bytes,
    out: *mut *mut Results,
) -> Status {
    // SAFETY: handle and text remain live for this call; hits are owned.
    unsafe {
        ffi::handle(out, || {
            Ok(Results::search(
                ffi::borrow(searcher)?.search(text.view()?)?,
            ))
        })
    }
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_search_many(
    searcher: *const Searcher,
    texts: *const Bytes,
    count: usize,
    out: *mut *mut Results,
) -> Status {
    // SAFETY: all inputs remain immutable until the joined batch returns.
    unsafe {
        ffi::handle(out, || {
            let hits = ffi::borrow(searcher)?.search_many(&ffi::views(texts, count)?)?;
            Ok(Results::search(hits))
        })
    }
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_results_count(results: *const Results) -> usize {
    // SAFETY: caller holds a live immutable handle, or passes NULL.
    unsafe { ffi::borrow(results) }.map_or(0, Results::len)
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_results_get(
    results: *const Results,
    index: usize,
    out: *mut Hit,
) -> Status {
    // SAFETY: caller holds a live immutable handle through use of the view.
    unsafe { ffi::output(out, || ffi::borrow(results)?.get(index)) }
}

#[unsafe(no_mangle)]
unsafe extern "C" fn bitfront_results_free(results: *mut Results) {
    // SAFETY: caller returns a results handle after its last use, or NULL.
    unsafe { ffi::release(results) }
}

#[cfg(test)]
mod tests;
