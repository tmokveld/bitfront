//! Compare the exported calls with the native interface, not the adapter's
//! internal representation. The installed-library C/C++ tests live in tests/.
mod conformance;

use super::*;
use bitfront::affine::{self, Gap, Mode};
use bitfront::{CigarFormat, local};
use std::ffi::CStr;
use std::mem::MaybeUninit;
use std::ptr;

fn bytes(input: &[u8]) -> Bytes {
    Bytes {
        data: if input.is_empty() {
            ptr::null()
        } else {
            input.as_ptr()
        },
        len: input.len(),
    }
}

// The caller keeps the owning handle alive while the view is inspected.
unsafe fn hit(results: *const Results, i: usize) -> (Hit, String) {
    let mut view = MaybeUninit::uninit();
    // SAFETY: live handle, exclusive output, borrowed CIGAR copied before free.
    unsafe {
        assert_eq!(bitfront_results_get(results, i, view.as_mut_ptr()), 0);
        let h = view.assume_init();
        let cigar = CStr::from_ptr(h.cigar).to_str().unwrap();
        assert_eq!(cigar.len(), h.cigar_len);
        (h, cigar.to_owned())
    }
}

use bitfront::Op;
#[rustfmt::skip]
#[path = "../../src/tests/local/oracle.rs"]
mod oracle;

// Require canonical extended runs, so a unique optimum still has exactly
// one accepted CIGAR. Tied paths need not follow the Rust caller's choices.
fn replay(mut q: &[u8], mut t: &[u8], path: &str, costs: [usize; 6], score: usize) {
    let runs = path
        .split_inclusive(|c: char| !c.is_ascii_digit())
        .map(|run| {
            let (digits, op) = run.split_at(run.len() - 1);
            assert!(!digits.starts_with('0'));
            let op = match op {
                "=" => Op::Match,
                "X" => Op::Mismatch,
                "I" => Op::Insert,
                "D" => Op::Delete,
                _ => panic!("invalid extended CIGAR: {path}"),
            };
            (op, digits.parse::<usize>().unwrap())
        });
    let [reward, mismatch, open, extend, second_open, second_extend] = costs;
    if reward != 0 {
        return oracle::replay_two_piece(q, t, costs, score, runs);
    }
    let mut previous = None;
    let mut total = 0;
    for (op, n) in runs {
        assert_ne!(previous, Some(op));
        previous = Some(op);
        match op {
            Op::Match => assert_eq!(q[..n], t[..n]),
            Op::Mismatch => {
                assert!(q[..n].iter().zip(&t[..n]).all(|(a, b)| a != b));
                total += n * mismatch;
            }
            Op::Insert | Op::Delete => {
                total += (open + n * extend).min(second_open + n * second_extend);
            }
        }
        if op != Op::Delete {
            q = &q[n..];
        }
        if op != Op::Insert {
            t = &t[n..];
        }
    }
    assert_eq!((q.len(), t.len(), total), (0, 0, score));
}

fn check_pair(q: &[u8], t: &[u8], opt: &Options, expected: Option<usize>) {
    let (query, target) = (bytes(q), bytes(t));
    let mut score = 0;
    let mut placement = MaybeUninit::uninit();
    let mut results = ptr::null_mut();
    let status = if expected.is_some() { 0 } else { 1 };
    // SAFETY: all caller storage stays live and disjoint for these calls.
    let (optimum, loc, traced, path) = unsafe {
        assert_eq!(bitfront_score(query, target, opt, &mut score), status);
        assert_eq!(
            bitfront_locate(query, target, opt, placement.as_mut_ptr()),
            status
        );
        assert_eq!(bitfront_align(query, target, opt, &mut results), status);
        let Some(optimum) = expected else {
            assert!(results.is_null());
            return;
        };
        assert_eq!(bitfront_results_count(results), 1);
        let (view, path) = hit(results, 0);
        assert_eq!((view.pattern_index, view.text_index), (0, 0));
        assert_eq!((view.strand, view.reserved), (1, 0));
        bitfront_results_free(results);
        (optimum, placement.assume_init(), view.location, path)
    };
    assert_eq!(score, optimum as u64);

    let spans = |loc: Location| {
        assert_eq!(loc.score, score);
        let query = &q[loc.query_start..loc.query_end];
        let target = &t[loc.target_start..loc.target_end];
        match opt.mode {
            0..=3 => {
                assert_eq!(query.len(), q.len());
                if matches!(opt.mode, 0 | 1) {
                    assert_eq!(loc.target_start, 0);
                }
                if matches!(opt.mode, 0 | 2) {
                    assert_eq!(loc.target_end, t.len());
                }
            }
            4 => {
                if score == 0 {
                    assert_eq!((loc.query_end, loc.target_end), (0, 0));
                }
            }
            5 => {
                assert!(loc.query_start == 0 || loc.target_start == 0);
                assert!(loc.query_end == q.len() || loc.target_end == t.len());
                assert!(loc.query_start <= opt.query_prefix);
                assert!(loc.target_start <= opt.target_prefix);
                assert!(q.len() - loc.query_end <= opt.query_suffix);
                assert!(t.len() - loc.target_end <= opt.target_suffix);
            }
            _ => unreachable!(),
        }
        (query, target)
    };
    let costs = match opt.scoring {
        0 if opt.mode == 4 => oracle::single_piece([2, 1, 0, 2]),
        0 => oracle::single_piece([0, 1, 0, 1]),
        _ => {
            let reward = if opt.mode == 4 { opt.reward } else { 0 };
            let mut costs = oracle::single_piece(
                [reward, opt.mismatch, opt.gap_open, opt.gap_extend].map(|v| v as usize),
            );
            if opt.scoring == 2 {
                costs[4] = opt.second_gap_open as usize;
                costs[5] = opt.second_gap_extend as usize;
            }
            costs
        }
    };
    // Locate and traceback may choose different optimal spans. Globally
    // rescore the former, then replay the latter against its own bytes.
    let (a, b) = spans(loc);
    let signed = if opt.mode == 4 {
        score as i128
    } else {
        -(score as i128)
    };
    assert_eq!(oracle::two_piece_score::<true>(a, b, costs), signed);
    let (a, b) = spans(traced);
    replay(a, b, &path, costs, optimum);
}

#[test]
fn edit_modes_binary_ties_and_bounds() {
    let binary: Vec<_> = (0..=255u8).collect();
    let mut changed = binary.clone();
    changed[65] = 0;
    changed.remove(193);
    let inputs: &[(&[u8], &[u8])] = &[
        (b"", b""),
        (b"", b"AA"),
        (b"aa", b""),
        (b"AA", b"AAAA"),
        (b"aba", b"baab"),
        (b"\xff\0\x80", b"a\xff\0\x81x"),
        (&binary, &changed),
    ];
    let native = [
        bitfront::align_at_most,
        bitfront::prefix_align_at_most,
        bitfront::suffix_align_at_most,
        bitfront::infix_align_at_most,
    ];
    for &(q, t) in inputs {
        for (mode, align) in native.iter().enumerate() {
            let optimum = align(q, t, usize::MAX).unwrap().unwrap().score;
            for bound in [
                None,
                Some(optimum),
                optimum.checked_sub(1),
                Some(optimum + 1),
            ] {
                let opt = Options {
                    mode: mode as u32,
                    has_cutoff: bound.is_some().into(),
                    cutoff: bound.unwrap_or(0) as u64,
                    ..Options::default()
                };
                let expected = bound.is_none_or(|k| optimum <= k).then_some(optimum);
                check_pair(q, t, &opt, expected);
            }
        }
    }
}

#[test]
fn affine_costs_free_ends_and_local_similarity() {
    let short = Gap { open: 3, extend: 2 };
    let long = Gap { open: 7, extend: 1 };
    let q = b"aABCDEFGH\0IJKLMNOPb";
    let t = b"zzABCDEFGH\0------IJKLMNOPxx";
    for scoring in 0..=2 {
        for mode in 0..=5 {
            if scoring == 0 && mode != 4 {
                continue;
            }
            let mut opt = Options {
                mode,
                scoring,
                reward: 3,
                mismatch: 2,
                gap_open: 3,
                gap_extend: 2,
                second_gap_open: 7,
                second_gap_extend: 1,
                query_prefix: 1,
                target_suffix: 2,
                ..Options::default()
            };
            let optimum = if scoring == 0 {
                let score = local::score(q, t).unwrap();
                assert_eq!(score, oracle::smith_waterman(q, t));
                score
            } else if mode == 4 {
                let mut local = if scoring == 1 {
                    local::Aligner::new(3, 2, 3, 2)
                } else {
                    local::Aligner::two_piece(3, 2, short, long)
                }
                .unwrap();
                let score = local.score(q, t).unwrap();
                let reference = if scoring == 1 {
                    oracle::affine_score::<false>(q, t, [3, 2, 3, 2])
                } else {
                    oracle::two_piece_score::<false>(q, t, [3, 2, 3, 2, 7, 1])
                };
                assert_eq!(score as i128, reference);
                score
            } else {
                let mut aligner = if scoring == 1 {
                    affine::Aligner::new(2, 3, 2)
                } else {
                    affine::Aligner::two_piece(2, short, long)
                }
                .unwrap();
                let mode = match mode {
                    0 => Mode::Global,
                    1 => Mode::Prefix,
                    2 => Mode::Suffix,
                    3 => Mode::Infix,
                    _ => Mode::EndsFree {
                        query_prefix: 1,
                        query_suffix: 0,
                        target_prefix: 0,
                        target_suffix: 2,
                    },
                };
                aligner.score(q, t, mode).unwrap()
            };
            check_pair(q, t, &opt, Some(optimum));
            opt.has_cutoff = 1;
            opt.cutoff = optimum as u64;
            check_pair(q, t, &opt, Some(optimum));
            opt.cutoff = if mode == 4 {
                opt.cutoff + 1
            } else {
                opt.cutoff - 1
            };
            check_pair(q, t, &opt, None);
        }
    }
}

#[test]
fn panels_match_native_record_strand_and_path_order() {
    use bitfront::search::{Mode, Options, Searcher, Strand};
    let patterns: &[&[u8]] = &[b"AAC", b"CAR", b"AAC"];
    let records: &[&[u8]] = &[b"ttgttcc", b"", b"caacaggaac"];
    let p: Vec<_> = patterns.iter().map(|s| bytes(s)).collect();
    let t: Vec<_> = records.iter().map(|s| bytes(s)).collect();
    for (mode, native) in [Mode::Minima, Mode::Best, Mode::All, Mode::Alignments]
        .into_iter()
        .enumerate()
    {
        let options = Options {
            mode: native,
            ..Options::default()
        };
        let expected = Searcher::new(patterns, 1, options)
            .unwrap()
            .search_many(records)
            .unwrap();
        let opt = SearchOptions {
            mode: mode as u32,
            max_distance: 1,
            ..SearchOptions::default()
        };
        let mut panel = ptr::null_mut();
        let mut results = ptr::null_mut();
        // SAFETY: descriptors borrow static bytes. Results outlive the panel.
        unsafe {
            assert_eq!(
                bitfront_searcher_new(p.as_ptr(), p.len(), &opt, &mut panel),
                0
            );
            assert_eq!(
                bitfront_search_many(panel, t.as_ptr(), t.len(), &mut results),
                0
            );
            bitfront_searcher_free(panel);
            assert_eq!(bitfront_results_count(results), expected.len());
            for (i, m) in expected.into_iter().enumerate() {
                let (h, cigar) = hit(results, i);
                assert_eq!(
                    (h.text_index, h.pattern_index),
                    (m.text_index, m.pattern_index)
                );
                assert_eq!(h.strand, if m.strand == Strand::Forward { 1 } else { -1 });
                let a = m.alignment;
                assert_eq!(cigar, a.cigar(CigarFormat::Extended).to_string());
                assert_eq!(h.location, Location::new(a.score, m.pattern, a.target));
            }
            bitfront_results_free(results);
        }
    }
}

#[test]
fn reject_wrapping_or_misaligned_storage_before_access() {
    let mut buffer = [0u64; 2];
    let misaligned = buffer.as_mut_ptr().cast::<u8>().wrapping_add(1).cast();
    let empty = bytes(b"");
    let wraps = Bytes {
        data: ptr::without_provenance(usize::MAX - 1),
        len: 3,
    };
    // An aligned size word alone is insufficient: the prefix can be misaligned
    // or wrap the address space even when the first four bytes would fit.
    let half_aligned = buffer.as_ptr().cast::<u8>().wrapping_add(4);
    let wraps_prefix = ptr::without_provenance::<u8>(usize::MAX - 7);
    let mut panel = ptr::null_mut();
    let mut score = 0;
    // SAFETY: these invalid shapes must be rejected before any dereference.
    unsafe {
        assert_eq!(bitfront_score(empty, empty, ptr::null(), misaligned), -1);
        assert_eq!(
            bitfront_score(wraps, empty, ptr::null(), &mut buffer[0]),
            -3
        );
        for (p, status) in [(half_aligned, -1), (wraps_prefix, -3)] {
            assert_eq!(bitfront_score(empty, empty, p.cast(), &mut score), status);
            assert_eq!(
                bitfront_searcher_new(ptr::null(), 0, p.cast(), &mut panel),
                status
            );
            assert!(panel.is_null());
        }
    }
    assert_eq!(buffer, [0, 0]);
}

#[test]
fn panic_payload_is_released_even_if_its_destructor_panics() {
    use std::sync::Arc;

    struct Payload {
        _owner: Arc<()>,
        panic_on_drop: bool,
    }

    impl Drop for Payload {
        fn drop(&mut self) {
            assert!(!self.panic_on_drop, "panic in payload destructor");
        }
    }

    let owner = Arc::new(());
    for panic_on_drop in [false, true] {
        let payload = Payload {
            _owner: owner.clone(),
            panic_on_drop,
        };
        let status = ffi::guard(|| std::panic::panic_any(payload));
        assert_eq!(status, -6);
        assert_eq!(Arc::strong_count(&owner), 1);
    }
}

#[test]
fn panic_does_not_publish_a_handle_or_cross_the_abi() {
    let mut out = ptr::dangling_mut::<Results>();
    // SAFETY: only the output slot, not its previous value, is accessed.
    let status = unsafe { ffi::handle(&mut out, || panic!("test failure during construction")) };
    assert_eq!(status, -6);
    assert!(out.is_null());
}
