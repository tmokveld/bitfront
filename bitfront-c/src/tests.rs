//! Compare the exported calls with the native interface, not the adapter's
//! internal representation. The installed-library C/C++ tests live in tests/.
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

fn check_pair(q: &[u8], t: &[u8], opt: &Options, expected: Option<(Location, String)>) {
    let (q, t) = (bytes(q), bytes(t));
    let mut score = 0;
    let mut placement = MaybeUninit::uninit();
    let mut results = ptr::null_mut();
    let status = if expected.is_some() { 0 } else { 1 };
    // SAFETY: all caller storage stays live and disjoint for these calls.
    unsafe {
        assert_eq!(bitfront_score(q, t, opt, &mut score), status);
        assert_eq!(bitfront_locate(q, t, opt, placement.as_mut_ptr()), status);
        assert_eq!(bitfront_align(q, t, opt, &mut results), status);
        if let Some((location, cigar)) = expected {
            assert_eq!(score, location.score);
            let loc = placement.assume_init();
            assert_eq!(loc.score, score);
            // Locate can choose a different tied placement from traceback.
            assert!(loc.query_start <= loc.query_end && loc.query_end <= q.len);
            assert!(loc.target_start <= loc.target_end && loc.target_end <= t.len);
            assert_eq!(bitfront_results_count(results), 1);
            let (view, path) = hit(results, 0);
            assert_eq!((view.location, path), (location, cigar));
            bitfront_results_free(results);
        } else {
            assert!(results.is_null());
        }
    }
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
                // Use the same bound on the oracle; ties are not promises about
                // which path will be chosen at a different bound.
                let expected = align(q, t, bound.unwrap_or(usize::MAX)).unwrap().map(|a| {
                    let path = a.cigar(CigarFormat::Extended).to_string();
                    (Location::new(a.score, 0..q.len(), a.target), path)
                });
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
            let (location, cigar) = if scoring == 0 {
                let a = local::align(q, t).unwrap();
                let path = a.cigar(CigarFormat::Extended).to_string();
                (Location::new(a.score, a.query, a.target), path)
            } else if mode == 4 {
                let mut local = if scoring == 1 {
                    local::Aligner::new(3, 2, 3, 2)
                } else {
                    local::Aligner::two_piece(3, 2, short, long)
                }
                .unwrap();
                let a = local.align(q, t).unwrap();
                let path = a.cigar(CigarFormat::Extended).to_string();
                (Location::new(a.score, a.query, a.target), path)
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
                let a = aligner.align(q, t, mode).unwrap();
                let path = a.cigar(CigarFormat::Extended).to_string();
                (Location::new(a.score, a.query, a.target), path)
            };
            check_pair(q, t, &opt, Some((location, cigar.clone())));
            opt.has_cutoff = 1;
            opt.cutoff = location.score;
            check_pair(q, t, &opt, Some((location, cigar)));
            opt.cutoff = if mode == 4 {
                location.score + 1
            } else {
                location.score - 1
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
