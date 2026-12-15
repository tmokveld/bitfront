use super::{bytes, hit};
use crate::*;
use std::{mem::MaybeUninit, ptr};

#[test]
fn shared_contract() {
    let cases = include_str!("../../../cli/tests/conformance.tsv");
    for line in cases.lines().filter(|s| !s.starts_with('#')) {
        let [model, mode, query, target, cutoff, expected]: [&str; 6] =
            line.split('\t').collect::<Vec<_>>().try_into().unwrap();
        let k = cutoff.parse().unwrap();
        let (q, t) = (bytes(query.as_bytes()), bytes(target.as_bytes()));
        let mut results = ptr::null_mut();
        // SAFETY: descriptors borrow live immutable buffers, outputs are exclusive,
        // and every hit is inspected before releasing its owning result.
        unsafe {
            if model == "search" {
                let mut panel = ptr::null_mut();
                let options = SearchOptions {
                    mode: match mode {
                        "minima" => 0,
                        "best" => 1,
                        "all" => 2,
                        "alignments" => 3,
                        _ => unreachable!(),
                    },
                    max_distance: k,
                    ..SearchOptions::default()
                };
                let status = bitfront_searcher_new(&q, 1, &options, &mut panel);
                if expected == "error" {
                    assert_eq!(status, -4);
                    assert!(panel.is_null());
                    continue;
                }
                assert_eq!(status, 0);
                assert_eq!(bitfront_search(panel, t, &mut results), 0);
                bitfront_searcher_free(panel);
                let ends: Vec<_> = (0..bitfront_results_count(results))
                    .map(|i| {
                        let (h, _) = hit(results, i);
                        let strand = match h.strand {
                            1 => '+',
                            -1 => '-',
                            _ => panic!("bad strand"),
                        };
                        format!("{strand}{}:{}", h.location.target_end, h.location.score)
                    })
                    .collect();
                assert_eq!(ends.join(","), expected, "{line}");
            } else if model == "batch" {
                let decode = |s: &str| {
                    (0..s.len())
                        .step_by(2)
                        .map(|i| u8::from_str_radix(&s[i..i + 2], 16).unwrap())
                        .collect::<Vec<_>>()
                };
                let query = decode(query);
                let data: Vec<_> = target.split(',').map(decode).collect();
                let targets: Vec<_> = data.iter().map(|s| bytes(s)).collect();
                let options = Options {
                    has_cutoff: 1,
                    cutoff: k,
                    ..Options::default()
                };
                assert_eq!(
                    bitfront_align_many(
                        bytes(&query),
                        targets.as_ptr(),
                        targets.len(),
                        &options,
                        &mut results
                    ),
                    0
                );
                assert_eq!(bitfront_results_count(results), targets.len());
                assert_eq!(expected.split(',').count(), targets.len());
                for (i, score) in expected.split(',').enumerate() {
                    if score == "miss" {
                        assert_eq!(
                            bitfront_results_get(results, i, MaybeUninit::uninit().as_mut_ptr()),
                            1
                        );
                    } else {
                        let (h, _) = hit(results, i);
                        assert_eq!(
                            (h.text_index, h.location.score),
                            (i, score.parse().unwrap())
                        );
                    }
                }
            } else {
                let options = Options {
                    mode: match mode {
                        "global" => 0,
                        "prefix" => 1,
                        "suffix" => 2,
                        "infix" => 3,
                        "local" => 4,
                        "free" => 5,
                        _ => unreachable!(),
                    },
                    scoring: match model {
                        "unit" => 0,
                        "affine" | "invalid" => 1,
                        "two" => 2,
                        _ => unreachable!(),
                    },
                    has_cutoff: 1,
                    cutoff: k,
                    mismatch: 4,
                    gap_open: 1,
                    gap_extend: if model == "invalid" { 0 } else { 3 },
                    second_gap_open: 4,
                    second_gap_extend: 1,
                    query_prefix: 2,
                    target_suffix: 2,
                    ..Options::default()
                };
                let status = bitfront_align(q, t, &options, &mut results);
                match expected {
                    "error" => assert_eq!(status, -2, "{line}"),
                    "miss" => assert_eq!(status, 1, "{line}"),
                    _ => {
                        assert_eq!(status, 0, "{line}");
                        let (h, cigar) = hit(results, 0);
                        let l = h.location;
                        assert_eq!(
                            format!(
                                "{}:{}:{}:{}:{}:{cigar}",
                                l.score, l.query_start, l.query_end, l.target_start, l.target_end
                            ),
                            expected,
                            "{line}"
                        );
                    }
                }
                assert_eq!(results.is_null(), status != 0);
            }
            bitfront_results_free(results);
        }
    }
}
