//! Compare the actual ABI entry points with independent scalar Rust calls.
use super::*;
use crate::OK;
use bitfront::{
    CigarFormat, Op,
    graph::{LocalAligner, Placement, TwoPieceAligner},
};
use std::{
    ffi::CStr,
    mem::{MaybeUninit, offset_of},
    ptr,
};

fn bytes(input: &[u8]) -> Bytes {
    Bytes {
        data: input.as_ptr(),
        len: input.len(),
    }
}

// Also checked independently by the C++ installed-header consumer.
#[test]
fn graph_layouts() {
    macro_rules! fields {
        ($t:ty, $size:expr, $($field:ident : $offset:expr),+) => {
            assert_eq!(size_of::<$t>(), $size);
            assert_eq!(align_of::<$t>(), 8);
            $(assert_eq!(offset_of!($t,$field),$offset);)+
        };
    }
    fields!(Node,16,id:0,byte:8);
    fields!(Edge,16,from:0,to:8);
    fields!(Bound,16,cutoff:0,has_cutoff:8,reserved:12);
    fields!(strands::Score,16,score:0,status:8,strand:12);
    fields!(Hit,72,score:0,query_start:8,query_end:16,start_cut:24,end_cut:32,
        walk_len:40,run_count:48,cigar:56,cigar_len:64);
    fields!(Run,16,len:0,op:8,reserved:12);
    fields!(report::StrandInfo,64,winner:0,forward_score:16,reverse_score:24,margin:32,
        strands:40,forward_status:44,reverse_status:48,tied:52,has_margin:56,reserved:60);
    fields!(report::WalkInfo,56,winner:0,alternative_score:16,margin:24,strands:32,
        alternative_status:36,alternative_strand:40,tied:44,has_margin:48,reserved:52);
    fields!(support::Summary,104,reads:0,accepted:8,misses:16,unpaired:24,excluded:32,
        visits:40,traversals:48,strand_ties:56,walk_ties:64,vertex_count:72,edge_count:80,
        strands:88,filter:92,has_strand_ties:96,has_walk_ties:100);
    fields!(support::Vertex,32,id:0,matches:8,mismatches:16,deletions:24);
    fields!(support::Edge,24,from:0,to:8,traversals:16);
    fields!(support::Progress,16,processed:0,status:8,reserved:12);
}

fn options(mode: u32, scoring: u32) -> Options {
    Options {
        mode,
        scoring,
        reward: 4,
        mismatch: 3,
        gap_open: 1,
        gap_extend: 3,
        second_gap_open: 7,
        second_gap_extend: 1,
        target_prefix: 2,
        target_suffix: 5,
        ..Options::default()
    }
}

fn scalar(d: &Dag, o: Options, q: &[u8]) -> Placement {
    let second = Gap { open: 7, extend: 1 };
    let first = Gap { open: 1, extend: 3 };
    if o.mode == 4 {
        let mut l = match o.scoring {
            0 => LocalAligner::new(2, 1, 0, 2),
            1 => LocalAligner::new(4, 3, 1, 3),
            _ => LocalAligner::two_piece(4, 3, first, second),
        }
        .unwrap();
        return l.align(q, d).unwrap();
    }
    macro_rules! call {
        ($a:expr) => {{
            let mut a = $a.unwrap();
            match o.mode {
                0 => {
                    let alignment = a.align(q, d).unwrap();
                    Placement {
                        start: 0,
                        end: alignment.walk.last().copied().unwrap_or(0),
                        alignment,
                    }
                }
                1 => a.align_prefix(q, d).unwrap(),
                3 => a.align_infix(q, d).unwrap(),
                5 => a
                    .align_overlap(
                        q,
                        d,
                        FreeEnds {
                            graph_prefix: 2,
                            graph_suffix: 5,
                            ..Default::default()
                        },
                    )
                    .unwrap(),
                _ => unreachable!(),
            }
        }};
    }
    match o.scoring {
        0 => call!(graph::Aligner::new(1, 0, 1)),
        1 => call!(graph::Aligner::new(3, 1, 3)),
        _ => call!(TwoPieceAligner::new(3, first, second)),
    }
}

unsafe fn compare(results: *const Results, i: usize, p: &Placement) {
    let mut hit = MaybeUninit::uninit();
    // SAFETY: caller retains the result until the last access below. All
    // output slots are initialized only by checked, successful calls.
    unsafe {
        assert_eq!(bitfront_graph_results_get(results, i, hit.as_mut_ptr()), OK);
        let hit = hit.assume_init();
        let a = &p.alignment;
        assert_eq!(hit.score, a.score as u64);
        assert_eq!(hit.query_start..hit.query_end, a.query);
        assert_eq!((hit.start_cut, hit.end_cut), (p.start, p.end));
        assert_eq!((hit.walk_len, hit.run_count), (a.walk.len(), a.runs.len()));
        let cigar = CStr::from_ptr(hit.cigar).to_str().unwrap();
        assert_eq!(cigar.len(), hit.cigar_len);
        assert_eq!(cigar, p.cigar(CigarFormat::Extended).to_string());
        let mut v = 0;
        for (j, &id) in a.walk.iter().enumerate() {
            assert_eq!(bitfront_graph_results_vertex(results, i, j, &mut v), OK);
            assert_eq!(v, id);
        }
        assert_eq!(
            bitfront_graph_results_vertex(results, i, hit.walk_len, &mut v),
            -5
        );
        let mut slot = MaybeUninit::uninit();
        for (j, r) in a.runs.iter().enumerate() {
            assert_eq!(
                bitfront_graph_results_run(results, i, j, slot.as_mut_ptr()),
                OK
            );
            let run = slot.assume_init_read();
            let expected = match r.op {
                Op::Insert => b'I',
                Op::Delete => b'D',
                Op::Match => b'=',
                Op::Mismatch => b'X',
            };
            assert_eq!(
                (run.len, run.op, run.reserved),
                (r.len, u32::from(expected), 0)
            );
        }
        assert_eq!(
            bitfront_graph_results_run(results, i, hit.run_count, slot.as_mut_ptr()),
            -5
        );
    }
}

#[test]
fn graph_operations_match_all_public_objectives_on_gfa_and_snapshot() {
    let gfa = include_bytes!("../../../tests/fixtures/graph/branch.gfa");
    let t = Target::read_gfa(&gfa[..]).unwrap();
    let mut snapshot = vec![];
    t.write_snapshot(&mut snapshot).unwrap();
    let inputs: [&[u8]; 7] = [
        b"",
        b"ACT",
        b"AGT",
        b"GGA",
        b"\0\xff",
        b"GGAGTAA",
        b"GGAXXXXXXXXTAA",
    ];
    let queries = inputs.map(bytes);
    for wire in [gfa.as_slice(), snapshot.as_slice()] {
        let mut g = ptr::null_mut();
        // SAFETY: valid initialized options and borrowed input slices. Every
        // out pointer is disjoint. Results and handles are released once.
        unsafe {
            assert_eq!(bitfront_graph_read(bytes(wire), &mut g), OK);
            for mode in [0, 1, 3, 4, 5] {
                for scoring in 0..=2 {
                    if mode == 5 && scoring == 0 {
                        continue;
                    }
                    let o = options(mode, scoring);
                    let mut results = ptr::null_mut();
                    let mut scores = [const { MaybeUninit::uninit() }; 7];
                    let n = inputs.len();
                    assert_eq!(
                        bitfront_graph_score_many(
                            g,
                            queries.as_ptr(),
                            n,
                            &o,
                            ptr::null(),
                            scores.as_mut_ptr().cast()
                        ),
                        OK
                    );
                    assert_eq!(
                        bitfront_graph_align_many(
                            g,
                            queries.as_ptr(),
                            n,
                            &o,
                            ptr::null(),
                            &mut results
                        ),
                        OK
                    );
                    assert_eq!(bitfront_graph_results_count(results), n);
                    for (i, q) in inputs.iter().enumerate() {
                        let expected = scalar(t.dag(), o, q);
                        let score: ScoreResult = scores[i].assume_init_read();
                        assert_eq!(
                            (score.status, score.score, score.reserved),
                            (OK, expected.alignment.score as u64, 0)
                        );
                        compare(results, i, &expected);
                        let mut one = ptr::null_mut();
                        let mut single = 0;
                        let bound = Options {
                            has_cutoff: 1,
                            cutoff: score.score,
                            ..o
                        };
                        assert_eq!(bitfront_graph_score(g, queries[i], &bound, &mut single), OK);
                        assert_eq!(single, score.score);
                        assert_eq!(bitfront_graph_align(g, queries[i], &bound, &mut one), OK);
                        compare(one, 0, &expected);
                        bitfront_graph_results_free(one);
                    }
                    bitfront_graph_results_free(results);
                }
            }
            bitfront_graph_free(g);
        }
    }
}

#[test]
fn stranded_entry_points_preserve_ordinary_winners() {
    use strands::*;
    let gfa = include_bytes!("../../../tests/fixtures/graph/branch.gfa");
    let t = Target::read_gfa(&gfa[..]).unwrap();
    let pairs: [(&[u8], &[u8]); 7] = [
        (b"", b""),
        (b"ACT", b"AGT"),
        (b"GTCC", b"GGAC"),
        (b"AGT", b"ACT"),
        (b"TTTGTCCA", b"TGGACAAA"),
        (b"ACGT", b"ACGT"),
        (b"TTAGNNNNNNNTCC", b"GGANNNNNNNCTAA"),
    ];
    let queries = pairs.map(|(f, _)| bytes(f));
    let mut g = ptr::null_mut();
    // SAFETY: the input graph and queries outlive each call. All output
    // slots are disjoint and only read on success, handles freed once.
    unsafe {
        assert_eq!(bitfront_graph_read(bytes(gfa), &mut g), OK);
        for mode in [0, 1, 3, 4, 5] {
            for scoring in 0..=2 {
                if mode == 5 && scoring == 0 {
                    continue;
                }
                let o = options(mode, scoring);
                for policy in 1..=3 {
                    let mut results = ptr::null_mut();
                    let mut scores = [const { MaybeUninit::<Score>::uninit() }; 7];
                    let n = queries.len();
                    assert_eq!(
                        bitfront_graph_score_many_stranded(
                            g,
                            queries.as_ptr(),
                            n,
                            &o,
                            ptr::null(),
                            policy,
                            scores.as_mut_ptr().cast()
                        ),
                        OK
                    );
                    assert_eq!(
                        bitfront_graph_align_many_stranded(
                            g,
                            queries.as_ptr(),
                            n,
                            &o,
                            ptr::null(),
                            policy,
                            &mut results
                        ),
                        OK
                    );
                    assert_eq!(bitfront_graph_results_count(results), n);
                    for (i, (q, rc)) in pairs.iter().enumerate() {
                        let f = scalar(t.dag(), o, q);
                        let mut r = scalar(t.dag(), o, rc);
                        let a = &mut r.alignment;
                        a.query = q.len() - a.query.end..q.len() - a.query.start;
                        let better = if mode == 4 {
                            a.score > f.alignment.score
                        } else {
                            a.score < f.alignment.score
                        };
                        let (sign, expected) = if policy == 3 || (policy == 2 && better) {
                            (-1, r)
                        } else {
                            (1, f)
                        };
                        let score = scores[i].assume_init_read();
                        let value = expected.alignment.score as u64;
                        assert_eq!((score.status, score.score, score.strand), (OK, value, sign));
                        let mut direction = 0;
                        assert_eq!(
                            bitfront_graph_results_strand(results, i, &mut direction),
                            OK
                        );
                        assert_eq!(direction, sign);
                        compare(results, i, &expected);
                        let bound = Options {
                            has_cutoff: 1,
                            cutoff: value,
                            ..o
                        };
                        let mut s = MaybeUninit::uninit();
                        let mut one = ptr::null_mut();
                        assert_eq!(
                            bitfront_graph_score_stranded(
                                g,
                                queries[i],
                                &bound,
                                policy,
                                s.as_mut_ptr()
                            ),
                            OK
                        );
                        let s = s.assume_init();
                        assert_eq!((s.status, s.score, s.strand), (OK, value, sign));
                        assert_eq!(
                            bitfront_graph_align_stranded(g, queries[i], &bound, policy, &mut one),
                            OK
                        );
                        assert_eq!(bitfront_graph_results_strand(one, 0, &mut direction), OK);
                        assert_eq!(direction, sign);
                        compare(one, 0, &expected);
                        bitfront_graph_results_free(one);
                    }
                    bitfront_graph_results_free(results);
                }
            }
        }
        bitfront_graph_free(g);
    }
}

#[test]
fn compare_reports_and_support_with_fixed_rust_requests() {
    use report::*;
    use support::*;
    let data = include_bytes!("../../../tests/fixtures/graph/branch.gfa");
    let target = Target::read_gfa(&data[..]).unwrap();
    let dag = target.dag();
    let queries: [&[u8]; 8] = [
        b"",
        b"ACT",
        b"TTTGTCCA",
        b"A",
        b"GN",
        b"GGAC",
        b"ac",
        b"GATCC",
    ];
    let input = queries.map(bytes);
    let limits = [
        Some(0),
        None,
        Some(1),
        Some(3),
        Some(usize::MAX),
        None,
        Some(6),
        None,
    ];
    let bounds = limits.map(|k| Bound {
        cutoff: k.unwrap_or(0) as u64,
        has_cutoff: u32::from(k.is_some()),
        reserved: 0,
    });
    let n = queries.len();
    let mut g = ptr::null_mut();
    // SAFETY: arrays remain immutable, outputs are disjoint. All views
    // expire before report_free, and no table survives its target.
    unsafe {
        assert_eq!(bitfront_graph_read(bytes(data), &mut g), OK);
        for mode in [0, 1, 3, 4, 5] {
            for scoring in 0..=2 {
                if mode == 5 && scoring == 0 {
                    continue;
                }
                let o = options(mode, scoring);
                for policy in 1..=3 {
                    let mut worker = o.graph_worker().unwrap();
                    let strands = strands::policy(policy).unwrap();
                    let mut expected = graph::support::Support::new(
                        dag,
                        strands,
                        graph::support::Filter::ExcludeWalkTies,
                    )
                    .unwrap();
                    let mut r = ptr::null_mut();
                    let mut t = ptr::null_mut();
                    assert_eq!(
                        bitfront_graph_align_many_report(
                            g,
                            input.as_ptr(),
                            n,
                            &o,
                            bounds.as_ptr(),
                            policy,
                            3,
                            &mut r
                        ),
                        OK
                    );
                    assert_eq!(bitfront_graph_support_new(g, policy, 2, &mut t), OK);
                    let winners = bitfront_graph_report_winners(r);
                    let others = bitfront_graph_report_alternatives(r);
                    assert_eq!(bitfront_graph_results_count(winners), n);
                    for (i, &q) in queries.iter().enumerate() {
                        let row = worker
                            .strands(strands)
                            .evidence()
                            .alternatives()
                            .align(Request::new(q, limits[i]), dag)
                            .unwrap();
                        assert_eq!((*r).walk(i).unwrap(), row.walks());
                        assert_eq!((*r).comparison(i).unwrap(), row.strands().unwrap());
                        assert_eq!((*winners).placement(i).unwrap(), row.winner());
                        assert_eq!((*others).placement(i).unwrap(), row.alternative());
                        expected.observe_walks(q, &row).unwrap();
                        assert_eq!(bitfront_graph_support_observe_report(t, input[i], r, i), OK);
                    }
                    bitfront_graph_report_free(r);
                    for integrated in [false, true] {
                        if integrated {
                            assert_eq!(bitfront_graph_support_clear(t), OK);
                            let mut progress = MaybeUninit::uninit();
                            assert_eq!(
                                bitfront_graph_support_align_many(
                                    t,
                                    input.as_ptr(),
                                    n,
                                    &o,
                                    bounds.as_ptr(),
                                    progress.as_mut_ptr()
                                ),
                                OK
                            );
                            let progress = progress.assume_init();
                            assert_eq!((progress.status, progress.processed), (OK, n));
                        }
                        let mut out = MaybeUninit::uninit();
                        assert_eq!(bitfront_graph_support_totals(t, out.as_mut_ptr()), OK);
                        let actual = out.assume_init();
                        let want = expected.totals();
                        assert_eq!(
                            (
                                actual.reads,
                                actual.accepted,
                                actual.misses,
                                actual.unpaired,
                                actual.excluded,
                                actual.visits,
                                actual.traversals,
                                actual.walk_ties
                            ),
                            (
                                want.reads,
                                want.accepted,
                                want.misses,
                                want.unpaired,
                                want.excluded,
                                want.visits,
                                want.traversals,
                                want.walk_ties.unwrap()
                            )
                        );
                        assert_eq!(actual.vertex_count, expected.vertices().len());
                        assert_eq!(actual.edge_count, expected.edges().len());
                        for (index, v) in expected.vertices().enumerate() {
                            let mut slot = MaybeUninit::uninit();
                            assert_eq!(
                                bitfront_graph_support_vertex(t, index, slot.as_mut_ptr()),
                                OK
                            );
                            let r = slot.assume_init();
                            assert_eq!(
                                (r.id, r.matches, r.mismatches, r.deletions),
                                (v.id, v.matches, v.mismatches, v.deletions)
                            );
                        }
                        for (index, e) in expected.edges().enumerate() {
                            let mut slot = MaybeUninit::uninit();
                            assert_eq!(
                                bitfront_graph_support_edge(t, index, slot.as_mut_ptr()),
                                OK
                            );
                            let r = slot.assume_init();
                            assert_eq!((r.from, r.to, r.traversals), (e.from, e.to, e.traversals));
                        }
                    }
                    bitfront_graph_support_free(t);
                }
            }
        }
        bitfront_graph_free(g);
    }
}

#[test]
fn failed_report_slots_do_not_move_and_support_keeps_a_prefix() {
    use report::*;
    use support::*;
    let mut o = options(5, 1);
    o.query_prefix = 1;
    let qs = [bytes(b"GTCC"), bytes(b""), bytes(b"UU"), bytes(b"GGAC")];
    let mut g = ptr::null_mut();
    let mut r = ptr::null_mut();
    let mut table = ptr::null_mut();
    // SAFETY: the only malformed inputs are nulls and invalid flags.
    // All live handles are freed after the last read of their outputs.
    unsafe {
        assert_eq!(bitfront_graph_read(bytes(b"S\tx\tGGAC\n"), &mut g), OK);
        assert_eq!(bitfront_graph_support_new(g, 2, 3, &mut table), OK);
        let mut status = MaybeUninit::uninit();
        let mut summary = MaybeUninit::uninit();
        for flags in 1..=3 {
            assert_eq!(
                bitfront_graph_align_many_report(
                    g,
                    qs.as_ptr(),
                    qs.len(),
                    &o,
                    ptr::null(),
                    2,
                    flags,
                    &mut r
                ),
                OK
            );
            let mut out = MaybeUninit::uninit();
            for (i, code) in [0, -2, -8, 0].into_iter().enumerate() {
                assert_eq!(
                    bitfront_graph_results_get(
                        bitfront_graph_report_winners(r),
                        i,
                        out.as_mut_ptr()
                    ),
                    code
                );
                if code < 0 {
                    assert_eq!(
                        bitfront_graph_support_observe_report(table, qs[i], r, i),
                        code
                    );
                }
            }
            if flags != 3 {
                assert_eq!(
                    bitfront_graph_support_observe_report(table, qs[0], r, 0),
                    -9
                );
            }
            bitfront_graph_report_free(r);
        }
        assert_eq!(
            bitfront_graph_support_align_many(
                table,
                qs.as_ptr(),
                4,
                &o,
                ptr::null(),
                status.as_mut_ptr()
            ),
            OK
        );
        let prefix = status.assume_init_read();
        assert_eq!((prefix.processed, prefix.status), (1, -2));
        assert_eq!(
            bitfront_graph_support_totals(table, summary.as_mut_ptr()),
            OK
        );
        assert_eq!(summary.assume_init_read().reads, 1);
        let bad_bounds = [0, 0, 2, 0].map(|v| Bound {
            cutoff: 0,
            has_cutoff: v,
            reserved: 0,
        });
        assert_eq!(
            bitfront_graph_support_align_many(
                table,
                qs.as_ptr(),
                4,
                &o,
                bad_bounds.as_ptr(),
                status.as_mut_ptr()
            ),
            -2
        );
        assert_eq!(
            bitfront_graph_support_totals(table, summary.as_mut_ptr()),
            OK
        );
        assert_eq!(summary.assume_init_read().reads, 1);
        bitfront_graph_support_free(table);
        bitfront_graph_free(g);
    }
}
