use crate::{Alignment, AlignmentSteps, MappedPosition::{Byte, Gap}, Op, Run, affine::{Aligner, Mode}};

// Expand the path independently of Steps. A projected interval is the slice
// of columns delimited by its source bytes, counted in destination bytes.
fn check(path: &impl AlignmentSteps, runs: &[Run], q: usize, t: usize) {
    for forward in [true, false] {
        let (mut src, base, src_only, dst_only) = if forward {
            (q, t, Op::Insert, Op::Delete)
        } else {
            (t, q, Op::Delete, Op::Insert)
        };
        let mut dst = base;
        let mut columns = Vec::new();
        for &Run { op, len } in runs {
            for _ in 0..len {
                columns.push(((op != dst_only).then_some(src), (op != src_only).then_some(dst)));
                src += usize::from(op != dst_only);
                dst += usize::from(op != src_only);
            }
        }
        let column = |p| columns.iter().position(|&(s, _)| s == Some(p));
        let boundary = |i| base + columns[..i].iter().filter(|(_, d)| d.is_some()).count();
        let map = |p, forward| if forward { path.query_to_target(p) } else { path.target_to_query(p) };
        for start in (0..=src + 1).chain([usize::MAX]) {
            let expected = column(start).map(|i| columns[i].1.map_or_else(|| Gap(boundary(i)), Byte));
            assert_eq!(map(start, forward), expected, "{runs:?} {forward} {start}");
            if let Some(Byte(p)) = expected {
                assert_eq!(map(p, !forward), Some(Byte(start)));
            }
            for end in (0..=src + 1).chain([usize::MAX]) {
                let expected = if start < end {
                    column(start).zip(column(end - 1)).map(|(i, j)| boundary(i)..boundary(j + 1))
                } else {
                    None
                };
                let actual = if forward {
                    path.project_query_range(start..end)
                } else {
                    path.project_target_range(start..end)
                };
                assert_eq!(actual, expected, "{runs:?} {forward} {start}..{end}");
            }
        }
    }
}

#[test]
fn project_both_paths_in_original_coordinates() {
    let mut a = Aligner::new(2, 3, 1).unwrap();
    for (q, t) in [
        (b"".as_slice(), b"".as_slice()), (b"abc", b""), (b"", b"abc"),
        (b"abc", b"abc"), (b"abc", b"axc"), (b"ACGTAC", b"TTACGATACGG"),
        (b"ACGATAC", b"TTACGTACGG"), (b"ABCD", b"..ABCD.."), (b"..ABCD..", b"ABCD"),
    ] {
        for hit in [
            crate::align(q, t).unwrap(), crate::prefix_align(q, t).unwrap(),
            crate::suffix_align(q, t).unwrap(), crate::infix_align(q, t).unwrap(),
        ] {
            check(&hit, &hit.runs, 0, hit.target.start);
        }
        for mode in [Mode::Global, Mode::Prefix, Mode::Suffix, Mode::Infix] {
            let hit = a.align(q, t, mode).unwrap();
            check(&hit, &hit.runs, hit.query.start, hit.target.start);
        }
    }
    let free = Mode::EndsFree { query_prefix: 2, query_suffix: 1, target_prefix: 0, target_suffix: 2 };
    let hit = a.align(b"__ACGTAC", b"ACGATAC__", free).unwrap();
    assert_eq!((&hit.query, &hit.target), (&(2..8), &(0..7)));
    check(&hit, &hit.runs, 2, 0);
    let empty = a.align(b"__", b"__", free).unwrap();
    assert!(empty.runs.is_empty());
    check(&empty, &empty.runs, 2, 0);
}

#[test]
fn project_local_paths_with_two_internal_origins() {
    for (q, t) in [
        (b"xxABCDEFy".as_slice(), b"zABC!DEFww".as_slice()),
        (b"xACGTy", b"zATGTw"), (b"AAA", b"TTT"),
    ] {
        for (a, b) in [(q, t), (t, q)] {
            let hit = crate::local::align(a, b).unwrap();
            check(&hit, &hit.runs, hit.query.start, hit.target.start);
        }
    }
}

#[test]
fn opposing_gaps_and_partial_runs_at_both_boundaries() {
    use Op::*;
    // Fix the path rather than requiring any particular traceback through ties.
    let runs = [(Delete, 2), (Match, 3), (Insert, 2), (Delete, 3), (Mismatch, 2),
                (Insert, 1), (Match, 2), (Delete, 1), (Insert, 3)]
        .into_iter().map(|(op, len)| Run { op, len }).collect();
    let hit = Alignment { score: 14, target: 3..16, runs };
    check(&hit, &hit.runs, 0, 3);
}

#[test]
fn last_representable_boundary_needs_no_column_buffer() {
    let n = usize::MAX;
    let hit = Alignment { score: 0, target: 0..n, runs: vec![Run { op: Op::Match, len: n }] };
    assert_eq!(hit.target_to_query(n - 1), Some(Byte(n - 1)));
    assert_eq!(hit.project_query_range(1..n), Some(1..n));
    assert_eq!(hit.query_to_target(n), None);
}
