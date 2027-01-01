//! Manually assembled placements. No solver or trusted-path shortcut.
use super::*;
use bitfront::{Op, Run, graph::Alignment};
use std::ops::Range;

fn placement(
    start: usize,
    query: Range<usize>,
    walk: &[usize],
    edits: &[(Op, usize)],
) -> Placement {
    Placement {
        start,
        end: walk.last().copied().unwrap_or(start),
        alignment: Alignment {
            score: 0,
            query,
            walk: walk.to_vec(),
            runs: edits.iter().map(|&(op, len)| Run { op, len }).collect(),
        },
    }
}

fn chain(ids: &[usize]) -> Target {
    let nodes: Vec<_> = ids.iter().map(|&id| (id, b'A')).collect();
    let edges: Vec<_> = std::iter::once(SOURCE)
        .chain(ids.iter().copied())
        .zip(ids.iter().copied().chain([SINK]))
        .collect();
    Target::from(Dag::new(&nodes, &edges).unwrap())
}

#[test]
fn adjacent_runs_extreme_ids_and_short_writes() {
    let ids = [1, 9, 10, 99, 100, SINK - 1, 3];
    let t = chain(&ids);
    let q = b"AAAAAAA";
    let p = placement(SOURCE, 0..7, &ids, &[(Op::Match, 1), (Op::Match, 6)]);
    let name = "r\0\t %*π\u{7f}";
    let want = format!(
        "r%00%09%20%25%2A%CF%80%7F\t7\t0\t7\t+\t>v1>v9>v10>v99>v100>v{}>v3\t7\t0\t7\t7\t7\t255\tcg:Z:7=\tNM:i:0\n",
        SINK - 1
    );

    struct Short {
        data: Vec<u8>,
        limit: usize,
        interrupt: bool,
    }
    impl Write for Short {
        fn write(&mut self, data: &[u8]) -> io::Result<usize> {
            if std::mem::take(&mut self.interrupt) {
                return Err(io::ErrorKind::Interrupted.into());
            }
            if self.data.len() == self.limit {
                return Err(io::ErrorKind::BrokenPipe.into());
            }
            let n = data.len().min(3).min(self.limit - self.data.len());
            self.data.extend(&data[..n]);
            Ok(n)
        }
        fn flush(&mut self) -> io::Result<()> {
            panic!("the caller owns the flush")
        }
    }
    for limit in 0..=want.len() {
        let mut sink = Short {
            data: vec![],
            limit,
            interrupt: true,
        };
        let wrote = t.write_gaf(&mut sink, name, q, Some(&p));
        if limit < want.len() {
            assert!(matches!(wrote, Err(Error::Io(e)) if e.kind() == io::ErrorKind::BrokenPipe));
        } else {
            assert!(wrote.unwrap());
        }
        assert_eq!(sink.data, &want.as_bytes()[..limit]);
    }
}

#[test]
fn sparse_segment_ids_with_two_partial_segments_and_both_gaps() {
    let t = Target::read_gfa(
        &b"S\tz\tTTAC\tbi:Z:100\nS\ta\tGTT\tbi:Z:10\nS\tm\tCAGG\tbi:Z:900\n\
        L\tz\t+\ta\t+\t0M\nL\ta\t+\tm\t+\t0M\n"[..],
    )
    .unwrap();
    let p = placement(
        101,
        1..8,
        &[102, 103, 10, 11, 12, 900, 901],
        &[
            (Op::Match, 2),
            (Op::Insert, 1),
            (Op::Delete, 1),
            (Op::Mismatch, 1),
            (Op::Match, 3),
        ],
    );
    let saved = Target::read_snapshot(snapshot(&t).as_slice()).unwrap();
    for target in [&t, &saved] {
        assert_eq!(
            wire(target, b"!ACQNTCA?", Some(&p)),
            "r\t9\t1\t8\t+\t>z>a>m\t11\t2\t9\t5\t8\t255\tcg:Z:2=1I1D1X3=\tNM:i:3\n"
        );
    }
}

#[test]
fn validate_every_cut_step_and_edit_before_any_write() {
    let t = chain(&[1, 3, 2, 4, 5]);
    let aligned = || placement(1, 0..3, &[3, 2, 4], &[(Op::Match, 3)]);
    let reject = |p: &Placement| {
        let mut out = Vec::new();
        let error = t.write_gaf(&mut out, "r", b"AAA", Some(p)).unwrap_err();
        assert!(out.is_empty());
        assert!(matches!(error, Error::Alignment(_) | Error::TooLarge));
    };
    let ok = wire(&t, b"AAA", Some(&aligned()));
    assert!(ok.contains("\t>v3>v2>v4\t"));
    for start in [SOURCE, 2, 3, 99, SINK] {
        let mut p = aligned();
        p.start = start;
        reject(&p);
    }
    for walk in [
        [3, 2, SINK],
        [3, 2, SOURCE],
        [3, 2, 99],
        [3, 4, 5],
        [3, 2, 5],
        [3, 3, 2],
        [3, 1, 2],
        [3, 2, 1],
        [2, 3, 4],
    ] {
        reject(&placement(1, 0..3, &walk, &[(Op::Match, 3)]));
    }
    let mut p = aligned();
    p.end = 2;
    reject(&p);
    let mut p = aligned();
    p.alignment.query.end = 4;
    reject(&p);
    p.alignment.query.start = 5;
    reject(&p);
    for ops in [
        [(Op::Match, 3), (Op::Delete, 0)],
        [(Op::Match, 2), (Op::Mismatch, 1)],
        [(Op::Insert, 1), (Op::Match, 2)],
        [(Op::Match, 1), (Op::Delete, usize::MAX)],
    ] {
        reject(&placement(1, 0..3, &[3, 2, 4], &ops));
    }
    // Even omissions have to be structurally valid.
    reject(&placement(123, 0..0, &[], &[]));
    reject(&placement(1, 0..0, &[3, 4], &[(Op::Delete, 2)]));
    let unpaired = placement(1, 0..0, &[3, 2], &[(Op::Delete, 2)]);
    assert_eq!(wire(&t, b"AAA", Some(&unpaired)), "");
    assert_eq!(wire(&t, b"AAA", Some(&aligned())), ok);
}

#[test]
fn validation_precedes_ambiguous_late_name_and_omission_precedes_name_checks() {
    let t = Target::read_gfa(&b"S\ta\tAA\nS\tz:7-8\tC\nL\ta\t+\tz:7-8\t+\t0M\n"[..]).unwrap();
    let p = placement(SOURCE, 0..3, &[1, 2, 3], &[(Op::Match, 3)]);
    let mut out = vec![];
    assert!(matches!(
        t.write_gaf(&mut out, "r", b"AAA", Some(&p)),
        Err(Error::Alignment(_))
    ));
    assert!(matches!(
        t.write_gaf(&mut out, "r", b"AAC", Some(&p)),
        Err(Error::Unrepresentable(_))
    ));
    let p = placement(2, 0..0, &[3], &[(Op::Delete, 1)]);
    assert!(!t.write_gaf(&mut out, "", b"", Some(&p)).unwrap());
    assert!(out.is_empty());
}

#[test]
#[cfg(not(target_family = "wasm"))]
fn concurrent_first_use_on_a_sparse_internal_cut() {
    let t = chain(&[3, 77, 8100, SINK - 8, 29]);
    let p = placement(8100, 0..2, &[SINK - 8, 29], &[(Op::Match, 2)]);
    let row = format!(
        "r\t2\t0\t2\t+\t>v{}>v29\t2\t0\t2\t2\t2\t255\tcg:Z:2=\tNM:i:0\n",
        SINK - 8
    );
    let ready = std::sync::Barrier::new(8);
    std::thread::scope(|s| {
        for _ in 0..8 {
            s.spawn(|| {
                ready.wait();
                for _ in 0..8 {
                    assert_eq!(wire(&t, b"AA", Some(&p)), row);
                }
            });
        }
    });
}

#[test]
fn byte_segments_follow_walk_order_across_both_id_layouts() {
    for ids in [[3, 1, 2], [3, 17, 2], [8, 9, 10]] {
        // Alphabetic, numeric and topological orders can all differ.
        let [x, y, z] = ids;
        let text = format!(
            "S\tm\tA\tbi:Z:{x}\nS\tz\tC\tbi:Z:{y}\nS\ta\tG\tbi:Z:{z}\n\
             L\tm\t+\tz\t+\t0M\nL\tz\t+\ta\t+\t0M\n"
        );
        let graph = Target::read_gfa(text.as_bytes()).unwrap();
        let saved = Target::read_snapshot(snapshot(&graph).as_slice()).unwrap();
        for t in [&graph, &saved] {
            let p = placement(SOURCE, 0..3, &ids, &[(Op::Match, 3)]);
            assert_eq!(
                wire(t, b"ACG", Some(&p)),
                "r\t3\t0\t3\t+\t>m>z>a\t3\t0\t3\t3\t3\t255\tcg:Z:3=\tNM:i:0\n"
            );
            let suffix = placement(x, 0..2, &ids[1..], &[(Op::Match, 2)]);
            assert_eq!(
                wire(t, b"CG", Some(&suffix)),
                "r\t2\t0\t2\t+\t>z>a\t2\t0\t2\t2\t2\t255\tcg:Z:2=\tNM:i:0\n"
            );
        }
    }
}

#[test]
fn every_partial_interval_ignores_an_ambiguous_name_off_the_walk() {
    let text = format!(
        "S\tz\tACT\tbi:Z:{}\nS\ta\tC\tbi:Z:1\nS\tm:2-x\tGGT\tbi:Z:8\n\
         L\tz\t+\ta\t+\t0M\nL\ta\t+\tm:2-x\t+\t0M\n",
        SINK - 3
    );
    let ids = [SINK - 3, SINK - 2, SINK - 1, 1, 8, 9, 10];
    let word = b"ACTCGGT";
    let parts = [("z", 0..3), ("a", 3..4), ("m:2-x", 4..7)];
    for extra in ["", "S\tref:12-34\tA\tbi:Z:55\n"] {
        let graph = Target::read_gfa(format!("{text}{extra}").as_bytes()).unwrap();
        let saved = Target::read_snapshot(snapshot(&graph).as_slice()).unwrap();
        for i in 0..ids.len() {
            for j in i + 1..=ids.len() {
                let start = if i == 0 { SOURCE } else { ids[i - 1] };
                let n = j - i;
                let p = placement(start, 0..n, &ids[i..j], &[(Op::Match, n)]);
                let mut path = String::new();
                let (mut length, mut offset) = (0, 0);
                for (name, span) in &parts {
                    if span.contains(&i) {
                        offset = i - span.start;
                    }
                    if i < span.end && span.start < j {
                        path.push('>');
                        path.push_str(name);
                        length += span.len();
                    }
                }
                let want = format!(
                    "r\t{n}\t0\t{n}\t+\t{path}\t{length}\t{offset}\t{}\t{n}\t{n}\t255\tcg:Z:{n}=\tNM:i:0\n",
                    offset + n
                );
                for t in [&graph, &saved] {
                    assert_eq!(wire(t, &word[i..j], Some(&p)), want);
                }
            }
        }
    }
}
