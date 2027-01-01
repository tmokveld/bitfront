//! Interchange checks with hand-built wire data and independent GAF replay.
#[path = "graph_io/gaf.rs"]
mod gaf;

use bitfront::{
    graph::{
        Aligner, BuildError, Dag, LocalAligner, Placement, SINK, SOURCE,
        batch::{self, Mode, Scoring},
        io::{Error, Target},
    },
    poa::Graph,
};
use std::{
    collections::BTreeMap,
    io::{self, BufReader, Write},
};

const BRANCH: &[u8] = include_bytes!("fixtures/graph/branch.gfa");

fn snapshot(t: &Target) -> Vec<u8> {
    let mut bytes = vec![];
    t.write_snapshot(&mut bytes).unwrap();
    bytes
}

fn gfa(t: &Target) -> Vec<u8> {
    let mut bytes = vec![];
    t.write_gfa(&mut bytes).unwrap();
    bytes
}

fn assert_dag(a: &Dag, b: &Dag) {
    assert_eq!(
        a.nodes().collect::<BTreeMap<_, _>>(),
        b.nodes().collect::<BTreeMap<_, _>>()
    );
    let mut x: Vec<_> = a.edges().collect();
    let mut y: Vec<_> = b.edges().collect();
    x.sort();
    y.sort();
    assert_eq!(x, y);
    for mode in [
        Mode::Global,
        Mode::Prefix,
        Mode::Infix,
        Mode::Overlap(Default::default()),
        Mode::Local { reward: 3 },
    ] {
        let mut worker = batch::Aligner::new(Scoring {
            mode,
            ..Default::default()
        })
        .unwrap();
        let qs: &[&[u8]] = &[b"", b"G", b"AGT", b"AC", b"AGC", b"ACT", b"A\0", b"\xff"];
        assert_eq!(worker.align_batch(qs, a), worker.align_batch(qs, b));
    }
}

#[test]
fn reference_order_mapping_and_paths_are_independent_of_storage() {
    let t = Target::read_gfa(BRANCH).unwrap();
    let mut permuted = String::from("# any order\r\nP\tp\tleft+,g+,right+\t0M,0M\r\n");
    for line in str::from_utf8(BRANCH).unwrap().lines().rev() {
        permuted.push_str(line);
        permuted.push_str("\r\n");
    }
    permuted.push_str("P\tq\tc+\t*");
    let other = Target::read(BufReader::with_capacity(1, permuted.as_bytes())).unwrap();
    let paths = |t: &Target| {
        t.paths()
            .map(|(n, s)| (n.to_owned(), s.collect::<Vec<_>>().join(",")))
            .collect::<Vec<_>>()
    };
    assert_eq!(
        paths(&other),
        [
            ("p".into(), "left,g,right".into()),
            ("q".into(), "c".into())
        ]
    );
    assert_dag(t.dag(), other.dag());
    assert_eq!(
        t.segments().collect::<Vec<_>>(),
        [("c", 1..2), ("g", 2..3), ("left", 3..6), ("right", 6..9)]
    );
    for (name, ids) in t.segments() {
        for (offset, id) in ids.clone().enumerate() {
            assert_eq!(t.coordinate(id), Some((name, offset)));
            assert_eq!(other.id_at(name, offset), Some(id));
        }
        assert_eq!(t.id_at(name, ids.len()), None);
    }
    for id in [SOURCE, 9, SINK] {
        assert_eq!(t.coordinate(id), None);
    }
    assert_eq!(t.id_at("no", 0), None);
    assert_eq!(t.id_at("left", usize::MAX), None);
    let canonical = snapshot(&other);
    for saved in [gfa(&other), canonical.clone()] {
        let restored = Target::read(BufReader::with_capacity(1, saved.as_slice())).unwrap();
        assert_eq!(snapshot(&restored), canonical);
        assert_eq!(gfa(&restored), gfa(&other));
        assert_eq!(paths(&restored), paths(&other));
        assert_dag(other.dag(), restored.dag());
    }
    let t = Target::read_gfa(&b"S\tA\tA.\tLN:i:2\tRC:i:13\nS\ta\tg=\tSN:Z:ref\n"[..]).unwrap();
    let mut a = Aligner::new(2, 5, 1).unwrap();
    assert_eq!(a.score(b"A.", t.dag()), Ok(0));
    assert_eq!(a.score(b"g=", t.dag()), Ok(0));
    assert_eq!(a.score(b"G=", t.dag()), Ok(2));
    assert!(!str::from_utf8(&gfa(&t)).unwrap().contains("SN:"));
}

#[test]
fn gfa_rejects_bad_records_with_locations() {
    for (text, field) in [
        ("H\tVN:Z:2.0", 2),
        ("S\tX", 3),
        ("S\tX\t*", 3),
        ("S\tX\t", 3),
        ("S\tX\tA-", 3),
        ("S\tX\tÅ", 3),
        ("S\tX\tA\tRC:i:1\tXX:Z:λ", 5),
        ("S\tX\tA\tRC:i:1\tbi:Z:9", 5),
        ("S\tX\tA\tLN:i:2", 4),
        ("S\tX\tA\tLN:Z:1", 4),
        ("S\tX\tA\tLN:i:1\tLN:i:1", 5),
        ("S\tX\tA\tXX", 4),
        ("S\tX\tA\tbi:Z:0", 4),
        ("S\tX\tA\tbi:Z:18446744073709551615", 4),
        ("S\t\tA", 2),
        ("S\tA A\tT", 2),
        ("S\t=a\tA", 2),
        ("S\t*s\tA", 2),
        ("S\ts\tC", 2),
        ("S\ts,t\tA", 2),
        ("L\ts\t+\tx\t+\t0M", 4),
        ("L\tx\t+\ts\t+\t0M", 2),
        ("L\ts\t-\tt\t+\t0M", 3),
        ("L\ts\t+\tt\t-\t0M", 5),
        ("L\ts\t+\tt\t+\t*", 6),
        ("L\ts\t+\tt\t+\t1M", 6),
        ("L\ts\t+\tt\t+", 6),
        ("L\ts\t+\tt\t+\t0M", 2),
        ("P\ts\ts+\t*", 2),
        ("P\tp\tu+\t*", 3),
        ("P\tp\ts-,t+\t*", 3),
        ("P\tp\ts+,t+\t0M,0M", 4),
        ("P\tp\ts+,t+\t1M", 4),
        ("P\tp\tt+,s+\t*", 3),
        ("P\tp\ts+;t+\t*", 3),
        ("P\tp\t\t*", 3),
        ("P\tp\ts+\t0M", 4),
        ("W\tw", 1),
        ("J\tj", 1),
        ("C\tc", 1),
        ("Q\tq", 1),
    ] {
        let data = format!("S\ts\tA\nL\ts\t+\tt\t+\t0M\nS\tt\tA\n{text}\n");
        let err = Target::read_gfa(data.as_bytes()).unwrap_err();
        assert!(
            matches!(err,Error::Gfa {line:4, field:f,..} if f==field),
            "{text}: {err}"
        );
    }
    for (data, expected) in [
        ("S\tfirst\tAC\tbi:Z:91\nS\tsecond\tGT\tRC:i:2\tbi:Z:90", 5),
        ("S\tfirst\tAC\tbi:Z:91\nS\tsecond\tGT\tLN:i:2", 2),
    ] {
        assert!(matches!(Target::read_gfa(data.as_bytes()),
            Err(Error::Gfa { line: 2, field, .. }) if field == expected));
    }
    for data in [
        "",
        "# comment\nH\tVN:Z:1.0",
        "S\ts\tA\nL\ts\t+\ts\t+\t0M",
        "S\ts\tA\nS\tt\tT\nL\ts\t+\tt\t+\t0M\nL\tt\t+\ts\t+\t0M",
        "S\ts\tA\nP\tp\ts+\t*\nP\tp\ts+\t*",
        "S\ts\tA\tbi:Z:1\nS\tt\tT",
        "S\ts\tAC\tbi:Z:3\nS\tt\tTC\tbi:Z:4",
    ] {
        assert!(
            matches!(Target::read_gfa(data.as_bytes()), Err(Error::Gfa { .. })),
            "{data}"
        );
    }
}

#[test]
fn arbitrary_ids_and_duplicates_survive_gfa_and_bfg() {
    let d = Dag::new(
        &[(SINK - 1, b'A'), (13, b'A'), (5, b'C')],
        &[
            (SOURCE, SINK - 1),
            (SOURCE, 13),
            (13, 5),
            (SINK - 1, 5),
            (5, SINK),
        ],
    )
    .unwrap();
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let before = a.align(b"AC", &d).unwrap();
    assert_eq!(before.walk, [13, 5]);
    let mut data = Vec::new();
    d.write_gfa(&mut data).unwrap();
    let t = Target::read_gfa(data.as_slice()).unwrap();
    assert_eq!(t.id_at("v13", 0), Some(13));
    assert_eq!(gfa(&t), data);
    assert_dag(&d, t.dag());
    let t = Target::read_snapshot(snapshot(&t).as_slice()).unwrap();
    assert_eq!(t.coordinate(SINK - 1).unwrap().0, format!("v{}", SINK - 1));
    assert_dag(&d, t.dag());
}

#[test]
fn progressive_read_paths_are_separate_from_frozen_topology() {
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let mut g = Graph::from_read(b"AC").unwrap();
    let insertion = g.add_with_path(&mut a, b"AGC").unwrap();
    assert_eq!(insertion.alignment.walk, [1, 2]);
    assert_eq!(insertion.read_path, [1, 3, 2]);
    g.add(&mut a, b"AC").unwrap();
    assert_eq!(g.consensus().unwrap().sequence, b"AC");
    let rows: Vec<Vec<u8>> = g
        .msa()
        .map(|row| row.map(|v| v.unwrap_or(b'-')).collect())
        .collect();
    assert_eq!(rows, [b"A-C", b"AGC", b"A-C"]);
    let mut bytes = vec![];
    g.write_gfa(&mut bytes).unwrap();
    let mut streamed = vec![];
    g.dag().write_gfa(&mut streamed).unwrap();
    for index in 0..g.paths().len() {
        g.write_gfa_path(index, &mut streamed).unwrap();
    }
    assert_eq!(bytes, streamed);
    assert!(g.write_gfa_path(3, &mut streamed).is_err());
    assert!(
        Graph::from_read(b"")
            .unwrap()
            .write_gfa_path(0, &mut streamed)
            .is_err()
    );
    assert_eq!(bytes, streamed);
    let t = Target::read_gfa(bytes.as_slice()).unwrap();
    let paths: BTreeMap<_, _> = t
        .paths()
        .map(|(name, steps)| {
            (
                name,
                steps.map(|s| t.id_at(s, 0).unwrap()).collect::<Vec<_>>(),
            )
        })
        .collect();
    for (i, path) in g.paths().enumerate() {
        assert_eq!(paths[format!("read{i}").as_str()], path);
    }
    assert_dag(g.dag(), t.dag());
    bytes.clear();
    g.dag().write_snapshot(&mut bytes).unwrap();
    // Hand-encoded BFG v1. Three nodes (1 A, 2 C, 3 G) and the edges
    // (0,1), (1,2), (1,3), (2,SINK), (3,2). No segment metadata.
    let wire = include_bytes!("fixtures/graph/reads.bfg");
    assert_eq!(bytes.as_slice(), wire);
    let frozen = Target::read(wire.as_slice()).unwrap();
    assert_dag(g.dag(), frozen.dag());
    assert_eq!(frozen.paths().len(), 0);
    g.add(&mut a, b"G").unwrap();
    assert_ne!(a.score(b"G", frozen.dag()).unwrap(), 0);
}

#[test]
fn unrepresentable_graphs_fail_before_output_and_snapshots_stay_exact() {
    for (nodes, edges) in [
        (vec![], vec![(0, SINK)]),
        (vec![(7, b'A')], vec![(0, 7), (7, SINK), (0, SINK)]),
        (
            vec![(7, b'A'), (5, b'C')],
            vec![(0, 7), (7, 5), (0, 5), (5, SINK)],
        ),
        (
            vec![(7, b'A'), (5, b'C')],
            vec![(0, 7), (7, 5), (7, SINK), (5, SINK)],
        ),
        (
            vec![(SINK - 1, 255), (5, 0)],
            vec![(0, SINK - 1), (SINK - 1, 5), (5, SINK)],
        ),
    ] {
        let d = Dag::new(&nodes, &edges).unwrap();
        let mut out = vec![];
        assert!(
            d.write_gfa(&mut out)
                .unwrap_err()
                .to_string()
                .contains("snapshot")
        );
        assert!(out.is_empty());
        d.write_snapshot(&mut out).unwrap();
        let copy = Target::read_snapshot(out.as_slice()).unwrap();
        assert_eq!(snapshot(&copy), out);
        assert_dag(&d, copy.dag());
    }
    let d = Graph::from_read(&(0..=255).collect::<Vec<u8>>()).unwrap();
    let mut bytes = vec![];
    d.dag().write_snapshot(&mut bytes).unwrap();
    assert_dag(d.dag(), Target::read(bytes.as_slice()).unwrap().dag());
}

fn put(bytes: &mut Vec<u8>, n: u64) {
    bytes.extend(n.to_le_bytes());
}
fn set(bytes: &mut [u8], at: usize, n: u64) {
    bytes[at..at + 8].copy_from_slice(&n.to_le_bytes());
}

// Construct the bytes independently of both Rust codecs. A path on a
// segment with two bytes and a gap in the space of stable IDs.
fn example() -> Vec<u8> {
    let mut bytes = b"\x89BFG\x01\0\0\0".to_vec();
    for n in [2, 3, 1, 1] {
        put(&mut bytes, n);
    }
    put(&mut bytes, 8);
    bytes.push(b'A');
    put(&mut bytes, 9);
    bytes.push(b'G');
    for n in [0, 8, 8, 9, 9, u64::MAX, 8, 2, 3] {
        put(&mut bytes, n);
    }
    bytes.extend(b"seq");
    put(&mut bytes, 1);
    bytes.push(b'p');
    put(&mut bytes, 1);
    put(&mut bytes, 0);
    bytes
}

#[test]
fn independent_snapshot_lengths_topology_and_mapping_validation() {
    let bytes = example();
    let t = Target::read_snapshot(bytes.as_slice()).unwrap();
    assert_eq!(t.id_at("seq", 1), Some(9));
    assert_eq!(t.coordinate(8), Some(("seq", 0)));
    assert_eq!(snapshot(&t), bytes);
    for n in 0..bytes.len() {
        assert!(Target::read_snapshot(&bytes[..n]).is_err(), "{n}");
    }
    let mut junk = bytes.clone();
    junk.push(0);
    assert!(Target::read_snapshot(junk.as_slice()).is_err());
    for (at, value) in [
        (0, 0),
        (4, 2),
        (6, 1),
        (8, u64::MAX),
        (16, u64::MAX),
        (24, u64::MAX),
        (32, u64::MAX),
        (40, 0),
        (40, u64::MAX),
        (49, 8),
        (58, 9),
        (66, 99),
        (74, 0),
        (82, 0),
        (90, 10),
        (98, 8),
        (106, 7),
        (114, 0),
        (114, u64::MAX),
        (122, 0),
        (122, u64::MAX),
        (133, u64::MAX),
        (142, 2),
        (150, 1),
    ] {
        let mut bad = bytes.clone();
        set(&mut bad, at, value);
        assert!(
            Target::read_snapshot(bad.as_slice()).is_err(),
            "{at} {value}"
        );
    }
    for at in [130, 141] {
        let mut bad = bytes.clone();
        bad[at] = 255;
        assert!(Target::read_snapshot(bad.as_slice()).is_err());
    }
    // An extra entry inside a mapped segment cannot be exported as a link.
    let mut bad = bytes.clone();
    set(&mut bad, 16, 4);
    bad.splice(74..74, [0u64.to_le_bytes(), 9u64.to_le_bytes()].concat());
    assert!(matches!(
        Target::read_snapshot(bad.as_slice()),
        Err(Error::Snapshot {
            section: "edge",
            ..
        })
    ));
    // A raw, sorted, closed cycle is still illegal.
    let mut bad = bytes[..106].to_vec();
    set(&mut bad, 24, 0);
    set(&mut bad, 32, 0);
    set(&mut bad, 16, 4);
    bad.splice(90..90, [9u64.to_le_bytes(), 8u64.to_le_bytes()].concat());
    let problem = Target::read_snapshot(bad.as_slice()).unwrap_err();
    let Error::Topology {
        source: BuildError::Cycle(id),
        node: Some(record),
    } = problem
    else {
        panic!("{problem}")
    };
    assert!(matches!(id, 8 | 9));
    assert_eq!(problem.snapshot_record(), Some(("node", id - 8)));
    assert_eq!(record, id - 8);
}

#[test]
fn wire_ids_and_lengths_do_not_wrap_on_narrow_hosts() {
    // This is a real vertex on a wide host. Only u64::MAX denotes
    // the wire sink, even when the native sink is 0xffff_ffff.
    let v = u64::from(u32::MAX);
    let mut bytes = b"\x89BFG\x01\0\0\0".to_vec();
    for n in [1, 2, 0, 0, v] {
        put(&mut bytes, n);
    }
    bytes.push(0xff);
    for n in [0, v, v, u64::MAX] {
        put(&mut bytes, n);
    }
    let result = Target::read_snapshot(bytes.as_slice());
    if usize::BITS == 64 {
        let t = result.unwrap();
        assert_eq!(t.dag().nodes().next(), Some((v as usize, 0xff)));
        assert_eq!(snapshot(&t), bytes);
    } else {
        assert_eq!(result.unwrap_err().snapshot_record(), Some(("node", 0)));
    }

    // Truncation to 32 bits would turn these corruptions into the original
    // valid count, explicit start edge, explicit stop edge or path index.
    for (offset, value) in [
        (8, (1u64 << 32) + 2),
        (66, (1u64 << 32) + 8),
        (98, v),
        (150, 1u64 << 32),
    ] {
        let mut bad = example();
        set(&mut bad, offset, value);
        let e = Target::read_snapshot(bad.as_slice()).unwrap_err();
        assert!(e.snapshot_record().is_some(), "offset {offset}: {e}");
    }
}

#[test]
fn snapshot_topology_errors_locate_sparse_nodes_and_absent_endpoints() {
    let mut raw = example()[..58].to_vec();
    set(&mut raw, 24, 0);
    set(&mut raw, 32, 0);
    let invalid = |edges: [u64; 6]| {
        let mut bytes = raw.clone();
        for value in edges {
            put(&mut bytes, value);
        }
        Target::read_snapshot(bytes.as_slice()).unwrap_err()
    };
    let sink = u64::MAX;
    let e = invalid([0, 8, 8, sink, 9, sink]);
    assert_eq!(e.snapshot_record(), Some(("node", 1)));
    assert!(matches!(
        e,
        Error::Topology {
            source: BuildError::MissingPredecessor(9),
            ..
        }
    ));
    let e = invalid([0, 8, 0, 9, 9, sink]);
    assert_eq!(e.snapshot_record(), Some(("node", 0)));
    assert!(matches!(
        e,
        Error::Topology {
            source: BuildError::MissingSuccessor(8),
            ..
        }
    ));
    for edges in [[8, 9, 8, sink, 9, sink], [0, 8, 0, 9, 8, 9]] {
        assert_eq!(invalid(edges).snapshot_record(), Some(("header", 0)));
    }
}

fn wire(t: &Target, q: &[u8], p: Option<&Placement>) -> String {
    let mut data = Vec::new();
    let emitted = t.write_gaf(&mut data, "r", q, p).unwrap();
    assert_eq!(emitted, !data.is_empty());
    String::from_utf8(data).unwrap()
}

// No graph implementation or CIGAR formatter is used to recover the path.
fn replay(gaf: &str, query: &[u8]) -> Vec<u8> {
    let fields: Vec<_> = gaf.strip_suffix('\n').unwrap().split('\t').collect();
    let num = |i: usize| fields[i].parse::<usize>().unwrap();
    assert_eq!(fields.len(), 14);
    assert_eq!(num(1), query.len());
    assert_eq!(fields[4], "+");
    let segments: BTreeMap<_, _> = str::from_utf8(BRANCH)
        .unwrap()
        .lines()
        .filter_map(|l| {
            let mut f = l.split('\t');
            (f.next() == Some("S")).then(|| (f.next().unwrap(), f.next().unwrap().as_bytes()))
        })
        .collect();
    let spell: Vec<u8> = fields[5]
        .strip_prefix('>')
        .unwrap()
        .split('>')
        .flat_map(|name| segments[name].iter().copied())
        .collect();
    assert_eq!(num(6), spell.len());
    assert_eq!(num(11), 255);
    let charged = &spell[num(7)..num(8)];
    let mut q = query[num(2)..num(3)].iter();
    let mut d = charged.iter();
    let (mut len, mut matches, mut total) = (0usize, 0, 0);
    for c in fields[12].strip_prefix("cg:Z:").unwrap().bytes() {
        if c.is_ascii_digit() {
            len = len * 10 + (c - b'0') as usize;
            continue;
        }
        assert!(len > 0);
        total += len;
        for _ in 0..len {
            match c {
                b'=' => {
                    assert_eq!(q.next().unwrap(), d.next().unwrap());
                    matches += 1;
                }
                b'X' => assert_ne!(q.next().unwrap(), d.next().unwrap()),
                b'I' => {
                    q.next().unwrap();
                }
                b'D' => {
                    d.next().unwrap();
                }
                _ => unreachable!(),
            }
        }
        len = 0;
    }
    assert_eq!((len, q.next(), d.next()), (0, None, None));
    assert_eq!((num(9), num(10)), (matches, total));
    assert_eq!(fields[13], format!("NM:i:{}", total - matches));
    charged.to_vec()
}

#[test]
fn original_segments_for_gaf_even_across_internal_cuts() {
    let t = Target::read(BRANCH).unwrap();
    let mut a = Aligner::new(2, 5, 1).unwrap();
    for (q, mid) in [(b"ACT", "c"), (b"AGT", "g")] {
        let p = a.align_infix_at_most(q, t.dag(), 0).unwrap().unwrap();
        let line = wire(&t, q, Some(&p));
        assert_eq!(
            line,
            format!("r\t3\t0\t3\t+\t>left>{mid}>right\t7\t2\t5\t3\t3\t255\tcg:Z:3=\tNM:i:0\n")
        );
        assert_eq!(replay(&line, q), q);
        let restored = Target::read_snapshot(snapshot(&t).as_slice()).unwrap();
        assert_eq!(wire(&restored, q, Some(&p)), line);
    }
    let q = b"ZZZ";
    let miss = a.align_infix_at_most(q, t.dag(), 0).unwrap();
    assert_eq!(wire(&t, q, miss.as_ref()), "");
    let p = a.align_infix(b"GA", t.dag()).unwrap();
    let line = wire(&t, b"GA", Some(&p));
    assert_eq!(replay(&line, b"GA"), b"GA");
    assert!(line.contains("\t>left\t3\t1\t3\t"));
    let mut local = LocalAligner::new(3, 14, 0, 2).unwrap();
    let p = local.align(b"xxACTyy", t.dag()).unwrap();
    let line = wire(&t, b"xxACTyy", Some(&p));
    assert_eq!(replay(&line, b"xxACTyy"), b"ACT");
    assert!(line.contains("\t7\t2\t5\t+\t"));
    let mut gaps = Aligner::new(15, 0, 1).unwrap();
    for (q, op) in [(&b"GGTAA"[..], "2D"), (b"GGAXCTAA", "1I")] {
        let p = gaps.align(q, t.dag()).unwrap();
        let p = Placement {
            start: SOURCE,
            end: *p.walk.last().unwrap(),
            alignment: p,
        };
        let line = wire(&t, q, Some(&p));
        assert!(line.contains(op), "{line}");
        assert_eq!(replay(&line, q).len(), 7);
    }
    let p = a.align_infix(b"", t.dag()).unwrap();
    assert_eq!(wire(&t, b"", Some(&p)), "");
    let other = Target::read_gfa(&b"S\tx\tA\n"[..]).unwrap();
    let p = gaps.align_prefix(b"Z", other.dag()).unwrap();
    assert_eq!(wire(&other, b"Z", Some(&p)), "");
}

#[test]
fn reject_bad_names_or_mismatched_replay_before_publication() {
    let mut a = Aligner::new(2, 5, 1).unwrap();
    for name in ["A>B", "x<", "ref:1-4"] {
        let t = Target::read_gfa(format!("S\t{name}\tAC\n").as_bytes()).unwrap();
        let p = a.align_infix(b"AC", t.dag()).unwrap();
        let mut out = vec![];
        assert!(t.write_gaf(&mut out, "q", b"AC", Some(&p)).is_err());
        assert!(out.is_empty());
    }
    let t = Target::from(Graph::from_read(b"AC").unwrap().snapshot().unwrap());
    let mut p = a.align_infix(b"AC", t.dag()).unwrap();
    let mut out = vec![];
    t.write_gaf(&mut out, "a b%*", b"AC", Some(&p)).unwrap();
    assert!(out.starts_with(b"a%20b%25%2A\t2\t0\t2\t+\t>v1>v2\t2\t0\t2\t"));
    out.clear();
    assert!(t.write_gaf(&mut out, "q", b"AA", Some(&p)).is_err());
    p.start = 1;
    assert!(t.write_gaf(&mut out, "q", b"AC", Some(&p)).is_err());
    p.alignment.runs[0].len = usize::MAX;
    assert!(t.write_gaf(&mut out, "q", b"AC", Some(&p)).is_err());
    assert!(out.is_empty());
}

#[test]
fn io_failure_is_not_a_format_error() {
    struct Failure;
    impl Write for Failure {
        fn write(&mut self, _: &[u8]) -> io::Result<usize> {
            Err(io::ErrorKind::BrokenPipe.into())
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }
    let t = Target::read(BRANCH).unwrap();
    assert!(
        matches!(t.write_snapshot(Failure),Err(Error::Io(e)) if e.kind()==io::ErrorKind::BrokenPipe)
    );
    assert!(
        matches!(t.write_gfa(Failure),Err(Error::Io(e)) if e.kind()==io::ErrorKind::BrokenPipe)
    );
}
