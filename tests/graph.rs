//! Use only the published crate. Compare construction to explicit edges.

use bitfront::{
    CigarFormat::{Extended, Standard},
    graph::{Aligner, BuildError, Cut, Dag, DagBuilder, Error, SINK, SOURCE},
};

#[test]
fn branch_then_rejoin() -> Result<(), Error> {
    let mut b = DagBuilder::new();
    let a = b.sequence(b"A");
    let c = b.sequence(b"C");
    let g = b.sequence(b"G");
    let t = b.sequence(b"T");
    b.connect(a, c);
    b.connect(a, g);
    b.connect(c, t);
    b.connect(g, t);
    let dag = b.build()?;
    let reference = Dag::new(
        &[(1, b'A'), (2, b'C'), (3, b'G'), (4, b'T')],
        &[(SOURCE, 1), (1, 2), (1, 3), (2, 4), (3, 4), (4, SINK)],
    )?;
    let mut aligner = Aligner::new(2, 5, 1)?;
    for q in [b"ACT".as_slice(), b"AGT", b"A-T", b"AT", b"AGGT", b"G", b""] {
        let hit = aligner.align(q, &dag)?;
        assert_eq!(hit, aligner.align(q, &reference)?);
        assert_eq!(aligner.align_prefix(q, &dag)?, aligner.align_prefix(q, &reference)?);
        assert_eq!(aligner.align_infix(q, &dag)?, aligner.align_infix(q, &reference)?);
    }
    let hit = aligner.align(b"A-T", &dag)?;
    assert_eq!(hit.walk, [1, 2, 4]);
    assert_eq!(hit.cigar(Extended).to_string(), "1=1X1=");
    assert_eq!(hit.cigar(Standard).to_string(), "3M");
    assert_eq!(aligner.align(b"AT", &dag)?.cigar(Extended).to_string(), "1=1D1=");
    assert_eq!(aligner.align(b"AGGT", &dag)?.cigar(Extended).to_string(), "1=1I2=");
    Ok(())
}

#[test]
fn segments_own_their_labels_and_keep_their_ids() -> Result<(), Error> {
    let mut b = DagBuilder::default();
    let mut data = [0, 255, b'-'];
    let tail = b.sequence(&data);
    data.fill(1);
    let head = b.sequence(b"AC");
    let isolated = b.sequence(b"TG");
    b.connect(head, tail);
    b.allow_empty();
    b.allow_empty();
    let dag = b.build()?;
    assert_eq!(head.ids(), 4..6);
    assert_eq!(tail.ids(), 1..4);
    assert_eq!(isolated.ids(), 6..8);
    let mut a = Aligner::new(2, 5, 1)?;
    assert_eq!(a.align(b"AC\0\xff-", &dag)?.walk, [4, 5, 1, 2, 3]);
    assert_eq!(a.align(b"TG", &dag)?.walk, [6, 7]);
    assert_eq!(a.score(b"", &dag)?, 0);
    assert_eq!(a.score(b"\0\xff-", &dag)?, 7);
    let inside = a.align_infix(b"\0\xff", &dag)?;
    assert_eq!(inside.cuts(), (Cut::After(5), Cut::After(2)));
    assert_eq!(inside.start, inside.cuts().0.id());
    assert_eq!(inside.end, inside.cuts().1.id());
    assert_eq!(inside.cigar(Extended).to_string(), "2=");
    let prefix = a.align_prefix(b"AC", &dag)?;
    assert_eq!(prefix.cuts(), (Cut::Source, Cut::After(5)));
    assert_eq!(prefix.cuts().0.id(), SOURCE);
    let empty = DagBuilder::new().build()?;
    assert_eq!(empty.nodes().len(), 0);
    assert_eq!(empty.edges().collect::<Vec<_>>(), [(SOURCE, SINK)]);
    let only = a.align_infix(b"CG", &empty)?;
    assert_eq!(only.cuts(), (Cut::Source, Cut::Source));
    assert_eq!(only.cigar(Extended).to_string(), "2I");
    assert_eq!(a.align(b"", &empty)?.cigar(Standard).to_string(), "");
    Ok(())
}

#[test]
fn deferred_errors_are_sticky_and_handles_are_local() {
    let mut b = DagBuilder::new();
    let a = b.sequence(b"AC");
    let empty = b.sequence(b"");
    b.connect(a, empty);
    b.allow_empty();
    assert_eq!(b.build().unwrap_err(), BuildError::EmptySequence);

    let mut other = DagBuilder::new();
    let c = other.sequence(b"AC");
    assert_ne!(a, c);
    let d = other.sequence(b"T");
    other.connect(a, d);
    other.connect(c, d);
    assert_eq!(other.build().unwrap_err(), BuildError::ForeignSegment);

    let mut b = DagBuilder::new();
    let a = b.sequence(b"AC");
    let t = b.sequence(b"TG");
    b.connect(a, t);
    b.connect(a, t);
    assert_eq!(b.build().unwrap_err(), BuildError::DuplicateEdge(2, 3));

    let mut b = DagBuilder::new();
    let chain = b.sequence(b"GGG");
    b.connect(chain, chain);
    assert!(matches!(b.build(), Err(BuildError::Cycle(1..=3))));
}

#[test]
fn explicit_diagnostics_preserve_the_original_error() {
    use BuildError::*;
    let check = |nodes: &[(usize, u8)], edges: &[(usize, usize)], problem: BuildError| {
        let error = Dag::new_detailed(nodes, edges).unwrap_err();
        assert_eq!(error, problem);
        assert!(!error.to_string().is_empty());
        assert_eq!(Error::from(error), Error::InvalidGraph);
        assert_eq!(Dag::new(nodes, edges).unwrap_err(), Error::InvalidGraph);
    };
    let v = SINK - 1;
    let path = [(SOURCE, v), (v, SINK)];
    for id in [SOURCE, SINK] { check(&[(id, 0)], &[], ReservedId(id)); }
    check(&[(v, 1), (v, 2)], &path, DuplicateId(v));
    check(&[(1, 0)], &path, UnknownId(v));
    check(&[(v, 1)], &[(SOURCE, 9)], UnknownId(9));
    check(&[(v, 1)], &[(v, SOURCE)], IntoSource(v));
    check(&[(v, 1)], &[(SINK, v)], FromSink(v));
    check(&[], &[], MissingSourceEdge);
    check(&[(v, 1)], &[path[1]], MissingSourceEdge);
    check(&[(v, 1)], &[path[0]], MissingSinkEdge);
    check(&[], &[(SOURCE, SINK); 2], DuplicateEdge(SOURCE, SINK));
    let nodes = [(v, 1), (22, 2)];
    check(&nodes, &[path[0], path[1], (22, SINK)], MissingPredecessor(22));
    check(&nodes, &[path[0], path[1], (v, 22)], MissingSuccessor(22));
    check(&nodes, &[path[0], (v, 22), (22, SINK), (v, 22)], DuplicateEdge(v, 22));
    check(&nodes, &[path[0], (v, 22), (22, SINK), (22, 22)], Cycle(22));
    assert_eq!(Error::from(InputTooLong), Error::InputTooLong);
}

#[test]
fn every_connection_pattern_on_three_multibyte_segments() {
    // Find cycles by transitive closure, independently of the constructor.
    // No edge is forbidden here, including a back edge or a self loop.
    for mask in 0..512 {
        let mut b = DagBuilder::new();
        let parts = [b.sequence(b"AC"), b.sequence(b"TG"), b.sequence(b"GG")];
        let mut reach = [[false; 3]; 3];
        let mut edges = vec![(1, 2), (3, 4), (5, 6)];
        for u in 0..3 {
            for v in 0..3 {
                if mask >> (3 * u + v) & 1 == 0 { continue; }
                reach[u][v] = true;
                b.connect(parts[u], parts[v]);
                edges.push((2 * u + 2, 2 * v + 1));
            }
        }
        for u in 0..3 {
            if !reach.iter().any(|row| row[u]) { edges.push((SOURCE, 2 * u + 1)); }
            if !reach[u].contains(&true) { edges.push((2 * u + 2, SINK)); }
        }
        for k in 0..3 {
            for i in 0..3 {
                for j in 0..3 {
                    reach[i][j] |= reach[i][k] && reach[k][j];
                }
            }
        }
        if (0..3).any(|i| reach[i][i]) {
            let BuildError::Cycle(v) = b.build().unwrap_err() else { panic!("mask {mask}") };
            assert!((1..=6).contains(&v));
            let i = (v - 1) / 2;
            assert!(reach[i][i], "cycle through {v} for mask {mask}");
        } else {
            let dag = b.build().unwrap();
            let mut actual = dag.edges().collect::<Vec<_>>();
            actual.sort_unstable();
            edges.sort_unstable();
            assert_eq!(actual, edges, "mask {mask}");
            let bytes = [(1, b'A'), (2, b'C'), (3, b'T'), (4, b'G'), (5, b'G'), (6, b'G')];
            let manual = Dag::new_detailed(&bytes, &edges).unwrap();
            assert!(dag.nodes().eq(manual.nodes()));
        }
    }
}
