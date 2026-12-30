use bitfront::{Cigar, CigarFormat, graph::{Aligner, Dag, Error, SINK, SOURCE}, poa::Graph};

#[test]
fn support_selects_a_path_without_restricting_alignment() -> Result<(), Error> {
    let mut g = Graph::from_read(b"\0\xff")?;
    let mut a = Aligner::new(2, 5, 1)?;
    for read in [b"\0-\xff".as_slice(), b"\0\xff", b"\0-\xff", b"\0\xff"] {
        g.add(&mut a, read)?;
    }
    let frozen = g.snapshot()?;
    let chosen = g.consensus()?;
    assert_eq!(chosen.sequence, b"\0\xff");
    assert_eq!(chosen.edge_support, [5, 3, 5]);
    assert_eq!(chosen.total_support, 13);
    let mut prev = SOURCE;
    for (&v, &support) in chosen.walk.iter().chain([&SINK]).zip(&chosen.edge_support) {
        assert!(g.edges().iter().any(|e| (e.from, e.to, e.support) == (prev, v, support)));
        prev = v;
    }
    let minority = a.align(b"\0-\xff", g.dag())?;
    assert_eq!(minority.score, 0);
    assert_ne!(minority.walk, chosen.walk);
    assert_eq!(a.align(b"\0-\xff", &frozen)?, minority);
    g.add(&mut a, b"\0-\xff")?;
    assert_eq!(g.consensus()?.sequence, b"\0-\xff");
    assert_eq!(chosen.edge_support, [5, 3, 5]);
    Ok(())
}

#[test]
fn rows_report_remaining_cells_after_gaps_and_skips() -> Result<(), Error> {
    let mut g = Graph::from_read(b"AC")?;
    g.add(&mut Aligner::new(2, 5, 1)?, b"AGC")?;
    let mut rows = g.msa();
    assert_eq!(rows.len(), 2);
    let mut added = rows.next_back().unwrap();
    assert_eq!(added.len(), 3);
    assert_eq!(added.nth(1), Some(Some(b'G')));
    assert_eq!(added.len(), 1);
    assert_eq!(added.next(), Some(Some(b'C')));
    assert_eq!(added.len(), 0);
    let mut original = rows.next().unwrap();
    assert_eq!(original.nth(1), Some(None));
    assert_eq!(original.len(), 1);
    assert_eq!(original.next(), Some(Some(b'C')));
    assert_eq!(rows.len(), 0);
    Ok(())
}

#[test]
fn standalone_dag_and_progressive_graph_agree() -> Result<(), Box<dyn std::error::Error>> {
    let mut a = Aligner::new(2, 5, 1)?;
    let mut g = Graph::from_read(b"AA")?;
    let hit = g.add(&mut a, b"A")?;
    assert_eq!(hit.query, 0..1);
    assert_eq!(Cigar::from_runs(&hit.runs, CigarFormat::Extended).to_string(), "1D1=");
    let fixed = Dag::new(
        &[(2, b'A'), (1, b'A')], &[(1, 2), (SOURCE, 2), (2, SINK), (SOURCE, 1)],
    )?;
    for read in [b"".as_slice(), b"A", b"AA", b"C", b"ACA"] {
        let expected = a.align(read, &fixed)?;
        assert_eq!(a.score(read, g.dag())?, expected.score);
        assert_eq!(a.align_at_most(read, g.dag(), expected.score)?, Some(expected));
    }
    let saved = g.snapshot()?;
    g.add(&mut a, b"")?;
    assert_eq!(a.score(b"", g.dag())?, 0);
    drop(g);
    assert_eq!(a.score_at_most(b"", &saved, 5)?, None);
    assert_eq!(a.score(b"", &saved)?, 6);
    assert_eq!(saved.edges().count(), 4);
    Ok(())
}

#[test]
fn bytes_paths_and_rows_survive_overflow() -> Result<(), Error> {
    let reads: &[&[u8]] = &[b"", b"-", b"\0-\xff", b"\0-\xff"];
    let mut g = Graph::from_read(reads[0])?;
    let mut a = Aligner::new(2, 5, 1)?;
    let mut high = Aligner::new(usize::MAX, usize::MAX, 1)?;
    assert_eq!(g.add(&mut high, b"X"), Err(Error::ScoreOverflow));
    g.add(&mut a, reads[1])?;
    // One insertion on the empty path costs 8. Matching the dash needs
    // two gap openings (12), and a substitution plus one gap costs 9.
    let hit = g.add(&mut a, reads[2])?;
    assert_eq!(hit.score, 8);
    assert!(hit.walk.is_empty());
    g.add(&mut a, reads[3])?;
    assert_eq!(g.paths().len(), reads.len());
    assert_eq!(g.columns().len(), 4);
    assert_eq!(g.msa().nth(1).unwrap().collect::<Vec<_>>(), [Some(b'-'), None, None, None]);
    for ((row, path), read) in g.msa().zip(g.paths()).zip(reads) {
        assert!(row.flatten().eq(read.iter().copied()));
        assert!(path.iter().map(|&id| g.node(id).unwrap().byte).eq(read.iter().copied()));
    }
    assert_eq!(g.node(1).unwrap().support, 1);
    assert_eq!(g.node(3).unwrap().support, 2);
    assert_ne!(g.node(1).unwrap().column, g.node(3).unwrap().column);
    assert!(g.edges().iter().any(|e| (e.from, e.to, e.support) == (SOURCE, SINK, 1)));
    Ok(())
}

#[test]
fn querying_a_prefix_does_not_change_a_global_addition() -> Result<(), Error> {
    let mut graph = Graph::from_read(b"ACGG")?;
    let saved = graph.snapshot()?;
    let mut a = Aligner::new(2, 5, 1)?;
    let hit = a.align_prefix_at_most(b"AC", graph.dag(), 0)?.unwrap();
    assert_eq!((hit.start, hit.end), (SOURCE, 2));
    assert_eq!(hit.alignment.walk, [1, 2]);
    assert_eq!(a.score_at_most(b"AC", graph.dag(), 6)?, None);
    assert_eq!(graph.paths().len(), 1);
    assert_eq!(graph.add(&mut a, b"AC")?.score, 7);
    assert_eq!(a.score(b"AC", graph.dag())?, 0);
    assert_eq!(a.score(b"AC", &saved)?, 7);
    drop(graph);
    assert_eq!(a.align_prefix(b"AC", &saved)?, hit);
    Ok(())
}

#[test]
fn infix_placement_owns_both_cuts_across_retries() -> Result<(), Error> {
    let mut graph = Graph::from_read(b"-AC\0")?;
    let saved = graph.snapshot()?;
    let mut a = Aligner::new(usize::MAX, usize::MAX, 1)?;
    let hit = a.align_infix(b"AC", graph.dag())?;
    assert_eq!((hit.start, hit.end), (1, 3));
    assert_eq!(hit.alignment.walk, [2, 3]);
    assert_eq!(graph.add(&mut a, b"AC"), Err(Error::ScoreOverflow));
    assert_eq!(graph.paths().len(), 1);
    assert_eq!(a.align_infix_at_most(b"AC", graph.dag(), 0)?.as_ref(), Some(&hit));
    // Paying two cheap flanking deletions adds the direct source edge.
    assert_eq!(graph.add(&mut Aligner::new(15, 0, 1)?, b"AC")?.score, 2);
    assert_eq!(a.align_infix(b"AC", graph.dag())?.start, SOURCE);
    drop(graph);
    assert_eq!(a.align_infix(b"AC", &saved)?, hit);
    Ok(())
}

#[test]
fn snapshot_supports_two_piece_queries_without_changing_the_builder() -> Result<(), Error> {
    use bitfront::{affine::Gap, graph::TwoPieceAligner};
    let mut graph = Graph::from_read(b"ACGGG")?;
    let saved = graph.snapshot()?;
    let short = Gap { open: 0, extend: 3 };
    let long = Gap { open: 4, extend: 1 };
    let mut a = TwoPieceAligner::new(4, short, long)?;
    assert_eq!(a.score(b"ACGG", &saved)?, 3);
    assert_eq!(a.align_at_most(b"AC", graph.dag(), 6)?, None);
    let hit = a.align_at_most(b"AC", graph.dag(), 7)?.unwrap();
    assert_eq!(hit.walk, [1, 2, 3, 4, 5]);
    assert_eq!(Cigar::from_runs(&hit.runs, CigarFormat::Extended).to_string(), "2=3D");
    assert_eq!(graph.paths().len(), 1);
    assert_eq!(graph.add(&mut Aligner::new(2, 5, 1)?, b"AC")?.score, 8);
    assert_eq!(a.score_at_most(b"AC", graph.dag(), 0)?, Some(0));
    drop(graph);
    assert_eq!(TwoPieceAligner::new(4, long, short)?.align(b"AC", &saved)?, hit);
    Ok(())
}

#[test]
fn batch_and_incremental_graphs_agree_including_empty_reads() -> Result<(), Error> {
    let mut a = Aligner::new(2, 5, 1)?;
    for reads in [
        vec![b"AC".to_vec(), b"AGC".to_vec(), b"AC".to_vec()],
        vec![vec![], b"\0-\xff".to_vec(), b"\0\xff".to_vec(), vec![]],
        vec![vec![]],
    ] {
        let from_refs = Graph::from_reads(&reads, &mut a)?;
        let mut incremental = Graph::from_read(&reads[0])?;
        for read in &reads[1..] {
            let old = a.align(read, incremental.dag())?;
            let added = incremental.add_with_path(&mut a, read)?;
            assert_eq!(added.alignment, old);
            assert_eq!(added.read_path.len(), read.len());
            let path = added.read_path.to_vec();
            assert_eq!(incremental.paths().next_back(), Some(path.as_slice()));
            assert!(path.iter().map(|&id| incremental.node(id).unwrap().byte).eq(read.iter().copied()));
        }
        let from_owned = Graph::from_reads(reads, &mut a)?;
        for g in [from_refs, from_owned] {
            assert!(g.paths().eq(incremental.paths()));
            assert_eq!(g.edges(), incremental.edges());
            assert_eq!(g.columns(), incremental.columns());
            assert_eq!(g.consensus()?, incremental.consensus()?);
            assert!(g.dag().nodes().eq(incremental.dag().nodes()));
            assert!(g.dag().edges().eq(incremental.dag().edges()));
            for (v, _) in g.dag().nodes() { assert_eq!(g.node(v), incremental.node(v)); }
            assert!(g.msa().zip(incremental.msa()).all(|(r, s)| r.eq(s)));
        }
    }
    Ok(())
}

#[test]
fn batch_stops_at_first_error_and_add_with_path_preserves_the_graph() -> Result<(), Error> {
    let mut a = Aligner::new(1, usize::MAX, 1)?;
    assert_eq!(Graph::from_reads(std::iter::empty::<&[u8]>(), &mut a).unwrap_err(), Error::InvalidGraph);
    let mut reads = [b"".as_slice(), b"A", b"unused"].into_iter();
    assert_eq!(Graph::from_reads(&mut reads, &mut a).unwrap_err(), Error::ScoreOverflow);
    assert_eq!(reads.next(), Some(b"unused".as_slice()));
    let mut g = Graph::from_reads([b"", b""], &mut a)?;
    let before = g.consensus()?;
    assert_eq!(g.add_with_path(&mut a, b"X").unwrap_err(), Error::ScoreOverflow);
    assert_eq!(g.consensus()?, before);
    assert_eq!(g.paths().len(), 2);
    assert_eq!(g.edges()[0].support, 2);

    let mut normal = Aligner::new(2, 5, 1)?;
    let added = g.add_with_path(&mut normal, b"AG")?;
    assert_eq!(added.alignment.cigar(CigarFormat::Extended).to_string(), "2I");
    assert!(added.alignment.walk.is_empty());
    assert_eq!(added.read_path, [1, 2]);
    assert_eq!(g.paths().len(), 3);
    assert_eq!(g.node(1).unwrap().support, 1);
    assert_eq!(a.score(b"AG", g.dag())?, 0);
    Ok(())
}

#[test]
fn borrowed_path_and_previous_walk_differ_on_deleted_bytes() -> Result<(), Error> {
    let mut a = Aligner::new(2, 5, 1)?;
    let mut g = Graph::from_read(b"AA")?;
    let change = g.add_with_path(&mut a, b"A")?;
    assert_eq!(change.alignment.cigar(CigarFormat::Extended).to_string(), "1D1=");
    assert_eq!(change.alignment.walk, [1, 2]);
    assert_eq!(change.read_path, [2]);
    assert_eq!(g.paths().len(), 2);
    assert_eq!(g.node(1).unwrap().support, 1);
    assert_eq!(g.node(2).unwrap().support, 2);
    Ok(())
}

#[test]
fn query_clipping_uses_borrowed_and_owned_dags_read_only() -> Result<(), Box<dyn std::error::Error>> {
    use bitfront::{affine::Gap, graph::{FreeEnds, LocalAligner, TwoPieceAligner}};
    let reads: &[&[u8]] = &[b"zABC!DEFww", b"zAXC!DEFww", b"zABC!DEFww"];
    let mut build = Aligner::new(2, 3, 1)?;
    let mut graph = Graph::from_reads(reads, &mut build)?;
    let control = Graph::from_reads(reads, &mut Aligner::new(2, 3, 1)?)?;
    let saved = graph.snapshot()?;
    let mut high = LocalAligner::new(2, 1, 0, 2)?;
    let mut cost = TwoPieceAligner::new(2, Gap { open: 3, extend: 1 }, Gap { open: 0, extend: 3 })?;
    let free = FreeEnds { query_prefix: 2, graph_suffix: 2, ..FreeEnds::default() };
    let local = high.align_at_least(b"xxABCDEFy", graph.dag(), 10)?.unwrap();
    let hit = cost.align_overlap(b"__zABC!DEF", graph.dag(), free)?;
    for dag in [graph.dag(), &saved] {
        assert_eq!(high.align(b"xxABCDEFy", dag)?, local);
        assert_eq!(local.alignment.query, 2..8);
        assert_eq!(local.cigar(CigarFormat::Extended).to_string(), "3=1D3=");
        assert_eq!(cost.align_overlap_at_most(b"__zABC!DEF", dag, free, 0)?.as_ref(), Some(&hit));
        assert_eq!(hit.alignment.query, 2..10);
        assert_eq!(hit.alignment.walk, cost.align_prefix(b"zABC!DEF", dag)?.alignment.walk);
        assert_eq!(cost.align_infix(b"ABC!DEF", dag)?.alignment.walk, local.alignment.walk);
        assert_eq!(build.score_overlap(b"__zABC!DEF", dag, free)?, 0);
    }
    assert!(graph.paths().eq(control.paths()));
    assert_eq!(graph.edges(), control.edges());
    assert_eq!(graph.columns(), control.columns());
    assert_eq!(graph.consensus()?, control.consensus()?);
    graph.add(&mut build, b"zABCDEFww")?;
    assert_eq!(high.align(b"xxABCDEFy", &saved)?, local);
    assert_eq!(high.score(b"xxABCDEFy", graph.dag())?, 12);
    Ok(())
}
