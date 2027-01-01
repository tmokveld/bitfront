//! The prices and preferred traces in these examples follow directly
//! from missing letters, gap lengths and the final query row.
use bitfront::{
    CigarFormat::Extended,
    affine::Gap,
    graph::{
        Dag, DagBuilder, Error, FreeEnds, SINK, SOURCE, Strand, StrandError, StrandPolicy, TwoPieceAligner,
        batch::{Aligner, Mode, Request, Scoring},
    },
};

fn chain(word: &[u8]) -> Result<Dag, Error> {
    let mut b = DagBuilder::new();
    b.sequence(word);
    Ok(b.build()?)
}

#[test]
fn paid_launch_and_fresh_reopening_in_either_order() -> Result<(), Error> {
    let short = Gap { open: 0, extend: 3 };
    let long = Gap { open: 4, extend: 1 };
    let text = chain(b"ZABCD")?;
    let a = chain(b"A")?;
    let empty = DagBuilder::new().build()?;
    for (first, second) in [(short, long), (long, short)] {
        let mut worker = TwoPieceAligner::new(15, first, second)?;
        for k in [8, 9, 10, 8] {
            let q = b"ABxxxxxCD";
            // At least five insertions are necessary to pair all four
            // matching bytes. Any mismatch alone exceeds these limits.
            let expected = (k >= 9).then_some(9);
            assert_eq!(worker.score_infix_at_most(q, &text, k)?, expected);
            let hit = worker.align_infix_at_most(q, &text, k)?;
            assert_eq!(hit.as_ref().map(|p| p.alignment.score), expected);
            if let Some(p) = hit {
                assert_eq!((p.start, p.end), (1, 5));
                assert_eq!(p.alignment.walk, [2, 3, 4, 5]);
                assert_eq!(p.cigar(Extended).to_string(), "2=5I2=");
            }
        }

        // Closing at five cannot buy the remaining insertion. Closing
        // at three or extending the open second line still gives six.
        assert_eq!(worker.score_at_most(b"XX", &empty, 5)?, None);
        let both = worker.align_at_most(b"XX", &empty, 6)?.unwrap();
        assert_eq!(both.score, 6);
        assert_eq!(both.cigar(Extended).to_string(), "2I");

        // The first inserted X uses 3n. Reopening after the only
        // matching pair costs 4+3, below the first line's 3*3.
        assert_eq!(worker.align_at_most(b"XAYYY", &a, 9)?, None);
        let h = worker.align_at_most(b"XAYYY", &a, 10)?.unwrap();
        assert_eq!((h.score, h.cigar(Extended).to_string()), (10, "1I1=3I".into()));
    }
    Ok(())
}

#[test]
fn a_late_end_beats_an_earlier_perfect_placement() -> Result<(), Error> {
    let n = 384;
    let nodes: Vec<_> = (1..=n+1).rev().map(|id| (id, b'A')).collect();
    let mut edges = vec![(SOURCE, n+1), (1, SINK)];
    edges.extend((2..=n+1).map(|i| (i, i-1)));
    let dag = Dag::new(&nodes, &edges)?;
    let mut worker = TwoPieceAligner::new(2, Gap { open: 0, extend: 3 }, Gap { open: 4, extend: 1 })?;
    let q = vec![b'A'; n];
    let h = worker.align_infix_at_most(&q, &dag, 0)?.unwrap();
    assert_eq!((h.start, h.end), (n+1, 1));
    assert_eq!(h.alignment.walk, (1..=n).rev().collect::<Vec<_>>());
    assert_eq!(h.cigar(Extended).to_string(), "384=");
    let prefix = worker.align_prefix_at_most(&q, &dag, 0)?.unwrap();
    assert_eq!((prefix.start, prefix.end), (SOURCE, 2));
    assert_eq!(worker.score_infix_at_most(&q, &dag, 0)?, Some(0));
    Ok(())
}

#[test]
fn history_pressure_preserves_the_original_threshold() -> Result<(), Error> {
    // Each B either mismatches or requires its own inserted byte.
    // Inserting also incurs an opening and forces a deletion elsewhere.
    let n = 4096;
    let dag = chain(&vec![b'A'; n])?;
    let mut q = vec![b'A'; n];
    q[n-66..].fill(b'B');
    let gap = Gap { open: 31, extend: 1 };
    let mut worker = TwoPieceAligner::new(1, gap, gap)?;
    assert_eq!(worker.score_at_most(&q, &dag, 66)?, Some(66));
    let h = worker.align_at_most(&q, &dag, 66)?.unwrap();
    assert_eq!(h.score, 66);
    assert_eq!(h.walk, (1..=n).collect::<Vec<_>>());
    assert_eq!(h.cigar(Extended).to_string(), "4030=66X");
    assert_eq!(worker.align_at_most(&q, &dag, 65)?, None);
    q.fill(b'A');
    assert_eq!(worker.align_at_most(&q, &dag, 0)?.unwrap().score, 0);
    Ok(())
}

#[test]
fn inclusive_price_survives_both_lane_limits() -> Result<(), Error> {
    // Length forces at least two inserted bytes. Neither X can
    // match and the other line charges one more per opening.
    for (n, last) in [(78, 239), (130, 65_527)] {
        let dag = chain(&vec![b'A'; n])?;
        let mut q = vec![b'A'; n];
        q.extend_from_slice(b"XX");
        for score in [last - 1, last, last + 1] {
            let a = Gap { open: score - 2, extend: 1 };
            let b = Gap { open: score - 1, extend: 1 };
            let mut worker = TwoPieceAligner::new(9, a, b)?;
            for k in [score - 1, score, score + 1, score - 1] {
                let paid = (k >= score).then_some(score);
                assert_eq!(worker.score_at_most(&q, &dag, k)?, paid);
                let hit = worker.align_at_most(&q, &dag, k)?;
                assert_eq!(hit.as_ref().map(|h| h.score), paid);
                if let Some(h) = hit {
                    assert_eq!(h.walk, (1..=n).collect::<Vec<_>>());
                    assert_eq!(h.cigar(Extended).to_string(), format!("{n}=2I"));
                }
            }
            assert_eq!(worker.align_at_most(&q[..n], &dag, 0)?.unwrap().score, 0);
        }
    }
    Ok(())
}

#[test]
fn a_line_losing_at_the_border_can_win_the_run() -> Result<(), Error> {
    // At the first X the two prices are 3 and 5. At the fourth
    // the prices of uninterrupted runs are 12 and 8. Breaking
    // after the first X costs at least 3 + 7.
    for unit in [1, 65_536] {
        let a = Gap { open: 0, extend: 3 * unit };
        let b = Gap { open: 4 * unit, extend: unit };
        for (first, second) in [(a, b), (b, a)] {
            let mut worker = TwoPieceAligner::new(15 * unit, first, second)?;
            for n in [7, 15, 63, 127] {
                let mut q = vec![b'A'; n];
                let mut t = q.clone();
                q.extend_from_slice(b"XXXX");
                q.extend([b'C'; 21]);
                t.extend([b'C'; 21]);
                for (query, text, gap) in [(&q, &t, 'I'), (&t, &q, 'D')] {
                    let dag = chain(text)?;
                    let cost = 8 * unit;
                    assert_eq!(worker.align_at_most(query, &dag, cost - 1)?, None);
                    assert_eq!(worker.score_at_most(query, &dag, cost)?, Some(cost));
                    let hit = worker.align_at_most(query, &dag, cost)?.unwrap();
                    assert_eq!(hit.score, cost);
                    assert_eq!(hit.walk, (1..=text.len()).collect::<Vec<_>>());
                    assert_eq!(hit.cigar(Extended).to_string(), format!("{n}=4{gap}21="));
                }
            }
        }
    }
    Ok(())
}

#[test]
fn a_shortcut_and_a_late_source_edge_survive_reuse() -> Result<(), Error> {
    // Both perfect walks are forced. One skips the 30 Xs. The
    // other jumps from the source to the final 23 Cs. Labels
    // never reveal which of those 23 vertices was entered.
    let n = 236usize;
    let id = |i| n - i;
    let nodes: Vec<_> = (0..n).rev().map(|i| {
        (id(i), if i < 17 { b'A' } else if i < 47 { b'X' } else { b'C' })
    }).collect();
    let mut edges = vec![(SOURCE, id(0)), (id(16), id(47)), (SOURCE, id(213)), (id(n - 1), SINK)];
    edges.extend((1..n).map(|i| (id(i - 1), id(i))));
    let dag = Dag::new(&nodes, &edges)?;
    let mut worker = TwoPieceAligner::new(3, Gap { open: 4, extend: 1 }, Gap { open: 0, extend: 3 })?;
    let mut long = vec![b'A'; 17];
    long.extend([b'C'; 189]);
    for query in [&long[..], &[b'C'; 23], &long[..]] {
        let positions = if query.len() == 23 { (0..0).chain(213..n) } else { (0..17).chain(47..n) };
        assert_eq!(worker.score_at_most(query, &dag, 0)?, Some(0));
        let hit = worker.align_at_most(query, &dag, 0)?.unwrap();
        assert_eq!(hit.walk, positions.map(id).collect::<Vec<_>>());
        assert_eq!(hit.cigar(Extended).to_string(), format!("{}=", query.len()));
    }
    Ok(())
}

#[test]
fn the_same_two_pairs_have_different_endpoint_priorities() -> Result<(), Box<dyn std::error::Error>> {
    // Each spelling has one byte. AC can pair its A at row one or its
    // C at row two. Both legal overlap scripts cost zero.
    let graph = Dag::new(
        &[(31, b'A'), (7, b'C')],
        &[(SOURCE, 31), (SOURCE, 7), (7, SINK), (31, SINK)],
    )?;
    let ends = FreeEnds { query_prefix: 1, query_suffix: 1, ..FreeEnds::default() };
    for (mode, bound, interval, id) in [
        (Mode::Overlap(ends), 0, 1..2, 7),
        (Mode::Local { reward: 3 }, 3, 0..1, 31),
    ] {
        let mut a = Aligner::new(Scoring { mode, bound: Some(bound), ..Scoring::default() })?;
        let mut one = a.strands(StrandPolicy::Forward);
        let p = one.align(b"AC", &graph)?.unwrap();
        assert_eq!(one.score(b"AC", &graph)?.unwrap().score, bound);
        assert_eq!(p.query, interval);
        assert_eq!((p.oriented.start, p.oriented.end), (SOURCE, id));
        assert_eq!(p.oriented.alignment.walk, [id]);
        assert_eq!(p.cigar(Extended).to_string(), "1=");
    }
    // Now skip the entire graph prefix and entire query suffix.
    // The lower ID still wins, with no consumed bytes on either axis.
    let ends = FreeEnds { graph_prefix: 1, query_suffix: 2, ..FreeEnds::default() };
    let mut a = Aligner::new(Scoring {
        mode: Mode::Overlap(ends), bound: Some(0), ..Scoring::default()
    })?;
    let p = a.strands(StrandPolicy::Both).align(b"TT", &graph)?.unwrap();
    assert_eq!((p.strand, p.query), (Strand::Forward, 0..0));
    assert_eq!((p.oriented.start, p.oriented.end), (7, 7));
    assert!(p.oriented.alignment.walk.is_empty());
    assert!(p.oriented.alignment.runs.is_empty());
    Ok(())
}

#[test]
fn reverse_local_charges_the_whole_deletion_in_graph_order() -> Result<(), Box<dyn std::error::Error>> {
    let dag = chain(b"ZGNNNNNACY")?;
    let q = b"AGTCTT";
    // The reverse complement AAGACT has G, A and C in order. Taking
    // all three forces five deletions. Any other spelling of matches
    // earns at most 24, even before paying penalties.
    let short = Gap { open: 0, extend: 3 };
    let long = Gap { open: 4, extend: 1 };
    for (gap, other) in [(short, long), (long, short)] {
        let mut a = Aligner::new(Scoring {
            mode: Mode::Local { reward: 12 }, mismatch: 20,
            gap, second_gap: Some(other), ..Scoring::default()
        })?;
        let mut both = a.strands(StrandPolicy::Both);
        for k in [27, 28, 0, 27] {
            let score = both.score(Request::new(q, Some(k)), &dag)?;
            let hit = both.align(Request::new(q, Some(k)), &dag)?;
            let expected = (k <= 27).then_some((Strand::Reverse, 27));
            assert_eq!(score.map(|s| (s.strand, s.score)), expected);
            assert_eq!(hit.as_ref().map(|p| (p.strand, p.score())), expected);
            if let Some(p) = hit {
                assert_eq!(p.query, 1..4);
                assert_eq!(p.oriented.alignment.query, 2..5);
                assert_eq!(&*p.oriented_slice(q)?, b"GAC");
                assert_eq!((p.oriented.start, p.oriented.end), (1, 9));
                assert_eq!(p.oriented.alignment.walk, [2, 3, 4, 5, 6, 7, 8, 9]);
                assert_eq!(p.cigar(Extended).to_string(), "1=5D2=");
            }
        }
        // Both invalid bytes lie outside the charged interval.
        let bad = b"UGTCT\0";
        let error = StrandError::InvalidDna { index: 0, byte: b'U' };
        assert_eq!(both.score(bad, &dag), Err(error));
        assert_eq!(both.align(bad, &dag), Err(error));
        assert_eq!(both.align(q, &dag)?.unwrap().score(), 27);
    }
    Ok(())
}
