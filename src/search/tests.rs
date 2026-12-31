use super::*;
use crate::CigarFormat;
use std::io;

#[test]
fn panel_preserves_indices_orientation_and_order_across_records() {
    let q = Searcher::new(&[b"aac", b"AT", b"AAC"], 0, Options::default()).unwrap();
    let hits = q
        .search_many(&[b"gttAAC".as_slice(), b"", b"at", b"AAN"])
        .unwrap();
    let got: Vec<_> = hits
        .into_iter()
        .map(|h| (h.text_index, h.pattern_index, h.strand, h.alignment.target))
        .collect();
    use Strand::{Forward, Reverse};
    assert_eq!(
        got,
        [
            (0, 0, Forward, 3..6),
            (0, 0, Reverse, 0..3),
            (0, 2, Forward, 3..6),
            (0, 2, Reverse, 0..3),
            (2, 1, Forward, 0..2)
        ]
    );
    assert_eq!(q.pattern(0, Reverse), Some(b"GTT".as_slice()));
    assert_eq!(q.pattern(1, Reverse), None);
    assert!(q.contains(b"aarc").unwrap());
    assert!(!q.contains(b"NNNN").unwrap());
    let literal = Searcher::new(&[b"a\0\xff"], 0, Options::literal()).unwrap();
    assert!(literal.contains(b"a\0\xff").unwrap());
    assert!(!literal.contains(b"A\0\xff").unwrap());
}

#[cfg(feature = "cli")]
#[test]
fn windowed_hits_retain_plateau_direction_and_full_paths_at_every_cut() {
    // CAA rises onto a long plateau, AAA descends; Ns can make a gap,
    // and a later indel can use the entire history retained at the cut.
    let text = b"CAAAAAAAAAAAAAAAAAAAAAAAAAAANNTTTTTTAAGGCTATTAGNTTAGCTA";
    let patterns: &[&[u8]] = &[b"CAA", b"AAA", b"AAA", b"AAW", b"AAGCTA"];
    for mode in [Mode::Minima, Mode::All] {
        let opts = Options { mode, max_n_frac: 0.0, ..Options::default() };
        let searcher = Searcher::new(patterns, 1, opts).unwrap();
        let lane = |m: &Match| 2 * m.pattern_index + usize::from(m.strand == Strand::Reverse);
        let mut expected = vec![Vec::new(); 2 * patterns.len()];
        for m in searcher.search(text).unwrap() {
            expected[lane(&m)].push(m.alignment);
        }
        let mut scan = WindowSearch::default();
        let mut buffers = Buffers::default();
        for step in 1..text.len() - 7 {
            let mut actual = vec![Vec::new(); expected.len()];
            let mut base = 0;
            loop {
                let stop = text.len().min(base + step + 8);
                let more = stop < text.len();
                let part = &text[base..stop];
                let cut = part.len() - usize::from(more);
                scan.visit(&searcher, &part, &mut buffers, (cut, more.then_some(step)), Detail::Alignments, |event| {
                    let Event::Match(mut m) = event else { panic!("expected a path") };
                    m.alignment.target.start += base;
                    m.alignment.target.end += base;
                    actual[lane(&m)].push(m.alignment);
                    Ok(())
                }).unwrap();
                if !more { break; }
                base += step;
            }
            assert_eq!(actual, expected, "{mode:?} step={step}");
        }
    }
}

#[test]
fn rejected_ends_split_plateaus_before_strand_and_best_selection() {
    use Strand::{Forward, Reverse};

    // Under IUPAC the forward windows ending at 10..=19 all score zero.
    // Two Ns reject the earliest end and split the plateau at 14..=17.
    // DNA folds the same input but charges each N as a literal mismatch.
    let records = [b"tttttNnaaaaanNaaaaa".as_slice(), b"aa", b"", b"aaa"];
    let queries = [b"aAAaa".as_slice(), b"CCCCC"];
    for (alphabet, one_n, best, first_minimum, reverse_minimum) in [
        (Alphabet::Iupac, 0, 11, 13, 6),
        (Alphabet::Dna, 1, 12, 12, 5),
    ] {
        let all = [
            (Forward, 11, one_n), (Forward, 12, 0), (Forward, 13, one_n),
            (Forward, 18, one_n), (Forward, 19, 0),
            (Reverse, 4, 1), (Reverse, 5, 0), (Reverse, 6, one_n),
        ];
        let minima = [(Forward, first_minimum, 0), (Forward, 19, 0), (Reverse, reverse_minimum, 0)];
        for (mode, expected) in [
            (Mode::All, all.as_slice()),
            (Mode::Minima, &minima),
            (Mode::Best, &[(Forward, best, 0)]),
        ] {
            let options = Options { alphabet, mode, max_n_frac: 0.2, ..Options::default() };
            for k in [0, 1] {
                let want: Vec<_> = expected.iter().copied().filter(|&(_, _, d)| d <= k).collect();
                for patterns in [&queries[..1], &queries[..]] {
                    let panel = Searcher::new(patterns, k, options).unwrap();
                    let hits = panel.search_many(&records).unwrap();
                    let actual: Vec<_> = hits.iter().map(|h| {
                        assert_eq!((h.text_index, h.pattern_index), (0, 0));
                        (h.strand, h.alignment.target.end, h.alignment.score)
                    }).collect();
                    assert_eq!(actual, want, "{options:?}, k={k}, patterns={patterns:?}");
                }
            }
        }
    }
}

#[test]
fn exact_panel_paths_use_the_verified_end_on_both_strands() {
    let panel = Searcher::new(&[b"AAC", b"CCC"], 0, Options::default()).unwrap();
    let hits = panel.search_many(&[b"TARC".as_slice(), b"TGTT"]).unwrap();
    let got: Vec<_> = hits.iter().map(|h| {
        assert_eq!(h.alignment.cigar(CigarFormat::Extended).to_string(), "3=");
        (h.text_index, h.pattern_index, h.strand, h.alignment.target.clone())
    }).collect();
    assert_eq!(got, [(0, 0, Strand::Forward, 1..4), (1, 0, Strand::Reverse, 1..4)]);
}

#[test]
fn best_prefers_the_earliest_end_over_tied_substitutions() {
    let mut query = [b'A'; 65];
    query[..13].fill(b'G');
    query[40..53].fill(b'G');
    let mut target = [b'T'; 114];
    target[..65].fill(b'A');

    // Deleting all 26 Gs ends at 39. Substituting them ends at 65 for the same cost.
    let options = Options {
        mode: Mode::Best,
        ..Options::default()
    };
    let hits = Searcher::new(&[&query], 26, options)
        .unwrap()
        .search(&target)
        .unwrap();
    assert_eq!(hits.len(), 1);
    let hit = &hits[0];
    assert_eq!(hit.strand, Strand::Forward);
    assert_eq!((hit.alignment.score, hit.alignment.target.end), (26, 39));
}

#[test]
fn best_keeps_earliest_ends_in_sparse_and_repetitive_text() {
    let query: Vec<u8> = (0..65).collect();
    let options = Options {
        mode: Mode::Best,
        ..Options::literal()
    };
    let best = |text: &[u8], k| {
        let searcher = Searcher::new(&[&query], k, options).unwrap();
        let hits = searcher.search(text).unwrap();
        let hit = &hits[0].alignment;
        (hit.score, hit.target.end)
    };
    let mut text = [255; 1024];
    for start in [31, 700] {
        text[start..start + 64].copy_from_slice(&query[..64]);
    }
    // Deleting the last byte beats the tied substitution on each copy.
    assert_eq!(best(&text, 3), (1, 95));
    text[764] = query[64];
    assert_eq!(best(&text, 3), (0, 765));
    text[95] = query[64];
    assert_eq!(best(&text, 0), (0, 96));

    // Enough prefix decoys to exhaust the sparse verifier's work budget.
    let mut dense = query[..16].repeat(32);
    dense.extend_from_slice(&text);
    assert_eq!(best(&dense, 0), (0, 512 + 96));
    assert_eq!(best(&dense, 3), (0, 512 + 96));
}

#[test]
fn rejects_bad_panel_settings_without_searching() {
    let opts = Options::default();
    let rejected = |patterns: &[&[u8]], k, options| {
        let error = Searcher::new(patterns, k, options).err().unwrap();
        assert_eq!(io::Error::from(error).kind(), io::ErrorKind::InvalidInput);
        error
    };
    assert_eq!(rejected(&[], 0, opts), Error::EmptyPanel);
    assert_eq!(
        rejected(&[b"AAA", b"T"], 1, opts),
        Error::InvalidCutoff { pattern_index: 1, pattern_len: 1, cutoff: 1 }
    );
    assert_eq!(
        rejected(&[b"AT!"], 0, opts),
        Error::InvalidPattern { pattern_index: 0, alphabet: Alphabet::Iupac }
    );
    assert_eq!(
        rejected(&[b"AT", b"AT!"], 0, Options { alphabet: Alphabet::Literal, ..opts }),
        Error::InvalidReverseComplement { pattern_index: 1 }
    );
    for cost in [f32::NAN, f32::INFINITY, -0.01, 1.01] {
        let overhang = Some(Overhang { cost, max: None });
        assert_eq!(
            rejected(&[b"A"], 0, Options { overhang, ..opts }),
            Error::InvalidOverhangCost
        );
        assert_eq!(
            rejected(&[b"A"], 0, Options { max_n_frac: cost, ..opts }),
            Error::InvalidMaxNFrac
        );
    }
}

#[test]
fn large_clip_penalties_count_individual_bytes() {
    let penalty = |cost, n| Overhang { cost, max: None }.penalty(n);
    for n in [(1 << 24) + 1, (1 << 24) + 3, isize::MAX as usize - 1] {
        assert_eq!(penalty(1.0, n), n);
        assert_eq!(penalty(0.75, n), n - n.div_ceil(4));
        assert_eq!(penalty(0.5, n), n / 2);
        assert_eq!(penalty(f32::MIN_POSITIVE, n), 0);
    }
    // The short-pattern scorer rounds the f32 product to 7 before flooring.
    assert_eq!(penalty(0.7, 10), 7);
}

#[test]
fn clipped_modes_merge_plateaus_and_preserve_real_coordinates() {
    let options = Options {
        overhang: Some(Overhang {
            cost: 0.49,
            max: Some(2),
        }),
        ..Options::literal()
    };
    let panel = Searcher::new(&[b"TTACGGT"], 0, options).unwrap();
    let hits = panel.search(b"ACG").unwrap();
    assert_eq!(hits.len(), 1);
    let hit = &hits[0];
    assert_eq!(hit.pattern, 2..5);
    assert_eq!(hit.alignment.target, 0..3);
    assert_eq!(hit.alignment.score, 0);
    assert_eq!(hit.alignment.cigar(CigarFormat::Extended).to_string(), "3=");
    assert!(!panel.contains(b"").unwrap());
    assert!(!panel.contains(b"AC").unwrap());
    // A single plateau from the left edge through the interior to two virtual ends.
    for (mode, expected) in [
        (Mode::Minima, vec![(5..6, 0..1)]),
        (Mode::Best, vec![(0..1, 2..3)]),
        (
            Mode::All,
            vec![
                (0..1, 2..3),
                (0..2, 1..3),
                (0..3, 0..3),
                (1..4, 0..3),
                (2..5, 0..3),
                (3..6, 0..3),
                (4..6, 0..2),
                (5..6, 0..1),
            ],
        ),
    ] {
        let panel = Searcher::new(&[b"AAA"], 0, Options { mode, ..options }).unwrap();
        let hits: Vec<_> = panel
            .search(b"AAAAAA")
            .unwrap()
            .into_iter()
            .map(|m| (m.alignment.target, m.pattern))
            .collect();
        assert_eq!(hits, expected);
    }
}

// Compare against the streaming path: it scores the two boundaries with
// scalar columns and searches the interior one pattern at a time.
fn compare_clipped(panel: &Searcher<'_>, records: &[&[u8]], buffers: &mut Buffers) {
    let plan = panel.plan(Some(panel.options.mode));
    let mut expected = Vec::new();
    let mut present = Vec::new();
    for (i, record) in records.iter().enumerate() {
        let found = plan
            .deliver(&plan.target(record), None, |hit| {
                expected.push((i, hit.lane / 2, Strand::from_lane(hit.lane), hit.end, hit.score));
                Ok::<_, Error>(())
            })
            .unwrap();
        present.push((i, found));
    }
    let mut actual = Vec::new();
    for detail in [Detail::Endpoints, Detail::Presence] {
        let mut ends = Vec::new();
        panel
            .visit_batch(records, buffers, detail, |i, event| {
                match event {
                    Event::Endpoint {
                        pattern_index,
                        strand,
                        end,
                        right_clip,
                        score,
                    } => {
                        assert_eq!(detail, Detail::Endpoints);
                        assert_eq!(end, (end + right_clip).min(records[i].len()));
                        actual.push((i, pattern_index, strand, end + right_clip, score));
                    }
                    Event::End { found } => ends.push((i, found)),
                    Event::Match(_) => panic!("unexpected traceback"),
                }
                Ok::<_, Infallible>(())
            })
            .unwrap();
        assert_eq!(ends, present);
    }
    assert_eq!(actual, expected, "{:?}", panel.options);
}

#[test]
fn ambiguous_anchors_keep_the_original_lanes_and_plateaus() {
    let mut motifs = vec![b"NNNNNNNNNN".as_slice(), b"TTTGCAAGCT", b"AAAAAAWAAA"];
    // Cross a packed group with duplicates, U, and spellings that share
    // an eight-base prefix after a single edit.
    motifs.extend([b"TUTGCWAGCT".as_slice(); 17]);
    motifs.extend([b"AARAGCTCAW".as_slice(), b"TGTANATA", b"AWTAAA"]);
    let mut text = vec![b'C'; 8192];
    for end in [10, 513, 1024, 2049, 4096, 8192] {
        text[end - 10..end].copy_from_slice(b"TTTGCAAGCT");
    }
    text[4010..4100].fill(b'A');
    text[6000..6020].copy_from_slice(b"TGTAGATATTTGCWAGCTNN");
    let records: &[&[u8]] = &[
        &text, b"TTTGAAGCT", b"TTTGCTAAGCT", b"TTTGCTAGCT", b"AGCTTGCAAA",
        b"TTNGCAAGCT", b"TTGGCAAGCT", b"AAAGCTCAAT", b"TGTAUATA", b"ATTAAA",
    ];
    let mut buffers = Buffers::default();
    for mode in [Mode::All, Mode::Minima, Mode::Best] {
        for k in [0, 1] {
            for (max_n_frac, overhang) in [
                (0.0, None), (0.2, Some(Overhang { cost: 0.5, max: Some(3) })), (1.0, None),
            ] {
                let options = Options { mode, max_n_frac, overhang, ..Options::default() };
                let panel = Searcher::new(&motifs, k, options).unwrap().into_owned();
                compare_clipped(&panel, records, &mut buffers);
            }
        }
    }
}

#[test]
fn canonical_certificates_follow_the_compiled_iupac_index() {
    let selective = b"ACGTRACGTACGTACG".as_slice();
    // Enough fixed bases on average, but one piece needs 4^8 spellings.
    let dense = b"AAAAAAAANNNNNNNN".as_slice();
    let mut buffers = Buffers::default();
    for reverse_complement in [false, true] {
        let options = Options { mode: Mode::All, reverse_complement, ..Options::default() };
        let compile = |patterns: &[&[u8]]| Searcher::new(patterns, 1, options).unwrap().into_owned();
        assert!(compile(&[b"AAAAWAAAAA"]).uses_canonical_spans());
        assert!(!compile(&[dense]).uses_canonical_spans());
        // With a 7+8 split, only the reverse strand is over the limit.
        assert_eq!(compile(&[b"ACGTACGTACNNNNN"]).uses_canonical_spans(), !reverse_complement);
        for patterns in [[dense, selective], [selective, dense]] {
            let panel = compile(&patterns);
            assert!(panel.uses_canonical_spans());
            compare_clipped(&panel, &[
                b"ACGTGACGTACGTACG", b"AAAAAAAACCTAGCTG", b"CGTACGTACGTCACGT",
                b"ACGTRACGTACGTACG", b"CTGATCGATTTTTTTT", b"CCCCCCCCCCCCCCCC",
            ], &mut buffers);
        }
    }
}

#[test]
fn selected_iupac_seeds_survive_indels_and_unexpandable_siblings() {
    let query = b"NNACGTGCGTACNNNTAGCGGANN";
    let pattern = b"TTACGTGCGTACGTATAGCGGATT";
    let mut records = Vec::new();
    for cut in 0..pattern.len() {
        let mut word = pattern.to_vec();
        word.remove(cut);
        word.insert(13, b'T');
        word.insert(2, b'C');
        let mut text = vec![b'T'; 512];
        text.extend_from_slice(&word);
        records.push(text);
    }
    let mut patterns = [query.as_slice(); 18];
    // Neither orientation matches the T run. An all-N sibling would fill
    // the report and compare the streaming fallback against itself.
    patterns[1] = b"CCCCCCCCCCCCNNNNNNNNNNNN";
    let mut records: Vec<_> = records.iter().map(Vec::as_slice).collect();
    records.push(b"CCCCCCCCCCCCAGCTACTACGAT");
    records.push(&[b'T'; 512]);
    let mut buffers = Buffers::default();
    let options = Options { mode: Mode::All, ..Options::default() };
    let panel = Searcher::new(&patterns, 3, options).unwrap();
    assert!(panel.uses_canonical_spans());
    compare_clipped(&panel, &records, &mut buffers);
}

#[test]
fn clipped_panels_match_streaming_across_modes_and_reused_worker_slots() {
    let queries: &[&[u8]] = &[b"AACA", b"ACGT", b"ARYA", b"ATA", b"AACA", b"AA", &[b'A'; 65]];
    let samples: &[&[u8]] = &[
        b"",
        b"AC",
        b"NR",
        b"CA",
        b"NNN",
        b"NAA",
        b"AAN",
        b"TTGTT",
        b"ACGTAACAYA",
    ];
    let dense = [b'A'; 320];
    let mut records = samples.repeat(3);
    records.push(&dense);
    let pool = rayon::ThreadPoolBuilder::new().num_threads(3).build().unwrap();
    pool.install(|| {
        let mut buffers = Buffers::default();
        for (cost, max, max_n_frac) in [
            (0.0, None, 0.0),
            (0.49, Some(2), 0.25),
            (0.75, None, 1.0),
            (1.0, Some(3), 0.5),
        ] {
            for mode in [Mode::Minima, Mode::All, Mode::Best] {
                let options = Options {
                    overhang: Some(Overhang { cost, max }),
                    max_n_frac,
                    mode,
                    ..Options::default()
                };
                let panel = Searcher::new(queries, 1, options).unwrap();
                compare_clipped(&panel, &records, &mut buffers);
                let short = Searcher::new(&[b"A"], 0, options).unwrap();
                compare_clipped(&short, &records, &mut buffers);
            }
        }
    });
}

#[test]
fn seeded_panels_keep_strand_and_clip_ties_across_ambiguous_runs() {
    let q = b"CCGGATCCGAGAGCTTAAGGCTA";
    let reverse: Vec<_> = q.iter().rev().map(|&b| complement(b).unwrap()).collect();
    let mut text = q[2..].to_vec();
    // At k=3 the first clean end needs 26 bases. Exercise both sides of
    // the restart boundary, including a maximum-span match after a wildcard.
    for len in [25, 26, 49, 50, 51] {
        text.push(b'R');
        let start = text.len();
        text.extend_from_slice(&reverse);
        if len >= 26 {
            for i in [19, 13, 7] {
                text.insert(start + i, b'T');
            }
        }
        text.resize(start + len, b'A');
        text.push(b'N');
        text.extend_from_slice(q);
        text.extend_from_slice(b"UT");
        text.extend_from_slice(q);
    }
    text.extend_from_slice(&[b'N'; 80]);
    text.extend_from_slice(&reverse);
    text.extend_from_slice(&q[..20]);

    let mut buffers = Buffers::default();
    for mode in [Mode::All, Mode::Minima, Mode::Best] {
        for max_n_frac in [0.0, 0.2, 1.0] {
            for overhang in [None, Some(Overhang { cost: 0.5, max: Some(3) })] {
                let options = Options { mode, max_n_frac, overhang, ..Options::default() };
                let panel = Searcher::new(&[q, q, &reverse], 3, options).unwrap();
                compare_clipped(&panel, &[&text, &text[21..]], &mut buffers);
            }
        }
    }
}

#[test]
fn degenerate_neighborhoods_match_streaming_across_the_density_limit() {
    let mut buffers = Buffers::default();
    let records = [b"ACGAGTCGTTACGAGCGTT".as_slice(), b"ACGNGCGTTACCGCGTT", b"AAACGACTGT"];
    // Sixteen oriented lanes, with 16 or 64 concrete alternatives per anchor.
    for q in [b"ACNNGTCGTT", b"ACNNNGCGTT"] {
        for mode in [Mode::All, Mode::Minima, Mode::Best] {
            let options = Options { mode, ..Options::default() };
            let panel = Searcher::new(&[q.as_slice(); 8], 1, options).unwrap();
            compare_clipped(&panel, &records, &mut buffers);
        }
    }
}

#[test]
fn strided_literal_panels_check_all_bytes_of_colliding_keys() {
    let q = [0xff, 0xf8, 0x03, 0xae, 0x81, 0x83, 0x05, 0x76, 0x12];
    let other = q.map(|b| b ^ 0xf9);
    let panel = Searcher::new(&[&q, &other], 0, Options::literal()).unwrap();
    // Leave enough sparse text that four matches don't force dense fallback.
    let mut text = [q, other, other, q].concat();
    text.resize(1024, 0);
    let hits: Vec<_> = panel
        .search(&text)
        .unwrap()
        .into_iter()
        .map(|h| (h.pattern_index, h.alignment.target))
        .collect();
    assert_eq!(hits, [(0, 0..9), (0, 27..36), (1, 9..18), (1, 18..27)]);
}

#[test]
fn real_and_virtual_ends_belong_to_exactly_one_chunk() {
    let mut text = vec![b'G'; 2 * hits::CHUNK + 61];
    let q = b"CCGGATCCGAGAGCTTAAGGCTA";
    let n = text.len();
    text[..q.len() - 3].copy_from_slice(&q[3..]);
    for pos in [hits::CHUNK - 10, 2 * hits::CHUNK - 10] {
        text[pos..pos + q.len()].copy_from_slice(q);
    }
    text[n - 13..].copy_from_slice(&q[..13]);
    let options = Options {
        mode: Mode::All,
        overhang: Some(Overhang {
            cost: 0.25,
            max: None,
        }),
        ..Options::default()
    };
    let panel = Searcher::new(&[q, q, &[b'T'; 64]], 3, options).unwrap();
    rayon::ThreadPoolBuilder::new()
        .num_threads(2)
        .build()
        .unwrap()
        .install(|| {
            let mut buffers = Buffers::default();
            for record in [&text[..], &text[..hits::CHUNK + 2], &text[..8]] {
                compare_clipped(&panel, &[record], &mut buffers);
            }
        });
}

#[test]
fn prepared_and_folded_search_agree_with_streamed_alternatives() {
    let panel = Searcher::new(
        &[b"ACAG", b"ATAG", b"CAGG"],
        1,
        Options {
            mode: Mode::Alignments,
            max_n_frac: 0.25,
            overhang: Some(Overhang {
                cost: 0.5,
                max: Some(2),
            }),
            ..Options::default()
        },
    )
    .unwrap();
    let raw: &[&[u8]] = &[b"NtAg", b"ctg", b"acag", b"cagn", b"nnn", b""];
    let upper: Vec<_> = raw.iter().map(|s| s.to_ascii_uppercase()).collect();
    let key = |i, hit: Match| {
        (
            i,
            hit.pattern_index,
            hit.strand,
            hit.pattern,
            hit.alignment.cigar(CigarFormat::Extended).to_string(),
            hit.alignment.target,
            hit.alignment.score,
        )
    };
    let expected: Vec<_> = raw
        .iter()
        .enumerate()
        .flat_map(|(i, text)| {
            panel
                .search_all_alignments(text)
                .unwrap()
                .into_iter()
                .map(move |hit| key(i, hit))
        })
        .collect();
    for results in [
        panel.search_many(raw).unwrap(),
        panel.search_prepared(&upper).unwrap(),
    ] {
        let actual: Vec<_> = results.into_iter().map(|hit| key(hit.text_index, hit)).collect();
        assert_eq!(actual, expected);
    }
}

#[test]
fn scoped_pruning_and_global_stop_survive_record_and_strand_dispatch() {
    let panel = Searcher::new(&[b"GATTC", b"GATTC"], 1, Options::literal()).unwrap();
    let mut paths = Vec::new();
    let outcome = panel
        .visit_alignments(b"GATC", true, |complete, m| {
            if !complete && m.pattern == (3..5) && m.alignment.target == (2..4) {
                return Continuation::Prune;
            }
            if complete {
                paths.push((
                    m.pattern_index,
                    m.alignment.cigar(CigarFormat::Extended).to_string(),
                ));
                return Continuation::Break;
            }
            Continuation::Continue
        })
        .unwrap();
    assert!(outcome.is_break());
    assert_eq!(paths, [(0, "3=1I1=".to_owned())]);
    assert_eq!(panel.search_all_alignments(b"GATC").unwrap().len(), 4);
}

#[test]
fn alternative_spans_are_filtered_individually_in_both_entry_points() {
    let options = Options {
        mode: Mode::Alignments,
        reverse_complement: false,
        max_n_frac: 0.0,
        ..Options::default()
    };
    let panel = Searcher::new(&[b"ACA", b"ACA"], 1, options).unwrap();
    let hits = panel.search(b"nca").unwrap();
    assert_eq!(hits.len(), 2);
    for (i, h) in hits.iter().enumerate() {
        assert_eq!(
            (h.pattern_index, h.alignment.score, h.alignment.target.clone()),
            (i, 1, 1..3)
        );
    }
    assert!(panel.contains(b"NCA").unwrap());
    assert!(!panel.contains(b"NNN").unwrap());
    let panel = Searcher::new(
        &[b"AGTTCG"],
        0,
        Options {
            mode: Mode::Alignments,
            overhang: Some(Overhang {
                cost: 0.4,
                max: Some(2),
            }),
            ..Options::default()
        },
    )
    .unwrap();
    let hits = panel.search_all_alignments(b"CGAA").unwrap();
    assert_eq!(hits.len(), 1);
    assert_eq!(hits[0].pattern, 2..6);
    assert_eq!(hits[0].strand, Strand::Reverse);
}

#[test]
fn only_admissible_exact_runs_suppress_alternatives_at_other_ends() {
    let options = Options {
        mode: Mode::Alignments,
        reverse_complement: false,
        max_n_frac: 0.0,
        ..Options::default()
    };
    // Extending 1=1I to 2= would introduce the N. At the inclusive
    // threshold, that very same exact extension should win instead.
    for (max_n_frac, end, cigar) in [(0.0, 1, "1=1I"), (0.5, 2, "2=")] {
        let panel = Searcher::new(&[b"AC"], 1, Options { max_n_frac, ..options }).unwrap();
        assert!(panel.contains(b"an").unwrap());
        let hits = panel.search(b"an").unwrap();
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].alignment.target, 0..end);
        assert_eq!(hits[0].alignment.cigar(CigarFormat::Extended).to_string(), cigar);
    }

    // Replacing the last 1D1= with 1= would raise the fraction from 1/3
    // to 1/2. The N is in the shared prefix, not in the shortcut itself.
    let panel = Searcher::new(&[b"AC"], 1, Options { max_n_frac: 1.0 / 3.0, ..options }).unwrap();
    let hits = panel.search_all_alignments(b"NCC").unwrap();
    assert!(hits.iter().any(|hit| {
        hit.alignment.target == (0..3)
            && hit.alignment.score == 1
            && hit.alignment.cigar(CigarFormat::Extended).to_string() == "1=1D1="
    }));
}

#[test]
fn owned_batch_preserves_order_when_a_dense_record_restarts_as_a_stream() {
    let panel = Searcher::new(&[b"AC", b"GT"], 0, Options::literal()).unwrap();
    let dense = b"AC".repeat(600);
    let records = [b"GT".as_slice(), &dense, b"", b"ACGT"];
    let hits = panel.search_prepared(&records).unwrap();
    let expected = std::iter::once((0, 1, 0..2))
        .chain((0..600).map(|i| (1, 0, 2 * i..2 * i + 2)))
        .chain([(3, 0, 0..2), (3, 1, 2..4)]);
    assert!(hits.into_iter().map(|h| (h.text_index, h.pattern_index, h.alignment.target)).eq(expected));
}

#[test]
fn reusable_streaming_buffers_never_replay_old_winners_or_swallow_errors() {
    let mut buffers = Buffers::default();
    let records = [b"ACGACG".as_slice()];
    for (mode, expected) in [
        (Mode::Best, vec![3]),
        (Mode::Minima, vec![3, 6]),
        (Mode::All, vec![3, 6]),
    ] {
        let panel = Searcher::new(
            &[b"ACG", b"TTT"],
            0,
            Options {
                mode,
                ..Options::literal()
            },
        )
        .unwrap();
        let mut ends = Vec::new();
        panel
            .visit_batch(&records, &mut buffers, Detail::Endpoints, |_, event| {
                match event {
                    Event::Endpoint { end, .. } => ends.push(end),
                    Event::End { found } => assert!(found),
                    _ => panic!("unexpected traceback"),
                }
                Ok::<_, Infallible>(())
            })
            .unwrap();
        assert_eq!(ends, expected);
    }
    let mut calls = 0;
    let panel = Searcher::new(
        &[b"ACG"],
        0,
        Options {
            mode: Mode::Alignments,
            ..Options::literal()
        },
    )
    .unwrap();
    let err = panel
        .visit_batch(&records, &mut buffers, Detail::Alignments, |_, _| {
            calls += 1;
            Err(io::Error::new(io::ErrorKind::BrokenPipe, "output closed"))
        })
        .unwrap_err();
    assert!(matches!(err, VisitError::Visitor(_)));
    let io_error = io::Error::from(err);
    assert_eq!(io_error.kind(), io::ErrorKind::BrokenPipe);
    assert_eq!(io_error.to_string(), "output closed");
    assert_eq!(calls, 1);
}

#[test]
fn visitor_failure_keeps_its_origin_across_streamed_and_buffered_records() {
    // Even a visitor that itself runs a search must not be mistaken for
    // the searcher delivering these events.
    let failure = Error::Alignment(crate::Error::InputTooLong);
    let mut buffers = Buffers::default();
    let dense = b"AC".repeat(600);
    let clip = Overhang { cost: 0.0, max: Some(1) };
    for (mode, overhang) in [(Mode::All, None), (Mode::All, Some(clip)), (Mode::Alignments, None)] {
        let options = Options { mode, overhang, ..Options::literal() };
        let panel = Searcher::new(&[b"AC", b"GT"], 0, options).unwrap();
        for first in [b"AC".as_slice(), &dense] {
            for detail in [Detail::Endpoints, Detail::Alignments, Detail::Presence] {
                let mut seen = Vec::new();
                let result = panel.visit_batch(&[first, b"GT"], &mut buffers, detail, |i, _| {
                    seen.push(i);
                    Err(failure)
                });
                assert_eq!(result, Err(VisitError::Visitor(failure)));
                assert_eq!(seen, [0]);
            }
        }
    }
}

#[test]
fn search_errors_keep_the_alignment_cause_when_converted_to_io() {
    use std::error::Error as _;
    let error = Error::from(crate::Error::InputTooLong);
    assert_eq!(
        error.source().unwrap().downcast_ref::<crate::Error>(),
        Some(&crate::Error::InputTooLong)
    );
    let io_error = io::Error::from(VisitError::<io::Error>::Search(error));
    assert_eq!(io_error.kind(), io::ErrorKind::Other);
    assert_eq!(io_error.get_ref().unwrap().downcast_ref::<Error>(), Some(&error));
}
