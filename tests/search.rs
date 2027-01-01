//! Check the complete ordered result against a scalar row, independently of
//! panel construction, compressed plateaus and search's equality tables.

use bitfront::{
    Op,
    search::{Buffers, Detail, Event, Match, Mode, Options, PreparedText, Searcher, Strand},
};
use std::ops::Range;

fn bases(code: u8) -> &'static [u8] {
    match code.to_ascii_uppercase() {
        b'A' => b"A",
        b'C' => b"C",
        b'G' => b"G",
        b'T' | b'U' => b"T",
        b'R' => b"AG",
        b'Y' => b"CT",
        b'N' => b"ACGT",
        _ => panic!("unexpected fixture symbol"),
    }
}

fn reverse(query: &[u8]) -> Vec<u8> {
    query
        .iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' | b'U' => b'A',
            b'R' => b'Y',
            b'Y' => b'R',
            b'N' => b'N',
            _ => panic!("unexpected fixture symbol"),
        })
        .collect()
}

fn scores(query: &[u8], text: &[u8], k: usize, reject_n: bool) -> Vec<usize> {
    // Row zero allows any target start. Column zero consumes the query prefix.
    let mut prev = vec![0; text.len() + 1];
    for (i, &a) in query.iter().enumerate() {
        let mut next = vec![i + 1];
        for (j, &b) in text.iter().enumerate() {
            let compatible = bases(a).iter().any(|base| bases(b).contains(base));
            let diag = prev[j] + usize::from(!compatible);
            next.push(diag.min(1 + next[j].min(prev[j + 1])));
        }
        prev = next;
    }
    // Only filter exact matches here. Their span is fixed, so tied starts
    // cannot make a different path pass the N threshold.
    if reject_n {
        assert_eq!(k, 0);
        for (end, cost) in prev.iter_mut().enumerate() {
            if *cost == 0 && text[end - query.len()..end].contains(&b'N') {
                *cost = k + 1;
            }
        }
    }
    prev
}

type Endpoint = (usize, Strand, usize, usize);

fn expected(queries: &[&[u8]], text: &[u8], k: usize, reject_n: bool, mode: Mode) -> Vec<Endpoint> {
    let mut expected = Vec::new();
    for (id, query) in queries.iter().enumerate() {
        let q = query.to_ascii_uppercase();
        let rc = reverse(&q);
        let mut group = Vec::new();
        for (strand, pattern) in [(Strand::Forward, &q), (Strand::Reverse, &rc)] {
            if strand == Strand::Reverse && q == rc {
                continue;
            }
            let row = scores(pattern, text, k, reject_n);
            for end in 1..row.len() {
                let price = row[end];
                if price > k {
                    continue;
                }
                if mode == Mode::Minima {
                    // Inspect both neighbors of the entire plateau.
                    let left = row[..end].iter().rev().find(|&&d| d != price);
                    if left.is_some_and(|&d| d < price)
                        || row.get(end + 1).is_some_and(|&d| d <= price)
                    {
                        continue;
                    }
                }
                group.push((id, strand, end, price));
            }
        }
        if mode == Mode::Best {
            // Iteration order breaks ties by strand, then end.
            expected.extend(group.into_iter().min_by_key(|hit| hit.3));
        } else {
            expected.extend(group);
        }
    }
    expected
}

fn replay(queries: &[&[u8]], text: &[u8], hit: Match) -> Endpoint {
    let mut query = queries[hit.pattern_index].to_ascii_uppercase();
    assert_eq!(hit.pattern, 0..query.len());
    if hit.strand == Strand::Reverse {
        query = reverse(&query);
    }
    let path = hit.alignment;
    let span = &text[path.target.clone()];
    let (mut i, mut j, mut price) = (0, 0, 0);
    let mut last = None;
    for run in path.runs {
        assert!(run.len > 0);
        assert_ne!(last, Some(run.op));
        last = Some(run.op);
        for _ in 0..run.len {
            match run.op {
                Op::Insert => i += 1,
                Op::Delete => j += 1,
                Op::Match | Op::Mismatch => {
                    let equal = bases(query[i])
                        .iter()
                        .any(|base| bases(span[j]).contains(base));
                    assert_eq!(equal, run.op == Op::Match);
                    i += 1;
                    j += 1;
                }
            }
            price += usize::from(run.op != Op::Match);
        }
    }
    assert_eq!((i, j, price), (query.len(), span.len(), path.score));
    (hit.pattern_index, hit.strand, path.target.end, price)
}

fn check(queries: &[&[u8]], text: &[u8], k: usize, reject_n: bool) {
    for mode in [Mode::All, Mode::Minima, Mode::Best] {
        let expected = expected(queries, text, k, reject_n, mode);
        let options = Options {
            mode,
            max_n_frac: if reject_n { 0.0 } else { 1.0 },
            ..Options::default()
        };
        let search = Searcher::new(queries, k, options).unwrap();
        let actual: Vec<_> = search
            .search(text)
            .unwrap()
            .into_iter()
            .map(|hit| {
                assert_eq!(hit.text_index, 0);
                replay(queries, text, hit)
            })
            .collect();
        assert_eq!(actual, expected, "{mode:?}, k={k}");
        assert_eq!(search.contains(text).unwrap(), !expected.is_empty());
    }
}

#[test]
fn ambiguous_panels_preserve_every_end_and_both_tie_breaks() {
    let mut queries = vec![b"acgtracgtu".as_slice(); 9];
    queries.extend([b"GACGTTCAGT".as_slice(), b"ACGT", b"TGYYACTGGA"]);
    let mut text = vec![b'C'; 4120];
    for i in [5, 504, 2043, 4087] {
        text[i..i + 10].copy_from_slice(b"acgtgacgtt");
    }
    text[1010..1021].copy_from_slice(b"ACGTTGACGTT");
    text[2010..2019].copy_from_slice(b"ACGTGACGT");
    text[4090] = b'N';
    text.extend_from_slice(b"AGUACGRYACGTAACGTT");
    for k in [0, 1, 3] {
        check(&queries, &text, k, false);
        check(&queries[..1], &text, k, false);
    }
}

#[test]
fn rejected_exact_spans_split_the_plateau_before_selection() {
    let mut text = b"NAAANAAA".to_vec();
    text.extend([b'N'; 128]);
    text.extend_from_slice(b"AAATTTTGNAARAA");
    check(&[b"AAA", b"ARA", b"AAA"], &text, 0, true);
    check(&[b"AAA"], &[b'N'; 128], 0, true);
}

struct Prepared {
    upper: Vec<u8>,
    clean: Vec<Range<usize>>,
}

impl PreparedText for Prepared {
    fn bytes(&self) -> &[u8] {
        &self.upper
    }

    fn canonical_spans(&self) -> &[Range<usize>] {
        &self.clean
    }
}

#[test]
fn prepared_records_keep_boundary_hits_and_restart_without_duplicates() {
    // A complete eleven-byte span ending one byte into the next chunk.
    // The two short fragments would match if records were concatenated.
    let cut = 128 * 1024;
    let mut long = vec![b'C'; cut + 31];
    long[cut - 10..=cut].copy_from_slice(b"acgttgacgtt");
    long[16_380..16_390].copy_from_slice(b"acgtgacgnt");
    let dense = b"acgtgacgtt".repeat(400);
    let raw: &[&[u8]] = &[b"acgtg", b"acgtt", &long, &dense, b""];
    let records: Vec<_> = raw
        .iter()
        .map(|text| {
            let upper = text.to_ascii_uppercase();
            let mut clean = Vec::new();
            let mut start = 0;
            for (end, b) in upper.iter().enumerate() {
                if !b"ACGT".contains(b) {
                    if start < end {
                        clean.push(start..end);
                    }
                    start = end + 1;
                }
            }
            if start < upper.len() {
                clean.push(start..upper.len());
            }
            Prepared { upper, clean }
        })
        .collect();

    let mut buffers = Buffers::default();
    let panel: &[&[u8]] = &[b"ACGTGACGTT", b"AACGTCACGT", b"ACGTGACGTT"];
    for queries in [panel, &panel[..1]] {
        let options = Options {
            mode: Mode::All,
            max_n_frac: 1.0,
            ..Options::default()
        };
        let search = Searcher::new(queries, 1, options).unwrap();
        let mut want = Vec::new();
        let mut found = Vec::new();
        for (index, text) in raw.iter().enumerate() {
            let row = expected(queries, text, 1, false, Mode::All);
            found.push(!row.is_empty());
            want.extend(row.into_iter().map(|hit| (index, hit)));
        }
        assert_eq!(found, [false, false, true, true, false]);
        assert!(want.contains(&(2, (0, Strand::Forward, cut + 1, 1))));
        for hits in [
            search.search_many(raw).unwrap(),
            search.search_prepared(&records).unwrap(),
        ] {
            let got: Vec<_> = hits
                .into_iter()
                .map(|hit| (hit.text_index, replay(queries, raw[hit.text_index], hit)))
                .collect();
            assert_eq!(got, want);
        }

        let mut got = Vec::new();
        let mut ends = Vec::new();
        search
            .visit_batch(&records, &mut buffers, Detail::Endpoints, |index, event| {
                assert_eq!(index, ends.len());
                match event {
                    Event::End { found } => ends.push(found),
                    Event::Endpoint {
                        pattern_index,
                        strand,
                        end,
                        score,
                        right_clip,
                    } => {
                        assert_eq!(right_clip, 0);
                        got.push((index, (pattern_index, strand, end, score)));
                    }
                    Event::Match(_) => panic!("unexpected traceback"),
                }
                Ok::<_, ()>(())
            })
            .unwrap();
        assert_eq!(got, want);
        assert_eq!(ends, found);
    }
}
