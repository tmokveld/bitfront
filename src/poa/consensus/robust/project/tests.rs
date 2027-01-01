//! Enumerate complete walks and **all** global edit scripts. Attach the
//! tie keys to the finished scripts, independently of the row recurrence.

use super::super::baseline;
use super::*;

fn paths(g: &Graph, prefix: &mut Vec<usize>, out: &mut Vec<Consensus>) {
    let from = prefix.last().copied().unwrap_or(SOURCE);
    for e in g.edges().iter().filter(|e| e.from == from) {
        if e.to == SINK {
            out.push(g.consensus_from_walk(prefix).unwrap());
        } else {
            prefix.push(e.to);
            paths(g, prefix, out);
            prefix.pop();
        }
    }
}

type Script = (usize, Vec<(u8, usize)>);

fn scripts(
    c: &Consensus,
    draft: &[u8],
    i: usize,
    j: usize,
    log: &mut Script,
    best: &mut Option<Script>,
) {
    if i == c.walk.len() && j == draft.len() {
        let candidate = (log.0, log.1.iter().rev().copied().collect());
        if best.as_ref().is_none_or(|b| candidate < *b) {
            *best = Some(candidate);
        }
        return;
    }
    for (op, di, dj) in [(0, 1, 1), (1, 1, 0), (2, 0, 1)] {
        if i + di > c.walk.len() || j + dj > draft.len() {
            continue;
        }
        let edit = usize::from(op != 0 || c.sequence[i] != draft[j]);
        let from = if i == 0 { SOURCE } else { c.walk[i - 1] };
        log.1.push((op, from));
        log.0 += edit;
        scripts(c, draft, i + di, j + dj, log, best);
        log.0 -= edit;
        log.1.pop();
    }
}

fn oracle(g: &Graph, choices: &[Consensus], draft: &[u8], local: bool) -> (Consensus, usize) {
    let (edits, _, _, _, k) = choices
        .iter()
        .enumerate()
        .map(|(k, c)| {
            let mut best = None;
            scripts(c, draft, 0, 0, &mut (0, vec![]), &mut best);
            let (edits, trace) = best.unwrap();
            let penalty = if local {
                c.walk.iter().map(|&id| g.paths().filter(|p| p.contains(&id)).count()).sum()
            } else {
                (c.walk.len() + 1) * g.paths().len()
            };
            let gain = 2 * c.total_support as i64 - penalty as i64;
            (edits, Reverse(gain), c.walk.last().copied().unwrap_or(SOURCE), trace, k)
        })
        .min()
        .unwrap();
    (g.consensus_from_walk(&choices[k].walk).unwrap(), edits)
}

#[test]
fn signed_support_and_projection_match_enumeration() {
    let words: &[&[u8]] = &[b"", b"A", b"B", b"AA", b"AB", b"BA", b"BB"];
    for p in [(1, 0, 1), (2, 5, 1)] {
        let mut aligner = Aligner::new(p.0, p.1, p.2).unwrap();
        for n in 1..=3 {
            for mut code in 0..words.len().pow(n) {
                let reads: Vec<_> = (0..n)
                    .map(|_| {
                        let r = words[code % words.len()];
                        code /= words.len();
                        r
                    })
                    .collect();
                let g = Graph::from_reads(&reads, &mut aligner).unwrap();
                let mut choices = vec![];
                paths(&g, &mut vec![], &mut choices);
                for d in 0..=3 {
                    check_prefixes(&g, &choices, 4, d);
                }
                let largest = choices
                    .iter()
                    .max_by_key(|c| {
                        let score =
                            2 * c.total_support as i64 - i64::from(n) * (1 + c.walk.len() as i64);
                        let ids = c.walk.iter().rev().copied().chain([SOURCE]).collect::<Vec<_>>();
                        (score, c.total_support, Reverse(ids))
                    })
                    .unwrap();
                let vote = baseline::edge_vote(&g, reads.iter().map(|r| r.len()).sum()).unwrap();
                assert_eq!(largest, &vote, "{p:?} {reads:?}");
                for &word in words {
                    for local in [false, true] {
                        let expected = oracle(&g, &choices, word, local);
                        assert_eq!(
                            tied(&g, word, local, expected.1).unwrap(),
                            expected,
                            "{p:?} {reads:?} {word:?} {local}"
                        );
                    }
                }
            }
        }
    }
}

// A word can take several routes to the same vertex. Check the two
// boundaries against *every* prefix length on every complete walk.
fn check_prefixes(g: &Graph, choices: &[Consensus], m: usize, d: usize) {
    let (head, next) = super::super::super::incoming(g).unwrap();
    let Band { rows, rank, cells } = band(g, m, d, &head, &next).unwrap();
    assert_eq!(rows.len(), m + 1);
    let mut count = 0;
    for (i, span) in rows.iter().enumerate() {
        assert_eq!(span.offset, count);
        for (v, _) in span.nodes(g) {
            assert_eq!(span.index(rank[v] - 1), count);
            count += 1;
        }
        for path in choices {
            for (k, &v) in path.walk.iter().enumerate() {
                if i.abs_diff(k + 1) <= d {
                    assert!(span.nodes(g).any(|(u, _)| u == v));
                }
            }
        }
    }
    assert_eq!(count, cells);
}

#[test]
fn narrow_projection_keeps_long_jumps_and_endpoints() {
    let word: Vec<_> = (0..120).collect();
    let shorter = [&word[..25], &word[84..]].concat();
    let longer = [&word[..80], &[255; 31], &word[80..]].concat();
    let suffix = word[40..].to_vec();
    let prefix = word[..77].to_vec();
    let empty = vec![];
    let reads = [&word, &shorter, &longer, &suffix, &prefix, &empty];
    let mut a = Aligner::new(2, 2, 1).unwrap();
    let g = Graph::from_reads(reads, &mut a).unwrap();
    let (head, next) = super::super::super::incoming(&g).unwrap();
    let n = g.dag().nodes().len();
    let chain = Graph::from_read(&word).unwrap();
    let (inbound, link) = super::super::super::incoming(&chain).unwrap();
    let slim = band(&chain, word.len(), 1, &inbound, &link).unwrap();
    assert_eq!(slim.cells, word.len() * 3 - 1);
    for r in reads {
        for k in [0, r.len() / 2, r.len()] {
            let draft = [&r[..k], &[254], &r[k..]].concat();
            let (_, d) = native(&g, &draft).unwrap();
            assert_eq!(d, 1);
            let narrow = band(&g, draft.len(), d, &head, &next).unwrap();
            assert!(narrow.cells < n * (draft.len() + 1));
            for local in [true, false] {
                let result = tied(&g, &draft, local, d).unwrap();
                assert_eq!(result.1, d);
                // Admit every cell. Force both boundary scans to stop.
                assert_eq!(result, tied(&g, &draft, local, n + draft.len()).unwrap());
            }
        }
    }
}
