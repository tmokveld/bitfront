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
                            tied(&g, word, local).unwrap(),
                            expected,
                            "{p:?} {reads:?} {word:?} {local}"
                        );
                    }
                }
            }
        }
    }
}
