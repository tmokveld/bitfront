#![no_main]

use bitfront::{Op, Run, graph::{self, Aligner, Error}, poa::{self, Graph}};
use bitfront_fuzz::graph_oracle as oracle;
use libfuzzer_sys::fuzz_target;

#[path = "../../src/graph/tests/scripts.rs"]
mod scripts;
#[path = "../../src/poa/tests/reference.rs"]
mod reference;
#[path = "../../src/poa/tests/choices.rs"]
mod choices;
#[path = "../../src/poa/tests/check.rs"]
mod check;

fuzz_target!(|data: &[u8]| {
    let Some((&flags, mut bytes)) = data.split_first() else { return };
    let model = match flags & 7 {
        0 => (1, 0, 1),
        1 => (15, 5, 1),
        2 => (usize::MAX, usize::MAX - 1, 1),
        3 => (3, usize::MAX, usize::MAX),
        _ => (2, 5, 1),
    };
    let mut a = Aligner::new(model.0, model.1, model.2).unwrap();
    let mut retry = Aligner::new(2, 5, 1).unwrap();
    let mut reads = Vec::new();
    while let Some((&len, rest)) = bytes.split_first() {
        let max = if flags & 128 != 0 { 17 } else { 5 };
        let (read, tail) = rest.split_at((usize::from(len) % max).min(rest.len()));
        reads.push(read);
        if reads.len() == 8 { break; }
        bytes = tail;
    }
    if reads.is_empty() { return; }
    let mut g = Graph::from_read(reads[0]).unwrap();
    let mut table = reference::Table::first(reads[0]);
    for (i, &read) in reads.iter().enumerate() {
        if i != 0 {
            let saved = g.snapshot().unwrap();
            let state = table.state();
            let tiny = read.len() <= 4 && state.nodes.len() + read.len() <= 10;
            let expected = tiny.then(|| state.best(read, model));
            let cost = a.score(read, &saved);
            let hit = match g.add(&mut a, read) {
                Err(Error::ScoreOverflow) => {
                    assert_eq!(cost, Err(Error::ScoreOverflow));
                    if let Some((price, ..)) = expected { assert!(price > usize::MAX as u128); }
                    assert_eq!(check::observe(&g, &reads[..i]), state);
                    g.add(&mut retry, read).unwrap()
                }
                result => {
                    let hit = result.unwrap();
                    assert_eq!(cost, Ok(hit.score));
                    if let Some((price, ids, runs)) = expected {
                        assert_eq!((hit.score as u128, &hit.walk, &hit.runs), (price, &ids, &runs));
                    }
                    assert_eq!(a.align(read, &saved).unwrap(), hit);
                    let text = state.input().spell(&hit.walk);
                    assert_eq!(oracle::replay(read, &text, model, &hit.runs), hit.score as u128);
                    hit
                }
            };
            check::snapshot(&saved, &state);
            table.record(read, &hit.walk, &hit.runs);
        }
        let actual = check::observe(&g, &reads[..=i]);
        assert_eq!(actual, table.state());
        assert_eq!(a.score_at_most(read, g.dag(), 0), Ok(Some(0)));
    }
});
