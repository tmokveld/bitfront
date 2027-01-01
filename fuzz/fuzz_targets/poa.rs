#![no_main]

use bitfront::{CigarFormat, Op, Run, graph::{self, Aligner, Error}, poa::{self, Graph}};
use bitfront_fuzz::{affine_oracle, graph_oracle as oracle};
use libfuzzer_sys::fuzz_target;

#[path = "../../src/graph/tests/scripts.rs"]
mod scripts;
#[path = "shared/modes.rs"]
mod modes;
#[path = "../../src/poa/tests/reference.rs"]
mod reference;
#[path = "../../src/poa/tests/choices.rs"]
mod choices;
#[path = "../../src/poa/tests/check.rs"]
mod check;

// Query a previously built snapshot, then reuse the worker for the
// global update. The dense reference supplies every cut and spelling.
fn placement(
    a: &mut Aligner, dag: &graph::Dag, state: &reference::State, read: &[u8],
    model: oracle::Model, infix: bool,
) {
    let paths = state.input().paths().unwrap();
    let spans = paths.iter().flat_map(oracle::Path::intervals)
        .filter(|s| infix || s.start == oracle::S).collect::<Vec<_>>();
    let scripts = spans.iter().map(|s| scripts::tiny(read, s.text, model)).collect::<Vec<_>>();
    let (span, best) = scripts::placed(spans.into_iter().zip(&scripts));
    let result = if infix { a.align_infix(read, dag) } else { a.align_prefix(read, dag) };
    if let Ok(price) = usize::try_from(best.price) {
        let hit = result.unwrap();
        assert_eq!((hit.start, hit.end), (span.start, span.end()));
        assert_eq!(hit.alignment.score, price);
        assert_eq!(hit.alignment.walk, span.ids);
        assert_eq!(hit.alignment.runs, best.runs());
    } else {
        assert_eq!(result, Err(Error::ScoreOverflow));
    }
}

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
    let stream;
    let adaptive = flags == 253 && bytes.len() >= 4;
    if adaptive {
        let n = 384 + usize::from(bytes[0]);
        let base: Vec<_> = bytes.iter().copied().cycle().take(n).collect();
        let mut fork = base.clone();
        fork[usize::from(bytes[1]) + 1] ^= 1;
        let mut next = fork.clone();
        next[n - 2] ^= 2;
        if bytes[2] & 1 != 0 { next.splice(n / 2..n / 2, [bytes[3]; 7]); }
        let mut hard = base.clone();
        for byte in &mut hard { *byte ^= bytes[3] | 1; }
        stream = [base, fork, next, hard];
        reads.extend(stream.iter().map(Vec::as_slice));
        reads.push(&stream[0][..64]);
    } else {
        while let Some((&len, rest)) = bytes.split_first() {
            let max = if flags & 128 != 0 { 17 } else { 5 };
            let (read, tail) = rest.split_at((usize::from(len) % max).min(rest.len()));
            reads.push(read);
            if reads.len() == 8 { break; }
            bytes = tail;
        }
    }
    if reads.is_empty() { return; }
    let mut overflow = false;
    let mut g = Graph::from_read(reads[0]).unwrap();
    let mut table = reference::Table::first(reads[0]);
    for (i, &read) in reads.iter().enumerate() {
        if i != 0 {
            let saved = g.snapshot().unwrap();
            let state = table.state();
            let tiny = read.len() <= 4 && state.nodes.len() + read.len() <= 10;
            let expected = tiny.then(|| state.best(read, model));
            if tiny && state.nodes.len() + read.len() <= 7 {
                placement(&mut a, &saved, &state, read, model, flags & 8 != 0);
                let keys = [flags ^ i as u8, bytes.first().copied().unwrap_or(flags), i as u8, flags];
                modes::tiny([g.dag(), &saved], &state.input().paths().unwrap(), read, model, keys);
            } else if adaptive && i == 2 {
                modes::scaled([g.dag(), &saved], read, bytes[..4].try_into().unwrap());
            }
            let cost = a.score(read, &saved);
            let result = if flags & 16 == 0 {
                g.add(&mut a, read)
            } else {
                g.add_with_path(&mut a, read).map(|added| {
                    assert_eq!(added.read_path.len(), read.len());
                    added.alignment
                })
            };
            let hit = match result {
                Err(Error::ScoreOverflow) => {
                    overflow = true;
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
                    if adaptive {
                        // Check the actual read addition against a wide solve
                        // on the previous snapshot, including all ties.
                        let k = 65536;
                        let mut wide = Aligner::new(k * model.0, k * model.1, k * model.2).unwrap();
                        let mut scaled = wide.align(read, &saved).unwrap();
                        assert_eq!(scaled.score, hit.score * k);
                        scaled.score = hit.score;
                        assert_eq!(scaled, hit);
                    }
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
        let key = data[(i + 1) % data.len()].wrapping_add(flags);
        choices::additive(&g, &actual, key);
        if !adaptive || i + 1 == reads.len() { choices::robust(&g, &actual); }
        let path = &actual.paths[i];
        assert_eq!(g.consensus_from_walk(path).unwrap().sequence, read);
        let mut broken = path.clone();
        broken.insert(usize::from(key) % (path.len() + 1), graph::SINK);
        assert!(g.consensus_from_walk(&broken).is_err());
        assert_eq!(a.score_at_most(read, g.dag(), 0), Ok(Some(0)));
    }
    let batch = Graph::from_reads(&reads, &mut a);
    let mut observed = bitfront::poa::TemplateReads::default();
    for read in &reads { observed.push(read).unwrap(); }
    if !adaptive {
        // Independently rank the reads, use ordinary construction, then
        // compare each path in caller order (even duplicate observations).
        let mut order: Vec<_> = (0..reads.len()).collect();
        order.sort_by_key(|&i| (reads[i].len(), reads[i]));
        let seed = order.remove((reads.len() - 1) / 2);
        order.sort_by_key(|&i| {
            let d = bitfront_fuzz::unit::scalar(reads[seed], reads[i]);
            (std::cmp::Reverse(d), reads[i], i)
        });
        order.insert(0, seed);
        let explicit = Graph::from_reads(order.iter().map(|&i| reads[i]), &mut a);
        let actual = observed.build_diverse(&mut a);
        match explicit {
            Ok(manual) => {
                let mut graph = actual.unwrap();
                check::observe(&graph, &reads);
                assert_eq!(graph.edges(), manual.edges());
                assert_eq!(graph.columns(), manual.columns());
                for (j, i) in order.into_iter().enumerate() {
                    assert_eq!(graph.paths().nth(i), manual.paths().nth(j));
                }
                let _ = graph.estimate_template().unwrap();
                graph.add(&mut retry, b"-").unwrap();
                let mut after = reads.clone();
                after.push(b"-");
                check::observe(&graph, &after);
            }
            Err(e) => assert_eq!(actual.unwrap_err(), poa::ConsensusError::Construction(e)),
        }
    }
    if overflow {
        assert_eq!(observed.estimate(&mut a),
            Err(bitfront::poa::ConsensusError::Construction(Error::ScoreOverflow)));
        assert_eq!(batch.unwrap_err(), Error::ScoreOverflow);
    } else {
        let estimate = observed.estimate(&mut a).unwrap();
        assert_eq!(g.estimate_template().unwrap(), estimate);
        if model == (2, 5, 1) { assert_eq!(bitfront::estimate_template(&reads).unwrap(), estimate); }
        if adaptive {
            static POOL: std::sync::OnceLock<poa::TemplateEstimator> = std::sync::OnceLock::new();
            let pool = POOL.get_or_init(|| {
                poa::TemplateEstimator::with_threads(3.try_into().unwrap()).unwrap()
            });
            assert_eq!(pool.estimate_graph(&g).unwrap(), estimate);
            assert_eq!(pool.robust(&g), g.consensus_with(poa::ConsensusMethod::Robust));
        }
        if reads.iter().all(|&read| read == reads[0]) { assert_eq!(estimate, reads[0]); }
        assert_eq!(check::observe(&batch.unwrap(), &reads), table.state());
    }
});
