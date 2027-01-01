#![no_main]

use bitfront::graph::{
    Aligner, Dag, LocalAligner, Strand, StrandPolicy,
    batch::{self, Mode, Scoring},
    io::Target,
};
use libfuzzer_sys::fuzz_target;
use std::io::BufReader;

fn save(t: &Target) -> Vec<u8> {
    let mut bytes = Vec::new();
    t.write_snapshot(&mut bytes).unwrap();
    bytes
}

fn same(a: &Dag, b: &Dag) {
    let edges = |d: &Dag| {
        let mut v = d.edges().collect::<Vec<_>>();
        v.sort_unstable();
        v
    };
    let nodes = |d: &Dag| {
        let mut v = d.nodes().collect::<Vec<_>>();
        v.sort_unstable();
        v
    };
    assert_eq!(nodes(a), nodes(b));
    assert_eq!(edges(a), edges(b));
}

// Give every successful decode a legal original query. Use the ordinary
// local solver twice, then demand the same winning walk on the snapshot.
// Reverse-only also exercises empty and clipped reverse intervals on ties.
fn strands(t: &Target, loaded: &Target, raw: &[u8]) {
    let alphabet = b"ACGTNRYacgtnry";
    let other = b"TGCANYRtgcanyr";
    let index = |b: &u8| usize::from(*b) % alphabet.len();
    let q: Vec<_> = raw.iter().map(|b| alphabet[index(b)]).collect();
    let rc: Vec<_> = raw.iter().rev().map(|b| other[index(b)]).collect();
    let mut scalar = LocalAligner::new(3, 2, 5, 1).unwrap();
    let f = scalar.align(&q, t.dag()).unwrap();
    let r = scalar.align(&rc, t.dag()).unwrap();
    let mut a = batch::Aligner::new(Scoring {
        mode: Mode::Local { reward: 3 },
        ..Scoring::default()
    }).unwrap();
    for policy in [StrandPolicy::Both, StrandPolicy::Reverse] {
        let mut worker = a.strands(policy);
        let score = worker.score(&q, t.dag()).unwrap().unwrap();
        let mut hit = worker.align(&q, loaded.dag()).unwrap().unwrap();
        let minus = policy == StrandPolicy::Reverse || r.alignment.score > f.alignment.score;
        let (want, strand) = if minus { (&r, Strand::Reverse) } else { (&f, Strand::Forward) };
        let span = &want.alignment.query;
        let original = if minus { q.len() - span.end..q.len() - span.start } else { span.clone() };
        assert_eq!((score.strand, score.score), (strand, want.alignment.score));
        assert_eq!((&hit.oriented, hit.strand, &hit.query), (want, strand, &original));
        t.replay_stranded(&q, &hit).unwrap();
        let mut out = vec![];
        let mut ordinary = vec![];
        let expected = t.write_gaf(&mut ordinary, "q", if minus { &rc } else { &q }, Some(want));
        let actual = loaded.write_stranded_gaf(&mut out, "q", &q, Some(&hit));
        assert_eq!(actual.ok(), expected.ok());
        if minus && !ordinary.is_empty() {
            let suffix = ordinary.splitn(6, |b| *b == b'\t').nth(5).unwrap();
            let mut row = format!("q\t{}\t{}\t{}\t-\t", q.len(), original.start, original.end).into_bytes();
            row.extend(suffix);
            assert_eq!(out, row);
        } else {
            assert_eq!(out, ordinary);
        }
        out.clear();
        hit.query.end = usize::MAX;
        assert!(loaded.write_stranded_gaf(&mut out, "q", &q, Some(&hit)).is_err());
        assert!(out.is_empty());
    }
}

fn exercise(t: Target, query: &[u8]) {
    let bytes = save(&t);
    let loaded = Target::read_snapshot(bytes.as_slice()).unwrap();
    assert_eq!(bytes, save(&loaded));
    same(t.dag(), loaded.dag());
    strands(&t, &loaded, query);
    for (id, _) in t.dag().nodes() {
        assert_eq!(t.coordinate(id), loaded.coordinate(id));
        if let Some((name, offset)) = t.coordinate(id) {
            assert_eq!(t.id_at(name, offset), Some(id));
        }
    }
    let mut text = vec![];
    if t.write_gfa(&mut text).is_ok() {
        let g = Target::read_gfa(text.as_slice()).unwrap();
        same(t.dag(), g.dag());
        let mut again = vec![];
        g.write_gfa(&mut again).unwrap();
        assert_eq!(text, again);
    } else {
        assert!(text.is_empty());
    }
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let hit = a.align_infix(query, t.dag()).unwrap();
    assert_eq!(a.align_infix(query, loaded.dag()).unwrap(), hit);
    let mut gaf = vec![];
    if t.write_gaf(&mut gaf, "q", query, Some(&hit)).is_err() {
        assert!(gaf.is_empty());
    }
}

fuzz_target!(|data: &[u8]| {
    let data = &data[..data.len().min(8192)];
    let q = &data[..data.len().min(12)];
    if let Ok(t) = Target::read(BufReader::with_capacity(1 + data.len() % 19, data)) {
        exercise(t, q);
    }
    // Give truncations and small mutations a way past magic/version checks
    // and into edge, coordinate, path and length validation.
    let original = b"P\tp\tleft+,c+,right+\t*\nS\tc\tC\nS\tleft\tGGA\nS\tright\tTAA\nL\tleft\t+\tc\t+\t0M\nL\tc\t+\tright\t+\t0M\n";
    let mut bytes = if data.first().is_some_and(|b| b & 1 != 0) {
        original.to_vec()
    } else {
        save(&Target::read_gfa(&original[..]).unwrap())
    };
    for edit in data.chunks_exact(3).take(12) {
        let i = u16::from_le_bytes([edit[0], edit[1]]) as usize % bytes.len();
        bytes[i] ^= edit[2];
    }
    if data.len() % 3 == 1 {
        bytes.truncate(data[0] as usize);
    }
    if let Ok(t) = Target::read(bytes.as_slice()) {
        exercise(t, q);
    }
});
