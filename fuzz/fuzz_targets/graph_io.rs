#![no_main]

use bitfront::graph::{Aligner, Dag, io::Target};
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

fn exercise(t: Target, query: &[u8]) {
    let bytes = save(&t);
    let loaded = Target::read_snapshot(bytes.as_slice()).unwrap();
    assert_eq!(bytes, save(&loaded));
    same(t.dag(), loaded.dag());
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
