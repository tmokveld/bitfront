#![no_main]

// Compile the CLI's private codecs, not its argument parser or file/pool setup.
#[path = "../../cli/src/line.rs"]
mod line;
#[path = "../../cli/src/pair/output.rs"]
mod output;
#[path = "../../cli/src/pair/tsv.rs"]
mod tsv;
#[path = "../../cli/tests/pairs/wire.rs"]
mod wire;

use bitfront::affine::{Gap, Mode};
use bitfront::batch::{Aligner, Scoring};
use libfuzzer_sys::fuzz_target;
use output::{Answer, Encoding, Output};
use serde_json::Value;
use std::io::BufReader;
use std::str::from_utf8;

// Split independently of the byte offsets retained by the CLI. Only IDs
// require UTF-8; a trailing empty field is still a field.
fn fields(row: &[u8]) -> Option<(&str, &[u8], &str, &[u8])> {
    let mut parts = row.split(|&b| b == b'\t');
    let a = parts.next()?;
    let b = parts.next()?;
    let Some(c) = parts.next() else {
        return Some(("", a, "", b));
    };
    let d = parts.next()?;
    if parts.next().is_some() {
        return None;
    }
    Some((from_utf8(a).ok()?, b, from_utf8(c).ok()?, d))
}

fn check_field(field: &[u8], original: &[u8], paf: bool) {
    let mut bytes = field.iter().copied();
    for &wanted in original {
        let b = bytes.next().unwrap();
        let escaped = if paf { b == b'%' } else { b == b'\\' };
        let decoded = if escaped {
            if !paf {
                assert_eq!(bytes.next(), Some(b'x'));
            }
            let hex = [bytes.next().unwrap(), bytes.next().unwrap()];
            assert!(hex.iter().all(u8::is_ascii_hexdigit));
            assert_eq!(
                hex,
                hex.map(|c| if paf {
                    c.to_ascii_uppercase()
                } else {
                    c.to_ascii_lowercase()
                })
            );
            u8::from_str_radix(from_utf8(&hex).unwrap(), 16).unwrap()
        } else {
            b
        };
        assert_eq!(decoded, wanted);
        let reserved = if paf {
            !(b'!'..=b'~').contains(&wanted) || matches!(wanted, b'%' | b'*')
        } else {
            matches!(wanted, 0..=31 | 127 | b'\\')
        };
        assert_eq!(escaped, reserved);
    }
    assert_eq!(bytes.next(), None);
}

fn record(bytes: &[u8]) -> &str {
    let row = from_utf8(bytes).unwrap().strip_suffix('\n').unwrap();
    assert!(!row.contains(['\r', '\n']));
    row
}

struct Pair<'a> {
    index: u64,
    qid: &'a str,
    tid: &'a str,
    q: &'a [u8],
    t: &'a [u8],
    include_sequences: bool,
}

impl Pair<'_> {
    fn encode(&self, format: Encoding, answer: &Answer, stats: bool) -> Vec<u8> {
        let output = Output {
            format,
            score_only: matches!(answer, Answer::Score(_)),
            stats,
            include_sequences: self.include_sequences && format != Encoding::Paf,
        };
        let mut out = Vec::new();
        output.header(&mut out, true).unwrap();
        let ids = (self.index, self.qid, self.tid);
        output.row(&mut out, Some(ids), (self.q, self.t), answer).unwrap();
        out
    }

    // Require exactly one object and one TSV record with the same typed
    // fields, then check those values against the supplied answer and bytes.
    fn structured(&self, answer: &Answer, stats: bool) -> Value {
        let bytes = self.encode(Encoding::Json, answer, stats);
        let row = record(&bytes);
        assert!(
            !row.chars()
                .any(|c| c.is_control() || matches!(c, '\u{2028}' | '\u{2029}'))
        );
        let json: Value = serde_json::from_str(row).unwrap();
        let object = json.as_object().unwrap();
        let bytes = self.encode(Encoding::Tsv, answer, stats);
        let (header, row) = bytes.split_at(bytes.iter().position(|&b| b == b'\n').unwrap() + 1);
        let header = record(header);
        let mut names = header.split('\t');
        for group in [
            Some(wire::SCORES),
            matches!(answer, Answer::Path(_)).then_some(wire::PATH),
            stats.then_some(wire::STATS),
            self.include_sequences.then_some("query\ttarget"),
        ]
        .into_iter()
        .flatten()
        {
            for name in group.split('\t') {
                assert_eq!(names.next(), Some(name));
            }
        }
        assert_eq!(names.next(), None);
        let mut hex_fields = 0;
        let mut fields = row.strip_suffix(b"\n").unwrap().split(|&b| b == b'\t');
        for name in header.split('\t') {
            let field = fields.next().unwrap();
            if matches!(name, "query" | "target") {
                let seq = if name == "query" { self.q } else { self.t };
                check_field(field, seq, false);
                if let Ok(text) = from_utf8(seq) {
                    assert_eq!(object[name], text);
                } else {
                    assert!(object[name].is_null());
                    let hex = json[format!("{name}_hex")].as_str().unwrap();
                    assert_eq!(hex.len(), seq.len() * 2);
                    assert!(!hex.bytes().any(|b| b.is_ascii_uppercase()));
                    for (pair, &byte) in hex.as_bytes().chunks_exact(2).zip(seq) {
                        assert_eq!(u8::from_str_radix(from_utf8(pair).unwrap(), 16).unwrap(), byte);
                    }
                    hex_fields += 1;
                }
                continue;
            }
            let field = from_utf8(field).unwrap();
            match &object[name] {
                Value::Null => assert_eq!(field, "."),
                Value::String(s) if matches!(name, "query_id" | "target_id") => {
                    check_field(field.as_bytes(), s.as_bytes(), false)
                }
                Value::String(s) => assert_eq!(field, s),
                Value::Number(n) if n.is_u64() => {
                    assert_eq!(field.parse::<u64>().unwrap(), n.as_u64().unwrap())
                }
                Value::Number(n) => assert_eq!(field.parse::<f64>().unwrap(), n.as_f64().unwrap()),
                other => panic!("invalid {name}: {other}"),
            }
        }
        assert_eq!(fields.next(), None);
        assert_eq!(object.len(), header.split('\t').count() + hex_fields);
        assert_eq!(json["pair_index"], self.index);
        assert_eq!(json["query_id"], self.qid);
        assert_eq!(json["target_id"], self.tid);
        assert_eq!(json["query_length"], self.q.len());
        assert_eq!(json["target_length"], self.t.len());
        json
    }

    fn check(&self, answer: Answer, stats: bool) {
        let json = self.structured(&answer, stats);
        let score = match &answer {
            Answer::Score(score) => *score,
            Answer::Path(hit) => hit.as_ref().map(|a| a.score),
        };
        assert_eq!(json["status"], if score.is_some() { "ok" } else { "miss" });
        assert_eq!(json["score"], serde_json::json!(score));
        let Answer::Path(hit) = &answer else { return };
        let paf = self.encode(Encoding::Paf, &answer, false);
        let Some(hit) = hit else {
            assert!(paf.is_empty());
            for name in wire::PATH.split('\t').chain(wire::STATS.split('\t')) {
                assert!(json[name].is_null());
            }
            return;
        };
        assert_eq!(json["query_start"], hit.query.start);
        assert_eq!(json["query_end"], hit.query.end);
        assert_eq!(json["target_start"], hit.target.start);
        assert_eq!(json["target_end"], hit.target.end);
        let cigar = json["cigar"].as_str().unwrap();
        let q = &self.q[hit.query.clone()];
        let t = &self.t[hit.target.clone()];
        let counts = wire::replay(cigar, q, t);
        if stats {
            let mut names = wire::STATS.split('\t');
            for count in counts {
                assert_eq!(json[names.next().unwrap()], count);
            }
            for (num, den) in [
                (counts[0], counts[5]),
                (q.len(), self.q.len()),
                (t.len(), self.t.len()),
            ] {
                let value = &json[names.next().unwrap()];
                if den == 0 {
                    assert!(value.is_null());
                } else {
                    assert_eq!(value.as_f64(), Some(num as f64 / den as f64));
                }
            }
        }
        if counts[0] + counts[1] == 0 {
            assert!(paf.is_empty()); // empty, all-gap or opposing-gap path
            return;
        }
        let f: Vec<_> = record(&paf).split('\t').collect();
        assert_eq!(f.len(), 15);
        check_field(f[0].as_bytes(), self.qid.as_bytes(), true);
        check_field(f[5].as_bytes(), self.tid.as_bytes(), true);
        assert_eq!((f[4], f[11]), ("+", "255"));
        let n = |i: usize| f[i].parse::<usize>().unwrap();
        assert_eq!(
            (n(1), n(2), n(3)),
            (self.q.len(), hit.query.start, hit.query.end)
        );
        assert_eq!(
            (n(6), n(7), n(8)),
            (self.t.len(), hit.target.start, hit.target.end)
        );
        assert_eq!((n(9), n(10)), (counts[0], counts[5]));
        assert_eq!(f[12].strip_prefix("cg:Z:"), Some(cigar));
        assert_eq!(f[13], format!("NM:i:{}", counts[4]));
        assert_eq!(f[14], format!("pi:Z:{}", self.index));
    }
}

fn stream(data: &[u8], flags: u8, width: usize, aligner: &mut Aligner) {
    let mut reader = BufReader::with_capacity(width, data);
    let (mut line, mut qid, mut tid) = (Vec::new(), String::new(), String::new());
    for (index, raw) in data.split_inclusive(|&b| b == b'\n').enumerate() {
        let index = index as u64;
        assert!(line::read(&mut reader, &mut line).unwrap());
        let row = line::content(&line);
        let expected = match raw {
            [rest @ .., b'\r', b'\n'] | [rest @ .., b'\n'] => rest,
            _ => raw,
        };
        assert_eq!(row, expected);
        let parsed = tsv::Columns::parse(row, index, &mut qid, &mut tid);
        let Some((a, query, b, target)) = fields(expected) else {
            assert!(parsed.is_err());
            continue; // also exercise later records after a malformed one
        };
        let (q, t) = parsed.unwrap().sequences(row);
        assert_eq!((q, t), (query, target));
        for (actual, name, prefix) in [(&qid, a, "query"), (&tid, b, "target")] {
            if name.is_empty() {
                assert_eq!(actual, &format!("{prefix}{index}"));
            } else {
                assert_eq!(actual, name);
            }
        }
        let pair = Pair {
            index,
            qid: &qid,
            tid: &tid,
            q,
            t,
            include_sequences: flags & 32 != 0,
        };
        if flags & 128 != 0 {
            pair.check(Answer::Score(aligner.score(q, t).unwrap()), false);
        } else {
            pair.check(Answer::Path(aligner.align(q, t).unwrap()), flags & 64 != 0);
        }
    }
    assert!(!line::read(&mut reader, &mut line).unwrap());
}

fuzz_target!(|data: &[u8]| {
    // Bound every record and the number of records, including artifact replays.
    let data = &data[..data.len().min(160)];
    let flags = data.first().copied().unwrap_or(0);
    let width = 1 + usize::from(data.last().copied().unwrap_or(0) % 16);
    let cutoff = (flags & 4 != 0).then_some(usize::from((flags >> 3) & 3));
    let scoring = match flags & 3 {
        0 => Scoring::Levenshtein {
            mode: Mode::Global,
            max_distance: cutoff,
        },
        1 => Scoring::Affine {
            mode: Mode::Global,
            mismatch: 5,
            gap: Gap { open: 0, extend: 2 },
            second_gap: None,
            max_score: cutoff,
        },
        2 => Scoring::Levenshtein {
            mode: Mode::Infix,
            max_distance: cutoff,
        },
        _ => Scoring::Local {
            min_score: cutoff.unwrap_or(0),
        },
    };
    let mut aligner = Aligner::new(scoring).unwrap();
    stream(data, flags, width, &mut aligner);

    // Reach serializers even when the raw stream has no valid rows. Preserve
    // arbitrary binary sequence bytes, but construct UTF-8 IDs without delimiters.
    let (q, t) = bitfront_fuzz::pair(data, data.get(1).copied().unwrap_or(0), 32, 32);
    let mut valid = Vec::new();
    for seq in [q, t] {
        if !valid.is_empty() {
            valid.push(b'\t');
        }
        let allowed = |b: &u8| !matches!(*b, b'\t' | b'\n');
        valid.extend(String::from_utf8_lossy(seq).bytes().filter(allowed));
        valid.push(b'\t');
        valid.extend(seq.iter().copied().filter(allowed));
    }
    valid.extend_from_slice(if flags & 32 == 0 {
        b"\r\n\t"
    } else {
        b"\n\t\r\n"
    });
    stream(&valid, flags, width, &mut aligner);
});
