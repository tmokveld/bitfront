//! Untimed checks on the actual CLI writers. These fixtures use simple
//! query names and global alignments, so any segment on the walk is whole.
use super::*;
use serde_json::{Value, json};
use std::collections::BTreeMap;

fn cigar(hit: &Placement) -> String {
    let mut text = String::new();
    for (code, n) in plain(hit).runs {
        text.push_str(&n.to_string());
        text.push(char::from(code));
    }
    text
}

fn gaf(names: &BTreeMap<usize, &str>, record: &Record, hit: &Placement) -> String {
    let h = &hit.alignment;
    let mut columns = 0;
    let mut matches = 0;
    let mut paired = 0;
    for run in &h.runs {
        columns += run.len;
        if run.op == Op::Match {
            matches += run.len;
        }
        if matches!(run.op, Op::Match | Op::Mismatch) {
            paired += run.len;
        }
    }
    if paired == 0 {
        return String::new();
    }
    let mut path = String::new();
    for id in &h.walk {
        if names.is_empty() {
            path.push_str(&format!(">v{id}"));
        } else if let Some(name) = names.get(id) {
            path.push('>');
            path.push_str(name);
        }
    }
    let (q, n) = (record.data.len(), h.walk.len());
    format!(
        "{}\t{q}\t0\t{q}\t+\t{path}\t{n}\t0\t{n}\t{matches}\t{columns}\t255\tcg:Z:{}\tNM:i:{}\n",
        record.id,
        cigar(hit),
        columns - matches
    )
}

pub fn check(target: &Target, records: &[Record], answers: &[Answer], format: Output) {
    let names = target
        .segments()
        .map(|(name, ids)| (ids.start, name))
        .collect();
    let mut row = Vec::new();
    for (i, (record, answer)) in records.iter().zip(answers).enumerate() {
        row.clear();
        format
            .row(
                &mut row,
                batch::Mode::Global,
                target,
                i as u64,
                record,
                answer,
            )
            .unwrap();
        let (score, hit) = match answer {
            #[cfg(graph_strand_output)]
            Answer::StrandScore(_) | Answer::StrandPath(_) => unreachable!("unstranded fixture"),
            Answer::Score(score) => (*score, None),
            Answer::Path(hit) => (hit.as_ref().map(|p| p.alignment.score), hit.as_ref()),
        };
        if format == Output::Gaf {
            let expected = hit.map(|p| gaf(&names, record, p)).unwrap_or_default();
            assert_eq!(str::from_utf8(&row).unwrap(), expected, "GAF row {i}");
            continue;
        }
        let mut fields = vec![
            ("query_index", json!(i)),
            ("query_id", json!(record.id)),
            ("query_length", json!(record.data.len())),
            ("objective", json!("global")),
            ("status", json!(if score.is_some() { "ok" } else { "miss" })),
            ("score", json!(score)),
        ];
        if matches!(answer, Answer::Path(_)) {
            fields.extend([
                ("query_start", json!(hit.map(|p| p.alignment.query.start))),
                ("query_end", json!(hit.map(|p| p.alignment.query.end))),
                ("start_cut", json!(hit.map(|p| p.start))),
                ("end_cut", json!(hit.map(|p| p.end))),
                ("walk", json!(hit.map(|p| &p.alignment.walk))),
                ("cigar", json!(hit.map(cigar))),
            ]);
        }
        if format == Output::Jsonl {
            let got: Value = serde_json::from_slice(&row).unwrap();
            assert_eq!(got.as_object().unwrap().len(), fields.len());
            for (key, v) in fields {
                assert_eq!(got.get(key), Some(&v), "JSON row {i}, {key}");
            }
        } else {
            let data = str::from_utf8(&row).unwrap().strip_suffix('\n').unwrap();
            let mut values = data.split('\t');
            for (key, v) in fields {
                let expected = match v {
                    Value::Null => ".".to_owned(),
                    Value::String(s) => s,
                    _ => v.to_string(),
                };
                assert_eq!(values.next(), Some(expected.as_str()), "TSV row {i}, {key}");
            }
            assert_eq!(values.next(), None);
        }
    }
}
