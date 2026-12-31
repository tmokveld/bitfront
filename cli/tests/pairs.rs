use super::{cli, invoke};
use flate2::{Compression, write::GzEncoder};
use std::fs;
use std::io::{BufRead, BufReader, Write};
use std::process::{Command, Stdio};

mod startup;
mod wire;
use wire::{PATH, SCORES, STATS, replay};

pub(super) fn gzip(data: &[u8]) -> Vec<u8> {
    let mut encoder = GzEncoder::new(Vec::new(), Compression::fast());
    encoder.write_all(data).unwrap();
    encoder.finish().unwrap()
}

fn path(test: &str) -> String {
    std::env::temp_dir()
        .join(format!("bitfront-pairs-{test}-{}", std::process::id()))
        .into_os_string()
        .into_string()
        .unwrap()
}

#[test]
fn slots_distinguish_misses_empty_paths_and_binary_sequences() {
    let data = b"q\"\\\x00\x7f\t\xff\x00\t\xc3\xa9\t\xff\x00\r\n.\tA\t\tB\n\t";
    let args = ["--pairs-tsv", "-", "-k", "0", "-j", "2"];
    let scores = cli(&[&["distance"][..], &args].concat(), data, 0);
    assert_eq!(
        scores,
        format!("{SCORES}\n0\tq\"\\x5c\\x00\\x7f\té\t2\t2\tok\t0\n1\t.\ttarget1\t1\t1\tmiss\t.\n2\tquery2\ttarget2\t0\t0\tok\t0\n").as_bytes()
    );
    assert_eq!(
        cli(&[&["align", "--score-only"][..], &args].concat(), data, 0),
        scores
    );
    let json = cli(
        &[&["align", "--output-format", "jsonl"][..], &args].concat(),
        data,
        0,
    );
    assert_eq!(
        std::str::from_utf8(&json).unwrap(),
        r#"{"pair_index":0,"query_id":"q\"\\\u0000\u007f","target_id":"é","query_length":2,"target_length":2,"status":"ok","score":0,"query_start":0,"query_end":2,"target_start":0,"target_end":2,"cigar":"2="}
{"pair_index":1,"query_id":".","target_id":"target1","query_length":1,"target_length":1,"status":"miss","score":null,"query_start":null,"query_end":null,"target_start":null,"target_end":null,"cigar":null}
{"pair_index":2,"query_id":"query2","target_id":"target2","query_length":0,"target_length":0,"status":"ok","score":0,"query_start":0,"query_end":0,"target_start":0,"target_end":0,"cigar":""}
"#
    );
    assert_eq!(
        cli(&["distance", "--pairs-tsv", "-"], b"", 0),
        format!("{SCORES}\n").as_bytes()
    );
    assert!(cli(&["align", "--pairs-tsv", "-", "--output-format", "jsonl"], b"", 0).is_empty());
}

#[test]
fn included_sequences_round_trip_binary_utf8_and_empty_fields() {
    let args = ["--pairs-tsv", "-", "--include-sequences", "-k", "0"];
    let input = b"q\t\xff\x00\tt\t\xff\x00\n\xc3\xa9\"\\\t\xfe\n\t\n";
    let tsv = cli(&[&["distance"][..], &args].concat(), input, 0);
    let mut expected = format!("{SCORES}\tquery\ttarget\n").into_bytes();
    expected.extend_from_slice(
        b"0\tq\tt\t2\t2\tok\t0\t\xff\\x00\t\xff\\x00\n\
          1\tquery1\ttarget1\t4\t1\tmiss\t.\t\xc3\xa9\"\\x5c\t\xfe\n\
          2\tquery2\ttarget2\t0\t0\tok\t0\t\t\n",
    );
    assert_eq!(tsv, expected);
    let json = cli(
        &[&["align", "--score-only", "--output-format", "jsonl"][..], &args].concat(),
        input,
        0,
    );
    let rows: Vec<serde_json::Value> = str::from_utf8(&json)
        .unwrap()
        .lines()
        .map(|row| serde_json::from_str(row).unwrap())
        .collect();
    assert_eq!(rows[0].get("query"), Some(&serde_json::Value::Null));
    assert_eq!(rows[0]["query_hex"], "ff00");
    assert_eq!(rows[0]["target_hex"], "ff00");
    assert_eq!(rows[1]["query"], "é\"\\");
    assert!(rows[1].get("query_hex").is_none());
    assert_eq!(rows[1]["status"], "miss");
    assert_eq!(rows[1].get("target"), Some(&serde_json::Value::Null));
    assert_eq!(rows[1]["target_hex"], "fe");
    assert_eq!(rows[2]["query"], "");
    assert_eq!(rows[2]["target"], "");
    assert!(rows.iter().all(|row| row.get("cigar").is_none()));
}

#[test]
fn included_sequences_keep_clipped_flanks_and_misses_across_chunks() {
    let file = path("include");
    fs::write(&file, b"@q\nAa\n+\n!!\n@q\nT\n+\n!\n").unwrap();
    let out = cli(
        &[
            "align", "--reference", "-", &file, "--include-sequences", "--mode", "infix",
            "--stats", "--batch-size", "1", "-k", "0", "--output-format", "jsonl",
        ],
        b">ref\nxA\nay\n",
        0,
    );
    fs::remove_file(file).unwrap();
    let mut rows = str::from_utf8(&out).unwrap().lines();
    let hit: serde_json::Value = serde_json::from_str(rows.next().unwrap()).unwrap();
    let miss: serde_json::Value = serde_json::from_str(rows.next().unwrap()).unwrap();
    assert_eq!(hit["target_start"], 1);
    assert_eq!(hit["target_end"], 3);
    assert_eq!(hit["matches"], 2);
    assert_eq!(hit["query"], "Aa");
    assert_eq!(hit["target"], "xAay");
    assert_eq!(miss["status"], "miss");
    assert_eq!(miss["query"], "T");
    assert_eq!(miss["target"], "xAay");
    assert!(rows.next().is_none());
}

#[test]
fn optional_statistics_distinguish_undefined_from_zero() {
    let args = ["align", "--stats", "--mode", "local"];
    let tsv = cli(
        &[&args[..], &["--output-format", "tsv", "A", "B"]].concat(),
        b"",
        0,
    );
    let empty = "0\t0\t0\t0\t0\t\t0\t0\t0\t0\t0\t0\t0\t0\t0\t.";
    assert_eq!(
        tsv,
        format!("score\t{PATH}\t{STATS}\n{empty}\t0\t0\n").as_bytes()
    );
    let json = cli(
        &[&args[..], &["--output-format", "json", "", "B"]].concat(),
        b"",
        0,
    );
    assert!(json.ends_with(
        br#""identity":null,"query_coverage":null,"target_coverage":0}
"#
    ));
    let tsv = cli(
        &["align", "--stats", "--pairs-tsv", "-", "-k", "0"],
        b"\t\nX\tY\n",
        0,
    );
    assert_eq!(
        tsv,
        format!("{SCORES}\t{PATH}\t{STATS}\n0\tquery0\ttarget0\t0\t0\tok\t{empty}\t.\t.\n1\tquery1\ttarget1\t1\t1\tmiss{}\n", "\t.".repeat(18)).as_bytes()
    );
    let json = cli(
        &[
            "align",
            "--stats",
            "--pairs-tsv",
            "-",
            "--output-format",
            "jsonl",
            "-k",
            "0",
        ],
        b"X\tY\n",
        0,
    );
    assert!(json.ends_with(br#""matches":null,"mismatches":null,"insertions":null,"deletions":null,"edits":null,"aligned_columns":null,"gap_opens":null,"insertion_runs":null,"deletion_runs":null,"identity":null,"query_coverage":null,"target_coverage":null}
"#));
}

#[test]
fn wrapped_paired_records_and_shared_reference_preserve_literal_bytes() {
    let file = path("streams");
    let mut targets = gzip(b"@t desc\r\naA\r\nN\r\n+t\r\n@@\r\n+\r\n");
    targets.extend(gzip(b"@t\n\n+\n\n@last\nCA\n+\n!!"));
    fs::write(&file, targets).unwrap();
    let queries = b">dup first\r\naa\r\nN\r\n>dup\r\n>third\r\nTG";
    assert_eq!(
        cli(&["distance", "--pairs", "-", &file, "--batch-size", "1"], queries, 0),
        format!("{SCORES}\n0\tdup\tt\t3\t3\tok\t1\n1\tdup\tt\t0\t0\tok\t0\n2\tthird\tlast\t2\t2\tok\t2\n").as_bytes()
    );
    let args = [
        "distance",
        "--reference",
        "-",
        &file,
        &file,
        "--mode",
        "infix",
        "-k",
        "0",
    ];
    assert_eq!(
        cli(&args, b">ref\nxxaA\nNzz\n", 0),
        format!("{SCORES}\n0\tt\tref\t3\t7\tok\t0\n1\tt\tref\t0\t7\tok\t0\n2\tlast\tref\t2\t7\tmiss\t.\n3\tt\tref\t3\t7\tok\t0\n4\tt\tref\t0\t7\tok\t0\n5\tlast\tref\t2\t7\tmiss\t.\n").as_bytes()
    );
    fs::write(&file, b">raw\r\n\n").unwrap();
    let text = ["distance", "--pairs", &file, "-", "--input-format", "text"];
    assert_eq!(
        cli(&text, b"@raw\n\n", 0),
        format!("{SCORES}\n0\t1\t1\t4\t4\tok\t1\n1\t2\t2\t0\t0\tok\t0\n").as_bytes()
    );
    assert_eq!(
        cli(&[&text[..], &["--include-sequences"]].concat(), b"@raw\n\n", 0),
        format!("{SCORES}\tquery\ttarget\n0\t1\t1\t4\t4\tok\t1\t>raw\t@raw\n1\t2\t2\t0\t0\tok\t0\t\t\n").as_bytes()
    );
    fs::write(&file, gzip(b">A\t>A")).unwrap();
    let args = ["distance", "--pairs-tsv", &file, "-", "--output-format", "jsonl"];
    let out = cli(&args, &gzip(b"@\t@\r\n"), 0);
    assert_eq!(
        std::str::from_utf8(&out).unwrap(),
        r#"{"pair_index":0,"query_id":"query0","target_id":"target0","query_length":2,"target_length":2,"status":"ok","score":0}
{"pair_index":1,"query_id":"query1","target_id":"target1","query_length":1,"target_length":1,"status":"ok","score":0}
"#
    );
    fs::remove_file(file).unwrap();
}

#[test]
fn literal_reference_keeps_stdin_for_queries_and_preserves_target_bytes() {
    let args = [
        "--reference-string", ">é!", "--include-sequences", "--output-format", "jsonl",
        "--mode", "infix", "--batch-size", "1", "-k", "0", "-",
    ];
    for command in ["distance", "align"] {
        let output = cli(&[&[command][..], &args].concat(), ">q\né\n>q\nE\n".as_bytes(), 0);
        let rows: Vec<serde_json::Value> = str::from_utf8(&output)
            .unwrap()
            .lines()
            .map(|line| serde_json::from_str(line).unwrap())
            .collect();
        assert_eq!(rows.len(), 2);
        for (i, row) in rows.iter().enumerate() {
            assert_eq!(row["pair_index"], i);
            assert_eq!(row["query_id"], "q");
            assert_eq!(row["target_id"], "1");
            assert_eq!(row["target"], ">é!");
            assert_eq!(row["target_length"], 4);
        }
        assert_eq!(rows[0]["query"], "é");
        assert_eq!(rows[0]["score"], 0);
        assert_eq!(rows[1]["query"], "E");
        assert_eq!(rows[1]["status"], "miss");
        assert!(rows[1]["score"].is_null());
        if command == "align" {
            assert_eq!(rows[0]["target_start"], 1);
            assert_eq!(rows[0]["target_end"], 3);
            assert_eq!(rows[0]["cigar"], "2=");
        } else {
            assert!(rows[0].get("cigar").is_none());
        }
    }
}

#[test]
fn empty_and_dash_references_are_literals_not_files() {
    for (target, len, scores) in [("", 0, [0, 1]), ("-", 1, [1, 0])] {
        let args = ["distance", "--reference-string", target, "-"];
        assert_eq!(
            cli(&args, b"\n-\n", 0),
            format!("{SCORES}\n0\t1\t1\t0\t{len}\tok\t{}\n1\t2\t1\t1\t{len}\tok\t{}\n", scores[0], scores[1]).as_bytes()
        );
    }
}

#[test]
fn invalid_combinations_are_not_silently_ignored() {
    for args in [
        &["align", "--pairs", "-"][..],
        &["align", "--pairs", "-", "-"],
        &["distance", "--pairs-tsv", "-", "-"],
        &["distance", "--reference", "-", "-"],
        &["distance", "--reference", "-"],
        &["distance", "--reference-string", "color"],
        &["distance", "--reference-string", "color", "-", "-"],
        &["align", "--reference-string", "color", "--pairs", "a", "b"],
        &["align", "--reference-string", "color", "--reference", "file", "-"],
        &["distance", "--reference-string", "color", "--pairs-tsv", "-"],
        &["align", "--pairs-tsv", "-", "--input-format", "text"],
        &["align", "--pairs-tsv", "-", "--reference", "file"],
        &["align", "--pairs-tsv", "-", "--batch-size", "0"],
        &["distance", "--pairs-tsv", "-", "--batch-bytes", "0"],
        &["distance", "--pairs-tsv", "-", "--output-format", "paf"],
        &[
            "align",
            "--pairs-tsv",
            "-",
            "--score-only",
            "--output-format",
            "paf",
        ],
        &["align", "--pairs-tsv", "-", "--stats", "--output-format", "paf"],
        &["align", "--pairs-tsv", "-", "--stats", "--score-only"],
        &["align", "--pairs-tsv", "-", "--output-format", "json"],
        &["align", "--pairs-tsv", "-", "--affine", "2,1,0"],
        &["align", "--pairs-tsv", "-", "--mode", "local", "-k", "1"],
        &["align", "--pairs-tsv", "-", "--min-score", "1"],
        &[
            "align",
            "--pairs-tsv",
            "-",
            "--mode",
            "local",
            "--match",
            "0",
        ],
        &["align", "A", "B", "C"],
        &["align", "A", "B", "--batch-size", "2"],
        &["align", "A", "B", "--include-sequences"],
        &["distance", "A", "B", "--include-sequences"],
        &["align", "--pairs-tsv", "-", "--include-sequences", "--output-format", "paf"],
        &["align", "A", "B", "--output-format", "jsonl"],
        &["distance", "A", "B", "--output-format", "tsv"],
        &["align", "A", "B", "--score-only", "--output-format", "tsv"],
        &["align", "A", "B", "--stats"],
    ] {
        let out = invoke(args, b"", 2);
        assert!(out.stdout.is_empty() && !out.stderr.is_empty(), "{args:?}");
    }
}

#[test]
fn invalid_scoring_is_reported_before_malformed_batch_input() {
    // Exceed the pipe buffer so rejection interrupts the parent's write.
    let input = b"invalid\n".repeat(32 * 1024);
    let out = invoke(&["align", "--pairs-tsv", "-", "--affine", "2,1,0"], &input, 2);
    assert!(out.stdout.is_empty());
    assert!(String::from_utf8_lossy(&out.stderr).contains("gap-extension"));
}

#[test]
fn indexed_errors_keep_only_the_valid_prefix_even_within_one_chunk() {
    let file = path("errors");
    let prefix = format!("{SCORES}\n0\tquery0\ttarget0\t2\t2\tok\t0\n");
    let args = ["distance", "--pairs-tsv", "-", "-j", "2"];
    let mut truncated = gzip(b"AC\tAC\n");
    truncated.pop();
    for input in [
        b"AC\tAC\nwrong\nA\tA\n".as_slice(),
        b"AC\tAC\nA\tB\tC\n",
        b"AC\tAC\n\xff\tA\tB\tC\n",
        &truncated,
    ] {
        let out = invoke(&args, input, 2);
        assert_eq!(out.stdout, prefix.as_bytes());
        assert!(out.stderr.starts_with(b"bitfront: pair 1: -:"));
    }
    let scoring = ["--affine", "4,1,3", "--free-ends", "2,0,0,0"];
    let out = invoke(
        &[&args[..], &scoring].concat(),
        b"AC\tAC\nA\tA\nAC\tAC\nbad\n",
        2,
    );
    assert_eq!(out.stdout, prefix.as_bytes());
    assert!(out.stderr.starts_with(b"bitfront: pair 1:"));
    fs::write(&file, b"AC\tAC\n").unwrap();
    let out = invoke(
        &["distance", "--pairs-tsv", &file, &path("missing")],
        b"",
        2,
    );
    assert_eq!(out.stdout, prefix.as_bytes());
    assert!(out.stderr.starts_with(b"bitfront: pair 1:"));
    fs::write(&file, b">x\nAC\n").unwrap();
    for extra in [
        b"@x\nAC\n+\n!!\n@x\nA\n+\n!".as_slice(),
        b"@x\nAC\n+\n!!\n@x\nA\n+\n",
        b">x\nAC\n>\n",
    ] {
        for (a, b) in [("-", &file[..]), (&file[..], "-")] {
            let out = invoke(&["distance", "--pairs", a, b], extra, 2);
            assert_eq!(
                out.stdout,
                format!("{SCORES}\n0\tx\tx\t2\t2\tok\t0\n").as_bytes()
            );
            assert!(out.stderr.starts_with(b"bitfront: pair 1:"));
        }
    }
    for reference in [b"".as_slice(), b"A\nB\n", b"@x\nAC\n+\n!"] {
        let out = invoke(&["align", "--reference", "-", &file], reference, 2);
        assert!(out.stdout.is_empty() && !out.stderr.is_empty());
    }
    fs::remove_file(file).unwrap();
}

#[test]
fn tied_repeats_and_opposing_gaps_report_the_selected_path() {
    // In A vs B, either ordering of two opposing gaps beats a substitution.
    // In the repeat, any one target A can be deleted.
    let pairs = [("A", "B", 2), ("AAAA", "AAAAA", 1), ("AC", "CA", 2)];
    let input = b"A\tB\nAAAA\tAAAAA\nAC\tCA\n";
    for (workers, size) in [("1", "1"), ("2", "8")] {
        let args = [
            "align",
            "--pairs-tsv",
            "-",
            "--stats",
            "--affine",
            "3,0,1",
            "-j",
            workers,
            "--batch-size",
            size,
        ];
        let out = cli(&args, input, 0);
        let mut rows = std::str::from_utf8(&out).unwrap().lines().skip(1);
        for (q, t, score) in pairs {
            let fields: Vec<_> = rows.next().unwrap().split('\t').collect();
            let counts = replay(fields[11], q.as_bytes(), t.as_bytes());
            assert_eq!(counts[1], 0);
            assert_eq!(counts[2] + counts[3], score);
            assert_eq!(fields[6], score.to_string());
            for (i, count) in counts.iter().enumerate() {
                assert_eq!(fields[12 + i], count.to_string());
            }
        }
        assert!(rows.next().is_none());
    }
}

#[test]
fn one_empty_reference_is_valid_but_an_empty_query_file_has_no_pairs() {
    let file = path("empty-reference");
    fs::write(&file, b">blank\n").unwrap();
    let args = ["align", "--reference", &file, "-"];
    assert_eq!(
        cli(&args, b"A\n", 0),
        format!("{SCORES}\t{PATH}\n0\t1\tblank\t1\t0\tok\t1\t0\t1\t0\t0\t1I\n").as_bytes()
    );
    assert_eq!(cli(&args, b"", 0), format!("{SCORES}\t{PATH}\n").as_bytes());
    fs::remove_file(file).unwrap();
}

#[test]
fn path_and_score_agree_at_inclusive_bounds_for_each_model_and_mode() {
    for (penalties, gap, cost) in [
        (&[][..], "!", 1),
        (&["--affine", "4,1,3"], "!", 4),
        (&["--two-piece", "4,1,3,4,1"], "!!!", 7),
    ] {
        for mode in ["global", "prefix", "suffix", "infix", "local", "free"] {
            if mode == "free" && penalties.is_empty() {
                continue;
            }
            let mut flags = vec!["--pairs-tsv", "-", "-j", "2"];
            flags.extend_from_slice(penalties);
            let local = mode == "local";
            flags.extend(if mode == "free" {
                ["--free-ends", "2,0,0,2"]
            } else {
                ["--mode", mode]
            });
            let score = if local && penalties.is_empty() {
                14 // Eight matches, one fixed local gap.
            } else if local {
                flags.extend(["--match", "3"]);
                24 - cost
            } else {
                cost
            };
            let limit = score.to_string();
            flags.extend([if local { "--min-score" } else { "-k" }, &limit]);
            let qpre = if matches!(mode, "free" | "local") {
                "xx"
            } else {
                ""
            };
            let tpre = if matches!(mode, "suffix" | "infix" | "local") {
                "zz"
            } else {
                ""
            };
            let tpost = if matches!(mode, "prefix" | "infix" | "local" | "free") {
                "zz"
            } else {
                ""
            };
            let q = format!("{qpre}ABCDEFGH");
            let t = format!("{tpre}ABCD{gap}EFGH{tpost}");
            let data = format!("{q}\t{t}\n");
            let scores = cli(&[&["distance"][..], &flags].concat(), data.as_bytes(), 0);
            assert!(
                scores.ends_with(format!("\tok\t{score}\n").as_bytes()),
                "{flags:?}"
            );
            let out = cli(
                &[&["align", "--stats"][..], &flags].concat(),
                data.as_bytes(),
                0,
            );
            let row = std::str::from_utf8(&out).unwrap().lines().nth(1).unwrap();
            let fields: Vec<_> = row.split('\t').collect();
            let n = |i: usize| fields[i].parse::<usize>().unwrap();
            let (qs, qe, ts, te) = (n(7), n(8), n(9), n(10));
            assert_eq!(
                (qs, qe, ts, te),
                (qpre.len(), q.len(), tpre.len(), t.len() - tpost.len())
            );
            assert_eq!(n(6), score);
            let counts = replay(fields[11], &q.as_bytes()[qs..qe], &t.as_bytes()[ts..te]);
            assert_eq!(counts[4], gap.len());
            for (i, count) in counts.iter().enumerate() {
                assert_eq!(n(12 + i), *count);
            }
            for (i, (num, den)) in [
                (counts[0], counts[5]),
                (qe - qs, q.len()),
                (te - ts, t.len()),
            ]
            .into_iter()
            .enumerate()
            {
                assert_eq!(
                    fields[21 + i].parse::<f64>().unwrap(),
                    num as f64 / den as f64
                );
            }
        }
    }
}

#[test]
fn paf_interchanges_query_oriented_gaps_and_skips_unmappable_rows() {
    let data = "a %*\tAXBC\tté\tABC\nA\t\n\tA\nABC\tAXBC\nABC\tAXC\nX\tYYY\n\t\n";
    let args = [
        "align",
        "--pairs-tsv",
        "-",
        "--output-format",
        "paf",
        "--affine",
        "4,1,3",
        "-k",
        "4",
    ];
    let out = cli(&args, data.as_bytes(), 0);
    let mut rows = std::str::from_utf8(&out).unwrap().lines();
    for (index, query, target, q, t) in [
        (0, "a%20%25%2A", "t%C3%A9", "AXBC", "ABC"),
        (3, "query3", "target3", "ABC", "AXBC"),
        (4, "query4", "target4", "ABC", "AXC"),
    ] {
        let f: Vec<_> = rows.next().unwrap().split('\t').collect();
        assert_eq!((f[0], f[4], f[5], f[11]), (query, "+", target, "255"));
        let n = |i: usize| f[i].parse::<usize>().unwrap();
        assert_eq!((n(1), n(2), n(3)), (q.len(), 0, q.len()));
        assert_eq!((n(6), n(7), n(8)), (t.len(), 0, t.len()));
        let counts = replay(
            f[12].strip_prefix("cg:Z:").unwrap(),
            q.as_bytes(),
            t.as_bytes(),
        );
        assert_eq!((n(9), n(10)), (counts[0], counts[5]));
        assert_eq!(f[13], format!("NM:i:{}", counts[4]));
        assert_eq!(f[14], format!("pi:Z:{index}"));
    }
    assert!(rows.next().is_none());
    let local = [
        "align",
        "--pairs-tsv",
        "-",
        "--output-format",
        "paf",
        "--mode",
        "local",
    ];
    assert_eq!(
        cli(&local, b"A\tB\nxABCy\tzzABCt\n", 0),
        b"query1\t5\t1\t4\t+\ttarget1\t6\t2\t5\t3\t3\t255\tcg:Z:3=\tNM:i:0\tpi:Z:1\n"
    );
    let gaps = [
        "align",
        "--pairs-tsv",
        "-",
        "--output-format",
        "paf",
        "--affine",
        "3,0,1",
    ];
    assert!(cli(&gaps, b"A\tB\n", 0).is_empty());
}

#[test]
fn partitions_and_workers_keep_order_after_large_pairs() {
    let file = path("partitions");
    let long = "A".repeat(1_100_000);
    let mut input = format!("{long}\t{long}\n");
    input.push_str(&format!("{}\t{}\n", "A".repeat(1024), "C".repeat(1024)));
    input.push_str(&"A\tA\nAC\tGT\n\tB\n".repeat(120));
    fs::write(&file, input).unwrap();
    let args = ["align", "--pairs-tsv", &file, "--stats"];
    let serial = cli(
        &[&args[..], &["-j", "1", "--batch-size", "1"]].concat(),
        b"",
        0,
    );
    let rows: Vec<_> = std::str::from_utf8(&serial)
        .unwrap()
        .lines()
        .skip(1)
        .collect();
    assert_eq!(rows.len(), 362);
    assert!(rows[0].contains("\t1100000=\t"));
    assert!(rows[1].contains("\t1024X\t"));
    assert!(rows[361].starts_with("361\tquery361\ttarget361\t0\t1\tok\t1\t"));
    for limits in [
        ["--batch-size", "37"],
        ["--batch-bytes", "120"],
        ["--batch-bytes", "5000000"],
    ] {
        let args = [&args[..], &["-j", "3"], &limits].concat();
        assert_eq!(cli(&args, b"", 0), serial);
    }
    fs::remove_file(file).unwrap();
}

pub(super) fn first_json_line(args: &[&str], bytes: &[u8]) -> String {
    let mut child = Command::new(env!("CARGO_BIN_EXE_bitfront"))
        .args(args)
        .args(["--output-format", "jsonl", "-"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut input = child.stdin.take().unwrap();
    input.write_all(bytes).unwrap();
    // Withhold the next pair until a complete result arrives. The timeout
    // guards against a deadlock; correctness does not depend on timing.
    let output = child.stdout.take().unwrap();
    let (send, receive) = std::sync::mpsc::channel();
    let reader = std::thread::spawn(move || {
        let line = BufReader::new(output).lines().next().unwrap().unwrap();
        send.send(line).unwrap();
    });
    let line = receive.recv_timeout(std::time::Duration::from_secs(15));
    drop(input);
    reader.join().unwrap();
    let status = child.wait().unwrap();
    assert!(status.success(), "{args:?}: {status}");
    line.expect("no result before closing stdin")
}

#[test]
fn a_completed_chunk_is_visible_before_more_input() {
    for limit in ["--batch-size", "--batch-bytes"] {
        let line = first_json_line(&["distance", "--pairs-tsv", limit, "1"], b"A\tA\n");
        assert!(line.ends_with(r#""status":"ok","score":0}"#));
    }
}

#[test]
fn a_single_lf_is_a_complete_query_before_eof() {
    let file = path("single-lf");
    fs::write(&file, b"A\n").unwrap();
    let args = [
        "align",
        "--reference",
        &file,
        "--input-format",
        "text",
        "--batch-size",
        "1",
    ];
    let line = first_json_line(&args, b"\n");
    fs::remove_file(file).unwrap();
    assert_eq!(
        line,
        r#"{"pair_index":0,"query_id":"1","target_id":"1","query_length":0,"target_length":1,"status":"ok","score":1,"query_start":0,"query_end":0,"target_start":0,"target_end":1,"cigar":"1D"}"#
    );
}

#[test]
fn broken_pipe_stops_before_reading_the_next_chunk() {
    // No reader is inherited by the child, even with concurrent test processes.
    let (reader, writer) = std::io::pipe().unwrap();
    drop(reader);
    let mut child = Command::new(env!("CARGO_BIN_EXE_bitfront"))
        .args(["distance", "--pairs-tsv", "-", "--batch-size", "1"])
        .stdin(Stdio::piped())
        .stdout(writer)
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(b"A\tT\ninvalid\n")
        .unwrap();
    let output = child.wait_with_output().unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(output.stderr.is_empty());
}

#[cfg(unix)]
#[test]
fn misdirected_input_and_output_descriptors_are_fatal() {
    let file = path("output");
    fs::write(&file, b"AA\tAA\n").unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_bitfront"))
        .args(["align", "--pairs-tsv", &file])
        .stdout(fs::File::open(&file).unwrap())
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(2));
    assert!(!out.stderr.is_empty());
    let out = Command::new(env!("CARGO_BIN_EXE_bitfront"))
        .args(["distance", "--pairs-tsv", "-"])
        .stdin(fs::OpenOptions::new().write(true).open(&file).unwrap())
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(2));
    assert!(out.stderr.starts_with(b"bitfront: pair 0: -:"));
    fs::remove_file(file).unwrap();
}
