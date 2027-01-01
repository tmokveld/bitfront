use super::{GRAPH, cli, gzip, invoke, rows};
use serde_json::{Value, json};
const READS: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/fixtures/graph/evidence.fa"
);
const PARALLEL: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/fixtures/graph/parallel.gfa"
);

#[test]
fn scores_and_paths_have_the_same_cutoff_evidence() {
    let args = [
        "graph",
        "score",
        GRAPH,
        READS,
        "--mode",
        "infix",
        "--strand",
        "both",
        "--strand-evidence",
    ];
    assert_eq!(cli(&args,b"",0),concat!(
        "query_index\tquery_id\tquery_length\tobjective\tstatus\tscore\tstrand\tforward_status\tforward_score\treverse_status\treverse_score\tstrand_tied\tstrand_margin\n",
        "0\tplus\t4\tinfix\tok\t0\t+\thit\t0\thit\t4\tfalse\t4\n",
        "1\tminus\t4\tinfix\tok\t0\t-\thit\t4\thit\t0\tfalse\t4\n",
        "2\ttie\t3\tinfix\tok\t0\t+\thit\t0\thit\t0\ttrue\t0\n",
        "3\tmiss\t4\tinfix\tok\t4\t+\thit\t4\thit\t6\tfalse\t2\n"
    ).as_bytes());
    let mut bounded = args.to_vec();
    bounded.extend(["-k0", "--output-format", "jsonl"]);
    let scores = rows(&cli(&bounded, b"", 0));
    bounded[1] = "align";
    let paths = rows(&cli(&bounded, b"", 0));
    bounded.push("--alternative");
    let both = rows(&cli(&bounded, b"", 0));
    for ((score, hit), report) in scores.iter().zip(&paths).zip(&both) {
        for (key, v) in score.as_object().unwrap() {
            assert_eq!(hit.get(key), Some(v));
        }
        for (key, v) in hit.as_object().unwrap() {
            assert_eq!(report.get(key), Some(v));
        }
    }
    assert_eq!(scores[0]["reverse_status"], "miss");
    assert!(scores[0]["reverse_score"].is_null());
    assert!(scores[0]["strand_margin"].is_null());
    assert_eq!(scores[0]["strand_tied"], false);
    assert_eq!(scores[2]["strand_tied"], true);
    for key in [
        "strand",
        "score",
        "strand_margin",
        "strand_tied",
        "walk_tied",
        "walk_margin",
        "alternative_walk",
        "alternative_score",
        "alternative_cigar",
    ] {
        assert_eq!(both[3].get(key), Some(&Value::Null));
    }
    assert_eq!(both[3]["alternative_status"], "no_hit");
    assert_eq!(both[1]["alternative_status"], "miss");
    assert_eq!(both[2]["alternative_status"], "hit");
    assert_eq!(both[2]["alternative_strand"], "-");
    assert_eq!(both[2]["walk"], json!([5, 1, 6]));
    assert_eq!(both[2]["alternative_walk"], json!([5, 2, 6]));
    assert_eq!(both[2]["alternative_cigar"], "3=");
}

#[test]
fn only_requested_reports_and_no_silent_gaf_loss() {
    let mut args = vec![
        "graph",
        "align",
        PARALLEL,
        "-",
        "--output-format",
        "jsonl",
        "--alternative",
    ];
    let out = rows(&cli(&args, b"ACT\n", 0));
    assert_eq!(out[0]["strand"], "+");
    assert_eq!(out[0]["alternative_strand"], "+");
    assert_eq!(out[0]["walk"], json!([1, 2, 4]));
    assert_eq!(out[0]["alternative_walk"], json!([1, 3, 4]));
    assert_eq!(out[0]["walk_margin"], 0);
    assert_eq!(out[0]["walk_tied"], true);
    assert!(out[0].get("forward_score").is_none());
    args.push("--strand-evidence");
    let out = rows(&cli(&args, b"ACT\n", 0));
    assert_eq!(out[0]["reverse_status"], "not_requested");
    assert_eq!(out[0].get("reverse_score"), Some(&Value::Null));
    assert_eq!(out[0].get("strand_tied"), Some(&Value::Null));
    args.extend(["--strand", "both"]);
    let out = rows(&cli(&args, b"ACT\n", 0));
    assert_eq!(out[0]["strand_margin"], 2);
    assert_eq!(out[0]["walk_margin"], 0);
    args[5] = "tsv";
    let out = String::from_utf8(cli(&args, b"ACT\n", 0)).unwrap();
    let mut lines = out.lines();
    assert!(
        lines
            .next()
            .unwrap()
            .ends_with("alternative_walk\talternative_cigar")
    );
    assert!(
        lines
            .next()
            .unwrap()
            .ends_with("hit\t0\t+\ttrue\t0\t0\t3\t0\t4\t[1,3,4]\t3=")
    );
    args[2] = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/graph/ggac.gfa");
    args[5] = "jsonl";
    let out = rows(&cli(&args, b"GTCC\n", 0));
    assert_eq!(out[0]["alternative_status"], "absent");
    assert_eq!(out[0]["walk_tied"], false);
    for flags in [
        &["--alternative"][..],
        &["--strand-evidence"],
        &["--strand-evidence", "--alternative"],
    ] {
        let out = invoke(
            &[
                &[
                    "graph",
                    "align",
                    GRAPH,
                    "-",
                    "--output-format",
                    "gaf",
                    "--error-format",
                    "json",
                ],
                flags,
            ]
            .concat(),
            b"ACT\n",
            2,
        );
        assert!(out.stdout.is_empty());
        let error: Value = serde_json::from_slice(&out.stderr).unwrap();
        assert_eq!(error["code"], "invalid_input");
        assert!(error["message"].as_str().unwrap().contains("GAF"));
    }
}

#[test]
fn every_support_report_is_sorted_and_rectangular() {
    for (filter, n, visits, edges, st, wt) in [
        ("canonical", 3, 11, 8, None, None),
        ("exclude-strand-ties", 2, 8, 6, Some(1), None),
        ("exclude-walk-ties", 2, 8, 6, None, Some(1)),
        ("exclude-ties", 2, 8, 6, Some(1), Some(1)),
    ] {
        let args = [
            "graph", "support", GRAPH, READS, "--mode", "infix", "-k0", "--strand", "both",
            "--filter", filter,
        ];
        let json = rows(&cli(
            &[
                &args[..],
                &["--output-format", "jsonl", "-j4", "--batch-size", "2"],
            ]
            .concat(),
            b"",
            0,
        ));
        assert_eq!(json.len(), 17);
        assert_eq!(
            json[0],
            json!({"type":"summary","strand_policy":"both","filter":filter,"reads":4,"accepted":n,"misses":1,"unpaired":0,"excluded":3-n,"visits":visits,"traversals":edges,"strand_ties":st,"walk_ties":wt})
        );
        assert_eq!(
            json[1],
            json!({"type":"vertex","id":1,"matches":n,"mismatches":0,"deletions":0})
        );
        assert_eq!(json[2]["matches"], 0);
        assert_eq!(
            json[9],
            json!({"type":"edge","from":1,"to":6,"traversals":n-2})
        );
        let tsv = String::from_utf8(cli(&[&args[..], &["-j1"]].concat(), b"", 0)).unwrap();
        let mut lines = tsv.lines();
        let columns = lines.next().unwrap().split('\t').collect::<Vec<_>>();
        assert_eq!(columns.len(), 18);
        for row in json {
            let fields = lines.next().unwrap().split('\t').collect::<Vec<_>>();
            assert_eq!(fields.len(), columns.len());
            for (key, field) in columns.iter().zip(fields) {
                let value = &row[*key];
                let rendered = value.to_string();
                let expected = if value.is_null() {
                    "."
                } else {
                    value.as_str().unwrap_or(&rendered)
                };
                assert_eq!(field, expected, "{key} {row}");
            }
        }
        assert_eq!(lines.next(), None);
    }
    for flags in [
        &["--filter", "exclude-ties"][..],
        &["--filter", "exclude-strand-ties", "--strand", "reverse"],
        &["--output-format", "gaf"],
        &["--alternative"],
    ] {
        let result = invoke(
            &[&["graph", "support", GRAPH, READS], flags].concat(),
            b"",
            2,
        );
        assert!(result.stdout.is_empty());
    }
    let h = cli(&["graph", "support", "--help"], b"", 0);
    assert!(String::from_utf8(h).unwrap().contains("exclude-walk-ties"));
}

#[test]
fn compressed_multi_file_prefix_and_error_order_across_windows() {
    let mut input = b"@id\nACT\n+\n***\n".repeat(1031);
    input.extend_from_slice(b"@bad\nAU\n+\n??\n@later\nA\n+\n");
    let gz = [gzip(&input[..30]), gzip(&input[30..])].concat();
    for workers in ["-j1", "-j4"] {
        for command in ["align", "score", "support"] {
            let mut args = vec![
                "graph",
                command,
                GRAPH,
                READS,
                "-",
                "--mode",
                "infix",
                "-k0",
                "--strand",
                "both",
                "--batch-size",
                "2048",
                "--output-format",
                "jsonl",
                "--error-format",
                "json",
                workers,
            ];
            if command == "support" {
                args.extend(["--filter", "exclude-ties"]);
            } else {
                args.push("--strand-evidence");
            }
            if command == "align" {
                args.push("--alternative");
            }
            let out = invoke(&args, &gz, 2);
            let error: Value = serde_json::from_slice(&out.stderr).unwrap();
            assert_eq!(error["file"], "-");
            assert_eq!(error["query_index"], 1035);
            assert_eq!(error["query_offset"], 1);
            assert_eq!(error["byte"], b'U');
            if command == "support" {
                assert!(out.stdout.is_empty());
                continue;
            }
            let rows = rows(&out.stdout);
            assert_eq!(rows.len(), 1035);
            for (i, row) in rows.iter().enumerate() {
                assert_eq!(row["query_index"], i);
            }
        }
    }
}

#[cfg(unix)]
#[test]
fn failed_writes_are_reported_for_each_new_consumer() {
    use std::{
        io::Write,
        process::{Command, Stdio},
    };
    for action in ["score", "align", "support"] {
        let mut args = vec![
            "graph",
            action,
            GRAPH,
            "-",
            "--mode",
            "infix",
            "--error-format",
            "json",
            "--batch-size",
            "1",
        ];
        if action == "align" {
            args.push("--alternative");
        }
        if action == "score" {
            args.push("--strand-evidence");
        }
        let mut child = Command::new(env!("CARGO_BIN_EXE_bitfront"))
            .args(args)
            .stdin(Stdio::piped())
            .stdout(std::fs::File::open(READS).unwrap())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        let mut bytes = b"@q\nACT\n+\n!!!\n".to_vec();
        if action != "support" {
            bytes.extend_from_slice(b"@bad\nT\n+\n");
        }
        child.stdin.take().unwrap().write_all(&bytes).unwrap();
        let out = child.wait_with_output().unwrap();
        assert_eq!(out.status.code(), Some(2));
        let err: Value = serde_json::from_slice(&out.stderr).unwrap();
        assert_eq!(err["kind"], "runtime");
        assert!(!err["message"].as_str().unwrap().contains("FASTQ"));
    }
}
