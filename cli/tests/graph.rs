mod reports;
mod strands;

use super::{
    cli, invoke,
    pairs::{first_json_line, gzip},
};
use bitfront::{
    CigarFormat,
    affine::Gap,
    graph::{FreeEnds, LocalAligner, Placement, TwoPieceAligner, io::Target},
};
use serde_json::{Value, json};
use std::{
    io::Write,
    process::{Command, Stdio},
};

const GRAPH: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/fixtures/graph/branch.gfa"
);
const READS: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/fixtures/graph/queries.fa"
);
const BRANCH: &[u8] = include_bytes!("../../tests/fixtures/graph/branch.gfa");

fn rows(bytes: &[u8]) -> Vec<Value> {
    str::from_utf8(bytes)
        .unwrap()
        .lines()
        .map(|x| serde_json::from_str(x).unwrap())
        .collect()
}

#[test]
fn branch_placements_keep_misses_and_original_segment_coordinates() {
    let base = ["graph", "align", GRAPH, READS, "--mode", "infix", "-k", "0"];
    let tsv = cli(&base, b"", 0);
    assert_eq!(tsv, concat!(
        "query_index\tquery_id\tquery_length\tobjective\tstatus\tscore\tquery_start\tquery_end\tstart_cut\tend_cut\twalk\tcigar\n",
        "0\tsame\t3\tinfix\tok\t0\t0\t3\t4\t6\t[5,1,6]\t3=\n",
        "1\tsame\t3\tinfix\tok\t0\t0\t3\t4\t6\t[5,2,6]\t3=\n",
        "2\tother\t3\tinfix\tmiss\t.\t.\t.\t.\t.\t.\t.\n"
    ).as_bytes());
    let output = |format| cli(&[&base[..], &["--output-format", format]].concat(), b"", 0);
    let table = rows(&output("jsonl"));
    assert_eq!(table.len(), 3);
    assert_eq!(
        table[2],
        json!({
            "query_index":2,"query_id":"other","query_length":3,"objective":"infix","status":"miss",
            "score":null,"query_start":null,"query_end":null,"start_cut":null,"end_cut":null,
            "walk":null,"cigar":null
        })
    );
    let data = output("gaf");
    let text = str::from_utf8(&data).unwrap();
    let segments: std::collections::HashMap<_, _> = str::from_utf8(BRANCH)
        .unwrap()
        .lines()
        .filter(|l| l.starts_with("S\t"))
        .map(|l| {
            let f: Vec<_> = l.split('\t').collect();
            (f[1], f[2])
        })
        .collect();
    assert_eq!(text.lines().count(), 2);
    for (row, expected, query) in [(0, ">left>c>right", "ACT"), (1, ">left>g>right", "AGT")] {
        let fields: Vec<_> = text.lines().nth(row).unwrap().split('\t').collect();
        assert_eq!(
            fields,
            [
                "same", "3", "0", "3", "+", expected, "7", "2", "5", "3", "3", "255", "cg:Z:3=",
                "NM:i:0"
            ]
        );
        let spelling: String = fields[5]
            .split('>')
            .skip(1)
            .map(|name| segments[name])
            .collect();
        let n = |i: usize| fields[i].parse::<usize>().unwrap();
        assert_eq!(spelling.len(), n(6));
        assert_eq!(&spelling[n(7)..n(8)], &query[n(2)..n(3)]);
    }
}

#[test]
fn snapshot_and_gfa_cross_read_with_rust_and_automatic_gzip() {
    let t = Target::read_gfa(BRANCH).unwrap();
    let mut expected = Vec::new();
    t.write_snapshot(&mut expected).unwrap();
    let to_binary = ["graph", "convert", "-", "--output-format", "snapshot"];
    let converted = cli(
        &to_binary,
        &[gzip(&BRANCH[..5]), gzip(&BRANCH[5..])].concat(),
        0,
    );
    assert_eq!(converted, expected);
    let result = cli(
        &[
            "graph",
            "convert",
            "-",
            "--graph-format",
            "snapshot",
            "--output-format",
            "gfa",
        ],
        &expected,
        0,
    );
    let mut text = Vec::new();
    t.write_gfa(&mut text).unwrap();
    assert_eq!(result, text);
    let mut back = Vec::new();
    Target::read(&result[..])
        .unwrap()
        .write_snapshot(&mut back)
        .unwrap();
    assert_eq!(back, expected);
    let args = [
        "graph",
        "align",
        "-",
        READS,
        "--mode",
        "infix",
        "-k0",
        "--output-format",
        "gaf",
    ];
    assert_eq!(cli(&args, &gzip(&converted), 0), cli(&args, BRANCH, 0));
    for (format, data, key, value) in [
        (
            "gfa",
            b"# graph\nS\tname\t*\n".as_slice(),
            "field",
            json!(3),
        ),
        ("gfa", b"# graph\nS\tname\t\xFF\n", "field", json!(3)),
        (
            "gfa",
            b"S\tA\tAC\tbi:Z:3\nS\tB\tGA\tLN:i:2\tbi:Z:4\n",
            "field",
            json!(5),
        ),
        ("snapshot", &expected[..41], "section", json!("node")),
        ("snapshot", BRANCH, "section", json!("header")),
    ] {
        let out = invoke(
            &[
                &to_binary[..],
                &["--graph-format", format, "--error-format", "json"],
            ]
            .concat(),
            data,
            2,
        );
        assert!(out.stdout.is_empty());
        let e: Value = serde_json::from_slice(&out.stderr).unwrap();
        assert_eq!(e["code"], "invalid_data");
        assert_eq!(e["file"], "-");
        assert_eq!(e[key], value);
        if format == "gfa" {
            assert_eq!(e["line"], 2);
        } else {
            assert_eq!(e["record"], 0);
        }
    }
}

#[test]
fn snapshot_cycle_reports_the_node_record_and_its_stable_id() {
    let mut wire = *include_bytes!("../../tests/fixtures/graph/reads.bfg");
    // Change the final edge from (3, 2) to (3, 3).
    wire.last_chunk_mut::<8>()
        .unwrap()
        .copy_from_slice(&3u64.to_le_bytes());
    let out = invoke(
        &[
            "graph",
            "convert",
            "-",
            "--output-format",
            "gfa",
            "--error-format",
            "json",
        ],
        &wire,
        2,
    );
    assert!(out.stdout.is_empty());
    let e: Value = serde_json::from_slice(&out.stderr).unwrap();
    assert_eq!(e["code"], "invalid_data");
    assert_eq!(e["section"], "node");
    assert_eq!(e["record"], 2);
    assert!(
        e["message"]
            .as_str()
            .unwrap()
            .contains("cycle through vertex 3")
    );
}

#[test]
fn all_objectives_and_two_piece_prices_match_scalar_placements() {
    let t = Target::read(BRANCH).unwrap();
    let dag = t.dag();
    let q = b"XACTY";
    let first = Gap { open: 0, extend: 3 };
    let second = Gap { open: 4, extend: 1 };
    let mut a = TwoPieceAligner::new(3, first, second).unwrap();
    let mut l = LocalAligner::two_piece(4, 3, first, second).unwrap();
    let alignment = a.align(q, dag).unwrap();
    let global = Placement {
        start: 0,
        end: *alignment.walk.last().unwrap(),
        alignment,
    };
    let free = FreeEnds {
        query_prefix: 1,
        query_suffix: 1,
        graph_prefix: 2,
        graph_suffix: 2,
    };
    for (mode, extra, hit) in [
        ("global", vec![], global),
        ("prefix", vec![], a.align_prefix(q, dag).unwrap()),
        ("infix", vec![], a.align_infix(q, dag).unwrap()),
        (
            "overlap",
            vec!["--free-ends", "1,1,2,2"],
            a.align_overlap(q, dag, free).unwrap(),
        ),
        ("local", vec!["--match", "4"], l.align(q, dag).unwrap()),
    ] {
        let h = &hit.alignment;
        let k = h.score.to_string();
        let limit = if mode == "local" {
            "--min-score"
        } else {
            "--max-cost"
        };
        for op in ["score", "align"] {
            let args = [
                "graph",
                op,
                GRAPH,
                "-",
                "--output-format",
                "jsonl",
                "--mode",
                mode,
                "--two-piece",
                "3,0,3,4,1",
                limit,
                &k,
            ];
            let answers = rows(&cli(&[&args[..], &extra].concat(), q, 0));
            assert_eq!(answers.len(), 1);
            let ans = &answers[0];
            assert_eq!(ans["score"], h.score);
            assert_eq!(ans["status"], "ok");
            assert_eq!(ans["objective"], mode);
            if op == "align" {
                assert_eq!(ans["query_start"], h.query.start);
                assert_eq!(ans["query_end"], h.query.end);
                assert_eq!(ans["start_cut"], hit.start);
                assert_eq!(ans["end_cut"], hit.end);
                assert_eq!(ans["walk"], json!(h.walk));
                assert_eq!(ans["cigar"], hit.cigar(CigarFormat::Extended).to_string());
            } else {
                assert!(ans.get("walk").is_none());
                assert!(ans.get("cigar").is_none());
            }
        }
    }
}

#[test]
fn literal_records_and_oversized_query_are_ordered_across_files_and_workers() {
    let mut text = b"@q\\\" info\r\nACT\r\n+\r\n123\r\n@e\n\n+\n\n@q\n".to_vec();
    text.extend(std::iter::repeat_n(b'Z', 1_048_577));
    text.extend_from_slice(b"\n+\n");
    text.extend(std::iter::repeat_n(b'!', 1_048_577));
    text.extend_from_slice(b"\n@q\nact\n+\nabc\n");
    let bytes = gzip(&text);
    let base = [
        "graph",
        "align",
        GRAPH,
        "-",
        READS,
        "--mode",
        "infix",
        "-k0",
        "--output-format",
        "jsonl",
    ];
    let expected = cli(&[&base[..], &["-j1"]].concat(), &bytes, 0);
    let data = rows(&expected);
    assert_eq!(data.len(), 7);
    for (i, row) in data.iter().enumerate() {
        assert_eq!(row["query_index"], i);
    }
    assert_eq!(data[0]["query_id"], "q\\\"");
    assert_eq!(data[1]["walk"], json!([]));
    assert_eq!(data[1]["cigar"], "");
    assert_eq!(data[1]["score"], 0);
    assert_eq!(data[2]["query_length"], 1_048_577);
    assert_eq!(data[2]["status"], "miss");
    assert_eq!(data[3]["status"], "miss");
    assert_eq!(data[4]["walk"], data[0]["walk"]);
    for args in [
        &["-j2", "--batch-bytes", "1"][..],
        &["-j4", "--batch-size", "2"],
        &["-j4", "--batch-bytes", "5000000"],
    ] {
        assert_eq!(cli(&[&base[..], args].concat(), &bytes, 0), expected);
    }
    let tsv = cli(&["graph", "score", GRAPH, "-", "-k0"], b">a\\b\nXYZ\n", 0);
    assert!(tsv.ends_with(b"0\ta\\x5cb\t3\tglobal\tmiss\t.\n"));
    let text = [
        "graph",
        "score",
        GRAPH,
        "-",
        "-k0",
        "--input-format",
        "text",
        "--output-format",
        "jsonl",
    ];
    let data = rows(&cli(&text, b"@a\n>\0\xff\n", 0));
    assert_eq!(data.len(), 2);
    assert!(data.iter().all(|r| r["status"] == "miss"));
    assert_eq!(data[1]["query_id"], "2");
    assert!(cli(&text, b"", 0).is_empty());
}

#[test]
fn conflicts_are_diagnosed_before_consuming_a_graph() {
    for bad in [
        &["--mode", "overlap"][..],
        &["--free-ends", "0,1,2,3", "--mode", "local"],
        &["--match", "5"],
        &["--mode", "prefix", "--min-score", "0"],
        &["--mode", "local", "-k", "0"],
        &["--affine", "0,2,1"],
        &["--two-piece", "1,1,1,2,0"],
        &["--mode", "local", "--match", "0"],
        &["--affine", "1,1,1", "--two-piece", "1,2,1,2,1"],
        &["--batch-size", "0"],
        &["--output-format", "gaf"],
        &["-"],
    ] {
        let args = [
            &["graph", "score", "-", READS, "--error-format", "json"][..],
            bad,
        ]
        .concat();
        let out = invoke(&args, b"S\ts\t*\n", 2);
        assert!(out.stdout.is_empty(), "{args:?}");
        let err: Value = serde_json::from_slice(&out.stderr).unwrap();
        assert!(
            !err["message"].as_str().unwrap().contains("GFA line"),
            "{args:?}"
        );
    }
}

#[test]
fn late_query_and_parse_failures_flush_valid_prefix_in_order() {
    let args = [
        "graph",
        "align",
        GRAPH,
        "-",
        "--free-ends",
        "1,0,0,0",
        "--error-format",
        "json",
        "--output-format",
        "jsonl",
    ];
    for (input, reason) in [
        (&b"@x\nAC\n+\n!!\n@y\nT\n+\n"[..], "truncated FASTQ quality"),
        (b"@x\nAC\n+\n!!\n@y\n\n+\n\n@z\nA", "free query end"),
    ] {
        for chunk in ["1", "8"] {
            let out = invoke(
                &[&args[..], &["--batch-size", chunk, "-j3"]].concat(),
                input,
                2,
            );
            let err: Value = serde_json::from_slice(&out.stderr).unwrap();
            assert_eq!(err["query_index"], 1);
            assert_eq!(err["file"], "-");
            let message = err["message"].as_str().unwrap();
            assert!(
                message.contains("query 1") && message.contains(reason),
                "{message:?}"
            );
            let data = rows(&out.stdout);
            assert_eq!(data.len(), 1);
            assert_eq!(data[0]["query_id"], "x");
        }
    }
}

#[test]
fn query_diagnostics_keep_the_index_across_file_boundaries() {
    let missing = "tests/fixtures/graph/absent.fastq";
    let out = invoke(
        &[
            "graph",
            "score",
            GRAPH,
            READS,
            missing,
            "--error-format",
            "json",
            "--output-format",
            "jsonl",
        ],
        b"",
        2,
    );
    let err: Value = serde_json::from_slice(&out.stderr).unwrap();
    assert_eq!(err["code"], "not_found");
    assert_eq!(err["query_index"], 3);
    assert_eq!(err["file"], missing);
    assert_eq!(rows(&out.stdout).len(), 3);
}

#[test]
fn pipe_flushes_before_next_read_and_honors_broken_stdout() {
    for limit in ["--batch-size", "--batch-bytes"] {
        let line = first_json_line(
            &["graph", "score", GRAPH, "--mode", "infix", limit, "1"],
            b"\n",
        );
        assert!(line.ends_with(r#""status":"ok","score":0}"#));
    }
    let (reader, writer) = std::io::pipe().unwrap();
    drop(reader);
    let mut child = Command::new(env!("CARGO_BIN_EXE_bitfront"))
        .args([
            "graph",
            "align",
            GRAPH,
            "-",
            "--batch-size",
            "1",
            "--output-format",
            "gaf",
        ])
        .stdin(Stdio::piped())
        .stdout(writer)
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(b"@ok\nACT\n+\nabc\n@broken\n")
        .unwrap();
    let output = child.wait_with_output().unwrap();
    assert!(output.status.success());
    assert!(output.stderr.is_empty());
}

#[test]
fn delivery_windows_preserve_file_order_gaf_omissions_and_late_diagnostics() {
    let mut fastq = Vec::new();
    for i in 0..2051 {
        let q = ["ACT", "AGT", "ZZZ"][i % 3];
        writeln!(fastq, "@q{i}\n{q}\n+\n!!!").unwrap();
    }
    let compressed = [gzip(&fastq[..113]), gzip(&fastq[113..])].concat();
    for threads in ["-j1", "-j4"] {
        let args = [
            "graph",
            "align",
            GRAPH,
            READS,
            "-",
            "--mode",
            "infix",
            "-k0",
            "--batch-size",
            "4096",
            "--output-format",
            "gaf",
            threads,
        ];
        let actual = cli(&args, &compressed, 0);
        let mut names = str::from_utf8(&actual)
            .unwrap()
            .lines()
            .map(|line| line.split('\t').next().unwrap());
        assert_eq!(names.next(), Some("same"));
        assert_eq!(names.next(), Some("same"));
        for i in (0..2051).filter(|i| i % 3 != 2) {
            assert_eq!(names.next().unwrap(), format!("q{i}"));
        }
        assert_eq!(names.next(), None);

        let input = [&fastq[..], b"@empty\n\n+\n\n@bad\nA\n+\n"].concat();
        let out = invoke(
            &[
                "graph",
                "align",
                GRAPH,
                READS,
                "-",
                "--free-ends",
                "1,0,0,0",
                "--batch-size",
                "4096",
                "--output-format",
                "jsonl",
                "--error-format",
                "json",
                threads,
            ],
            &gzip(&input),
            2,
        );
        let err: Value = serde_json::from_slice(&out.stderr).unwrap();
        assert_eq!(err["query_index"], 2054);
        assert!(err["message"].as_str().unwrap().contains("free query end"));
        let data = rows(&out.stdout);
        assert_eq!(data.len(), 2054);
        for (i, row) in data.iter().enumerate() {
            assert_eq!(row["query_index"], i);
        }
    }
}

#[cfg(unix)]
#[test]
fn graph_output_failure_wins_over_a_later_parse_error() {
    // A short row fails at flush, a large prefix while writing. In both
    // cases stdout is an open, read-only file, so this is not BrokenPipe.
    for n in [1, 1500] {
        let input = [b"@q\nACT\n+\n!!!\n".repeat(n), b"@bad\nT\n+\n".to_vec()].concat();
        let mut child = Command::new(env!("CARGO_BIN_EXE_bitfront"))
            .args([
                "graph",
                "align",
                GRAPH,
                "-",
                "--batch-size",
                "2048",
                "--output-format",
                "gaf",
                "--error-format",
                "json",
                "-j2",
            ])
            .stdin(Stdio::piped())
            .stdout(std::fs::File::open(READS).unwrap())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        child.stdin.take().unwrap().write_all(&input).unwrap();
        let out = child.wait_with_output().unwrap();
        assert_eq!(out.status.code(), Some(2));
        let err: Value = serde_json::from_slice(&out.stderr).unwrap();
        assert_eq!(err["kind"], "runtime");
        assert!(!err["message"].as_str().unwrap().contains("FASTQ"));
        assert!(err.get("query_index").is_none());
    }
}
