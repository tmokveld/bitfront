use super::{BRANCH, GRAPH, cli, gzip, invoke, rows};
use serde_json::{Value, json};

const READS: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/fixtures/graph/strands.fa"
);
const GGAC: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/graph/ggac.gfa");
const GAF: &[u8] = include_bytes!("../../../tests/fixtures/graph/strands.gaf");

#[test]
fn layouts_distinguish_explicit_forward_from_the_legacy_columns() {
    let args = ["graph", "score", GRAPH, READS, "--mode", "infix", "-k", "0"];
    let both = cli(&[&args[..], &["--strand", "both"]].concat(), b"", 0);
    assert_eq!(
        both,
        concat!(
            "query_index\tquery_id\tquery_length\tobjective\tstatus\tscore\tstrand\n",
            "0\tminus\t4\tinfix\tok\t0\t-\n",
            "1\tplus\t4\tinfix\tok\t0\t+\n",
            "2\ttie\t3\tinfix\tok\t0\t+\n",
            "3\ttie\t3\tinfix\tok\t0\t+\n",
            "4\tmiss\t4\tinfix\tmiss\t.\t.\n"
        )
        .as_bytes()
    );
    for action in ["score", "align"] {
        let mut args = args.to_vec();
        args[1] = action;
        let old = cli(&args, b"", 0);
        let explicit = cli(&[&args[..], &["--strand", "forward"]].concat(), b"", 0);
        let strip = str::from_utf8(&explicit)
            .unwrap()
            .lines()
            .enumerate()
            .map(|(i, line)| {
                let mut fields = line.split('\t').collect::<Vec<_>>();
                assert_eq!(fields.remove(6), ["strand", ".", "+", "+", "+", "."][i]);
                fields.join("\t") + "\n"
            })
            .collect::<String>();
        assert_eq!(strip.as_bytes(), old);
        args.extend(["--output-format", "jsonl"]);
        for policy in ["forward", "reverse", "both"] {
            let out = cli(&[&args[..], &["--strand", policy]].concat(), b"", 0);
            let table = rows(&out);
            assert_eq!(table.len(), 5);
            let signs = match policy {
                "forward" => json!([null, "+", "+", "+", null]),
                "reverse" => json!(["-", null, "-", "-", null]),
                _ => json!(["-", "+", "+", "+", null]),
            };
            for (i, x) in table.iter().enumerate() {
                assert_eq!(x["query_index"], i);
                assert_eq!(x.get("strand"), Some(&signs[i]));
                assert_eq!(x["score"].is_null(), signs[i].is_null());
                assert_eq!(x.get("walk").is_some(), action == "align");
            }
            if action == "align" && policy == "reverse" {
                assert_eq!(table[2]["walk"], json!([5, 2, 6]));
                assert_eq!(table[3]["walk"], json!([5, 1, 6]));
            }
        }
    }
}

// Parse raw GFA links and re-walk an emitted row. No Rust graph, sequence
// conversion, CIGAR formatter or alignment helper is used here.
fn replay(gfa: &[u8], original: &[u8], line: &str) {
    let mut segments = std::collections::HashMap::new();
    let mut links = Vec::new();
    for raw in str::from_utf8(gfa).unwrap().lines() {
        let fields = raw.split('\t').collect::<Vec<_>>();
        match fields[0] {
            "S" => {
                segments.insert(fields[1], fields[2]);
            }
            "L" => links.push((fields[1], fields[3])),
            _ => {}
        }
    }
    let f = line.split('\t').collect::<Vec<_>>();
    assert_eq!(f.len(), 14);
    let n = |i: usize| f[i].parse::<usize>().unwrap();
    assert_eq!(n(1), original.len());
    let mut query = original[n(2)..n(3)].to_vec();
    match f[4] {
        "+" => {}
        "-" => {
            query.reverse();
            for b in &mut query {
                *b = match b {
                    b'A' => b'T',
                    b'T' => b'A',
                    b'G' => b'C',
                    b'C' => b'G',
                    _ => panic!(),
                };
            }
        }
        _ => panic!("invalid strand"),
    }
    let path = f[5]
        .strip_prefix('>')
        .unwrap()
        .split('>')
        .collect::<Vec<_>>();
    for pair in path.windows(2) {
        assert!(links.contains(&(pair[0], pair[1])));
    }
    let spell = path.iter().map(|s| segments[s]).collect::<String>();
    assert_eq!(spell.len(), n(6));
    let graph = &spell.as_bytes()[n(7)..n(8)];
    let (mut i, mut j, mut matches, mut count, mut columns) = (0, 0, 0, 0usize, 0);
    for op in f[12].strip_prefix("cg:Z:").unwrap().bytes() {
        if op.is_ascii_digit() {
            count = count * 10 + usize::from(op - b'0');
            continue;
        }
        assert!(count > 0);
        for _ in 0..count {
            match op {
                b'=' | b'X' => {
                    assert_eq!(query[i] == graph[j], op == b'=');
                    matches += usize::from(op == b'=');
                    i += 1;
                    j += 1;
                }
                b'I' => i += 1,
                b'D' => j += 1,
                _ => panic!("unexpected edit"),
            }
            columns += 1;
        }
        count = 0;
    }
    assert_eq!((i, j, count), (query.len(), graph.len(), 0));
    assert_eq!((matches, columns, n(11)), (n(9), n(10), 255));
    assert_eq!(f[13], format!("NM:i:{}", columns - matches));
}

#[test]
fn replay_oriented_gaf_with_offsets_cigars_clipping_and_omissions() {
    let args = [
        "graph",
        "align",
        GRAPH,
        READS,
        "--mode",
        "infix",
        "--strand",
        "both",
        "-k0",
        "--output-format",
        "gaf",
    ];
    let out = cli(&args, b"", 0);
    assert_eq!(out, GAF);
    for (line, q) in str::from_utf8(&out)
        .unwrap()
        .lines()
        .zip(["GTCC", "GGAC", "ACT", "AGT"])
    {
        replay(BRANCH, q.as_bytes(), line);
    }
    let reverse = cli(
        &[
            "graph",
            "align",
            GRAPH,
            "-",
            "--mode",
            "infix",
            "--strand",
            "reverse",
            "--output-format",
            "gaf",
        ],
        b"ACT\n",
        0,
    );
    let line = str::from_utf8(&reverse).unwrap().trim_end();
    assert!(line.contains("\t-\t>left>g>right\t7\t2\t5\t"));
    replay(BRANCH, b"ACT", line);
    for (refseq, q, options, range, cigar) in [
        (
            "GGAC",
            "TTTGTCCA",
            &["--mode", "local", "--min-score", "8"][..],
            "3\t7",
            "4=",
        ),
        (
            "GGAC",
            "GTCCAA",
            &["--free-ends", "0,2,0,0", "-k", "0"],
            "0\t4",
            "4=",
        ),
        (
            "ACG",
            "ACGT",
            &["--free-ends", "1,0,0,0", "-k", "0"],
            "1\t4",
            "3=",
        ),
        (
            "GGAC",
            "GATCC",
            &["--affine", "2,5,1", "-k", "6"],
            "0\t5",
            "3=1I1=",
        ),
        ("GGATC", "GTCC", &["--affine", "2,5,1"], "0\t4", "3=1D1="),
        (
            "GGAC",
            "GTAAAAACC",
            &["--two-piece", "15,0,3,4,1"],
            "0\t9",
            "2=5I2=",
        ),
    ] {
        let graph = format!("S\tref\t{refseq}\n");
        let reference = match refseq {
            "GGAC" => GGAC,
            "ACG" => concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/graph/acg.gfa"),
            "GGATC" => concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/tests/fixtures/graph/ggatc.gfa"
            ),
            _ => unreachable!(),
        };
        let args = [
            "graph",
            "align",
            reference,
            "-",
            "--strand",
            "both",
            "--output-format",
            "gaf",
        ];
        let data = cli(&[&args[..], options].concat(), q.as_bytes(), 0);
        let line = str::from_utf8(&data).unwrap().trim_end();
        assert!(line.contains(&format!("\t{range}\t-\t>ref\t")), "{line}");
        assert!(line.contains(&format!("\tcg:Z:{cigar}\t")), "{line}");
        replay(graph.as_bytes(), q.as_bytes(), line);
    }
    let omitted = cli(
        &[
            "graph",
            "align",
            GGAC,
            "-",
            "--mode",
            "local",
            "--strand",
            "reverse",
            "--output-format",
            "gaf",
        ],
        b"NN\n\n",
        0,
    );
    assert!(omitted.is_empty());
}

#[test]
fn gzip_stdin_and_multiple_files_preserve_order_and_global_indices() {
    let gzip_fq = [gzip(b"@q\nGTCC\n+\n!!!!\n"), gzip(b"@q\nGGAC\n+\n@@@@\n")].concat();
    for workers in ["1", "3"] {
        let args = [
            "graph",
            "align",
            GRAPH,
            READS,
            "-",
            READS,
            "--mode",
            "infix",
            "-k0",
            "--strand",
            "both",
            "--output-format",
            "jsonl",
            "-j",
            workers,
            "--batch-size",
            "3",
            "--batch-bytes",
            "5",
        ];
        let out = cli(&args, &gzip_fq, 0);
        let table = rows(&out);
        assert_eq!(table.len(), 12);
        for (i, row) in table.iter().enumerate() {
            assert_eq!(row["query_index"], i);
        }
        assert_eq!(table[5]["strand"], "-");
        assert_eq!(table[6]["strand"], "+");
        assert_eq!(table[7]["query_id"], "minus");
    }
    let snapshot = cli(
        &["graph", "convert", GRAPH, "--output-format", "snapshot"],
        b"",
        0,
    );
    let gaf = cli(
        &[
            "graph",
            "align",
            "-",
            READS,
            "--mode",
            "infix",
            "-k",
            "0",
            "--strand",
            "both",
            "--output-format",
            "gaf",
        ],
        &gzip(&snapshot),
        0,
    );
    assert_eq!(gaf, GAF);
}

#[test]
fn long_gaf_prefix_keeps_strand_order_and_indexes_even_omitted_reads() {
    // One input batch crosses 1,024 and 2,048. Every fifth query misses.
    let mut input = include_bytes!("../../../tests/fixtures/graph/strands.fa").repeat(411);
    input.extend_from_slice(b">bad\nGUCC\n>later\nGGAC\n");
    let input = gzip(&input);
    for workers in ["-j1", "-j4"] {
        let out = invoke(
            &[
                "graph",
                "align",
                GRAPH,
                "-",
                "--strand",
                "both",
                "--mode",
                "infix",
                "-k0",
                "--batch-size",
                "4096",
                "--error-format",
                "json",
                "--output-format",
                "gaf",
                workers,
            ],
            &input,
            2,
        );
        assert_eq!(out.stdout, GAF.repeat(411));
        let err: Value = serde_json::from_slice(&out.stderr).unwrap();
        assert_eq!(err["query_index"], 2055);
        assert_eq!(err["query_offset"], 1);
        assert_eq!(err["byte"], b'U');
    }
}

#[test]
fn strand_errors_are_structured_and_earlier_than_later_parse_errors() {
    for action in ["score", "align"] {
        let args = [
            "graph",
            action,
            GRAPH,
            READS,
            "-",
            "-j3",
            "--error-format",
            "json",
            "--output-format",
            "jsonl",
            "--strand",
        ];
        let bad = invoke(&[&args[..], &["auto"]].concat(), b"", 2);
        let e: Value = serde_json::from_slice(&bad.stderr).unwrap();
        assert_eq!(e["code"], "invalid_value");
        assert_eq!(e["valid_values"], json!(["forward", "reverse", "both"]));
        assert!(bad.stdout.is_empty());
        for policy in ["reverse", "both"] {
            for byte in [b'U', b'u', 0, 255] {
                let input = [
                    &b"@x\nGGAC\n+\n!!!!\n@y\nT"[..],
                    &[byte],
                    b"CC\n+\n!!!!\n@z\nAC",
                ]
                .concat();
                let out = invoke(&[&args[..], &[policy]].concat(), &input, 2);
                let e: Value = serde_json::from_slice(&out.stderr).unwrap();
                assert_eq!(e["code"], "invalid_data");
                assert_eq!(e["query_index"], 6);
                assert_eq!(e["file"], "-");
                assert_eq!(e["query_offset"], 1);
                assert_eq!(e["byte"], byte);
                assert_eq!(rows(&out.stdout).len(), 6);
            }
        }
        let out = cli(&[&args[..], &["forward"]].concat(), b"U\0\xff\n", 0);
        assert_eq!(rows(&out)[5]["strand"], "+");
    }
}
