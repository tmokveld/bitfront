use super::{cli, invoke, pairs::gzip};
use bitfront::{
    CigarFormat,
    graph::{Aligner, io::Target},
    poa::Graph,
};
use serde_json::{Value, json};
use std::{fs, path::PathBuf};

const READS: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/graph/reads.fq");
const QUERIES: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/fixtures/graph/frozen.fa"
);
const FASTQ: &[u8] = include_bytes!("../../tests/fixtures/graph/reads.fq");

struct Folder(PathBuf);

impl Folder {
    fn new(test: &str) -> Self {
        let path =
            std::env::temp_dir().join(format!("bitfront-consensus-{test}-{}", std::process::id()));
        fs::create_dir(&path).unwrap();
        Self(path)
    }

    fn path(&self, name: &str) -> String {
        self.0.join(name).into_os_string().into_string().unwrap()
    }

    fn files(&self) -> usize {
        fs::read_dir(&self.0).unwrap().count()
    }
}

impl Drop for Folder {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

fn lines(bytes: &[u8]) -> Vec<Value> {
    str::from_utf8(bytes)
        .unwrap()
        .lines()
        .map(|s| serde_json::from_str(s).unwrap())
        .collect()
}

#[test]
fn ordered_build_preserves_duplicate_reads_and_distinguishes_both_walks() {
    let dir = Folder::new("workflow");
    let msa = dir.path("alignment.fa");
    let paths = dir.path("reads.jsonl");
    let graph = dir.path("target.bfg");
    let args = [
        "consensus",
        READS,
        "--msa-out",
        &msa,
        "--paths-out",
        &paths,
        "--graph-out",
        &graph,
        "-j4",
    ];
    assert_eq!(cli(&args, b"", 0), b">consensus\nAC\n");
    assert_eq!(dir.files(), 3);
    assert_eq!(
        fs::read(&msa).unwrap(),
        b">0:r\nA-C\n>1:ins\nAGC\n>2:r\nA-C\n"
    );
    assert_eq!(
        lines(&fs::read(&paths).unwrap()),
        [
            json!({"read_index":0,"read_id":"r","path":[1,2]}),
            json!({"read_index":1,"read_id":"ins","path":[1,3,2]}),
            json!({"read_index":2,"read_id":"r","path":[1,2]}),
        ]
    );
    let mut a = Aligner::new(2, 5, 1).unwrap();
    let mut g = Graph::from_read(b"AC").unwrap();
    let added = g.add_with_path(&mut a, b"AGC").unwrap();
    assert_eq!(added.alignment.walk, [1, 2]);
    assert_eq!(added.read_path, [1, 3, 2]);
    g.add(&mut a, b"AC").unwrap();
    let mut native = Vec::new();
    g.dag().write_snapshot(&mut native).unwrap();
    assert_eq!(fs::read(&graph).unwrap(), native);
    assert_eq!(
        native.as_slice(),
        include_bytes!("../../tests/fixtures/graph/reads.bfg")
    );
    let target = Target::read_snapshot(native.as_slice()).unwrap();
    let report = cli(
        &[
            "graph",
            "align",
            &graph,
            QUERIES,
            "--output-format",
            "jsonl",
            "-j3",
        ],
        b"",
        0,
    );
    let results = lines(&report);
    assert_eq!(results.len(), 3);
    for (i, query) in [b"AC".as_slice(), b"AGC", b"TT"].into_iter().enumerate() {
        let h = a.align(query, g.dag()).unwrap();
        assert_eq!(a.align(query, target.dag()).unwrap(), h);
        let row = &results[i];
        assert_eq!(row["score"], h.score);
        assert_eq!(row["query_start"], h.query.start);
        assert_eq!(row["query_end"], h.query.end);
        assert_eq!(row["start_cut"], 0);
        assert_eq!(row["end_cut"], *h.walk.last().unwrap());
        assert_eq!(row["walk"], json!(h.walk));
        assert_eq!(row["cigar"], h.cigar(CigarFormat::Extended).to_string());
    }
}

#[test]
fn gzip_fastq_quality_values_do_not_change_support_or_graph_exports() {
    let dir = Folder::new("qualities");
    let graph = dir.path("reads.gfa");
    let msa = dir.path("rows.jsonl");
    let opts = [
        "consensus",
        "--input-format",
        "fastq",
        "--affine",
        "2,5,1",
        "--output-format",
        "json",
    ];
    let args = [
        &opts[..],
        &[
            "--msa-out",
            &msa,
            "--msa-format",
            "jsonl",
            "--graph-out",
            &graph,
            "--graph-format",
            "gfa",
        ],
    ]
    .concat();
    let summary = cli(&args, &gzip(FASTQ), 0);
    assert_eq!(
        lines(&summary),
        [
            json!({"reads":3,"columns":3,"sequence":"AC","walk":[1,2],"edge_support":[3,2,3],"total_support":8})
        ]
    );
    let changed: Vec<_> = FASTQ
        .iter()
        .map(|&b| {
            if matches!(b, b'!' | b'#' | b'I') {
                b'~'
            } else {
                b
            }
        })
        .collect();
    assert_eq!(cli(&opts, &changed, 0), summary);
    let rows = lines(&fs::read(msa).unwrap());
    assert_eq!(rows.len(), 3);
    assert_eq!(rows[0]["row"], json!([65, null, 67]));
    assert_eq!(rows[1]["row"], json!([65, 71, 67]));
    assert_eq!(rows[2]["row"], rows[0]["row"]);
    let gfa = fs::read(graph).unwrap();
    let t = Target::read_gfa(gfa.as_slice()).unwrap();
    let names: Vec<_> = t
        .paths()
        .map(|(id, path)| (id, path.collect::<Vec<_>>()))
        .collect();
    assert_eq!(
        names,
        [
            ("read0", vec!["v1", "v2"]),
            ("read1", vec!["v1", "v3", "v2"]),
            ("read2", vec!["v1", "v2"])
        ]
    );
}

#[test]
fn distinguish_no_reads_from_empty_spelling_and_binary_cells() {
    let dir = Folder::new("literals");
    let graph = dir.path("empty.bfg");
    let msa = dir.path("rows.jsonl");
    let args = ["consensus", "-", "--graph-out", &graph, "--msa-out", &msa];
    let out = invoke(&args, b"", 2);
    assert!(out.stdout.is_empty());
    assert!(
        str::from_utf8(&out.stderr)
            .unwrap()
            .contains("at least one read")
    );
    assert_eq!(dir.files(), 0);
    assert_eq!(cli(&args, b"\n", 0), b">consensus\n\n");
    assert_eq!(fs::read(&msa).unwrap(), b">0:1\n\n");
    assert_eq!(cli(&["graph","score",&graph,"-","-k0","--output-format","jsonl"],b"\n",0),
        b"{\"query_index\":0,\"query_id\":\"1\",\"query_length\":0,\"objective\":\"global\",\"status\":\"ok\",\"score\":0}\n");
    fs::remove_file(&msa).unwrap();
    let bin = dir.path("binary.bfg");
    let args = [
        "consensus",
        "--output-format",
        "json",
        "--graph-out",
        &bin,
        "--msa-out",
        &msa,
    ];
    let input = b"\xff\0-\n";
    let out = invoke(&args, input, 2);
    assert!(out.stdout.is_empty());
    assert!(
        str::from_utf8(&out.stderr)
            .unwrap()
            .contains("--msa-format jsonl")
    );
    assert_eq!(dir.files(), 1);
    let result = cli(&[&args[..], &["--msa-format", "jsonl"]].concat(), input, 0);
    let summary = &lines(&result)[0];
    assert_eq!(summary["sequence"], Value::Null);
    assert_eq!(summary["sequence_hex"], "ff002d");
    assert_eq!(
        lines(&fs::read(msa).unwrap())[0]["row"],
        json!([255, 0, 45])
    );
    let wire = fs::read(bin).unwrap();
    let t = Target::read(wire.as_slice()).unwrap();
    assert_eq!(
        Aligner::new(2, 5, 1).unwrap().score(&input[..3], t.dag()),
        Ok(0)
    );
}

#[test]
fn rejected_exports_leave_no_partial_files() {
    let dir = Folder::new("errors");
    let graph = dir.path("graph.gfa");
    let msa = dir.path("msa.fa");
    let paths = dir.path("paths.jsonl");
    let args = [
        "consensus",
        "--msa-out",
        &msa,
        "--paths-out",
        &paths,
        "--graph-out",
        &graph,
    ];
    let gfa = [&args[..], &["--graph-format", "gfa"]].concat();
    let text = [&args[..], &["--input-format", "text"]].concat();
    for (opts, input, reason) in [
        (
            &args[..],
            b"@x\nAC\n+\n!!\n@y\nAGC\n+\n##\n".as_slice(),
            "quality",
        ),
        (&gfa, b"AC\n\n", "snapshot"),
        (&gfa, b"AC\nC\n", "snapshot"),
        (&args, b"AC\nA-C\n", "--msa-format jsonl"),
        (&text, b">A\n", "--msa-format jsonl"),
        (&args, b"A\rB\n", "--msa-format jsonl"),
    ] {
        let out = invoke(opts, input, 2);
        assert!(
            str::from_utf8(&out.stderr).unwrap().contains(reason),
            "{out:?}"
        );
        assert!(out.stdout.is_empty());
        assert_eq!(dir.files(), 0);
    }
    let out = invoke(
        &["consensus", "--paths-out", &paths, "--input-format", "text"],
        b">a\n",
        2,
    );
    assert!(out.stdout.is_empty());
    assert_eq!(dir.files(), 0);
}

#[test]
fn consensus_input_errors_give_a_read_index_and_file() {
    let out = invoke(
        &["consensus", "--error-format", "json"],
        b"@x\nAC\n+\n!!\n@y\nT\n+\n",
        2,
    );
    let err: Value = serde_json::from_slice(&out.stderr).unwrap();
    assert_eq!(err["code"], "invalid_data");
    assert_eq!(err["file"], "-");
    assert_eq!(err["read_index"], 1);
    assert!(out.stdout.is_empty());
}

#[test]
fn invalid_paths_and_options_fail_before_decoding_the_first_read() {
    let dir = Folder::new("paths");
    let input = dir.path("existing.fa");
    fs::write(&input, FASTQ).unwrap();
    let new = dir.path("file");
    let alias = dir.path("./file");
    let missing = dir.path("missing/child");
    for options in [
        &["--graph-out", &input][..],
        &["--paths-out", &new, "--msa-out", &alias],
        &["--msa-out", &new, "--graph-out", &missing],
        &["--paths-out", "-"],
        &["--graph-format", "gfa"],
        &["--msa-format", "fasta"],
        &["--affine", "0,5,1"],
        &["--two-piece", "1,0,2,1,3"],
    ] {
        let args = [&["consensus", "--error-format", "json"][..], options].concat();
        let out = invoke(&args, b"@bad\n", 2);
        assert!(out.stdout.is_empty(), "{args:?}");
        let e: Value = serde_json::from_slice(&out.stderr).unwrap();
        assert!(!e["message"].as_str().unwrap().contains("FASTQ"), "{e}");
        assert_eq!(dir.files(), 1);
        assert_eq!(fs::read(&input).unwrap(), FASTQ);
    }
    let out = invoke(&["consensus", &input, "--graph-out", &input], b"", 2);
    assert!(out.stdout.is_empty());
    assert_eq!(fs::read(&input).unwrap(), FASTQ);
    #[cfg(unix)]
    {
        let link = dir.path("symlink");
        std::os::unix::fs::symlink(&new, &link).unwrap();
        let out = invoke(&["consensus", &input, "--graph-out", &link], b"", 2);
        assert!(out.stdout.is_empty());
        assert_eq!(dir.files(), 2);
        assert!(fs::symlink_metadata(link).unwrap().is_symlink());
    }
}

#[cfg(unix)]
#[test]
fn stdout_failure_keeps_all_side_files_unpublished() {
    use std::process::Command;
    let dir = Folder::new("stdout");
    let graph = dir.path("target");
    let out = Command::new(env!("CARGO_BIN_EXE_bitfront"))
        .args(["consensus", READS, "--graph-out", &graph])
        .stdout(fs::File::open(READS).unwrap())
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(2));
    assert_eq!(dir.files(), 0);
}

#[test]
fn choose_method_without_changing_the_graph_or_output_fields() {
    let reads = b"A\nA\nA\nBCD\nBCD\n";
    let dir = Folder::new("methods");
    let a = json!({"reads":5,"columns":3,"sequence":"A","walk":[1],"edge_support":[3,3],"total_support":6});
    let bcd = json!({"reads":5,"columns":3,"sequence":"BCD","walk":[2,3,4],"edge_support":[2,2,2,2],"total_support":8});
    let mut first = None;
    for (i, (extra, want)) in [
        (&[][..], &a),
        (&["--method", "incoming", "-j3"][..], &a),
        (&["--method", "heaviest_path"][..], &bcd),
        (&["--method", "weighted"][..], &bcd),
        (&["--method", "robust"][..], &a),
        (
            &[
                "--method",
                "weighted",
                "--edge-weight",
                "0",
                "--node-weight",
                "1",
            ][..],
            &bcd,
        ),
        (&["--method", "weighted", "--min-edge-support", "3"][..], &a),
        (&["--method", "weighted", "--edge-weight", "-1"][..], &a),
        (
            &["--method", "weighted", "--edge-weight=-9223372036854775808"][..],
            &a,
        ),
    ]
    .into_iter()
    .enumerate()
    {
        let graph = dir.path(&format!("g{i}"));
        let paths = dir.path(&format!("p{i}"));
        let msa = dir.path(&format!("m{i}"));
        let flags = [
            "consensus",
            "--output-format",
            "json",
            "--graph-out",
            &graph,
            "--paths-out",
            &paths,
            "--msa-out",
            &msa,
        ];
        let out = cli(&[&flags[..], extra].concat(), reads, 0);
        assert_eq!(lines(&out), std::slice::from_ref(want));
        let side = [graph, paths, msa].map(|p| fs::read(p).unwrap());
        assert_eq!(&side, first.get_or_insert_with(|| side.clone()));
    }
    let out = cli(&["consensus", "--method", "heaviest_path"], reads, 0);
    assert_eq!(out, b">consensus\nBCD\n");
    let paths = dir.path("filtered");
    let out = invoke(
        &[
            "consensus",
            "--method",
            "weighted",
            "--min-edge-support",
            "4",
            "--paths-out",
            &paths,
            "--error-format",
            "json",
        ],
        reads,
        2,
    );
    assert!(out.stdout.is_empty());
    assert!(
        str::from_utf8(&out.stderr)
            .unwrap()
            .contains("no complete path")
    );
    assert!(!std::path::Path::new(&paths).exists());
}

#[test]
fn validate_method_settings_before_input() {
    for opts in [
        &["--edge-weight", "1"][..],
        &["--method", "incoming", "--node-weight", "0"],
        &["--method", "heaviest_path", "--min-edge-support", "0"],
        &["--method", "weighted", "--edge-weight", "0.5"],
        &[
            "--method",
            "weighted",
            "--node-weight",
            "9223372036854775808",
        ],
        &["--method", "weighted", "--min-edge-support", "-1"],
        &["--method", "robust", "--edge-weight", "1"],
        &["--method", "custom"],
        &["--method", "weighted", "--method", "incoming"],
    ] {
        let out = invoke(&[&["consensus"][..], opts].concat(), b"@bad\n", 2);
        assert!(out.stdout.is_empty());
        assert!(!str::from_utf8(&out.stderr).unwrap().contains("quality"));
    }
    let schema: Value = serde_json::from_slice(&cli(&["schema", "consensus"], b"", 0)).unwrap();
    let options = &schema["commands"]["consensus"]["options"];
    assert_eq!(
        options["--method"]["choices"],
        json!(["incoming", "heaviest_path", "weighted", "robust"])
    );
    assert_eq!(options["--method"]["default"], "incoming");
    for (option, default) in [
        ("--edge-weight", 1),
        ("--node-weight", 0),
        ("--min-edge-support", 0),
    ] {
        let arg = &options[option];
        assert_eq!(arg["kind"], "integer");
        assert_eq!(arg["requires_value"], json!({"--method":"weighted"}));
        assert_eq!(arg["default"], default.to_string());
        if option != "--min-edge-support" {
            assert_eq!(arg["minimum"], i64::MIN);
            assert_eq!(arg["maximum"], i64::MAX);
        } else {
            assert_eq!(arg["minimum"], 0);
        }
    }
}

#[test]
fn robust_is_explicit_and_limits_leave_no_exports() {
    let reads = b"AAA\nAA\nAAAA\n";
    assert_eq!(cli(&["consensus"], reads, 0), b">consensus\nAAAA\n");
    let args = ["consensus", "--method", "robust", "--output-format", "json"];
    let got = cli(&args, reads, 0);
    assert_eq!(lines(&got), [json!({
        "reads": 3, "columns": 4, "sequence": "AAA", "walk": [1,2,3],
        "edge_support": [1,2,3,3], "total_support": 9,
    })]);
    let dir = Folder::new("robust-limit");
    let options = [
        "--graph-out", &dir.path("graph"),
        "--msa-out", &dir.path("msa"),
        "--paths-out", &dir.path("paths"),
    ];
    let failure = invoke(&[&args[..], &options].concat(), &b"A\n".repeat(513), 2);
    assert!(failure.stdout.is_empty());
    assert!(str::from_utf8(&failure.stderr).unwrap().contains("512 reads"));
    assert_eq!(dir.files(), 0);
}

#[test]
fn estimate_only_returns_bytes_and_read_count() {
    let args = [
        "estimate",
        "--output-format",
        "json",
        "--input-format",
        "text",
    ];
    for (input, reads, word) in [
        (b"AA\nAB\nBC\nCC\n".as_slice(), 4, "AC"),
        (b"\n", 1, ""),
        (b"\nAA\n", 2, "AA"),
        (b"A\nB\n", 2, "A"),
        (b"B\nA\n", 2, "B"),
        (b"A\nB\nB\n", 3, "B"),
        (b">a\0-\r\r\n", 1, ">a\0-\r"),
        ("安\n".as_bytes(), 1, "安"),
    ] {
        let bytes = cli(&args, input, 0);
        assert_eq!(lines(&bytes), [json!({"reads":reads, "sequence":word})]);
    }
    assert_eq!(
        lines(&cli(&args, &gzip(b"\x1f\x8b\xff-\0\r\r\n"), 0)),
        [json!({"reads":1, "sequence":null, "sequence_hex":"1f8bff2d000d"})]
    );
    for input in [b">A\n".as_slice(), b"A\rB\n"] {
        let fail = invoke(&["estimate", "--input-format", "text"], input, 2);
        assert!(fail.stdout.is_empty());
        assert!(
            str::from_utf8(&fail.stderr)
                .unwrap()
                .contains("--output-format json")
        );
    }
    let fasta = b">r\nA\nA\n>r\nAB\n>a\nBC\n>b\nCC\n";
    assert_eq!(cli(&["estimate"], &gzip(fasta), 0), b">estimate\nAC\n");
    assert_eq!(cli(&["estimate"], b"\n\n", 0), b">estimate\n\n");
    for (price, [m, o, e]) in [
        ("2,5,1", [2, 5, 1]),
        ("1,0,1", [1, 0, 1]),
        ("3,2,1", [3, 2, 1]),
    ] {
        let g =
            Graph::from_reads(["AC", "AGC", "AC"], &mut Aligner::new(m, o, e).unwrap()).unwrap();
        let bytes = cli(
            &["estimate", "--affine", price, "--output-format", "json"],
            FASTQ,
            0,
        );
        assert_eq!(
            lines(&bytes),
            [
                json!({"reads":3, "sequence":str::from_utf8(&g.estimate_template().unwrap()).unwrap()})
            ]
        );
    }
}

#[test]
fn estimate_rejects_walk_flags_and_oversized_input_before_output() {
    for option in [
        "--method",
        "--node-weight",
        "--edge-weight",
        "--min-edge-support",
        "--msa-out",
        "--msa-format",
        "--graph-out",
        "--graph-format",
        "--paths-out",
    ] {
        let out = invoke(&["estimate", option, "1"], b"@bad\n", 2);
        assert!(out.stdout.is_empty());
        assert!(str::from_utf8(&out.stderr).unwrap().contains(option));
    }
    let mut row = vec![b'A'; 16_384];
    row.push(b'\n');
    for input in [
        vec![],
        vec![b'\n'; 513],
        vec![b'A'; 18_433],
        row.repeat(9),
        b"@bad\n".to_vec(),
    ] {
        assert!(invoke(&["estimate"], &input, 2).stdout.is_empty());
    }
    for price in ["1,0,0", "2,1", "1,2,3,4,5"] {
        assert!(
            invoke(&["estimate", "--affine", price], b"A\n", 2)
                .stdout
                .is_empty()
        );
    }
    // Keep headers bounded, including for compressed streams, without
    // treating the end of the budget as EOF.
    let mut input = vec![b'a'; 4 * 1024 * 1024 - 3];
    input[0] = b'>';
    input.extend_from_slice(b"\nA\n");
    assert_eq!(cli(&["estimate"], &gzip(&input), 0), b">estimate\nA\n");
    input.push(b'B');
    let out = invoke(&["estimate"], &gzip(&input), 2);
    assert!(out.stdout.is_empty());
    assert!(
        str::from_utf8(&out.stderr)
            .unwrap()
            .contains("decoded input exceeds")
    );
}

#[test]
fn diverse_order_retains_ids_alignment_paths_and_exports() {
    use bitfront::poa::{ConsensusMethod::Robust, TemplateReads};
    let dir = Folder::new("diverse");
    let msa = dir.path("rows.jsonl");
    let paths = dir.path("paths.jsonl");
    let graph = dir.path("reads.gfa");
    let data = b">dup\nQAACZ\n>second\nQABCCZ\n>other\nQCABCZ\n>copy\nQAACZ\n>dup\nQCABZ\n";
    let reads = ["QAACZ", "QABCCZ", "QCABCZ", "QAACZ", "QCABZ"];
    let ids = ["dup", "second", "other", "copy", "dup"];
    let mut batch = TemplateReads::default();
    for read in reads {
        batch.push(read.as_bytes()).unwrap();
    }
    let g = batch.build_diverse(&mut Aligner::new(2, 2, 1).unwrap()).unwrap();
    let full = cli(
        &[
            "consensus", "--order", "diverse", "--affine", "2,2,1", "--method", "robust",
            "--output-format", "json", "--msa-out", &msa, "--msa-format", "jsonl",
            "--paths-out", &paths, "--graph-out", &graph, "--graph-format", "gfa",
        ],
        &gzip(data),
        0,
    );
    let c = g.consensus_with(Robust).unwrap();
    let row = &lines(&full)[0];
    assert_eq!(row["reads"], reads.len());
    assert_eq!(row["walk"], json!(c.walk));
    assert_eq!(row["edge_support"], json!(c.edge_support));
    assert_eq!(row["total_support"], c.total_support as u64);
    let paths = lines(&fs::read(paths).unwrap());
    let aligned = lines(&fs::read(msa).unwrap());
    assert_eq!((paths.len(), aligned.len()), (reads.len(), reads.len()));
    for (i, (p, cells)) in g.paths().zip(g.msa()).enumerate() {
        let cells = cells.collect::<Vec<_>>();
        assert_eq!(paths[i], json!({"read_index":i, "read_id":ids[i], "path":p}));
        assert_eq!(aligned[i], json!({"read_index":i, "read_id":ids[i], "row":cells}));
        assert!(cells.into_iter().flatten().eq(reads[i].bytes()));
    }
    assert_eq!(paths[0]["path"], paths[3]["path"]);
    let mut expected = Vec::new();
    g.write_gfa(&mut expected).unwrap();
    assert_eq!(fs::read(graph).unwrap(), expected);
    let word = cli(&["estimate", "--order", "diverse", "--affine", "2,2,1"], data, 0);
    assert_eq!(word, [b">estimate\n".as_slice(), &g.estimate_template().unwrap(), b"\n"].concat());
    assert_eq!(dir.files(), 3);
}

#[test]
fn construction_order_is_explicit_and_separate_from_walk_selection() {
    let data = b"AAC\nABCC\nCABC\n";
    for op in ["consensus", "estimate"] {
        let old = cli(&[op, "--output-format", "json"], data, 0);
        assert_eq!(old, cli(&[op, "--order", "input", "--output-format", "json"], data, 0));
        assert!(invoke(&[op, "--order", "typo"], data, 2).stdout.is_empty());
        for input in [&b""[..], &b"\n".repeat(513), &b"X".repeat(18433)] {
            assert!(invoke(&[op, "--order", "diverse"], input, 2).stdout.is_empty());
        }
    }
    let reported = cli(
        &["consensus", "--order", "diverse", "--affine", "2,2,1", "--method", "robust", "--output-format", "json"],
        data, 0,
    );
    assert_eq!(lines(&reported)[0], json!({"reads":3, "columns":5, "sequence":"ABC",
        "walk":[1,7,4], "edge_support":[2,1,1,3], "total_support":7}));
    assert_eq!(cli(&["consensus", "--order", "diverse", "--affine", "2,2,1"], data, 0),
               b">consensus\nABCC\n");
    assert_eq!(cli(&["consensus", "--order", "input"], &b"\n".repeat(513), 0),
               b">consensus\n\n");
    let dir = Folder::new("batch-failure");
    let path = dir.path("paths.jsonl");
    // This graph contains an internal start. A failed GFA must leave
    // all the requested exports unpublished, even after a successful build.
    let graph = dir.path("bad.gfa");
    let result = invoke(&["consensus", "--order", "diverse", "--affine", "2,2,1", "--paths-out", &path,
                          "--graph-out", &graph, "--graph-format", "gfa"],
                        b"AAC\nABCC\nCABC\nAAC\nCAB\n", 2);
    assert!(str::from_utf8(&result.stderr).unwrap().contains("internal start"));
    assert!(result.stdout.is_empty());
    assert_eq!(dir.files(), 0);
    let huge = format!("1,{},1", usize::MAX);
    for input in [&b"\nAA\n"[..], &b"\n".repeat(513)] {
        let out = invoke(&["consensus", "--order", "diverse", "--affine", &huge, "--paths-out", &path], input, 2);
        assert!(out.stdout.is_empty());
        assert_eq!(dir.files(), 0);
    }
}

#[test]
fn fitting_workers_preserve_estimates_and_supported_output() {
    let mut bytes = Vec::new();
    for k in 0..13 {
        let mut r = b"0120133021".repeat(17);
        r.remove(11 * k);
        r[5 * k] = b'0';
        if k % 3 != 0 {
            r.insert(3 * k, b'1');
        }
        bytes.extend(r);
        bytes.push(b'\n');
    }
    for cmd in [
        &["estimate"][..],
        &["consensus", "--method", "robust"],
        &["consensus"],
    ] {
        for order in ["input", "diverse"] {
            let opts = ["--output-format", "json", "--order", order, "--affine", "2,2,1"];
            let args = [cmd, &opts].concat();
            let expected = cli(&args, &bytes, 0);
            for n in ["1", "3", "16"] {
                let threaded = [&args[..], &["-j", n]].concat();
                assert_eq!(cli(&threaded, &bytes, 0), expected);
            }
            assert!(invoke(&[cmd, &["-j", "0"]].concat(), &bytes, 2).stdout.is_empty());
        }
    }
    for cmd in [&["estimate"][..], &["consensus", "--method", "robust"]] {
        let args = [cmd, &["--threads", "4"]].concat();
        let out = invoke(&args, &b"A\n".repeat(513), 2);
        assert!(out.stdout.is_empty());
        assert!(str::from_utf8(&out.stderr).unwrap().contains("512 reads"));
    }
}
