mod conformance;
mod consensus;
mod diagnostic;
mod graph;
mod jsonl;
mod pairs;
mod reports;
mod schema;
mod skill;

use flate2::{Compression, write::GzEncoder};
use owo_colors::Style;
use std::fs;
use std::io::{ErrorKind, Write};
use std::process::{Command, Stdio};

fn invoke(args: &[&str], input: &[u8], status: i32) -> std::process::Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_bitfront"))
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let write = child.stdin.take().unwrap().write_all(input);
    let out = child.wait_with_output().unwrap();
    assert_eq!(
        out.status.code(),
        Some(status),
        "{args:?}: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    // An expected rejection can close stdin before the parent finishes writing.
    if let Err(err) = write {
        assert!(
            status == 2 && err.kind() == ErrorKind::BrokenPipe,
            "{args:?}: {err}"
        );
    }
    out
}

fn cli(args: &[&str], input: &[u8], status: i32) -> Vec<u8> {
    let out = invoke(&[&["--no-stats"], args].concat(), input, status);
    if status == 2 {
        assert!(!out.stderr.is_empty());
        out.stderr
    } else if args[0] == "grep" {
        assert!(out.stdout.is_empty());
        out.stderr
    } else {
        assert!(out.stderr.is_empty(), "{}", String::from_utf8_lossy(&out.stderr));
        out.stdout
    }
}

#[test]
fn pairwise_paths_exclude_free_flanks_and_keep_original_coordinates() {
    for (mode, target, start) in [
        ("global", "ACGATAC", 0),
        ("prefix", "ACGATACzz", 0),
        ("suffix", "zzACGATAC", 2),
        ("infix", "zzACGATACzz", 2),
    ] {
        let args = ["--mode", mode, "ACGTAC", target];
        let hit = invoke(&[&["align", "--output-format", "tsv", "-k", "1"][..], &args].concat(), b"", 0);
        assert!(hit.stderr.is_empty());
        let end = start + 7;
        assert_eq!(
            hit.stdout,
            format!("score\tquery_start\tquery_end\ttarget_start\ttarget_end\tcigar\n1\t0\t6\t{start}\t{end}\t3=1D3=\n").as_bytes()
        );
        assert_eq!(cli(&[&["distance"][..], &args].concat(), b"", 0), b"1\n");
        for command in ["align", "distance"] {
            assert!(cli(&[&[command, "-k", "0"][..], &args].concat(), b"", 1).is_empty());
        }
    }
}

#[test]
fn local_similarity_and_cutoffs_cover_both_clipped_ranges() {
    let args = ["--mode", "local", "xxABCDEFy", "zABC!DEFww"];
    assert_eq!(
        cli(&[&["align", "--output-format", "json", "--min-score", "10"][..], &args].concat(), b"", 0),
        b"{\"score\":10,\"query_start\":2,\"query_end\":8,\"target_start\":1,\"target_end\":8,\"cigar\":\"3=1D3=\"}\n"
    );
    assert_eq!(cli(&[&["align", "--score-only"][..], &args].concat(), b"", 0), b"10\n");
    assert!(cli(&[&["distance", "--min-score", "11"][..], &args].concat(), b"", 1).is_empty());
    assert_eq!(
        cli(&["align", "--mode", "local", "--output-format", "tsv", "A", "B"], b"", 0),
        b"score\tquery_start\tquery_end\ttarget_start\ttarget_end\tcigar\n0\t0\t0\t0\t0\t\n"
    );
}

#[test]
fn affine_gaps_use_the_cheaper_whole_piece_and_count_the_first_extension() {
    assert_eq!(cli(&["distance", "--affine", "2,3,1", "-k", "4", "ACGTAC", "ACGATAC"], b"", 0), b"4\n");
    assert!(cli(&["align", "--affine", "2,3,1", "-k", "3", "ACGTAC", "ACGATAC"], b"", 1).is_empty());
    assert_eq!(
        cli(&["align", "--free-ends", "2,0,0,2", "--affine", "2,3,1", "TTACGT", "ACGTAA", "--output-format", "cigar"], b"", 0),
        b"4=\n"
    );
    let dual = ["--two-piece", "4,1,3,4,1", "AAAAAAAAZZZZZZZZ", "AAAAAAAABBBZZZZZZZZ"];
    assert_eq!(cli(&[&["distance"][..], &dual].concat(), b"", 0), b"7\n");
    let local = [&["--mode", "local", "--match", "3"][..], &dual].concat();
    assert_eq!(cli(&[&["align", "--output-format", "score"][..], &local].concat(), b"", 0), b"41\n");
    assert_eq!(
        cli(&[&["align", "--min-score", "41", "--output-format", "cigar"][..], &local].concat(), b"", 0),
        b"8=3D8=\n"
    );
}

#[test]
fn pretty_pairs_wrap_before_escapes_and_preserve_gap_columns() {
    let hit = invoke(&["align", "ACGTAC", "ACGATAC"], b"", 0);
    assert!(hit.stderr.is_empty());
    assert_eq!(hit.stdout, b"score=1  query=0..6  target=0..7  cigar=3=1D3=\n\nquery   ACG-TAC\n        ||| |||\ntarget  ACGATAC\n");
    let s = "A".repeat(71);
    let out = cli(&["align", &format!("{s}\tX"), &format!("{s}BX")], b"", 0);
    assert!(out.ends_with(b"\n\nquery   \\x09X\n        .   |\ntarget  B   X\n"));
    assert_eq!(cli(&["align", "--output-format", "cigar", "abc", ""], b"", 0), b"3I\n");
    assert_eq!(cli(&["distance", "a", "A"], b"", 0), b"1\n");
}

#[test]
fn pair_colors_highlight_edits_without_leaking_into_structured_output() {
    let args = ["align", "--color", "always", "ACGTAC", "ACGATAC"];
    let out = cli(&args, b"", 0);
    let pretty = std::str::from_utf8(&out).unwrap();
    let bold = Style::new().bold();
    for gap in ["-", "A"] {
        assert!(pretty.contains(&format!(
            "{}{}{}",
            bold.green().style("ACG"),
            bold.cyan().style(gap),
            bold.green().style("TAC")
        )));
    }
    for format in ["tsv", "json", "cigar", "score"] {
        let out = cli(&[&args[..], &["--output-format", format]].concat(), b"", 0);
        let plain = cli(&["align", "--color", "never", "--output-format", format, "ACGTAC", "ACGATAC"], b"", 0);
        assert_eq!(out, plain);
        assert!(!out.contains(&0x1b));
    }
}

#[test]
fn invalid_pair_scoring_is_not_a_cutoff_miss() {
    for options in [
        &["--affine", "2,1"][..],
        &["--affine", "2,1,0"],
        &["--two-piece", "1,2,3,4,5,6"],
        &["--affine", "1,0,1", "--two-piece", "2,0,1,2,3"],
        &["--mode", "local", "-k", "1"],
        &["--mode", "local", "--match", "0"],
        &["--mode", "prefix", "--min-score", "1"],
        &["--free-ends", "0,0,1,0"],
        &["--free-ends", "5,0,0,0", "--affine", "1,0,1"],
        &["--score-only", "--output-format", "json"],
    ] {
        let result = invoke(&[&["align", "A", "C"][..], options].concat(), b"", 2);
        assert!(result.stdout.is_empty() && !result.stderr.is_empty());
    }
}

#[test]
fn local_minima_and_best_do_not_lose_a_later_or_overlapping_hit() {
    let t = b"xxxaxaxxxababa\n";
    let hits = cli(&["search", "-p", "aba", "-k", "1"], t, 0);
    let tsv = String::from_utf8(hits).unwrap();
    let rows: Vec<_> = tsv.lines().skip(1).collect();
    assert_eq!(
        rows,
        [
            "pattern\t1\t1\t+\t3\t6\taxa\t1=1X1=\t0\t3\taba",
            "pattern\t1\t0\t+\t9\t12\taba\t3=\t0\t3\taba",
            "pattern\t1\t0\t+\t11\t14\taba\t3=\t0\t3\taba",
        ]
    );
    assert_eq!(
        cli(
            &["grep", "-p", "aba", "-k", "1", "--best", "-C", "1"],
            b"axaxabaz",
            0
        ),
        b"1:4-7 + pattern cost=0 3=  x[aba]z\n"
    );
    assert_eq!(
        cli(&["grep", "-p", "aa"], b"aaaa", 0),
        b"1:2-4 + pattern cost=0 2=  aa[aa]\n"
    );
}

#[test]
fn all_ends_agree_with_scalar_dp_across_search_partitions() {
    let q = b"abcdefgh";
    let mut text = vec![b'!'; 520];
    text[28..37].copy_from_slice(b"abcdZefgh");
    text[252..259].copy_from_slice(b"abcefgh");
    text[259..267].copy_from_slice(q);
    text[512..].copy_from_slice(q);
    let mut row: Vec<usize> = (0..=q.len()).collect();
    let mut want = Vec::new();
    for (j, &b) in text.iter().enumerate() {
        let mut prev = 0;
        for (i, &a) in q.iter().enumerate() {
            let old = row[i + 1];
            row[i + 1] = (prev + usize::from(a != b)).min(1 + old.min(row[i]));
            prev = old;
        }
        if row[q.len()] <= 2 {
            want.push((j + 1, row[q.len()]));
        }
    }
    let out = cli(&["search", "--all", "-p", "abcdefgh", "-k", "2"], &text, 0);
    let tsv = String::from_utf8(out).unwrap();
    let got: Vec<_> = tsv
        .lines()
        .skip(1)
        .map(|line| {
            let fields: Vec<_> = line.split('\t').collect();
            let start: usize = fields[4].parse().unwrap();
            let end: usize = fields[5].parse().unwrap();
            let score: usize = fields[2].parse().unwrap();
            assert_eq!(fields[6].as_bytes(), &text[start..end]);
            assert_eq!(bitfront::distance(q, &text[start..end]).unwrap(), score);
            (end, score)
        })
        .collect();
    assert_eq!(got, want);
}

#[test]
fn sequence_strands_share_original_coordinates_but_never_join_records() {
    let t = b">r1 description\nccg\ntTaa\n>r2\nC\n";
    let hits = cli(&["search", "-p", "aac", "-"], t, 0);
    let tsv = String::from_utf8(hits).unwrap();
    assert_eq!(
        tsv.lines().skip(1).collect::<Vec<_>>(),
        ["pattern\tr1\t0\t-\t2\t5\tAAC\t3=\t0\t3\tAAC"]
    );
    assert_eq!(cli(&["filter", "-p", "AAC", "--no-rc"], t, 1), b"");
    let best = cli(&["search", "-p", "AAC", "--best", "-k", "1"], b">r\nAAAGTT\n", 0);
    assert!(best.ends_with(b"pattern\tr\t0\t-\t3\t6\tAAC\t3=\t0\t3\tAAC\n"));
    let sam = cli(&["search", "-p", "AAC", "--sam"], t, 0);
    assert!(sam.ends_with(b"pattern\tr1\t0\t-\t2\t5\tGTT\t3=\t0\t3\tAAC\n"));
    assert_eq!(cli(&["filter", "-p", "AAN"], b">r\nAAC\n", 0), b">r\nAAC\n");
    assert_eq!(
        cli(&["filter", "-p", "AAN", "-a", "literal"], b">r\nAAC\n", 1),
        b""
    );
}

#[test]
fn paired_filter_rejects_n_rich_hits_and_finds_reverse_only_records() {
    let pad = "C".repeat(400);
    let masked = format!(">masked\n{pad}TCGTCAAGTTNCGTGCATTAGGT\n");
    let ambiguous = format!(">ambiguous\n{pad}YCGTCAAGTTCCGTGCATTAGGT\n");
    let exact = format!(">exact\n{pad}TCGTCAAGTTCCGTGCATTAGGT\n");
    let input = format!("{masked}{ambiguous}{exact}");
    let args = [
        "filter",
        "-p",
        "ACCTAATGCACGGAACTTGACGA",
        "-k",
        "3",
        "--max-n-frac",
        "0",
    ];
    assert_eq!(
        cli(&args, input.as_bytes(), 0),
        format!("{ambiguous}{exact}").as_bytes()
    );
    assert_eq!(cli(&[&args[..], &["--no-rc"]].concat(), input.as_bytes(), 1), b"");
}

#[test]
fn filter_preserves_wrapped_fastq_and_decodes_concatenated_gzip() {
    let one = b"@a comment\r\naA\r\nCc\r\n+a\r\n@@\r\n++\r\n";
    let two = b"@b\nTTTT\n+\n####";
    let mut compressed = Vec::new();
    for record in [one.as_slice(), two] {
        let mut encoder = GzEncoder::new(&mut compressed, Compression::fast());
        encoder.write_all(record).unwrap();
        encoder.finish().unwrap();
    }
    assert_eq!(cli(&["filter", "-p", "AAC", "-p", "ACC"], &compressed, 0), one);
    assert_eq!(cli(&["filter", "-p", "AAC", "-v"], &compressed, 0), two);
}

#[test]
fn text_modes_preserve_input_and_escape_tsv_fields() {
    let data = b"@Hello\r\n>xx\nHELLO";
    assert_eq!(cli(&["agrep", "hallo", "1", "-i"], data, 0), b"@Hello\r\nHELLO");
    assert_eq!(
        cli(&["filter", "-p", "HELLO", "--input-format", "text"], data, 0),
        b"HELLO"
    );
    let rows = cli(&["search", "-p", "a\tb", "-i"], b"A\tb", 0);
    assert!(rows.ends_with(b"pattern\t1\t0\t+\t0\t3\tA\\x09b\t3=\t0\t3\tA\\x09B\n"));
}

#[test]
fn named_patterns_files_and_existing_outputs() {
    let dir = std::env::temp_dir().join(format!("bitfront-cli-{}", std::process::id()));
    fs::create_dir(&dir).unwrap();
    let patterns = dir.join("patterns.fa");
    let input = dir.join("input.txt");
    let output = dir.join("hits.tsv");
    fs::write(&patterns, b">first\nhe\nllo\n>second\nbye\n").unwrap();
    fs::write(&input, b"hello\n").unwrap();
    let (p, t, out) = (
        patterns.to_str().unwrap(),
        input.to_str().unwrap(),
        output.to_str().unwrap(),
    );
    // A missing input must not spring into existence as our own output.
    cli(&["filter", "-p", "hello", "-o", out, t, out], b"", 2);
    assert!(!output.exists());
    cli(&["search", "-p", "hello", "--matches", out, out], b"", 2);
    assert!(!output.exists());
    cli(&["search", "-f", p, "--matches", out, t, "-"], b"bye\n", 0);
    let results = fs::read_to_string(&output).unwrap();
    let file_id = t.replace('\\', "\\x5c");
    assert!(results.contains(&format!("first\t{file_id}:1\t0\t+\t0\t5\thello\t5=")));
    assert!(results.contains("second\t-:1\t0\t+\t0\t3\tbye\t3="));
    assert_eq!(cli(&["filter", "-l", "-", t], b"other\nhello\n", 0), b"hello\n");
    cli(&["filter", "-p", "hello", "-o", t, t], b"", 2);
    assert_eq!(fs::read(&input).unwrap(), b"hello\n");
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn copied_records_remain_separate_across_unterminated_files() {
    let file = std::env::temp_dir().join(format!("bitfront-join-{}", std::process::id()));
    let path = file.to_str().unwrap();
    for (record, separator) in [
        (b"A\r".as_slice(), b"\r\n".as_slice()),
        (b">a\nA", b"\n"),
        (b"@a\nAA\n+\n@\r", b"\r\n"),
        (b"@a\nA\n+\n!\n", b""),
    ] {
        fs::write(&file, record).unwrap();
        // No selected lines on stdin: don't add a separator at a file
        // boundary until the next record actually needs one.
        let args = ["filter", "-j", "2", "-p", "A", path, "-"];
        assert_eq!(cli(&args, b"skip\n", 0), record);
        let both = cli(&[&args[..], &[path]].concat(), b"skip\n", 0);
        assert_eq!(both, [record, separator, record].concat());
    }
    fs::remove_file(file).unwrap();
}

#[test]
fn mixed_panels_match_independent_strands_and_original_pattern_order() {
    let qs = [
        "ACCTAATGCACGGAACTTGACGA",
        "ACGT",
        "TTTT",
        "ACCTAATGCACGGAACTTGACGT",
        "ACCTAATGCACGGAACTTGACGA",
        "ACGN",
        "ACGR",
        "TAC",
        "UACG",
    ];
    let input = b">a\nTCGTCAAGTTCCGTGCATTAGGTNNACCTAATGCACGGAACTTGACGA\n>b\nacgnacgtgtttt\n";
    let mut patterns = Vec::new();
    for q in qs {
        patterns.extend(["-p", q]);
    }
    for mode in [&[][..], &["--all"], &["--best", "--sam"]] {
        let base = [&["search", "-k", "1", "--max-n-frac", "0.2", "-j", "1"][..], mode].concat();
        let mut records = [Vec::new(), Vec::new()];
        for (i, q) in qs.iter().enumerate() {
            let single = [&base[..], &["-p", q]].concat();
            let rows = String::from_utf8(cli(&single, input, 0)).unwrap();
            for line in rows.lines().skip(1) {
                let (_, rest) = line.split_once('\t').unwrap();
                records[usize::from(rest.starts_with("b\t"))].push(format!("pattern{}\t{rest}", i + 1));
            }
        }
        let all = String::from_utf8(cli(&[base, patterns.clone()].concat(), input, 0)).unwrap();
        assert_eq!(
            all.lines().skip(1).collect::<Vec<_>>(),
            records.concat(),
            "{mode:?}"
        );
    }
}

#[test]
fn multiple_fastq_batches_keep_file_order_and_filter_records_only_once() {
    let mut input = Vec::new();
    let mut selected = Vec::new();
    let mut excluded = Vec::new();
    for i in 0..8400 {
        let hit = i % 19 == 0 || matches!(i, 4095 | 4096 | 8191 | 8192);
        let seq = if hit { "ttAGTc" } else { "cccccc" };
        let raw = format!("@{i} comment\r\n{seq}\r\n+\r\n@@++!!\r\n");
        input.extend_from_slice(raw.as_bytes());
        let expected = if hit { &mut selected } else { &mut excluded };
        expected.extend_from_slice(raw.as_bytes());
    }
    let file = std::env::temp_dir().join(format!("bitfront-batches-{}.fq", std::process::id()));
    fs::write(&file, input).unwrap();
    let args = [
        "-p",
        "GACTAA",
        "-p",
        "TTAGTC",
        "-p",
        "GACTAA",
        "-p",
        "TTA",
        "-j",
        "4",
        file.to_str().unwrap(),
    ];
    for (flags, expected) in [(&["filter"][..], selected), (&["filter", "-v"], excluded)] {
        assert_eq!(cli(&[flags, &args].concat(), b"", 0), expected);
    }
    let run = |threads| {
        let mut a = args;
        a[9] = threads;
        invoke(&[&["search"][..], &a].concat(), b"", 0)
    };
    let serial = run("1");
    let parallel = run("4");
    fs::remove_file(file).unwrap();
    assert_eq!(parallel.stdout, serial.stdout);
    assert_eq!(parallel.stderr, serial.stderr);
}

#[test]
fn dense_panel_replay_never_duplicates_hits_or_statistics() {
    let input = format!(">r\n{}\n", "A".repeat(700));
    let o = invoke(
        &["search", "-p", "AAAA", "-p", "AAAA", "--all", "--no-rc"],
        input.as_bytes(),
        0,
    );
    let tsv = String::from_utf8(o.stdout).unwrap();
    let mut rows = tsv.lines().skip(1);
    for id in 1..=2 {
        for start in 0..=696 {
            assert_eq!(
                rows.next().unwrap(),
                format!(
                    "pattern{id}\tr\t0\t+\t{start}\t{}\tAAAA\t4=\t0\t4\tAAAA",
                    start + 4
                )
            );
        }
    }
    assert_eq!(rows.next(), None);
    assert!(
        String::from_utf8(o.stderr)
            .unwrap()
            .contains("Statistics: total 1394")
    );
}

#[test]
fn batch_minima_and_best_keep_overlap_across_different_partitions() {
    let q = "ACCTAATGCACGGAACTTGACGA";
    let rc = b"TCGTCAAGTTCCGTGCATTAGGT";
    let mut text = vec![b'C'; 512 * 1024];
    for start in [64 * 1024 - 22, 128 * 1024 - 12, 256 * 1024 - 1] {
        text[start..start + q.len()].copy_from_slice(q.as_bytes());
    }
    // Keep the first two forward matches inexact so the last one must
    // defeat the earlier, exact reverse hit on the strand tie-break.
    text[64 * 1024 - 22] = b'C';
    text[64 * 1024 - 6] = b'R';
    text[128 * 1024 - 12] = b'C';
    text[128 * 1024 - 8] = b'N';
    text[100..100 + rc.len()].copy_from_slice(rc);
    let args = ["search", "-p", q, "-p", "TCGTCAAGTTCCGTGCATTAGGT", "-k", "3"];
    let path = std::env::temp_dir().join(format!("bitfront-panel-{}.fa", std::process::id()));
    fs::write(&path, [b">r\n".as_slice(), &text].concat()).unwrap();
    for opts in [&[][..], &["--best"], &["--all"], &["--max-n-frac", "0"]] {
        let run = |j| {
            cli(
                &[&args[..], opts, &["-j", j, path.to_str().unwrap()]].concat(),
                b"",
                0,
            )
        };
        let serial = run("1");
        assert_eq!(run("4"), serial);
        if opts == ["--best"] {
            let hits = String::from_utf8(serial).unwrap();
            assert!(hits.contains("pattern1\tr\t0\t+\t262143\t262166\t"));
            assert!(hits.contains("pattern2\tr\t0\t+\t100\t123\t"));
        }
    }
    fs::remove_file(path).unwrap();
}

#[test]
fn worker_count_does_not_change_strands_coordinates_context_or_filters() {
    let mut text = vec![b'N'; 2 * 1024 * 1024 + 511];
    let q = "ACCTAATGCACGGAACTTGACGA";
    let rc = b"TCGTCAAGTTCCGTGCATTAGGT";
    let first = 1024 * 1024 - 11;
    text[first..first + q.len()].copy_from_slice(q.as_bytes());
    text[first + 3] = b'N';
    text[first + 12] = b'N';
    text[first + 20] = b'N';
    let second = 2 * 1024 * 1024 - 9;
    text[second..second + rc.len()].copy_from_slice(rc);
    let file = std::env::temp_dir().join(format!("bitfront-workers-{}.fa", std::process::id()));
    let mut input = b">chr1\n".to_vec();
    input.extend_from_slice(&text);
    input.extend_from_slice(b"\n>chr2\nnnnnnn\n>chr3\n");
    input.extend_from_slice(q.as_bytes());
    fs::write(&file, &input).unwrap();
    let path = file.to_str().unwrap();
    for opts in [
        &["search"][..],
        &["grep", "-C", "25"],
        &["search", "--all"],
        &["search", "--best"],
        &["filter", "-v"],
    ] {
        let run = |j| cli(&[opts, &["-p", q, "-k", "3", "-j", j, path]].concat(), b"", 0);
        let serial = run("1");
        assert_eq!(run("3"), serial, "{opts:?}");
        if opts == ["search"] {
            let rows = String::from_utf8(serial).unwrap();
            assert!(rows.contains(&format!("chr1\t0\t+\t{first}\t{}\t", first + q.len())));
            assert!(rows.contains(&format!("chr1\t0\t-\t{second}\t{}\t", second + rc.len())));
        }
    }
    fs::remove_file(file).unwrap();
}

#[test]
fn grep_reports_both_sides_of_a_fasta_window_in_strand_order() {
    let path = std::env::temp_dir().join(format!("bitfront-windows-{}.fa", std::process::id()));
    let seam = 8 * 1024 * 1024 - 1;
    let mut text = vec![b'C'; seam + 200];
    text[12..18].copy_from_slice(b"TAGCTT");
    text[32..38].copy_from_slice(b"AAGCTA");
    text[seam - 3..seam + 3].copy_from_slice(b"aagcta");
    text[seam + 60..seam + 66].copy_from_slice(b"TAGCTT");
    fs::write(&path, [b">x\n".as_slice(), &text, b"\n>empty\n>last\nAAGCTA"].concat()).unwrap();
    let expected = format!(
        "x:32-38 + pattern cost=0 6=  CCCCC[AAGCTA]CCCCC\n\
         x:{}-{} + pattern cost=0 6=  CCCCC[AAGCTA]CCCCC\n\
         x:12-18 - pattern cost=0 6=  CCCCC[TAGCTT]CCCCC\n\
         x:{}-{} - pattern cost=0 6=  CCCCC[TAGCTT]CCCCC\n\
         last:0-6 + pattern cost=0 6=  [AAGCTA]\n",
        seam - 3, seam + 3, seam + 60, seam + 66
    );
    for j in ["1", "4"] {
        let args = ["grep", "-p", "AAGCTA", "-j", j, "-C", "5", "--color", "never", path.to_str().unwrap()];
        assert_eq!(cli(&args, b"", 0), expected.as_bytes());
        let counts = ["search", "-p", "AAGCTA", "-j", j, "--count", "hits-per-record", path.to_str().unwrap()];
        assert_eq!(cli(&counts, b"", 0), b"text_id\thits\nx\t4\nempty\t0\nlast\t1\n");
    }
    fs::remove_file(path).unwrap();
}

#[test]
fn grep_preserves_a_gapped_hit_across_a_wrapped_chunk_boundary() {
    let q = "TTAGGGTTAGGGTTACCACGGGAGGGGAGGTTAGGG";
    let hit = "TTAGGGTTAGGGTTACAACGGGCTGGGAGGGGGG";
    let start = 32 * 1024 - 17;
    let mut text = vec![b'C'; 140_000];
    text[start..start + hit.len()].copy_from_slice(hit.to_ascii_lowercase().as_bytes());
    // Force a switch between canonical seeds and IUPAC scoring near the hit.
    text[start - 42] = b'N';
    text[start + hit.len()] = b'Y';
    let mut input = b">chr\n".to_vec();
    for line in text.chunks(60) {
        input.extend_from_slice(line);
        input.extend_from_slice(b"\r\n");
    }
    let file = std::env::temp_dir().join(format!("bitfront-gap-{}.fa", std::process::id()));
    fs::write(&file, input).unwrap();
    let prefix = format!("chr:{start}-{} + pattern cost=6 ", start + hit.len());
    let suffix = format!("  [{hit}]\n");
    for j in ["1", "3"] {
        let args = ["grep", "-j", j, "-p", q, "-k", "6", "-C", "0", "--color", "never"];
        let got = cli(&[&args[..], &[file.to_str().unwrap()]].concat(), b"", 0);
        let cigar = std::str::from_utf8(&got).unwrap().strip_prefix(&prefix).unwrap().strip_suffix(&suffix).unwrap();
        // Several placements of the two insertions are optimal.
        let (mut query, mut target) = (q.bytes(), hit.bytes());
        let (mut len, mut edits) = (0usize, 0);
        for op in cigar.bytes() {
            if op.is_ascii_digit() {
                len = 10 * len + usize::from(op - b'0');
                continue;
            }
            assert!(len > 0 && matches!(op, b'=' | b'X' | b'I' | b'D'));
            for _ in 0..len {
                let a = (op != b'D').then(|| query.next().unwrap());
                let b = (op != b'I').then(|| target.next().unwrap());
                assert_eq!(a == b, op == b'=');
                edits += usize::from(a != b);
            }
            len = 0;
        }
        assert_eq!((len, query.len(), target.len(), edits), (0, 0, 0, 6));
    }
    fs::remove_file(file).unwrap();
}

#[test]
fn changed_fasta_wrapping_preserves_boundary_hits_and_raw_records() {
    let row = format!("{}\n", "C".repeat(64));
    let mut input = b">wrapped description\n".to_vec();
    let mid = input.len() + 16 * 1024 * row.len();
    for _ in 0..128 * 1024 {
        input.extend_from_slice(row.as_bytes());
    }
    // The missing LF makes '>' sequence data, not the start of a header.
    // A CRLF at the next wrap puts the hit across base offset 1 MiB.
    let last_row = mid - row.len();
    input[last_row - 1..=last_row].copy_from_slice(b"C>");
    input[mid - 6..mid + 4].copy_from_slice(b"aGtC\r\nrYtA");
    let selected = input.len();
    input.extend_from_slice(b">skip\nTTTT\n");

    let file = std::env::temp_dir().join(format!("bitfront-wrap-{}.fa", std::process::id()));
    fs::write(&file, &input).unwrap();
    let path = file.to_str().unwrap();
    let args = [
        "grep", "-p", "AGTCATTA", "--no-rc", "--color", "never", "-C", "0", path,
    ];
    let serial = cli(&[&args[..], &["-j", "1"]].concat(), b"", 0);
    let parallel = invoke(
        &[&args[..], &["-j", "3", "--no-stats", "-o", "-"]].concat(),
        b"",
        0,
    );
    fs::remove_file(file).unwrap();

    assert_eq!(
        serial,
        b"wrapped:1048572-1048580 + pattern cost=0 8=  [AGTCRYTA]\n"
    );
    assert_eq!(parallel.stderr, serial);
    assert!(parallel.stdout == input[..selected]);
}

#[test]
fn malformed_fasta_header_reports_the_physical_line_after_a_long_record() {
    let file = std::env::temp_dir().join(format!("bitfront-header-{}.fa", std::process::id()));
    let row = format!("{}\r\n", "A".repeat(80));
    fs::write(&file, format!(">first\n{}> \n", row.repeat(27_000))).unwrap();
    let args = [
        "filter",
        "-p",
        "CGT",
        "--no-rc",
        "-j",
        "3",
        file.to_str().unwrap(),
    ];
    let err = cli(&args, b"", 2);
    fs::remove_file(file).unwrap();
    assert!(String::from_utf8(err).unwrap().contains("line 27002: expected >"));
}

#[test]
fn simultaneous_outputs_count_hits_not_records_and_keep_streams_separate() {
    let dir = std::env::temp_dir().join(format!("bitfront-streams-{}", std::process::id()));
    fs::create_dir(&dir).unwrap();
    let path = dir.join("matches.tsv");
    let file = path.to_str().unwrap();
    let records = b"@alpha comment\nACTAGT\n+\n!!!!!!\n@beta\nTTT\n+\n+++";
    let out = invoke(
        &[
            "grep",
            "-p",
            "ACT",
            "-k",
            "1",
            "--no-rc",
            "--matches",
            file,
            "-o",
            "-",
            "--color",
            "always",
        ],
        records,
        0,
    );
    assert_eq!(out.stdout, b"@alpha comment\nACTAGT\n+\n!!!!!!\n");
    let display = String::from_utf8(out.stderr).unwrap();
    assert!(display.contains(&Style::new().bold().yellow().style("G").to_string()), "{display}");
    assert!(
        display.contains("Statistics: total 2\ndist: 0 1 \ncnt:  1 1 "),
        "{display}"
    );
    let rows = fs::read_to_string(&path).unwrap();
    assert!(!rows.contains('\x1b'));
    assert_eq!(rows.lines().count(), 3);
    assert!(rows.contains("alpha\t1\t+\t3\t6\tAGT\t1=1X1=\t0\t3\tACT"));
    let inverted = dir.join("nonmatching.fq");
    let out = invoke(
        &[
            "filter",
            "-p",
            "ACT",
            "--no-rc",
            "-v",
            "-o",
            inverted.to_str().unwrap(),
            "--matches",
        ],
        records,
        0,
    );
    assert_eq!(fs::read(inverted).unwrap(), b"@beta\nTTT\n+\n+++");
    assert!(out.stdout.ends_with(b"\tACT\t3=\t0\t3\tACT\n"));
    assert!(out.stderr.starts_with(b"\nStatistics: total 1\n"));
    let no_hits = invoke(&["grep", "-p", "CCC", "--color", "never"], records, 1);
    assert_eq!(no_hits.stderr, b"\nStatistics: total 0\ndist: 0 \ncnt:  0 \n");
    assert!(no_hits.stdout.is_empty());
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn iupac_intersection_is_not_transitive_and_n_filter_uses_the_target_span() {
    let data = b">a\nAACGT\n>r\nRACGU\n>y\nYACGT\n>n\nANCGT\n";
    let args = ["filter", "-p", "RACGT", "--no-rc"];
    let expected = b">a\nAACGT\n>r\nRACGU\n>n\nANCGT\n";
    assert_eq!(cli(&args, data, 0), expected);
    assert_eq!(invoke(&args, data, 0).stdout, expected);
    assert_eq!(
        cli(&[&args[..], &["--max-n-frac", "0.19"]].concat(), data, 0),
        b">a\nAACGT\n>r\nRACGU\n"
    );
    assert_eq!(
        cli(&["filter", "-p", "AACGT", "-a", "dna", "--no-rc"], data, 0),
        b">a\nAACGT\n"
    );
    assert_eq!(
        cli(&["filter", "-p", "RA", "--no-rc"], b"AA\nRA\nGA\n", 0),
        b"RA\n"
    );
    cli(&["search", "-p", "AAN", "-a", "dna"], data, 2);
    let t = b">r\nNNNNNCCCCCATCGT\n";
    let best = cli(
        &[
            "search",
            "--best",
            "-p",
            "AACGT",
            "-k",
            "1",
            "--no-rc",
            "--max-n-frac",
            "0",
        ],
        t,
        0,
    );
    assert!(best.ends_with(b"1\t+\t10\t15\tATCGT\t1=1X3=\t0\t5\tAACGT\n"));
    let all = cli(
        &["search", "-p", "AACGT", "--all", "--no-rc", "--max-n-frac", "1"],
        t,
        0,
    );
    assert!(all.ends_with(b"0\t+\t0\t5\tNNNNN\t5=\t0\t5\tAACGT\n"));
}

#[test]
fn both_sides_of_long_n_runs_keep_full_context_and_global_coordinates() {
    let data = format!(">masked\nACGT{}CGTA\n", "N".repeat(500));
    let args = ["search", "-p", "ACGTA", "--all", "--no-rc"];
    let out = cli(&args, data.as_bytes(), 0);
    let tsv = String::from_utf8(out).unwrap();
    assert_eq!(
        tsv.lines().skip(1).collect::<Vec<_>>(),
        [
            "pattern\tmasked\t0\t+\t0\t5\tACGTN\t5=\t0\t5\tACGTA",
            "pattern\tmasked\t0\t+\t503\t508\tNCGTA\t5=\t0\t5\tACGTA",
        ]
    );
    let permissive = invoke(&[&args[..], &["--max-n-frac", "1"]].concat(), data.as_bytes(), 0);
    // 496 all-N windows and the two boundary hits above.
    assert!(
        std::str::from_utf8(&permissive.stderr)
            .unwrap()
            .contains("Statistics: total 498")
    );
}

#[test]
fn n_fraction_counts_the_actual_gapped_span_including_insertions() {
    // The optimal alignment spans six target bases with one N, so a
    // one-in-five pattern-length check would incorrectly reject the hit.
    let input = b">x\nANCTGT\n";
    let args = ["search", "-p", "AACGT", "-k", "1", "--no-rc", "--max-n-frac"];
    let tsv = cli(&[&args[..], &["0.17"]].concat(), input, 0);
    assert!(tsv.ends_with(b"1\t+\t0\t6\tANCTGT\t3=1D2=\t0\t5\tAACGT\n"));
    let rows = cli(&[&args[..], &["0.16"]].concat(), input, 1);
    assert_eq!(std::str::from_utf8(&rows).unwrap().lines().count(), 1);
}

#[test]
fn ambiguous_multiblock_indels_have_the_same_score_and_path() {
    let q = format!("{}R{}", "ACTG".repeat(16), "CCGTA");
    let seq = format!("{}GCCAGTA", "ACTG".repeat(16));
    let text = format!(">id\n{}{}TTTT\n", "C".repeat(300), seq);
    let out = cli(&["search", "-p", &q, "-k", "1", "--no-rc"], text.as_bytes(), 0);
    let tsv = String::from_utf8(out).unwrap();
    assert!(
        tsv.contains(&format!("id\t1\t+\t300\t371\t{seq}\t67=1D3=")),
        "{tsv}"
    );
}

#[test]
fn clipped_query_coordinates_stay_in_original_orientation() {
    let rev = b">r\ncgaa\n";
    let opts = [
        "search",
        "-p",
        "AGTTCG",
        "--overhang",
        "0.4",
        "--max-overhang",
        "2",
    ];
    assert!(cli(&opts, rev, 0).ends_with(b"pattern\tr\t0\t-\t0\t4\tTTCG\t4=\t2\t6\tTTCG\n"));
    assert!(
        cli(&[&opts[..], &["--sam"]].concat(), rev, 0)
            .ends_with(b"pattern\tr\t0\t-\t0\t4\tCGAA\t4=\t2\t6\tTTCG\n")
    );
    assert_eq!(
        cli(
            &["filter", "-p", "AGTTCG", "--overhang", "0", "--max-overhang", "1"],
            rev,
            1
        ),
        b""
    );
    let pretty = cli(
        &[
            "grep",
            "-p",
            "TTACG",
            "--overhang",
            "0.5",
            "-k",
            "1",
            "--best",
            "--color",
            "always",
        ],
        b"ACG\n",
        0,
    );
    let pretty = String::from_utf8(pretty).unwrap();
    assert!(pretty.contains("cost=1 3= pattern=2-5"));
    assert!(pretty.contains(&format!("query [{}", Style::new().bold().green().style("ACG"))));
}

#[test]
fn alternatives_have_separate_histogram_entries_but_select_the_record_once() {
    let input = b">exactly two paths\nGATC\n>miss\nAAAA\n";
    let args = ["-p", "GATTC", "-k", "1", "--no-rc", "--all-alignments"];
    let search = invoke(&[&["search"][..], &args].concat(), input, 0);
    let tsv = String::from_utf8(search.stdout).unwrap();
    assert!(tsv.contains("\tGATC\t2=1I2=\t"), "{tsv}");
    assert!(tsv.contains("\tGATC\t3=1I1=\t"), "{tsv}");
    assert!(
        String::from_utf8(search.stderr)
            .unwrap()
            .contains("Statistics: total 2")
    );
    assert_eq!(
        cli(&[&["filter"][..], &args].concat(), input, 0),
        b">exactly two paths\nGATC\n"
    );
    let all = cli(
        &["search", "-p", "GATTC", "-k", "1", "--no-rc", "--all"],
        input,
        0,
    );
    assert_eq!(
        all.split(|&b| b == b'\n')
            .filter(|r| r.starts_with(b"pattern\t"))
            .count(),
        1
    );
}

#[test]
fn invalid_requests_and_truncated_records_are_not_misses() {
    let err = cli(&["filter", "-p", "AC"], b"@bad\x1b[2J\nAC\n+\n!\n", 2);
    assert!(err.ends_with(b"bad\\x1b[2J: truncated FASTQ quality\n"));
    for args in [
        &["search"][..],
        &["search", "-p", "abc", "-j", "0"],
        &["grep", "-p", ""],
        &["search", "-p", "ab", "-k", "2"],
        &["search", "-p", "a", "--all", "--best"],
        &["search", "-p", "a", "--all-alignments", "--best"],
        &["search", "-p", "a", "--all-alignments", "--all"],
        &["search", "-p", "a", "--overhang", "NaN"],
        &["search", "-p", "a", "--overhang", "1.01"],
        &["search", "-p", "a", "--max-overhang", "2"],
        &["grep", "-p", "A", "--max-n-frac", "NaN"],
        &["filter", "-p", "T", "--max-n-frac", "1.01"],
        &["search", "-p", "a", "--output", "-"],
        &["grep", "-p", "a", "-v"],
        &["filter", "-p", "A", "-f", "-"],
        &["filter", "-l", "-"],
        &["filter", "-p", "x", "-", "-"],
    ] {
        cli(args, b"", 2);
    }
    for data in [
        &b"@read\nAC\n+\n!\n"[..],
        b"@read\nAC\n+\n!!!\n",
        b"@read\nAC\n",
        b">\nAC\n",
        b"\x1f\x8b\x08",
    ] {
        cli(&["filter", "-p", "AC"], data, 2);
    }
}
