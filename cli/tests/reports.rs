use super::invoke;
use serde_json::{Value, json};
use std::fs;

fn aggregate(args: &[&str], input: &[u8], status: i32) -> Vec<u8> {
    let out = invoke(&[&["search"][..], args].concat(), input, status);
    assert!(
        out.stderr.is_empty(),
        "{args:?}: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    out.stdout
}

#[test]
fn reports_count_selected_hits_but_each_matching_record_only_once() {
    let input = b"aaaa\naa\n\nx\n";
    for (selection, hits) in [("--all", 4), ("--best", 2)] {
        let args = ["-p", "aa", "-p", "aa", selection];
        let report = |options: &[&str]| aggregate(&[&args[..], options].concat(), input, 0);
        assert_eq!(report(&["--count", "hits"]), format!("{}\n", hits * 2).as_bytes());
        assert_eq!(report(&["--count", "records"]), b"2\n");
        assert_eq!(
            report(&["--count", "hits-per-record"]),
            format!("text_id\thits\n1\t{}\n2\t2\n3\t0\n4\t0\n", hits * 2 - 2).as_bytes()
        );
        let summary = report(&["--summary", "--output-format", "json", "--no-stats"]);
        assert_eq!(
            serde_json::from_slice::<Value>(&summary).unwrap(),
            json!({
                "records": 4, "matched_records": 2, "hits": hits * 2, "hits_by_cost": [hits * 2]
            })
        );
    }
    let text = aggregate(&["-p", "aa", "--summary"], input, 0);
    assert_eq!(
        text,
        b"records: 4\nmatched_records: 2\nhits: 2\nhits_by_cost: [2]\n"
    );
}

#[test]
fn summary_agrees_with_reported_costs_for_alternatives_clipping_and_strands() {
    let input = b">first\nGATC\n>second\nCCGATTC\n>third\nGAATC\n>masked\nNNNNNN\n";
    for mode in [
        &["--all-alignments"][..],
        &["--overhang", "0.5"],
        &["--all"],
        &["--best"],
    ] {
        let run = |flags: &[&str]| {
            invoke(
                &[&["search", "-p", "GATTC", "-k", "1"][..], mode, flags].concat(),
                input,
                0,
            )
            .stdout
        };
        let mut costs = [0; 2];
        let mut per_record = std::collections::HashMap::new();
        for line in str::from_utf8(&run(&["--output-format", "jsonl"]))
            .unwrap()
            .lines()
        {
            let row: Value = serde_json::from_str(line).unwrap();
            costs[row["cost"].as_u64().unwrap() as usize] += 1;
            *per_record.entry(row["text_id"].as_str().unwrap().to_owned()).or_insert(0) += 1;
        }
        assert_eq!(per_record.len(), 3);
        let counts = run(&["--count", "hits-per-record", "--output-format", "jsonl"]);
        let counts: Vec<Value> = str::from_utf8(&counts).unwrap().lines()
            .map(|line| serde_json::from_str(line).unwrap()).collect();
        let expected = ["first", "second", "third", "masked"].map(|id| {
            json!({"text_id": id, "hits": per_record.get(id).copied().unwrap_or(0)})
        });
        assert_eq!(counts, expected, "{mode:?}");
        let summary: Value = serde_json::from_slice(&run(&["--summary", "--output-format", "json"])).unwrap();
        assert_eq!(
            summary,
            json!({
                "records": 4, "matched_records": 3, "hits": costs[0] + costs[1], "hits_by_cost": costs
            }),
            "{mode:?}"
        );
        assert_eq!(
            run(&["--count", "records", "--output-format", "json"]),
            b"{\"matched_records\":3}\n"
        );
    }
}

#[test]
fn per_record_preserves_duplicate_fastq_ids_and_escapes_them() {
    let input = b"@q\"\\ desc\nAAA\n+\n!!!\n@q\"\\\nCCC\n+\n!!!\n";
    let args = ["-p", "AA", "--all", "--count", "hits-per-record"];
    assert_eq!(aggregate(&args, input, 0), b"text_id\thits\nq\"\\x5c\t2\nq\"\\x5c\t0\n");
    let rows = aggregate(&[&args[..], &["--output-format", "jsonl"]].concat(), input, 0);
    assert_eq!(
        str::from_utf8(&rows).unwrap(),
        r#"{"text_id":"q\"\\","hits":2}
{"text_id":"q\"\\","hits":0}
"#
    );
}

#[test]
fn per_record_reports_zeros_even_on_exit_one() {
    let args = ["-p", "AA", "--count", "hits-per-record"];
    assert_eq!(aggregate(&args, b"CC\n\nC", 1), b"text_id\thits\n1\t0\n2\t0\n3\t0\n");
    assert_eq!(aggregate(&args, b"", 1), b"text_id\thits\n");
    assert!(aggregate(&[&args[..], &["--output-format", "jsonl"]].concat(), b"", 1).is_empty());
}

#[test]
fn zero_results_and_input_errors_are_not_partial_totals() {
    for (data, records) in [(b"".as_slice(), 0), (b"no\n\n", 2)] {
        let result = aggregate(
            &["-p", "test", "-k", "2", "--summary", "--output-format", "json"],
            data,
            1,
        );
        assert_eq!(
            serde_json::from_slice::<Value>(&result).unwrap(),
            json!({
                "records": records, "matched_records": 0, "hits": 0, "hits_by_cost": [0, 0, 0]
            })
        );
        assert_eq!(aggregate(&["-p", "yes", "--count", "records"], data, 1), b"0\n");
        assert_eq!(
            aggregate(
                &["-p", "yes", "--count", "hits", "--output-format", "json"],
                data,
                1
            ),
            b"{\"hits\":0}\n"
        );
    }
    let out = invoke(
        &["search", "-p", "AAA", "--summary", "--error-format=json"],
        b">ok\nAAA\n>\n",
        2,
    );
    assert!(out.stdout.is_empty());
    assert_eq!(
        serde_json::from_slice::<Value>(&out.stderr).unwrap()["code"],
        "invalid_data"
    );
}

#[test]
fn aggregate_and_preview_span_files_in_decoded_order() {
    let path = std::env::temp_dir().join(format!("bitfront-reports-{}.fa", std::process::id()));
    fs::write(&path, b">r\nGTT\n>skip\nCCC\n").unwrap();
    let args = ["search", "-p", "AAC", "--all", path.to_str().unwrap(), "-"];
    let input = b">next\nGTTAAAAACAAC\n";
    let run = |flags: &[&str]| invoke(&[&args[..], flags].concat(), input, 0);
    let full = run(&["--output-format", "jsonl"]);
    let preview = run(&["--output-format", "jsonl", "--limit", "2"]);
    let records = run(&["--count", "records"]);
    let hits = run(&["--count", "hits"]);
    let rows = run(&["--count", "hits-per-record", "--output-format", "jsonl"]);
    fs::remove_file(&path).unwrap();
    assert_eq!(records.stdout, b"2\n");
    assert_eq!(hits.stdout, b"4\n");
    let counts: Vec<Value> = str::from_utf8(&rows.stdout).unwrap().lines()
        .map(|line| serde_json::from_str(line).unwrap()).collect();
    assert_eq!(counts, [
        json!({"text_id": format!("{}:r", path.display()), "hits": 1}),
        json!({"text_id": format!("{}:skip", path.display()), "hits": 0}),
        json!({"text_id": "-:next", "hits": 3}),
    ]);
    let prefix = str::from_utf8(&full.stdout)
        .unwrap()
        .split_inclusive('\n')
        .take(2)
        .collect::<String>();
    assert_eq!(preview.stdout, prefix.as_bytes());
    let row: Value = serde_json::from_str(prefix.lines().nth(1).unwrap()).unwrap();
    assert_eq!(row["strand"], "+");
    assert_eq!(row["text_id"], "-:next");
    assert!(
        str::from_utf8(&preview.stderr)
            .unwrap()
            .contains("Statistics: total 2\n")
    );
}

#[test]
fn limits_stop_at_a_hit_or_a_whole_selected_record() {
    let input = b"@a\nAAAA\n+\nIIII\n@b\nCCC\n+\n!!!\n@broken\nAA\n+\n!\n";
    let out = invoke(&["search", "-p", "AA", "--all", "--limit", "2"], input, 0);
    let rows = str::from_utf8(&out.stdout).unwrap();
    assert_eq!(rows.lines().count(), 3); // TSV header doesn't consume a hit.
    assert!(rows.lines().last().unwrap().contains("\ta\t0\t+\t1\t3\t"));
    let out = invoke(&["filter", "-p", "AA", "--limit", "1", "-v"], input, 0);
    assert_eq!(out.stdout, b"@b\nCCC\n+\n!!!\n");
    let out = invoke(&["agrep", "on", "0", "--limit", "1"], b"off\non\non\n", 0);
    assert_eq!(out.stdout, b"on\n");
    let out = invoke(
        &["grep", "-p", "aaa", "--limit", "1", "--all", "--no-stats"],
        b"aaaaa\n",
        0,
    );
    assert_eq!(out.stderr, b"1:0-3 + pattern cost=0 3=  [aaa]aa\n");
    let out = invoke(
        &[
            "search",
            "-p",
            "GATTC",
            "-k",
            "1",
            "--limit",
            "1",
            "--all-alignments",
        ],
        b"GATC\n",
        0,
    );
    assert_eq!(out.stdout.iter().filter(|&&x| x == b'\n').count(), 2);
    let out = invoke(
        &["search", "-p", "abc", "--limit", "1", "--output-format", "jsonl"],
        b"def\n",
        1,
    );
    assert!(out.stdout.is_empty());
}

#[test]
fn conflicting_report_requests_fail_before_writing() {
    for flags in [
        &["--count", "hits", "--limit", "2"][..],
        &["--count", "hits", "--summary"],
        &["--count", "records", "--matches", "-"],
        &["--count", "hits-per-record", "--limit", "1"],
        &["--count", "hits-per-record", "--summary"],
        &["--count", "hits-per-record", "--output-format", "json"],
        &["--count", "hits-per-record", "--output-format", "text"],
        &["--summary", "--output-format", "jsonl"],
        &["--summary", "-o", "-"],
        &["--summary", "--sam"],
        &["--output-format", "json"],
        &["--limit", "0"],
        &["--limit", "1", "-o", "-"],
    ] {
        let out = invoke(&[&["search", "-p", "a"][..], flags].concat(), b"a\n", 2);
        assert!(out.stdout.is_empty() && !out.stderr.is_empty(), "{flags:?}");
    }
}
