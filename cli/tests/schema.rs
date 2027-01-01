use super::invoke;
use serde_json::{Value, json};

fn schema(args: &[&str]) -> Value {
    let out = invoke(args, b"", 0);
    assert!(out.stderr.is_empty());
    serde_json::from_slice(&out.stdout).unwrap()
}

#[test]
fn discovery_includes_commands_and_ordered_positional_inputs() {
    let doc = schema(&["schema"]);
    assert_eq!(doc["schema_version"], 1);
    assert_eq!(doc["name"], "bitfront");
    assert_eq!(doc["version"], env!("CARGO_PKG_VERSION"));
    for code in ["0", "1", "2"] {
        assert!(!doc["exit_codes"][code].as_str().unwrap().is_empty());
    }
    let commands = &doc["commands"];
    for name in ["align", "distance", "graph", "consensus", "estimate", "search", "grep", "filter", "agrep", "schema"] {
        assert!(!commands[name]["help"].as_str().unwrap().is_empty());
    }
    let threads = &doc["options"]["--threads"];
    assert_eq!(threads["minimum"], 1);
    assert!(threads["help"].as_str().unwrap().contains("robust consensus"));
    let estimate = &commands["estimate"];
    let output_help = estimate["options"]["--output-format"]["help"].as_str().unwrap();
    assert!(output_help.contains("sequence_hex"));
    assert_eq!(estimate["positionals"][0]["kind"], "path");
    assert_eq!(estimate["options"]["--affine"]["kind"], "integer_csv");
    assert_eq!(estimate["options"]["--affine"]["default"], "2,5,1");
    assert_eq!(estimate["options"]["--output-format"]["choices"], json!(["fasta", "json"]));
    assert!(estimate["options"].get("--method").is_none());
    for name in ["consensus", "estimate"] {
        let help = commands[name]["help"].as_str().unwrap();
        assert!(help.contains("512 reads") && help.contains("4 MiB"));
        let order = &commands[name]["options"]["--order"];
        assert_eq!(order["choices"], json!(["input", "diverse"]));
        assert_eq!(order["default"], "input");
    }
    let export = &commands["consensus"]["options"];
    assert_eq!(export["--graph-out"]["kind"], "path");
    assert_eq!(export["--paths-out"]["kind"], "path");
    assert_eq!(export["--msa-format"]["choices"], json!(["fasta", "jsonl"]));
    let inputs = &commands["agrep"]["positionals"];
    assert_eq!(inputs[0]["name"], "pattern");
    assert_eq!(inputs[0]["kind"], "string");
    assert_eq!(inputs[1]["name"], "k");
    assert_eq!(inputs[1]["kind"], "integer");
    assert_eq!(inputs[1]["required"], true);
    assert_eq!(inputs[2]["kind"], "path");
    assert_eq!(inputs[2]["arity"], json!([0, null]));
    assert_eq!(inputs[2]["variadic"], true);
    for name in ["align", "distance"] {
        assert_eq!(commands[name]["options"]["--include-sequences"]["kind"], "flag");
        assert_eq!(commands[name]["options"]["--reference-string"]["kind"], "string");
    }
    let align = &commands["align"];
    assert_eq!(align["positionals"][0]["arity"], json!([1, null]));
    assert_eq!(align["options"]["--match"]["kind"], "integer");
    assert_eq!(align["options"]["--affine"]["kind"], "integer_csv");
    assert!(
        align["conflicts"]
            .as_array()
            .unwrap()
            .contains(&json!(["--score-only", "--stats"]))
    );
}

#[test]
fn selected_search_includes_global_options_and_pattern_constraints() {
    let doc = schema(&["schema", "search"]);
    assert_eq!(doc["commands"].as_object().unwrap().len(), 1);
    let globals = &doc["options"];
    assert_eq!(globals["--threads"]["aliases"], json!(["-j"]));
    assert_eq!(globals["--threads"]["minimum"], 1);
    assert_eq!(globals["--error-format"]["global"], true);
    assert_eq!(globals["--error-format"]["choices"], json!(["text", "json"]));
    let search = &doc["commands"]["search"];
    let options = &search["options"];
    assert_eq!(options["--pattern"]["aliases"], json!(["-p"]));
    assert_eq!(options["--pattern"]["repeatable"], true);
    assert_eq!(options["--pattern"]["arity"], json!([1, 1]));
    assert!(search["groups"].as_array().unwrap().contains(&json!({
        "members": ["--pattern", "--pattern-file", "--pattern-fasta"],
        "required": true, "multiple": false
    })));
    assert_eq!(options["--output"]["arity"], json!([0, 1]));
    assert_eq!(options["--k"]["default"], "0");
    assert_eq!(options["--count"]["choices"], json!(["hits", "records", "hits-per-record"]));
    assert_eq!(options["--summary"]["kind"], "flag");
    assert_eq!(options["--summary"]["arity"], json!([0, 0]));
    assert_eq!(options["--limit"]["kind"], "integer");
    assert_eq!(
        options["--input-format"]["choices"],
        json!(["auto", "fasta", "fastq", "text"])
    );
    for format in ["tsv", "json", "jsonl", "text"] {
        assert!(
            options["--output-format"]["choices"]
                .as_array()
                .unwrap()
                .contains(&json!(format))
        );
    }
}

#[test]
fn unknown_command_is_an_error_not_an_empty_schema() {
    let out = invoke(&["schema", "not-a-command", "--error-format", "json"], b"", 2);
    assert!(out.stdout.is_empty());
    let error: Value = serde_json::from_slice(&out.stderr).unwrap();
    assert!(error.to_string().contains("not-a-command"));
}

#[test]
fn nested_graph_commands_expose_modes_formats_and_limits() {
    let doc = schema(&["schema", "graph"]);
    assert_eq!(doc["commands"].as_object().unwrap().len(), 1);
    let sub = &doc["commands"]["graph"]["commands"];
    assert_eq!(sub.as_object().unwrap().len(), 4);
    let align = &sub["align"]["options"];
    assert_eq!(
        align["--mode"]["choices"],
        json!(["global", "prefix", "infix", "overlap", "local"])
    );
    assert_eq!(
        align["--graph-format"]["choices"],
        json!(["auto", "gfa", "snapshot"])
    );
    assert_eq!(
        align["--output-format"]["choices"],
        json!(["tsv", "jsonl", "gaf"])
    );
    assert_eq!(align["--batch-bytes"]["default"], "1048576");
    assert_eq!(align["--batch-size"]["minimum"], 1);
    assert_eq!(align["--free-ends"]["kind"], "integer_csv");
    assert_eq!(
        sub["score"]["options"]["--output-format"]["choices"],
        json!(["tsv", "jsonl"])
    );
    assert_eq!(
        sub["convert"]["options"]["--output-format"]["required"],
        true
    );
    for command in ["score", "align"] {
        let option = &sub[command]["options"]["--strand"];
        assert_eq!(option["choices"], json!(["forward", "reverse", "both"]));
        assert_eq!(option["default"], "forward");
        assert_eq!(option["explicit_output_field"], "strand");
        assert_eq!(option["required"], false);
    }
    for command in ["score", "align"] {
        let e = &sub[command]["options"]["--strand-evidence"];
        assert_eq!(e["default"], false);
        assert_eq!(e["kind"], "flag");
        assert_eq!(e["output_formats"], json!(["tsv", "jsonl"]));
        assert_eq!(e["output_fields"][4], "strand_tied");
    }
    assert!(sub["score"]["options"].get("--alternative").is_none());
    assert_eq!(
        align["--alternative"]["output_fields"][9],
        "alternative_walk"
    );
    let support = &sub["support"];
    assert_eq!(
        support["options"]["--filter"]["choices"],
        json!([
            "canonical",
            "exclude-strand-ties",
            "exclude-walk-ties",
            "exclude-ties"
        ])
    );
    assert_eq!(
        support["options"]["--filter"]["requires_by_choice"]["exclude-ties"]["--strand"],
        "both"
    );
    assert_eq!(
        support["options"]["--output-format"]["choices"],
        json!(["tsv", "jsonl"])
    );
    assert_eq!(support["output_fields"][11], "walk_ties");
    assert!(sub["convert"]["options"].get("--strand").is_none());
    let single = schema(&["schema", "graph", "align"]);
    assert_eq!(
        single["commands"]["graph"]["commands"],
        json!({"align": sub["align"]})
    );
    let out = invoke(&["schema", "graph", "missing"], b"", 2);
    assert!(out.stdout.is_empty());
}
