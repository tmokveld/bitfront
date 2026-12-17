use super::invoke;
use serde_json::Value;

fn diagnostic(args: &[&str], input: &[u8]) -> Value {
    let out = invoke(args, input, 2);
    assert!(out.stdout.is_empty());
    let line = out.stderr.strip_suffix(b"\n").unwrap();
    assert!(!line.contains(&b'\n'));
    let error: Value = serde_json::from_slice(line).unwrap();
    assert!(!error["message"].as_str().unwrap().is_empty());
    error
}

#[test]
fn usage_errors_include_rejected_values_and_choices() {
    let invalid = "bad\"\\\nvalue";
    let error = diagnostic(
        &[
            "--error-format",
            "json",
            "align",
            "A",
            "T",
            "--output-format",
            invalid,
        ],
        b"",
    );
    assert_eq!(error["kind"], "usage");
    assert_eq!(error["code"], "invalid_value");
    assert!(error["argument"].as_str().unwrap().contains("--output-format"));
    assert_eq!(error["value"], invalid);
    assert!(
        error["valid_values"]
            .as_array()
            .unwrap()
            .iter()
            .any(|v| v == "json")
    );
}

#[test]
fn a_parse_failure_before_the_flag_still_honors_it_but_literals_do_not() {
    let error = diagnostic(&["search", "--unknown", "--error-format=json"], b"");
    assert_eq!(error["kind"], "usage");
    assert_eq!(error["code"], "unknown_argument");
    assert_eq!(error["argument"], "--unknown");

    let out = invoke(&["align", "--unknown", "--", "--error-format=json", "T"], b"", 2);
    assert!(out.stderr.starts_with(b"error:"));
    assert!(String::from_utf8(out.stderr).unwrap().contains("--unknown"));
}

#[test]
fn runtime_errors_distinguish_bad_options_bad_data_and_missing_files() {
    let error = diagnostic(&["filter", "--error-format", "json", "-p", "AC", "-k", "2"], b"");
    assert_eq!(error["kind"], "runtime");
    assert_eq!(error["code"], "invalid_input");
    assert!(error["message"].as_str().unwrap().contains("-k"));

    let error = diagnostic(
        &["--error-format=json", "filter", "-p", "AC"],
        b"@bad\"\\\x1b[2J\nAC\n+\n!\n",
    );
    assert_eq!(error["kind"], "runtime");
    assert_eq!(error["code"], "invalid_data");
    let message = error["message"].as_str().unwrap();
    assert!(message.contains("bad\"\\\x1b[2J"));
    assert!(message.contains("truncated FASTQ quality"));

    let path = std::env::temp_dir()
        .join(format!("bitfront-missing-{}", std::process::id()))
        .join("reads.fa");
    let path = path.to_str().unwrap();
    let error = diagnostic(&["filter", "-p", "AC", path, "--error-format=json"], b"");
    assert_eq!(error["kind"], "runtime");
    assert_eq!(error["code"], "not_found");
    assert!(error["message"].as_str().unwrap().contains(path));
}

#[test]
fn json_diagnostics_do_not_change_help_version_or_misses() {
    for flag in ["--help", "--version"] {
        let out = invoke(&["--error-format", "json", flag], b"", 0);
        assert!(String::from_utf8(out.stdout).unwrap().contains("bitfront"));
        assert!(out.stderr.is_empty());
    }
    let out = invoke(
        &[
            "align",
            "A",
            "T",
            "-k",
            "0",
            "--output-format",
            "json",
            "--error-format=json",
        ],
        b"",
        1,
    );
    assert!(out.stdout.is_empty());
    assert!(out.stderr.is_empty());
}
