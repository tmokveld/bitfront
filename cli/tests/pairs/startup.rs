use super::path;
use std::io;
use std::process::{Child, Command, ExitStatus, Stdio};
use std::time::{Duration, Instant};

// Either end can be stuck in open, read or write. Reap both even if a
// timeout or an assertion unwinds the test with the other still blocked.
struct Process(Child);

impl Drop for Process {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}

impl Process {
    fn wait(&mut self) -> ExitStatus {
        let deadline = Instant::now() + Duration::from_secs(15);
        loop {
            if let Some(status) = self.0.try_wait().unwrap() {
                return status;
            }
            assert!(
                Instant::now() < deadline,
                "paired stream startup deadlocked"
            );
            std::thread::sleep(Duration::from_millis(10));
        }
    }
}

fn pairs(query: &str, target: &str, producer: Option<Command>) -> (ExitStatus, String, String) {
    let mut cli = Process(
        Command::new(env!("CARGO_BIN_EXE_bitfront"))
            .args(["distance", "--pairs", query, target])
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap(),
    );
    // Without a producer, keep stdin open and idle until the CLI exits.
    let producer =
        producer.map(|mut cmd| Process(cmd.stdout(cli.0.stdin.take().unwrap()).spawn().unwrap()));
    let status = cli.wait();
    if let Some(mut writer) = producer {
        assert!(writer.wait().success());
    }
    let stdout = io::read_to_string(cli.0.stdout.take().unwrap()).unwrap();
    let stderr = io::read_to_string(cli.0.stderr.take().unwrap()).unwrap();
    (status, stdout, stderr)
}

#[test]
fn missing_input_is_reported_before_reading_stdin() {
    let missing = path("missing-input");
    let other = path("missing-other");
    let missing = missing.as_str();
    let expected = missing.replace('\\', "\\x5c");
    for (q, t) in [(missing, "-"), ("-", missing), (missing, other.as_str())] {
        let (status, _, error) = pairs(q, t, None);
        assert_eq!(status.code(), Some(2));
        assert!(
            error.starts_with(&format!("bitfront: pair 0: {expected}:")),
            "{error}"
        );
    }
}

#[test]
fn bad_query_is_reported_before_sniffing_target() {
    let query = path("bad-query");
    std::fs::write(&query, b"@q\nAC\n+\n!\n").unwrap();
    let (status, _, error) = pairs(&query, "-", None);
    std::fs::remove_file(&query).unwrap();
    assert_eq!(status.code(), Some(2));
    let expected = query.replace('\\', "\\x5c");
    assert!(
        error.contains(&format!("pair 0: {expected}: q: truncated FASTQ quality")),
        "{error}"
    );
}

#[cfg(unix)]
#[test]
fn paired_pipes_open_in_order_and_drain_the_query_before_target_bytes() {
    let q = path("queries-fifo");
    let t = path("targets-fifo");
    assert!(
        Command::new("mkfifo")
            .args([&q, &t])
            .status()
            .unwrap()
            .success()
    );
    let run = |query: &str, target: &str, script: &str, row: &str| {
        let mut writer = Command::new("sh");
        writer.args(["-ec", script, "producer", &q, &t]);
        let (status, output, error) = pairs(query, target, Some(writer));
        assert!(status.success(), "{script}: {error}");
        assert_eq!(output, format!("{}\n{row}\n", super::SCORES));
    };
    let small = "0\t1\t1\t4\t4\tok\t1";
    run(&q, "-", r#"printf 'ACGT\n' >"$1"; printf 'ACCT\n'"#, small);
    run(
        &q,
        &t,
        r#"exec 3>"$1" 4>"$2"; printf 'ACGT\n' >&3; printf 'ACCT\n' >&4"#,
        small,
    );
    // A single query larger than a pipe: just sniffing its first byte
    // before switching streams would leave the producer stuck in printf.
    let large = "0\t1\t1\t2097152\t1\tok\t2097151";
    run(
        &q,
        "-",
        r#"printf '%2097152s\n' A >"$1"; printf 'A\n'"#,
        large,
    );
    run(
        "-",
        &t,
        r#"exec 3>"$2"; printf '%2097152s\n' A; printf 'A\n' >&3"#,
        large,
    );
    std::fs::remove_file(q).unwrap();
    std::fs::remove_file(t).unwrap();
}
