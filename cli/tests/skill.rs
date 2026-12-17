use super::invoke;

const SKILL: &str = include_str!("../../skills/bitfront/SKILL.md");

#[test]
fn console_examples() {
    let mut blocks = SKILL.split("```").skip(1);
    let mut cases = 0;
    while let Some(block) = blocks.next() {
        blocks.next().expect("unclosed skill code block");
        let mut lines = block.lines().peekable();
        assert_eq!(lines.next(), Some("console"));
        while let Some(prompt) = lines.next() {
            let command = prompt.strip_prefix("$ ").expect("expected a console prompt");
            let mut expected = String::new();
            while let Some(line) = lines.next_if(|line| !line.starts_with("$ ")) {
                expected.push_str(line);
                expected.push('\n');
            }
            check(command, &expected);
            cases += 1;
        }
    }
    assert!(cases > 0, "no Bitfront skill examples ran");
}

// Never run Markdown through a shell. Accept bare arguments and an optional
// literal printf pipe, so the same examples run on every release platform.
fn check(command: &str, expected: &str) {
    let (command, status) = match command.strip_suffix("  # exit 1") {
        Some(cmd) => (cmd, 1),
        None => (command, 0),
    };
    let (input, cmd) = match command.strip_prefix("printf '") {
        Some(pipe) => {
            let (data, cmd) = pipe.split_once("' | ").expect("expected a literal printf pipe");
            assert!(!data.contains(['%', '\'']), "unsupported printf: {command}");
            let input = data.replace("\\n", "\n").replace("\\t", "\t");
            assert!(!input.contains('\\'), "unsupported escape: {command}");
            (input, cmd)
        }
        None => (String::new(), command),
    };
    let args: Vec<_> = cmd
        .strip_prefix("bitfront ")
        .expect("expected a bitfront command")
        .split_ascii_whitespace()
        .collect();
    let out = invoke(&args, input.as_bytes(), status);
    let (result, unused) = if args[0] == "grep" {
        (out.stderr, out.stdout)
    } else {
        (out.stdout, out.stderr)
    };
    assert!(unused.is_empty(), "{command}: {}", String::from_utf8_lossy(&unused));
    assert_eq!(String::from_utf8(result).unwrap(), expected, "{command}");
}
