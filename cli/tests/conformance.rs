use super::{cli, invoke};
use bitfront::affine::{Aligner, Gap, Mode};
use bitfront::search::{self, Options, Searcher, Strand};
use bitfront::{Cigar, CigarFormat, local};

#[test]
fn shared_contract() {
    for line in include_str!("conformance.tsv")
        .lines()
        .filter(|s| !s.starts_with('#'))
    {
        let [model, mode, q, t, bound, expected]: [&str; 6] =
            line.split('\t').collect::<Vec<_>>().try_into().unwrap();
        let k = bound.parse().unwrap();
        if model == "batch" {
            // Raw TSV can carry NULs and non-UTF-8 sequences that argv cannot.
            let bytes = |s: &str| {
                (0..s.len())
                    .step_by(2)
                    .map(|i| u8::from_str_radix(&s[i..i + 2], 16).unwrap())
                    .collect::<Vec<_>>()
            };
            let query = bytes(q);
            let mut input = Vec::new();
            let scores: Vec<_> = t
                .split(',')
                .map(|s| {
                    let target = bytes(s);
                    input.extend_from_slice(&query);
                    input.push(b'\t');
                    input.extend_from_slice(&target);
                    input.push(b'\n');
                    bitfront::distance_at_most(&query, &target, k)
                        .unwrap()
                        .map_or("miss".into(), |n| n.to_string())
                })
                .collect();
            assert_eq!(scores.join(","), expected, "{line}");
            let output = cli(&["distance", "--pairs-tsv", "-", "-k", bound, "-j", "2"], &input, 0);
            let batch: Vec<_> = std::str::from_utf8(&output)
                .unwrap()
                .lines()
                .skip(1)
                .map(|row| {
                    let fields: Vec<_> = row.split('\t').collect();
                    match &fields[5..] {
                        ["ok", score] => *score,
                        ["miss", "."] => "miss",
                        _ => panic!("{row}"),
                    }
                })
                .collect();
            assert_eq!(batch.join(","), expected, "{line}");
        } else if model == "search" {
            let (selection, flags): (_, &[&str]) = match mode {
                "minima" => (search::Mode::Minima, &[]),
                "best" => (search::Mode::Best, &["--best"]),
                "all" => (search::Mode::All, &["--all"]),
                "alignments" => (search::Mode::Alignments, &["--all-alignments"]),
                _ => unreachable!(),
            };
            let panel = Searcher::new(
                &[q.as_bytes()],
                k,
                Options {
                    mode: selection,
                    ..Options::default()
                },
            );
            let args = [&["search", "-p", q, "-k", bound][..], flags].concat();
            if expected == "error" {
                assert!(matches!(panel, Err(search::Error::InvalidCutoff { .. })));
                invoke(&args, b"", 2);
                continue;
            }
            let hits = panel.unwrap().search(t.as_bytes()).unwrap();
            let ends: Vec<_> = hits
                .iter()
                .map(|h| {
                    let strand = if h.strand == Strand::Forward {
                        '+'
                    } else {
                        '-'
                    };
                    format!("{strand}{}:{}", h.alignment.target.end, h.alignment.score)
                })
                .collect();
            assert_eq!(ends.join(","), expected, "{line}");
            let out = String::from_utf8(cli(&args, format!(">ref\n{t}\n").as_bytes(), 0)).unwrap();
            let rows: Vec<_> = out
                .lines()
                .skip(1)
                .map(|row| {
                    let f: Vec<_> = row.split('\t').collect();
                    format!("{}{}:{}", f[3], f[5], f[2])
                })
                .collect();
            assert_eq!(rows.join(","), expected, "{line}");
        } else {
            let mut args = vec!["align", "--output-format", "tsv"];
            match model {
                "unit" => (),
                "affine" => args.extend(["--affine", "4,1,3"]),
                "two" => args.extend(["--two-piece", "4,1,3,4,1"]),
                "invalid" => args.extend(["--affine", "4,1,0"]),
                _ => unreachable!(),
            }
            args.extend(if mode == "free" {
                ["--free-ends", "2,0,0,2"]
            } else {
                ["--mode", mode]
            });
            args.extend([if mode == "local" { "--min-score" } else { "-k" }, bound]);
            let batch = [&args[..], &["--pairs-tsv", "-", "-j", "1"]].concat();
            let data = format!("{q}\t{t}\n");
            args.extend([q, t]);
            if expected == "error" {
                assert!(matches!(
                    Aligner::new(4, 1, 0),
                    Err(bitfront::affine::Error::InvalidPenalties)
                ));
                invoke(&args, b"", 2);
                invoke(&batch, data.as_bytes(), 2);
                continue;
            }
            let output = cli(&batch, data.as_bytes(), 0);
            let rows = std::str::from_utf8(&output).unwrap();
            let row = rows.lines().nth(1).unwrap();
            let fields: Vec<_> = row.split('\t').skip(5).collect();
            if expected == "miss" {
                assert_eq!(fields, ["miss", ".", ".", ".", ".", ".", "."], "{line}");
            } else {
                assert_eq!(fields[0], "ok", "{line}");
                assert_eq!(fields[1..].join(":"), expected, "{line}");
            }
            assert_eq!(
                pair(model, mode, q.as_bytes(), t.as_bytes(), k),
                expected,
                "{line}"
            );
            let out = cli(&args, b"", i32::from(expected == "miss"));
            if expected == "miss" {
                assert!(out.is_empty());
            } else {
                let rows = std::str::from_utf8(&out).unwrap();
                assert_eq!(
                    rows.lines().nth(1).unwrap().replace('\t', ":"),
                    expected,
                    "{line}"
                );
            }
        }
    }
}

fn pair(model: &str, mode: &str, q: &[u8], t: &[u8], k: usize) -> String {
    let short = Gap { open: 1, extend: 3 };
    let long = Gap { open: 4, extend: 1 };
    let hit = match (model, mode) {
        ("unit", "local") => local::align_at_least(q, t, k)
            .unwrap()
            .map(|a| (a.score, a.query, a.target, a.runs)),
        ("unit", _) => {
            let align = match mode {
                "global" => bitfront::align_at_most,
                "prefix" => bitfront::prefix_align_at_most,
                "suffix" => bitfront::suffix_align_at_most,
                "infix" => bitfront::infix_align_at_most,
                _ => unreachable!(),
            };
            align(q, t, k)
                .unwrap()
                .map(|a| (a.score, 0..q.len(), a.target, a.runs))
        }
        ("two", "local") => local::Aligner::two_piece(2, 4, short, long)
            .unwrap()
            .align_at_least(q, t, k)
            .unwrap()
            .map(|a| (a.score, a.query, a.target, a.runs)),
        _ => {
            let ends = match mode {
                "global" => Mode::Global,
                "free" => Mode::EndsFree {
                    query_prefix: 2,
                    query_suffix: 0,
                    target_prefix: 0,
                    target_suffix: 2,
                },
                _ => unreachable!(),
            };
            let mut a = if model == "two" {
                Aligner::two_piece(4, short, long)
            } else {
                Aligner::new(4, 1, 3)
            }
            .unwrap();
            a.align_at_most(q, t, ends, k)
                .unwrap()
                .map(|a| (a.score, a.query, a.target, a.runs))
        }
    };
    let Some((score, q, t, runs)) = hit else {
        return "miss".into();
    };
    let cigar = Cigar::from_runs(&runs, CigarFormat::Extended);
    format!(
        "{score}:{}:{}:{}:{}:{cigar}",
        q.start, q.end, t.start, t.end
    )
}
