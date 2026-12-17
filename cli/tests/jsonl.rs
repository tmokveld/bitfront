use super::invoke;
use serde_json::{Value, json};
use std::fs;

fn rows(bytes: &[u8]) -> Vec<Value> {
    assert!(bytes.ends_with(b"\n"));
    str::from_utf8(bytes)
        .unwrap()
        .lines()
        .map(|line| serde_json::from_str(line).unwrap())
        .collect()
}

#[test]
fn search_round_trips_text_and_reports_byte_coordinates() {
    let pattern = "a\t\"\\\x01é";
    let input = format!("xx{pattern}\nskip\n{pattern}\n");
    let out = invoke(
        &["search", "-p", pattern, "--output-format", "jsonl"],
        input.as_bytes(),
        0,
    );
    let expected = |id, start| {
        json!({
            "pat_id": "pattern", "text_id": id, "cost": 0, "strand": "+",
            "start": start, "end": start + 7, "match_region": pattern, "cigar": "7=",
            "pattern_start": 0, "pattern_end": 7, "pattern_match_region": pattern,
        })
    };
    assert_eq!(rows(&out.stdout), [expected("1", 2), expected("3", 0)]);
}

#[test]
fn sam_changes_reverse_regions_and_paths_but_not_coordinates() {
    let input = b">r\"\\ comment\nCCGATGTT\n>binary\nGA\xffGTT\n";
    for (sam, region, cigar, hex) in [
        (false, "AACATC", "3=1X2=", "414143ff5443"),
        (true, "GATGTT", "2=1X3=", "4741ff475454"),
    ] {
        let mut args = vec![
            "search",
            "-p",
            "AACGTC",
            "-k",
            "1",
            "--best",
            "--output-format",
            "jsonl",
        ];
        if sam {
            args.push("--sam");
        }
        let hits = rows(&invoke(&args, input, 0).stdout);
        assert_eq!(hits.len(), 2);
        assert_eq!(
            hits[0],
            json!({
                "pat_id": "pattern", "text_id": "r\"\\", "cost": 1, "strand": "-",
                "start": 2, "end": 8, "match_region": region, "cigar": cigar,
                "pattern_start": 0, "pattern_end": 6, "pattern_match_region": "AACGTC",
            })
        );
        assert_eq!(hits[1].get("match_region"), Some(&Value::Null));
        assert_eq!(hits[1]["match_region_hex"], hex);
        assert_eq!(hits[1]["pattern_match_region"], "AACGTC");
        assert!(hits[1].get("pattern_match_region_hex").is_none());
    }
}

#[test]
fn clipped_pattern_region_keeps_original_orientation() {
    let out = invoke(
        &[
            "search",
            "-p",
            "AGTTCG",
            "--overhang",
            "0.4",
            "--max-overhang",
            "2",
            "--sam",
            "--output-format",
            "jsonl",
        ],
        b">r\ncgaa\n",
        0,
    );
    assert_eq!(
        rows(&out.stdout),
        [json!({
            "pat_id": "pattern", "text_id": "r", "cost": 0, "strand": "-",
            "start": 0, "end": 4, "match_region": "CGAA", "cigar": "4=",
            "pattern_start": 2, "pattern_end": 6, "pattern_match_region": "TTCG",
        })]
    );
}

#[test]
fn reverse_region_validates_utf8_after_orientation_across_chunks() {
    let pattern = "A".repeat(270);
    let mut input = format!(">r\n{}", "T".repeat(13)).into_bytes();
    input.extend_from_slice(b"\xa9\xc3");
    input.extend_from_slice("T".repeat(255).as_bytes());
    let out = invoke(
        &[
            "search",
            "-p",
            &pattern,
            "-k",
            "2",
            "--best",
            "--output-format",
            "jsonl",
        ],
        &input,
        0,
    );
    let hit = &rows(&out.stdout)[0];
    assert_eq!(
        hit["match_region"],
        format!("{}é{}", "A".repeat(255), "A".repeat(13))
    );
    assert!(hit.get("match_region_hex").is_none());
}

#[test]
fn filter_keeps_binary_records_separate_from_lossless_match_file() {
    let dir = std::env::temp_dir().join(format!("bitfront-jsonl-{}", std::process::id()));
    fs::create_dir(&dir).unwrap();
    let patterns = dir.join("patterns.fa");
    let matches = dir.join("matches.jsonl");
    fs::write(&patterns, b">p\"\\ name\na\x00\xfe\n").unwrap();
    let out = invoke(
        &[
            "filter",
            "-f",
            patterns.to_str().unwrap(),
            "--matches",
            matches.to_str().unwrap(),
            "--output-format",
            "jsonl",
        ],
        b"skip\nxa\x00\xfe\n",
        0,
    );
    let data = fs::read(matches).unwrap();
    fs::remove_dir_all(dir).unwrap();
    assert_eq!(out.stdout, b"xa\x00\xfe\n");
    assert_eq!(
        rows(&data),
        [json!({
            "pat_id": "p\"\\", "text_id": "2", "cost": 0, "strand": "+",
            "start": 1, "end": 4, "match_region": null, "match_region_hex": "6100fe", "cigar": "3=",
            "pattern_start": 0, "pattern_end": 3, "pattern_match_region": null,
            "pattern_match_region_hex": "6100fe",
        })]
    );
}
