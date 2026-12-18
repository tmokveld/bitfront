# Searching records in Rust

Use `bitfront::search::Searcher` to compile one or more patterns once and reuse them across independent records. Matches never cross record boundaries. For one optimal alignment between two byte slices, see the [pairwise alignment API](../README.md#rust-api).

`Searcher::new(patterns, k, options)` takes a nonempty slice of patterns. The inclusive edit limit `k` must be smaller than every pattern's byte length. Patterns can have different lengths.

```rust
use bitfront::search::{Options, Searcher, Strand};

fn main() -> Result<(), bitfront::search::Error> {
    let searcher = Searcher::new(&[b"AAC"], 0, Options::default())?;
    let hits = searcher.search(b"ttgttcc")?;
    assert_eq!(hits[0].strand, Strand::Reverse);
    assert_eq!(hits[0].alignment.target, 2..5); // GTT is the reverse complement of AAC.
    Ok(())
}
```

`Options::default()` uses case-insensitive IUPAC matching on both strands. At most 20% of each matched target span may be `N`. Use `Options::literal()` for case-sensitive byte matching on the forward strand.

## Choosing which hits to report

Set `Options::mode` to choose what the searcher reports for each pattern and record.

| Mode | Hits |
| --- | --- |
| `Mode::Minima` (default) | The rightmost end of each local minimum in edit distance, separately for each strand. |
| `Mode::Best` | One lowest-cost hit. Ties favor the forward strand, then the earliest end. |
| `Mode::All` | One optimal path per qualifying end, including overlaps. |
| `Mode::Alignments` | Distinct paths within the cutoff, including nonoptimal alternatives. |

For a worked example of `All`, see [why approximate search keeps every qualifying end](proofs/lossless-search.md). It follows a literal match across a window boundary and explains how a dense scan can take over without losing or repeating hits.

In IUPAC mode, `max_n_frac` applies to the target span, not the whole record. `Minima`, `Best` and `All` test the chosen optimal path at each end before selecting hits. A rejected end breaks a plateau. Tied paths at one end need not have the same start. Use `Alignments` to test each distinct path separately; an exact match with too many `N` bases can leave a shorter, higher-cost path admissible.

## Searching multiple records and allowing overhangs

`search_many` accepts raw records, including lowercase input. Here `TTACG` extends two bases past the start of `ACG`. Clipping those bases at a cost of `0.5` each adds one edit. The searcher rounds down the cost on each side independently.

```rust
use bitfront::search::{Mode, Options, Overhang, Searcher};

fn main() -> Result<(), bitfront::search::Error> {
    let options = Options {
        mode: Mode::Best,
        reverse_complement: false,
        overhang: Some(Overhang { cost: 0.5, max: Some(2) }),
        ..Options::default()
    };
    let panel = Searcher::new(&[b"TTACG", b"CATG"], 1, options)?;
    let hits = panel.search_many(&[b"ACG".as_slice(), b"catg"])?;
    assert_eq!(hits[0].pattern, 2..5);
    assert_eq!(hits[0].alignment.target, 0..3);
    assert_eq!(hits[0].alignment.score, 1);
    Ok(())
}
```

Each `Match` identifies the pattern and record by their zero-based `pattern_index` and `text_index`. `pattern` is the aligned range in the original pattern. `alignment.target` is the range in the forward record, even on the reverse strand. Both ranges exclude their end. The edit path follows the forward record.

Right clips count as successive ends after the last real target byte. `Event::Endpoint` reports that byte's exclusive end and the extra length separately as `right_clip`.

## Streaming and prepared records

Use `contains` if you only need to know whether one record matches. For already normalized records, `search_prepared` skips case normalization. To process results in record order without collecting all hits, use `visit_batch` with reusable `Buffers`. Both prepared interfaces require uppercase input when case folding is enabled and still recognize IUPAC ambiguity codes.

The searcher may borrow the input patterns. Collected matches own their paths. `Buffers` retain capacity across calls, including calls with a different searcher; drop them to release the storage.

## Handling errors

`Searcher::new` returns a `bitfront::search::Error` for invalid settings. Pattern errors include the zero-based index in the original panel. A failure while computing an alignment is `search::Error::Alignment(bitfront::Error)`. A search with no hits succeeds.

`visit_batch` calls the visitor on the calling thread. It returns `VisitError::Search` for search failures or `VisitError::Visitor(e)` for the first visitor error, with no further events. The visitor chooses the type of `e`. If it cannot fail, return `Ok::<_, std::convert::Infallible>(())`; `?` then works in a function returning `Result<_, search::Error>`.

For a visitor that writes output, `?` also works in a function returning `std::io::Result`. Invalid settings convert to `InvalidInput`, alignment failures to `Other`, and visitor I/O errors pass through unchanged, including `BrokenPipe`.

```rust
use bitfront::search::{Buffers, Detail, Event, Options, Searcher};
use std::io::{self, Write};

fn write_matches(out: &mut impl Write) -> io::Result<()> {
    let panel = Searcher::new(&[b"AC"], 0, Options::literal())?;
    let records = [*b"TT", *b"AC"];
    panel.visit_batch(&records, &mut Buffers::default(), Detail::Presence, |i, event| {
        match event {
            Event::End { found: true } => writeln!(out, "{i}"),
            _ => Ok(()),
        }
    })?;
    Ok(())
}
```

## Exploring alternative paths

`search_all_alignments` returns distinct paths within the cutoff regardless of the configured mode. It excludes target-only gaps at either end, opposing gaps without an intervening match, and detours that break up an admissible exact run. The number of paths can grow exponentially.

To avoid collecting them, use `visit_alignments(text, true, |complete, hit| …)`. This can still require a quadratic score matrix in the pattern length for an inexact hit. During backward traceback, `complete` is `false` while the callback sees only the suffix built so far. Return `Continuation::Prune` to skip its extensions, `Continuation::Continue` to explore them or `Continuation::Break` to stop the entire search.
