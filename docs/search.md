# Searching records in Rust

Use `bitfront::search::Searcher` to compile one or more patterns once and reuse them across independent records. Matches never cross record boundaries. For one optimal alignment between two byte slices, see the [pairwise alignment API](../README.md#rust-api).

`Searcher::new(patterns, k, options)` takes a nonempty slice of patterns. The inclusive edit limit `k` must be smaller than every pattern's byte length. Patterns can have different lengths.

```rust
use bitfront::search::{Options, Searcher, Strand};

fn main() -> std::io::Result<()> {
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

## Searching multiple records and allowing overhangs

`search_many` accepts raw records, including lowercase input. Here `TTACG` extends two bases past the start of `ACG`. Clipping those bases at a cost of `0.5` each adds one edit. The searcher rounds down the cost on each side independently.

```rust
use bitfront::search::{Mode, Options, Overhang, Searcher};

fn main() -> std::io::Result<()> {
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

## Streaming and prepared records

Use `contains` if you only need to know whether one record matches. For already normalized records, `search_prepared` skips case normalization. To process results in record order without collecting all hits, use `visit_batch` with reusable `Buffers`. Both prepared interfaces require uppercase input when case folding is enabled and still recognize IUPAC ambiguity codes.

## Exploring alternative paths

`search_all_alignments` returns distinct paths within the cutoff regardless of the configured mode. The number of paths can grow exponentially. To avoid collecting them, use `visit_alignments(text, true, |complete, hit| …)`. During backward traceback, `complete` is `false` while the callback sees only the suffix built so far. Return `Continuation::Prune` to skip its extensions, `Continuation::Continue` to explore them or `Continuation::Break` to stop the entire search.
