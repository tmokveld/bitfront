# Bitfront 0.5.0

This release improves global alignment for sequences with long insertions
and deletions, reduces memory use during traceback and updates the
Levenshtein backend to [rust-edlib 0.13.0](https://crates.io/crates/rust-edlib/0.13.0).

## Global alignment

- **Levenshtein distance** — Bitfront and rust-edlib coordinate wavefront
  searches to avoid repeating work when switching algorithms.
- **Affine and two-piece affine scoring** — Bitfront can prove that an
  alignment with several separated gaps is optimal using the length
  difference, gap-opening costs and the number of affordable substitutions.
- **Insertion and deletion distance** — When a linear gap cost is cheapest
  for every relevant length and a substitution costs at least as much as
  two opposing single-byte gaps, Bitfront can use a specialized search.

## Free ends, local alignment and traceback

- Narrow the search from both ends when gap extensions are expensive.
  For short ranges of allowed endpoints, Bitfront can skip unreachable
  scores before allocating a larger workspace.
- Use the minimum local similarity to exclude long overhangs and recover
  some alignments with isolated edits directly.
- Reduce traceback memory by storing compact offsets or prefix costs
  for eligible affine alignments.

## Performance

In paired benchmarks against the pre-integration build, total execution time
fell by 24% across 448 global Levenshtein requests and by 78% across
48 structural requests. Individual results varied. Of the 448 global
requests, 272 took longer.

All 216 long-displacement affine and two-piece requests improved with
both fresh and reused workspaces. This workload favors separated
insertions. Across 199 weighted traceback requests, peak live heap for fresh calls
fell from 19.1 MB to 0.70 MB.

The [measurements](docs/proofs/measurements.md#combining-the-two-libraries)
identify the development revisions, hardware, regressions and subsequent
changes to solver selection.

## Mathematical documentation

We used Rattle and AnTT to study and mechanically check reference
algorithms for displacement bounds, insertion and deletion scoring,
search bands and alignment recovery. The [proofs](docs/proofs/README.md)
explain how these arguments apply to Bitfront. We validate the Rust
implementations separately through differential tests and alignment replay.

No public API changes. Exact scores, inclusive cutoffs, endpoint selection
and alignment tie rules are preserved.

[Full changelog](https://github.com/tmokveld/bitfront/compare/v0.4.1...v0.5.0)
