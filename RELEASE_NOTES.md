# Release notes

## Unreleased

### Global distance and alignment

- Some literal global Levenshtein scores with unequal lengths can be decided
  by a bounded wavefront in rust-edlib. The two libraries coordinate
  which search handles a displacement. A handoff after a Bitfront
  probe can reuse a certified price without repeating the initial
  wavefront. For a loose upper limit, rust-edlib can retry within
  its existing stack storage before allocating a wide Myers band.
- For affine and two-piece scoring, a script with several separated
  gaps can establish an upper bound. A lower bound charges the
  mandatory length difference, a premium per necessary gap group and
  the substitutions that the remaining budget permits. Direct traceback
  requires a separate argument that the positions are forced.
- Where a zero-opening family of slope `s` is cheapest for every
  relevant length and a mismatch costs at least `2s`, global scoring
  can use an insertion/deletion search. With a nonzero opening,
  capping the mismatch at the cost of two opposing gaps can still
  simplify scores and locations. Recovery retains the original prices.
- A complete script found during solver selection can reduce the
  search limit. An incomplete estimate affects scheduling only.

### Endpoints, local alignment and traceback

- Expensive gap extensions can narrow a free-end search from both
  ends. When few prices are reachable and the allowed start and end
  intervals are narrow, scores and locations can try sparse rows
  before allocating a dense history. Every affordable start remains
  eligible. A partial miss leaves the full search available.
- Other requests can limit candidate regions by finding exact
  words in the part of the query that every path must consume.
- Local searches can crop long overhangs using a minimum similarity.
  Some isolated substitutions and gaps admit direct recovery.
- Sparse histories can store narrow target offsets alongside wide
  score labels. For eligible global searches that visit many score
  layers, an array of prefix prices can replace the completed reaches.
  Recovery uses the same predecessor tests and tie order.

These changes preserve the documented score, inclusive cutoff,
coordinate and alignment conventions. The [mathematical notes](docs/proofs/README.md)
explain conditions, implementation choices and limitations. The
[benchmark workflow](https://github.com/tmokveld/bitfront/actions/workflows/benchmark.yml)
compares public API calls and records the benchmark hosts.

### Measured effects and limitations

The [paired comparisons](docs/proofs/measurements.md#combining-the-two-libraries)
use the pre-integration Bitfront and rust-edlib revisions as the
baseline. On 448 global Levenshtein score requests the new versions
took 76% of the summed time on an EPYC 7763, although 272 requests
were slower. On the 48 structural requests they took 22%. One
additional loose cutoff sent a request through a wide Myers band
and cost 13.28 times as long in that trial. In a separate local
comparison on an Apple M5 Pro, the revised retry reduced that call
from 3.89 ms to 151 µs without a heap allocation.

On a Xeon 8573C the 216 large affine and two-piece displacement
requests all improved. The new versions used about 0.23% of the
summed time for both fresh and reused calls. This panel favors
separated insertions. On 199 weighted recovery requests maximum
live heap fell from 19,087,712 to 697,830 bytes. Savings were
concentrated in a few expensive calls.

On the same local machine, the [sparse start for narrow free ends](docs/proofs/measurements.md#narrow-free-edges-on-apple-silicon)
reduced one reused score at extension price 26 from 49.79 to 1.75 µs.
Across 1,152 requests with varying edges and prices the reused time
sum changed by less than 1%. A further set of controls took about 2%
longer in the initial comparison and finished within 1% of the
control in a three-round repeat. A restart can retain both sparse
and dense buffers.

### Relationship to Rattle and AnTT

The displacement bounds, insertion/deletion reduction, cost-aware
bands and several seed and recovery arguments draw on alignment
research implemented in Rattle with mathematical proofs in AnTT.
Some techniques, including certified partitions and gap pricing,
were already present in the Rust libraries. The research also
provided a way to study those algorithms and their assumptions.

Bitfront uses separate Rust implementations with its own arithmetic,
SIMD dispatch, workspace management, endpoint rules and traceback.
The machine-checked guarantees apply to the corresponding research
programs. The production proofs are written mathematical arguments
supported by differential testing and independent path replay.

This development branch pins rust-edlib to
[efdc062b](https://github.com/tmokveld/rust-edlib/commit/efdc062b97208d39951a1936c6cba67304b6f382)
for testing both libraries together. There is no change to the public API.
