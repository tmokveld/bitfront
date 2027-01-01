# Reviewing correctness in Bitfront

[Browse the inventory by family](inventory.md) or use the commands below
to follow a decision from a contract to a test and back to the source.

## Scope and counting

Start at the result a caller can observe. Follow the Rust exports through
dispatch, each shortcut, the exact fallback and recovery, then through the
CLI, Python and C conversions. Split decisions that can fail independently.
A legal path, an optimal price and the preferred path at that price require
different checks. Cross-check the list against the worked proofs, test
modules, scalar oracles and fuzz entry points. Include arithmetic, resource
refusals and reuse when they can change a result.

One active ID is one obligation, regardless of the number of implementations,
checks or documents attached to it. Count retired IDs separately. Count each
evidence kind at most once per ID. The columns overlap. A test of a particular
case and a comparison with an independent implementation have finite domains.
Neither test counts nor fingerprints establish a universal result.

The inventory classifies files in the library, CLI and binding source trees,
including the Python package, C headers, build inputs and dependency locks.
Within production sources it also requires owners for named Rust `pub fn`
declarations (even in private modules), C ABI definitions and public Python
stub functions, methods and properties. Count each distinct file and name
once, with class qualification for stub members. These are lexical review
targets. Overloads, duplicate Rust method names and conditional builds can
share a target. The list does not attempt to enumerate macro expansions,
re-exports, all fields or the externally reachable API.
It also records the test, oracle, fuzz and documentation inputs used to review
each claim, including the CLI skill transcripts and the 32-bit test runner.
Benchmarks, timing policy, generated binaries, examples, packaging
infrastructure outside those inputs and the internals of dependencies are
outside the enumeration. It cannot count every mathematical fact in the code.
A maintainer must still identify new decisions inside existing operations.

## Find a claim or a change

Run from a source checkout with Python 3.11 or newer. The default check
uses only the standard library and checked-in files. It also works in a
source export without Git, Rust, a build directory or network access.

```sh
python3 tools/proofs.py check
python3 tools/proofs.py show wave-launch
python3 tools/proofs.py impact src/graph/wave.rs
python3 tools/proofs.py impact 'src/graph/wave.rs#required'
python3 tools/proofs.py impact --base HEAD
python3 tools/proofs.py check --json
```

`show` gives the domain, assumptions, boundary example, evidence, open
work and instructions for review. Follow `requires` towards prerequisites
and `used_by` towards callers. `impact` accepts paths to code, arguments,
tests or records. A named reference narrows navigation to its explicit
owners. A real file edit can affect many more claims.

With no paths, `impact` compares the index and working files with a local
commit, defaulting to `HEAD`. It includes untracked, non-ignored inputs
and looks up removed records and paths in the old tree. A rename visits
both paths. A staged change undone only in the working files still appears
in this list. Review fingerprints always describe the **working files**.
Check the staged diff before committing. `direct` and `dependent` answer
what could be affected. `needs_review` lists outstanding reviews across
the entire inventory, including changes outside a path query. A fully
reviewed change can have impact without needing another review.

Add `--verbose` for full details, or `--json` for the summary, selected
records, commands, inputs and diagnostics. Exit 0 means the requested
operation succeeded, 1 means a validation or selected test failed, and
2 means bad usage or an unavailable input such as a missing Git base.
An unavailable comparison never means an empty change. Use explicit
paths when history is shallow. Only `check` establishes a clean inventory.
`run` can exercise pending changes, and `review` can leave a view to
render. Both report outstanding work under `pending`.

## Read the evidence

The [family table](inventory.md) counts each active ID in exactly one
status and in every evidence column it qualifies for.

| Evidence | What the record supplies |
| --- | --- |
| Written | A particular section of an argument. Check its hypotheses against the code. |
| Differential | A named test and the separate calculation it compares. Some check a single field, replay a script or reduce separate scalar calls using shared kernels. |
| Regression | A named check of selected cases, errors, round trips, resource bounds or behavior, without relying on a second calculation for this claim. |

The categories describe available evidence. They say nothing about when
a particular binary last passed. A test can serve different purposes for
different decisions. Supporting files such as fuzz targets add no count.
These records claim no machine-checked model, verified reference, formal
transfer or direct verification of the production program. Separate
evidence would be required for each, with an explicit domain, revision
and trusted boundary. Successful compilation, passing tests and matching
file hashes cannot provide those conclusions.

- **Partial** means a repeatable check covers some part of the obligation.
- **Gap** names a missing argument or comparison. A regression can still
  demonstrate a boundary. Record the missing implication and a check that would supply it.
- **Limit** records an intentional restriction or a conclusion the API
  cannot support. See [consensus accuracy](inventory.md#robust-accuracy).
- **Unavailable** is for relevant evidence that cannot currently be
  assessed. Explain why and how to recover it in `open`. Remove invalid
  references even in this state.

Freshness is a separate question for **every** status. A matching review
means the tracked inputs match the last disposition. An unreviewed change
asks for inspection. It neither refutes the reasoning nor says the code
is wrong.

## Worked examples

### A cheap path and a winning path

Globally align `A` to the single walk `AA` with a positive gap price.
Both `1=1D` and `1D1=` consume the right bytes. The length difference
requires a deletion, so both achieve the minimum. Walking backwards,
a pair wins the tie over a deletion. Only `1D1=` is canonical.
[Feasibility](inventory.md#graph-feasible),
[optimality](inventory.md#graph-optimal) and
[canonicality](inventory.md#graph-canonical) need separate comparisons.
[Checking an exported walk](inventory.md#wire-replay) cannot by itself
establish the last two.

For infix `ABxxxxxCD` against `ZABCD`, the cut just after `Z` leaves
four graph bytes. With mismatch 15, gap lines `3n` and `4+n` and limit
nine, the second line alone buys five inserted bytes. A length filter
using only the first line loses the winning `2=5I2=`.
[Launch](inventory.md#wave-launch) depends on an upper bound on the
longest **connected** suffix. At an [interior offer](inventory.md#wave-reserve)
an already paid insertion can extend at its own rate or switch by paying
a fresh opening. Check [clipped departures](inventory.md#wave-clips)
and [history](inventory.md#wave-history) before changing which ties survive.

```sh
python3 tools/proofs.py run wave-launch wave-reserve wave-clips wave-history
```

If the caller permits nine and the trial stops at seven, the absence
of a hit proves too little. Only [full exhaustion](inventory.md#wave-miss)
through the inclusive limit can settle a miss. A speculative refusal
[restarts the original request](inventory.md#wave-restart). A packed
trial has a [strict arithmetic ceiling](inventory.md#strip-width).
Its [checkpoint replay](inventory.md#strip-replay) must preserve even
the currently losing line across the seam. Compare the cuts, walk and
coalesced edits as well as the score.

### Identical bytes with different requests

`ACGT` equals its reverse complement. Give it one free original query
prefix byte, no other free bytes and maximum cost zero against `ACG`.
Forward can only remove the leading `A`. Reverse can remove the trailing
`T`, so its oriented `0..3` matches and maps to original `1..4`.
Both must select reverse. Reusing the forward miss would be wrong.

```sh
python3 tools/proofs.py run strand-allowances strand-range
for policy in forward reverse both; do
  printf 'ACGT\n' | cargo +1.91.1 run --offline --locked --release --quiet -- \
    graph align tests/fixtures/graph/acg.gfa - --strand "$policy" \
    --free-ends 1,0,0,0 -k0 --output-format jsonl
done
```

Follow [swapped limits](inventory.md#strand-allowances) to
[original ranges](inventory.md#strand-range), then to
[CLI output](inventory.md#cli-graph-rows), [Python](inventory.md#python-strand)
or [C](inventory.md#sdk-strand). An invalid unclipped or clipped DNA
byte and a failure in a required solve have their own
[error rules](inventory.md#strand-errors).

### Two scripts, two strands or two walks?

Return to global `A` against `AA`. The two tied deletion positions
consume exactly the same IDs. Excluding the [entire walk](inventory.md#walk-identity)
leaves no competitor. With infix ends the two exact single-byte
matches consume different IDs and tie. Both cases can have a strict
[strand winner](inventory.md#evidence-outcomes).

On the [parallel graph](../../tests/fixtures/graph/parallel.gfa), both
forward walks spell `ACT`. The second search must keep the other
`C` through the join at `T`, even when it reaches the same terminal
cell as the winner. Excluding tied strands still counts the read.
Excluding tied walks leaves every count at zero except the read,
exclusion and walk-tie totals.

Follow [remaining prices](inventory.md#walk-offers) through
[recovery](inventory.md#walk-recovery) and [orientation choice](inventory.md#walk-choice).
Then check the [filter](inventory.md#support-filter) separately from
[vertex and edge counts](inventory.md#support-counts).

```sh
python3 tools/proofs.py run walk-identity walk-recovery walk-choice support-filter support-counts
```

### An endpoint across a chunk boundary

A ten-byte pattern at distance one can match eleven target bytes. An
end one byte into a new chunk may need ten bytes of history. Suppress
the older ends in the overlap, keep the first new one, and start fresh
at a record boundary. [The scalar comparison](../../tests/search.rs)
also checks the event order on repeated patterns, prepared spans and
dense records. Inspect [chunk ownership](inventory.md#search-chunks)
before [selection](inventory.md#search-minima). Filtering a tied span
after selecting a winner can give a different stream.

### A supported draft that loses

Add `ACCCCC, ACCCT, ACCCCT, ACCCT, ACCCT` using mismatch two and
gap cost 5 + length. The estimate `ACCCCT` has an exact walk. Its
total distance to the reads is four. Robust instead returns the
shorter `ACCCT` with total distance three. Check the
[final decision](consensus.md#when-is-the-generating-word-forced)
separately from the [projection](inventory.md#robust-projection).
A second [example](consensus.md#what-can-two-columns-tell-us)
derives the choice and counts from two-byte reads alone.

```sh
python3 tools/proofs.py run poa-transaction robust-estimation robust-choice robust-accuracy
```

## Record format

Each TOML file under `claims/` contains plain `[family-name]`
headings. Use lowercase ASCII letters in the family, then one or more
hyphen-separated words of lowercase letters or digits. The ID names a
decision, so it can survive a function rename. See the
[wavefront records](claims/wave.toml) for complete examples.

| Field | Required meaning |
| --- | --- |
| `claim`, `for_each` | Observable assertion and quantified domain |
| `boundary`, `assumes` | Equality, tie, coordinate and error conventions, then required premises |
| `case` | A small witness, edge case or failure if a premise is dropped |
| `code` | Nonempty list of whole production paths or `file#declaration` references |
| `contract` | One caller-facing Markdown path with a heading fragment |
| `status`, `open`, `review` | Current disposition, unresolved work and trigger for rechecking |
| `requires` | Optional list of prerequisite IDs, with no cycles |
| `argument` | Optional list of proof articles with heading fragments |
| `compare`, `control` | Optional named comparisons and a required explanation of what they recompute and share |
| `tests` | Optional named regressions. A partial record needs at least one comparison or regression. |
| `support` | Optional list of whole files for shared oracles, fixtures, fuzz inputs and other dependencies |

Prose fields are single-line strings. All reference lists contain distinct
strings. Omit empty lists. Use checkout-relative paths and the simple
heading slugs used in these articles. Code names refer to Rust
declarations or Python stub names such as `Class.method`. Tests use
`file#name` with a Rust test function, Python test method or registered
CTest name. Give each selected test a distinct name within its target.

The [input rules](../../tools/proof_inputs.py) give the exact globs and
lexical recognizers. New source files, named operations, test inputs and
proof articles must have an owner. The proof index, guide, generated
inventory and timing article are outside the worked-argument count.
Files with several responsibilities can have several owners. A bare
file reference covers edits but cannot discharge a named-operation check.

## Add, change or retire an obligation

1. Start with `impact` on the files. Follow callers in both directions.
   Add a new ID for an independently breakable decision. Specify which
   errors, ties and boundary inputs matter. Cite a source, a contract and
   each relevant helper. Record missing evidence explicitly.
2. Run `python3 tools/proofs.py check`. Resolve structural errors and
   inspect each changed input and dependent claim. Revisit the examples
   and prerequisites even when the text of the argument is unchanged.
   Run the selected checks and the applicable platform tests.
3. Supply the exact displayed set of IDs, token and a specific rationale
   after review. For a change affecting just two IDs the form is
   `python3 tools/proofs.py review ID1 ID2 --expect TOKEN --because 'what changed, what was checked and why the claim still holds'`.
   Use the actual explanation. A further edit invalidates the token.
   Review writes [the ledger](reviews.toml) without changing the claims.
4. Run the following from the checkout root and inspect the resulting
   diff including new files. The view is derived from reviewed records.
   Rendering cannot waive a pending review.

```sh
python3 tools/proofs.py render
python3 tools/proofs.py check
python3 tools/test_proofs.py
python3 tools/check.py
```

To split a claim, introduce the successors and redirect dependents to
the exact prerequisites they use. Preserve the old review. Replace the
old active record with a permanent entry in [retired.toml](retired.toml)
under the same ID, giving a nonempty `to` list of active successors and
a `reason`. Do this for a rename too. Update earlier redirects if needed.
For a removed implementation the successor can record the remaining
contract or its limitation. The report retains the retired evidence
kinds outside the active totals. Never reuse a retired ID.

### Running the cited checks

`run` groups selected checks by target. It requires a passing line for
**each** name. Zero tests, a skipped case, a partial match or a failed
process cannot pass the group. Run the displayed command directly to
see detailed failure output. A filter can also match extra tests.

- Rust uses the installed 1.91.1 toolchain, locked dependencies already
  in the Cargo cache, default features, release mode and ignored tests.
  Also check relevant feature and target variants. SIMD tests can return
  early when a feature is absent. A passing line cannot show which
  instructions the machine executed.
- The 32-bit overflow regression for `affine-optimal` runs separately
  with default features disabled. It requires the `wasm32-wasip1` target,
  about 86 MiB for the test input and a Node runtime with WASI preview 1.
  Only the library's explicit 32-bit attribute after `#[test]` selects
  [this runner](../../tools/proof_wasi.cjs). Include it in `support`.
- Python uses the active interpreter. Build [the binding](../python.md)
  from the same sources. Point `BITFRONT_CLI` at the matching executable
  for CLI comparisons and set `BITFRONT_EXPECT` to the actual build
  profile (`baseline` or `v3`) for the profile check. Resource refusal
  cases `python-isolate`, `python-refusal` and `report-refusal` require Linux.
- For C and C++, [build the SDK and consumers](../c-api.md#building-and-testing-from-source)
  before running the selected CTest names. Refresh the build whenever
  the SDK changes. The runner cannot establish the provenance of an
  installed wheel, CLI or compiled consumer.

### What signals drift

SHA-256 covers each referenced source, test and support file in full,
each cited Markdown section including its subsections, and the applicable
manifests, lockfiles, build scripts and Cargo configuration. The SDK
consumer registration and shared fuzz library are inputs for their
respective packages. The claim fingerprint combines
its parsed fields, those input digests and every prerequisite fingerprint.
The ledger stores the last fingerprint, evidence kinds and rationale per
ID. No commit hash, timestamp, generated page or self-hash is needed.

A comment or a sibling function in the same source file can trigger
review. Uncited sections and unrelated files usually do not. This is
a declared dependency graph. It cannot discover an omitted helper,
a different compiler lowering, stale binaries, a flawed oracle or a
mistaken premise. Test discovery is a source check. Conditional
compilation and module wiring still require execution. Local links use
ordinary inline Markdown and ATX headings. External URLs are never
fetched. A standalone export cannot reconstruct an ID deleted together
with all its history. Use `impact --base` during review to detect that
loss against an earlier tree.

## Reproduce two historical alerts

With both commits and their parents available locally, run
`python3 tools/proof_history.py`. It reads Git blobs into temporary
fixtures and reconstructs two small records retrospectively. Neither
historical checkout is claimed to have shipped the inventory.

| Source change | Old evidence and alert | Disposition after inspection |
| --- | --- | --- |
| `93e626c` in `src/graph/wave.rs` | A one-line launch rule and raw suffix check. `wave-launch` changes directly and `wave-clips` depends on it. | Admission now handles two tariffs. Check the maximum affordable length, include the second-line example and use the later expanded argument. |
| `ee682a2` in `src/graph/wave/layout.rs` | The two-line argument and launch checks still apply. Both IDs name the edited file. | The iterator skips exactly the first j real bytes and starts at rank j+1. The comparison bound is unchanged. Retain the claims after reviewing the refactor. |

The demonstration checks for the alert before applying each recorded
disposition. It performs no solver build. Use the named tests above to
check the implementation on the selected tree.
