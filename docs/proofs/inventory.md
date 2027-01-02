# Correctness inventory

[Scope, interpretation and review procedure](coverage.md)

385 active obligations and 0 retired IDs. Evidence columns overlap. Each counts distinct active IDs. Each record links the decision to assumptions, boundary cases and review triggers. Use the command line for named functions and runnable checks.

The scan covers 232 source and build files, 700 named operations, 142 check inputs and 14 proof articles.

| Family | Active | Written | Differential | Regression | Partial | Gap | Limit | Unavailable |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| [affine](#affine) | 16 | 12 | 16 | 16 | 16 | 0 | 0 | 0 |
| [batch](#batch) | 3 | 3 | 2 | 3 | 3 | 0 | 0 | 0 |
| [cli](#cli) | 25 | 0 | 2 | 25 | 23 | 0 | 2 | 0 |
| [consensus](#consensus) | 7 | 7 | 6 | 7 | 7 | 0 | 0 | 0 |
| [cut](#cut) | 6 | 6 | 6 | 6 | 6 | 0 | 0 | 0 |
| [ends](#ends) | 13 | 13 | 12 | 1 | 13 | 0 | 0 | 0 |
| [evidence](#evidence) | 4 | 3 | 2 | 4 | 4 | 0 | 0 | 0 |
| [flank](#flank) | 3 | 1 | 3 | 3 | 3 | 0 | 0 | 0 |
| [front](#front) | 16 | 14 | 16 | 16 | 16 | 0 | 0 | 0 |
| [graph](#graph) | 13 | 11 | 10 | 12 | 13 | 0 | 0 | 0 |
| [grid](#grid) | 19 | 18 | 19 | 13 | 19 | 0 | 0 | 0 |
| [guide](#guide) | 13 | 13 | 13 | 9 | 13 | 0 | 0 | 0 |
| [infix](#infix) | 9 | 8 | 7 | 9 | 9 | 0 | 0 | 0 |
| [local](#local) | 24 | 10 | 24 | 14 | 24 | 0 | 0 | 0 |
| [pairs](#pairs) | 5 | 0 | 3 | 5 | 5 | 0 | 0 | 0 |
| [panel](#panel) | 7 | 6 | 4 | 7 | 7 | 0 | 0 | 0 |
| [partition](#partition) | 7 | 7 | 5 | 7 | 7 | 0 | 0 | 0 |
| [path](#path) | 4 | 0 | 3 | 3 | 4 | 0 | 0 | 0 |
| [period](#period) | 3 | 3 | 3 | 3 | 3 | 0 | 0 | 0 |
| [poa](#poa) | 11 | 8 | 11 | 11 | 11 | 0 | 0 | 0 |
| [python](#python) | 22 | 0 | 4 | 22 | 22 | 0 | 0 | 0 |
| [region](#region) | 8 | 8 | 7 | 8 | 8 | 0 | 0 | 0 |
| [report](#report) | 10 | 0 | 7 | 10 | 10 | 0 | 0 | 0 |
| [robust](#robust) | 23 | 15 | 18 | 16 | 22 | 0 | 1 | 0 |
| [sdk](#sdk) | 13 | 0 | 2 | 13 | 12 | 0 | 1 | 0 |
| [search](#search) | 23 | 19 | 22 | 23 | 22 | 0 | 1 | 0 |
| [shortcut](#shortcut) | 11 | 11 | 11 | 11 | 11 | 0 | 0 | 0 |
| [strand](#strand) | 5 | 5 | 4 | 5 | 5 | 0 | 0 | 0 |
| [strip](#strip) | 16 | 16 | 15 | 16 | 16 | 0 | 0 | 0 |
| [support](#support) | 6 | 6 | 3 | 6 | 6 | 0 | 0 | 0 |
| [unit](#unit) | 16 | 14 | 16 | 15 | 16 | 0 | 0 | 0 |
| [walk](#walk) | 9 | 9 | 7 | 9 | 9 | 0 | 0 | 0 |
| [wave](#wave) | 11 | 11 | 8 | 11 | 11 | 0 | 0 | 0 |
| [wire](#wire) | 4 | 2 | 2 | 4 | 3 | 0 | 1 | 0 |
| Total | 385 | 259 | 293 | 343 | 379 | 0 | 6 | 0 |

## affine

[Full records](claims/affine.toml)

### affine-absent

A forward infix diagonal with target-wide absent mismatching symbols can certify price, but only strict gap domination can fix that placement.

**Partial** The placement proof is specific to this trial and earliest phase. The ordinary sparse infix solver has independent requirements.

**Comparison** Score every candidate by complete-gap DP on infix inputs where missing bytes cluster, then add an exact copy elsewhere.

[Record](claims/affine.toml#L295) · [Contract](../../docs/alignment.md#affine-gap-penalties)

* Source — [src/affine/compute/proof.rs](../../src/affine/compute/proof.rs), [src/affine/compute.rs](../../src/affine/compute.rs)
* Compare — [src/affine/tests/specialization.rs](../../src/affine/tests/specialization.rs)
* Regression — [src/affine/tests/specialization.rs](../../src/affine/tests/specialization.rs), [src/affine/tests.rs](../../src/affine/tests.rs)
* Requires [affine-drift](#affine-drift)
* Used by [affine-optimal](#affine-optimal)

### affine-drift

The distance between the legal start and end bands requires at least that many gap bytes. A compatible one-gap script attains the resulting lower bound.

**Partial** The worked length argument is global. Free ends require the actual diagonal bands and enough ordered paired positions.

**Comparison** Check bounded results against a matrix without the drift screen, over all small allowances and asymmetric flanks.

[Record](claims/affine.toml#L163) · [Contract](../../docs/alignment.md#aligning-an-overlap) · [Argument 1](../../docs/proofs/affine-proofs.md#direct-proof-a-lower-bound-from-the-sequence-lengths) · [Argument 2](../../docs/proofs/affine-proofs.md#general-bound-for-affine-and-two-piece-gaps)

* Source — [src/affine/compute.rs](../../src/affine/compute.rs)
* Compare — [src/affine/tests.rs](../../src/affine/tests.rs)
* Regression — [src/affine/tests.rs](../../src/affine/tests.rs)
* Requires [affine-edges](#affine-edges), [affine-units](#affine-units)
* Used by [affine-absent](#affine-absent), [affine-literal](#affine-literal), [affine-one](#affine-one), [affine-piece](#affine-piece), [front-return](#front-return), [grid-band](#grid-band), [shortcut-premiums](#shortcut-premiums)

### affine-edges

An affine placement starts on an allowed axis and ends on an allowed final row or column. Free bytes are excluded from score and runs.

**Partial** The diagonal description assumes real coordinates. A gap-only endpoint can be legal even when the query and target have no paired column.

**Comparison** Enumerate legal axis endpoints in a scalar matrix for small inputs and asymmetric free allowances in both directions.

[Record](claims/affine.toml#L68) · [Contract](../../docs/alignment.md#aligning-an-overlap) · [Argument 1](../../docs/proofs/advanced-affine.md#several-free-starts-and-ends)

* Source — [src/affine/mod.rs](../../src/affine/mod.rs), [src/affine/compute.rs](../../src/affine/compute.rs), [src/wavefront.rs](../../src/wavefront.rs), [src/affine/wavefront.rs](../../src/affine/wavefront.rs)
* Compare — [src/affine/tests.rs](../../src/affine/tests.rs)
* Regression — [src/affine/tests.rs](../../src/affine/tests.rs)
* Requires [affine-prices](#affine-prices)
* Used by [affine-drift](#affine-drift), [affine-location](#affine-location), [affine-zero](#affine-zero), [front-offers](#front-offers), [front-seed-price](#front-seed-price), [grid-free-screen](#grid-free-screen), [pairs-engine](#pairs-engine)

### affine-literal

The short global literal fast path settles only equality, one mandatory gap or one provably cheapest substitution.

**Partial** Declining the shortcut makes no claim about the optimum. Its length gate also keeps it inside the public coordinate domain.

**Comparison** Compare shortcut results with independent whole-gap and scalar global prices on short literal pairs.

[Record](claims/affine.toml#L197) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/affine-proofs.md#direct-proof-a-lower-bound-from-the-sequence-lengths) · [Argument 2](../../docs/proofs/affine-proofs.md#equal-lengths)

* Source — [src/affine/mod.rs](../../src/affine/mod.rs), [src/wavefront.rs](../../src/wavefront.rs), [src/affine/compute.rs](../../src/affine/compute.rs)
* Compare — [src/affine/tests.rs](../../src/affine/tests.rs)
* Regression — [src/affine/tests.rs](../../src/affine/tests.rs)
* Requires [affine-drift](#affine-drift), [path-ops](#path-ops)
* Used by [affine-optimal](#affine-optimal), [shortcut-elementary](#shortcut-elementary)

### affine-location

Locate returns the minimum-priced placement ranked by earliest target end, latest query end, latest target start and earliest query start, in that order.

**Partial** Endpoint ordering does not rank every edit path. The reverse start search must attain the very same price.

**Comparison** Carry the preferred start forward through a complete-gap table and rank terminal candidates independently of traceback.

[Record](claims/affine.toml#L104) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/advanced-affine.md#several-free-starts-and-ends)

* Source — [src/affine/mod.rs](../../src/affine/mod.rs), [src/affine/compute.rs](../../src/affine/compute.rs)
* Compare — [src/affine/tests.rs](../../src/affine/tests.rs)
* Regression — [src/affine/tests.rs](../../src/affine/tests.rs), [src/affine/tests/specialization.rs](../../src/affine/tests/specialization.rs)
* Requires [affine-edges](#affine-edges), [affine-units](#affine-units)
* Used by [affine-replay](#affine-replay), [affine-reprice](#affine-reprice), [affine-rolling](#affine-rolling), [front-band](#front-band), [front-free](#front-free), [grid-free](#grid-free)

### affine-one

A fixed-end one-gap scan can settle only the prices for which a better multi-run placement has been excluded.

**Partial** The strict eligibility boundary and the weak comparison of an already feasible script with a lower bound serve different purposes.

**Comparison** Use scalar global and complete-gap scores when a second opening may tie, including exact and one-below budgets.

[Record](claims/affine.toml#L259) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/advanced-affine.md#when-only-one-gap-can-fit) · [Argument 2](../../docs/proofs/advanced-affine.md#testing-the-only-affordable-opening-first) · [Argument 3](../../docs/proofs/affine-proofs.md#unequal-lengths)

* Source — [src/affine/compute/proof.rs](../../src/affine/compute/proof.rs), [src/affine/compute.rs](../../src/affine/compute.rs), [src/affine/compute/adaptive.rs](../../src/affine/compute/adaptive.rs)
* Compare — [src/affine/tests/specialization.rs](../../src/affine/tests/specialization.rs), [src/affine/compute/sparse_tests.rs](../../src/affine/compute/sparse_tests.rs)
* Regression — [src/affine/compute/sparse_tests.rs](../../src/affine/compute/sparse_tests.rs), [src/affine/compute/adaptive.rs](../../src/affine/compute/adaptive.rs), [src/affine/tests.rs](../../src/affine/tests.rs)
* Requires [affine-drift](#affine-drift)
* Used by [affine-optimal](#affine-optimal), [shortcut-elementary](#shortcut-elementary)

### affine-optimal

Each weighted public cost is the minimum over legal placements, independent of the chosen exact route. A bounded absence excludes all affordable placements.

**Partial** This is an end-to-end obligation. The cited arguments cover particular paths. No single comparison exercises all dispatch combinations.

**Comparison** Use complete-gap placement DP and a separate scalar global recurrence for larger cases. Check misses around each optimum.

[Record](claims/affine.toml#L381) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/affine-proofs.md#scoring-and-notation) · [Argument 2](../../docs/proofs/advanced-affine.md#finishing-a-bounded-trial)

* Source — [src/affine/mod.rs](../../src/affine/mod.rs), [src/affine/compute.rs](../../src/affine/compute.rs), [src/affine/compute/adaptive.rs](../../src/affine/compute/adaptive.rs), [src/affine/grid.rs](../../src/affine/grid.rs)
* Compare — [src/affine/tests.rs](../../src/affine/tests.rs), [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs)
* Regression — [src/affine/tests.rs](../../src/affine/tests.rs)
* Requires [affine-literal](#affine-literal), [affine-absent](#affine-absent), [affine-piece](#affine-piece), [affine-one](#affine-one), [front-band](#front-band), [front-free](#front-free), [front-events](#front-events), [front-compose](#front-compose), [shortcut-forced](#shortcut-forced), [shortcut-indel-stripe](#shortcut-indel-stripe), [shortcut-trial](#shortcut-trial), [cut-excess](#cut-excess), [grid-layout](#grid-layout), [guide-decline](#guide-decline), [period-lift](#period-lift)
* Used by [affine-replay](#affine-replay), [affine-rolling](#affine-rolling), [pairs-limit](#pairs-limit)

### affine-piece

Suppressing a second price line preserves every needed price through the last budget below a possible strict improvement.

**Partial** A partial probe below the requested budget must restart both lines. Path reduction also requires compatible single histories and excludes split recovery.

**Comparison** Keep both lines in the reference gap minimum at every length before comparing calls around the crossover.

[Record](claims/affine.toml#L228) · [Contract](../../docs/alignment.md#charging-less-per-base-for-long-gaps) · [Argument 1](../../docs/proofs/advanced-affine.md#when-one-gap-formula-suffices)

* Source — [src/affine/mod.rs](../../src/affine/mod.rs), [src/affine/compute.rs](../../src/affine/compute.rs), [src/affine/compute/dense.rs](../../src/affine/compute/dense.rs)
* Compare — [src/affine/tests.rs](../../src/affine/tests.rs), [src/affine/tests/specialization.rs](../../src/affine/tests/specialization.rs)
* Regression — [src/affine/tests/specialization.rs](../../src/affine/tests/specialization.rs)
* Requires [affine-drift](#affine-drift)
* Used by [affine-optimal](#affine-optimal), [affine-sparse-trial](#affine-sparse-trial), [front-meet](#front-meet), [shortcut-indel](#shortcut-indel)

### affine-prices

Each maximal nonempty gap costs the lesser complete open-plus-length price of the enabled lines. Literal matches are free and every unequal pair pays X.

**Partial** The scalar oracle prices whole gaps in u128 on finite inputs. A per-cell minimum alone loses the more expensive open continuation.

**Comparison** Use a wide scalar matrix that enumerates every nonempty gap length and prices both complete pieces.

[Record](claims/affine.toml#L1) · [Contract](../../docs/alignment.md#charging-less-per-base-for-long-gaps) · [Argument 1](../../docs/proofs/affine-proofs.md#scoring-and-notation) · [Argument 2](../../docs/proofs/affine-proofs.md#general-bound-for-affine-and-two-piece-gaps)

* Source — [src/affine/mod.rs](../../src/affine/mod.rs), [src/affine/compute.rs](../../src/affine/compute.rs)
* Compare — [src/affine/tests.rs](../../src/affine/tests.rs)
* Regression — [src/affine/tests.rs](../../src/affine/tests.rs), [src/affine/tests/specialization.rs](../../src/affine/tests/specialization.rs)
* Used by [affine-edges](#affine-edges), [affine-reprice](#affine-reprice), [affine-units](#affine-units), [cut-index](#cut-index), [front-offers](#front-offers), [front-seed-price](#front-seed-price), [grid-model](#grid-model), [pairs-engine](#pairs-engine)

### affine-replay

Weighted traceback returns a feasible path at the minimum price, ending at the preferred target and query coordinates.

**Partial** Replay establishes feasibility. The price comparison and preferred endpoint checks must still run even for a perfectly replayable result.

**Comparison** Recompute consumption and run prices on the selected spans, then compare ranges and price with scalar optima.

[Record](claims/affine.toml#L439) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/traceback.md#recovering-the-whole-run) · [Argument 2](../../docs/proofs/traceback.md#the-same-split-at-a-grid-checkpoint)

* Source — [src/affine/mod.rs](../../src/affine/mod.rs), [src/affine/trace.rs](../../src/affine/trace.rs), [src/affine/grid/trace.rs](../../src/affine/grid/trace.rs)
* Compare — [src/affine/tests.rs](../../src/affine/tests.rs), [src/affine/grid/tests.rs](../../src/affine/grid/tests.rs), [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs)
* Regression — [src/affine/tests.rs](../../src/affine/tests.rs)
* Requires [affine-optimal](#affine-optimal), [affine-location](#affine-location), [front-compose](#front-compose), [grid-seam](#grid-seam), [guide-repair](#guide-repair), [period-lift](#period-lift), [path-ops](#path-ops)
* Used by [affine-summary](#affine-summary), [local-global](#local-global), [pairs-ranges](#pairs-ranges), [robust-mask](#robust-mask)

### affine-reprice

Capping a strictly overpriced mismatch at twice the cheapest one-byte gap preserves score and location at every fixed pair of endpoints.

**Partial** Neither a trace nor its match count can reuse substitution choices from repriced history.

**Comparison** Compute the preferred answer using the original mismatch price and all gap lengths, including overcharged substitutions.

[Record](claims/affine.toml#L320) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/advanced-affine.md#capping-a-costly-substitution)

* Source — [src/affine/compute/reprice.rs](../../src/affine/compute/reprice.rs), [src/affine/compute.rs](../../src/affine/compute.rs), [src/affine/compute/band.rs](../../src/affine/compute/band.rs), [src/affine/mod.rs](../../src/affine/mod.rs)
* Compare — [src/affine/compute/reprice.rs](../../src/affine/compute/reprice.rs)
* Regression — [src/affine/tests/specialization.rs](../../src/affine/tests/specialization.rs), [src/affine/tests.rs](../../src/affine/tests.rs)
* Requires [affine-prices](#affine-prices), [affine-units](#affine-units), [affine-location](#affine-location)
* Used by [affine-sparse-trial](#affine-sparse-trial), [front-band](#front-band)

### affine-rolling

A cost or location search does not construct an edit path to choose its answer.

**Partial** The path-work counters cover specific engines. Scratch retention, private temporary arrays and allocation failure still need separate resource checks.

**Comparison** Compare with scalar prices and check workspace or recovery activity separately. Scalar price agreement cannot exclude extra path work.

[Record](claims/affine.toml#L526) · [Contract](../../docs/alignment.md#affine-gap-penalties)

* Source — [src/affine/mod.rs](../../src/affine/mod.rs), [src/affine/compute.rs](../../src/affine/compute.rs), [src/affine/compute/adaptive.rs](../../src/affine/compute/adaptive.rs), [src/affine/grid.rs](../../src/affine/grid.rs), [src/affine/grid/strip/scan.rs](../../src/affine/grid/strip/scan.rs), [src/affine/grid/period.rs](../../src/affine/grid/period.rs)
* Compare — [src/affine/grid/tests.rs](../../src/affine/grid/tests.rs), [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs)
* Regression — [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs), [src/affine/grid/tests.rs](../../src/affine/grid/tests.rs), [src/affine/grid/period/tests.rs](../../src/affine/grid/period/tests.rs), [src/affine/tests.rs](../../src/affine/tests.rs)
* Requires [affine-optimal](#affine-optimal), [affine-location](#affine-location), [guide-price](#guide-price), [period-lift](#period-lift)

### affine-sparse-trial

A cheaper early sparse search supplies a final hit only after covering all cheaper prices. A partial miss preserves the original request.

**Partial** Correct outcome still depends on the complete engine after a refusal and on old history being inaccessible.

**Comparison** Compare sparse and restarted weighted calls with full scalar optima in original units on global and free-end inputs.

[Record](claims/affine.toml#L349) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/advanced-affine.md#sparse-scores-before-a-dense-ring) · [Argument 2](../../docs/proofs/advanced-affine.md#several-free-starts-and-ends)

* Source — [src/affine/compute.rs](../../src/affine/compute.rs), [src/affine/compute/reprice.rs](../../src/affine/compute/reprice.rs), [src/affine/compute/dense.rs](../../src/affine/compute/dense.rs)
* Compare — [src/affine/compute/reprice.rs](../../src/affine/compute/reprice.rs), [src/affine/compute/sparse_tests.rs](../../src/affine/compute/sparse_tests.rs)
* Regression — [src/affine/tests.rs](../../src/affine/tests.rs)
* Requires [affine-reprice](#affine-reprice), [affine-piece](#affine-piece), [affine-zero](#affine-zero)
* Used by [front-return](#front-return)

### affine-summary

A summary equals the ranges, price and number of equal bytes of the path that align would return, including ties under every successful limit.

**Partial** Tested stability within the supported caller and build. There is no single promised edit order across all implementations.

**Comparison** Derive counts, ranges and price by replaying the returned script and compare summaries at and above the optimum.

[Record](claims/affine.toml#L489) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/traceback.md#the-same-split-at-a-grid-checkpoint)

* Source — [src/affine/mod.rs](../../src/affine/mod.rs), [src/affine/trace.rs](../../src/affine/trace.rs), [src/affine/grid/trace.rs](../../src/affine/grid/trace.rs), [src/affine/grid/strip/scan.rs](../../src/affine/grid/strip/scan.rs), [src/affine/grid/period.rs](../../src/affine/grid/period.rs)
* Compare — [src/affine/tests.rs](../../src/affine/tests.rs), [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs), [src/affine/grid/tests.rs](../../src/affine/grid/tests.rs)
* Regression — [src/affine/tests.rs](../../src/affine/tests.rs), [src/affine/grid/tests.rs](../../src/affine/grid/tests.rs)
* Requires [affine-replay](#affine-replay), [grid-layout](#grid-layout)

### affine-units

Dividing by a common positive price unit preserves all attainable prices and inclusive bounded observations after rescaling.

**Partial** The 32-bit-only compulsory-gap test needs a matching target. A 64-bit run cannot establish 32-bit intermediate safety.

**Comparison** Compute whole-gap prices in original units across common factors and compare bounded public results.

[Record](claims/affine.toml#L36) · [Contract](../../docs/alignment.md#affine-gap-penalties)

* Source — [src/affine/mod.rs](../../src/affine/mod.rs), [src/affine/compute.rs](../../src/affine/compute.rs)
* Compare — [src/affine/tests.rs](../../src/affine/tests.rs)
* Regression — [src/affine/tests.rs](../../src/affine/tests.rs), [src/affine/tests/specialization.rs](../../src/affine/tests/specialization.rs)
* Requires [affine-prices](#affine-prices)
* Used by [affine-drift](#affine-drift), [affine-location](#affine-location), [affine-reprice](#affine-reprice), [affine-zero](#affine-zero), [cut-join](#cut-join), [front-offset](#front-offset), [grid-model](#grid-model)

### affine-zero

Zero-budget containment finds the first eligible optimal diagonal, including a last valid placement and empty span.

**Partial** Literal containment relies on backend first-occurrence semantics and a bounded reverse search.

**Comparison** Compare with the scalar optimum over all permitted placements, including exact containment at a boundary.

[Record](claims/affine.toml#L136) · [Contract](../../docs/alignment.md#aligning-an-overlap)

* Source — [src/affine/compute.rs](../../src/affine/compute.rs), [src/affine/wavefront.rs](../../src/affine/wavefront.rs)
* Compare — [src/affine/tests.rs](../../src/affine/tests.rs), [src/affine/tests/specialization.rs](../../src/affine/tests/specialization.rs)
* Regression — [src/affine/tests.rs](../../src/affine/tests.rs)
* Requires [affine-edges](#affine-edges), [affine-units](#affine-units)
* Used by [affine-sparse-trial](#affine-sparse-trial)


## batch

[Full records](claims/batch.toml)

### batch-order

Serial and parallel execution produce exactly one result per input, preserving errors and positions.

**Partial** The scheduler and mutex implementation are trusted. Tests cannot enumerate all interleavings.

**Comparison** Index scalar calls by input position before comparing whole serial and parallel result vectors, including errors.

[Record](claims/batch.toml#L39) · [Contract](../../docs/graph.md#align-independent-reads-in-order) · [Argument 1](../../docs/proofs/graph-alignment.md#ordered-queries-on-a-fixed-graph)

* Source — [src/graph/batch.rs](../../src/graph/batch.rs), [src/graph/batch/strands.rs](../../src/graph/batch/strands.rs)
* Compare — [tests/graph_batch.rs](../../tests/graph_batch.rs)
* Regression — [tests/graph_batch.rs](../../tests/graph_batch.rs), [src/graph/batch.rs](../../src/graph/batch.rs)
* Requires [batch-request](#batch-request), [strand-choice](#strand-choice)
* Used by [batch-window](#batch-window), [sdk-slots](#sdk-slots)

### batch-request

Each graph batch slot uses its own complete request, with identical semantics to the scalar objective.

**Partial** Scalar comparisons cannot detect an error common to both dispatchers. Check overrides in each caller separately.

**Comparison** Replay scripts on small raw paths and compare stranded reductions with separate scalar calls. Scalar calls share the kernels.

[Record](claims/batch.toml#L1) · [Contract](../../docs/graph.md#align-independent-reads-in-order) · [Argument 1](../../docs/proofs/graph-alignment.md#ordered-queries-on-a-fixed-graph)

* Source — [src/graph/batch.rs](../../src/graph/batch.rs), [src/graph/adaptive.rs](../../src/graph/adaptive.rs), [src/graph/batch/strands.rs](../../src/graph/batch/strands.rs)
* Compare — [src/graph/tests/batch.rs](../../src/graph/tests/batch.rs), [tests/graph_batch.rs](../../tests/graph_batch.rs)
* Regression — [tests/graph_batch.rs](../../tests/graph_batch.rs), [src/graph/batch.rs](../../src/graph/batch.rs)
* Requires [strand-errors](#strand-errors), [graph-optimal](#graph-optimal), [region-fallback](#region-fallback), [strip-index](#strip-index)
* Used by [batch-order](#batch-order), [cli-graph](#cli-graph), [evidence-separation](#evidence-separation), [python-capture](#python-capture), [sdk-request](#sdk-request)

### batch-window

Dropping or pausing an ordered graph stream cannot start an additional result group. Every nonempty group makes progress.

**Partial** The window bounds pending walks. It cannot bound total process memory or caller-owned output.

[Record](claims/batch.toml#L67) · [Contract](../../docs/graph.md#predict-pending-walk-storage) · [Argument 1](../../docs/proofs/graph-alignment.md#bounding-pending-paths)

* Source — [src/graph/batch.rs](../../src/graph/batch.rs), [src/graph/batch/strands.rs](../../src/graph/batch/strands.rs)
* Regression — [tests/graph_batch.rs](../../tests/graph_batch.rs), [tests/graph_strands.rs](../../tests/graph_strands.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Requires [batch-order](#batch-order), [strip-merge](#strip-merge)
* Used by [cli-graph-errors](#cli-graph-errors), [evidence-order](#evidence-order), [python-delivery](#python-delivery), [walk-window](#walk-window)


## cli

[Full records](claims/cli.toml)

### cli-bounded

Template input and diverse construction count decoded stream bytes as well as complete observations, stopping on the first excess or decoding error.

**Partial** The decoded size cap bounds batch parsing. The decoder and allocator may use extra memory. Ordinary progressive consensus retains its streaming behavior.

[Record](claims/cli.toml#L643) · [Contract](../../docs/cli.md#estimating-a-template)

* Source — [cli/src/input.rs](../../cli/src/input.rs), [cli/src/consensus.rs](../../cli/src/consensus.rs)
* Regression — [cli/tests/consensus.rs](../../cli/tests/consensus.rs)
* Requires [cli-decode](#cli-decode), [cli-fasta](#cli-fasta), [cli-fastq](#cli-fastq), [robust-collection](#robust-collection)
* Used by [cli-estimate](#cli-estimate), [cli-reads](#cli-reads)

### cli-decode

Detection and optional gzip decoding preserve each byte of the record stream once.

**Partial** The gzip implementation and arbitrary operating system short reads remain trusted.

[Record](claims/cli.toml#L1) · [Contract](../../docs/cli.md#patterns-and-input-files)

* Source — [cli/src/input.rs](../../cli/src/input.rs), [cli/src/line.rs](../../cli/src/line.rs)
* Regression — [cli/tests/cli.rs](../../cli/tests/cli.rs), [cli/tests/pairs.rs](../../cli/tests/pairs.rs)
* Used by [cli-bounded](#cli-bounded), [cli-fasta](#cli-fasta), [cli-fastq](#cli-fastq), [cli-graph](#cli-graph), [cli-pairing](#cli-pairing)

### cli-estimate

The estimate command emits only a spelling in FASTA or an observation count and lossless spelling in JSON. It supplies no walk metadata or side files.

**Partial** An embedded LF cannot survive as a literal byte within one line. Use the library for arbitrary byte streams. Output device failures can interrupt serialization.

[Record](claims/cli.toml#L664) · [Contract](../../docs/cli.md#estimating-a-template)

* Source — [cli/src/args.rs](../../cli/src/args.rs), [cli/src/consensus.rs](../../cli/src/consensus.rs), [cli/src/line.rs](../../cli/src/line.rs), [cli/src/main.rs](../../cli/src/main.rs)
* Regression — [cli/tests/consensus.rs](../../cli/tests/consensus.rs)
* Requires [cli-bounded](#cli-bounded), [poa-restore](#poa-restore), [robust-draft](#robust-draft)
* Used by [cli-schema](#cli-schema), [cli-status](#cli-status)

### cli-fasta

Wrapped FASTA decoding yields the same bytes, IDs, line numbers and certified clean spans as reading each line.

**Partial** Independent scalar decoding over all buffer cuts would strengthen irregular and parallel paths.

[Record](claims/cli.toml#L26) · [Contract](../../docs/cli.md#formats-and-command-discovery)

* Source — [cli/src/input.rs](../../cli/src/input.rs), [cli/src/input/fasta.rs](../../cli/src/input/fasta.rs)
* Regression — [cli/src/input.rs](../../cli/src/input.rs), [cli/tests/cli.rs](../../cli/tests/cli.rs)
* Requires [cli-decode](#cli-decode)
* Used by [cli-bounded](#cli-bounded), [cli-graph](#cli-graph), [cli-pairing](#cli-pairing), [cli-prefetch](#cli-prefetch), [cli-reads](#cli-reads)

### cli-fastq

Only complete FASTQ records reach a solver. Quality values affect framing and copying alone.

**Partial** This checks byte counts, not the biological validity of quality values.

[Record](claims/cli.toml#L57) · [Contract](../../docs/cli.md#formats-and-command-discovery)

* Source — [cli/src/input.rs](../../cli/src/input.rs), [cli/src/line.rs](../../cli/src/line.rs)
* Regression — [cli/src/input.rs](../../cli/src/input.rs), [cli/tests/consensus.rs](../../cli/tests/consensus.rs)
* Requires [cli-decode](#cli-decode)
* Used by [cli-bounded](#cli-bounded), [cli-graph](#cli-graph), [cli-pairing](#cli-pairing), [cli-prefetch](#cli-prefetch), [cli-reads](#cli-reads)

### cli-graph

Graph commands preserve objective, inclusive bounds and target identity from conversion to each alignment.

**Partial** Rust and CLI share the workers and graph codecs. Agreement checks the caller transformation.

[Record](claims/cli.toml#L414) · [Contract](../../docs/cli.md#aligning-against-a-fixed-graph)

* Source — [cli/src/graph.rs](../../cli/src/graph.rs), [cli/src/input.rs](../../cli/src/input.rs)
* Regression — [cli/tests/graph.rs](../../cli/tests/graph.rs)
* Requires [cli-decode](#cli-decode), [cli-fasta](#cli-fasta), [cli-fastq](#cli-fastq), [batch-request](#batch-request), [wire-gfa](#wire-gfa), [wire-snapshot](#wire-snapshot)
* Used by [cli-graph-rows](#cli-graph-rows)

### cli-graph-errors

Graph batches publish valid earlier rows in order and identify the first failing global query.

**Partial** The operating system determines which write first encounters a closed output.

[Record](claims/cli.toml#L482) · [Contract](../../docs/cli.md#graph-output-and-errors)

* Source — [cli/src/graph.rs](../../cli/src/graph.rs), [cli/src/diagnostic.rs](../../cli/src/diagnostic.rs), [cli/src/main.rs](../../cli/src/main.rs)
* Regression — [cli/tests/graph.rs](../../cli/tests/graph.rs), [cli/tests/graph/strands.rs](../../cli/tests/graph/strands.rs)
* Requires [cli-graph-rows](#cli-graph-rows), [batch-window](#batch-window), [strand-errors](#strand-errors)
* Used by [cli-status](#cli-status), [report-delivery](#report-delivery)

### cli-graph-rows

Graph tabular rows retain the winning sign, original query interval, cuts and oriented walk.

**Partial** The asymmetric palindrome has a GAF check. Exercise that exact case in every other presentation and aggregate path.

**Comparison** Parse GAF independently and replay against the oriented query and underlying segment bytes, including clips and omissions.

[Record](claims/cli.toml#L445) · [Contract](../../docs/cli.md#choose-a-query-strand)

* Source — [cli/src/graph/output.rs](../../cli/src/graph/output.rs), [cli/src/graph.rs](../../cli/src/graph.rs), [cli/src/line.rs](../../cli/src/line.rs)
* Compare — [cli/tests/graph/strands.rs](../../cli/tests/graph/strands.rs)
* Regression — [cli/tests/graph/strands.rs](../../cli/tests/graph/strands.rs), [cli/tests/graph.rs](../../cli/tests/graph.rs)
* Requires [cli-graph](#cli-graph), [strand-range](#strand-range), [wire-coordinates](#wire-coordinates)
* Used by [cli-graph-errors](#cli-graph-errors), [cli-schema](#cli-schema), [report-cli](#report-cli)

### cli-hits

Oriented regions and CIGARs describe the same bytes as the reported search hit.

**Partial** Encoding tests do not independently choose an optimal path.

[Record](claims/cli.toml#L190) · [Contract](../../docs/cli.md#hit-fields)

* Source — [cli/src/main.rs](../../cli/src/main.rs), [cli/src/render.rs](../../cli/src/render.rs), [cli/src/line.rs](../../cli/src/line.rs)
* Regression — [cli/tests/jsonl.rs](../../cli/tests/jsonl.rs), [cli/tests/cli.rs](../../cli/tests/cli.rs), [cli/src/render.rs](../../cli/src/render.rs)
* Requires [cli-spill](#cli-spill), [search-recover](#search-recover), [search-clip-trace](#search-clip-trace), [path-cigar](#path-cigar)
* Used by [cli-preview](#cli-preview)

### cli-paf

Only mappable pair paths appear in PAF, with query-oriented gaps and edit counts.

**Partial** No mapping confidence or discovery claim follows from the record.

[Record](claims/cli.toml#L396) · [Contract](../../docs/cli.md#paf)

* Source — [cli/src/pair/output.rs](../../cli/src/pair/output.rs)
* Regression — [cli/tests/pairs.rs](../../cli/tests/pairs.rs), [cli/src/pair/output.rs](../../cli/src/pair/output.rs)
* Requires [cli-pair-fields](#cli-pair-fields)

### cli-pair

Literal and batch pair commands translate mode, prices and threshold direction consistently.

**Partial** Check each new model against the shared input and error table.

[Record](claims/cli.toml#L281) · [Contract](../../docs/cli.md#modes-and-scoring)

* Source — [cli/src/pair.rs](../../cli/src/pair.rs), [cli/src/main.rs](../../cli/src/main.rs), [cli/src/args.rs](../../cli/src/args.rs)
* Regression — [cli/tests/cli.rs](../../cli/tests/cli.rs), [cli/tests/pairs.rs](../../cli/tests/pairs.rs), [cli/tests/conformance.rs](../../cli/tests/conformance.rs)
* Requires [pairs-limit](#pairs-limit)
* Used by [cli-prefix](#cli-prefix), [cli-schema](#cli-schema)

### cli-pair-fields

Pair serialization distinguishes misses, empty paths and real zeroes while preserving all requested bytes.

**Partial** An independent decoder should exercise each new output column and rounding rule.

[Record](claims/cli.toml#L365) · [Contract](../../docs/cli.md#tsv-and-json-lines)

* Source — [cli/src/pair/output.rs](../../cli/src/pair/output.rs), [cli/src/line.rs](../../cli/src/line.rs), [cli/src/render.rs](../../cli/src/render.rs)
* Regression — [cli/tests/pairs.rs](../../cli/tests/pairs.rs), [cli/tests/cli.rs](../../cli/tests/cli.rs)
* Requires [cli-prefix](#cli-prefix), [path-stats](#path-stats), [path-cigar](#path-cigar)
* Used by [cli-paf](#cli-paf)

### cli-pairing

Every decoded pair has the intended query, target, IDs and global index.

**Partial** Pipe liveness tests require Unix. The pair fuzz target isolates framing and output from process behavior.

[Record](claims/cli.toml#L310) · [Contract](../../docs/cli.md#pairing-rules)

* Source — [cli/src/pair/batch.rs](../../cli/src/pair/batch.rs), [cli/src/pair/tsv.rs](../../cli/src/pair/tsv.rs)
* Regression — [cli/tests/pairs.rs](../../cli/tests/pairs.rs), [cli/tests/pairs/startup.rs](../../cli/tests/pairs/startup.rs)
* Requires [cli-decode](#cli-decode), [cli-fasta](#cli-fasta), [cli-fastq](#cli-fastq)
* Used by [cli-prefix](#cli-prefix)

### cli-patterns

Each input file uses its own declared search semantics and the ordered pattern panel.

**Partial** Finite panel checks do not exercise every alphabet, folding and clipping combination.

**Comparison** Score endpoints using scalar dynamic programming and compare parsed output across search partitions.

[Record](claims/cli.toml#L102) · [Contract](../../docs/cli.md#matching-rules)

* Source — [cli/src/args.rs](../../cli/src/args.rs), [cli/src/main.rs](../../cli/src/main.rs)
* Compare — [cli/tests/cli.rs](../../cli/tests/cli.rs)
* Regression — [cli/tests/cli.rs](../../cli/tests/cli.rs)
* Requires [cli-prefetch](#cli-prefetch), [search-compile](#search-compile), [search-prepare](#search-prepare), [search-orientation](#search-orientation), [search-span](#search-span)
* Used by [cli-schema](#cli-schema), [cli-windows](#cli-windows)

### cli-prefetch

Concurrent input delivery preserves record order, valid prefixes and early stop.

**Partial** Cancellation cannot interrupt every operating system read. Thread schedules are sampled.

[Record](claims/cli.toml#L75) · [Contract](../../docs/cli.md#parallel-search-and-ordering)

* Source — [cli/src/input.rs](../../cli/src/input.rs), [cli/src/input/fasta.rs](../../cli/src/input/fasta.rs), [cli/src/main.rs](../../cli/src/main.rs)
* Regression — [cli/src/input.rs](../../cli/src/input.rs), [cli/tests/cli.rs](../../cli/tests/cli.rs)
* Requires [cli-fasta](#cli-fasta), [cli-fastq](#cli-fastq)
* Used by [cli-patterns](#cli-patterns)

### cli-prefix

Batch pair output is a contiguous prefix on errors and covers all input pairs on success.

**Partial** A partially written row can survive I/O failure. Batch bytes do not cap total memory.

[Record](claims/cli.toml#L340) · [Contract](../../docs/cli.md#batching-ordering-and-errors)

* Source — [cli/src/pair/batch.rs](../../cli/src/pair/batch.rs), [cli/src/main.rs](../../cli/src/main.rs)
* Regression — [cli/tests/pairs.rs](../../cli/tests/pairs.rs)
* Requires [cli-pair](#cli-pair), [cli-pairing](#cli-pairing), [pairs-pull](#pairs-pull)
* Used by [cli-pair-fields](#cli-pair-fields), [cli-status](#cli-status)

### cli-preview

A positive preview limit truncates the ordered result prefix without requiring later input.

**Partial** The parser can read ahead. A result limit bounds output count only.

[Record](claims/cli.toml#L262) · [Contract](../../docs/cli.md#counts-summaries-and-previews)

* Source — [cli/src/main.rs](../../cli/src/main.rs)
* Regression — [cli/tests/reports.rs](../../cli/tests/reports.rs), [cli/tests/cli.rs](../../cli/tests/cli.rs)
* Requires [cli-hits](#cli-hits), [cli-totals](#cli-totals)
* Used by [cli-status](#cli-status)

### cli-publish

A completed side file never overwrites an existing destination.

**Limit** There is no atomic operation across all output names. A crash or late conflict can leave a completed subset.

[Record](claims/cli.toml#L562) · [Contract](../../docs/cli.md#building-a-consensus)

* Source — [cli/src/consensus/side.rs](../../cli/src/consensus/side.rs), [cli/src/consensus.rs](../../cli/src/consensus.rs)
* Regression — [cli/src/consensus/side.rs](../../cli/src/consensus/side.rs), [cli/tests/consensus.rs](../../cli/tests/consensus.rs)
* Requires [cli-selection](#cli-selection)
* Used by [cli-status](#cli-status), [report-delivery](#report-delivery)

### cli-reads

The graph includes each observation once and read-indexed exports keep the original input order under either construction order.

**Partial** Read order can affect the alignment. No inference about an ideal order follows.

[Record](claims/cli.toml#L513) · [Contract](../../docs/cli.md#building-a-consensus)

* Source — [cli/src/consensus.rs](../../cli/src/consensus.rs)
* Regression — [cli/tests/consensus.rs](../../cli/tests/consensus.rs)
* Requires [cli-fastq](#cli-fastq), [cli-fasta](#cli-fasta), [cli-bounded](#cli-bounded), [poa-embedding](#poa-embedding), [poa-rows](#poa-rows), [poa-snapshot](#poa-snapshot), [poa-restore](#poa-restore)
* Used by [cli-selection](#cli-selection)

### cli-schema

Documented command discovery and executable examples agree with the parser.

**Partial** Schema tests cannot establish every option interaction or the meaning of free prose.

[Record](claims/cli.toml#L585) · [Contract](../../docs/cli.md#formats-and-command-discovery)

* Source — [cli/src/schema.rs](../../cli/src/schema.rs), [cli/src/args.rs](../../cli/src/args.rs), [cli/src/main.rs](../../cli/src/main.rs)
* Regression — [cli/tests/schema.rs](../../cli/tests/schema.rs), [cli/tests/skill.rs](../../cli/tests/skill.rs), [cli/src/args.rs](../../cli/src/args.rs)
* Requires [cli-graph-rows](#cli-graph-rows), [cli-selection](#cli-selection), [cli-estimate](#cli-estimate), [cli-pair](#cli-pair), [cli-patterns](#cli-patterns)
* Used by [report-cli](#report-cli)

### cli-selection

Selector options affect the chosen walk on the final graph and preserve its reported support counts.

**Partial** No selector guarantees biological accuracy. For a new method check graph immutability and reported counts separately.

[Record](claims/cli.toml#L535) · [Contract](../../docs/cli.md#building-a-consensus)

* Source — [cli/src/consensus.rs](../../cli/src/consensus.rs), [cli/src/line.rs](../../cli/src/line.rs)
* Regression — [cli/tests/consensus.rs](../../cli/tests/consensus.rs)
* Requires [cli-reads](#cli-reads), [consensus-incoming](#consensus-incoming), [consensus-weights](#consensus-weights), [consensus-recovery](#consensus-recovery), [robust-choice](#robust-choice), [robust-accuracy](#robust-accuracy)
* Used by [cli-publish](#cli-publish), [cli-schema](#cli-schema)

### cli-spill

Delayed window output preserves pattern, strand and destination order through spill and cleanup.

**Partial** An error can leave rows already sent to a destination.

[Record](claims/cli.toml#L166) · [Contract](../../docs/cli.md#parallel-search-and-ordering)

* Source — [cli/src/windows.rs](../../cli/src/windows.rs), [cli/src/main.rs](../../cli/src/main.rs)
* Regression — [cli/src/windows.rs](../../cli/src/windows.rs), [cli/tests/cli.rs](../../cli/tests/cli.rs)
* Requires [cli-windows](#cli-windows), [panel-order](#panel-order)
* Used by [cli-hits](#cli-hits)

### cli-status

Process status and structured diagnostics distinguish a miss, successful completion and a failed request.

**Partial** No rollback of already written output. Subprocess checks cover selected environments.

[Record](claims/cli.toml#L613) · [Contract](../../docs/cli.md#exit-status)

* Source — [cli/src/main.rs](../../cli/src/main.rs), [cli/src/diagnostic.rs](../../cli/src/diagnostic.rs), [cli/src/args.rs](../../cli/src/args.rs), [cli/src/render.rs](../../cli/src/render.rs)
* Regression — [cli/tests/diagnostic.rs](../../cli/tests/diagnostic.rs), [cli/tests/cli.rs](../../cli/tests/cli.rs), [cli/tests/pairs.rs](../../cli/tests/pairs.rs), [cli/tests/pairs/startup.rs](../../cli/tests/pairs/startup.rs)
* Requires [cli-prefix](#cli-prefix), [cli-graph-errors](#cli-graph-errors), [cli-publish](#cli-publish), [cli-preview](#cli-preview), [cli-estimate](#cli-estimate)

### cli-totals

Hit totals, record counts, histograms and copied records use the correct unit of selection.

**Limit** The increments have no overflow reporting for a stream exceeding the counter range. Alternative counts can grow exponentially.

[Record](claims/cli.toml#L225) · [Contract](../../docs/cli.md#counts-summaries-and-previews)

* Source — [cli/src/aggregate.rs](../../cli/src/aggregate.rs), [cli/src/main.rs](../../cli/src/main.rs), [cli/src/render.rs](../../cli/src/render.rs)
* Regression — [cli/tests/reports.rs](../../cli/tests/reports.rs), [cli/tests/cli.rs](../../cli/tests/cli.rs), [cli/src/windows.rs](../../cli/src/windows.rs), [cli/src/render.rs](../../cli/src/render.rs), [cli/tests/jsonl.rs](../../cli/tests/jsonl.rs)
* Requires [cli-windows](#cli-windows), [search-presence](#search-presence), [search-distinct](#search-distinct), [search-visitors](#search-visitors)
* Used by [cli-preview](#cli-preview)

### cli-windows

FASTA windows own each eligible end once with enough history for recovery and context.

**Partial** The whole-record control shares the search engine. Cross-check new cut rules against scalar complete-record results.

[Record](claims/cli.toml#L135) · [Contract](../../docs/cli.md#parallel-search-and-ordering)

* Source — [cli/src/windows.rs](../../cli/src/windows.rs), [cli/src/input.rs](../../cli/src/input.rs), [cli/src/input/fasta.rs](../../cli/src/input/fasta.rs), [cli/src/main.rs](../../cli/src/main.rs), [src/search.rs](../../src/search.rs)
* Regression — [cli/src/windows.rs](../../cli/src/windows.rs), [cli/tests/cli.rs](../../cli/tests/cli.rs), [cli/src/input.rs](../../cli/src/input.rs)
* Requires [cli-patterns](#cli-patterns), [search-chunks](#search-chunks), [search-minima](#search-minima), [search-delay](#search-delay)
* Used by [cli-spill](#cli-spill), [cli-totals](#cli-totals)


## consensus

[Full records](claims/consensus.toml)

### consensus-additive

The additive solver returns a maximum-total complete allowed walk. It reports NoPath exactly for an unreachable sink when scoring and storage succeed.

**Partial** History-dependent linkage is outside this objective. Exclusion cannot encode every joint preference.

**Comparison** Enumerate complete paths against short streams and a small fork with every assignment of signed or forbidden edges.

[Record](claims/consensus.toml#L89) · [Contract](../../docs/graph.md#supply-a-score-or-a-walk) · [Argument 1](../../docs/proofs/consensus.md#when-does-one-prefix-per-vertex-suffice) · [Argument 2](../../docs/proofs/consensus.md#where-does-read-linkage-matter)

* Source — [src/poa/consensus/score.rs](../../src/poa/consensus/score.rs)
* Compare — [src/poa/tests/consensus.rs](../../src/poa/tests/consensus.rs), [tests/consensus.rs](../../tests/consensus.rs)
* Regression — [tests/consensus.rs](../../tests/consensus.rs)
* Requires [consensus-weights](#consensus-weights), [consensus-callback](#consensus-callback)
* Used by [consensus-tie](#consensus-tie), [python-selection](#python-selection)

### consensus-callback

Each supplied scoring function sees each edge exactly once in the specified order until the first error.

**Partial** The library cannot enforce the caller's determinism or checked arithmetic.

[Record](claims/consensus.toml#L65) · [Contract](../../docs/graph.md#supply-a-score-or-a-walk) · [Argument 1](../../docs/proofs/consensus.md#when-does-one-prefix-per-vertex-suffice)

* Source — [src/poa/consensus/score.rs](../../src/poa/consensus/score.rs), [src/poa/consensus.rs](../../src/poa/consensus.rs), [src/poa/update.rs](../../src/poa/update.rs)
* Regression — [tests/consensus.rs](../../tests/consensus.rs)
* Requires [poa-votes](#poa-votes)
* Used by [consensus-additive](#consensus-additive), [python-version](#python-version)

### consensus-incoming

Incoming selects a deterministic supported walk by local votes at every vertex, including the sink.

**Partial** A majority spelling can split across IDs. This rule optimizes no claim about the true sequence.

**Comparison** Reconstruct traversal counts and compare incoming choices with explicit choices on every short stream prefix. Predict each winner directly from the frequency of first bytes, pairs and last bytes.

[Record](claims/consensus.toml#L1) · [Contract](../../docs/graph.md#choose-a-consensus) · [Argument 1](../../docs/proofs/consensus.md#what-can-the-last-edge-decide) · [Argument 2](../../docs/proofs/consensus.md#what-can-two-columns-tell-us)

* Source — [src/poa/consensus.rs](../../src/poa/consensus.rs), [src/poa/consensus/score.rs](../../src/poa/consensus/score.rs)
* Compare — [src/poa/tests/construction.rs](../../src/poa/tests/construction.rs), [tests/consensus_paths.rs](../../tests/consensus_paths.rs)
* Regression — [src/poa/tests/consensus.rs](../../src/poa/tests/consensus.rs), [src/poa/tests/mod.rs](../../src/poa/tests/mod.rs), [tests/consensus_paths.rs](../../tests/consensus_paths.rs)
* Requires [poa-votes](#poa-votes)
* Used by [cli-selection](#cli-selection), [consensus-recovery](#consensus-recovery), [robust-accuracy](#robust-accuracy), [robust-observations](#robust-observations)

### consensus-recovery

Every recovered walk of K bytes owns its forward IDs, matching bytes and K+1 original traversal counts with their checked raw sum.

**Partial** An edge count is a vote on one transition. It carries no phasing or confidence guarantee.

**Comparison** Spell winning paths and count transitions from the observed graph, including the terminal vote. Derive complete evidence from two-byte observations alone.

[Record](claims/consensus.toml#L139) · [Contract](../../docs/graph.md#choose-a-consensus) · [Argument 1](../../docs/proofs/consensus.md#how-do-we-know-the-returned-evidence-belongs-to-the-path) · [Argument 2](../../docs/proofs/consensus.md#what-can-two-columns-tell-us)

* Source — [src/poa/consensus.rs](../../src/poa/consensus.rs), [src/poa/consensus/score.rs](../../src/poa/consensus/score.rs)
* Compare — [src/poa/tests/consensus.rs](../../src/poa/tests/consensus.rs), [tests/consensus_paths.rs](../../tests/consensus_paths.rs)
* Regression — [src/poa/consensus.rs](../../src/poa/consensus.rs), [src/poa/tests/consensus.rs](../../src/poa/tests/consensus.rs), [tests/consensus.rs](../../tests/consensus.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs), [tests/poa.rs](../../tests/poa.rs)
* Requires [consensus-incoming](#consensus-incoming), [consensus-tie](#consensus-tie)
* Used by [cli-selection](#cli-selection)

### consensus-submission

Walk validation checks the exact submitted stable IDs against the current graph and copies their original evidence without substituting a different path.

**Partial** A valid walk proves support only. Matching IDs from an earlier version or another owner cannot establish provenance.

**Comparison** Resubmit independently selected valid paths and compare the bytes and counts. Invalid submissions need separate negative tests. Submit every two-column walk obtained from observation pairs and check all counts without reading them from the graph.

[Record](claims/consensus.toml#L177) · [Contract](../../docs/graph.md#supply-a-score-or-a-walk) · [Argument 1](../../docs/proofs/consensus.md#how-do-we-know-the-returned-evidence-belongs-to-the-path) · [Argument 2](../../docs/proofs/consensus.md#what-can-two-columns-tell-us)

* Source — [src/poa/consensus/walk.rs](../../src/poa/consensus/walk.rs), [src/poa/consensus.rs](../../src/poa/consensus.rs), [src/poa/update.rs](../../src/poa/update.rs)
* Compare — [src/poa/tests/consensus.rs](../../src/poa/tests/consensus.rs), [tests/consensus_paths.rs](../../tests/consensus_paths.rs)
* Regression — [tests/consensus.rs](../../tests/consensus.rs)
* Requires [poa-votes](#poa-votes)
* Used by [python-selection](#python-selection), [robust-projection](#robust-projection), [robust-splice](#robust-splice)

### consensus-tie

Equal additive totals choose the lexicographically smallest predecessor list read backwards from the sink.

**Partial** Realigning observations in a different order can assign different stable IDs.

**Comparison** Sort tied complete paths by reversed IDs independently of the incoming edge order.

[Record](claims/consensus.toml#L118) · [Contract](../../docs/graph.md#supply-a-score-or-a-walk) · [Argument 1](../../docs/proofs/consensus.md#when-does-one-prefix-per-vertex-suffice)

* Source — [src/poa/consensus/score.rs](../../src/poa/consensus/score.rs), [src/poa/consensus.rs](../../src/poa/consensus.rs)
* Compare — [tests/consensus.rs](../../tests/consensus.rs), [src/poa/tests/consensus.rs](../../src/poa/tests/consensus.rs)
* Regression — [tests/consensus.rs](../../tests/consensus.rs)
* Requires [consensus-additive](#consensus-additive)
* Used by [consensus-recovery](#consensus-recovery), [python-selection](#python-selection), [robust-vote](#robust-vote)

### consensus-weights

Heaviest and weighted selection apply their per-edge objective to exactly the eligible pairs, including both endpoint edges.

**Partial** The overflow-before-filter case is exercised on 64-bit targets. Long supported detours can outscore short majorities.

**Comparison** Recompute edge contributions over complete paths, retaining signed totals, eligibility and the final sink transition.

[Record](claims/consensus.toml#L38) · [Contract](../../docs/graph.md#choose-a-consensus) · [Argument 1](../../docs/proofs/consensus.md#when-does-one-prefix-per-vertex-suffice)

* Source — [src/poa/consensus/score.rs](../../src/poa/consensus/score.rs)
* Compare — [src/poa/tests/consensus.rs](../../src/poa/tests/consensus.rs)
* Regression — [tests/consensus.rs](../../tests/consensus.rs), [src/poa/tests/consensus.rs](../../src/poa/tests/consensus.rs)
* Requires [poa-votes](#poa-votes)
* Used by [cli-selection](#cli-selection), [consensus-additive](#consensus-additive)


## cut

[Full records](claims/cut.toml)

### cut-chain

Only a monotone chain with independently priced intervals can serve as the guide for certified cuts.

**Partial** A long chain need not be optimal. Existence of an affordable concatenation requires the later contact test.

**Comparison** Compare the priced result of joining candidate pieces with unrestricted whole-gap alignment and script replay.

[Record](claims/cut.toml#L37) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/contacts.md#cuts-at-words-that-occur-once)

* Source — [src/affine/grid/anchors.rs](../../src/affine/grid/anchors.rs), [src/affine/grid/cuts.rs](../../src/affine/grid/cuts.rs)
* Compare — [src/affine/compute/cuts/tests.rs](../../src/affine/compute/cuts/tests.rs)
* Regression — [src/affine/grid/anchors.rs](../../src/affine/grid/anchors.rs), [src/affine/grid/cuts.rs](../../src/affine/grid/cuts.rs)
* Requires [cut-index](#cut-index)
* Used by [cut-contact](#cut-contact)

### cut-contact

Selected word centers can be imposed together as closed contacts on at least one optimum.

**Partial** This is an existence argument for the combined optimum. It need not preserve every tied path or all intact words after replacement.

**Comparison** Compute the unrestricted optimum and reprice the joined path, including examples where a gap touches a proposed cut.

[Record](claims/cut.toml#L71) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/contacts.md#contacts) · [Argument 2](../../docs/proofs/contacts.md#cuts-at-words-that-occur-once) · [Argument 3](../../docs/proofs/affine-anchors.md#how-many-words-can-a-cheaper-path-disrupt)

* Source — [src/affine/grid/cuts.rs](../../src/affine/grid/cuts.rs), [src/affine/grid.rs](../../src/affine/grid.rs)
* Compare — [src/affine/compute/cuts/tests.rs](../../src/affine/compute/cuts/tests.rs)
* Regression — [src/affine/compute/cuts/tests.rs](../../src/affine/compute/cuts/tests.rs), [src/affine/grid/cuts.rs](../../src/affine/grid/cuts.rs)
* Requires [cut-chain](#cut-chain), [shortcut-locked](#shortcut-locked)
* Used by [cut-join](#cut-join), [cut-repair](#cut-repair)

### cut-excess

An accepted local repair subproblem attains the least affordable excess over mandatory drift or is resolved by the complete solver.

**Partial** The displacement argument alone does not establish all exclusions between successive paid moves. Keep exact full-table controls for them.

**Comparison** Compare the excess result after restoring mandatory cost with full global prices on nearby and repaired cases.

[Record](claims/cut.toml#L180) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/contacts.md#the-corners-alone)

* Source — [src/affine/compute/near.rs](../../src/affine/compute/near.rs), [src/affine/compute/cuts.rs](../../src/affine/compute/cuts.rs)
* Compare — [src/affine/compute/near.rs](../../src/affine/compute/near.rs)
* Regression — [src/affine/compute/near.rs](../../src/affine/compute/near.rs)
* Requires [cut-repair](#cut-repair), [cut-join](#cut-join)
* Used by [affine-optimal](#affine-optimal)

### cut-index

A unique-word certificate can count only a verified unique occurrence or a word genuinely missing from the other string.

**Partial** Changing the sampled words can weaken the certificate. It must never create credit for an unchecked occurrence.

**Comparison** Compare projected slot winners with an unpacked ordered map and check candidate pieces against a full optimum.

[Record](claims/cut.toml#L1) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/contacts.md#cuts-at-words-that-occur-once)

* Source — [src/affine/grid/anchors.rs](../../src/affine/grid/anchors.rs)
* Compare — [src/affine/grid/anchors.rs](../../src/affine/grid/anchors.rs), [src/affine/compute/cuts/tests.rs](../../src/affine/compute/cuts/tests.rs)
* Regression — [src/affine/grid/anchors.rs](../../src/affine/grid/anchors.rs)
* Requires [affine-prices](#affine-prices)
* Used by [cut-chain](#cut-chain), [guide-path](#guide-path)

### cut-join

A split result is consumed only by a caller prepared to solve every piece with its own remaining allowance and assemble them in order.

**Partial** Joining one optimum is weaker than selecting the same path at every successful cutoff. The plan used for a trace cannot depend on an arbitrary tight price.

**Comparison** Compare summed prices and bounded interfaces with an uncut scalar global solve and check replay at cut positions.

[Record](claims/cut.toml#L110) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/contacts.md#cuts-at-words-that-occur-once)

* Source — [src/affine/compute/cuts.rs](../../src/affine/compute/cuts.rs), [src/affine/compute.rs](../../src/affine/compute.rs), [src/affine/compute/dense/offsets.rs](../../src/affine/compute/dense/offsets.rs), [src/affine/grid/cuts.rs](../../src/affine/grid/cuts.rs)
* Compare — [src/affine/compute/cuts/tests.rs](../../src/affine/compute/cuts/tests.rs)
* Regression — [src/affine/compute/cuts/tests.rs](../../src/affine/compute/cuts/tests.rs), [src/affine/grid/cuts.rs](../../src/affine/grid/cuts.rs)
* Requires [cut-contact](#cut-contact), [affine-units](#affine-units), [front-compose](#front-compose)
* Used by [cut-excess](#cut-excess), [guide-decline](#guide-decline)

### cut-repair

A short repair walk supplies an upper script and can split at a literal stretch only when every cheaper route is allowed by the cut proof.

**Partial** The complete-step drift argument cannot be used inside a gap. Word and work thresholds can only abandon or schedule the attempt.

**Comparison** Use an independent global recurrence on inputs needing different repairs and replay the completed scripts.

[Record](claims/cut.toml#L149) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/contacts.md#the-corners-alone) · [Argument 2](../../docs/proofs/contacts.md#cuts-at-words-that-occur-once)

* Source — [src/affine/compute/near.rs](../../src/affine/compute/near.rs), [src/affine/compute/cuts.rs](../../src/affine/compute/cuts.rs)
* Compare — [src/affine/compute/near.rs](../../src/affine/compute/near.rs)
* Regression — [src/affine/compute/near.rs](../../src/affine/compute/near.rs)
* Requires [cut-contact](#cut-contact), [shortcut-forecast](#shortcut-forecast)
* Used by [cut-excess](#cut-excess)


## ends

[Full records](claims/ends.toml)

### ends-all

Every qualifying exclusive end is reported once in increasing order with its minimum suffix cost.

**Partial** This enumerates minima by end, without promising every start or every tied script.

**Comparison** Filter every scalar infix-row entry by the inclusive limit, then compare the complete ordered endpoint vector.

[Record](claims/ends.toml#L317) · [Contract](../../docs/alignment.md#finding-overlapping-hits) · [Argument 1](../../docs/proofs/lossless-search.md#what-must-survive-a-filter) · [Argument 2](../../docs/proofs/lossless-search.md#at-least-one-seed-survives) · [Argument 3](../../docs/proofs/lossless-search.md#from-a-seed-to-possible-ends) · [Argument 4](../../docs/proofs/lossless-search.md#read-overlapping-bytes-own-disjoint-ends) · [Argument 5](../../docs/proofs/lossless-search.md#what-if-candidates-become-too-frequent)

* Source — [src/endpoints.rs](../../src/endpoints.rs)
* Compare — [src/tests/endpoints.rs](../../src/tests/endpoints.rs)
* Requires [ends-exact](#ends-exact), [ends-short](#ends-short), [ends-uniform](#ends-uniform), [ends-paired](#ends-paired), [ends-packed](#ends-packed), [ends-projected](#ends-projected), [ends-striped](#ends-striped)
* Used by [ends-best](#ends-best), [search-chunks](#search-chunks)

### ends-best

The single-best search helper retains the earliest exclusive end among all minimum-score qualifying ends.

**Partial** Compiled search adds strand and clipping order. Ordinary pairwise location promises only some optimum.

[Record](claims/ends.toml#L356) · [Contract](../../docs/search.md#choosing-which-hits-to-report) · [Argument 1](../../docs/proofs/lossless-search.md#what-must-survive-a-filter)

* Source — [src/endpoints.rs](../../src/endpoints.rs), [src/infix.rs](../../src/infix.rs)
* Regression — [src/search/tests.rs](../../src/search/tests.rs), [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Requires [ends-all](#ends-all), [infix-window](#infix-window)
* Used by [infix-end](#infix-end), [search-best](#search-best)

### ends-dense

At each exclusive target end the dense endpoint scan uses the minimum cost over all suffixes of that prefix.

**Partial** The dense engine comes from the locked dependency. Only successful completion establishes a complete list.

**Comparison** Use full scalar rows and a subsequence family whose exact prices follow from the length difference.

[Record](claims/ends.toml#L1) · [Contract](../../docs/alignment.md#finding-overlapping-hits) · [Argument 1](../../docs/proofs/lossless-search.md#what-must-survive-a-filter) · [Argument 2](../../docs/proofs/lossless-search.md#what-if-candidates-become-too-frequent)

* Source — [src/endpoints.rs](../../src/endpoints.rs), [src/path.rs](../../src/path.rs)
* Compare — [src/tests/endpoints.rs](../../src/tests/endpoints.rs)
* Used by [ends-prediction](#ends-prediction), [ends-short](#ends-short), [ends-uniform](#ends-uniform), [panel-admit](#panel-admit)

### ends-exact

The zero-edit scanner reports every full literal occurrence once even across partial loads and a change to indexed scanning.

**Partial** The indexed restart is part of the result. A successful prefix alone supplies no evidence about the tail.

**Comparison** Filter a scalar row at zero to count every overlapping occurrence, including the final partial block.

[Record](claims/ends.toml#L45) · [Contract](../../docs/alignment.md#finding-overlapping-hits) · [Argument 1](../../docs/proofs/lossless-search.md#at-least-one-seed-survives) · [Argument 2](../../docs/proofs/lossless-search.md#what-if-candidates-become-too-frequent)

* Source — [src/endpoints/short.rs](../../src/endpoints/short.rs), [src/endpoints.rs](../../src/endpoints.rs)
* Compare — [src/tests/endpoints.rs](../../src/tests/endpoints.rs)
* Requires [infix-index](#infix-index)
* Used by [ends-all](#ends-all)

### ends-packed

Packed digit lookups cannot suppress the only surviving literal witness, including an unpaired final seed.

**Partial** Native target tests exercise the compiled shuffle path only. Other target paths need their own runs.

**Comparison** Compare each packed lane with its own full scalar row after inserting collisions or indels on either side.

[Record](claims/ends.toml#L194) · [Contract](../../docs/alignment.md#finding-overlapping-hits) · [Argument 1](../../docs/proofs/lossless-search.md#stronger-filters-need-their-own-witnesses) · [Argument 2](../../docs/proofs/lossless-search.md#at-least-one-seed-survives)

* Source — [src/endpoints/packed.rs](../../src/endpoints/packed.rs)
* Compare — [src/tests/endpoints.rs](../../src/tests/endpoints.rs)
* Requires [ends-prediction](#ends-prediction), [ends-paired](#ends-paired)
* Used by [ends-all](#ends-all), [ends-pair](#ends-pair)

### ends-pair

A shared pair scan emits the same complete stream per query as two independent literal scans.

**Partial** The stream has a per-index order. No transaction or cross-index sorting guarantee follows.

**Comparison** Split callbacks by query and compare each ordered sequence with all affordable scalar entries for that query.

[Record](claims/ends.toml#L226) · [Contract](../../docs/alignment.md#finding-overlapping-hits) · [Argument 1](../../docs/proofs/lossless-search.md#read-overlapping-bytes-own-disjoint-ends) · [Argument 2](../../docs/proofs/lossless-search.md#what-if-candidates-become-too-frequent)

* Source — [src/endpoints.rs](../../src/endpoints.rs), [src/endpoints/packed.rs](../../src/endpoints/packed.rs)
* Compare — [src/tests/endpoints.rs](../../src/tests/endpoints.rs)
* Requires [ends-packed](#ends-packed), [ends-pending](#ends-pending)
* Used by [search-delay](#search-delay), [search-runs](#search-runs)

### ends-paired

Adjacent-seed approval preserves at least count−k supporting occurrences for every qualifying end when all indexed seeds are paired.

**Partial** This lower bound concerns the combined approvals. The exact full-query verifier alone supplies the score.

**Comparison** Compute scalar endpoint rows around multiword indels and rescore or replay selected tied windows.

[Record](claims/ends.toml#L162) · [Contract](../../docs/alignment.md#finding-overlapping-hits) · [Argument 1](../../docs/proofs/lossless-search.md#stronger-filters-need-their-own-witnesses) · [Argument 2](../../docs/proofs/lossless-search.md#from-a-seed-to-possible-ends) · [Argument 3](../../docs/proofs/lossless-search.md#what-if-candidates-become-too-frequent)

* Source — [src/endpoints.rs](../../src/endpoints.rs), [src/endpoints/packed.rs](../../src/endpoints/packed.rs), [src/seed.rs](../../src/seed.rs)
* Compare — [src/tests/endpoints.rs](../../src/tests/endpoints.rs)
* Requires [ends-pending](#ends-pending)
* Used by [ends-all](#ends-all), [ends-packed](#ends-packed), [infix-strength](#infix-strength), [panel-seeds](#panel-seeds)

### ends-pending

Out-of-order predictions and an interrupted scan preserve exactly the unsettled suffix of the endpoint stream.

**Partial** The scan's completion flag alone cannot distinguish callback termination from a work refusal. The consumer must retain that distinction.

**Comparison** Compare ordered vectors with a scalar row before and after bursts. Omissions and duplicate ends both change the vector.

[Record](claims/ends.toml#L131) · [Contract](../../docs/alignment.md#finding-overlapping-hits) · [Argument 1](../../docs/proofs/lossless-search.md#from-a-seed-to-possible-ends) · [Argument 2](../../docs/proofs/lossless-search.md#what-if-candidates-become-too-frequent)

* Source — [src/endpoints.rs](../../src/endpoints.rs)
* Compare — [src/tests/endpoints.rs](../../src/tests/endpoints.rs)
* Requires [ends-prediction](#ends-prediction)
* Used by [ends-pair](#ends-pair), [ends-paired](#ends-paired)

### ends-prediction

An intact literal seed predicts a closed interval containing the true exclusive end. The verifier has all bytes an optimum at any owned end may need.

**Partial** For a longer short seed the lower evidence bound can be conservative. Extra candidates are safe only with exact verification.

**Comparison** Use scalar rows for mixed seeds and exact subsequence length differences for the last surviving seed phase.

[Record](claims/ends.toml#L103) · [Contract](../../docs/alignment.md#finding-overlapping-hits) · [Argument 1](../../docs/proofs/lossless-search.md#from-a-seed-to-possible-ends) · [Argument 2](../../docs/proofs/lossless-search.md#read-overlapping-bytes-own-disjoint-ends)

* Source — [src/endpoints.rs](../../src/endpoints.rs)
* Compare — [src/tests/endpoints.rs](../../src/tests/endpoints.rs)
* Requires [infix-index](#infix-index), [ends-dense](#ends-dense)
* Used by [ends-packed](#ends-packed), [ends-pending](#ends-pending), [ends-projected](#ends-projected), [ends-striped](#ends-striped), [panel-budget](#panel-budget), [panel-neighborhood](#panel-neighborhood), [panel-triads](#panel-triads)

### ends-projected

A projected short suffix can reject an end only when the full literal query cannot qualify. Every surviving bin receives full verification.

**Partial** The suffix bound does not verify vector lane math or target gating. Unsupported configurations take other plans.

**Comparison** Compare projected candidate results with full bytewise scalar rows on collisions and maximal indels.

[Record](claims/ends.toml#L254) · [Contract](../../docs/alignment.md#finding-overlapping-hits) · [Argument 1](../../docs/proofs/lossless-search.md#stronger-filters-need-their-own-witnesses) · [Argument 2](../../docs/proofs/lossless-search.md#read-overlapping-bytes-own-disjoint-ends)

* Source — [src/endpoints/suffix.rs](../../src/endpoints/suffix.rs), [src/endpoints.rs](../../src/endpoints.rs)
* Compare — [src/tests/endpoints.rs](../../src/tests/endpoints.rs)
* Requires [ends-prediction](#ends-prediction)
* Used by [ends-all](#ends-all)

### ends-short

For short approximate queries every qualifying end is covered by a verified candidate bin or the dense continuation.

**Partial** Tests cover selected bin and lane seams. Changing width also changes the work limit and tail mask.

**Comparison** Compare every affordable end with a full row, including repeated occurrences and a lone surviving seed.

[Record](claims/ends.toml#L74) · [Contract](../../docs/alignment.md#finding-overlapping-hits) · [Argument 1](../../docs/proofs/lossless-search.md#at-least-one-seed-survives) · [Argument 2](../../docs/proofs/lossless-search.md#read-overlapping-bytes-own-disjoint-ends) · [Argument 3](../../docs/proofs/lossless-search.md#what-if-candidates-become-too-frequent)

* Source — [src/endpoints/short.rs](../../src/endpoints/short.rs), [src/endpoints.rs](../../src/endpoints.rs)
* Compare — [src/tests/endpoints.rs](../../src/tests/endpoints.rs)
* Requires [ends-dense](#ends-dense)
* Used by [ends-all](#ends-all)

### ends-striped

A literal stripe reports exact endpoint costs when it covers the full query and otherwise supplies only a suffix filter.

**Partial** An answer on a scalar fallback does not exercise the vector implementation. Repeat on each supported target feature set.

**Comparison** Compare dense and sparse callbacks with full scalar rows through word carries and projected suffix collisions.

[Record](claims/ends.toml#L284) · [Contract](../../docs/alignment.md#finding-overlapping-hits) · [Argument 1](../../docs/proofs/lossless-search.md#stronger-filters-need-their-own-witnesses) · [Argument 2](../../docs/proofs/lossless-search.md#read-overlapping-bytes-own-disjoint-ends) · [Argument 3](../../docs/proofs/lossless-search.md#what-if-candidates-become-too-frequent)

* Source — [src/endpoints/striped.rs](../../src/endpoints/striped.rs)
* Compare — [src/tests/endpoints.rs](../../src/tests/endpoints.rs)
* Requires [ends-prediction](#ends-prediction)
* Used by [ends-all](#ends-all)

### ends-uniform

On a uniform target each end costs n minus the lesser of its position and the number of copies of the repeated byte in the query.

**Partial** Applies only to literal equality on a genuinely uniform target. A shared-pair scan can bypass this shortcut.

**Comparison** Use scalar rows as a control when the count of equal bytes reaches the saturation boundary.

[Record](claims/ends.toml#L28) · [Contract](../../docs/alignment.md#finding-overlapping-hits) · [Argument 1](../../docs/proofs/lossless-search.md#what-must-survive-a-filter)

* Source — [src/endpoints.rs](../../src/endpoints.rs)
* Compare — [src/tests/endpoints.rs](../../src/tests/endpoints.rs)
* Requires [ends-dense](#ends-dense)
* Used by [ends-all](#ends-all)


## evidence

[Full records](claims/evidence.toml)

### evidence-capture

Requesting strand outcomes observes exactly the ordinary comparison, retaining only the winner and two scalar outcomes.

**Partial** Callback counts do not measure compiler inlining or live allocation sizes. Inspect generated release code after changing either callback.

**Comparison** Solve the two oriented problems from raw paths and compare the canonical winner and both outcomes with score and placement calls.

[Record](claims/evidence.toml#L1) · [Contract](../../docs/graph.md#did-the-winning-strand-tie) · [Argument 1](../../docs/proofs/graph-alignment.md#which-query-strand-wins)

* Source — [src/graph/evidence.rs](../../src/graph/evidence.rs), [src/graph/strand.rs](../../src/graph/strand.rs), [src/graph/batch/evidence.rs](../../src/graph/batch/evidence.rs), [src/graph/batch/strands.rs](../../src/graph/batch/strands.rs)
* Compare — [src/graph/tests/strands.rs](../../src/graph/tests/strands.rs)
* Regression — [src/graph/evidence.rs](../../src/graph/evidence.rs), [tests/graph_evidence.rs](../../tests/graph_evidence.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Requires [strand-allowances](#strand-allowances), [strand-choice](#strand-choice), [strand-errors](#strand-errors), [strand-range](#strand-range)
* Used by [evidence-outcomes](#evidence-outcomes), [evidence-separation](#evidence-separation)

### evidence-order

Evidence batches and streams use the same query overrides and return the same ordered selections or errors as scalar calls.

**Partial** Pull counts bound pending records. Input payloads and allocations held by callers are separate.

[Record](claims/evidence.toml#L75) · [Contract](../../docs/graph.md#predict-pending-walk-storage) · [Argument 1](../../docs/proofs/graph-alignment.md#ordered-queries-on-a-fixed-graph) · [Argument 2](../../docs/proofs/graph-alignment.md#bounding-pending-paths)

* Source — [src/graph/batch/evidence.rs](../../src/graph/batch/evidence.rs), [src/graph/batch.rs](../../src/graph/batch.rs)
* Regression — [tests/graph_evidence.rs](../../tests/graph_evidence.rs)
* Requires [batch-window](#batch-window), [evidence-outcomes](#evidence-outcomes)
* Used by [report-delivery](#report-delivery), [report-iterator](#report-iterator), [support-prefix](#support-prefix)

### evidence-outcomes

Each requested orientation has a qualifying score or an explicit miss. The comparison preserves missing scores even on a double miss.

**Partial** The comparison gives no probability of correctness or uniqueness within an orientation.

**Comparison** Compare with separately oriented inputs, independent complete-gap prices and endpoint ordering, including the direction of the objective.

[Record](claims/evidence.toml#L35) · [Contract](../../docs/graph.md#did-the-winning-strand-tie) · [Argument 1](../../docs/proofs/graph-alignment.md#which-query-strand-wins)

* Source — [src/graph/evidence.rs](../../src/graph/evidence.rs), [src/graph/batch/evidence.rs](../../src/graph/batch/evidence.rs)
* Compare — [src/graph/tests/strands.rs](../../src/graph/tests/strands.rs)
* Regression — [tests/graph_evidence.rs](../../tests/graph_evidence.rs)
* Requires [evidence-capture](#evidence-capture)
* Used by [evidence-order](#evidence-order), [report-cli](#report-cli), [report-python](#report-python), [report-sdk](#report-sdk), [support-filter](#support-filter), [support-replay](#support-replay), [walk-choice](#walk-choice)

### evidence-separation

Existing graph operations bypass the evidence collector, second search and counters. Reading a strand comparison alone requires no walk or support search.

**Partial** These checks cover callbacks and selected storage failures. They cannot establish identical generated code, live bytes or timing on every build.

[Record](claims/evidence.toml#L103) · [Contract](../../docs/graph.md#did-the-winning-strand-tie)

* Source — [src/graph/batch.rs](../../src/graph/batch.rs), [src/graph/batch/strands.rs](../../src/graph/batch/strands.rs), [src/graph/batch/evidence.rs](../../src/graph/batch/evidence.rs), [src/graph/batch/alternatives.rs](../../src/graph/batch/alternatives.rs), [src/graph/support.rs](../../src/graph/support.rs)
* Regression — [src/graph/evidence.rs](../../src/graph/evidence.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Requires [evidence-capture](#evidence-capture), [batch-request](#batch-request)


## flank

[Full records](claims/flank.toml)

### flank-range

An anchored location reports one attaining half-open range in original target coordinates.

**Partial** No promise connects the chosen extent with an independently issued path call on a tie.

**Comparison** Recompute the optimum across eligible extents and score the selected interval independently.

[Record](claims/flank.toml#L69) · [Contract](../../docs/alignment.md#finding-the-read-in-a-longer-reference)

* Source — [src/lib.rs](../../src/lib.rs), [src/flank.rs](../../src/flank.rs), [src/dispatch.rs](../../src/dispatch.rs)
* Compare — [src/tests.rs](../../src/tests.rs)
* Regression — [src/tests.rs](../../src/tests.rs), [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Requires [flank-score](#flank-score)
* Used by [unit-trace](#unit-trace)

### flank-score

The first anchored frontier consuming the full query gives the minimum over every eligible extent. A dense handoff retains the original bound.

**Partial** The fallback uses the dependency's pinned-end convention. Zero checkpoint and density policy may change the completing implementation.

**Comparison** Compare both anchored directions with scalar rows, including bounded expansion and empty input.

[Record](claims/flank.toml#L31) · [Contract](../../docs/alignment.md#choose-a-function) · [Argument 1](../../docs/proofs/algorithm-selection.md#what-a-restart-can-prove)

* Source — [src/lib.rs](../../src/lib.rs), [src/flank.rs](../../src/flank.rs), [src/wavefront.rs](../../src/wavefront.rs), [src/dispatch.rs](../../src/dispatch.rs)
* Compare — [src/tests.rs](../../src/tests.rs)
* Regression — [src/tests.rs](../../src/tests.rs)
* Requires [flank-trim](#flank-trim), [unit-handoff](#unit-handoff)
* Used by [flank-range](#flank-range), [pairs-engine](#pairs-engine)

### flank-trim

Only the pinned target end is cancelled before a prefix or suffix solve. The remaining window includes every potentially improving extent.

**Partial** Cancellation may change the chosen tied length. An anchored trace must restore the actual pinned coordinates.

**Comparison** Compute scalar minima on untrimmed inputs and replay full paths including the cancelled end.

[Record](claims/flank.toml#L1) · [Contract](../../docs/alignment.md#finding-the-read-in-a-longer-reference)

* Source — [src/flank.rs](../../src/flank.rs), [src/alignment.rs](../../src/alignment.rs), [src/wavefront.rs](../../src/wavefront.rs)
* Compare — [src/tests.rs](../../src/tests.rs), [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Regression — [src/tests.rs](../../src/tests.rs), [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Requires [unit-trim](#unit-trim)
* Used by [flank-score](#flank-score), [unit-leaf](#unit-leaf)


## front

[Full records](claims/front.toml)

### front-band

The high-penalty rolling band preserves all affordable placements and endpoint ties or declines to the existing solver.

**Partial** Heuristic work estimates and diagonal samples provide no negative result. A failed reservation preserves the original work.

**Comparison** Compare bounded moving-band endpoints with unbanded complete-gap solutions, including holes and repricing.

[Record](claims/front.toml#L178) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/advanced-affine.md#a-two-sided-band-for-expensive-moves)

* Source — [src/affine/compute/band.rs](../../src/affine/compute/band.rs), [src/affine/compute.rs](../../src/affine/compute.rs)
* Compare — [src/affine/compute/band/tests.rs](../../src/affine/compute/band/tests.rs)
* Regression — [src/affine/compute/band/tests.rs](../../src/affine/compute/band/tests.rs)
* Requires [affine-reprice](#affine-reprice), [affine-location](#affine-location), [front-events](#front-events)
* Used by [affine-optimal](#affine-optimal)

### front-compose

Reconstruction of a split consumes each paid byte once and charges a crossing gap once while restoring the original end and free-start permissions.

**Partial** The crossing-gap proof assumes a valid winning split and does not validate scratch capacity or every recursion layout.

**Comparison** Use complete-gap minima and rescore the assembled runs in original units after crossing a meeting.

[Record](claims/front.toml#L514) · [Contract](../../docs/alignment.md#charging-less-per-base-for-long-gaps) · [Argument 1](../../docs/proofs/traceback.md#recovering-the-whole-run) · [Argument 2](../../docs/proofs/traceback.md#cutting-a-gap-without-paying-twice)

* Source — [src/affine/trace.rs](../../src/affine/trace.rs), [src/affine/compute.rs](../../src/affine/compute.rs), [src/alignment.rs](../../src/alignment.rs), [src/affine/mod.rs](../../src/affine/mod.rs)
* Compare — [src/affine/tests.rs](../../src/affine/tests.rs)
* Regression — [src/affine/tests.rs](../../src/affine/tests.rs)
* Requires [front-origins](#front-origins), [front-leaf](#front-leaf)
* Used by [affine-optimal](#affine-optimal), [affine-replay](#affine-replay), [cut-join](#cut-join)

### front-events

Sparse score events process every affordable transition exactly at its destination price before retiring its input row.

**Partial** A price-depth proof does not establish the event queue or buffer lifecycle. Exhaustion of a smaller probe is inconclusive for larger bounds.

**Comparison** Compare sparse trials and calls through score-width changes with scalar global and whole-gap prices.

[Record](claims/front.toml#L68) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/traceback.md#bounding-sparse-history-before-recording-it)

* Source — [src/affine/compute.rs](../../src/affine/compute.rs), [src/affine/wavefront.rs](../../src/affine/wavefront.rs)
* Compare — [src/affine/tests.rs](../../src/affine/tests.rs), [src/affine/tests/specialization.rs](../../src/affine/tests/specialization.rs), [src/affine/compute/sparse_tests.rs](../../src/affine/compute/sparse_tests.rs)
* Regression — [src/affine/tests.rs](../../src/affine/tests.rs), [src/affine/compute/sparse_tests.rs](../../src/affine/compute/sparse_tests.rs)
* Requires [front-offers](#front-offers), [front-return](#front-return)
* Used by [affine-optimal](#affine-optimal), [front-band](#front-band), [front-table](#front-table), [shortcut-trial](#shortcut-trial)

### front-free

A bidirectional free-end price or restricted trial can finalize a score only after excluding every cheaper legal placement. Selecting endpoints also requires equal prices.

**Partial** A meeting alone has no canonical endpoint. Growth schedules never supply the lower bound.

**Comparison** Compare free-axis optima with a full matrix that never splits or imposes a trial cap.

[Record](claims/front.toml#L286) · [Contract](../../docs/alignment.md#aligning-an-overlap)

* Source — [src/affine/compute/dense/bidirectional.rs](../../src/affine/compute/dense/bidirectional.rs), [src/affine/compute/dense.rs](../../src/affine/compute/dense.rs)
* Compare — [src/affine/tests.rs](../../src/affine/tests.rs), [src/affine/compute/dense/bidirectional/tests.rs](../../src/affine/compute/dense/bidirectional/tests.rs)
* Regression — [src/affine/tests.rs](../../src/affine/tests.rs), [src/affine/compute/reprice.rs](../../src/affine/compute/reprice.rs)
* Requires [front-rings](#front-rings), [front-regions](#front-regions), [affine-location](#affine-location)
* Used by [affine-optimal](#affine-optimal), [front-pin](#front-pin)

### front-leaf

The single-history walk recovers literal matches and a sequence of paid moves of exactly the selected price in the selected units.

**Partial** This is a leaf order. It does not prescribe a single lexicographic script across all possible split or tile layouts.

**Comparison** Check unbounded and bounded paths by independent replay and whole-gap endpoint selection through repeated flanks.

[Record](claims/front.toml#L480) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/traceback.md#why-greedy-extension-preserves-the-predecessor-tests)

* Source — [src/affine/trace.rs](../../src/affine/trace.rs), [src/affine/compute/dense/offsets.rs](../../src/affine/compute/dense/offsets.rs), [src/affine/wavefront.rs](../../src/affine/wavefront.rs), [src/affine/compute.rs](../../src/affine/compute.rs), [src/alignment.rs](../../src/alignment.rs)
* Compare — [src/affine/tests.rs](../../src/affine/tests.rs)
* Regression — [src/affine/tests.rs](../../src/affine/tests.rs)
* Requires [front-table](#front-table), [front-rings](#front-rings), [front-pin](#front-pin), [path-ops](#path-ops)
* Used by [front-compose](#front-compose), [shortcut-forced](#shortcut-forced)

### front-meet

A winning affine split joins completed reaches or two live halves of the same direction and gap line, charging the opening once.

**Partial** A score certificate needs further origin information to construct a spanning gap. First overlap is insufficient for nonuniform prices.

**Comparison** Use whole-gap minima at exact price holes and meetings. Crossing gaps in the control are never split.

[Record](claims/front.toml#L321) · [Contract](../../docs/alignment.md#charging-less-per-base-for-long-gaps) · [Argument 1](../../docs/proofs/traceback.md#cutting-a-gap-without-paying-twice) · [Argument 2](../../docs/proofs/traceback.md#which-score-differences-must-the-search-keep)

* Source — [src/affine/compute/dense/bidirectional.rs](../../src/affine/compute/dense/bidirectional.rs), [src/affine/compute/dense/offsets.rs](../../src/affine/compute/dense/offsets.rs)
* Compare — [src/affine/tests.rs](../../src/affine/tests.rs), [src/affine/compute/dense/bidirectional/tests.rs](../../src/affine/compute/dense/bidirectional/tests.rs)
* Regression — [src/affine/tests.rs](../../src/affine/tests.rs)
* Requires [front-rings](#front-rings), [affine-piece](#affine-piece)
* Used by [front-projection](#front-projection)

### front-offers

An affine row retains the furthest legal reach on each live diagonal for each open piece and direction, and the best literal extension after closing.

**Partial** The independent gap oracle covers finite cells. Optimized mutable recurrences and extension loops need review for each layout.

**Comparison** Use a complete-gap matrix independent of furthest reaches to test the resulting prices and preferred endpoints.

[Record](claims/front.toml#L1) · [Contract](../../docs/alignment.md#affine-gap-penalties)

* Source — [src/affine/compute.rs](../../src/affine/compute.rs), [src/affine/compute/dense.rs](../../src/affine/compute/dense.rs)
* Compare — [src/affine/tests.rs](../../src/affine/tests.rs)
* Regression — [src/affine/compute/dense/bidirectional/tests.rs](../../src/affine/compute/dense/bidirectional/tests.rs), [src/affine/tests/specialization.rs](../../src/affine/tests/specialization.rs)
* Requires [affine-prices](#affine-prices), [affine-edges](#affine-edges)
* Used by [front-events](#front-events), [front-offset](#front-offset), [front-rings](#front-rings)

### front-offset

Narrow offsets, guards and missing values preserve all live reaches, including the temporary increment at a full edge.

**Partial** Real allocations and target-specific vectorization still require testing. Price widths and coordinate widths have separate limits.

**Comparison** Check prices on mixed widths against complete gaps and replay boundary paths near the narrow range limit.

[Record](claims/front.toml#L105) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/traceback.md#a-large-score-can-have-a-small-offset)

* Source — [src/affine/compute/dense/offsets.rs](../../src/affine/compute/dense/offsets.rs), [src/affine/compute/dense.rs](../../src/affine/compute/dense.rs), [src/affine/wavefront.rs](../../src/affine/wavefront.rs), [src/affine/compute.rs](../../src/affine/compute.rs)
* Compare — [src/affine/tests.rs](../../src/affine/tests.rs), [src/affine/tests/specialization.rs](../../src/affine/tests/specialization.rs)
* Regression — [src/affine/compute/sparse_tests.rs](../../src/affine/compute/sparse_tests.rs)
* Requires [front-offers](#front-offers), [affine-units](#affine-units)
* Used by [front-rings](#front-rings), [front-table](#front-table)

### front-origins

A winning gap split supplies both pre-opening prices and the entire gap for reconstruction.

**Partial** Equal-price scripts can start the same gap at different positions. The first cheap score alone does not identify an origin.

**Comparison** Check whole-gap optima and replay two-piece runs across split boundaries and workspace reuse.

[Record](claims/front.toml#L381) · [Contract](../../docs/alignment.md#charging-less-per-base-for-long-gaps) · [Argument 1](../../docs/proofs/traceback.md#recovering-the-whole-run)

* Source — [src/affine/compute/dense/bidirectional.rs](../../src/affine/compute/dense/bidirectional.rs), [src/affine/compute/dense.rs](../../src/affine/compute/dense.rs), [src/affine/compute.rs](../../src/affine/compute.rs)
* Compare — [src/affine/tests.rs](../../src/affine/tests.rs)
* Regression — [src/affine/compute/dense/bidirectional/tests.rs](../../src/affine/compute/dense/bidirectional/tests.rs), [src/affine/tests.rs](../../src/affine/tests.rs)
* Requires [front-projection](#front-projection)
* Used by [front-compose](#front-compose)

### front-pin

Free-end recovery fixes the preferred end and exact price before using a restricted trace. A failed restriction keeps the complete replay available.

**Partial** The guard bounds one history representation, not total peak storage. Replayed and original runs still need comparison.

**Comparison** Compare unrestricted and bounded recovery with the start and end propagated by an independent complete-gap matrix.

[Record](claims/front.toml#L413) · [Contract](../../docs/alignment.md#aligning-an-overlap) · [Argument 1](../../docs/proofs/traceback.md#bounding-sparse-history-before-recording-it)

* Source — [src/affine/compute.rs](../../src/affine/compute.rs), [src/affine/compute/dense.rs](../../src/affine/compute/dense.rs)
* Compare — [src/affine/tests.rs](../../src/affine/tests.rs), [src/affine/tests/specialization.rs](../../src/affine/tests/specialization.rs)
* Regression — [src/affine/tests.rs](../../src/affine/tests.rs), [src/affine/tests/regions.rs](../../src/affine/tests/regions.rs)
* Requires [front-free](#front-free), [front-return](#front-return)
* Used by [front-leaf](#front-leaf)

### front-projection

Query projection discards a traceback join round only when all retained pairs are disjoint on at least one axis.

**Partial** A nonempty projection is necessary only. Actual complementary diagonal, lag and piece tests still decide the join.

**Comparison** Compare projected searches with complete-gap prices and endpoints on free-root and price-hole examples.

[Record](claims/front.toml#L357) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/traceback.md#rejecting-disjoint-projections)

* Source — [src/affine/compute/dense/bidirectional.rs](../../src/affine/compute/dense/bidirectional.rs)
* Compare — [src/affine/compute/dense/bidirectional/tests.rs](../../src/affine/compute/dense/bidirectional/tests.rs)
* Regression — [src/affine/compute/dense/bidirectional/tests.rs](../../src/affine/compute/dense/bidirectional/tests.rs)
* Requires [front-meet](#front-meet)
* Used by [front-origins](#front-origins)

### front-regions

A weighted regional hit, tie or miss is conclusive only for the complete eligible search at its actual tested price.

**Partial** History overwritten by another region must be replayed with the same unrestricted choice of tie policy.

**Comparison** Compute the unrestricted placement matrix on every example, including a better copy outside a proposed region.

[Record](claims/front.toml#L250) · [Contract](../../docs/alignment.md#aligning-an-overlap) · [Argument 1](../../docs/proofs/advanced-affine.md#seeding-the-compulsory-part-of-a-free-end-query)

* Source — [src/affine/compute/dense/regions.rs](../../src/affine/compute/dense/regions.rs), [src/seed.rs](../../src/seed.rs), [src/affine/compute/dense.rs](../../src/affine/compute/dense.rs)
* Compare — [src/affine/tests/regions.rs](../../src/affine/tests/regions.rs)
* Regression — [src/affine/tests/regions.rs](../../src/affine/tests/regions.rs), [src/affine/tests.rs](../../src/affine/tests.rs)
* Requires [front-seed-price](#front-seed-price), [front-rings](#front-rings)
* Used by [front-free](#front-free)

### front-return

The affine return cone retains all predecessors needed by every qualifying hit and preserves exact ties within it.

**Partial** Further clipping to a proposed trial band can exclude a winner and needs an independent recovery or restart rule.

**Comparison** Compare endpoint and price with scalar solutions that keep all diagonals, including sparse restarts.

[Record](claims/front.toml#L36) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/traceback.md#bounding-sparse-history-before-recording-it) · [Argument 2](../../docs/proofs/advanced-affine.md#several-free-starts-and-ends)

* Source — [src/affine/compute.rs](../../src/affine/compute.rs), [src/affine/compute/dense.rs](../../src/affine/compute/dense.rs), [src/affine/wavefront.rs](../../src/affine/wavefront.rs)
* Compare — [src/affine/compute/sparse_tests.rs](../../src/affine/compute/sparse_tests.rs), [src/affine/tests.rs](../../src/affine/tests.rs)
* Regression — [src/affine/tests/specialization.rs](../../src/affine/tests/specialization.rs)
* Requires [affine-sparse-trial](#affine-sparse-trial), [affine-drift](#affine-drift)
* Used by [front-events](#front-events), [front-pin](#front-pin), [front-rings](#front-rings)

### front-rings

Every dense score update can read the correct lagged predecessors, with unreachable padding outside their bands.

**Partial** Lag arithmetic alone does not verify guarded slices or the compiler-generated vector operations.

**Comparison** Use scalar whole-gap prices for meetings on irregular price lattices with free starts.

[Record](claims/front.toml#L142) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/traceback.md#which-score-differences-must-the-search-keep)

* Source — [src/affine/compute/dense.rs](../../src/affine/compute/dense.rs), [src/affine/compute/dense/bidirectional.rs](../../src/affine/compute/dense/bidirectional.rs), [src/affine/wavefront.rs](../../src/affine/wavefront.rs)
* Compare — [src/affine/tests.rs](../../src/affine/tests.rs), [src/affine/compute/dense/bidirectional/tests.rs](../../src/affine/compute/dense/bidirectional/tests.rs)
* Regression — [src/affine/tests.rs](../../src/affine/tests.rs)
* Requires [front-offers](#front-offers), [front-offset](#front-offset), [front-return](#front-return)
* Used by [front-free](#front-free), [front-leaf](#front-leaf), [front-meet](#front-meet), [front-regions](#front-regions), [shortcut-trial](#shortcut-trial)

### front-seed-price

Disrupting all h disjoint mandatory words requires at least h times the minimum per-word charge across mismatch and gap lines.

**Partial** A survivor only locates a candidate. Repeated hits do not prove any placement price.

**Comparison** Check outcomes against a whole-gap recurrence on separated seeds and free flanks, without relying on a missing-word count.

[Record](claims/front.toml#L217) · [Contract](../../docs/alignment.md#aligning-an-overlap) · [Argument 1](../../docs/proofs/advanced-affine.md#seeding-the-compulsory-part-of-a-free-end-query)

* Source — [src/affine/compute/dense/regions.rs](../../src/affine/compute/dense/regions.rs), [src/affine/compute/proof.rs](../../src/affine/compute/proof.rs), [src/seed.rs](../../src/seed.rs)
* Compare — [src/affine/tests/regions.rs](../../src/affine/tests/regions.rs)
* Regression — [src/affine/tests/regions.rs](../../src/affine/tests/regions.rs), [src/affine/tests.rs](../../src/affine/tests.rs), [src/affine/tests/specialization.rs](../../src/affine/tests/specialization.rs)
* Requires [affine-edges](#affine-edges), [affine-prices](#affine-prices), [infix-regions](#infix-regions)
* Used by [front-regions](#front-regions)

### front-table

A full rectangle of prefix prices can replace sparse completed reaches on the certified forward global leaf without changing predecessor tests.

**Partial** The test checks price independently and compares runs with the original sparse walk. No substitution is justified for free ends or a recursive child.

**Comparison** Compare all runs with the optional table disabled and verify the price with an independent scalar global solver.

[Record](claims/front.toml#L449) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/traceback.md#recovering-the-same-path-from-prefix-prices) · [Argument 2](../../docs/proofs/traceback.md#why-greedy-extension-preserves-the-predecessor-tests) · [Argument 3](../../docs/proofs/traceback.md#storage-and-limits)

* Source — [src/affine/compute/band.rs](../../src/affine/compute/band.rs), [src/affine/compute.rs](../../src/affine/compute.rs), [src/affine/wavefront.rs](../../src/affine/wavefront.rs), [src/affine/trace.rs](../../src/affine/trace.rs)
* Compare — [src/affine/compute/sparse_tests.rs](../../src/affine/compute/sparse_tests.rs)
* Regression — [src/affine/compute/sparse_tests.rs](../../src/affine/compute/sparse_tests.rs)
* Requires [front-events](#front-events), [front-offset](#front-offset)
* Used by [front-leaf](#front-leaf)


## graph

[Full records](claims/graph.toml)

### graph-allocation

An optional reservation may fall back. A required allocation failure reports an error without exposing a partial placement or poisoning the worker.

**Partial** Failure injection exercises specific reservations. It does not bound process memory or operating-system behavior.

[Record](claims/graph.toml#L389) · [Contract](../../docs/graph.md#reuse-a-worker) · [Argument 1](../../docs/proofs/graph-alignment.md#how-much-space-does-a-score-need)

* Source — [src/graph/scalar.rs](../../src/graph/scalar.rs), [src/graph/trace.rs](../../src/graph/trace.rs), [src/graph/adaptive.rs](../../src/graph/adaptive.rs)
* Regression — [tests/graph_memory.rs](../../tests/graph_memory.rs), [src/graph/tests/traceback.rs](../../src/graph/tests/traceback.rs), [src/graph/tests/adaptive.rs](../../src/graph/tests/adaptive.rs)
* Used by [poa-transaction](#poa-transaction), [region-fallback](#region-fallback), [robust-collection](#robust-collection), [robust-limits](#robust-limits), [strip-storage](#strip-storage), [strip-words](#strip-words)

### graph-builder

Building sequences preserves literal labels, insertion-order IDs and exactly the requested connections, with inferred endpoints.

**Partial** The connectivity panel is small. Recheck token exhaustion and locking on hosts without 64-bit atomics.

**Comparison** A transitive closure on three raw segments finds cycles. Construct the expected edge set before calling the builder.

[Record](claims/graph.toml#L1) · [Contract](../../docs/graph.md#prepare-two-alternatives)

* Source — [src/graph/builder.rs](../../src/graph/builder.rs), [src/graph/dag.rs](../../src/graph/dag.rs)
* Compare — [tests/graph.rs](../../tests/graph.rs)
* Regression — [tests/graph.rs](../../tests/graph.rs), [src/graph/builder.rs](../../src/graph/builder.rs)
* Requires [graph-dag](#graph-dag)
* Used by [python-dag](#python-dag)

### graph-canonical

A successful bounded graph cost path equals the unbounded winner down to both cuts, IDs and runs across all completing routes.

**Partial** An all-input comparison of returned reports to an independently ordered solver is outstanding.

**Comparison** Check the independent whole-gap table against complete script enumeration, then compare production winners including tied IDs.

[Record](claims/graph.toml#L362) · [Contract](../../docs/graph.md#read-the-result) · [Argument 1](../../docs/proofs/graph-alignment.md#exact-scores-and-reproducible-walks-on-a-graph)

* Source — [src/graph/adaptive.rs](../../src/graph/adaptive.rs), [src/graph/trace.rs](../../src/graph/trace.rs)
* Compare — [src/graph/tests/mod.rs](../../src/graph/tests/mod.rs), [src/graph/tests/whole.rs](../../src/graph/tests/whole.rs), [src/graph/tests/differential.rs](../../src/graph/tests/differential.rs)
* Regression — [src/graph/tests/differential.rs](../../src/graph/tests/differential.rs)
* Requires [graph-optimal](#graph-optimal), [graph-checkpoint](#graph-checkpoint), [wave-history](#wave-history), [strip-replay](#strip-replay)
* Used by [poa-escape](#poa-escape), [python-placement](#python-placement), [strand-choice](#strand-choice), [walk-identity](#walk-identity)

### graph-checkpoint

Wide traceback reconstructs the same fields and backward choices as full history for any valid stride.

**Partial** The stride panel exercises small lengths and selected large seams. Validate offsets and cursor state for each new storage layout.

**Comparison** Replay on the raw spelling and vary wide checkpoint spacing. Both spacings share a recurrence.

[Record](claims/graph.toml#L245) · [Contract](../../docs/graph.md#reuse-a-worker) · [Argument 1](../../docs/proofs/graph-alignment.md#can-clipped-queries-use-packed-strips) · [Argument 2](../../docs/proofs/graph-alignment.md#how-does-a-shorter-refill-recover-the-same-walk)

* Source — [src/graph/trace.rs](../../src/graph/trace.rs)
* Compare — [src/graph/tests/traceback.rs](../../src/graph/tests/traceback.rs), [src/graph/tests/pieces.rs](../../src/graph/tests/pieces.rs)
* Regression — [tests/graph_limits.rs](../../tests/graph_limits.rs), [src/graph/tests/placement.rs](../../src/graph/tests/placement.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Requires [graph-end](#graph-end), [graph-trace](#graph-trace)
* Used by [graph-canonical](#graph-canonical), [walk-recovery](#walk-recovery)

### graph-cuts

Global, prefix and infix consume the whole query against a legal part of one complete spelling.

**Partial** Enumeration covers only bounded path lengths. Recheck admissible starts and stops for each optimized solver.

**Comparison** Enumerate intervals of raw spellings, including empty ones, and compare the selected cuts and script.

[Record](claims/graph.toml#L66) · [Contract](../../docs/graph.md#choose-what-to-align) · [Argument 1](../../docs/proofs/graph-alignment.md#cuts-and-prices)

* Source — [src/graph/scalar.rs](../../src/graph/scalar.rs), [src/graph/placement.rs](../../src/graph/placement.rs), [src/graph/mod.rs](../../src/graph/mod.rs), [src/graph/pieces.rs](../../src/graph/pieces.rs)
* Compare — [src/graph/tests/placement.rs](../../src/graph/tests/placement.rs), [src/graph/tests/regions.rs](../../src/graph/tests/regions.rs)
* Regression — [src/graph/tests/mod.rs](../../src/graph/tests/mod.rs), [src/graph/tests/placement.rs](../../src/graph/tests/placement.rs)
* Requires [graph-dag](#graph-dag)
* Used by [graph-feasible](#graph-feasible), [graph-wide](#graph-wide), [strip-blocks](#strip-blocks), [strip-border](#strip-border), [wave-finish](#wave-finish)

### graph-dag

Explicit construction accepts exactly well-formed finite byte DAGs with every vertex on a complete path, subject to representability and storage.

**Partial** No exhaustive test covers all sparse ID orders or storage failures. Recheck the dense constructor separately.

**Comparison** Enumerate raw walks and topology validity, then compare the prepared edges and predecessor slices.

[Record](claims/graph.toml#L32) · [Contract](../../docs/graph.md#supply-explicit-ids-and-endpoints)

* Source — [src/graph/dag.rs](../../src/graph/dag.rs), [src/graph/mod.rs](../../src/graph/mod.rs)
* Compare — [src/graph/tests/exhaustive.rs](../../src/graph/tests/exhaustive.rs), [src/graph/tests/scoring.rs](../../src/graph/tests/scoring.rs), [src/graph/dag.rs](../../src/graph/dag.rs)
* Regression — [tests/graph.rs](../../tests/graph.rs), [src/graph/dag.rs](../../src/graph/dag.rs), [src/graph/tests/mod.rs](../../src/graph/tests/mod.rs)
* Used by [graph-builder](#graph-builder), [graph-cuts](#graph-cuts), [graph-trace](#graph-trace), [poa-seed](#poa-seed), [poa-snapshot](#poa-snapshot), [python-dag](#python-dag), [region-axes](#region-axes), [region-reset](#region-reset), [sdk-target](#sdk-target), [strip-mask](#strip-mask), [strip-words](#strip-words), [support-target](#support-target), [walk-chain](#walk-chain), [walk-identity](#walk-identity), [walk-ranks](#walk-ranks), [wave-layout](#wave-layout), [wire-gfa](#wire-gfa), [wire-replay](#wire-replay), [wire-snapshot](#wire-snapshot)

### graph-end

The least stable ID wins among minimum-cost whole-query ends, independent of graph preparation and edge order.

**Partial** A correct end does not determine the charged start or script. Check the remaining decisions separately.

[Record](claims/graph.toml#L192) · [Contract](../../docs/graph.md#read-the-result) · [Argument 1](../../docs/proofs/graph-alignment.md#cuts-and-prices)

* Source — [src/graph/scalar.rs](../../src/graph/scalar.rs), [src/graph/dag.rs](../../src/graph/dag.rs), [src/graph/placement.rs](../../src/graph/placement.rs)
* Regression — [src/graph/tests/placement.rs](../../src/graph/tests/placement.rs), [src/graph/tests/pieces.rs](../../src/graph/tests/pieces.rs)
* Requires [graph-wide](#graph-wide), [graph-overflow](#graph-overflow)
* Used by [graph-checkpoint](#graph-checkpoint), [strip-hit](#strip-hit), [strip-merge](#strip-merge), [walk-recovery](#walk-recovery)

### graph-feasible

A reported graph path consumes exactly its query slice and charged walk, follows real edges and replays at the reported objective value.

**Partial** Replay establishes feasibility only. A more expensive valid walk or an equally good disfavored walk can replay perfectly.

**Comparison** Independently consume the returned edits on the charged subwalk and recompute whole-gap costs.

[Record](claims/graph.toml#L279) · [Contract](../../docs/graph.md#read-the-result) · [Argument 1](../../docs/proofs/graph-alignment.md#cuts-and-prices)

* Source — [src/graph/trace.rs](../../src/graph/trace.rs), [src/graph/placement.rs](../../src/graph/placement.rs), [src/graph/mod.rs](../../src/graph/mod.rs)
* Compare — [src/graph/tests/differential.rs](../../src/graph/tests/differential.rs)
* Regression — [tests/graph_limits.rs](../../tests/graph_limits.rs)
* Requires [graph-trace](#graph-trace), [graph-cuts](#graph-cuts)
* Used by [graph-optimal](#graph-optimal), [region-replay](#region-replay), [sdk-walk](#sdk-walk), [strip-replay](#strip-replay)

### graph-optimal

Whole-query score and path calls minimize cost over every eligible walk and script, returning a hit exactly through the inclusive bound.

**Partial** Finite enumeration and differential tests leave large mixed dispatches unchecked. Compare hits and misses to an independent unrestricted optimum.

**Comparison** Enumerate paths and scripts on tiny DAGs and check prices on both sides of the exact cutoff.

[Record](claims/graph.toml#L315) · [Contract](../../docs/graph.md#choose-what-to-align) · [Argument 1](../../docs/proofs/graph-alignment.md#cuts-and-prices) · [Argument 2](../../docs/proofs/graph-alignment.md#what-a-failed-trial-means)

* Source — [src/graph/adaptive.rs](../../src/graph/adaptive.rs), [src/graph/mod.rs](../../src/graph/mod.rs), [src/graph/pieces.rs](../../src/graph/pieces.rs), [src/graph/placement.rs](../../src/graph/placement.rs)
* Compare — [src/graph/tests/exhaustive.rs](../../src/graph/tests/exhaustive.rs), [src/graph/tests/pieces.rs](../../src/graph/tests/pieces.rs), [src/graph/tests/regions.rs](../../src/graph/tests/regions.rs), [src/graph/tests/placement.rs](../../src/graph/tests/placement.rs)
* Regression — [src/graph/tests/differential.rs](../../src/graph/tests/differential.rs)
* Requires [graph-feasible](#graph-feasible), [wave-restart](#wave-restart), [graph-overflow](#graph-overflow), [graph-wide](#graph-wide)
* Used by [batch-request](#batch-request), [graph-canonical](#graph-canonical), [robust-projection](#robust-projection)

### graph-overflow

A representable optimum survives wider losing offers. An unrepresentable minimum misses a bounded call and raises overflow on an unbounded call.

**Partial** Word size changes the exact boundary. Recheck both integer widths and translated caller errors.

[Record](claims/graph.toml#L162) · [Contract](../../docs/graph.md#choose-what-to-align) · [Argument 1](../../docs/proofs/graph-alignment.md#what-a-failed-trial-means)

* Source — [src/graph/scalar.rs](../../src/graph/scalar.rs), [src/graph/mod.rs](../../src/graph/mod.rs), [src/graph/pieces.rs](../../src/graph/pieces.rs), [src/graph/placement.rs](../../src/graph/placement.rs), [src/graph/clipped.rs](../../src/graph/clipped.rs)
* Regression — [src/graph/tests/mod.rs](../../src/graph/tests/mod.rs), [src/graph/tests/placement.rs](../../src/graph/tests/placement.rs), [src/graph/tests/clipped.rs](../../src/graph/tests/clipped.rs), [src/graph/tests/scoring.rs](../../src/graph/tests/scoring.rs), [src/graph/tests/pieces.rs](../../src/graph/tests/pieces.rs), [tests/graph.rs](../../tests/graph.rs)
* Requires [graph-tariffs](#graph-tariffs)
* Used by [graph-end](#graph-end), [graph-optimal](#graph-optimal), [python-placement](#python-placement), [region-scale](#region-scale), [sdk-slots](#sdk-slots), [strand-errors](#strand-errors), [walk-prices](#walk-prices)

### graph-tariffs

Each maximal gap run pays the smaller whole-line price, including across joins. Opposite adjacent gaps pay separately.

**Partial** Check prices at and beyond crossovers for each representation of a paid field.

**Comparison** Rescore maximal runs and compare with script enumeration and pairwise reductions. Check both orders of the lines.

[Record](claims/graph.toml#L106) · [Contract](../../docs/graph.md#choose-a-gap-penalty) · [Argument 1](../../docs/proofs/graph-alignment.md#cuts-and-prices)

* Source — [src/graph/scalar.rs](../../src/graph/scalar.rs), [src/graph/pieces.rs](../../src/graph/pieces.rs), [src/graph/mod.rs](../../src/graph/mod.rs), [src/affine/mod.rs](../../src/affine/mod.rs)
* Compare — [src/graph/tests/pieces.rs](../../src/graph/tests/pieces.rs)
* Regression — [src/graph/tests/scoring.rs](../../src/graph/tests/scoring.rs), [src/graph/tests/mod.rs](../../src/graph/tests/mod.rs), [src/graph/tests/regions.rs](../../src/graph/tests/regions.rs)
* Used by [graph-overflow](#graph-overflow), [graph-trace](#graph-trace), [graph-wide](#graph-wide), [region-overlap](#region-overlap), [region-reset](#region-reset), [region-scale](#region-scale), [strip-blocks](#strip-blocks), [strip-mask](#strip-mask), [strip-width](#strip-width), [walk-prices](#walk-prices), [walk-ranks](#walk-ranks), [wave-launch](#wave-launch), [wave-width](#wave-width)

### graph-trace

At each backward step, choose the first attaining operation and predecessor, retaining exactly the gap lines still consistent with the chosen suffix.

**Partial** Inspect that every reachable insertion without an extension has an opening. The final equality is a debug assertion.

**Comparison** Choose among scripts on raw walks and compare backward priorities in ties, including reversed predecessor storage.

[Record](claims/graph.toml#L212) · [Contract](../../docs/graph.md#read-the-result) · [Argument 1](../../docs/proofs/graph-alignment.md#cuts-and-prices) · [Argument 2](../../docs/proofs/graph-alignment.md#can-clipped-queries-use-packed-strips)

* Source — [src/graph/trace.rs](../../src/graph/trace.rs)
* Compare — [src/graph/tests/pieces.rs](../../src/graph/tests/pieces.rs), [src/graph/tests/mod.rs](../../src/graph/tests/mod.rs)
* Regression — [tests/graph_limits.rs](../../tests/graph_limits.rs)
* Requires [graph-tariffs](#graph-tariffs), [graph-dag](#graph-dag)
* Used by [graph-checkpoint](#graph-checkpoint), [graph-feasible](#graph-feasible), [walk-recovery](#walk-recovery), [wave-history](#wave-history)

### graph-wide

The wide recurrence computes the least prefix cost at every live field, taking separate incoming minima for completed, paired and paid offers.

**Partial** Whole-spelling oracles cover selected examples. Shared recurrences in two solvers can share a defect.

**Comparison** Enumerate scripts at joins and replay the winner. Intermediate losing fields are observed through the continuation.

[Record](claims/graph.toml#L137) · [Contract](../../docs/graph.md#choose-a-gap-penalty) · [Argument 1](../../docs/proofs/graph-alignment.md#cuts-and-prices)

* Source — [src/graph/scalar.rs](../../src/graph/scalar.rs)
* Compare — [src/graph/tests/mod.rs](../../src/graph/tests/mod.rs)
* Requires [graph-tariffs](#graph-tariffs), [graph-cuts](#graph-cuts)
* Used by [graph-end](#graph-end), [graph-optimal](#graph-optimal), [poa-restriction](#poa-restriction), [strip-retry](#strip-retry), [walk-offers](#walk-offers), [wave-restart](#wave-restart)


## grid

[Full records](claims/grid.toml)

### grid-band

Any global path within the selected upper price stays between the displacement walls computed from the two gap totals.

**Partial** A cost bound protects the set of affordable optima. Identical scripts also depend on how the same cells are replayed.

**Comparison** Compare priced and recovered outcomes with unbanded scalar global solutions on shifted and displaced cases.

[Record](claims/grid.toml#L193) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/exact-corridors.md#when-opening-a-gap-has-its-own-price)

* Source — [src/affine/grid/band.rs](../../src/affine/grid/band.rs), [src/affine/grid/corridor.rs](../../src/affine/grid/corridor.rs), [src/affine/grid.rs](../../src/affine/grid.rs)
* Compare — [src/affine/grid/tests.rs](../../src/affine/grid/tests.rs)
* Regression — [src/affine/grid/tests.rs](../../src/affine/grid/tests.rs)
* Requires [grid-pilot](#grid-pilot), [affine-drift](#affine-drift)
* Used by [grid-near](#grid-near), [grid-slide](#grid-slide), [grid-words](#grid-words), [guide-copies](#guide-copies)

### grid-events

The reverse return scan counts every row where an excursion might overflow the capped match credit.

**Partial** The occurrence table counts possible events. Actual excursion placement is unconstrained by collisions.

**Comparison** Use absolute global scores to test the effect of the return scan on speculative acceptance. This checks the outcome indirectly.

[Record](claims/grid.toml#L254) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/returns.md#counting-possible-overflows) · [Argument 2](../../docs/proofs/returns.md#the-reverse-scan)

* Source — [src/affine/grid/corridor/returning.rs](../../src/affine/grid/corridor/returning.rs), [src/affine/grid/corridor.rs](../../src/affine/grid/corridor.rs)
* Compare — [src/affine/grid/corridor/returning.rs](../../src/affine/grid/corridor/returning.rs)
* Regression — [src/affine/grid/corridor/returning.rs](../../src/affine/grid/corridor/returning.rs)
* Requires [grid-slide](#grid-slide)
* Used by [grid-return](#grid-return)

### grid-exit

A moving wall may remove only exits through which every completion exceeds the current ceiling.

**Partial** A price above the ceiling can stand for a dead corridor. It provides no exact value above that ceiling.

**Comparison** Check suffix charges with scalar prefix and completion arrays and test accepted results against unpruned scores and replay.

[Record](claims/grid.toml#L411) · [Contract](../../docs/alignment.md#charging-less-per-base-for-long-gaps) · [Argument 1](../../docs/proofs/exact-corridors.md#when-opening-a-gap-has-its-own-price) · [Argument 2](../../docs/proofs/exact-corridors.md#why-checking-the-first-exit-suffices)

* Source — [src/affine/grid/moving.rs](../../src/affine/grid/moving.rs), [src/affine/grid/band.rs](../../src/affine/grid/band.rs), [src/affine/grid/anchors.rs](../../src/affine/grid/anchors.rs)
* Compare — [src/affine/grid/moving/tests.rs](../../src/affine/grid/moving/tests.rs)
* Regression — [src/affine/grid/moving/tests.rs](../../src/affine/grid/moving/tests.rs)
* Requires [grid-words](#grid-words), [grid-travel](#grid-travel)
* Used by [grid-resume](#grid-resume)

### grid-far

A distant placement is charged no more than its price by the projected insertion and deletion scan.

**Partial** The far reduction fails for cheap mismatches. Word recurrences, partial groups and sentinel sizes require implementation review.

**Comparison** Perturb the guide and compare every applicable combined lower bound with unpruned scalar completion prices.

[Record](claims/grid.toml#L362) · [Contract](../../docs/alignment.md#charging-less-per-base-for-long-gaps) · [Argument 1](../../docs/proofs/exact-corridors.md#when-opening-a-gap-has-its-own-price)

* Source — [src/affine/grid/floors.rs](../../src/affine/grid/floors.rs), [src/affine/grid/moving.rs](../../src/affine/grid/moving.rs)
* Compare — [src/affine/grid/moving/tests.rs](../../src/affine/grid/moving/tests.rs)
* Regression — [src/affine/grid/moving/tests.rs](../../src/affine/grid/moving/tests.rs)
* Requires [grid-near](#grid-near)
* Used by [grid-travel](#grid-travel)

### grid-free

Free rectangles initialize only the allowed axis prefixes at zero and choose the preferred endpoint over both admissible edges.

**Partial** The reverse endpoint order does not by itself fix all traceback ties.

**Comparison** Compute both preferred ends and starts in a scalar matrix, then compare recovered paths by replay.

[Record](claims/grid.toml#L122) · [Contract](../../docs/alignment.md#aligning-an-overlap) · [Argument 1](../../docs/proofs/advanced-affine.md#several-free-starts-and-ends)

* Source — [src/affine/grid/free.rs](../../src/affine/grid/free.rs), [src/affine/grid.rs](../../src/affine/grid.rs), [src/affine/compute/adaptive.rs](../../src/affine/compute/adaptive.rs), [src/affine/compute.rs](../../src/affine/compute.rs)
* Compare — [src/affine/grid/tests.rs](../../src/affine/grid/tests.rs), [src/affine/tests.rs](../../src/affine/tests.rs)
* Requires [grid-free-screen](#grid-free-screen), [grid-lanes](#grid-lanes), [affine-location](#affine-location)
* Used by [grid-seam](#grid-seam)

### grid-free-screen

A free-end word screen can reject only a cutoff below a lower bound for mandatory bytes.

**Partial** Small independent cases can bypass the screen. The displacement regression checks the skip criterion separately.

**Comparison** Compare cutoff decisions with a complete-gap matrix over all short free-axis combinations.

[Record](claims/grid.toml#L93) · [Contract](../../docs/alignment.md#aligning-an-overlap) · [Argument 1](../../docs/proofs/advanced-affine.md#seeding-the-compulsory-part-of-a-free-end-query)

* Source — [src/affine/compute/adaptive.rs](../../src/affine/compute/adaptive.rs), [src/affine/grid/missing.rs](../../src/affine/grid/missing.rs), [src/affine/compute.rs](../../src/affine/compute.rs)
* Compare — [src/affine/tests.rs](../../src/affine/tests.rs), [src/affine/grid/tests.rs](../../src/affine/grid/tests.rs)
* Regression — [src/affine/grid/tests.rs](../../src/affine/grid/tests.rs)
* Requires [grid-model](#grid-model), [affine-edges](#affine-edges)
* Used by [grid-free](#grid-free)

### grid-lanes

Packed column ordering, padding and vector shifts preserve the incoming offers, literal equality and final residues of all live cells.

**Partial** A native run exercises only compiled paths. Recheck SSE2 with and without signed minima, AVX2 and NEON on the corresponding targets.

**Comparison** Check against absolute prices and integrate the bottom boundary independently when available. Verify consumption by replay.

[Record](claims/grid.toml#L61) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/advanced-affine.md#recovering-scores-that-wrap-around-a-byte)

* Source — [src/affine/grid.rs](../../src/affine/grid.rs), [src/affine/grid/kernel.rs](../../src/affine/grid/kernel.rs), [src/affine/grid/kernel/diagonal.rs](../../src/affine/grid/kernel/diagonal.rs), [src/affine/grid/kernel/strips.rs](../../src/affine/grid/kernel/strips.rs)
* Compare — [src/affine/grid/tests.rs](../../src/affine/grid/tests.rs)
* Requires [grid-offers](#grid-offers)
* Used by [grid-free](#grid-free), [grid-near](#grid-near), [grid-pilot](#grid-pilot), [grid-residue](#grid-residue)

### grid-layout

A storage or scheduling decision cannot turn a decline into a miss or change an attaining path with a successful cutoff.

**Partial** This is a decision rule for reported declines. Infallible allocations and process-level exhaustion are outside that rule.

**Comparison** Compare sparse and direct runs, independently rescore their paths and check prices against an absolute scalar solve.

[Record](claims/grid.toml#L548) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/traceback.md#the-same-split-at-a-grid-checkpoint)

* Source — [src/affine/grid.rs](../../src/affine/grid.rs), [src/affine/grid/band.rs](../../src/affine/grid/band.rs), [src/affine/compute/adaptive.rs](../../src/affine/compute/adaptive.rs), [src/affine/grid/trace.rs](../../src/affine/grid/trace.rs)
* Compare — [src/affine/grid/tests.rs](../../src/affine/grid/tests.rs), [src/affine/grid/moving/tests.rs](../../src/affine/grid/moving/tests.rs)
* Regression — [src/affine/compute/adaptive.rs](../../src/affine/compute/adaptive.rs), [src/affine/grid/tests.rs](../../src/affine/grid/tests.rs), [src/affine/grid/moving/tests.rs](../../src/affine/grid/moving/tests.rs)
* Requires [grid-resume](#grid-resume), [grid-return](#grid-return)
* Used by [affine-optimal](#affine-optimal), [affine-summary](#affine-summary), [guide-decline](#guide-decline)

### grid-model

The byte grid accepts only prices with enough signed headroom for both outgoing gap offers and every attaining pair.

**Partial** These arithmetic bounds depend on initial borders and the reachability of the paired alternative in each restricted fill.

**Comparison** Use whole-gap and absolute scalar prices at byte limits, then recompute the price and counts of emitted runs.

[Record](claims/grid.toml#L1) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/advanced-affine.md#recovering-scores-that-wrap-around-a-byte)

* Source — [src/affine/grid.rs](../../src/affine/grid.rs), [src/affine/compute/adaptive.rs](../../src/affine/compute/adaptive.rs)
* Compare — [src/affine/grid/tests.rs](../../src/affine/grid/tests.rs)
* Requires [affine-prices](#affine-prices), [affine-units](#affine-units)
* Used by [grid-free-screen](#grid-free-screen), [grid-offers](#grid-offers), [period-bound](#period-bound)

### grid-near

A near-window piece floor allows every legal entrance, including entry in an open line.

**Partial** A value local to the window needs a separate bound for placements wholly to the left or right.

**Comparison** Compare at each affordable field with an absolute backward recurrence that retains open gaps. This observes the combined bound.

[Record](claims/grid.toml#L338) · [Contract](../../docs/alignment.md#charging-less-per-base-for-long-gaps) · [Argument 1](../../docs/proofs/exact-corridors.md#when-opening-a-gap-has-its-own-price)

* Source — [src/affine/grid/floors.rs](../../src/affine/grid/floors.rs), [src/affine/grid.rs](../../src/affine/grid.rs), [src/affine/grid/moving.rs](../../src/affine/grid/moving.rs)
* Compare — [src/affine/grid/moving/tests.rs](../../src/affine/grid/moving/tests.rs)
* Regression — [src/affine/grid/moving/tests.rs](../../src/affine/grid/moving/tests.rs)
* Requires [grid-lanes](#grid-lanes), [grid-band](#grid-band)
* Used by [grid-far](#grid-far), [grid-travel](#grid-travel)

### grid-offers

Each interior cell advances the best complete price and a separate perpendicular gap offer per piece by exact differences.

**Partial** The minus-opening range and rebasing need checking again if more states or asymmetric penalties are introduced.

**Comparison** Compare grid prices with whole-gap or scalar global scores and replay across strip edges in both orientations.

[Record](claims/grid.toml#L29) · [Contract](../../docs/alignment.md#charging-less-per-base-for-long-gaps) · [Argument 1](../../docs/proofs/advanced-affine.md#recovering-scores-that-wrap-around-a-byte) · [Argument 2](../../docs/proofs/traceback.md#the-same-split-at-a-grid-checkpoint)

* Source — [src/affine/grid.rs](../../src/affine/grid.rs), [src/affine/grid/kernel.rs](../../src/affine/grid/kernel.rs)
* Compare — [src/affine/grid/tests.rs](../../src/affine/grid/tests.rs)
* Requires [grid-model](#grid-model)
* Used by [grid-lanes](#grid-lanes), [grid-slide](#grid-slide)

### grid-pilot

An upper price from a pilot is backed by a complete feasible walk or bounded by a separately supplied cap.

**Partial** A pilot alone gives no lower bound or tie guarantee. A caller budget alone need not be attainable.

**Comparison** Compare proposed and resulting prices with an unrestricted scalar recurrence, including detours and opposing gaps.

[Record](claims/grid.toml#L149) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/exact-corridors.md#from-the-pilot-to-a-certified-region) · [Argument 2](../../docs/proofs/advanced-affine.md#keeping-a-complete-forecast)

* Source — [src/affine/grid/band.rs](../../src/affine/grid/band.rs)
* Compare — [src/affine/grid/tests.rs](../../src/affine/grid/tests.rs), [src/affine/grid/band.rs](../../src/affine/grid/band.rs)
* Regression — [src/affine/grid/band.rs](../../src/affine/grid/band.rs)
* Requires [grid-lanes](#grid-lanes), [shortcut-forecast](#shortcut-forecast)
* Used by [grid-band](#grid-band), [guide-path](#guide-path)

### grid-residue

Local price differences identify attaining diagonal and gap predecessors even after the stored prefix price wraps.

**Partial** A run on a platform with 16-byte lanes cannot exercise the AVX2 nibble path.

**Comparison** Use absolute scalar prices and rescore recovered runs after modular wrap, including a dominated diagonal.

[Record](claims/grid.toml#L450) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/advanced-affine.md#recovering-scores-that-wrap-around-a-byte)

* Source — [src/affine/grid.rs](../../src/affine/grid.rs), [src/affine/grid/kernel/strips.rs](../../src/affine/grid/kernel/strips.rs), [src/affine/grid/trace.rs](../../src/affine/grid/trace.rs), [src/affine/grid/corridor.rs](../../src/affine/grid/corridor.rs)
* Compare — [src/affine/grid/tests.rs](../../src/affine/grid/tests.rs)
* Requires [grid-lanes](#grid-lanes), [grid-slide](#grid-slide)
* Used by [grid-seam](#grid-seam)

### grid-resume

Sparse saved rows recover the live tiles of the same affordable script, including any open state of the cursor.

**Partial** The tests cover forced block splits and reuse. They cannot establish that every allocator failure is recoverable.

**Comparison** Use unrestricted prices and full recovery as controls for resumed corridors. Replay the emitted edits independently.

[Record](claims/grid.toml#L512) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/exact-corridors.md#when-opening-a-gap-has-its-own-price) · [Argument 2](../../docs/proofs/traceback.md#the-same-split-at-a-grid-checkpoint)

* Source — [src/affine/grid/moving.rs](../../src/affine/grid/moving.rs), [src/affine/grid/trace.rs](../../src/affine/grid/trace.rs), [src/affine/grid.rs](../../src/affine/grid.rs), [src/affine/grid/free.rs](../../src/affine/grid/free.rs)
* Compare — [src/affine/grid/moving/tests.rs](../../src/affine/grid/moving/tests.rs)
* Regression — [src/affine/grid/moving/tests.rs](../../src/affine/grid/moving/tests.rs)
* Requires [grid-exit](#grid-exit), [grid-seam](#grid-seam)
* Used by [grid-layout](#grid-layout), [guide-fill](#guide-fill)

### grid-return

A speculative short band can settle a price only when both first exits lose strictly after allowing a return with an open gap.

**Partial** The inequalities rely on specific normalized tariffs. Widening the eligibility rules requires a new excursion bound.

**Comparison** Compute unrestricted scalar costs for excursions returning inside the trial and for a cheaper neighboring copy.

[Record](claims/grid.toml#L279) · [Contract](../../docs/alignment.md#charging-less-per-base-for-long-gaps) · [Argument 1](../../docs/proofs/returns.md#one-excursion) · [Argument 2](../../docs/proofs/returns.md#two-pieces) · [Argument 3](../../docs/proofs/returns.md#the-reverse-scan)

* Source — [src/affine/grid/corridor/returning.rs](../../src/affine/grid/corridor/returning.rs), [src/affine/compute/adaptive.rs](../../src/affine/compute/adaptive.rs)
* Compare — [src/affine/grid/corridor/returning.rs](../../src/affine/grid/corridor/returning.rs)
* Requires [grid-events](#grid-events)
* Used by [grid-layout](#grid-layout)

### grid-seam

Tile replay retains the price and identity of an open gap until its true opening is consumed.

**Partial** A boundary can select a different tied gap than one uninterrupted rectangle. This is a replay rule within a fixed layout.

**Comparison** Replay the emitted runs and compare with scalar costs at horizontal, vertical and free-end checkpoint crossings.

[Record](claims/grid.toml#L479) · [Contract](../../docs/alignment.md#charging-less-per-base-for-long-gaps) · [Argument 1](../../docs/proofs/traceback.md#the-same-split-at-a-grid-checkpoint) · [Argument 2](../../docs/proofs/advanced-affine.md#recovering-scores-that-wrap-around-a-byte)

* Source — [src/affine/grid/band.rs](../../src/affine/grid/band.rs), [src/affine/grid/trace.rs](../../src/affine/grid/trace.rs), [src/affine/grid.rs](../../src/affine/grid.rs)
* Compare — [src/affine/grid/tests.rs](../../src/affine/grid/tests.rs)
* Regression — [src/affine/grid/tests.rs](../../src/affine/grid/tests.rs)
* Requires [grid-residue](#grid-residue), [grid-free](#grid-free)
* Used by [affine-replay](#affine-replay), [grid-resume](#grid-resume), [guide-repair](#guide-repair)

### grid-slide

The sliding antidiagonal calculation restricts legal predecessors without changing the price of the best path known to stay inside.

**Partial** The wall argument is specific to the entry conditions of each call. Pilot paths and final band histories have different uses.

**Comparison** Use unrestricted scalar prices and replay on both wall orientations, including gaps in opposing directions.

[Record](claims/grid.toml#L225) · [Contract](../../docs/alignment.md#affine-gap-penalties)

* Source — [src/affine/grid/corridor.rs](../../src/affine/grid/corridor.rs), [src/affine/grid/band.rs](../../src/affine/grid/band.rs)
* Compare — [src/affine/grid/tests.rs](../../src/affine/grid/tests.rs)
* Regression — [src/affine/grid/tests.rs](../../src/affine/grid/tests.rs)
* Requires [grid-band](#grid-band), [grid-offers](#grid-offers)
* Used by [grid-events](#grid-events), [grid-residue](#grid-residue)

### grid-travel

A remaining floor by place combines only disjoint whole pieces and never double charges their shifts.

**Partial** The table geometry is specialized to the supported tile heights and grouping. Final scores alone rarely expose a one-unit error here.

**Comparison** Check the combined floor at every affordable position against the absolute remaining price in each directional state.

[Record](claims/grid.toml#L388) · [Contract](../../docs/alignment.md#charging-less-per-base-for-long-gaps) · [Argument 1](../../docs/proofs/exact-corridors.md#when-opening-a-gap-has-its-own-price)

* Source — [src/affine/grid/floors.rs](../../src/affine/grid/floors.rs), [src/affine/grid/moving.rs](../../src/affine/grid/moving.rs)
* Compare — [src/affine/grid/moving/tests.rs](../../src/affine/grid/moving/tests.rs)
* Regression — [src/affine/grid/moving/tests.rs](../../src/affine/grid/moving/tests.rs)
* Requires [grid-near](#grid-near), [grid-far](#grid-far)
* Used by [grid-exit](#grid-exit)

### grid-words

The sum of mandatory drift and discounted suffix word charges lower-bounds every affordable continuation leaving an edge in the applicable direction.

**Partial** The charge applies only with the correct sign of drift. A free-end screen uses a different decomposition.

**Comparison** Construct scalar forward and backward cost arrays and compare drift plus word floors with the available suffix price in each live state.

[Record](claims/grid.toml#L310) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/exact-corridors.md#when-opening-a-gap-has-its-own-price)

* Source — [src/affine/grid/missing.rs](../../src/affine/grid/missing.rs), [src/affine/grid.rs](../../src/affine/grid.rs), [src/affine/grid/floors.rs](../../src/affine/grid/floors.rs), [src/affine/grid/moving.rs](../../src/affine/grid/moving.rs), [src/witness.rs](../../src/witness.rs)
* Compare — [src/affine/grid/moving/tests.rs](../../src/affine/grid/moving/tests.rs)
* Regression — [src/affine/grid/missing.rs](../../src/affine/grid/missing.rs)
* Requires [grid-band](#grid-band)
* Used by [grid-exit](#grid-exit)


## guide

[Full records](claims/guide.toml)

### guide-balance

Capped credit bounds the gain of an excursion between consecutive shared pairs with no restart at an intermediate vertex.

**Partial** A higher cap requires a separate argument for credit that survives a gap.

**Comparison** Compute scalar capped balances on short words and check the resulting walls with a table that prefers wall contact.

[Record](claims/guide.toml#L64) · [Contract](../../docs/alignment.md#charging-less-per-base-for-long-gaps) · [Argument 1](../../docs/proofs/contacts.md#pricing-displacement-and-matches-separately)

* Source — [src/affine/grid/strip/scan.rs](../../src/affine/grid/strip/scan.rs)
* Compare — [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs)
* Regression — [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs)
* Requires [guide-path](#guide-path)
* Used by [guide-carry](#guide-carry), [guide-deficit](#guide-deficit), [guide-masks](#guide-masks)

### guide-carry

The denser refinement accounts for credit that can survive a short gap on another diagonal.

**Partial** This higher-cap filter relies on the full short-gap price profile. The larger cap is not generally valid for another tariff.

**Comparison** Enumerate all whole gaps for an unsparsified balance and compare packed deficits against scalar updates.

[Record](claims/guide.toml#L175) · [Contract](../../docs/alignment.md#charging-less-per-base-for-long-gaps) · [Argument 1](../../docs/proofs/contacts.md#pricing-displacement-and-matches-separately)

* Source — [src/affine/grid/strip/scan/carry.rs](../../src/affine/grid/strip/scan/carry.rs), [src/affine/grid/strip/scan.rs](../../src/affine/grid/strip/scan.rs)
* Compare — [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs), [src/affine/grid/strip/scan/carry.rs](../../src/affine/grid/strip/scan/carry.rs)
* Requires [guide-balance](#guide-balance)
* Used by [guide-refine](#guide-refine)

### guide-copies

The complete projected-hit scan reports all necessary target endpoints in range even when the left bound moves through the word.

**Partial** The visit limit is safe only if the incomplete set is never used to remove a cell.

**Comparison** Compare moving hits with a filtered complete index, including aliases and edge bins. Both use the same projection.

[Record](claims/guide.toml#L121) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/contacts.md#a-strip-around-the-known-path)

* Source — [src/affine/grid/strip/witness.rs](../../src/affine/grid/strip/witness.rs), [src/affine/grid/strip/scan.rs](../../src/affine/grid/strip/scan.rs)
* Compare — [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs)
* Regression — [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs)
* Requires [guide-masks](#guide-masks), [grid-band](#grid-band)
* Used by [guide-refund](#guide-refund)

### guide-decline

A crowded, unsupported, over-budget or overly wide strip leaves the outstanding global request intact.

**Partial** Different shortlist decisions for price and trace have to converge on the same optimum. A length heuristic can change which path is used.

**Comparison** Use full global scores and replay to check the outcome after abandoning a crowded strip, including exact caller cutoffs.

[Record](claims/guide.toml#L369) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/contacts.md#what-is-proved)

* Source — [src/affine/grid/strip.rs](../../src/affine/grid/strip.rs), [src/affine/grid/strip/scan.rs](../../src/affine/grid/strip/scan.rs), [src/affine/grid.rs](../../src/affine/grid.rs), [src/affine/compute/adaptive.rs](../../src/affine/compute/adaptive.rs)
* Compare — [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs)
* Regression — [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs)
* Requires [guide-repair](#guide-repair), [grid-layout](#grid-layout), [cut-join](#cut-join)
* Used by [affine-optimal](#affine-optimal)

### guide-deficit

A cost guide may omit an event just after a literal stretch only while a positive credit deficit excludes overflow.

**Partial** Only whole-step vertices and the stated rates justify the initial deficit.

**Comparison** Compute credit with all gap arrivals and only the marked exclusions, then test every skip and compare tied optima with the walls.

[Record](claims/guide.toml#L150) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/contacts.md#immediately-after-a-marked-stretch)

* Source — [src/affine/grid/strip/scan.rs](../../src/affine/grid/strip/scan.rs)
* Compare — [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs)
* Requires [guide-balance](#guide-balance), [guide-price](#guide-price)
* Used by [guide-refund](#guide-refund)

### guide-fill

The filled strip uses actual overlapping borders and reaches the original terminal corner without restarting any gap at a moving wall.

**Partial** Row recording and refill use different granularities. Price samples alone do not establish the prefix path used for recovery.

**Comparison** Compute full scalar global prices and independently replay successful guide, repaired and checkpoint answers.

[Record](claims/guide.toml#L300) · [Contract](../../docs/alignment.md#charging-less-per-base-for-long-gaps) · [Argument 1](../../docs/proofs/contacts.md#a-strip-around-the-known-path) · [Argument 2](../../docs/proofs/traceback.md#the-same-split-at-a-grid-checkpoint)

* Source — [src/affine/grid/strip.rs](../../src/affine/grid/strip.rs), [src/affine/grid/band.rs](../../src/affine/grid/band.rs), [src/affine/grid/moving.rs](../../src/affine/grid/moving.rs), [src/affine/grid/strip/scan.rs](../../src/affine/grid/strip/scan.rs)
* Compare — [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs)
* Regression — [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs)
* Requires [guide-refine](#guide-refine), [grid-resume](#grid-resume)
* Used by [guide-repair](#guide-repair)

### guide-masks

Every ordinary positive overflow has a terminal projected pattern that the active mask family can report.

**Partial** A change in scale, cap or suffix length can invalidate all old projections even if the end-to-end answer still passes.

**Comparison** Enumerate mismatch patterns and check that every scalar credit overflow appears in the projected hit lists.

[Record](claims/guide.toml#L93) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/contacts.md#pricing-displacement-and-matches-separately)

* Source — [src/affine/grid/strip/witness.rs](../../src/affine/grid/strip/witness.rs), [src/affine/grid/strip/scan.rs](../../src/affine/grid/strip/scan.rs)
* Compare — [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs)
* Requires [guide-balance](#guide-balance)
* Used by [guide-copies](#guide-copies)

### guide-path

A pilot guide supplies feasible segment prices at the marked paired steps and corners used in the strip bound.

**Partial** The cumulative guide overprice can weaken the bound. Guide-only attainment does not exclude a cheaper path.

**Comparison** Compare guide prices with unconstrained scalar prices. A second table prefers touching any artificial wall on a tie.

[Record](claims/guide.toml#L1) · [Contract](../../docs/alignment.md#charging-less-per-base-for-long-gaps) · [Argument 1](../../docs/proofs/contacts.md#contacts) · [Argument 2](../../docs/proofs/contacts.md#a-strip-around-the-known-path)

* Source — [src/affine/grid/strip/scan.rs](../../src/affine/grid/strip/scan.rs), [src/affine/grid/anchors.rs](../../src/affine/grid/anchors.rs)
* Compare — [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs)
* Regression — [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs)
* Requires [grid-pilot](#grid-pilot), [cut-index](#cut-index)
* Used by [guide-balance](#guide-balance), [guide-price](#guide-price)

### guide-price

Cost-only subdivision uses a literal ordered word or prices the complete hole without reading a pilot path.

**Partial** The procedure need not find all literal contacts. Any resulting event bound must still account for unmarked matches.

**Comparison** Use the scalar global optimum as a floor on wrapped-index and cost-only guide prices, including aliases.

[Record](claims/guide.toml#L36) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/contacts.md#a-strip-around-the-known-path)

* Source — [src/affine/grid/strip/scan/price.rs](../../src/affine/grid/strip/scan/price.rs), [src/affine/grid/strip/scan.rs](../../src/affine/grid/strip/scan.rs)
* Compare — [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs)
* Regression — [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs)
* Requires [guide-path](#guide-path)
* Used by [affine-rolling](#affine-rolling), [guide-deficit](#guide-deficit)

### guide-refine

A second pass may tighten an existing strip only with a complete conservative event set in the first region.

**Partial** The sorted cursor assumes the lower boundary never retreats for that key.

**Comparison** Compare against dense whole-gap credit and a scalar table that detects even a tied optimum at an artificial wall.

[Record](claims/guide.toml#L268) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/contacts.md#a-strip-around-the-known-path) · [Argument 2](../../docs/proofs/contacts.md#pricing-displacement-and-matches-separately)

* Source — [src/affine/grid/strip/fine.rs](../../src/affine/grid/strip/fine.rs), [src/affine/grid/strip/scan.rs](../../src/affine/grid/strip/scan.rs)
* Compare — [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs)
* Regression — [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs)
* Requires [guide-walls](#guide-walls), [guide-carry](#guide-carry)
* Used by [guide-fill](#guide-fill)

### guide-refund

The prefix potential refunds enough credit for all unmarked events that an excursion can collect between its two contacts.

**Partial** Monotone contact traversal and the bin boundary conventions are separate from the pricing inequality.

**Comparison** Use absolute grid costs that favor wall contact on a tie, then deliberately remove events to expose a lost optimum.

[Record](claims/guide.toml#L203) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/contacts.md#a-strip-around-the-known-path) · [Argument 2](../../docs/proofs/contacts.md#pricing-displacement-and-matches-separately)

* Source — [src/affine/grid/strip/scan.rs](../../src/affine/grid/strip/scan.rs)
* Compare — [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs)
* Requires [guide-copies](#guide-copies), [guide-deficit](#guide-deficit)
* Used by [guide-walls](#guide-walls)

### guide-repair

Only an entire attaining guide or replacement script can bypass exact checkpoint recovery.

**Partial** A different winning repair could affect ties while preserving cost. Verify the same guide, script and samples for every successful trace budget.

**Comparison** Check candidate replacements against full global scores and reprice complete returned scripts on original bytes.

[Record](claims/guide.toml#L335) · [Contract](../../docs/alignment.md#charging-less-per-base-for-long-gaps) · [Argument 1](../../docs/proofs/contacts.md#a-strip-around-the-known-path)

* Source — [src/affine/grid/strip/scan/repair.rs](../../src/affine/grid/strip/scan/repair.rs), [src/affine/grid/strip/scan.rs](../../src/affine/grid/strip/scan.rs), [src/affine/grid/trace.rs](../../src/affine/grid/trace.rs)
* Compare — [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs)
* Regression — [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs)
* Requires [guide-fill](#guide-fill), [grid-seam](#grid-seam), [path-ops](#path-ops)
* Used by [affine-replay](#affine-replay), [guide-decline](#guide-decline)

### guide-walls

Both monotone scans over contact extrema enclose every vertex of every optimum, including vertices inside gaps.

**Partial** There is no inference here from a valid path in a smaller table to optimality without the enclosing argument.

**Comparison** Give wall contact priority on every absolute-cost tie in a full scalar table. Compare observed walls with exact event positions.

[Record](claims/guide.toml#L233) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/contacts.md#a-strip-around-the-known-path) · [Argument 2](../../docs/proofs/contacts.md#pricing-displacement-and-matches-separately)

* Source — [src/affine/grid/strip/scan.rs](../../src/affine/grid/strip/scan.rs), [src/affine/grid/strip.rs](../../src/affine/grid/strip.rs)
* Compare — [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs)
* Regression — [src/affine/grid/strip/scan/tests.rs](../../src/affine/grid/strip/scan/tests.rs)
* Requires [guide-refund](#guide-refund)
* Used by [guide-refine](#guide-refine)


## infix

[Full records](claims/infix.toml)

### infix-end

The ordinary infix API finds one globally optimal substring at or below the cutoff, including a possible empty span.

**Partial** These calls promise one optimum only. Earliest tied end for compiled record search needs a different ordering rule.

**Comparison** Compare against a scalar row initialized with free starts and score the chosen interval independently.

[Record](claims/infix.toml#L195) · [Contract](../../docs/alignment.md#finding-the-read-in-a-longer-reference) · [Argument 1](../../docs/proofs/lossless-search.md#what-must-survive-a-filter) · [Argument 2](../../docs/proofs/algorithm-selection.md#what-a-restart-can-prove)

* Source — [src/lib.rs](../../src/lib.rs), [src/infix.rs](../../src/infix.rs), [src/endpoints.rs](../../src/endpoints.rs)
* Compare — [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Regression — [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Requires [infix-tiles](#infix-tiles), [infix-short](#infix-short), [infix-substitution](#infix-substitution), [ends-best](#ends-best)
* Used by [infix-start](#infix-start), [pairs-engine](#pairs-engine), [search-best](#search-best)

### infix-index

A complete strided scan finds each disjoint literal seed occurrence at each valid position, ordered per seed.

**Partial** An occurrence orders only starts of that seed. Consumers must handle cross-seed reordering, collision refusal and ambiguity separately.

**Comparison** Move a repeat through possible offsets and compare public prices and spans with an unseeded scalar infix solve.

[Record](claims/infix.toml#L1) · [Contract](../../docs/alignment.md#finding-the-read-in-a-longer-reference) · [Argument 1](../../docs/proofs/lossless-search.md#at-least-one-seed-survives)

* Source — [src/seed.rs](../../src/seed.rs)
* Compare — [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Regression — [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Used by [ends-exact](#ends-exact), [ends-prediction](#ends-prediction), [infix-regions](#infix-regions), [infix-short](#infix-short), [infix-tiles](#infix-tiles)

### infix-regions

A completed region collection retains every allowed placement with an intact indexed seed and gives a safe missing-seed lower bound.

**Partial** Affine consumers must derive their own disruption, drift and allowance bounds. A mask bit alone proves no match.

**Comparison** Vary indels at the proposed edges and compare with the full scalar infix solution and replay.

[Record](claims/infix.toml#L30) · [Contract](../../docs/alignment.md#finding-the-read-in-a-longer-reference) · [Argument 1](../../docs/proofs/lossless-search.md#at-least-one-seed-survives)

* Source — [src/seed.rs](../../src/seed.rs), [src/infix.rs](../../src/infix.rs)
* Compare — [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Regression — [src/tests/alignment.rs](../../src/tests/alignment.rs), [src/seed.rs](../../src/seed.rs)
* Requires [infix-index](#infix-index)
* Used by [front-seed-price](#front-seed-price), [infix-strength](#infix-strength), [local-window](#local-window)

### infix-short

The short-query filter verifies every surviving full seed at each possible start or restarts the entire search.

**Partial** Completing one candidate is insufficient unless it attains zero or all possible improvements have been covered.

**Comparison** Use scalar infix prices and replay on every sampled offset of the repeated bytes.

[Record](claims/infix.toml#L140) · [Contract](../../docs/alignment.md#finding-the-read-in-a-longer-reference) · [Argument 1](../../docs/proofs/lossless-search.md#at-least-one-seed-survives)

* Source — [src/infix.rs](../../src/infix.rs)
* Compare — [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Regression — [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Requires [infix-index](#infix-index), [infix-window](#infix-window)
* Used by [infix-end](#infix-end)

### infix-start

Fixing an optimal infix end and solving the corresponding suffix recovers an attaining start and script on the original target.

**Partial** The one-extra-unit call is valid only after the end and optimum have been established. It cannot relax the public bound.

**Comparison** Rescore the actual substring by scalar global alignment and replay the reported path at the independently determined optimum.

[Record](claims/infix.toml#L231) · [Contract](../../docs/alignment.md#reading-the-edit-path)

* Source — [src/lib.rs](../../src/lib.rs), [src/alignment.rs](../../src/alignment.rs), [src/flank.rs](../../src/flank.rs)
* Compare — [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Regression — [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Requires [infix-end](#infix-end), [unit-trace](#unit-trace)
* Used by [search-recover](#search-recover)

### infix-strength

A reduced seed probe excludes only the depths justified by the number of seeds and the regions actually verified.

**Partial** A paired retry can settle a larger limit only with its own coverage argument. Density alone provides no bound.

**Comparison** Check the final optimum against a scalar infix solve across restarts. The number of avoided regions is unobserved.

[Record](claims/infix.toml#L91) · [Contract](../../docs/alignment.md#choose-a-function) · [Argument 1](../../docs/proofs/lossless-search.md#at-least-one-seed-survives) · [Argument 2](../../docs/proofs/algorithm-selection.md#what-a-restart-can-prove)

* Source — [src/infix.rs](../../src/infix.rs), [src/dispatch.rs](../../src/dispatch.rs), [src/endpoints.rs](../../src/endpoints.rs)
* Compare — [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Regression — [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Requires [infix-regions](#infix-regions), [infix-window](#infix-window), [ends-paired](#ends-paired)
* Used by [infix-substitution](#infix-substitution)

### infix-substitution

A fixed diagonal is globally optimal if every mismatching query byte value is absent from the entire target.

**Partial** The counted-byte argument is literal. It does not apply unchanged to wildcard matching or a clipped query.

[Record](claims/infix.toml#L122) · [Contract](../../docs/alignment.md#finding-the-read-in-a-longer-reference) · [Argument 1](../../docs/proofs/algorithm-selection.md#four-pairs-with-a-known-distance)

* Source — [src/infix.rs](../../src/infix.rs)
* Regression — [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Requires [infix-strength](#infix-strength)
* Used by [infix-end](#infix-end)

### infix-tiles

Streaming a single optimum keeps at least one full winning placement even across tile boundaries and dense restarts.

**Partial** This partitions starts for one optimum. End enumeration uses different ownership and cannot tighten to one incumbent.

[Record](claims/infix.toml#L166) · [Contract](../../docs/alignment.md#finding-the-read-in-a-longer-reference) · [Argument 1](../../docs/proofs/lossless-search.md#read-overlapping-bytes-own-disjoint-ends) · [Argument 2](../../docs/proofs/lossless-search.md#what-if-candidates-become-too-frequent)

* Source — [src/infix.rs](../../src/infix.rs), [src/seed.rs](../../src/seed.rs)
* Regression — [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Requires [infix-index](#infix-index), [infix-window](#infix-window)
* Used by [infix-end](#infix-end)

### infix-window

A verified infix window considers every feasible free start and returns the least attainable edit count in that window.

**Partial** A local optimum cannot establish a global miss until the caller proves coverage of all other starts.

**Comparison** Compare global minima over all ends from scalar rows and rescore the reported substring across moved boundaries.

[Record](claims/infix.toml#L60) · [Contract](../../docs/alignment.md#finding-the-read-in-a-longer-reference) · [Argument 1](../../docs/proofs/lossless-search.md#from-a-seed-to-possible-ends)

* Source — [src/infix.rs](../../src/infix.rs), [src/dispatch.rs](../../src/dispatch.rs), [src/wavefront.rs](../../src/wavefront.rs)
* Compare — [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Regression — [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Requires [unit-reach](#unit-reach), [unit-handoff](#unit-handoff)
* Used by [ends-best](#ends-best), [infix-short](#infix-short), [infix-strength](#infix-strength), [infix-tiles](#infix-tiles)


## local

[Full records](claims/local.toml)

### local-affine-front

Configurable local wavefronts merge gap families only into the completed reach. An inconclusive probe transfers a safe floor to a fresh scan.

**Partial** A floor need not determine either start. Reduced lags and progress decisions require comparison to an unrestricted local table.

**Comparison** Use scalar similarity with separate open states and compare forced backend and public results including widening.

[Record](claims/local.toml#L368) · [Contract](../../docs/alignment.md#choosing-affine-local-scores)

* Source — [src/local/affine/front.rs](../../src/local/affine/front.rs), [src/local/affine.rs](../../src/local/affine.rs)
* Compare — [src/tests/local/affine.rs](../../src/tests/local/affine.rs), [src/tests/local/two_piece.rs](../../src/tests/local/two_piece.rs), [src/local/affine.rs](../../src/local/affine.rs)
* Requires [local-transform](#local-transform), [local-crops](#local-crops), [local-witness](#local-witness), [local-anchors](#local-anchors)
* Used by [local-bands](#local-bands), [local-hull](#local-hull)

### local-anchors

Direct recovery across one inserted block or isolated mismatches requires forced matches on both sides of each charged interval.

**Partial** No canonical placement follows from this existence argument. Wide rescaling and direct emission still need checking.

**Comparison** Use scalar two-piece optima and full script replay for displaced anchors and isolated substitutions on both axes.

[Record](claims/local.toml#L307) · [Contract](../../docs/alignment.md#choosing-affine-local-scores) · [Argument 1](../../docs/proofs/local-alignment.md#forced-matches-on-both-sides)

* Source — [src/local/affine/near.rs](../../src/local/affine/near.rs), [src/local/affine.rs](../../src/local/affine.rs)
* Compare — [src/tests/local/two_piece.rs](../../src/tests/local/two_piece.rs)
* Regression — [src/local/affine/near.rs](../../src/local/affine/near.rs), [src/tests/local/two_piece.rs](../../src/tests/local/two_piece.rs)
* Requires [local-simple](#local-simple)
* Used by [local-affine-front](#local-affine-front)

### local-bands

A speculative local strip supplies a lower score. The subsequent complete search preserves every needed improving or threshold-reaching path.

**Partial** Dynamic pruning is stronger than the initial geometric bound. Review the implementation separately at strip boundaries.

**Comparison** Check prices against unrestricted Smith–Waterman and weighted tables when a later hit must reopen the band.

[Record](claims/local.toml#L423) · [Contract](../../docs/alignment.md#aligning-two-substrings)

* Source — [src/local/simd.rs](../../src/local/simd.rs)
* Compare — [src/tests/local.rs](../../src/tests/local.rs), [src/tests/local/affine.rs](../../src/tests/local/affine.rs), [src/tests/local/two_piece.rs](../../src/tests/local/two_piece.rs)
* Regression — [src/tests/local.rs](../../src/tests/local.rs)
* Requires [local-fixed-front](#local-fixed-front), [local-affine-front](#local-affine-front)
* Used by [local-lanes](#local-lanes)

### local-ceiling

Missing distinct seed votes upper-bound each region's best qualifying similarity, even with cheap long-only insertions.

**Partial** A cheaper region in seed votes need not be cheaper in edit loss. Below the trial floor the regional conclusion need not hold.

**Comparison** Check missing-seed counts on planted copies and compute the unrestricted two-piece optimum with cheap internal disruptions.

[Record](claims/local.toml#L212) · [Contract](../../docs/alignment.md#choosing-affine-local-scores) · [Argument 1](../../docs/proofs/local-alignment.md#placements-far-apart)

* Source — [src/local/window.rs](../../src/local/window.rs), [src/seed.rs](../../src/seed.rs), [src/local/affine.rs](../../src/local/affine.rs)
* Compare — [src/local/affine.rs](../../src/local/affine.rs), [src/tests/local/two_piece.rs](../../src/tests/local/two_piece.rs)
* Requires [local-window](#local-window)
* Used by [local-crops](#local-crops)

### local-crops

A regional search returns the best qualifying local similarity or resumes on both complete inputs with the correct incumbent.

**Partial** The work allowance, row order and number of attempted failures are control flow. They do not prove a missing answer.

**Comparison** Compute the uncropped scalar maximum, then compare prices and replay across distant copies and regional misses.

[Record](claims/local.toml#L240) · [Contract](../../docs/alignment.md#choosing-affine-local-scores) · [Argument 1](../../docs/proofs/local-alignment.md#placements-far-apart) · [Argument 2](../../docs/proofs/local-alignment.md#cropping-long-overhangs)

* Source — [src/local/window.rs](../../src/local/window.rs), [src/local/affine.rs](../../src/local/affine.rs), [src/local/wavefront.rs](../../src/local/wavefront.rs), [src/seed.rs](../../src/seed.rs)
* Compare — [src/local/affine.rs](../../src/local/affine.rs), [src/tests/local/two_piece.rs](../../src/tests/local/two_piece.rs), [src/tests/local.rs](../../src/tests/local.rs)
* Requires [local-ceiling](#local-ceiling)
* Used by [local-affine-front](#local-affine-front), [local-fixed-front](#local-fixed-front), [local-wide](#local-wide)

### local-decisions

Wide local recovery follows each gap's own continuation choices even when another step wins the completed cell.

**Partial** A trace needs the same fresh history pitch, active line count and orientation used for its fill.

**Comparison** Exercise both gap planes in forced and wide calls, then reprice each complete gap using the chosen slices.

[Record](claims/local.toml#L621) · [Contract](../../docs/alignment.md#choosing-affine-local-scores)

* Source — [src/local/affine/wide.rs](../../src/local/affine/wide.rs), [src/local/trace.rs](../../src/local/trace.rs)
* Compare — [src/local/affine.rs](../../src/local/affine.rs), [src/tests/local/two_piece.rs](../../src/tests/local/two_piece.rs)
* Requires [local-wide](#local-wide), [path-ops](#path-ops)
* Used by [local-global](#local-global), [local-peak](#local-peak)

### local-fixed-front

The fixed local probe propagates the highest attainable positive similarity at each legal transformed price and diagonal, or returns a lower floor for restart.

**Partial** The independent reference checks returned optima. Every suppressed predecessor and origin is a separate internal argument.

**Comparison** Compare with full Smith–Waterman prices, independent span checks and run replay on short and clipped examples.

[Record](claims/local.toml#L338) · [Contract](../../docs/alignment.md#aligning-two-substrings)

* Source — [src/local/wavefront.rs](../../src/local/wavefront.rs), [src/local.rs](../../src/local.rs)
* Compare — [src/tests/local.rs](../../src/tests/local.rs)
* Requires [local-crops](#local-crops), [local-simple](#local-simple), [local-witness](#local-witness)
* Used by [local-bands](#local-bands)

### local-global

When the selected local spans lack a recorded script, a global traceback at their exact internal cost returns a local optimum.

**Partial** Each call may choose a different tied span or path. The transformation certifies the price on these spans only.

**Comparison** Score chosen slices with pinned scalar alignment and reprice returned edits. Multiple local optima can supply different slices.

[Record](claims/local.toml#L646) · [Contract](../../docs/alignment.md#aligning-two-substrings)

* Source — [src/local.rs](../../src/local.rs), [src/local/affine.rs](../../src/local/affine.rs), [src/alignment.rs](../../src/alignment.rs), [src/affine/mod.rs](../../src/affine/mod.rs)
* Compare — [src/tests/local.rs](../../src/tests/local.rs), [src/tests/local/affine.rs](../../src/tests/local/affine.rs), [src/tests/local/two_piece.rs](../../src/tests/local/two_piece.rs)
* Regression — [src/tests/local.rs](../../src/tests/local.rs)
* Requires [local-transform](#local-transform), [local-reverse](#local-reverse), [local-decisions](#local-decisions), [unit-trace](#unit-trace), [affine-replay](#affine-replay)
* Used by [local-peak](#local-peak), [pairs-ranges](#pairs-ranges)

### local-hull

A certified longest literal run gives the optimal local score without selecting a winning span.

**Partial** A gapped tie can have different endpoints from the literal winner. This shortcut supplies no location or edit script.

**Comparison** Compare the score and cutoff decisions on sparse literal runs with two-piece scalar similarity.

[Record](claims/local.toml#L398) · [Contract](../../docs/alignment.md#choosing-affine-local-scores) · [Argument 1](../../docs/proofs/local-alignment.md#what-can-we-clip-for-free) · [Argument 2](../../docs/proofs/local-alignment.md#bounding-all-the-matches-that-can-fit) · [Argument 3](../../docs/proofs/local-alignment.md#one-extra-match-changes-the-answer)

* Source — [src/local/affine/hull.rs](../../src/local/affine/hull.rs), [src/local/affine.rs](../../src/local/affine.rs)
* Compare — [src/local/affine.rs](../../src/local/affine.rs), [src/tests/local/affine.rs](../../src/tests/local/affine.rs)
* Regression — [src/local/affine.rs](../../src/local/affine.rs)
* Requires [local-affine-front](#local-affine-front)
* Used by [local-peak](#local-peak)

### local-lanes

Signed biased SIMD updates implement a zero floor without changing real letter equality or saturating a reachable winning score.

**Partial** Compiler target features and padding vary. One target does not exercise all vector implementations.

**Comparison** Use scalar Smith–Waterman and two-line similarity through strip edges, literal extremes and partial vectors.

[Record](claims/local.toml#L452) · [Contract](../../docs/alignment.md#choosing-affine-local-scores)

* Source — [src/local/simd.rs](../../src/local/simd.rs), [src/local/affine.rs](../../src/local/affine.rs)
* Compare — [src/local/simd.rs](../../src/local/simd.rs), [src/tests/local/affine.rs](../../src/tests/local/affine.rs), [src/local/affine.rs](../../src/local/affine.rs)
* Regression — [src/local/simd.rs](../../src/local/simd.rs)
* Requires [local-bands](#local-bands)
* Used by [local-promote](#local-promote), [local-striped](#local-striped)

### local-objective

Local alignment maximizes similarity over two substrings. Clips cost nothing and the empty alignment is always feasible.

**Partial** The objective alone supplies no finite-width or dispatch guarantee. Pairwise local results do not promise the graph tie order.

**Comparison** Use Smith–Waterman or a scalar gap-state recurrence in original similarity units. Include the empty result and opposing gaps.

[Record](claims/local.toml#L1) · [Contract](../../docs/alignment.md#aligning-two-substrings) · [Argument 1](../../docs/proofs/local-alignment.md#what-can-we-clip-for-free)

* Source — [src/local.rs](../../src/local.rs), [src/local/affine.rs](../../src/local/affine.rs), [src/wavefront.rs](../../src/wavefront.rs)
* Compare — [src/tests/local.rs](../../src/tests/local.rs), [src/tests/local/affine.rs](../../src/tests/local/affine.rs), [src/tests/local/two_piece.rs](../../src/tests/local/two_piece.rs)
* Requires [path-ops](#path-ops)
* Used by [local-scale](#local-scale), [local-trim](#local-trim), [pairs-engine](#pairs-engine)

### local-peak

Public score, location and path all attain the maximum when it meets the requested minimum. A miss means no qualifying pair of spans exists.

**Partial** Finite scalar comparisons cover selected scores and paths. They do not prove joint correctness of every optimized route.

**Comparison** Use unrestricted scalar fixed, affine and two-line maxima, then check each reported span and script independently at minimum thresholds.

[Record](claims/local.toml#L677) · [Contract](../../docs/alignment.md#aligning-two-substrings) · [Argument 1](../../docs/proofs/local-alignment.md#what-can-we-clip-for-free)

* Source — [src/local.rs](../../src/local.rs), [src/local/affine.rs](../../src/local/affine.rs)
* Compare — [src/tests/local.rs](../../src/tests/local.rs), [src/tests/local/affine.rs](../../src/tests/local/affine.rs), [src/tests/local/two_piece.rs](../../src/tests/local/two_piece.rs)
* Regression — [src/tests/local/two_piece.rs](../../src/tests/local/two_piece.rs)
* Requires [local-global](#local-global), [local-scores](#local-scores), [local-hull](#local-hull), [local-striped](#local-striped), [local-decisions](#local-decisions)

### local-piece

A long-gap line can be omitted from a local search only if no qualifying positive improvement can require it.

**Partial** The referenced global crossover calculation locates the breakpoint. The local reward test needs the separate argument above.

**Comparison** Retain both lines in both directions in the scalar control and independently score whole runs after recovery.

[Record](claims/local.toml#L99) · [Contract](../../docs/alignment.md#choosing-affine-local-scores) · [Argument 1](../../docs/proofs/advanced-affine.md#when-one-gap-formula-suffices)

* Source — [src/local/affine.rs](../../src/local/affine.rs), [src/affine/mod.rs](../../src/affine/mod.rs)
* Compare — [src/tests/local/two_piece.rs](../../src/tests/local/two_piece.rs), [src/local/affine.rs](../../src/local/affine.rs)
* Regression — [src/local/affine.rs](../../src/local/affine.rs)
* Requires [local-scale](#local-scale)
* Used by [local-transform](#local-transform)

### local-promote

Widening a live byte strip preserves the peak, current row, completed edge and each open vertical gap in the new score bias.

**Partial** The striped profile scorer has a different lane count and transition. It needs its own checks.

**Comparison** Compare promoted scores and coordinates with scalar similarity on inputs with open gaps across lane and width boundaries.

[Record](claims/local.toml#L485) · [Contract](../../docs/alignment.md#choosing-affine-local-scores)

* Source — [src/local/simd.rs](../../src/local/simd.rs)
* Compare — [src/tests/local/two_piece.rs](../../src/tests/local/two_piece.rs), [src/local/simd.rs](../../src/local/simd.rs), [src/tests/local/affine.rs](../../src/tests/local/affine.rs)
* Requires [local-lanes](#local-lanes)
* Used by [local-reverse](#local-reverse)

### local-reverse

A reverse recovery returning the known positive peak supplies compatible starts for the selected forward end.

**Partial** The public tie freedom does not remove the internal first-endpoint requirement for this particular recovery method.

**Comparison** Rescore actual slices under a pinned scalar recurrence and replay paths when reversing gaps or widening the search.

[Record](claims/local.toml#L537) · [Contract](../../docs/alignment.md#choosing-affine-local-scores)

* Source — [src/local/simd.rs](../../src/local/simd.rs), [src/wavefront.rs](../../src/wavefront.rs)
* Compare — [src/local/simd.rs](../../src/local/simd.rs), [src/tests/local/affine.rs](../../src/tests/local/affine.rs), [src/tests/local/two_piece.rs](../../src/tests/local/two_piece.rs)
* Requires [local-promote](#local-promote)
* Used by [local-global](#local-global), [local-scores](#local-scores)

### local-scale

All active prices and rewards use a common exact unit. Only an unrepresentable winning similarity is a score overflow.

**Partial** The score and transformed global cost have different overflow behavior. Large penalties require the original-price fallback.

**Comparison** Use wide scalar arithmetic on the original prices and compare failures with the representability of the winning peak.

[Record](claims/local.toml#L35) · [Contract](../../docs/alignment.md#choosing-affine-local-scores)

* Source — [src/local/affine.rs](../../src/local/affine.rs), [src/affine/mod.rs](../../src/affine/mod.rs)
* Compare — [src/tests/local/affine.rs](../../src/tests/local/affine.rs), [src/tests/local/two_piece.rs](../../src/tests/local/two_piece.rs)
* Regression — [src/tests/local/two_piece.rs](../../src/tests/local/two_piece.rs)
* Requires [local-objective](#local-objective)
* Used by [local-piece](#local-piece), [local-window](#local-window), [local-witness](#local-witness), [pairs-limit](#pairs-limit)

### local-scores

Recorded local cells reconstruct an attaining path to a zero boundary by testing a true pair or a whole gap.

**Partial** A whole-gap equality in recorded H is useful only with correct addressing and continuous reachability.

**Comparison** Compare each recovered similarity with an absolute scalar maximum and independently consume the script on the selected slices.

[Record](claims/local.toml#L563) · [Contract](../../docs/alignment.md#choosing-affine-local-scores)

* Source — [src/local/simd.rs](../../src/local/simd.rs), [src/local/trace.rs](../../src/local/trace.rs)
* Compare — [src/tests/local/two_piece.rs](../../src/tests/local/two_piece.rs), [src/tests/local/affine.rs](../../src/tests/local/affine.rs)
* Requires [local-reverse](#local-reverse), [path-ops](#path-ops)
* Used by [local-peak](#local-peak)

### local-simple

An immediate local answer from containment, equal flanks, a shifted exact span or one mismatch reaches the maximum similarity.

**Partial** An affordable single edit may still lose to a shift. Longer simple paths need additional anchors.

**Comparison** Try examples where clipping beats a proposed middle and compare with independent fixed and weighted local optima.

[Record](claims/local.toml#L278) · [Contract](../../docs/alignment.md#aligning-two-substrings) · [Argument 1](../../docs/proofs/local-alignment.md#when-simple-local-paths-are-optimal)

* Source — [src/local/wavefront.rs](../../src/local/wavefront.rs), [src/local/affine/near.rs](../../src/local/affine/near.rs), [src/local/affine.rs](../../src/local/affine.rs)
* Compare — [src/tests/local.rs](../../src/tests/local.rs), [src/tests/local/affine.rs](../../src/tests/local/affine.rs), [src/tests/local/two_piece.rs](../../src/tests/local/two_piece.rs)
* Regression — [src/tests/local.rs](../../src/tests/local.rs)
* Requires [local-transform](#local-transform), [local-trim](#local-trim)
* Used by [local-anchors](#local-anchors), [local-fixed-front](#local-fixed-front)

### local-striped

A deferred striped profile can return the unrestricted maximum for one active affine line only under its opening, alphabet and lane guards.

**Partial** The striped module and its private tests require AArch64 NEON or x86-64 AVX2 at compile time. A run on another build must report absent filters.

**Comparison** Check the striped score directly against scalar affine similarity, including cheap gaps and reuse through promotion.

[Record](claims/local.toml#L512) · [Contract](../../docs/alignment.md#choosing-affine-local-scores)

* Source — [src/local/simd/striped.rs](../../src/local/simd/striped.rs), [src/local/simd.rs](../../src/local/simd.rs)
* Compare — [src/local/simd/striped.rs](../../src/local/simd/striped.rs), [src/tests/local/affine.rs](../../src/tests/local/affine.rs)
* Regression — [src/local/simd/striped.rs](../../src/local/simd/striped.rs)
* Requires [local-lanes](#local-lanes)
* Used by [local-peak](#local-peak)

### local-transform

The transformed local search preserves the ranking of similarity and recovers the exact internal global cost of chosen spans.

**Partial** This identity alone does not show a frontier visits a maximizing pair of substrings.

**Comparison** Compare transformed results with Smith–Waterman and scalar one- and two-line recurrences in similarity units.

[Record](claims/local.toml#L127) · [Contract](../../docs/alignment.md#choosing-affine-local-scores)

* Source — [src/local/affine.rs](../../src/local/affine.rs), [src/local.rs](../../src/local.rs), [src/local/wavefront.rs](../../src/local/wavefront.rs), [src/local/affine/front.rs](../../src/local/affine/front.rs)
* Compare — [src/tests/local.rs](../../src/tests/local.rs), [src/tests/local/affine.rs](../../src/tests/local/affine.rs), [src/tests/local/two_piece.rs](../../src/tests/local/two_piece.rs)
* Regression — [src/tests/local.rs](../../src/tests/local.rs)
* Requires [local-piece](#local-piece)
* Used by [local-affine-front](#local-affine-front), [local-global](#local-global), [local-simple](#local-simple), [local-wide](#local-wide)

### local-trim

Trimming cannot remove any positive optimum. A literal containment can settle the ceiling with the correct original byte origins.

**Partial** Trimming is separate from selecting among multiple tied positive placements.

**Comparison** Score the complete unclipped inputs by scalar local alignment and independently reprice each actual reported span.

[Record](claims/local.toml#L69) · [Contract](../../docs/alignment.md#aligning-two-substrings) · [Argument 1](../../docs/proofs/local-alignment.md#what-can-we-clip-for-free)

* Source — [src/local.rs](../../src/local.rs), [src/local/affine.rs](../../src/local/affine.rs), [src/local/wavefront.rs](../../src/local/wavefront.rs)
* Compare — [src/tests/local.rs](../../src/tests/local.rs), [src/tests/local/affine.rs](../../src/tests/local/affine.rs), [src/tests/local/two_piece.rs](../../src/tests/local/two_piece.rs)
* Regression — [src/tests/local.rs](../../src/tests/local.rs)
* Requires [local-objective](#local-objective)
* Used by [local-simple](#local-simple), [local-window](#local-window), [local-witness](#local-witness)

### local-wide

An active transform or internal bound that cannot be represented falls back to original normalized similarity in u128.

**Partial** The retention cap is per buffer. Large path requests can still need one decision per cell. Score and location omit that matrix.

**Comparison** Determine the maximum in signed wide arithmetic on large penalties, then compare representability and selected spans.

[Record](claims/local.toml#L592) · [Contract](../../docs/alignment.md#choosing-affine-local-scores)

* Source — [src/local/affine.rs](../../src/local/affine.rs), [src/local/affine/wide.rs](../../src/local/affine/wide.rs)
* Compare — [src/local/affine.rs](../../src/local/affine.rs), [src/tests/local/two_piece.rs](../../src/tests/local/two_piece.rs), [src/tests/local/affine.rs](../../src/tests/local/affine.rs)
* Regression — [src/local/affine.rs](../../src/local/affine.rs)
* Requires [local-transform](#local-transform), [local-crops](#local-crops)
* Used by [local-decisions](#local-decisions)

### local-window

A qualifying local placement must keep at least one indexed literal seed and fit the drift interval of its occurrence.

**Partial** If the exact scan stops for a whole perfect match, it need return only one optimum. Filtering all ties would need a different rule.

**Comparison** Use full local tables over every position including distant copies. Replay on the selected slices in both directions.

[Record](claims/local.toml#L182) · [Contract](../../docs/alignment.md#choosing-affine-local-scores) · [Argument 1](../../docs/proofs/local-alignment.md#cropping-long-overhangs)

* Source — [src/local/window.rs](../../src/local/window.rs), [src/seed.rs](../../src/seed.rs), [src/local.rs](../../src/local.rs)
* Compare — [src/tests/local/two_piece.rs](../../src/tests/local/two_piece.rs), [src/tests/local.rs](../../src/tests/local.rs)
* Regression — [src/local/window.rs](../../src/local/window.rs)
* Requires [local-trim](#local-trim), [local-scale](#local-scale), [infix-regions](#infix-regions)
* Used by [local-ceiling](#local-ceiling)

### local-witness

Early progress can raise the required minimum only to a similarity already attained or lower-bounded by a concrete walk.

**Partial** Forecast and progress thresholds only choose work. They must not decide which real placements survive a switch.

**Comparison** Compare with the unrestricted scalar peak on examples with early matches and a better later alignment.

[Record](claims/local.toml#L156) · [Contract](../../docs/alignment.md#aligning-two-substrings)

* Source — [src/local.rs](../../src/local.rs), [src/local/wavefront.rs](../../src/local/wavefront.rs), [src/local/affine.rs](../../src/local/affine.rs), [src/local/affine/front.rs](../../src/local/affine/front.rs)
* Compare — [src/tests/local.rs](../../src/tests/local.rs), [src/tests/local/affine.rs](../../src/tests/local/affine.rs)
* Requires [local-trim](#local-trim), [local-scale](#local-scale)
* Used by [local-affine-front](#local-affine-front), [local-fixed-front](#local-fixed-front)


## pairs

[Full records](claims/pairs.toml)

### pairs-engine

Each scoring choice reaches the matching single-pair objective and validates shared options before pulling input.

**Partial** A future variant could enter a different engine on one operation.

**Comparison** Dispatch the test oracle by scoring model and compare prices and replay with each configured worker.

[Record](claims/pairs.toml#L1) · [Contract](../../docs/alignment.md#processing-pairs-in-rust)

* Source — [src/batch.rs](../../src/batch.rs), [src/batch/engine.rs](../../src/batch/engine.rs)
* Compare — [src/tests/batch.rs](../../src/tests/batch.rs)
* Regression — [src/tests/batch.rs](../../src/tests/batch.rs)
* Requires [unit-distance](#unit-distance), [flank-score](#flank-score), [infix-end](#infix-end), [affine-prices](#affine-prices), [affine-edges](#affine-edges), [local-objective](#local-objective)
* Used by [pairs-limit](#pairs-limit)

### pairs-limit

Omitted and inclusive maximum bounds survive conversion without folding overflow into a miss.

**Partial** Extreme prices in mixed free-end slots need more cross-product coverage.

[Record](claims/pairs.toml#L18) · [Contract](../../docs/alignment.md#processing-pairs-in-rust)

* Source — [src/batch/engine.rs](../../src/batch/engine.rs), [src/batch.rs](../../src/batch.rs)
* Regression — [src/tests/batch.rs](../../src/tests/batch.rs)
* Requires [pairs-engine](#pairs-engine), [affine-optimal](#affine-optimal), [local-scale](#local-scale)
* Used by [cli-pair](#cli-pair), [pairs-ranges](#pairs-ranges), [python-weighted](#python-weighted)

### pairs-order

Serial and indexed parallel batches preserve input positions across hits, errors and misses.

**Partial** The scheduler and all possible reuse sequences are outside the finite comparison.

**Comparison** Compare the ordered results against per-pair model oracles at different partitions and check fixed local work with Smith–Waterman.

[Record](claims/pairs.toml#L68) · [Contract](../../docs/alignment.md#processing-pairs-in-rust)

* Source — [src/batch.rs](../../src/batch.rs)
* Compare — [src/tests/batch.rs](../../src/tests/batch.rs)
* Regression — [src/tests/batch.rs](../../src/tests/batch.rs)
* Requires [pairs-ranges](#pairs-ranges)
* Used by [pairs-pull](#pairs-pull), [python-exceptions](#python-exceptions), [sdk-batch](#sdk-batch)

### pairs-pull

A paused or dropped pair stream never starts a further chunk.

**Partial** The byte goal cannot bound process memory.

[Record](claims/pairs.toml#L91) · [Contract](../../docs/alignment.md#processing-pairs-in-rust)

* Source — [src/batch.rs](../../src/batch.rs)
* Regression — [src/tests/batch.rs](../../src/tests/batch.rs)
* Requires [pairs-order](#pairs-order)
* Used by [cli-prefix](#cli-prefix), [python-pull](#python-pull)

### pairs-ranges

All three operations expose the same optimum or miss. Locations and paths use original half-open ranges.

**Partial** Slot replay covers feasibility. It cannot prove absence of another tied optimum.

**Comparison** Check requested boundaries, score selected substrings and replay returned paths against independent model-specific optima.

[Record](claims/pairs.toml#L37) · [Contract](../../docs/alignment.md#processing-pairs-in-rust)

* Source — [src/batch/engine.rs](../../src/batch/engine.rs), [src/batch.rs](../../src/batch.rs)
* Compare — [src/tests/batch.rs](../../src/tests/batch.rs)
* Regression — [src/tests/batch.rs](../../src/tests/batch.rs)
* Requires [pairs-limit](#pairs-limit), [unit-trace](#unit-trace), [affine-replay](#affine-replay), [local-global](#local-global), [path-ops](#path-ops)
* Used by [pairs-order](#pairs-order), [python-unit](#python-unit), [python-weighted](#python-weighted), [sdk-pair](#sdk-pair)


## panel

[Full records](claims/panel.toml)

### panel-admit

An accepted short batch preserves the input indices, inclusive bound and equality profiles of every lane.

**Partial** Allocation failures in ordinary vector construction and the external mask implementation are outside these fixtures.

**Comparison** Compare every input lane with its own scalar row, including duplicate patterns and literal bucket collisions.

[Record](claims/panel.toml#L1) · [Contract](../../docs/alignment.md#finding-overlapping-hits) · [Argument 1](../../docs/proofs/lossless-search.md#what-if-candidates-become-too-frequent)

* Source — [src/endpoints/batch.rs](../../src/endpoints/batch.rs)
* Compare — [src/tests/endpoints.rs](../../src/tests/endpoints.rs)
* Regression — [src/tests/endpoints.rs](../../src/tests/endpoints.rs)
* Requires [ends-dense](#ends-dense)
* Used by [panel-ambiguity](#panel-ambiguity), [panel-budget](#panel-budget), [panel-neighborhood](#panel-neighborhood), [panel-seeds](#panel-seeds), [panel-triads](#panel-triads)

### panel-ambiguity

Expanded anchors preserve every qualifying ambiguous lane on a canonical target window.

**Partial** The literal proof excludes ambiguity. Streaming comparisons can share equality operations and canonical-window selection.

[Record](claims/panel.toml#L113) · [Contract](../../docs/search.md#searching-multiple-records-and-allowing-overhangs)

* Source — [src/endpoints/batch/anchors.rs](../../src/endpoints/batch/anchors.rs), [src/endpoints/batch.rs](../../src/endpoints/batch.rs), [src/endpoints/batch/neighborhood.rs](../../src/endpoints/batch/neighborhood.rs), [src/search/dna.rs](../../src/search/dna.rs)
* Regression — [src/search/tests.rs](../../src/search/tests.rs)
* Requires [panel-admit](#panel-admit), [panel-neighborhood](#panel-neighborhood)
* Used by [panel-order](#panel-order)

### panel-budget

Prediction overflow discards the entire uncommitted tile and dense scoring owns exactly its ends.

**Partial** Budgets and narrowing casts depend on the current limits. No callback can observe a partial collection.

**Comparison** Count and order all scalar hits per lane around budget exhaustion and after a dense prefix.

[Record](claims/panel.toml#L143) · [Contract](../../docs/alignment.md#finding-overlapping-hits) · [Argument 1](../../docs/proofs/lossless-search.md#what-if-candidates-become-too-frequent) · [Argument 2](../../docs/proofs/lossless-search.md#read-overlapping-bytes-own-disjoint-ends)

* Source — [src/endpoints/batch.rs](../../src/endpoints/batch.rs)
* Compare — [src/tests/endpoints.rs](../../src/tests/endpoints.rs)
* Regression — [src/tests/endpoints.rs](../../src/tests/endpoints.rs)
* Requires [panel-admit](#panel-admit), [ends-prediction](#ends-prediction)
* Used by [panel-order](#panel-order)

### panel-neighborhood

A one-edit block spelling reaches its lane even when the final lookup is shorter than the rolling word.

**Partial** Tests compare full per-query streams. The chain and rank representation has no exhaustive machine-width check.

[Record](claims/panel.toml#L87) · [Contract](../../docs/alignment.md#finding-overlapping-hits) · [Argument 1](../../docs/proofs/lossless-search.md#stronger-filters-need-their-own-witnesses)

* Source — [src/endpoints/batch/neighborhood.rs](../../src/endpoints/batch/neighborhood.rs), [src/endpoints/batch.rs](../../src/endpoints/batch.rs)
* Regression — [src/tests/endpoints.rs](../../src/tests/endpoints.rs)
* Requires [panel-admit](#panel-admit), [ends-prediction](#ends-prediction)
* Used by [panel-ambiguity](#panel-ambiguity), [panel-order](#panel-order)

### panel-order

Confirmed exact hits and merged approximate intervals produce strictly increasing ends per lane and stop globally on Break.

**Partial** The per-lane contract leaves interleaving unspecified. Saturation at end zero depends on dispatching to dense profiles.

**Comparison** Group callbacks by original pattern index before comparing each vector with scalar endpoints. Cross-lane order is unrestricted.

[Record](claims/panel.toml#L177) · [Contract](../../docs/alignment.md#finding-overlapping-hits) · [Argument 1](../../docs/proofs/lossless-search.md#read-overlapping-bytes-own-disjoint-ends) · [Argument 2](../../docs/proofs/lossless-search.md#what-if-candidates-become-too-frequent)

* Source — [src/endpoints/batch.rs](../../src/endpoints/batch.rs)
* Compare — [src/tests/endpoints.rs](../../src/tests/endpoints.rs)
* Regression — [src/tests/endpoints.rs](../../src/tests/endpoints.rs)
* Requires [panel-seeds](#panel-seeds), [panel-neighborhood](#panel-neighborhood), [panel-triads](#panel-triads), [panel-ambiguity](#panel-ambiguity), [panel-budget](#panel-budget)
* Used by [cli-spill](#cli-spill), [python-panel](#python-panel), [sdk-search](#sdk-search), [search-routes](#search-routes)

### panel-seeds

A literal batch probe covers every qualifying alignment with an intact paired seed or its unpaired last seed.

**Partial** A different packing, peer bound or shift convention needs a new completeness check.

**Comparison** Use the unfiltered scalar row per query, including edits leaving a single usable seed and duplicate lanes.

[Record](claims/panel.toml#L29) · [Contract](../../docs/alignment.md#finding-overlapping-hits) · [Argument 1](../../docs/proofs/lossless-search.md#at-least-one-seed-survives) · [Argument 2](../../docs/proofs/lossless-search.md#stronger-filters-need-their-own-witnesses)

* Source — [src/endpoints/batch.rs](../../src/endpoints/batch.rs), [src/endpoints/packed.rs](../../src/endpoints/packed.rs)
* Compare — [src/tests/endpoints.rs](../../src/tests/endpoints.rs)
* Regression — [src/search/tests.rs](../../src/search/tests.rs)
* Requires [panel-admit](#panel-admit), [ends-paired](#ends-paired)
* Used by [panel-order](#panel-order)

### panel-triads

The twelve-byte filter retains a prediction from a cheap block or from the complementary edges of two expensive overlapping blocks.

**Partial** The large panel test compares individual scans, sharing endpoint verification. It does not enumerate the full midpoint mask table.

[Record](claims/panel.toml#L62) · [Contract](../../docs/alignment.md#finding-overlapping-hits) · [Argument 1](../../docs/proofs/lossless-search.md#stronger-filters-need-their-own-witnesses)

* Source — [src/endpoints/batch/triads.rs](../../src/endpoints/batch/triads.rs)
* Regression — [src/tests/endpoints.rs](../../src/tests/endpoints.rs)
* Requires [panel-admit](#panel-admit), [ends-prediction](#ends-prediction)
* Used by [panel-order](#panel-order)


## partition

[Full records](claims/partition.toml)

### partition-certify

Only a complete affordable sum of exact piece costs can certify a partitioned global distance or a miss at a smaller cutoff.

**Partial** Optimality is conditional on the bounded piece and flank solvers and absence tests. The interior oracle covers only small windows.

**Comparison** Compare piece decisions with scalar infix prices and the assembled result with a marker-byte lower bound and replay.

[Record](claims/partition.toml#L95) · [Contract](../../docs/alignment.md#comparing-a-read-with-a-reference) · [Argument 1](../../docs/proofs/certified-partitions.md#when-the-piece-costs-add-up) · [Argument 2](../../docs/proofs/certified-partitions.md#two-optimal-ways-to-cut-the-same-pair) · [Argument 3](../../docs/proofs/certified-partitions.md#where-to-look-for-a-cheaper-placement)

* Source — [src/partition.rs](../../src/partition.rs), [src/global.rs](../../src/global.rs)
* Compare — [src/partition.rs](../../src/partition.rs), [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Regression — [src/partition/support_tests.rs](../../src/partition/support_tests.rs), [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Requires [partition-reopen](#partition-reopen), [unit-backend](#unit-backend)
* Used by [partition-replay](#partition-replay), [partition-schedule](#partition-schedule)

### partition-index

The witness index either retains every plausible four-seed start in the scanned strip or declines the trial.

**Partial** No absence conclusion survives an interrupted scan. The global cone is justified only for competing paths within B.

**Comparison** Construct a colliding literal key and check retained support against scalar placements on both edges of the strip.

[Record](claims/partition.toml#L1) · [Contract](../../docs/alignment.md#comparing-a-read-with-a-reference) · [Argument 1](../../docs/proofs/certified-partitions.md#where-to-look-for-a-cheaper-placement)

* Source — [src/witness.rs](../../src/witness.rs), [src/partition.rs](../../src/partition.rs)
* Compare — [src/partition/support_tests.rs](../../src/partition/support_tests.rs)
* Regression — [src/partition/support_tests.rs](../../src/partition/support_tests.rs)
* Requires [unit-handoff](#unit-handoff)
* Used by [partition-witness](#partition-witness)

### partition-reopen

Reopening cuts removes exactly the replaced costs and cut records before recertifying the new piece.

**Partial** The piece argument must be applied again after reopening. It does not validate the circular array or cut truncation arithmetic.

[Record](claims/partition.toml#L76) · [Contract](../../docs/alignment.md#comparing-a-read-with-a-reference) · [Argument 1](../../docs/proofs/certified-partitions.md#when-the-piece-costs-add-up)

* Source — [src/partition.rs](../../src/partition.rs)
* Regression — [src/partition/support_tests.rs](../../src/partition/support_tests.rs)
* Requires [partition-window](#partition-window)
* Used by [partition-certify](#partition-certify)

### partition-replay

Partition recovery returns a single optimal full path by replaying accepted pieces at their exact costs.

**Partial** A certificate supplies prices and endpoints. Replay correctness still depends on exact smaller path calls and run concatenation.

**Comparison** Use the count of otherwise absent markers as the attainable price and replay across piece and strip boundaries.

[Record](claims/partition.toml#L156) · [Contract](../../docs/alignment.md#reading-the-edit-path) · [Argument 1](../../docs/proofs/certified-partitions.md#when-the-piece-costs-add-up)

* Source — [src/partition.rs](../../src/partition.rs), [src/alignment.rs](../../src/alignment.rs)
* Compare — [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Regression — [src/partition/support_tests.rs](../../src/partition/support_tests.rs)
* Requires [partition-certify](#partition-certify)
* Used by [unit-trace](#unit-trace)

### partition-schedule

Sampling progress and classifying a binary prefix may delegate a score but cannot reject a competitor.

**Partial** Cost forecasts are outside the correctness evidence. A completed bounded answer must use the original limit.

[Record](claims/partition.toml#L129) · [Contract](../../docs/alignment.md#comparing-a-read-with-a-reference) · [Argument 1](../../docs/proofs/certified-partitions.md#when-to-build-a-witness-index) · [Argument 2](../../docs/proofs/algorithm-selection.md#what-a-restart-can-prove)

* Source — [src/partition.rs](../../src/partition.rs), [src/global.rs](../../src/global.rs)
* Regression — [src/partition/support_tests.rs](../../src/partition/support_tests.rs)
* Requires [partition-certify](#partition-certify)
* Used by [unit-distance](#unit-distance)

### partition-window

The verification window contains both endpoints of every cheaper interior placement reachable inside the global budget.

**Partial** A retained point in a hull need not be an observation. The verifier still solves the whole retained interval exactly.

**Comparison** Enumerate admissible placements with scalar rows for each possible start, including scripts with indels and misleading extrema.

[Record](claims/partition.toml#L50) · [Contract](../../docs/alignment.md#comparing-a-read-with-a-reference) · [Argument 1](../../docs/proofs/certified-partitions.md#from-witnesses-to-a-window)

* Source — [src/partition.rs](../../src/partition.rs), [src/witness.rs](../../src/witness.rs)
* Compare — [src/partition/support_tests.rs](../../src/partition/support_tests.rs)
* Regression — [src/partition.rs](../../src/partition.rs)
* Requires [partition-witness](#partition-witness)
* Used by [partition-reopen](#partition-reopen)

### partition-witness

Every interior placement costing at most k leaves at least s−k−3 distinct starting rows of four-seed witnesses.

**Partial** Witness groups may overlap. The count is on starting rows, independent of the number of occurrences within one row.

**Comparison** Use scalar infix scores to check the cheaper-placement predicate on generated inputs. This tests the consequence of the counting bound.

[Record](claims/partition.toml#L29) · [Contract](../../docs/alignment.md#comparing-a-read-with-a-reference) · [Argument 1](../../docs/proofs/certified-partitions.md#how-many-witnesses-must-survive)

* Source — [src/witness.rs](../../src/witness.rs), [src/partition.rs](../../src/partition.rs)
* Compare — [src/partition.rs](../../src/partition.rs)
* Regression — [src/partition/support_tests.rs](../../src/partition/support_tests.rs), [src/partition.rs](../../src/partition.rs)
* Requires [partition-index](#partition-index)
* Used by [partition-window](#partition-window)


## path

[Full records](claims/path.toml)

### path-cigar

Formatting coalesces adjacent runs by the requested output code and preserves total consumed lengths.

**Partial** Formatting alone does not validate symbols, score, spans or external CIGAR dialects.

[Record](claims/path.toml#L58) · [Contract](../../docs/alignment.md#reading-the-edit-path)

* Source — [src/path.rs](../../src/path.rs)
* Regression — [src/tests/alignment.rs](../../src/tests/alignment.rs), [src/tests/local/two_piece.rs](../../src/tests/local/two_piece.rs)
* Requires [path-ops](#path-ops)
* Used by [cli-hits](#cli-hits), [cli-pair-fields](#cli-pair-fields), [sdk-views](#sdk-views)

### path-ops

Steps consume one byte on each side for a substitution or match, only the query for an insertion and only the target for a deletion.

**Partial** Run iteration trusts lengths. It cannot detect a caller supplying an origin for a different orientation.

**Comparison** Expand runs by hand to paired and one-sided columns in both directions and compare consumption and mapping.

[Record](claims/path.toml#L1) · [Contract](../../docs/alignment.md#reading-the-edit-path)

* Source — [src/path.rs](../../src/path.rs), [src/steps.rs](../../src/steps.rs)
* Compare — [src/tests/mapping.rs](../../src/tests/mapping.rs), [src/tests/batch.rs](../../src/tests/batch.rs)
* Used by [affine-literal](#affine-literal), [affine-replay](#affine-replay), [front-leaf](#front-leaf), [guide-repair](#guide-repair), [local-decisions](#local-decisions), [local-objective](#local-objective), [local-scores](#local-scores), [pairs-ranges](#pairs-ranges), [path-cigar](#path-cigar), [path-project](#path-project), [path-stats](#path-stats), [search-clip-trace](#search-clip-trace), [unit-trace](#unit-trace)

### path-project

Mapping a byte returns the destination byte or gap at its column. Projecting a nonempty interval includes only columns between the two endpoint bytes inclusive.

**Partial** Examples expand columns independently. No validation of caller-constructed inconsistent starts and lengths.

**Comparison** Build independent column lists and count destination bytes between the selected source boundaries in either direction.

[Record](claims/path.toml#L31) · [Contract](../../docs/alignment.md#mapping-bytes-and-ranges)

* Source — [src/steps.rs](../../src/steps.rs)
* Compare — [src/tests/mapping.rs](../../src/tests/mapping.rs)
* Regression — [src/tests/mapping.rs](../../src/tests/mapping.rs)
* Requires [path-ops](#path-ops)

### path-stats

Path statistics count edits, gap starts and consumed bytes independently of any weighted score.

**Partial** Caller-built invalid runs are outside the arithmetic contract. Different optimal paths can have different statistics.

**Comparison** Recount events and spans from returned columns in the batch oracle and compare reported statistics.

[Record](claims/path.toml#L82) · [Contract](../../docs/cli.md#path-statistics)

* Source — [src/stats.rs](../../src/stats.rs), [src/steps.rs](../../src/steps.rs)
* Compare — [src/tests/batch.rs](../../src/tests/batch.rs)
* Regression — [src/tests/batch.rs](../../src/tests/batch.rs)
* Requires [path-ops](#path-ops)
* Used by [cli-pair-fields](#cli-pair-fields), [python-stats](#python-stats)


## period

[Full records](claims/period.toml)

### period-bound

Folding the longer global input onto a verified period gives a lower bound over all vertical slope classes.

**Partial** The relaxation can use more bytes than supplied and cannot by itself fix a path or a cutoff result.

**Comparison** Check every accepted folded score against absolute global DP and the tiniest examples against all whole gap lengths.

[Record](claims/period.toml#L1) · [Contract](../../docs/alignment.md#charging-less-per-base-for-long-gaps) · [Argument 1](../../docs/proofs/period.md#partition-by-vertical-price) · [Argument 2](../../docs/proofs/period.md#compute-a-column-in-linear-time-in-the-period)

* Source — [src/affine/grid/period.rs](../../src/affine/grid/period.rs)
* Compare — [src/affine/grid/period/tests.rs](../../src/affine/grid/period/tests.rs)
* Regression — [src/affine/grid/period/tests.rs](../../src/affine/grid/period/tests.rs)
* Requires [grid-model](#grid-model)
* Used by [period-labels](#period-labels)

### period-labels

Signed packed labels preserve the order of adjusted prices and spans, with no alias to a finite path from an unreachable state.

**Partial** Random small cases do not cover the largest admissible packed value.

**Comparison** Compare accepted folded answers and replay with absolute scalar scores on randomized periods. Internal losing labels remain unobserved.

[Record](claims/period.toml#L32) · [Contract](../../docs/alignment.md#charging-less-per-base-for-long-gaps) · [Argument 1](../../docs/proofs/period.md#packed-arithmetic)

* Source — [src/affine/grid/period.rs](../../src/affine/grid/period.rs)
* Compare — [src/affine/grid/period/tests.rs](../../src/affine/grid/period/tests.rs)
* Regression — [src/affine/grid/period/tests.rs](../../src/affine/grid/period/tests.rs)
* Requires [period-bound](#period-bound)
* Used by [period-lift](#period-lift)

### period-lift

An attaining marked residue path becomes an exact global result only if it fits the supplied longer input.

**Partial** If a skipped tied class could lift, declining still requires the other exact search. No implication for free ends.

**Comparison** Check the resulting absolute score and reprice scripts in both orientations. Include an example where the cheaper residue walk cannot fit.

[Record](claims/period.toml#L58) · [Contract](../../docs/alignment.md#charging-less-per-base-for-long-gaps) · [Argument 1](../../docs/proofs/period.md#lift-or-decline)

* Source — [src/affine/grid/period.rs](../../src/affine/grid/period.rs), [src/affine/compute/adaptive.rs](../../src/affine/compute/adaptive.rs), [src/affine/grid/trace.rs](../../src/affine/grid/trace.rs)
* Compare — [src/affine/grid/period/tests.rs](../../src/affine/grid/period/tests.rs)
* Regression — [src/affine/grid/period/tests.rs](../../src/affine/grid/period/tests.rs)
* Requires [period-labels](#period-labels)
* Used by [affine-optimal](#affine-optimal), [affine-replay](#affine-replay), [affine-rolling](#affine-rolling)


## poa

[Full records](claims/poa.toml)

### poa-diverse

Diverse construction chooses one deterministic seed and one deterministic order of the remaining observations, independent of the penalties for graph alignment.

**Partial** A deterministic insertion order can still introduce misleading alternatives. The graph can exclude the desired answer.

**Comparison** Rank observations with a stable sort and a separate scalar edit grid. Construct one read at a time and compare topology, IDs, columns and counts. Both builds use the progressive aligner.

[Record](claims/poa.toml#L291) · [Contract](../../docs/graph.md#choose-a-batch-order) · [Argument 1](../../docs/proofs/consensus.md#which-read-owns-a-path-after-reordering)

* Source — [src/poa/consensus/robust/template.rs](../../src/poa/consensus/robust/template.rs), [src/poa/consensus/robust.rs](../../src/poa/consensus/robust.rs), [src/poa/mod.rs](../../src/poa/mod.rs)
* Compare — [tests/consensus.rs](../../tests/consensus.rs)
* Regression — [tests/consensus.rs](../../tests/consensus.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Requires [robust-collection](#robust-collection), [unit-distance](#unit-distance), [poa-seed](#poa-seed)
* Used by [poa-restore](#poa-restore)

### poa-embedding

The stored path spells the new read literally, reuses one node per column and byte, and preserves earlier node and column IDs.

**Partial** Verify very long groups of insertions at a shared old rank and exceptional ID limits separately.

**Comparison** Reconstruct spellings and supported edges from traversed IDs, including a column with all possible byte alternatives. With two paired columns derive IDs and complete paths from first occurrences in the input.

[Record](claims/poa.toml#L123) · [Contract](../../docs/graph.md#grow-the-graph) · [Argument 1](../../docs/proofs/consensus.md#what-survives-a-failed-addition) · [Argument 2](../../docs/proofs/consensus.md#what-can-two-columns-tell-us)

* Source — [src/poa/update.rs](../../src/poa/update.rs), [src/poa/mod.rs](../../src/poa/mod.rs)
* Compare — [src/poa/tests/construction.rs](../../src/poa/tests/construction.rs), [src/poa/tests/stress.rs](../../src/poa/tests/stress.rs), [tests/consensus_paths.rs](../../tests/consensus_paths.rs)
* Regression — [src/poa/tests/mod.rs](../../src/poa/tests/mod.rs), [src/poa/update/tests.rs](../../src/poa/update/tests.rs)
* Requires [poa-previous](#poa-previous)
* Used by [cli-reads](#cli-reads), [poa-rows](#poa-rows), [poa-votes](#poa-votes)

### poa-escape

Accept a restricted optimum only strictly below every escape floor, preserving every canonical tie. Otherwise restart unrestricted.

**Partial** Check the first differing stable ID, even when a fallback and trial spell identical strings.

**Comparison** Compare a guided solve with unrestricted alignment across joins and compare long updates with alignment on the old snapshot.

[Record](claims/poa.toml#L56) · [Contract](../../docs/graph.md#grow-the-graph)

* Source — [src/graph/restrict.rs](../../src/graph/restrict.rs), [src/graph/trace.rs](../../src/graph/trace.rs)
* Compare — [src/graph/restrict/tests.rs](../../src/graph/restrict/tests.rs), [src/poa/tests/construction.rs](../../src/poa/tests/construction.rs)
* Regression — [src/graph/restrict/tests.rs](../../src/graph/restrict/tests.rs)
* Requires [poa-restriction](#poa-restriction), [graph-canonical](#graph-canonical)
* Used by [poa-previous](#poa-previous)

### poa-previous

One addition records only the selected complete global alignment to the preceding graph and returns that alignment.

**Partial** A per-read result does not identify the globally best graph for the whole stream.

**Comparison** Track every prefix of a stream against an independent state and compare automatic, wide and strip histories. Check retries against a global solve on a saved target with the same aligner implementation.

[Record](claims/poa.toml#L85) · [Contract](../../docs/graph.md#grow-the-graph) · [Argument 1](../../docs/proofs/consensus.md#what-survives-a-failed-addition)

* Source — [src/poa/mod.rs](../../src/poa/mod.rs), [src/graph/restrict.rs](../../src/graph/restrict.rs)
* Compare — [src/poa/tests/stress.rs](../../src/poa/tests/stress.rs), [src/poa/tests/construction.rs](../../src/poa/tests/construction.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Regression — [tests/poa.rs](../../tests/poa.rs), [src/graph/tests/adaptive.rs](../../src/graph/tests/adaptive.rs), [src/poa/tests/stress.rs](../../src/poa/tests/stress.rs)
* Requires [poa-seed](#poa-seed), [poa-escape](#poa-escape)
* Used by [poa-embedding](#poa-embedding)

### poa-restore

Diverse construction restores paths and MSA rows to caller order while retaining every vote and allowing the next addition to append normally.

**Partial** A selector that visits the restored paths can remain sensitive to input order. Graph-local IDs need not match an input-order build.

**Comparison** Compare each path and MSA row to its original position using a separate order calculation and shared incremental addition. Then add another observation to both graphs.

[Record](claims/poa.toml#L316) · [Contract](../../docs/graph.md#choose-a-batch-order) · [Argument 1](../../docs/proofs/consensus.md#which-read-owns-a-path-after-reordering)

* Source — [src/poa/consensus/robust/template.rs](../../src/poa/consensus/robust/template.rs), [src/poa/mod.rs](../../src/poa/mod.rs)
* Compare — [tests/consensus.rs](../../tests/consensus.rs)
* Regression — [tests/consensus.rs](../../tests/consensus.rs)
* Requires [poa-diverse](#poa-diverse), [poa-rows](#poa-rows), [poa-transaction](#poa-transaction)
* Used by [cli-estimate](#cli-estimate), [cli-reads](#cli-reads), [python-addition](#python-addition)

### poa-restriction

A column-guided trial preserves every competing prefix inside its closed band and lower-bounds the cost of every omitted global walk.

**Partial** Small graph enumeration cannot validate arbitrary column reindexing or every skipped successor. No claim for free ends or two lines.

**Comparison** Enumerate raw path suffixes, restricted scripts and their first departures. Compare the in-band fields and escape floor.

[Record](claims/poa.toml#L27) · [Contract](../../docs/graph.md#grow-the-graph)

* Source — [src/graph/restrict.rs](../../src/graph/restrict.rs), [src/graph/dag.rs](../../src/graph/dag.rs), [src/poa/update.rs](../../src/poa/update.rs)
* Compare — [src/graph/restrict/tests.rs](../../src/graph/restrict/tests.rs)
* Regression — [src/graph/restrict/tests.rs](../../src/graph/restrict/tests.rs)
* Requires [graph-wide](#graph-wide)
* Used by [poa-escape](#poa-escape)

### poa-rows

Each MSA row has one optional literal byte per current column. Removing absent entries recovers its original read.

**Partial** An aligned text export can conflate a gap and a literal dash. Verify the optional-byte representation before formatting.

**Comparison** Compare observed layouts and rows with a separate progressive table and check the literal input bytes.

[Record](claims/poa.toml#L236) · [Contract](../../docs/graph.md#grow-the-graph) · [Argument 1](../../docs/proofs/consensus.md#what-survives-a-failed-addition)

* Source — [src/poa/mod.rs](../../src/poa/mod.rs), [src/poa/update.rs](../../src/poa/update.rs)
* Compare — [src/poa/tests/stress.rs](../../src/poa/tests/stress.rs)
* Regression — [tests/poa.rs](../../tests/poa.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Requires [poa-embedding](#poa-embedding)
* Used by [cli-reads](#cli-reads), [poa-restore](#poa-restore), [python-addition](#python-addition)

### poa-seed

Progressive construction uses the first read exactly once, then adds each remaining read in input order through the first error.

**Partial** The first path and all later column choices depend on read order. There is no joint multiple-alignment optimum guarantee.

**Comparison** Compare incremental and batch views and reconstruct expected graph state from short ordered streams.

[Record](claims/poa.toml#L1) · [Contract](../../docs/graph.md#grow-the-graph)

* Source — [src/poa/mod.rs](../../src/poa/mod.rs), [src/poa/update.rs](../../src/poa/update.rs)
* Compare — [tests/poa.rs](../../tests/poa.rs), [src/poa/tests/construction.rs](../../src/poa/tests/construction.rs)
* Regression — [tests/poa.rs](../../tests/poa.rs)
* Requires [graph-dag](#graph-dag)
* Used by [poa-diverse](#poa-diverse), [poa-previous](#poa-previous), [robust-collection](#robust-collection)

### poa-snapshot

Read-only calls cast no votes. A copied target retains its labels and edges after later additions or owner destruction.

**Partial** A frozen graph cannot recreate votes, read order or progressive column IDs.

**Comparison** Build a separate DAG and compare it with saved and evolving targets through later additions. The alignment engine is shared. Check labels, edges and a full alignment on a prior target after retries and owner destruction.

[Record](claims/poa.toml#L265) · [Contract](../../docs/graph.md#grow-the-graph) · [Argument 1](../../docs/proofs/consensus.md#what-survives-a-failed-addition)

* Source — [src/poa/mod.rs](../../src/poa/mod.rs), [src/graph/dag.rs](../../src/graph/dag.rs)
* Compare — [tests/poa.rs](../../tests/poa.rs), [src/poa/tests/construction.rs](../../src/poa/tests/construction.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Regression — [tests/poa.rs](../../tests/poa.rs)
* Requires [poa-transaction](#poa-transaction), [graph-dag](#graph-dag)
* Used by [cli-reads](#cli-reads), [python-capture](#python-capture), [python-codec](#python-codec), [robust-draft](#robust-draft)

### poa-transaction

A failed addition preserves the complete previous logical state and consumes no stable IDs.

**Partial** The tests inject checked failures. Process aborts and panics outside these return paths are out of scope.

**Comparison** Run a second construction with no failed additions and compare observed states and returned IDs after retries. Deny each allocation alone and with its successors on updates with and without new objects. Compare votes, paths, rows, choices and the next new IDs.

[Record](claims/poa.toml#L202) · [Contract](../../docs/graph.md#grow-the-graph) · [Argument 1](../../docs/proofs/consensus.md#what-survives-a-failed-addition)

* Source — [src/poa/mod.rs](../../src/poa/mod.rs), [src/poa/update.rs](../../src/poa/update.rs), [src/graph/dag.rs](../../src/graph/dag.rs)
* Compare — [src/poa/tests/stress.rs](../../src/poa/tests/stress.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Regression — [src/poa/update/tests.rs](../../src/poa/update/tests.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Requires [poa-votes](#poa-votes), [graph-allocation](#graph-allocation)
* Used by [poa-restore](#poa-restore), [poa-snapshot](#poa-snapshot), [python-addition](#python-addition), [robust-limits](#robust-limits)

### poa-votes

Support equals the multiplicity of traversals by stored paths for every vertex and edge, including both implicit ends.

**Partial** Direct comparisons cover finite streams. New in-place updates need a separate count and union argument.

**Comparison** Compare a support-only commit with an explicit replacement and count visits from the stored paths on generated streams. For two columns derive every endpoint and internal count from byte and pair frequencies.

[Record](claims/poa.toml#L162) · [Contract](../../docs/graph.md#choose-a-consensus) · [Argument 1](../../docs/proofs/consensus.md#which-consensus-walks-can-edge-scores-select) · [Argument 2](../../docs/proofs/consensus.md#what-survives-a-failed-addition) · [Argument 3](../../docs/proofs/consensus.md#what-can-two-columns-tell-us)

* Source — [src/poa/update.rs](../../src/poa/update.rs), [src/poa/mod.rs](../../src/poa/mod.rs)
* Compare — [src/poa/update/tests.rs](../../src/poa/update/tests.rs), [src/poa/tests/stress.rs](../../src/poa/tests/stress.rs), [tests/consensus_paths.rs](../../tests/consensus_paths.rs)
* Regression — [src/poa/update/tests.rs](../../src/poa/update/tests.rs), [src/poa/tests/stress.rs](../../src/poa/tests/stress.rs)
* Requires [poa-embedding](#poa-embedding)
* Used by [consensus-callback](#consensus-callback), [consensus-incoming](#consensus-incoming), [consensus-submission](#consensus-submission), [consensus-weights](#consensus-weights), [poa-transaction](#poa-transaction), [robust-prefix](#robust-prefix), [robust-secondary](#robust-secondary)


## python

[Full records](claims/python.toml)

### python-addition

Each successful Python addition appends one complete read and exposes both old alignment and new embedding.

**Partial** Successful concurrency tests cannot establish allocation rollback. Exercise refusal separately.

[Record](claims/python.toml#L586) · [Contract](../../docs/python.md#build-a-multiple-alignment)

* Source — [bitfront-py/src/poa.rs](../../bitfront-py/src/poa.rs), [bitfront-py/src/graph.rs](../../bitfront-py/src/graph.rs), [bitfront-py/python/bitfront/_native.pyi](../../bitfront-py/python/bitfront/_native.pyi)
* Regression — [bitfront-py/tests/test_graph.py](../../bitfront-py/tests/test_graph.py), [bitfront-py/tests/test_graph_cli.py](../../bitfront-py/tests/test_graph_cli.py), [bitfront-py/tests/test_consensus.py](../../bitfront-py/tests/test_consensus.py)
* Requires [python-placement](#python-placement), [python-batch](#python-batch), [poa-transaction](#poa-transaction), [poa-rows](#poa-rows), [poa-restore](#poa-restore)
* Used by [python-refusal](#python-refusal), [python-template](#python-template), [python-version](#python-version)

### python-batch

Python collects a bounded template batch once, preserving item order and user exceptions without holding a workspace lock across iteration.

**Partial** Caller iteration can itself allocate, block or mutate unrelated state. Ordinary input-order graph construction continues to consume one item at a time.

[Record](claims/python.toml#L741) · [Contract](../../docs/python.md#estimate-a-template)

* Source — [bitfront-py/src/poa.rs](../../bitfront-py/src/poa.rs), [bitfront-py/src/lib.rs](../../bitfront-py/src/lib.rs), [bitfront-py/src/graph.rs](../../bitfront-py/src/graph.rs)
* Regression — [bitfront-py/tests/test_consensus.py](../../bitfront-py/tests/test_consensus.py)
* Requires [python-bytes](#python-bytes), [robust-collection](#robust-collection)
* Used by [python-addition](#python-addition), [python-template](#python-template)

### python-build

Every public Python object comes from a compatible native build and type registry.

**Partial** A native run exercises its own build only. Check merged x86 wheels with and without the baseline override on suitable hardware.

[Record](claims/python.toml#L1) · [Contract](../../docs/python.md#python-alignment-and-search)

* Source — [bitfront-py/src/lib.rs](../../bitfront-py/src/lib.rs), [bitfront-py/python/bitfront/__init__.py](../../bitfront-py/python/bitfront/__init__.py), [bitfront-py/python/bitfront/_native.pyi](../../bitfront-py/python/bitfront/_native.pyi), [bitfront-py/merge_wheels.py](../../bitfront-py/merge_wheels.py), [bitfront-py/pyproject.toml](../../bitfront-py/pyproject.toml), [bitfront-py/Cargo.toml](../../bitfront-py/Cargo.toml), [bitfront-py/Cargo.lock](../../bitfront-py/Cargo.lock)
* Regression — [bitfront-py/tests/test_build.py](../../bitfront-py/tests/test_build.py)
* Used by [python-bytes](#python-bytes)

### python-bytes

Native code sees exactly the immutable bytes accepted from Python and keeps their owners alive while detached.

**Partial** Reference counting and attachment rely on the runtime and binding library.

[Record](claims/python.toml#L27) · [Contract](../../docs/python.md#python-alignment-and-search)

* Source — [bitfront-py/src/lib.rs](../../bitfront-py/src/lib.rs), [bitfront-py/src/stream.rs](../../bitfront-py/src/stream.rs)
* Regression — [bitfront-py/tests/test_alignment.py](../../bitfront-py/tests/test_alignment.py), [bitfront-py/tests/test_search.py](../../bitfront-py/tests/test_search.py), [bitfront-py/tests/test_streams.py](../../bitfront-py/tests/test_streams.py)
* Requires [python-build](#python-build)
* Used by [python-batch](#python-batch), [python-dag](#python-dag), [python-panel](#python-panel), [python-pull](#python-pull), [python-unit](#python-unit), [python-weighted](#python-weighted)

### python-capture

A graph iterator uses one frozen target and exactly one effective bound per query.

**Partial** Tests sample reentry and mutation between calls. Snapshot allocation remains fallible.

[Record](claims/python.toml#L459) · [Contract](../../docs/python.md#stream-queries-against-one-graph)

* Source — [bitfront-py/src/graph/stream.rs](../../bitfront-py/src/graph/stream.rs), [bitfront-py/src/graph.rs](../../bitfront-py/src/graph.rs), [bitfront-py/src/poa.rs](../../bitfront-py/src/poa.rs), [bitfront-py/python/bitfront/_native.pyi](../../bitfront-py/python/bitfront/_native.pyi)
* Regression — [bitfront-py/tests/test_graph_batch.py](../../bitfront-py/tests/test_graph_batch.py), [bitfront-py/tests/test_graph_strands.py](../../bitfront-py/tests/test_graph_strands.py), [bitfront-py/tests/test_graph.py](../../bitfront-py/tests/test_graph.py)
* Requires [python-pull](#python-pull), [python-strand](#python-strand), [poa-snapshot](#poa-snapshot), [batch-request](#batch-request)
* Used by [python-delivery](#python-delivery), [report-iterator](#report-iterator)

### python-codec

Python graph codecs preserve bytes, record locations and user I/O failures.

**Partial** Cross-reader comparisons share codecs. An independent writer exercises a subset of the snapshot format.

**Comparison** Build the little-endian snapshot directly with struct.pack and compare the decoded graph and round trip.

[Record](claims/python.toml#L531) · [Contract](../../docs/python.md#exchange-graphs-and-write-gaf)

* Source — [bitfront-py/src/graph/io.rs](../../bitfront-py/src/graph/io.rs), [bitfront-py/src/graph.rs](../../bitfront-py/src/graph.rs), [bitfront-py/src/poa.rs](../../bitfront-py/src/poa.rs), [bitfront-py/python/bitfront/_native.pyi](../../bitfront-py/python/bitfront/_native.pyi)
* Compare — [bitfront-py/tests/test_graph_io.py](../../bitfront-py/tests/test_graph_io.py)
* Regression — [bitfront-py/tests/test_graph_io.py](../../bitfront-py/tests/test_graph_io.py), [bitfront-py/tests/test_graph_cli.py](../../bitfront-py/tests/test_graph_cli.py), [bitfront-py/tests/test_graph_strands.py](../../bitfront-py/tests/test_graph_strands.py)
* Requires [python-strand](#python-strand), [wire-snapshot](#wire-snapshot), [wire-gfa](#wire-gfa), [wire-replay](#wire-replay), [wire-coordinates](#wire-coordinates), [poa-snapshot](#poa-snapshot)

### python-dag

Python builds the intended immutable graph once or reports the preparation error.

**Partial** The cross-reader check needs a matching CLI. Numeric equality alone does not prove topology preservation.

[Record](claims/python.toml#L328) · [Contract](../../docs/python.md#align-reads-to-a-graph)

* Source — [bitfront-py/src/graph.rs](../../bitfront-py/src/graph.rs), [bitfront-py/python/bitfront/_native.pyi](../../bitfront-py/python/bitfront/_native.pyi)
* Regression — [bitfront-py/tests/test_graph.py](../../bitfront-py/tests/test_graph.py), [bitfront-py/tests/test_graph_cli.py](../../bitfront-py/tests/test_graph_cli.py)
* Requires [python-bytes](#python-bytes), [graph-builder](#graph-builder), [graph-dag](#graph-dag)
* Used by [python-placement](#python-placement), [report-python](#report-python)

### python-delivery

Every delivered graph result or error refers to the correct global input position.

**Partial** GC and user finalizer schedules are sampled, with no general deadlock argument.

[Record](claims/python.toml#L494) · [Contract](../../docs/python.md#stream-queries-against-one-graph)

* Source — [bitfront-py/src/graph/stream.rs](../../bitfront-py/src/graph/stream.rs), [bitfront-py/src/stream.rs](../../bitfront-py/src/stream.rs), [bitfront-py/python/bitfront/_native.pyi](../../bitfront-py/python/bitfront/_native.pyi)
* Regression — [bitfront-py/tests/test_graph_batch.py](../../bitfront-py/tests/test_graph_batch.py), [bitfront-py/tests/test_graph_strands.py](../../bitfront-py/tests/test_graph_strands.py)
* Requires [python-capture](#python-capture), [batch-window](#batch-window)
* Used by [report-iterator](#report-iterator)

### python-exceptions

A Python pair stream drains its valid prefix before propagating the earliest error.

**Partial** Interpreter protocol edge cases remain open across Python versions.

[Record](claims/python.toml#L216) · [Contract](../../docs/python.md#pull-limits-workers-and-errors)

* Source — [bitfront-py/src/stream.rs](../../bitfront-py/src/stream.rs)
* Regression — [bitfront-py/tests/test_streams.py](../../bitfront-py/tests/test_streams.py)
* Requires [python-pull](#python-pull), [python-stats](#python-stats), [pairs-order](#pairs-order)

### python-indices

Search streams use global record indices across hitless batches and duplicated lanes.

**Partial** The test seeds the high counter directly. It does not materialize billions of records.

[Record](claims/python.toml#L282) · [Contract](../../docs/python.md#search-independent-records)

* Source — [bitfront-py/src/search.rs](../../bitfront-py/src/search.rs), [bitfront-py/src/stream.rs](../../bitfront-py/src/stream.rs), [bitfront-py/python/bitfront/_native.pyi](../../bitfront-py/python/bitfront/_native.pyi)
* Regression — [bitfront-py/tests/test_streams.py](../../bitfront-py/tests/test_streams.py), [bitfront-py/src/search.rs](../../bitfront-py/src/search.rs), [bitfront-py/tests/test_search.py](../../bitfront-py/tests/test_search.py)
* Requires [python-panel](#python-panel), [python-pull](#python-pull)
* Used by [python-isolate](#python-isolate), [report-refusal](#report-refusal)

### python-isolate

A native search failure cannot publish a partial set of hits from the failed record.

**Partial** Exercise the native allocation failure on Linux with the address-space test in test\_streams.py. It needs resource limits and procfs. Ordinary index checks cannot establish this path.

[Record](claims/python.toml#L310) · [Contract](../../docs/python.md#pull-limits-workers-and-errors)

* Source — [bitfront-py/src/search.rs](../../bitfront-py/src/search.rs), [bitfront-py/src/stream.rs](../../bitfront-py/src/stream.rs)
* Regression — [bitfront-py/tests/test_streams.py](../../bitfront-py/tests/test_streams.py)
* Requires [python-indices](#python-indices)

### python-panel

Compiled search and returned hit lists are independent of the lifetime and layout of the Python inputs.

**Partial** The adapter shares the Rust selection policy. Near-threshold comparisons use its f32 value.

[Record](claims/python.toml#L245) · [Contract](../../docs/python.md#search-independent-records)

* Source — [bitfront-py/src/search.rs](../../bitfront-py/src/search.rs), [bitfront-py/python/bitfront/_native.pyi](../../bitfront-py/python/bitfront/_native.pyi)
* Regression — [bitfront-py/tests/test_search.py](../../bitfront-py/tests/test_search.py), [bitfront-py/tests/test_conformance.py](../../bitfront-py/tests/test_conformance.py)
* Requires [python-bytes](#python-bytes), [search-equality](#search-equality), [search-all](#search-all), [search-distinct](#search-distinct), [panel-order](#panel-order)
* Used by [python-indices](#python-indices)

### python-placement

Graph workers map each objective and exception to the Python contract.

**Partial** Graph scalar parity shares native algorithms. Mixed objective reuse needs independent controls.

[Record](claims/python.toml#L369) · [Contract](../../docs/python.md#choose-an-objective)

* Source — [bitfront-py/src/graph.rs](../../bitfront-py/src/graph.rs), [bitfront-py/python/bitfront/_native.pyi](../../bitfront-py/python/bitfront/_native.pyi)
* Regression — [bitfront-py/tests/test_graph.py](../../bitfront-py/tests/test_graph.py)
* Requires [python-dag](#python-dag), [graph-canonical](#graph-canonical), [graph-overflow](#graph-overflow), [region-fallback](#region-fallback)
* Used by [python-addition](#python-addition), [python-strand](#python-strand), [report-python](#report-python)

### python-pull

Iterator pulls stay bounded by whole input batches and release retained Python owners on termination.

**Partial** The pull controls do not bound retained output or interpreter memory.

[Record](claims/python.toml#L187) · [Contract](../../docs/python.md#pull-limits-workers-and-errors)

* Source — [bitfront-py/src/stream.rs](../../bitfront-py/src/stream.rs), [bitfront-py/src/search.rs](../../bitfront-py/src/search.rs), [bitfront-py/src/graph/stream.rs](../../bitfront-py/src/graph/stream.rs)
* Regression — [bitfront-py/tests/test_streams.py](../../bitfront-py/tests/test_streams.py), [bitfront-py/tests/test_graph_batch.py](../../bitfront-py/tests/test_graph_batch.py)
* Requires [python-bytes](#python-bytes), [pairs-pull](#pairs-pull)
* Used by [python-capture](#python-capture), [python-exceptions](#python-exceptions), [python-indices](#python-indices)

### python-refusal

An allocation refusal while adding a read leaves the previous graph and outstanding row iterator usable.

**Partial** Exercise the storage refusal in test\_graph.py on Linux with procfs and enforceable address-space limits. It cannot enumerate every allocation.

[Record](claims/python.toml#L634) · [Contract](../../docs/python.md#build-a-multiple-alignment)

* Source — [bitfront-py/src/poa.rs](../../bitfront-py/src/poa.rs), [bitfront-py/src/graph.rs](../../bitfront-py/src/graph.rs)
* Regression — [bitfront-py/tests/test_graph.py](../../bitfront-py/tests/test_graph.py)
* Requires [python-addition](#python-addition)

### python-selection

Named, callback and keyed selectors preserve signed scores, edge identity, exclusions and tie order.

**Partial** The exhaustive table is for one tiny topology. Agreement does not demonstrate biological accuracy.

**Comparison** Price each path through a tiny graph in Python for every forbidden and signed table before comparing both interfaces.

[Record](claims/python.toml#L684) · [Contract](../../docs/python.md#customize-consensus)

* Source — [bitfront-py/src/poa/selection.rs](../../bitfront-py/src/poa/selection.rs), [bitfront-py/src/poa.rs](../../bitfront-py/src/poa.rs), [bitfront-py/python/bitfront/_native.pyi](../../bitfront-py/python/bitfront/_native.pyi)
* Compare — [bitfront-py/tests/test_consensus.py](../../bitfront-py/tests/test_consensus.py)
* Regression — [bitfront-py/tests/test_consensus.py](../../bitfront-py/tests/test_consensus.py), [bitfront-py/tests/test_graph_cli.py](../../bitfront-py/tests/test_graph_cli.py)
* Requires [python-version](#python-version), [consensus-additive](#consensus-additive), [consensus-tie](#consensus-tie), [consensus-submission](#consensus-submission), [robust-limits](#robust-limits), [robust-accuracy](#robust-accuracy)

### python-stats

A returned Alignment owns the selected path and computes statistics on that same path.

**Partial** Tests do not exhaust cache contention or platform rounding.

[Record](claims/python.toml#L142) · [Contract](../../docs/python.md#read-the-path-and-its-statistics)

* Source — [bitfront-py/src/lib.rs](../../bitfront-py/src/lib.rs), [bitfront-py/src/pairwise.rs](../../bitfront-py/src/pairwise.rs), [bitfront-py/src/stream.rs](../../bitfront-py/src/stream.rs), [bitfront-py/python/bitfront/_native.pyi](../../bitfront-py/python/bitfront/_native.pyi)
* Regression — [bitfront-py/tests/test_alignment.py](../../bitfront-py/tests/test_alignment.py)
* Requires [python-unit](#python-unit), [python-weighted](#python-weighted), [path-stats](#path-stats)
* Used by [python-exceptions](#python-exceptions)

### python-strand

Python strand queries return the winning orientation, original interval and a replayable oriented slice.

**Partial** The two-call control checks the policy reduction, sharing the underlying graph solver.

**Comparison** Reduce two ordinary calls in Python with independently transformed query bytes and limits. Both calls share the Rust solvers.

[Record](claims/python.toml#L415) · [Contract](../../docs/python.md#select-a-dna-query-strand)

* Source — [bitfront-py/src/graph/strands.rs](../../bitfront-py/src/graph/strands.rs), [bitfront-py/src/graph.rs](../../bitfront-py/src/graph.rs), [bitfront-py/python/bitfront/_native.pyi](../../bitfront-py/python/bitfront/_native.pyi)
* Compare — [bitfront-py/tests/test_graph_strands.py](../../bitfront-py/tests/test_graph_strands.py)
* Regression — [bitfront-py/tests/test_graph_strands.py](../../bitfront-py/tests/test_graph_strands.py)
* Requires [python-placement](#python-placement), [strand-allowances](#strand-allowances), [strand-choice](#strand-choice), [strand-errors](#strand-errors), [strand-range](#strand-range)
* Used by [python-capture](#python-capture), [python-codec](#python-codec), [report-python](#report-python)

### python-template

Both Python estimation entry points return owned bytes, with the selected construction order or an existing version of the graph and no added votes.

**Partial** The tests sample schedules and share native code. The returned spelling carries no evidence that it can be followed in the graph.

**Comparison** Compare input and graph calls across short streams and three price settings. Compare representable literal lines with the CLI. All routes share the Rust estimator.

[Record](claims/python.toml#L767) · [Contract](../../docs/python.md#estimate-a-template)

* Source — [bitfront-py/python/bitfront/_native.pyi](../../bitfront-py/python/bitfront/_native.pyi), [bitfront-py/src/poa.rs](../../bitfront-py/src/poa.rs), [bitfront-py/src/poa/selection.rs](../../bitfront-py/src/poa/selection.rs)
* Compare — [bitfront-py/tests/test_consensus.py](../../bitfront-py/tests/test_consensus.py), [bitfront-py/tests/test_graph_cli.py](../../bitfront-py/tests/test_graph_cli.py)
* Regression — [bitfront-py/tests/test_consensus.py](../../bitfront-py/tests/test_consensus.py)
* Requires [python-batch](#python-batch), [python-addition](#python-addition), [robust-draft](#robust-draft)

### python-unit

Unit and fixed local Python calls preserve bound direction, miss slots and input axes.

**Partial** Eager and streaming calls use different adapters. Tied paths need only meet the documented contract.

[Record](claims/python.toml#L55) · [Contract](../../docs/python.md#choosing-a-score)

* Source — [bitfront-py/src/pairwise.rs](../../bitfront-py/src/pairwise.rs), [bitfront-py/python/bitfront/_native.pyi](../../bitfront-py/python/bitfront/_native.pyi)
* Regression — [bitfront-py/tests/test_alignment.py](../../bitfront-py/tests/test_alignment.py), [bitfront-py/tests/test_streams.py](../../bitfront-py/tests/test_streams.py), [bitfront-py/tests/test_conformance.py](../../bitfront-py/tests/test_conformance.py)
* Requires [python-bytes](#python-bytes), [pairs-ranges](#pairs-ranges)
* Used by [python-stats](#python-stats)

### python-version

Python consensus never silently mixes evidence captured from a different graph version with current counts.

**Partial** A future in-place edit without an added path would invalidate this version scheme.

[Record](claims/python.toml#L653) · [Contract](../../docs/python.md#customize-consensus)

* Source — [bitfront-py/src/poa/selection.rs](../../bitfront-py/src/poa/selection.rs), [bitfront-py/src/poa.rs](../../bitfront-py/src/poa.rs), [bitfront-py/python/bitfront/_native.pyi](../../bitfront-py/python/bitfront/_native.pyi)
* Regression — [bitfront-py/tests/test_consensus.py](../../bitfront-py/tests/test_consensus.py)
* Requires [python-addition](#python-addition), [consensus-callback](#consensus-callback)
* Used by [python-selection](#python-selection)

### python-weighted

Configurable Python workers preserve original prices, optional bounds and resource errors.

**Partial** Thread schedules and large intermediate allocations are sampled only.

[Record](claims/python.toml#L101) · [Contract](../../docs/python.md#choosing-a-score)

* Source — [bitfront-py/src/aligner.rs](../../bitfront-py/src/aligner.rs), [bitfront-py/python/bitfront/_native.pyi](../../bitfront-py/python/bitfront/_native.pyi)
* Regression — [bitfront-py/tests/test_alignment.py](../../bitfront-py/tests/test_alignment.py)
* Requires [python-bytes](#python-bytes), [pairs-limit](#pairs-limit), [pairs-ranges](#pairs-ranges)
* Used by [python-stats](#python-stats)


## region

[Full records](claims/region.toml)

### region-axes

Each eligible overlap has one complete spelling with both free flanks and the charged walk between the named cuts.

**Partial** Arbitrary large reconverging paths with repeated labels are outside the exhaustive panel.

**Comparison** Enumerate charged subintervals inside complete raw walks and check both flank limits without the distance summaries.

[Record](claims/region.toml#L1) · [Contract](../../docs/graph.md#bound-an-overlap) · [Argument 1](../../docs/proofs/graph-alignment.md#which-overlaps-are-legal)

* Source — [src/graph/clipped.rs](../../src/graph/clipped.rs), [src/graph/overlap.rs](../../src/graph/overlap.rs)
* Compare — [src/graph/tests/clipped.rs](../../src/graph/tests/clipped.rs)
* Regression — [tests/graph_limits.rs](../../tests/graph_limits.rs), [src/graph/tests/clipped.rs](../../src/graph/tests/clipped.rs), [src/graph/tests/intervals.rs](../../src/graph/tests/intervals.rs)
* Requires [graph-dag](#graph-dag)
* Used by [region-overlap](#region-overlap), [strand-allowances](#strand-allowances), [walk-offers](#walk-offers)

### region-end

Endpoint selection preserves the contract's priority independently of storage or retirement order.

**Partial** Indexing and retirement order are separate from the mathematical existence of a least endpoint.

**Comparison** Use explicit interval candidates on sparse IDs to choose a winner independently of graph traversal order.

[Record](claims/region.toml#L157) · [Contract](../../docs/graph.md#read-the-result) · [Argument 1](../../docs/proofs/graph-alignment.md#where-can-local-alignment-restart) · [Argument 2](../../docs/proofs/graph-alignment.md#which-overlaps-are-legal)

* Source — [src/graph/clipped.rs](../../src/graph/clipped.rs), [src/graph/strip/region.rs](../../src/graph/strip/region.rs), [src/graph/local.rs](../../src/graph/local.rs), [src/graph/overlap.rs](../../src/graph/overlap.rs)
* Compare — [src/graph/tests/clipped.rs](../../src/graph/tests/clipped.rs)
* Regression — [tests/graph_limits.rs](../../tests/graph_limits.rs), [src/graph/tests/clipped.rs](../../src/graph/tests/clipped.rs), [src/graph/tests/regions.rs](../../src/graph/tests/regions.rs), [tests/graph.rs](../../tests/graph.rs)
* Requires [region-overlap](#region-overlap), [region-lanes](#region-lanes), [region-scale](#region-scale)
* Used by [region-fallback](#region-fallback), [region-replay](#region-replay)

### region-fallback

Clipped requests bypass whole-query pruning and recover from a compact refusal without changing objective or threshold.

**Partial** No exhaustive check of combined allocator failures and an unrepresentable optimum.

[Record](claims/region.toml#L234) · [Contract](../../docs/graph.md#reuse-a-worker) · [Argument 1](../../docs/proofs/graph-alignment.md#can-clipped-queries-use-packed-strips)

* Source — [src/graph/clipped.rs](../../src/graph/clipped.rs), [src/graph/strip/region.rs](../../src/graph/strip/region.rs), [src/graph/local.rs](../../src/graph/local.rs), [src/graph/overlap.rs](../../src/graph/overlap.rs)
* Regression — [src/graph/strip/region/tests.rs](../../src/graph/strip/region/tests.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs), [src/graph/tests/clipped.rs](../../src/graph/tests/clipped.rs)
* Requires [region-end](#region-end), [graph-allocation](#graph-allocation)
* Used by [batch-request](#batch-request), [python-placement](#python-placement), [strand-choice](#strand-choice)

### region-lanes

Packed local insertion scans and paid-field correction reproduce the live wide maxima or decline on saturation.

**Partial** The tests sample field values. Hardware saturation and lane ordering still need cross-target validation.

**Comparison** Compare live tile fields with scalar region layers and circular reductions with a wide result after poisoning storage.

[Record](claims/region.toml#L129) · [Contract](../../docs/graph.md#find-a-local-match) · [Argument 1](../../docs/proofs/graph-alignment.md#can-clipped-queries-use-packed-strips)

* Source — [src/graph/strip/region/similarity.rs](../../src/graph/strip/region/similarity.rs), [src/graph/strip/region.rs](../../src/graph/strip/region.rs)
* Compare — [src/graph/strip/region/tests.rs](../../src/graph/strip/region/tests.rs)
* Regression — [src/graph/strip/region/tests.rs](../../src/graph/strip/region/tests.rs)
* Requires [region-reset](#region-reset), [region-scale](#region-scale), [strip-retire](#strip-retire)
* Used by [region-end](#region-end)

### region-overlap

The overlap minimum includes all legal starts and stops, even a row-zero finish, with no paid state at a free start.

**Partial** Check the equivalence of all three whole-query reductions under changing free-band sizes and reordered edges.

**Comparison** Compare against all scripts on tiny clipped intervals and reductions with independent terminal selection.

[Record](claims/region.toml#L35) · [Contract](../../docs/graph.md#bound-an-overlap) · [Argument 1](../../docs/proofs/graph-alignment.md#which-overlaps-are-legal) · [Argument 2](../../docs/proofs/graph-alignment.md#can-clipped-queries-use-packed-strips)

* Source — [src/graph/clipped.rs](../../src/graph/clipped.rs), [src/graph/scalar.rs](../../src/graph/scalar.rs), [src/graph/strip/region.rs](../../src/graph/strip/region.rs), [src/graph/strip/kernel.rs](../../src/graph/strip/kernel.rs)
* Compare — [src/graph/tests/clipped.rs](../../src/graph/tests/clipped.rs), [src/graph/tests/regions.rs](../../src/graph/tests/regions.rs)
* Regression — [tests/graph_limits.rs](../../tests/graph_limits.rs), [src/graph/tests/clipped.rs](../../src/graph/tests/clipped.rs), [src/graph/tests/regions.rs](../../src/graph/tests/regions.rs)
* Requires [region-axes](#region-axes), [graph-tariffs](#graph-tariffs), [strip-border](#strip-border)
* Used by [region-end](#region-end)

### region-replay

Recovery from the winning slab yields the preferred query interval, excluded left cut, consumed walk and coalesced edits.

**Partial** Full backward traversal through arbitrary tied slabs and refills still needs comparison against an independently recovered walk.

**Comparison** Compare forced strips and wide runs at different seams, including a winning endpoint in an earlier slab.

[Record](claims/region.toml#L194) · [Contract](../../docs/graph.md#read-the-result) · [Argument 1](../../docs/proofs/graph-alignment.md#can-clipped-queries-use-packed-strips)

* Source — [src/graph/clipped.rs](../../src/graph/clipped.rs), [src/graph/strip/region.rs](../../src/graph/strip/region.rs), [src/graph/trace.rs](../../src/graph/trace.rs)
* Compare — [src/graph/strip/region/tests.rs](../../src/graph/strip/region/tests.rs), [src/graph/tests/clipped.rs](../../src/graph/tests/clipped.rs)
* Regression — [tests/graph_limits.rs](../../tests/graph_limits.rs), [src/graph/tests/clipped.rs](../../src/graph/tests/clipped.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Requires [region-end](#region-end), [graph-feasible](#graph-feasible), [strip-storage](#strip-storage)
* Used by [strand-choice](#strand-choice)

### region-reset

Local similarity keeps the maximum attainable score at each cut. Only a completed zero restarts a walk.

**Partial** Pairwise chain agreement concerns scores. It cannot establish graph tie order or restart coordinates.

**Comparison** Compare local prices with exhaustive interval scoring and pairwise local alignment on chains.

[Record](claims/region.toml#L73) · [Contract](../../docs/graph.md#find-a-local-match) · [Argument 1](../../docs/proofs/graph-alignment.md#where-can-local-alignment-restart)

* Source — [src/graph/local.rs](../../src/graph/local.rs), [src/graph/clipped.rs](../../src/graph/clipped.rs), [src/graph/trace.rs](../../src/graph/trace.rs)
* Compare — [src/graph/tests/clipped.rs](../../src/graph/tests/clipped.rs)
* Regression — [tests/graph_limits.rs](../../tests/graph_limits.rs), [src/graph/tests/clipped.rs](../../src/graph/tests/clipped.rs)
* Requires [graph-dag](#graph-dag), [graph-tariffs](#graph-tariffs)
* Used by [region-lanes](#region-lanes), [walk-offers](#walk-offers)

### region-scale

Reducing graph prices by a common unit preserves both objectives and all attaining predecessors after exact restoration.

**Partial** Test arithmetic on narrower hosts and on jobs with different common divisors sharing one worker.

**Comparison** Compare scaled and reduced costs with a separately computed whole-gap or interval winner and rescore the script.

[Record](claims/region.toml#L106) · [Contract](../../docs/graph.md#choose-a-gap-penalty) · [Argument 1](../../docs/proofs/graph-alignment.md#can-clipped-queries-use-packed-strips)

* Source — [src/graph/strip/region.rs](../../src/graph/strip/region.rs), [src/graph/clipped.rs](../../src/graph/clipped.rs), [src/graph/strip.rs](../../src/graph/strip.rs), [src/affine/mod.rs](../../src/affine/mod.rs)
* Compare — [src/graph/tests/clipped.rs](../../src/graph/tests/clipped.rs)
* Regression — [src/graph/tests/clipped.rs](../../src/graph/tests/clipped.rs)
* Requires [graph-overflow](#graph-overflow), [graph-tariffs](#graph-tariffs)
* Used by [region-end](#region-end), [region-lanes](#region-lanes)


## report

[Full records](claims/report.toml)

### report-cli

Only requested comparisons extend graph TSV and JSONL. The CLI rejects combinations that would silently drop them.

**Partial** The CLI projects the same Rust results as other bindings. Formatting agreement cannot validate the optimizer.

**Comparison** Compare decoded reports with the installed Python binding for the same requests. CLI and binding have separate conversions but share the Rust implementation.

[Record](claims/report.toml#L1) · [Contract](../../docs/cli.md#compare-strands-or-walks)

* Source — [cli/src/graph.rs](../../cli/src/graph.rs), [cli/src/graph/report.rs](../../cli/src/graph/report.rs), [cli/src/graph/output.rs](../../cli/src/graph/output.rs), [cli/src/args.rs](../../cli/src/args.rs), [cli/src/schema.rs](../../cli/src/schema.rs)
* Compare — [bitfront-py/tests/test_graph_evidence.py](../../bitfront-py/tests/test_graph_evidence.py)
* Regression — [cli/tests/graph/reports.rs](../../cli/tests/graph/reports.rs), [cli/tests/schema.rs](../../cli/tests/schema.rs)
* Requires [cli-graph-rows](#cli-graph-rows), [cli-schema](#cli-schema), [evidence-outcomes](#evidence-outcomes), [walk-choice](#walk-choice)
* Used by [report-delivery](#report-delivery)

### report-counts

Graph support streams one summary followed by all sorted real vertices and directed byte edges after successful counting.

**Partial** These are observed traversal counts. Tied placements can bias the canonical table and untested reasons remain unknown.

**Comparison** Compare decoded rows to a separately exported Python table, with both interfaces using the same Rust counters.

[Record](claims/report.toml#L70) · [Contract](../../docs/cli.md#count-reads-on-the-fixed-graph)

* Source — [cli/src/graph/support.rs](../../cli/src/graph/support.rs), [cli/src/graph.rs](../../cli/src/graph.rs), [cli/src/schema.rs](../../cli/src/schema.rs)
* Compare — [bitfront-py/tests/test_graph_evidence.py](../../bitfront-py/tests/test_graph_evidence.py)
* Regression — [cli/tests/graph/reports.rs](../../cli/tests/graph/reports.rs)
* Requires [report-delivery](#report-delivery), [support-counts](#support-counts)

### report-delivery

The CLI preserves ordered per-read publication and the first actionable input, alignment or write failure across report windows.

**Partial** The checks cover selected scheduling and I/O failures. They do not imply atomic output to a failed writer.

[Record](claims/report.toml#L38) · [Contract](../../docs/cli.md#compare-strands-or-walks)

* Source — [cli/src/graph.rs](../../cli/src/graph.rs), [cli/src/graph/report.rs](../../cli/src/graph/report.rs), [cli/src/graph/support.rs](../../cli/src/graph/support.rs)
* Regression — [cli/tests/graph/reports.rs](../../cli/tests/graph/reports.rs)
* Requires [report-cli](#report-cli), [cli-graph-errors](#cli-graph-errors), [cli-publish](#cli-publish), [walk-window](#walk-window), [evidence-order](#evidence-order), [support-prefix](#support-prefix)
* Used by [report-counts](#report-counts)

### report-iterator

Python report iterators preserve bounded lazy capture, input order, item indices, exception precedence and worker reuse.

**Partial** Stress and collection tests sample schedules. Recheck GIL and object lifetimes under each supported interpreter.

**Comparison** Compare the stream and collected list position by position with a scalar report on the same view. Kernels and wrappers for field conversion are shared.

[Record](claims/report.toml#L173) · [Contract](../../docs/python.md#compare-strands-and-walks-on-a-fixed-target)

* Source — [bitfront-py/src/graph/evidence.rs](../../bitfront-py/src/graph/evidence.rs), [bitfront-py/src/graph/stream.rs](../../bitfront-py/src/graph/stream.rs), [bitfront-py/python/bitfront/_native.pyi](../../bitfront-py/python/bitfront/_native.pyi)
* Compare — [bitfront-py/tests/test_graph_evidence.py](../../bitfront-py/tests/test_graph_evidence.py)
* Regression — [bitfront-py/tests/test_graph_evidence.py](../../bitfront-py/tests/test_graph_evidence.py)
* Requires [report-python](#report-python), [python-capture](#python-capture), [python-delivery](#python-delivery), [evidence-order](#evidence-order), [walk-window](#walk-window)
* Used by [report-python-support](#report-python-support)

### report-python

A Python evidence view fixes one target, objective, strand policy and threshold. Each operation returns its typed report, including on a miss.

**Partial** Stub and installed-extension consistency needs its own packaging and type checks for each supported profile.

**Comparison** Compare the primary to ordinary Python calls and convert the same requests through scalar, list and streaming forms. Native selection is shared.

[Record](claims/report.toml#L101) · [Contract](../../docs/python.md#compare-strands-and-walks-on-a-fixed-target)

* Source — [bitfront-py/src/graph.rs](../../bitfront-py/src/graph.rs), [bitfront-py/src/graph/evidence.rs](../../bitfront-py/src/graph/evidence.rs), [bitfront-py/python/bitfront/__init__.py](../../bitfront-py/python/bitfront/__init__.py), [bitfront-py/python/bitfront/_native.pyi](../../bitfront-py/python/bitfront/_native.pyi)
* Compare — [bitfront-py/tests/test_graph_evidence.py](../../bitfront-py/tests/test_graph_evidence.py)
* Regression — [bitfront-py/tests/test_graph_evidence.py](../../bitfront-py/tests/test_graph_evidence.py)
* Requires [python-dag](#python-dag), [python-strand](#python-strand), [python-placement](#python-placement), [evidence-outcomes](#evidence-outcomes), [walk-choice](#walk-choice), [wire-replay](#wire-replay)
* Used by [report-iterator](#report-iterator)

### report-python-support

A Python support object preserves the configured policy and target, checks existing observations and exposes ordered copies of counts.

**Partial** A table identifies neither duplicate reads nor the provenance of otherwise compatible observations. Separate property reads need not represent the same instant.

**Comparison** Compare direct counting, checked reports and a Python interpretation of returned runs and adjacent walk IDs. The Rust placements are shared.

[Record](claims/report.toml#L211) · [Contract](../../docs/python.md#count-support-without-changing-the-target)

* Source — [bitfront-py/src/graph/support.rs](../../bitfront-py/src/graph/support.rs), [bitfront-py/src/graph/evidence.rs](../../bitfront-py/src/graph/evidence.rs), [bitfront-py/python/bitfront/_native.pyi](../../bitfront-py/python/bitfront/_native.pyi)
* Compare — [bitfront-py/tests/test_graph_evidence.py](../../bitfront-py/tests/test_graph_evidence.py)
* Regression — [bitfront-py/tests/test_graph_evidence.py](../../bitfront-py/tests/test_graph_evidence.py)
* Requires [report-iterator](#report-iterator), [support-prefix](#support-prefix), [support-replay](#support-replay), [support-atomic](#support-atomic)
* Used by [report-refusal](#report-refusal)

### report-refusal

A Python competitor storage failure identifies its query and preserves the completed support prefix without publishing a false miss or absence.

**Partial** The address space test is Linux-specific. In-process Rust failure injection covers other allocation sites.

[Record](claims/report.toml#L267) · [Contract](../../docs/python.md#count-support-without-changing-the-target)

* Source — [bitfront-py/src/graph/support.rs](../../bitfront-py/src/graph/support.rs), [bitfront-py/src/graph/evidence.rs](../../bitfront-py/src/graph/evidence.rs), [bitfront-py/src/graph/stream.rs](../../bitfront-py/src/graph/stream.rs), [src/graph/alternative/price.rs](../../src/graph/alternative/price.rs)
* Regression — [bitfront-py/tests/test_graph_evidence.py](../../bitfront-py/tests/test_graph_evidence.py)
* Requires [report-python-support](#report-python-support), [walk-trial](#walk-trial), [python-indices](#python-indices)

### report-sdk

Additive ABI 1 score and placement operations expose the selected comparisons without changing existing result layouts or array strides.

**Partial** Layout checks apply to the exercised targets and consumers. Verify symbol exports and replacement of the old shared library on each release platform.

**Comparison** Call the ABI and Rust for the same requests. Compare statuses, summaries and both paths per index. The Rust alignment algorithm is shared.

[Record](claims/report.toml#L290) · [Contract](../../docs/c-api.md#compare-strands-and-alternative-walks)

* Source — [bitfront-c/src/graph/report.rs](../../bitfront-c/src/graph/report.rs), [bitfront-c/include/bitfront.h](../../bitfront-c/include/bitfront.h), [bitfront-c/src/graph/strands.rs](../../bitfront-c/src/graph/strands.rs), [bitfront-c/src/ffi.rs](../../bitfront-c/src/ffi.rs)
* Compare — [bitfront-c/src/graph/tests.rs](../../bitfront-c/src/graph/tests.rs)
* Regression — [bitfront-c/src/graph/tests.rs](../../bitfront-c/src/graph/tests.rs), [bitfront-c/tests/evidence.c](../../bitfront-c/tests/evidence.c), [bitfront-c/tests/evidence.cpp](../../bitfront-c/tests/evidence.cpp)
* Requires [sdk-abi](#sdk-abi), [sdk-request](#sdk-request), [sdk-strand](#sdk-strand), [sdk-slots](#sdk-slots), [evidence-outcomes](#evidence-outcomes), [walk-choice](#walk-choice)
* Used by [report-views](#report-views)

### report-sdk-support

An opaque C table owns sorted counts and borrows its fixed graph. Direct batches expose the processed prefix independently of call-level failures.

**Partial** Rust cannot enforce the lifetime of a raw graph pointer supplied by C or exclude overlapping read sets at merge.

**Comparison** Compare observed and direct ABI tables to Rust counts for the same graph, including every vertex, edge and total. Counter updates share the Rust reducer.

[Record](claims/report.toml#L371) · [Contract](../../docs/c-api.md#count-independent-reads-on-the-same-graph)

* Source — [bitfront-c/src/graph/support.rs](../../bitfront-c/src/graph/support.rs), [bitfront-c/include/bitfront.h](../../bitfront-c/include/bitfront.h), [bitfront-c/src/graph/results.rs](../../bitfront-c/src/graph/results.rs)
* Compare — [bitfront-c/src/graph/tests.rs](../../bitfront-c/src/graph/tests.rs)
* Regression — [bitfront-c/src/graph/tests.rs](../../bitfront-c/src/graph/tests.rs), [bitfront-c/tests/evidence.c](../../bitfront-c/tests/evidence.c), [bitfront-c/tests/evidence.cpp](../../bitfront-c/tests/evidence.cpp)
* Requires [report-views](#report-views), [sdk-pointers](#sdk-pointers), [support-prefix](#support-prefix), [support-replay](#support-replay), [support-atomic](#support-atomic)

### report-views

A C report owns both sets of placements and CIGAR bytes. Clients borrow immutable views until freeing the report.

**Partial** The ABI cannot enforce borrowing rules in client code. Use installed static and shared consumers with lifetime instrumentation.

[Record](claims/report.toml#L335) · [Contract](../../docs/c-api.md#compare-strands-and-alternative-walks)

* Source — [bitfront-c/src/graph/report.rs](../../bitfront-c/src/graph/report.rs), [bitfront-c/src/graph/results.rs](../../bitfront-c/src/graph/results.rs), [bitfront-c/include/bitfront.h](../../bitfront-c/include/bitfront.h)
* Regression — [bitfront-c/tests/evidence.c](../../bitfront-c/tests/evidence.c), [bitfront-c/tests/evidence.cpp](../../bitfront-c/tests/evidence.cpp), [bitfront-c/src/graph/tests.rs](../../bitfront-c/src/graph/tests.rs)
* Requires [report-sdk](#report-sdk), [sdk-views](#sdk-views), [sdk-walk](#sdk-walk)
* Used by [report-sdk-support](#report-sdk-support)


## robust

[Full records](claims/robust.toml)

### robust-accuracy

Neither a standalone draft nor support and exact projection give a general guarantee of recovering the generating template or minimizing total distance to the observations.

**Limit** These counterexamples bound the public claim. A change on an evaluation panel needs a separate study before generalizing.

[Record](claims/robust.toml#L439) · [Contract](../../docs/graph.md#robust-consensus) · [Argument 1](../../docs/proofs/consensus.md#where-does-read-linkage-matter) · [Argument 2](../../docs/proofs/consensus.md#what-does-a-projection-guarantee) · [Argument 3](../../docs/proofs/consensus.md#can-a-change-be-bounded-without-the-original) · [Argument 4](../../docs/proofs/consensus.md#when-is-the-generating-word-forced)

* Source — [src/poa/consensus/robust.rs](../../src/poa/consensus/robust.rs), [src/poa/consensus/robust/choose.rs](../../src/poa/consensus/robust/choose.rs), [src/poa/consensus/score.rs](../../src/poa/consensus/score.rs)
* Regression — [tests/consensus.rs](../../tests/consensus.rs), [tests/consensus_paths.rs](../../tests/consensus_paths.rs)
* Requires [robust-draft](#robust-draft), [robust-choice](#robust-choice), [consensus-incoming](#consensus-incoming)
* Used by [cli-selection](#cli-selection), [python-selection](#python-selection)

### robust-baseline

The baseline chooses one supported answer using its length and edit tests before detailed fitting.

**Partial** No optimality result joins the length thresholds, context choices and banded polishing into one objective.

**Comparison** Predict the plurality and nearest walk from two-byte observations. Check the public draft and supported result downstream. The private baseline is not returned.

[Record](claims/robust.toml#L133) · [Contract](../../docs/graph.md#robust-consensus) · [Argument 1](../../docs/proofs/consensus.md#what-can-two-columns-tell-us)

* Source — [src/poa/consensus/robust/baseline.rs](../../src/poa/consensus/robust/baseline.rs), [src/poa/consensus/robust/baseline/polish.rs](../../src/poa/consensus/robust/baseline/polish.rs), [src/poa/consensus/robust.rs](../../src/poa/consensus/robust.rs)
* Compare — [tests/consensus_paths.rs](../../tests/consensus_paths.rs)
* Regression — [tests/consensus.rs](../../tests/consensus.rs)
* Requires [robust-vote](#robust-vote), [robust-projection](#robust-projection), [robust-copies](#robust-copies), [unit-distance](#unit-distance)
* Used by [robust-estimation](#robust-estimation)

### robust-choice

Final choice reports a complete supported walk with unchanged graph counts, even after replacing the nearest proposal.

**Partial** The two-column comparison predicts a complete choice for short observations. More general proposals and alternate pools rely on their generation and validation rules.

**Comparison** Read back IDs and recompute counts on short streams. Independently predict projection ties, final vetoes and evidence from two-byte observations.

[Record](claims/robust.toml#L399) · [Contract](../../docs/graph.md#robust-consensus) · [Argument 1](../../docs/proofs/consensus.md#can-a-change-be-bounded-without-the-original) · [Argument 2](../../docs/proofs/consensus.md#when-is-a-proposal-eligible) · [Argument 3](../../docs/proofs/consensus.md#when-is-the-generating-word-forced) · [Argument 4](../../docs/proofs/consensus.md#what-can-two-columns-tell-us)

* Source — [src/poa/consensus/robust.rs](../../src/poa/consensus/robust.rs), [src/poa/consensus/robust/template.rs](../../src/poa/consensus/robust/template.rs), [src/poa/consensus/robust/choose.rs](../../src/poa/consensus/robust/choose.rs), [src/poa/consensus/robust/choose/flanks.rs](../../src/poa/consensus/robust/choose/flanks.rs), [src/poa/consensus/walk.rs](../../src/poa/consensus/walk.rs)
* Compare — [src/poa/tests/consensus.rs](../../src/poa/tests/consensus.rs), [tests/consensus_paths.rs](../../tests/consensus_paths.rs)
* Regression — [tests/consensus.rs](../../tests/consensus.rs), [tests/consensus_paths.rs](../../tests/consensus_paths.rs)
* Requires [robust-secondary](#robust-secondary), [robust-displacement](#robust-displacement), [robust-signals](#robust-signals), [robust-regional](#robust-regional), [robust-splice](#robust-splice), [robust-workers](#robust-workers)
* Used by [cli-selection](#cli-selection), [robust-accuracy](#robust-accuracy)

### robust-collection

A template batch owns one complete observation per successful push and keeps the original order through a failed push or build.

**Partial** The limits cover bytes copied into the batch. Producing an item or building the graph can require separate storage.

[Record](claims/robust.toml#L472) · [Contract](../../docs/graph.md#estimate-a-template) · [Argument 1](../../docs/proofs/consensus.md#which-word-does-estimation-return)

* Source — [src/poa/consensus/robust/template.rs](../../src/poa/consensus/robust/template.rs), [src/poa/consensus/robust.rs](../../src/poa/consensus/robust.rs), [src/poa/consensus/error.rs](../../src/poa/consensus/error.rs)
* Regression — [tests/consensus.rs](../../tests/consensus.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Requires [poa-seed](#poa-seed), [graph-allocation](#graph-allocation)
* Used by [cli-bounded](#cli-bounded), [poa-diverse](#poa-diverse), [python-batch](#python-batch), [robust-draft](#robust-draft)

### robust-copies

Polishing can count identical complete observations and merge disjoint groups without changing any rounded letter or repeat score or the first declined observation.

**Partial** The counting argument assumes identical votes for identical reads. It cannot justify grouping another fit with per-read parameters or floating point accumulation.

**Comparison** Enumerate all short full-width scripts and rescore each letter edit. Compare grouped letter and repeat scores to a serial pass expanded to one item per read using the same pass kernel.

[Record](claims/robust.toml#L562) · [Contract](../../docs/graph.md#fit-with-several-workers) · [Argument 1](../../docs/proofs/consensus.md#which-scores-may-be-grouped)

* Source — [src/poa/consensus/robust/baseline/polish.rs](../../src/poa/consensus/robust/baseline/polish.rs), [src/poa/consensus/robust/baseline/polish/groups.rs](../../src/poa/consensus/robust/baseline/polish/groups.rs)
* Compare — [src/poa/consensus/robust/baseline/polish/tests.rs](../../src/poa/consensus/robust/baseline/polish/tests.rs)
* Regression — [src/poa/consensus/robust/baseline/polish/tests.rs](../../src/poa/consensus/robust/baseline/polish/tests.rs)
* Requires [robust-observations](#robust-observations)
* Used by [robust-baseline](#robust-baseline), [robust-workers](#robust-workers)

### robust-displacement

Equal read lengths allow indels and repeated disruptions. Containment and pooled alternatives must retain literal boundary bytes.

**Partial** The small mask sum does not certify classification of displaced or pooled observations.

**Comparison** Sum probability over every small deletion mask. This only checks the displacement calculation.

[Record](claims/robust.toml#L234) · [Contract](../../docs/graph.md#robust-consensus)

* Source — [src/poa/consensus/robust/equal.rs](../../src/poa/consensus/robust/equal.rs), [src/poa/consensus/robust/equal/burst.rs](../../src/poa/consensus/robust/equal/burst.rs), [src/poa/consensus/robust/equal/pooled.rs](../../src/poa/consensus/robust/equal/pooled.rs)
* Compare — [src/poa/consensus/robust/equal/burst.rs](../../src/poa/consensus/robust/equal/burst.rs)
* Regression — [tests/consensus.rs](../../tests/consensus.rs)
* Requires [robust-estimation](#robust-estimation)
* Used by [robust-choice](#robust-choice)

### robust-draft

Standalone estimation returns the owned draft word at the branch shared with Robust. It does not add evidence or run final walk selection.

**Partial** A spelling outside the graph has no supporting path. Neither reachability nor a stopped estimate establishes the generating word.

**Comparison** Enumerate spellings and replay the selected walk on a stopped revision. Compare direct calls with graph calls on short incremental streams. Both routes share the estimator. The two-column comparison predicts the draft directly from ordered pairs.

[Record](claims/robust.toml#L500) · [Contract](../../docs/graph.md#estimate-a-template) · [Argument 1](../../docs/proofs/consensus.md#which-word-does-estimation-return) · [Argument 2](../../docs/proofs/consensus.md#what-can-two-columns-tell-us)

* Source — [src/poa/consensus/robust/template.rs](../../src/poa/consensus/robust/template.rs), [src/poa/consensus/robust.rs](../../src/poa/consensus/robust.rs)
* Compare — [tests/consensus.rs](../../tests/consensus.rs), [tests/consensus_paths.rs](../../tests/consensus_paths.rs)
* Regression — [tests/consensus.rs](../../tests/consensus.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Requires [robust-collection](#robust-collection), [robust-estimation](#robust-estimation), [robust-workers](#robust-workers), [poa-snapshot](#poa-snapshot)
* Used by [cli-estimate](#cli-estimate), [python-template](#python-template), [robust-accuracy](#robust-accuracy)

### robust-emission

The banded emission calculation combines all retained ways for a draft byte to emit zero, one or two observed bytes and rescales the score consistently across an edit.

**Partial** Small full-word probabilities check the recurrence in limited cases. Band losses, rate fitting and floating point decisions lack a global error bound.

**Comparison** Compute small whole-word probabilities directly and recompute the effects of offered edits.

[Record](claims/robust.toml#L202) · [Contract](../../docs/graph.md#robust-consensus)

* Source — [src/poa/consensus/robust/emission.rs](../../src/poa/consensus/robust/emission.rs), [src/poa/consensus/robust/fit.rs](../../src/poa/consensus/robust/fit.rs), [src/poa/consensus/robust/changes.rs](../../src/poa/consensus/robust/changes.rs)
* Compare — [src/poa/consensus/robust/emission/tests.rs](../../src/poa/consensus/robust/emission/tests.rs)
* Requires [robust-window](#robust-window)
* Used by [robust-ordered](#robust-ordered), [robust-signals](#robust-signals)

### robust-estimation

Optional fits can retain an earlier supported answer. A raw draft alone must never become a reported walk.

**Partial** The small oracle resolves the two-column cases. The inner fits, their decline decisions and all origin changes still need independent checks for longer or unequal reads.

**Comparison** Derive the held and displaced drafts and final walks from two-byte streams. Compare observable estimates even when no path spells the word.

[Record](claims/robust.toml#L161) · [Contract](../../docs/graph.md#robust-consensus) · [Argument 1](../../docs/proofs/consensus.md#when-is-a-proposal-eligible) · [Argument 2](../../docs/proofs/consensus.md#what-can-two-columns-tell-us)

* Source — [src/poa/consensus/robust/estimate.rs](../../src/poa/consensus/robust/estimate.rs), [src/poa/consensus/robust/evidence.rs](../../src/poa/consensus/robust/evidence.rs), [src/poa/consensus/robust/pieces.rs](../../src/poa/consensus/robust/pieces.rs), [src/poa/consensus/robust/terminal.rs](../../src/poa/consensus/robust/terminal.rs), [src/poa/consensus/robust/pileup.rs](../../src/poa/consensus/robust/pileup.rs), [src/poa/consensus/robust.rs](../../src/poa/consensus/robust.rs), [src/poa/consensus/robust/equal.rs](../../src/poa/consensus/robust/equal.rs), [src/poa/consensus/robust/local/marks.rs](../../src/poa/consensus/robust/local/marks.rs)
* Compare — [tests/consensus_paths.rs](../../tests/consensus_paths.rs)
* Regression — [tests/consensus.rs](../../tests/consensus.rs)
* Requires [robust-baseline](#robust-baseline), [robust-ordered](#robust-ordered), [unit-trace](#unit-trace)
* Used by [robust-displacement](#robust-displacement), [robust-draft](#robust-draft), [robust-mask](#robust-mask)

### robust-limits

Robust and template estimation check their graph and draft limits independently of other selectors and propagate hard failures.

**Partial** The numerical guards bound selected dimensions. They give no fixed memory budget or process survival guarantee.

[Record](claims/robust.toml#L1) · [Contract](../../docs/graph.md#work-and-limits)

* Source — [src/poa/consensus/robust.rs](../../src/poa/consensus/robust.rs), [src/poa/consensus/robust/template.rs](../../src/poa/consensus/robust/template.rs), [src/poa/consensus/error.rs](../../src/poa/consensus/error.rs), [src/poa/consensus/score.rs](../../src/poa/consensus/score.rs)
* Regression — [tests/consensus.rs](../../tests/consensus.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Requires [poa-transaction](#poa-transaction), [graph-allocation](#graph-allocation)
* Used by [python-selection](#python-selection), [robust-observations](#robust-observations), [robust-projection](#robust-projection), [robust-workers](#robust-workers)

### robust-mask

Long-gap masking follows the chosen global two-piece run boundaries consistently across hardware dispatch.

**Partial** A change to pairwise ties can alter downstream evidence with no change in cost. Cross-platform reproduction needs a run on each target.

[Record](claims/robust.toml#L257) · [Contract](../../docs/graph.md#robust-consensus) · [Argument 1](../../docs/proofs/consensus.md#why-does-the-position-of-a-gap-matter)

* Source — [src/poa/consensus/robust/segments.rs](../../src/poa/consensus/robust/segments.rs), [src/poa/consensus/robust/signal.rs](../../src/poa/consensus/robust/signal.rs)
* Regression — [src/poa/consensus/robust/segments.rs](../../src/poa/consensus/robust/segments.rs)
* Requires [robust-estimation](#robust-estimation), [affine-replay](#affine-replay)
* Used by [robust-signals](#robust-signals)

### robust-observations

Reconstruct one literal word per stored path with multiplicity and order intact. Return the supported incoming result for complete agreement.

**Partial** The small-stream comparison checks supported output, repeatability and vote preservation. It cannot identify every internal model choice.

[Record](claims/robust.toml#L33) · [Contract](../../docs/graph.md#robust-consensus) · [Argument 1](../../docs/proofs/consensus.md#which-word-does-estimation-return)

* Source — [src/poa/consensus/robust.rs](../../src/poa/consensus/robust.rs), [src/poa/consensus/robust/template.rs](../../src/poa/consensus/robust/template.rs), [src/poa/mod.rs](../../src/poa/mod.rs)
* Regression — [tests/consensus.rs](../../tests/consensus.rs), [src/poa/tests/consensus.rs](../../src/poa/tests/consensus.rs), [tests/consensus_paths.rs](../../tests/consensus_paths.rs)
* Requires [robust-limits](#robust-limits), [consensus-incoming](#consensus-incoming)
* Used by [robust-copies](#robust-copies), [robust-vote](#robust-vote), [robust-window](#robust-window)

### robust-ordered

The detailed fit preserves observation-specific parameters and replays floating point updates in serial order even when workers finish out of order.

**Partial** The direct check shares per-read arithmetic. It cannot certify a particular model or every compiler and target.

**Comparison** Compare raw count and log bits plus every integer score with one direct call of the shared scoring kernel per observation. Include an impossible final observation.

[Record](claims/robust.toml#L615) · [Contract](../../docs/graph.md#fit-with-several-workers) · [Argument 1](../../docs/proofs/consensus.md#which-scores-may-be-grouped)

* Source — [src/poa/consensus/robust/fit/observations.rs](../../src/poa/consensus/robust/fit/observations.rs), [src/poa/consensus/robust/emission.rs](../../src/poa/consensus/robust/emission.rs), [src/poa/consensus/robust/period.rs](../../src/poa/consensus/robust/period.rs), [src/poa/consensus/robust/runs.rs](../../src/poa/consensus/robust/runs.rs)
* Compare — [src/poa/consensus/robust/fit/observations.rs](../../src/poa/consensus/robust/fit/observations.rs)
* Regression — [tests/consensus.rs](../../tests/consensus.rs)
* Requires [robust-emission](#robust-emission)
* Used by [robust-estimation](#robust-estimation), [robust-phase](#robust-phase), [robust-workers](#robust-workers)

### robust-phase

Repeat candidates keep their motif phase and compare both flanks before adjusting a run or a set of copies.

**Partial** The tests compare cuts and phase sums. They provide no confidence guarantee for choosing the motif, copy count or flanks.

**Comparison** Compute independent flank distances for each cut and sum explicit silent turns in both directions.

[Record](claims/robust.toml#L309) · [Contract](../../docs/graph.md#robust-consensus)

* Source — [src/poa/consensus/robust/repeat.rs](../../src/poa/consensus/robust/repeat.rs), [src/poa/consensus/robust/repeat/phase.rs](../../src/poa/consensus/robust/repeat/phase.rs), [src/poa/consensus/robust/period.rs](../../src/poa/consensus/robust/period.rs), [src/poa/consensus/robust/runs.rs](../../src/poa/consensus/robust/runs.rs), [src/poa/consensus/robust/runs/law.rs](../../src/poa/consensus/robust/runs/law.rs)
* Compare — [src/poa/consensus/robust/repeat.rs](../../src/poa/consensus/robust/repeat.rs)
* Regression — [tests/consensus.rs](../../tests/consensus.rs)
* Requires [robust-ordered](#robust-ordered)
* Used by [robust-regional](#robust-regional)

### robust-prefix

The secondary projection keeps every prefix of every minimum-price route, including routes tied on price with different support.

**Partial** The prefix argument permits surplus ranks. The dense comparison shares indexing and recovery. Only the small cases enumerate every competing script.

**Comparison** Check each eligible prefix on every enumerated walk against the stored ranges. Compare both support rules with enumeration and with the same recurrence forced to retain all ranks.

[Record](claims/robust.toml#L537) · [Contract](../../docs/graph.md#work-and-limits) · [Argument 1](../../docs/proofs/consensus.md#what-does-a-projection-guarantee)

* Source — [src/poa/consensus/robust/project.rs](../../src/poa/consensus/robust/project.rs)
* Compare — [src/poa/consensus/robust/project/tests.rs](../../src/poa/consensus/robust/project/tests.rs)
* Requires [robust-projection](#robust-projection), [poa-votes](#poa-votes)
* Used by [robust-secondary](#robust-secondary)

### robust-projection

A unit projection attains minimum global edit distance to the specified draft on the current DAG and returns original edge evidence.

**Partial** Only the projection has this objective. The final selector may return another supported answer.

**Comparison** Compute edit distance on each enumerated spelling before choosing an eligible nearest walk.

[Record](claims/robust.toml#L83) · [Contract](../../docs/graph.md#robust-consensus) · [Argument 1](../../docs/proofs/consensus.md#what-does-a-projection-guarantee)

* Source — [src/poa/consensus/robust/project.rs](../../src/poa/consensus/robust/project.rs), [src/poa/consensus/robust.rs](../../src/poa/consensus/robust.rs), [src/poa/consensus/walk.rs](../../src/poa/consensus/walk.rs)
* Compare — [src/poa/consensus/robust/project/tests.rs](../../src/poa/consensus/robust/project/tests.rs)
* Regression — [tests/consensus.rs](../../tests/consensus.rs)
* Requires [graph-optimal](#graph-optimal), [consensus-submission](#consensus-submission), [robust-limits](#robust-limits)
* Used by [robust-baseline](#robust-baseline), [robust-prefix](#robust-prefix), [robust-regional](#robust-regional), [robust-splice](#robust-splice)

### robust-regional

Regional correction compares projected answers using a consistent interval and length hypotheses that respect motif phase.

**Partial** Moment checks do not cover the complete regional comparison, the assumed distributions or the quality of the chosen length.

**Comparison** Enumerate silent steps and compare event counts with the forward length moment. These checks concern subcalculations.

[Record](claims/robust.toml#L341) · [Contract](../../docs/graph.md#robust-consensus)

* Source — [src/poa/consensus/robust/local.rs](../../src/poa/consensus/robust/local.rs), [src/poa/consensus/robust/local/data.rs](../../src/poa/consensus/robust/local/data.rs), [src/poa/consensus/robust/local/length.rs](../../src/poa/consensus/robust/local/length.rs), [src/poa/consensus/robust/local/marks.rs](../../src/poa/consensus/robust/local/marks.rs), [src/poa/consensus/robust/local/monomer.rs](../../src/poa/consensus/robust/local/monomer.rs), [src/poa/consensus/robust/local/range.rs](../../src/poa/consensus/robust/local/range.rs), [src/poa/consensus/robust/local/refine.rs](../../src/poa/consensus/robust/local/refine.rs), [src/poa/consensus/robust/local/refine/cycle.rs](../../src/poa/consensus/robust/local/refine/cycle.rs), [src/poa/consensus/robust/local/refine/severity.rs](../../src/poa/consensus/robust/local/refine/severity.rs)
* Compare — [src/poa/consensus/robust/local/length.rs](../../src/poa/consensus/robust/local/length.rs), [src/poa/consensus/robust/local/refine/cycle.rs](../../src/poa/consensus/robust/local/refine/cycle.rs)
* Regression — [src/poa/consensus/robust/local/data.rs](../../src/poa/consensus/robust/local/data.rs)
* Requires [robust-phase](#robust-phase), [robust-projection](#robust-projection)
* Used by [robust-choice](#robust-choice)

### robust-secondary

On a positive projection price within budget the secondary table maximizes the support criterion among nearest walks.

**Partial** At zero price or over budget the secondary tie order need not apply. The debug cost assertion is absent in release.

**Comparison** Compare both tie objectives against scores accumulated on enumerated walks at minimum distance. In two columns with a positive price the constant edge penalty cancels. Check the supported winner and reverse ID ties through final selection.

[Record](claims/robust.toml#L106) · [Contract](../../docs/graph.md#work-and-limits) · [Argument 1](../../docs/proofs/consensus.md#what-does-a-projection-guarantee) · [Argument 2](../../docs/proofs/consensus.md#what-can-two-columns-tell-us)

* Source — [src/poa/consensus/robust/project.rs](../../src/poa/consensus/robust/project.rs), [src/poa/consensus/robust/choose.rs](../../src/poa/consensus/robust/choose.rs), [src/poa/consensus.rs](../../src/poa/consensus.rs)
* Compare — [src/poa/consensus/robust/project/tests.rs](../../src/poa/consensus/robust/project/tests.rs), [tests/consensus_paths.rs](../../tests/consensus_paths.rs)
* Requires [robust-prefix](#robust-prefix), [poa-votes](#poa-votes)
* Used by [robust-choice](#robust-choice)

### robust-signals

Long interruptions, recurring length changes and packets of errors use distinct likelihood calculations before accepting a proposal.

**Partial** Comparisons cover the inner sums on small inputs. No exhaustive check distinguishes the possible channels or validates extrapolation.

**Comparison** Expand individual durations, enumerate packet partitions and compare joined rows with full-length scoring.

[Record](claims/robust.toml#L278) · [Contract](../../docs/graph.md#robust-consensus)

* Source — [src/poa/consensus/robust/signal.rs](../../src/poa/consensus/robust/signal.rs), [src/poa/consensus/robust/signal/duration.rs](../../src/poa/consensus/robust/signal/duration.rs), [src/poa/consensus/robust/signal/duration/cyclic.rs](../../src/poa/consensus/robust/signal/duration/cyclic.rs), [src/poa/consensus/robust/signal/interval.rs](../../src/poa/consensus/robust/signal/interval.rs), [src/poa/consensus/robust/signal/interval/model.rs](../../src/poa/consensus/robust/signal/interval/model.rs), [src/poa/consensus/robust/signal/packet.rs](../../src/poa/consensus/robust/signal/packet.rs), [src/poa/consensus/robust/signal/scale.rs](../../src/poa/consensus/robust/signal/scale.rs), [src/poa/consensus/robust/signal/varying.rs](../../src/poa/consensus/robust/signal/varying.rs)
* Compare — [src/poa/consensus/robust/signal/duration.rs](../../src/poa/consensus/robust/signal/duration.rs), [src/poa/consensus/robust/signal/packet.rs](../../src/poa/consensus/robust/signal/packet.rs), [src/poa/consensus/robust/signal/interval/model.rs](../../src/poa/consensus/robust/signal/interval/model.rs)
* Requires [robust-mask](#robust-mask), [robust-emission](#robust-emission)
* Used by [robust-choice](#robust-choice)

### robust-splice

The bounded splice chooses a maximum sum of individual positive gains within the requested spend and preserves a legal walk.

**Partial** The local movement bound applies to the splice only. Separate gains can interact when the complete sequence is realigned.

**Comparison** Enumerate all subsets of short offer lists under the same constraints and compare gain and tie order.

[Record](claims/robust.toml#L376) · [Contract](../../docs/graph.md#robust-consensus) · [Argument 1](../../docs/proofs/consensus.md#can-a-change-be-bounded-without-the-original)

* Source — [src/poa/consensus/robust/splice.rs](../../src/poa/consensus/robust/splice.rs)
* Compare — [src/poa/consensus/robust/splice.rs](../../src/poa/consensus/robust/splice.rs)
* Requires [robust-projection](#robust-projection), [consensus-submission](#consensus-submission)
* Used by [robust-choice](#robust-choice)

### robust-vote

The signed baseline edge vote maximizes summed 2c−N and then raw support before applying the additive ID tie.

**Partial** This rule chooses one possible baseline. Its signed contributions are distinct from the output counts.

**Comparison** Enumerate supported walks and sum signed and raw support before comparing the selected baseline.

[Record](claims/robust.toml#L63) · [Contract](../../docs/graph.md#robust-consensus) · [Argument 1](../../docs/proofs/consensus.md#what-does-a-projection-guarantee)

* Source — [src/poa/consensus/robust/baseline.rs](../../src/poa/consensus/robust/baseline.rs), [src/poa/consensus/score.rs](../../src/poa/consensus/score.rs)
* Compare — [src/poa/consensus/robust/project/tests.rs](../../src/poa/consensus/robust/project/tests.rs)
* Requires [robust-observations](#robust-observations), [consensus-tie](#consensus-tie)
* Used by [robust-baseline](#robust-baseline)

### robust-window

Emission windows preserve the scalar boundary terms and likelihood-only evaluation retains each predecessor until its last use.

**Partial** The comparisons exercise finite windows. They do not bound the probability lost by limiting the band or guarantee identical arithmetic on different machines.

**Comparison** Evaluate scalar terms for each boundary cut and compare likelihood bits across reuse with the retained-prefix recurrence. The latter shares row arithmetic.

[Record](claims/robust.toml#L591) · [Contract](../../docs/graph.md#robust-consensus)

* Source — [src/poa/consensus/robust/emission.rs](../../src/poa/consensus/robust/emission.rs)
* Compare — [src/poa/consensus/robust/emission/tests.rs](../../src/poa/consensus/robust/emission/tests.rs)
* Requires [robust-observations](#robust-observations)
* Used by [robust-emission](#robust-emission)

### robust-workers

An explicit fit pool changes scheduling while retaining the same successful word and supported walk as serial selection on the same build.

**Partial** The scratch estimate omits stacks and other storage. Additional memory, thread availability and contention can affect feasibility and latency.

**Comparison** Compare serial batch, direct, graph and Robust calls with reused worker pools. The computations share an estimator and check execution policy.

[Record](claims/robust.toml#L642) · [Contract](../../docs/graph.md#fit-with-several-workers)

* Source — [src/poa/consensus/robust/template.rs](../../src/poa/consensus/robust/template.rs), [src/poa/consensus/robust.rs](../../src/poa/consensus/robust.rs)
* Compare — [tests/consensus.rs](../../tests/consensus.rs)
* Regression — [src/poa/consensus/robust/fit/observations.rs](../../src/poa/consensus/robust/fit/observations.rs), [tests/consensus.rs](../../tests/consensus.rs)
* Requires [robust-copies](#robust-copies), [robust-ordered](#robust-ordered), [robust-limits](#robust-limits)
* Used by [robust-choice](#robust-choice), [robust-draft](#robust-draft)


## sdk

[Full records](claims/sdk.toml)

### sdk-abi

The published ABI 1 layout, symbols, constants and loader identity remain compatible with earlier clients.

**Partial** Use a genuine previous ABI SDK as the baseline. Each platform and loader needs its own check. Rebuilding the new caller cannot demonstrate compatibility.

[Record](claims/sdk.toml#L1) · [Contract](../../docs/c-api.md#binary-compatibility)

* Source — [bitfront-c/include/bitfront.h](../../bitfront-c/include/bitfront.h), [bitfront-c/src/abi_v1.rs](../../bitfront-c/src/abi_v1.rs), [bitfront-c/src/lib.rs](../../bitfront-c/src/lib.rs), [bitfront-c/CMakeLists.txt](../../bitfront-c/CMakeLists.txt), [bitfront-c/sonames.txt](../../bitfront-c/sonames.txt), [bitfront-c/build.rs](../../bitfront-c/build.rs), [bitfront-c/Cargo.toml](../../bitfront-c/Cargo.toml), [bitfront-c/Cargo.lock](../../bitfront-c/Cargo.lock)
* Regression — [bitfront-c/tests/v1.c](../../bitfront-c/tests/v1.c), [bitfront-c/src/graph/tests.rs](../../bitfront-c/src/graph/tests.rs), [bitfront-c/tests/consumer.cpp](../../bitfront-c/tests/consumer.cpp), [bitfront-c/tests/graph.cpp](../../bitfront-c/tests/graph.cpp)
* Used by [report-sdk](#report-sdk), [sdk-pointers](#sdk-pointers), [sdk-prefix](#sdk-prefix)

### sdk-batch

Pair batches keep one slot per target on success and require discarding all outputs on a call error.

**Partial** Worker failure ordering is outside the call contract. Separate graph batches can preserve individual errors.

[Record](claims/sdk.toml#L155) · [Contract](../../docs/c-api.md#errors-memory-and-threads)

* Source — [bitfront-c/src/pair.rs](../../bitfront-c/src/pair.rs), [bitfront-c/src/lib.rs](../../bitfront-c/src/lib.rs), [bitfront-c/src/results.rs](../../bitfront-c/src/results.rs), [bitfront-c/src/ffi.rs](../../bitfront-c/src/ffi.rs)
* Regression — [bitfront-c/tests/consumer.c](../../bitfront-c/tests/consumer.c), [bitfront-c/tests/consumer.cpp](../../bitfront-c/tests/consumer.cpp), [bitfront-c/src/tests/conformance.rs](../../bitfront-c/src/tests/conformance.rs)
* Requires [sdk-pair](#sdk-pair), [pairs-order](#pairs-order)
* Used by [sdk-views](#sdk-views)

### sdk-pair

A C pair request preserves the Rust model, axes, cutoffs and error classification.

**Partial** The Rust comparisons use related engines. Separate CIGAR replay checks feasibility on the returned bytes.

**Comparison** Decode and rescore returned CIGAR runs against the actual spans. This checks feasibility separately from native score parity.

[Record](claims/sdk.toml#L121) · [Contract](../../docs/c-api.md#choose-an-operation)

* Source — [bitfront-c/src/pair.rs](../../bitfront-c/src/pair.rs), [bitfront-c/src/lib.rs](../../bitfront-c/src/lib.rs)
* Compare — [bitfront-c/src/tests.rs](../../bitfront-c/src/tests.rs)
* Regression — [bitfront-c/src/tests/conformance.rs](../../bitfront-c/src/tests/conformance.rs), [bitfront-c/tests/consumer.c](../../bitfront-c/tests/consumer.c)
* Requires [sdk-prefix](#sdk-prefix), [sdk-publish](#sdk-publish), [pairs-ranges](#pairs-ranges)
* Used by [sdk-batch](#sdk-batch)

### sdk-pointers

Detectable invalid buffer shapes are rejected before constructing a borrowed view.

**Limit** Pointer lifetime, data races, forged handles and use after free are caller obligations. Sanitizer success is limited to executed paths.

[Record](claims/sdk.toml#L65) · [Contract](../../docs/c-api.md#errors-memory-and-threads)

* Source — [bitfront-c/src/ffi.rs](../../bitfront-c/src/ffi.rs), [bitfront-c/include/bitfront.h](../../bitfront-c/include/bitfront.h)
* Regression — [bitfront-c/src/tests.rs](../../bitfront-c/src/tests.rs), [bitfront-c/tests/consumer.c](../../bitfront-c/tests/consumer.c), [bitfront-c/tests/graph.c](../../bitfront-c/tests/graph.c)
* Requires [sdk-abi](#sdk-abi)
* Used by [report-sdk-support](#report-sdk-support), [sdk-publish](#sdk-publish)

### sdk-prefix

Readers and initializers access only a complete supported options prefix.

**Partial** A future appended field needs its own size and padding review before access.

[Record](claims/sdk.toml#L38) · [Contract](../../docs/c-api.md#binary-compatibility)

* Source — [bitfront-c/src/ffi.rs](../../bitfront-c/src/ffi.rs), [bitfront-c/src/lib.rs](../../bitfront-c/src/lib.rs), [bitfront-c/src/pair.rs](../../bitfront-c/src/pair.rs), [bitfront-c/src/search.rs](../../bitfront-c/src/search.rs)
* Regression — [bitfront-c/tests/consumer.c](../../bitfront-c/tests/consumer.c), [bitfront-c/src/tests.rs](../../bitfront-c/src/tests.rs), [bitfront-c/tests/v1.c](../../bitfront-c/tests/v1.c)
* Requires [sdk-abi](#sdk-abi)
* Used by [sdk-pair](#sdk-pair), [sdk-request](#sdk-request), [sdk-search](#sdk-search)

### sdk-publish

An owned handle is published only after success and an unwinding panic stays inside the ABI.

**Partial** Allocator aborts, process termination and invalid caller storage cannot be recovered by this boundary.

[Record](claims/sdk.toml#L93) · [Contract](../../docs/c-api.md#errors-memory-and-threads)

* Source — [bitfront-c/src/ffi.rs](../../bitfront-c/src/ffi.rs), [bitfront-c/src/lib.rs](../../bitfront-c/src/lib.rs), [bitfront-c/src/graph.rs](../../bitfront-c/src/graph.rs)
* Regression — [bitfront-c/src/tests.rs](../../bitfront-c/src/tests.rs), [bitfront-c/tests/consumer.c](../../bitfront-c/tests/consumer.c), [bitfront-c/tests/graph.c](../../bitfront-c/tests/graph.c)
* Requires [sdk-pointers](#sdk-pointers)
* Used by [sdk-pair](#sdk-pair), [sdk-search](#sdk-search), [sdk-target](#sdk-target)

### sdk-request

Graph option conversion preserves the objective and distinguishes invalid shared descriptors from individual failures.

**Partial** Shared and per-slot errors must be retested whenever another bound or mode is introduced.

[Record](claims/sdk.toml#L276) · [Contract](../../docs/c-api.md#prepare-a-graph-and-align-independent-queries)

* Source — [bitfront-c/src/graph.rs](../../bitfront-c/src/graph.rs)
* Regression — [bitfront-c/src/graph/tests.rs](../../bitfront-c/src/graph/tests.rs), [bitfront-c/tests/graph.c](../../bitfront-c/tests/graph.c)
* Requires [sdk-target](#sdk-target), [sdk-prefix](#sdk-prefix), [batch-request](#batch-request)
* Used by [report-sdk](#report-sdk), [sdk-slots](#sdk-slots)

### sdk-search

Compiled C panels own their patterns and return a flat ordered hit list or an explicit call error.

**Partial** Same-engine parity does not establish all-hit completeness. Large alternative sets can exhaust storage.

[Record](claims/sdk.toml#L182) · [Contract](../../docs/c-api.md#compile-and-reuse-a-panel)

* Source — [bitfront-c/src/search.rs](../../bitfront-c/src/search.rs), [bitfront-c/src/lib.rs](../../bitfront-c/src/lib.rs), [bitfront-c/src/results.rs](../../bitfront-c/src/results.rs)
* Regression — [bitfront-c/src/tests.rs](../../bitfront-c/src/tests.rs), [bitfront-c/src/tests/conformance.rs](../../bitfront-c/src/tests/conformance.rs), [bitfront-c/tests/consumer.c](../../bitfront-c/tests/consumer.c), [bitfront-c/tests/consumer.cpp](../../bitfront-c/tests/consumer.cpp)
* Requires [sdk-prefix](#sdk-prefix), [sdk-publish](#sdk-publish), [search-compile](#search-compile), [search-routes](#search-routes), [search-visitors](#search-visitors), [search-presence](#search-presence), [panel-order](#panel-order)
* Used by [sdk-views](#sdk-views)

### sdk-slots

Successful C graph batches preserve individual misses, failures and later hits.

**Partial** A path array can retain every walk. Caller chunking controls the number of pending slots.

[Record](claims/sdk.toml#L302) · [Contract](../../docs/c-api.md#prepare-a-graph-and-align-independent-queries)

* Source — [bitfront-c/src/graph.rs](../../bitfront-c/src/graph.rs), [bitfront-c/src/graph/results.rs](../../bitfront-c/src/graph/results.rs)
* Regression — [bitfront-c/src/graph/tests.rs](../../bitfront-c/src/graph/tests.rs), [bitfront-c/tests/graph.c](../../bitfront-c/tests/graph.c), [bitfront-c/tests/graph.cpp](../../bitfront-c/tests/graph.cpp)
* Requires [sdk-request](#sdk-request), [batch-order](#batch-order), [graph-overflow](#graph-overflow)
* Used by [report-sdk](#report-sdk), [sdk-strand](#sdk-strand)

### sdk-strand

C graph strand operations report the chosen sign and keep invalid queries distinct from misses.

**Partial** Two scalar witnesses check reduction. The C consumers cover asymmetric clipping on ACGT. Extend the same boundary to both batch result layouts and the C++ wrapper.

**Comparison** Use ordinary solves to obtain per-orientation witnesses. The reduction is independent of the wrapper, with shared solvers.

[Record](claims/sdk.toml#L331) · [Contract](../../docs/c-api.md#select-the-graph-query-strand)

* Source — [bitfront-c/src/graph/strands.rs](../../bitfront-c/src/graph/strands.rs), [bitfront-c/src/graph/results.rs](../../bitfront-c/src/graph/results.rs)
* Compare — [bitfront-c/src/graph/tests.rs](../../bitfront-c/src/graph/tests.rs)
* Regression — [bitfront-c/src/graph/tests.rs](../../bitfront-c/src/graph/tests.rs), [bitfront-c/tests/graph.c](../../bitfront-c/tests/graph.c), [bitfront-c/tests/graph.cpp](../../bitfront-c/tests/graph.cpp)
* Requires [sdk-slots](#sdk-slots), [strand-allowances](#strand-allowances), [strand-choice](#strand-choice), [strand-range](#strand-range), [strand-errors](#strand-errors)
* Used by [report-sdk](#report-sdk), [sdk-walk](#sdk-walk)

### sdk-target

A successful C graph constructor owns one complete prepared immutable target.

**Partial** Topology identity is required. C cannot recover segment coordinates discarded during construction.

[Record](claims/sdk.toml#L249) · [Contract](../../docs/c-api.md#prepare-a-graph-and-align-independent-queries)

* Source — [bitfront-c/src/graph.rs](../../bitfront-c/src/graph.rs)
* Regression — [bitfront-c/src/graph/tests.rs](../../bitfront-c/src/graph/tests.rs), [bitfront-c/tests/graph.c](../../bitfront-c/tests/graph.c), [bitfront-c/tests/graph.cpp](../../bitfront-c/tests/graph.cpp)
* Requires [sdk-publish](#sdk-publish), [graph-dag](#graph-dag), [wire-gfa](#wire-gfa), [wire-snapshot](#wire-snapshot)
* Used by [sdk-request](#sdk-request)

### sdk-views

Pair and search result accessors expose the right interval, strand, row status and borrowed CIGAR.

**Partial** The caller must stop using every borrowed string before freeing the result or unloading the library.

[Record](claims/sdk.toml#L218) · [Contract](../../docs/c-api.md#errors-memory-and-threads)

* Source — [bitfront-c/src/results.rs](../../bitfront-c/src/results.rs), [bitfront-c/src/lib.rs](../../bitfront-c/src/lib.rs)
* Regression — [bitfront-c/src/tests.rs](../../bitfront-c/src/tests.rs), [bitfront-c/tests/consumer.c](../../bitfront-c/tests/consumer.c), [bitfront-c/tests/consumer.cpp](../../bitfront-c/tests/consumer.cpp)
* Requires [sdk-search](#sdk-search), [sdk-batch](#sdk-batch), [path-cigar](#path-cigar)
* Used by [report-views](#report-views)

### sdk-walk

Graph accessors expose one consistent owned path, with borrowed strings valid through result lifetime.

**Partial** Memory safety still needs valid handle lifetimes and synchronization. Replay alone does not decide canonicality.

[Record](claims/sdk.toml#L369) · [Contract](../../docs/c-api.md#prepare-a-graph-and-align-independent-queries)

* Source — [bitfront-c/src/graph/results.rs](../../bitfront-c/src/graph/results.rs), [bitfront-c/src/graph.rs](../../bitfront-c/src/graph.rs)
* Regression — [bitfront-c/src/graph/tests.rs](../../bitfront-c/src/graph/tests.rs), [bitfront-c/tests/graph.c](../../bitfront-c/tests/graph.c), [bitfront-c/tests/graph.cpp](../../bitfront-c/tests/graph.cpp)
* Requires [sdk-strand](#sdk-strand), [graph-feasible](#graph-feasible)
* Used by [report-views](#report-views)


## search

[Full records](claims/search.toml)

### search-all

All reports one minimum-price result for every qualifying end after span filtering, including overlaps and duplicate inputs.

**Partial** All refers to optimal endpoints. Alternative alignments have a different multiplicity and filtering rule.

**Comparison** Compare scalar rows and affordable forward scripts per end. Retain record order, duplicate query IDs and the configured strand policy.

[Record](claims/search.toml#L363) · [Contract](../../docs/search.md#choosing-which-hits-to-report) · [Argument 1](../../docs/proofs/lossless-search.md#what-must-survive-a-filter) · [Argument 2](../../docs/proofs/lossless-search.md#how-do-selected-hits-cross-a-seam)

* Source — [src/search/hits.rs](../../src/search/hits.rs), [src/search/batch.rs](../../src/search/batch.rs), [src/search.rs](../../src/search.rs)
* Compare — [tests/search.rs](../../tests/search.rs), [tests/search_paths.rs](../../tests/search_paths.rs)
* Regression — [src/search/tests.rs](../../src/search/tests.rs)
* Requires [search-clip-ends](#search-clip-ends), [search-delay](#search-delay)
* Used by [python-panel](#python-panel), [search-leaves](#search-leaves), [search-minima](#search-minima)

### search-best

Best chooses the least (score, strand, end) per pattern in each record.

**Partial** Ordinary pairwise location may choose another tied end. A tie across filtered spans requires the owning context.

**Comparison** Minimize over complete scalar rows and independent forward words by price, strand and virtual end, after span admission.

[Record](claims/search.toml#L436) · [Contract](../../docs/search.md#choosing-which-hits-to-report) · [Argument 1](../../docs/proofs/lossless-search.md#how-do-selected-hits-cross-a-seam)

* Source — [src/search/hits.rs](../../src/search/hits.rs), [src/search/batch.rs](../../src/search/batch.rs), [src/infix.rs](../../src/infix.rs)
* Compare — [tests/search.rs](../../tests/search.rs), [tests/search_paths.rs](../../tests/search_paths.rs)
* Regression — [src/search/hits.rs](../../src/search/hits.rs), [src/search/tests.rs](../../src/search/tests.rs)
* Requires [search-clip-ends](#search-clip-ends), [ends-best](#ends-best), [infix-end](#infix-end)
* Used by [search-restart](#search-restart)

### search-bounds

Alternative traceback discards a branch on price only if its spent cost plus a legal prefix lower bound exceeds k.

**Partial** Quadratic score storage can still refuse a valid request. Score bounds do not establish that branch suppression is complete.

**Comparison** Brute-force prefix costs on small examples establish a ceiling for each proposed lower bound.

[Record](claims/search.toml#L603) · [Contract](../../docs/search.md#exploring-alternative-paths) · [Argument 1](../../docs/proofs/lossless-search.md#which-alternative-words-survive)

* Source — [src/search/overhang.rs](../../src/search/overhang.rs), [src/search/alternatives.rs](../../src/search/alternatives.rs), [src/search.rs](../../src/search.rs)
* Compare — [src/search/overhang.rs](../../src/search/overhang.rs)
* Regression — [src/search/alternatives.rs](../../src/search/alternatives.rs)
* Requires [search-clip-ends](#search-clip-ends)
* Used by [search-distinct](#search-distinct)

### search-chunks

Chunked individual and panel scans own each eligible exclusive end exactly once and never join records.

**Partial** The literal bound alone does not settle delayed clipping, suppression of filtered ties or cancellation.

**Comparison** Score whole records in scalar rows around the 128 KiB boundary and compare the ordered event stream from both small and larger panels.

[Record](claims/search.toml#L233) · [Contract](../../docs/search.md#searching-multiple-records-and-allowing-overhangs) · [Argument 1](../../docs/proofs/lossless-search.md#read-overlapping-bytes-own-disjoint-ends) · [Argument 2](../../docs/proofs/lossless-search.md#how-do-selected-hits-cross-a-seam)

* Source — [src/search/hits.rs](../../src/search/hits.rs), [src/search/batch.rs](../../src/search/batch.rs), [src/search/dna.rs](../../src/search/dna.rs)
* Compare — [tests/search.rs](../../tests/search.rs)
* Regression — [src/search/hits.rs](../../src/search/hits.rs), [src/search/batch.rs](../../src/search/batch.rs), [src/search/tests.rs](../../src/search/tests.rs)
* Requires [search-span](#search-span), [ends-all](#ends-all)
* Used by [cli-windows](#cli-windows), [search-clip-ends](#search-clip-ends), [search-delay](#search-delay)

### search-clip-ends

Discounted left and right edge calculations and the ordinary interior form one ordered end stream per orientation.

**Partial** Short products include ambiguous bases, both orientations and mixed clips. Large grouped windows still depend on matching rounding and ownership.

**Comparison** Enumerate clipped spans and forward words. Compare the price and order of every real and virtual end, including true record seams.

[Record](claims/search.toml#L294) · [Contract](../../docs/search.md#searching-multiple-records-and-allowing-overhangs) · [Argument 1](../../docs/proofs/lossless-search.md#which-span-pays-for-an-end)

* Source — [src/search/overhang.rs](../../src/search/overhang.rs), [src/search/hits.rs](../../src/search/hits.rs), [src/search/dna.rs](../../src/search/dna.rs), [src/search.rs](../../src/search.rs)
* Compare — [src/search/overhang.rs](../../src/search/overhang.rs), [tests/search_paths.rs](../../tests/search_paths.rs)
* Regression — [src/search/tests.rs](../../src/search/tests.rs)
* Requires [search-clip-price](#search-clip-price), [search-chunks](#search-chunks)
* Used by [search-all](#search-all), [search-best](#search-best), [search-bounds](#search-bounds), [search-clip-trace](#search-clip-trace)

### search-clip-price

Clipping charges each record side separately and preserves individual byte counts for very long prefixes.

**Partial** A floor of an exact rational decimal need not match the documented floating-point input and implemented product convention.

**Comparison** Enumerate each valid query and target interval and compare all affordable words using separate small binary32 clip products.

[Record](claims/search.toml#L268) · [Contract](../../docs/search.md#searching-multiple-records-and-allowing-overhangs) · [Argument 1](../../docs/proofs/lossless-search.md#which-span-pays-for-an-end)

* Source — [src/search.rs](../../src/search.rs), [src/search/overhang.rs](../../src/search/overhang.rs)
* Compare — [src/search/overhang.rs](../../src/search/overhang.rs), [tests/search_paths.rs](../../tests/search_paths.rs)
* Regression — [src/search/tests.rs](../../src/search/tests.rs)
* Requires [search-compile](#search-compile)
* Used by [search-clip-ends](#search-clip-ends)

### search-clip-trace

Clipped traceback reproduces the scored span, cost and original oriented ranges without emitting clipped bytes as runs.

**Partial** The short products include origin and operation ties. Long grouped scans still require the same virtual endpoint and rounded clip prices as recovery.

**Comparison** Replay independently priced scripts and compare the winning origin and backward edit priority at the discounted edges.

[Record](claims/search.toml#L330) · [Contract](../../docs/search.md#searching-multiple-records-and-allowing-overhangs) · [Argument 1](../../docs/proofs/lossless-search.md#which-span-pays-for-an-end)

* Source — [src/search/overhang.rs](../../src/search/overhang.rs), [src/search.rs](../../src/search.rs)
* Compare — [src/search/overhang.rs](../../src/search/overhang.rs), [tests/search_paths.rs](../../tests/search_paths.rs)
* Regression — [src/search/overhang.rs](../../src/search/overhang.rs), [src/search/tests.rs](../../src/search/tests.rs)
* Requires [search-clip-ends](#search-clip-ends), [search-orientation](#search-orientation), [path-ops](#path-ops)
* Used by [cli-hits](#cli-hits), [search-recover](#search-recover)

### search-compile

Compilation either retains each input pattern in order with its own index or reports invalid settings before searching.

**Partial** Allocation by ordinary owned collections is outside the typed setting errors.

[Record](claims/search.toml#L1) · [Contract](../../docs/search.md#searching-records-in-rust)

* Source — [src/search.rs](../../src/search.rs), [src/search/dna.rs](../../src/search/dna.rs), [src/search/error.rs](../../src/search/error.rs)
* Regression — [src/search/tests.rs](../../src/search/tests.rs)
* Used by [cli-patterns](#cli-patterns), [sdk-search](#sdk-search), [search-clip-price](#search-clip-price), [search-equality](#search-equality), [search-prepare](#search-prepare)

### search-delay

A shared two-strand scan delivers all forward hits first and a complete reverse stream exactly once.

**Partial** Grouped panels use a separate record-level fallback. No guarantee on work performed after the visitor stops.

**Comparison** Compare a paired scan with separately collected orientations and compute expected scores directly on regularly separated repeats.

[Record](claims/search.toml#L470) · [Contract](../../docs/search.md#searching-multiple-records-and-allowing-overhangs) · [Argument 1](../../docs/proofs/lossless-search.md#how-do-selected-hits-cross-a-seam)

* Source — [src/search/hits.rs](../../src/search/hits.rs)
* Compare — [src/search/hits.rs](../../src/search/hits.rs)
* Regression — [src/search/hits.rs](../../src/search/hits.rs)
* Requires [search-chunks](#search-chunks), [ends-pair](#ends-pair)
* Used by [cli-windows](#cli-windows), [search-all](#search-all)

### search-distinct

Alternative enumeration suppresses only the excluded terminal gaps, opposing gaps and detours breaking an admissible exact run.

**Partial** Complete products cover short words at small edit budgets. The stack, restored diagonal entries and pending span checks still need inspection for longer paths.

**Comparison** Enumerate forward scripts from every legal start without filling a matrix. Inspect the complete geometry for crossings, exact replacements and gap exclusions. Compare the full multiset at each end, preserving order between ends.

[Record](claims/search.toml#L630) · [Contract](../../docs/search.md#exploring-alternative-paths) · [Argument 1](../../docs/proofs/lossless-search.md#which-alternative-words-survive)

* Source — [src/search/alternatives.rs](../../src/search/alternatives.rs)
* Compare — [tests/search_paths.rs](../../tests/search_paths.rs)
* Regression — [src/search/alternatives.rs](../../src/search/alternatives.rs), [src/search/tests.rs](../../src/search/tests.rs), [tests/search_paths.rs](../../tests/search_paths.rs)
* Requires [search-bounds](#search-bounds)
* Used by [cli-totals](#cli-totals), [python-panel](#python-panel), [search-leaves](#search-leaves)

### search-equality

Every scoring, filtering and replay path uses the configured pairwise symbol relation.

**Partial** The scalar test uses a subset of ambiguity codes. It does not exhaust the external equality table or word widths.

**Comparison** Use literal base sets for the sampled ambiguity codes in the scalar recurrence and in a separate run replay. Compare whole edit words with independent base sets including all ambiguity codes, U and an incompatible target byte.

[Record](claims/search.toml#L27) · [Contract](../../docs/search.md#searching-records-in-rust) · [Argument 1](../../docs/proofs/lossless-search.md#which-span-pays-for-an-end)

* Source — [src/search/dna.rs](../../src/search/dna.rs), [src/search.rs](../../src/search.rs)
* Compare — [tests/search.rs](../../tests/search.rs), [tests/search_paths.rs](../../tests/search_paths.rs)
* Regression — [src/search/hits.rs](../../src/search/hits.rs), [src/search/tests.rs](../../src/search/tests.rs)
* Requires [search-compile](#search-compile)
* Used by [python-panel](#python-panel), [search-orientation](#search-orientation)

### search-leaves

Alignment enumeration tests N acceptance on each complete path even when the optimal span at that end fails.

**Partial** The complete short-word oracle is exponential. Long rejected runs and large branching factors still need separate bounds.

**Comparison** Compare independent leaf words and admissible spans at each end with collection and partial traversal. Include a positive-price tie whose chosen ordinary span fails.

[Record](claims/search.toml#L665) · [Contract](../../docs/search.md#exploring-alternative-paths) · [Argument 1](../../docs/proofs/lossless-search.md#which-ties-pass-the-n-limit) · [Argument 2](../../docs/proofs/lossless-search.md#which-alternative-words-survive)

* Source — [src/search.rs](../../src/search.rs), [src/search/alternatives.rs](../../src/search/alternatives.rs), [src/search/dna.rs](../../src/search/dna.rs)
* Compare — [tests/search_paths.rs](../../tests/search_paths.rs)
* Regression — [src/search/alternatives.rs](../../src/search/alternatives.rs), [src/search/tests.rs](../../src/search/tests.rs)
* Requires [search-distinct](#search-distinct), [search-all](#search-all)
* Used by [search-presence](#search-presence), [search-prune](#search-prune)

### search-minima

Minima reports the rightmost end of every descending minimum plateau, separately per strand.

**Partial** Single-lane state relies on strictly positive owned ends. Testing a window in isolation cannot check delayed emission.

**Comparison** Inspect both neighbors of maximal flat intervals after removing rejected ends, including virtual and real ends in the same stream.

[Record](claims/search.toml#L400) · [Contract](../../docs/search.md#choosing-which-hits-to-report) · [Argument 1](../../docs/proofs/lossless-search.md#how-do-selected-hits-cross-a-seam)

* Source — [src/search/hits.rs](../../src/search/hits.rs), [src/search/batch.rs](../../src/search/batch.rs)
* Compare — [tests/search.rs](../../tests/search.rs), [tests/search_paths.rs](../../tests/search_paths.rs)
* Regression — [src/search/hits.rs](../../src/search/hits.rs), [src/search/tests.rs](../../src/search/tests.rs), [src/search/batch.rs](../../src/search/batch.rs)
* Requires [search-all](#search-all)
* Used by [cli-windows](#cli-windows), [search-restart](#search-restart)

### search-orientation

Each pattern contributes its forward lane and exactly the requested distinct reverse-complement lane. Reported pattern coordinates refer to the original.

**Partial** The graph strand contract differs for asymmetric end permissions. U and T have equal masks but distinct bytes.

**Comparison** Build reverse complements using a test table and derive expected lane multiplicity from normalized byte equality. Compare modes with independently folded and reverse-complemented queries including an identical orientation and clipped spans.

[Record](claims/search.toml#L62) · [Contract](../../docs/search.md#searching-multiple-records-and-allowing-overhangs) · [Argument 1](../../docs/proofs/lossless-search.md#which-span-pays-for-an-end)

* Source — [src/search.rs](../../src/search.rs), [src/search/dna.rs](../../src/search/dna.rs), [src/search/batch.rs](../../src/search/batch.rs)
* Compare — [tests/search.rs](../../tests/search.rs), [tests/search_paths.rs](../../tests/search_paths.rs)
* Regression — [src/search/tests.rs](../../src/search/tests.rs)
* Requires [search-equality](#search-equality)
* Used by [cli-patterns](#cli-patterns), [search-clip-trace](#search-clip-trace), [search-routes](#search-routes)

### search-prepare

Raw preparation and valid prepared records give the same normalized bytes, record boundaries and canonical runs.

**Limit** False certificates and wrong case can change results. These are caller preconditions.

**Comparison** Compare raw and independently folded, certified records with one scalar calculation per record, including uncertified N.

[Record](claims/search.toml#L95) · [Contract](../../docs/search.md#streaming-and-prepared-records)

* Source — [src/search.rs](../../src/search.rs), [src/search/prepare.rs](../../src/search/prepare.rs), [src/search/dna.rs](../../src/search/dna.rs), [src/search/batch.rs](../../src/search/batch.rs)
* Compare — [tests/search.rs](../../tests/search.rs)
* Regression — [src/search/prepare.rs](../../src/search/prepare.rs), [src/search/tests.rs](../../src/search/tests.rs)
* Requires [search-compile](#search-compile)
* Used by [cli-patterns](#cli-patterns), [search-routes](#search-routes), [search-runs](#search-runs)

### search-presence

Presence succeeds exactly when the requested selection admits a result in this record.

**Partial** Early exit commits only existence. The order of work and errors among unvisited records is not a result guarantee.

**Comparison** Compare contains and each record flag against nonemptiness of independently selected endpoints or admissible complete words. Check the two tied spans separately and vary the N limit at the first owned end of a parallel chunk.

[Record](claims/search.toml#L561) · [Contract](../../docs/search.md#streaming-and-prepared-records) · [Argument 1](../../docs/proofs/lossless-search.md#how-do-selected-hits-cross-a-seam) · [Argument 2](../../docs/proofs/lossless-search.md#when-can-a-parallel-search-stop-at-one-hit)

* Source — [src/search.rs](../../src/search.rs), [src/search/hits.rs](../../src/search/hits.rs), [src/search/batch.rs](../../src/search/batch.rs)
* Compare — [tests/search.rs](../../tests/search.rs), [tests/search_paths.rs](../../tests/search_paths.rs)
* Regression — [src/search/hits.rs](../../src/search/hits.rs), [src/search/tests.rs](../../src/search/tests.rs)
* Requires [search-restart](#search-restart), [search-leaves](#search-leaves)
* Used by [cli-totals](#cli-totals), [sdk-search](#sdk-search), [search-visitors](#search-visitors)

### search-prune

Prune suppresses descendants of just the visited suffix. Break terminates the entire alternative traversal.

**Partial** Pruning deliberately changes the enumeration. There is no guarantee that unvisited siblings are cheaper or more expensive.

**Comparison** Check the full leaves with forward scripts. For every callback remove just longer words with that suffix from the uninterrupted traversal. Compare every break with the corresponding prefix.

[Record](claims/search.toml#L702) · [Contract](../../docs/search.md#exploring-alternative-paths) · [Argument 1](../../docs/proofs/lossless-search.md#which-alternative-words-survive)

* Source — [src/search.rs](../../src/search.rs), [src/search/alternatives.rs](../../src/search/alternatives.rs)
* Compare — [tests/search_paths.rs](../../tests/search_paths.rs)
* Regression — [src/search/alternatives.rs](../../src/search/alternatives.rs), [src/search/tests.rs](../../src/search/tests.rs)
* Requires [search-leaves](#search-leaves)
* Used by [search-visitors](#search-visitors)

### search-recover

Ordinary path delivery realizes the selected end, score and pattern interval in forward target order.

**Partial** The ordinary examples replay every returned path using a subset of the ambiguity codes. The public tie rule allows multiple starts.

**Comparison** Rescore every edit on oriented literal base sets, checking consumption, coalescing and the independently selected endpoint price.

[Record](claims/search.toml#L529) · [Contract](../../docs/search.md#searching-multiple-records-and-allowing-overhangs) · [Argument 1](../../docs/proofs/lossless-search.md#which-span-pays-for-an-end)

* Source — [src/search.rs](../../src/search.rs), [src/search/dna.rs](../../src/search/dna.rs), [src/path.rs](../../src/path.rs)
* Compare — [tests/search.rs](../../tests/search.rs)
* Regression — [src/search/tests.rs](../../src/search/tests.rs)
* Requires [search-restart](#search-restart), [search-clip-trace](#search-clip-trace), [infix-start](#infix-start)
* Used by [cli-hits](#cli-hits), [search-visitors](#search-visitors)

### search-restart

Parallel collection and full-record restart preserve order, multiplicity and selection across records and buffer reuse.

**Partial** Threshold tests exercise selected partitions. They cannot establish all schedules or allocator outcomes.

**Comparison** Replay and compare the full ordered output with scalar rows, including dense results beyond the collection threshold and buffer reuse with fewer lanes.

[Record](claims/search.toml#L496) · [Contract](../../docs/search.md#streaming-and-prepared-records) · [Argument 1](../../docs/proofs/lossless-search.md#how-do-selected-hits-cross-a-seam)

* Source — [src/search/batch.rs](../../src/search/batch.rs)
* Compare — [tests/search.rs](../../tests/search.rs)
* Regression — [src/search/batch.rs](../../src/search/batch.rs), [src/search/tests.rs](../../src/search/tests.rs)
* Requires [search-minima](#search-minima), [search-best](#search-best)
* Used by [search-presence](#search-presence), [search-recover](#search-recover)

### search-routes

Scheduling by width and orientation neither drops nor duplicates a lane when group formation or optional indexing fails.

**Partial** The scalar panel sample checks observable lane results, without forcing every construction failure.

**Comparison** Build expected rows one pattern at a time, then compare all original pattern indices after panel and single-query searches.

[Record](claims/search.toml#L132) · [Contract](../../docs/search.md#searching-multiple-records-and-allowing-overhangs)

* Source — [src/search/batch.rs](../../src/search/batch.rs), [src/search/dna.rs](../../src/search/dna.rs)
* Compare — [tests/search.rs](../../tests/search.rs)
* Regression — [src/search/tests.rs](../../src/search/tests.rs)
* Requires [search-orientation](#search-orientation), [search-prepare](#search-prepare), [panel-order](#panel-order)
* Used by [sdk-search](#sdk-search), [search-runs](#search-runs)

### search-runs

Only ends with entirely clean read history can bypass ambiguity-aware scoring. Skipping the interior of a long N run preserves every admissible span.

**Partial** The literal filter argument does not establish ambiguity handling. Tied suffixes can have different N contents.

**Comparison** Compare with complete scalar rows across clean, ambiguous and long N runs. Only the exact case restricts the N fraction.

[Record](claims/search.toml#L166) · [Contract](../../docs/search.md#choosing-which-hits-to-report)

* Source — [src/search/dna.rs](../../src/search/dna.rs), [src/endpoints.rs](../../src/endpoints.rs)
* Compare — [tests/search.rs](../../tests/search.rs)
* Regression — [src/search/hits.rs](../../src/search/hits.rs), [src/search/tests.rs](../../src/search/tests.rs)
* Requires [search-prepare](#search-prepare), [search-routes](#search-routes), [ends-pair](#ends-pair)
* Used by [search-span](#search-span)

### search-span

Ordinary IUPAC modes test the chosen optimal span against the N fraction before selecting hits.

**Partial** Short tied starts and one binary32 neighbor are exercised. Long ambiguous windows still need consistent span choices between scanner and traceback.

**Comparison** For exact hits inspect the fixed span. For positive ties enumerate legal words first, rank the origins and only then test the chosen target fraction. Check both directions of disagreement.

[Record](claims/search.toml#L199) · [Contract](../../docs/search.md#choosing-which-hits-to-report) · [Argument 1](../../docs/proofs/lossless-search.md#which-ties-pass-the-n-limit)

* Source — [src/search/dna.rs](../../src/search/dna.rs), [src/search/overhang.rs](../../src/search/overhang.rs), [src/search.rs](../../src/search.rs)
* Compare — [tests/search.rs](../../tests/search.rs), [tests/search_paths.rs](../../tests/search_paths.rs)
* Regression — [src/search/tests.rs](../../src/search/tests.rs), [src/search/overhang.rs](../../src/search/overhang.rs)
* Requires [search-runs](#search-runs)
* Used by [cli-patterns](#cli-patterns), [search-chunks](#search-chunks)

### search-visitors

Public visitors observe record order on the calling thread with one End per successful record and no events after the first visitor error.

**Partial** Parallel preparation can fail before any delivery. No promise to roll back previously emitted successful events.

**Comparison** Compare each success event with independently selected scripts and record flags. Interrupt at every callback and check the entire prefix, error identity and next successful use.

[Record](claims/search.toml#L729) · [Contract](../../docs/search.md#handling-errors) · [Argument 1](../../docs/proofs/lossless-search.md#how-do-selected-hits-cross-a-seam) · [Argument 2](../../docs/proofs/lossless-search.md#which-alternative-words-survive)

* Source — [src/search.rs](../../src/search.rs), [src/search/error.rs](../../src/search/error.rs), [src/search/hits.rs](../../src/search/hits.rs)
* Compare — [tests/search.rs](../../tests/search.rs), [tests/search_paths.rs](../../tests/search_paths.rs)
* Regression — [src/search/tests.rs](../../src/search/tests.rs), [src/search/hits.rs](../../src/search/hits.rs)
* Requires [search-presence](#search-presence), [search-recover](#search-recover), [search-prune](#search-prune)
* Used by [cli-totals](#cli-totals), [sdk-search](#sdk-search)


## shortcut

[Full records](claims/shortcut.toml)

### shortcut-elementary

A global flanking script settles the optimum only when its complete price meets a lower bound on every rival class.

**Partial** A lower bound on more runs does not minimize within the single-gap class. Unresolved cases need exact search.

**Comparison** Compare forced settlements with a full scalar global recurrence and replay candidate scripts where produced.

[Record](claims/shortcut.toml#L1) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/affine-proofs.md#bounded-proof-a-lower-bound-on-competing-alignments) · [Argument 2](../../docs/proofs/affine-proofs.md#why-the-bound-holds-for-two-or-more-runs) · [Argument 3](../../docs/proofs/affine-anchors.md#check-the-scores)

* Source — [src/affine/compute/cuts.rs](../../src/affine/compute/cuts.rs), [src/affine/compute/proof.rs](../../src/affine/compute/proof.rs), [src/wavefront.rs](../../src/wavefront.rs)
* Compare — [src/affine/compute/cuts/tests.rs](../../src/affine/compute/cuts/tests.rs)
* Regression — [src/affine/grid/tests.rs](../../src/affine/grid/tests.rs)
* Requires [affine-one](#affine-one), [affine-literal](#affine-literal)
* Used by [shortcut-forecast](#shortcut-forecast), [shortcut-locked](#shortcut-locked)

### shortcut-forced

Only forced gap count, lengths and positions allow a separated script to bypass ordinary traceback.

**Partial** Outside the structural conditions, use the original path solver even if the price is known.

**Comparison** Compare accepted and declined separated scripts with scalar global scoring and replay in both directions.

[Record](claims/shortcut.toml#L133) · [Contract](../../docs/alignment.md#charging-less-per-base-for-long-gaps) · [Argument 1](../../docs/proofs/advanced-affine.md#when-the-gap-positions-are-forced)

* Source — [src/affine/compute/groups.rs](../../src/affine/compute/groups.rs), [src/affine/compute/groups/recovery.rs](../../src/affine/compute/groups/recovery.rs), [src/affine/compute/adaptive.rs](../../src/affine/compute/adaptive.rs), [src/affine/trace.rs](../../src/affine/trace.rs)
* Compare — [src/affine/compute/groups/tests.rs](../../src/affine/compute/groups/tests.rs)
* Regression — [src/affine/compute/groups/tests.rs](../../src/affine/compute/groups/tests.rs)
* Requires [shortcut-marks](#shortcut-marks), [front-leaf](#front-leaf)
* Used by [affine-optimal](#affine-optimal)

### shortcut-forecast

A weighted forecast may lower the search ceiling only when it prices a complete feasible script or inherits a certified bound.

**Partial** A witness is only an upper bound. Ordinary solver selection and work estimates are outside the correctness argument.

**Comparison** Use unrestricted scalar optima for cases where the forecast clips or the cheapest script changes shape.

[Record](claims/shortcut.toml#L240) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/advanced-affine.md#keeping-a-complete-forecast)

* Source — [src/affine/compute/adaptive.rs](../../src/affine/compute/adaptive.rs), [src/affine/compute/dense.rs](../../src/affine/compute/dense.rs), [src/affine/compute.rs](../../src/affine/compute.rs)
* Compare — [src/affine/compute/adaptive.rs](../../src/affine/compute/adaptive.rs), [src/affine/tests.rs](../../src/affine/tests.rs)
* Regression — [src/affine/compute/adaptive.rs](../../src/affine/compute/adaptive.rs)
* Requires [shortcut-elementary](#shortcut-elementary)
* Used by [cut-repair](#cut-repair), [grid-pilot](#grid-pilot), [shortcut-screen](#shortcut-screen)

### shortcut-heights

The indel frontier may conclude a hit at the first attainable gap count. Smaller or abandoned probes cannot reject a larger limit.

**Partial** The work estimate for switching to stripes does not prove exhaustion.

**Comparison** Compare repeated solves spanning frontier and stripe use with scalar global prices in the original scale.

[Record](claims/shortcut.toml#L193) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/advanced-affine.md#when-only-insertions-and-deletions-matter)

* Source — [src/affine/grid/indel.rs](../../src/affine/grid/indel.rs)
* Compare — [src/affine/grid/indel/tests.rs](../../src/affine/grid/indel/tests.rs)
* Regression — [src/affine/grid/indel/tests.rs](../../src/affine/grid/indel/tests.rs)
* Requires [shortcut-indel](#shortcut-indel)
* Used by [shortcut-indel-stripe](#shortcut-indel-stripe)

### shortcut-indel

An insertion/deletion-only problem can replace global affine price when the linear gap wins throughout the affordable domain and X≥2e.

**Partial** This reduction cannot choose a summary or a traced answer.

**Comparison** Check the reduced solve against scalar global prices with the original mismatch and both gap families.

[Record](claims/shortcut.toml#L163) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/advanced-affine.md#when-only-insertions-and-deletions-matter) · [Argument 2](../../docs/proofs/advanced-affine.md#when-one-gap-formula-suffices)

* Source — [src/affine/compute/adaptive.rs](../../src/affine/compute/adaptive.rs), [src/affine/mod.rs](../../src/affine/mod.rs), [src/affine/grid/indel.rs](../../src/affine/grid/indel.rs)
* Compare — [src/affine/compute/adaptive.rs](../../src/affine/compute/adaptive.rs), [src/affine/grid/indel/tests.rs](../../src/affine/grid/indel/tests.rs)
* Regression — [src/affine/grid/indel/tests.rs](../../src/affine/grid/indel/tests.rs)
* Requires [affine-piece](#affine-piece)
* Used by [shortcut-heights](#shortcut-heights)

### shortcut-indel-stripe

Bit-parallel indel stripes integrate the exact full prefix price after frontier handoff.

**Partial** Price-only recurrence. Tests on one machine do not establish every target's arithmetic and packing.

**Comparison** Compare forced stripe or meeting results against a full scalar global score in both directions.

[Record](claims/shortcut.toml#L219) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/advanced-affine.md#when-only-insertions-and-deletions-matter)

* Source — [src/affine/grid/indel.rs](../../src/affine/grid/indel.rs)
* Compare — [src/affine/grid/indel/tests.rs](../../src/affine/grid/indel/tests.rs)
* Regression — [src/affine/grid/indel/tests.rs](../../src/affine/grid/indel/tests.rs)
* Requires [shortcut-heights](#shortcut-heights)
* Used by [affine-optimal](#affine-optimal)

### shortcut-locked

An exact central embedding can force its displacement by showing every cheaper path must preserve one of its unique disjoint words.

**Partial** This excludes strictly cheaper rivals. No uniqueness of the winning script follows from it.

**Comparison** Check the small locked or joined result and replay against the unrestricted complete-gap optimum.

[Record](claims/shortcut.toml#L37) · [Contract](../../docs/alignment.md#charging-less-per-base-for-long-gaps) · [Argument 1](../../docs/proofs/affine-anchors.md#why-the-repeat-costs-less) · [Argument 2](../../docs/proofs/affine-anchors.md#how-many-words-can-a-cheaper-path-disrupt) · [Argument 3](../../docs/proofs/affine-anchors.md#forcing-a-displacement)

* Source — [src/affine/compute/proof.rs](../../src/affine/compute/proof.rs), [src/affine/grid.rs](../../src/affine/grid.rs)
* Compare — [src/affine/compute/cuts/tests.rs](../../src/affine/compute/cuts/tests.rs)
* Regression — [src/affine/grid/tests.rs](../../src/affine/grid/tests.rs), [src/affine/compute/groups/tests.rs](../../src/affine/compute/groups/tests.rs)
* Requires [shortcut-elementary](#shortcut-elementary)
* Used by [cut-contact](#cut-contact)

### shortcut-marks

Long-symbol counts and absent overlapping words conservatively bound how many marked positions can match.

**Partial** Checks sample collisions and refunds. Other word lengths or overlapping counts require a fresh interruption bound.

**Comparison** Check both symbol and window probes against the unrestricted scalar price after interrupted or colliding runs.

[Record](claims/shortcut.toml#L101) · [Contract](../../docs/alignment.md#charging-less-per-base-for-long-gaps) · [Argument 1](../../docs/proofs/advanced-affine.md#where-the-marks-come-from)

* Source — [src/affine/compute/groups.rs](../../src/affine/compute/groups.rs), [src/affine/grid/missing.rs](../../src/affine/grid/missing.rs)
* Compare — [src/affine/compute/groups/tests.rs](../../src/affine/compute/groups/tests.rs)
* Regression — [src/affine/compute/groups/tests.rs](../../src/affine/compute/groups/tests.rs)
* Requires [shortcut-premiums](#shortcut-premiums)
* Used by [shortcut-forced](#shortcut-forced)

### shortcut-premiums

Separated marked groups may force distinct opening premiums beyond mandatory drift.

**Partial** The rolling proof provides no gap positions. A failure to exclude a cheaper price cannot reject the request.

**Comparison** Compare marked-group decisions with unrestricted scalar global prices when gaps can share or separate openings.

[Record](claims/shortcut.toml#L67) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/advanced-affine.md#charging-separate-openings)

* Source — [src/affine/compute/groups.rs](../../src/affine/compute/groups.rs), [src/affine/compute/adaptive.rs](../../src/affine/compute/adaptive.rs)
* Compare — [src/affine/compute/groups/tests.rs](../../src/affine/compute/groups/tests.rs)
* Regression — [src/affine/compute/groups/tests.rs](../../src/affine/compute/groups/tests.rs), [src/affine/compute/proof.rs](../../src/affine/compute/proof.rs)
* Requires [affine-drift](#affine-drift)
* Used by [shortcut-marks](#shortcut-marks)

### shortcut-screen

A global unit-distance miss can certify a weighted cutoff miss only at a bound implied by the weighted budget.

**Partial** This branch trusts the unit dependency's bounded contract. Witness length or skipped work cannot certify a weighted optimum.

**Comparison** Use scalar affine scores at tight limits without applying the unit-cost screen.

[Record](claims/shortcut.toml#L269) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/advanced-affine.md#rejecting-an-affine-cutoff-with-unit-edits) · [Argument 2](../../docs/proofs/advanced-affine.md#when-to-ask-the-unit-question)

* Source — [src/affine/compute/adaptive.rs](../../src/affine/compute/adaptive.rs), [src/affine/compute/dense.rs](../../src/affine/compute/dense.rs), [src/affine/compute.rs](../../src/affine/compute.rs), [Cargo.toml](../../Cargo.toml)
* Compare — [src/affine/compute/cuts/tests.rs](../../src/affine/compute/cuts/tests.rs), [src/affine/tests.rs](../../src/affine/tests.rs)
* Regression — [src/affine/compute/adaptive.rs](../../src/affine/compute/adaptive.rs)
* Requires [shortcut-forecast](#shortcut-forecast), [unit-backend](#unit-backend)
* Used by [shortcut-trial](#shortcut-trial)

### shortcut-trial

Only complete weighted exhaustion at the active caller limit or an independently justified bound may terminate a failed adaptive trial.

**Partial** Timing heuristics can change which trial runs. The unknown branch still needs a full exact route.

**Comparison** Compare the settled call at consecutive bounds with the scalar global price and replayed script.

[Record](claims/shortcut.toml#L299) · [Contract](../../docs/alignment.md#affine-gap-penalties) · [Argument 1](../../docs/proofs/advanced-affine.md#finishing-a-bounded-trial)

* Source — [src/affine/compute/adaptive.rs](../../src/affine/compute/adaptive.rs), [src/affine/grid/missing.rs](../../src/affine/grid/missing.rs), [src/affine/compute/cuts.rs](../../src/affine/compute/cuts.rs)
* Compare — [src/affine/compute/cuts/tests.rs](../../src/affine/compute/cuts/tests.rs)
* Regression — [src/affine/compute/adaptive.rs](../../src/affine/compute/adaptive.rs), [src/affine/grid/tests.rs](../../src/affine/grid/tests.rs)
* Requires [shortcut-screen](#shortcut-screen), [front-events](#front-events), [front-rings](#front-rings)
* Used by [affine-optimal](#affine-optimal)


## strand

[Full records](claims/strand.toml)

### strand-allowances

Reverse overlap exchanges the two original query allowances. Equal bytes justify one solve only when the oriented requests also agree.

**Partial** Shared evaluation must be reconsidered for any new orientation-dependent input or objective.

**Comparison** Form reverse query limits independently and solve each oriented request on tiny raw paths before comparing the wrapper.

[Record](claims/strand.toml#L28) · [Contract](../../docs/graph.md#select-a-dna-query-strand) · [Argument 1](../../docs/proofs/graph-alignment.md#which-query-strand-wins)

* Source — [src/graph/strand.rs](../../src/graph/strand.rs), [src/graph/batch/strands.rs](../../src/graph/batch/strands.rs)
* Compare — [src/graph/tests/strands.rs](../../src/graph/tests/strands.rs)
* Regression — [tests/graph_strands.rs](../../tests/graph_strands.rs)
* Requires [strand-dna](#strand-dna), [region-axes](#region-axes)
* Used by [evidence-capture](#evidence-capture), [python-strand](#python-strand), [sdk-strand](#sdk-strand), [strand-choice](#strand-choice), [strand-errors](#strand-errors)

### strand-choice

Score and path choose the same optimal orientation, with forward first on every tie.

**Partial** No confidence estimate follows from this comparison. Exhaustive scripts cover only tiny inputs.

**Comparison** Solve both orientations independently using exhaustive scripts or a whole-gap matrix, then reduce using the requested objective.

[Record](claims/strand.toml#L56) · [Contract](../../docs/graph.md#select-a-dna-query-strand) · [Argument 1](../../docs/proofs/graph-alignment.md#which-query-strand-wins)

* Source — [src/graph/strand.rs](../../src/graph/strand.rs), [src/graph/batch/strands.rs](../../src/graph/batch/strands.rs)
* Compare — [src/graph/tests/strands.rs](../../src/graph/tests/strands.rs)
* Regression — [tests/graph_limits.rs](../../tests/graph_limits.rs), [tests/graph_strands.rs](../../tests/graph_strands.rs)
* Requires [strand-allowances](#strand-allowances), [graph-canonical](#graph-canonical), [region-replay](#region-replay), [region-fallback](#region-fallback)
* Used by [batch-order](#batch-order), [evidence-capture](#evidence-capture), [python-strand](#python-strand), [sdk-strand](#sdk-strand), [strand-range](#strand-range), [walk-choice](#walk-choice)

### strand-dna

Reverse and both validate the full original read as case-preserving IUPAC DNA. Forward alone accepts arbitrary literal bytes.

**Partial** Cross-check non-ASCII bytes and first-error offsets in every binding after changes to the shared complement table.

**Comparison** Compare with an independent complement table, then check both orientations on sparse graphs. The byte sweep includes invalid values.

[Record](claims/strand.toml#L1) · [Contract](../../docs/graph.md#select-a-dna-query-strand) · [Argument 1](../../docs/proofs/graph-alignment.md#which-query-strand-wins)

* Source — [src/graph/strand.rs](../../src/graph/strand.rs), [src/search/dna.rs](../../src/search/dna.rs)
* Compare — [tests/graph_strands.rs](../../tests/graph_strands.rs), [src/graph/tests/strands.rs](../../src/graph/tests/strands.rs)
* Regression — [tests/graph_limits.rs](../../tests/graph_limits.rs)
* Used by [strand-allowances](#strand-allowances)

### strand-errors

An error from either required solve cannot be hidden by a hit on the other strand.

**Partial** Sampled refusals leave allocator and runtime failures outside checked reservations unresolved.

[Record](claims/strand.toml#L88) · [Contract](../../docs/graph.md#select-a-dna-query-strand) · [Argument 1](../../docs/proofs/graph-alignment.md#which-query-strand-wins)

* Source — [src/graph/strand.rs](../../src/graph/strand.rs), [src/graph/batch.rs](../../src/graph/batch.rs), [src/graph/batch/strands.rs](../../src/graph/batch/strands.rs)
* Regression — [tests/graph_strands.rs](../../tests/graph_strands.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Requires [strand-allowances](#strand-allowances), [graph-overflow](#graph-overflow)
* Used by [batch-request](#batch-request), [cli-graph-errors](#cli-graph-errors), [evidence-capture](#evidence-capture), [python-strand](#python-strand), [sdk-strand](#sdk-strand), [strand-range](#strand-range), [walk-trial](#walk-trial)

### strand-range

A stranded placement preserves the oriented script and maps the charged query range exactly once into the original input.

**Partial** A pair of consistent intervals alone does not validate the charged script or its price.

**Comparison** Recover on oriented bytes and compute the original half-open interval using the input length in the test.

[Record](claims/strand.toml#L112) · [Contract](../../docs/graph.md#select-a-dna-query-strand) · [Argument 1](../../docs/proofs/graph-alignment.md#which-query-strand-wins)

* Source — [src/graph/strand.rs](../../src/graph/strand.rs), [src/search.rs](../../src/search.rs), [src/graph/batch/strands.rs](../../src/graph/batch/strands.rs)
* Compare — [src/graph/tests/strands.rs](../../src/graph/tests/strands.rs)
* Regression — [tests/graph_limits.rs](../../tests/graph_limits.rs), [tests/graph_strands.rs](../../tests/graph_strands.rs)
* Requires [strand-choice](#strand-choice), [strand-errors](#strand-errors)
* Used by [cli-graph-rows](#cli-graph-rows), [evidence-capture](#evidence-capture), [python-strand](#python-strand), [sdk-strand](#sdk-strand), [walk-choice](#walk-choice), [wire-replay](#wire-replay)


## strip

[Full records](claims/strip.toml)

### strip-blocks

At least n minus floor(k/2) of the first n disjoint nine-byte blocks end in an exact eight-byte graph word on every placement through price k.

**Partial** These cases sample gap lengths, block counts and tariff limits. A smaller opening or mismatch needs a different bound.

**Comparison** Compare to all ranks with wide prices, require a successful standalone trial through its limit and count intact blocks on a literal example.

[Record](claims/strip.toml#L152) · [Contract](../../docs/graph.md#choose-a-gap-penalty) · [Argument 1](../../docs/proofs/graph-alignment.md#how-can-words-cover-every-free-start)

* Source — [src/graph/strip/seed.rs](../../src/graph/strip/seed.rs)
* Compare — [src/graph/strip/seed/tests.rs](../../src/graph/strip/seed/tests.rs)
* Regression — [src/graph/strip/seed/tests.rs](../../src/graph/strip/seed/tests.rs)
* Requires [graph-tariffs](#graph-tariffs), [graph-cuts](#graph-cuts), [strip-width](#strip-width)
* Used by [strip-hull](#strip-hull)

### strip-border

Every live pair and deletion has all of its admissible parents even when the rank span shifts between strips.

**Partial** Check moving borders with arbitrary incoming order, a missing parent tile and literal zero padding together.

**Comparison** Compare shifted tiles with a scalar scatter using the same mask and compare final walks with wide recovery.

[Record](claims/strip.toml#L57) · [Contract](../../docs/graph.md#choose-what-to-align) · [Argument 1](../../docs/proofs/graph-alignment.md#which-cells-can-a-narrow-trial-skip)

* Source — [src/graph/strip.rs](../../src/graph/strip.rs), [src/graph/strip/kernel.rs](../../src/graph/strip/kernel.rs)
* Compare — [src/graph/strip/tests.rs](../../src/graph/strip/tests.rs)
* Regression — [src/graph/tests/mod.rs](../../src/graph/tests/mod.rs), [tests/graph_limits.rs](../../tests/graph_limits.rs)
* Requires [graph-cuts](#graph-cuts), [strip-renewal](#strip-renewal)
* Used by [region-overlap](#region-overlap), [strip-hit](#strip-hit), [strip-hull](#strip-hull), [strip-progress](#strip-progress), [strip-retire](#strip-retire)

### strip-hit

An accepted compact optimum decides the public cutoff in original units. Absence of a cheap finish across the whole trial says only to continue.

**Partial** Check refusals that happen after a competitive partial answer has been seen.

**Comparison** Filter the wide optimum at the public cutoff and compare both score and path through lane-width changes.

[Record](claims/strip.toml#L373) · [Contract](../../docs/graph.md#read-the-result) · [Argument 1](../../docs/proofs/graph-alignment.md#what-a-failed-trial-means) · [Argument 2](../../docs/proofs/graph-alignment.md#how-does-a-shorter-refill-recover-the-same-walk)

* Source — [src/graph/strip.rs](../../src/graph/strip.rs), [src/graph/strip/seed.rs](../../src/graph/strip/seed.rs), [src/graph/strip/score.rs](../../src/graph/strip/score.rs), [src/graph/adaptive.rs](../../src/graph/adaptive.rs), [src/graph/scalar.rs](../../src/graph/scalar.rs)
* Compare — [src/graph/strip/tests.rs](../../src/graph/strip/tests.rs)
* Regression — [tests/graph_limits.rs](../../tests/graph_limits.rs)
* Requires [strip-retire](#strip-retire), [strip-border](#strip-border), [graph-end](#graph-end), [strip-merge](#strip-merge)
* Used by [strip-replay](#strip-replay), [strip-retry](#strip-retry)

### strip-hull

Every affordable infix placement has a supporting window whose mark interval includes all its cuts, even when another copy supplies more hits.

**Partial** Ties, extreme widths and several simultaneous repeats are sampled. Check all integer endpoints when changing rank or query limits.

**Comparison** Check all cuts of constructed insertion and deletion scripts on an explicit bypass. Compare all reported fields to a wide recovery at a different spacing.

[Record](claims/strip.toml#L209) · [Contract](../../docs/graph.md#choose-what-to-align) · [Argument 1](../../docs/proofs/graph-alignment.md#how-can-words-cover-every-free-start)

* Source — [src/graph/strip/seed.rs](../../src/graph/strip/seed.rs), [src/graph/strip/envelope.rs](../../src/graph/strip/envelope.rs)
* Compare — [src/graph/strip/seed/tests.rs](../../src/graph/strip/seed/tests.rs)
* Regression — [src/graph/strip/seed/tests.rs](../../src/graph/strip/seed/tests.rs)
* Requires [strip-blocks](#strip-blocks), [strip-words](#strip-words), [strip-border](#strip-border)
* Used by [strip-index](#strip-index), [strip-retire](#strip-retire), [strip-split](#strip-split)

### strip-index

Indexing graph occurrences once per batch preserves the multiset of word hits whenever both lookups complete.

**Partial** The standard synchronization primitive and indexed parallel join are trusted. A failed lookup may choose a different exact route.

**Comparison** Compare each batch slot with independent scalar calls on alternating snapshots and compare the rank bounds of both lookups directly. The graph enumerator is shared.

[Record](claims/strip.toml#L307) · [Contract](../../docs/graph.md#align-independent-reads-in-order) · [Argument 1](../../docs/proofs/graph-alignment.md#sharing-graph-words)

* Source — [src/graph/strip/seed/index.rs](../../src/graph/strip/seed/index.rs), [src/graph/strip/seed.rs](../../src/graph/strip/seed.rs), [src/graph/batch.rs](../../src/graph/batch.rs)
* Compare — [tests/graph_batch.rs](../../tests/graph_batch.rs), [src/graph/strip/seed/tests.rs](../../src/graph/strip/seed/tests.rs)
* Regression — [src/graph/strip/seed/tests.rs](../../src/graph/strip/seed/tests.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Requires [strip-words](#strip-words), [strip-hull](#strip-hull)
* Used by [batch-request](#batch-request), [strip-split](#strip-split)

### strip-mask

The rank envelope contains every cut of every global or prefix walk costing at most the trial limit, including cuts inside gaps.

**Partial** Check rounding and machine bounds over long spans. Cheap fields with no qualifying continuation may disappear.

**Comparison** Enumerate raw paths and charge unavoidable length differences on either side of each possible cut.

[Record](claims/strip.toml#L88) · [Contract](../../docs/graph.md#choose-what-to-align) · [Argument 1](../../docs/proofs/graph-alignment.md#which-cells-can-a-narrow-trial-skip)

* Source — [src/graph/strip/envelope.rs](../../src/graph/strip/envelope.rs), [src/graph/scalar.rs](../../src/graph/scalar.rs), [src/graph/strip.rs](../../src/graph/strip.rs)
* Compare — [src/graph/strip/tests.rs](../../src/graph/strip/tests.rs)
* Regression — [src/graph/strip/tests.rs](../../src/graph/strip/tests.rs), [tests/graph_limits.rs](../../tests/graph_limits.rs)
* Requires [graph-tariffs](#graph-tariffs), [graph-dag](#graph-dag)
* Used by [strip-progress](#strip-progress), [strip-retire](#strip-retire)

### strip-merge

A split infix trial compares complete final rows by price and stable end ID, recovers at most one path and discards the trial on any computation failure.

**Partial** Tests sample the two outcomes of either region and allocator failure. Recheck the distinction between a missing candidate and an incomplete fill.

**Comparison** Force both lookup orders, compare the restricted and automatic results to wide recovery at the cutoff and compare ordered batch slots with independent workers.

[Record](claims/strip.toml#L265) · [Contract](../../docs/graph.md#read-the-result) · [Argument 1](../../docs/proofs/graph-alignment.md#how-can-two-distant-placements-compete) · [Argument 2](../../docs/proofs/graph-alignment.md#bounding-pending-paths)

* Source — [src/graph/strip/seed.rs](../../src/graph/strip/seed.rs), [src/graph/strip.rs](../../src/graph/strip.rs), [src/graph/strip/score.rs](../../src/graph/strip/score.rs), [src/graph/dag.rs](../../src/graph/dag.rs), [src/graph/scalar.rs](../../src/graph/scalar.rs), [src/graph/trace.rs](../../src/graph/trace.rs)
* Compare — [src/graph/strip/seed/tests.rs](../../src/graph/strip/seed/tests.rs), [src/graph/strip/score.rs](../../src/graph/strip/score.rs), [tests/graph_batch.rs](../../tests/graph_batch.rs)
* Regression — [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Requires [strip-split](#strip-split), [strip-retire](#strip-retire), [graph-end](#graph-end), [strip-storage](#strip-storage)
* Used by [batch-window](#batch-window), [strip-hit](#strip-hit)

### strip-progress

Narrowing the next global strip from the saved minimum at each surviving rank keeps every route within the trial limit.

**Partial** Cut enumeration is finite. Inspect the relation between the saved H and every gap field after changes to clipping or border publication.

**Comparison** Take cuts on raw paths, charge the unavoidable difference on each portion and require inclusion even with a single viable border field. Compare refills with wide recovery.

[Record](claims/strip.toml#L119) · [Contract](../../docs/graph.md#reuse-a-worker) · [Argument 1](../../docs/proofs/graph-alignment.md#how-far-can-the-next-strip-move)

* Source — [src/graph/strip/progress.rs](../../src/graph/strip/progress.rs), [src/graph/strip/envelope.rs](../../src/graph/strip/envelope.rs), [src/graph/strip.rs](../../src/graph/strip.rs), [src/graph/strip/score.rs](../../src/graph/strip/score.rs)
* Compare — [src/graph/strip/tests.rs](../../src/graph/strip/tests.rs)
* Regression — [src/graph/strip/tests.rs](../../src/graph/strip/tests.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Requires [strip-mask](#strip-mask), [strip-border](#strip-border)
* Used by [strip-retire](#strip-retire)

### strip-renewal

Scanning raw insertions then admitting openings from the previous completed minimum restores each paid line, including a loser.

**Partial** A four-byte crossover at a register or slab boundary tests both orders. Inspect lowered shifts and every carry after changing vector code.

**Comparison** Compare all five fields with query-major scatter over raw outgoing arcs, including the losing insertion line.

[Record](claims/strip.toml#L31) · [Contract](../../docs/graph.md#choose-a-gap-penalty) · [Argument 1](../../docs/proofs/graph-alignment.md#how-simd-strips-reproduce-the-table)

* Source — [src/graph/strip/kernel.rs](../../src/graph/strip/kernel.rs)
* Compare — [src/graph/strip/tests.rs](../../src/graph/strip/tests.rs)
* Regression — [src/graph/strip/tests.rs](../../src/graph/strip/tests.rs), [tests/graph_limits.rs](../../tests/graph_limits.rs)
* Requires [strip-width](#strip-width)
* Used by [strip-border](#strip-border)

### strip-replay

Replaying earlier compact slabs reproduces every field needed for the preferred walk, including tied losing lines.

**Partial** Check the actual saved and scratch offsets, row handed off at each seam and reversal of the run list when the layout changes.

**Comparison** Use fixed-stride wide recovery and forced wide runs as controls across multiple slab spacings and paid gaps.

[Record](claims/strip.toml#L459) · [Contract](../../docs/graph.md#read-the-result) · [Argument 1](../../docs/proofs/graph-alignment.md#how-simd-strips-reproduce-the-table) · [Argument 2](../../docs/proofs/graph-alignment.md#how-does-a-shorter-refill-recover-the-same-walk)

* Source — [src/graph/strip.rs](../../src/graph/strip.rs), [src/graph/trace.rs](../../src/graph/trace.rs)
* Compare — [src/graph/strip/tests.rs](../../src/graph/strip/tests.rs), [src/graph/tests/adaptive.rs](../../src/graph/tests/adaptive.rs)
* Regression — [tests/graph_limits.rs](../../tests/graph_limits.rs), [src/graph/strip/tests.rs](../../src/graph/strip/tests.rs), [src/graph/tests/differential.rs](../../src/graph/tests/differential.rs)
* Requires [strip-hit](#strip-hit), [graph-feasible](#graph-feasible)
* Used by [graph-canonical](#graph-canonical)

### strip-retire

A score can reuse a tile and its previous border only after every possible reader has finished.

**Partial** Test new graph constructors for reach maintenance and compare full-width and ring terminal reductions.

**Comparison** Compare circular storage with retained whole strips, including the last consumer of an old rank. Both use the same lane kernel.

[Record](claims/strip.toml#L339) · [Contract](../../docs/graph.md#reuse-a-worker) · [Argument 1](../../docs/proofs/graph-alignment.md#how-much-space-does-a-score-need)

* Source — [src/graph/strip/score.rs](../../src/graph/strip/score.rs), [src/graph/dag.rs](../../src/graph/dag.rs)
* Compare — [src/graph/strip/score.rs](../../src/graph/strip/score.rs)
* Regression — [tests/graph_limits.rs](../../tests/graph_limits.rs), [src/graph/strip/score.rs](../../src/graph/strip/score.rs), [src/graph/tests/scoring.rs](../../src/graph/tests/scoring.rs)
* Requires [strip-border](#strip-border), [strip-mask](#strip-mask), [strip-progress](#strip-progress), [strip-hull](#strip-hull)
* Used by [region-lanes](#region-lanes), [strip-hit](#strip-hit), [strip-merge](#strip-merge)

### strip-retry

A speculative failure can only trigger another trial or the original wide computation, without narrowing the caller's request.

**Partial** Route coverage is finite. Changing a forecast must leave every refusal path exact.

**Comparison** Compare both choices with a forced wide placement at the original cutoff. Include a shifted repeat that defeats the estimate and substitutions that disrupt every word.

[Record](claims/strip.toml#L407) · [Contract](../../docs/graph.md#reuse-a-worker) · [Argument 1](../../docs/proofs/graph-alignment.md#one-narrow-trial-after-a-wavefront) · [Argument 2](../../docs/proofs/graph-alignment.md#when-is-it-worth-trying-the-table) · [Argument 3](../../docs/proofs/graph-alignment.md#what-a-failed-trial-means)

* Source — [src/graph/strip.rs](../../src/graph/strip.rs), [src/graph/strip/envelope.rs](../../src/graph/strip/envelope.rs), [src/graph/strip/seed.rs](../../src/graph/strip/seed.rs), [src/graph/adaptive.rs](../../src/graph/adaptive.rs)
* Compare — [src/graph/strip/tests.rs](../../src/graph/strip/tests.rs), [src/graph/strip/seed/tests.rs](../../src/graph/strip/seed/tests.rs)
* Regression — [tests/graph_limits.rs](../../tests/graph_limits.rs), [src/graph/tests/adaptive.rs](../../src/graph/tests/adaptive.rs), [src/graph/strip/tests.rs](../../src/graph/strip/tests.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Requires [strip-hit](#strip-hit), [strip-storage](#strip-storage), [graph-wide](#graph-wide)
* Used by [wave-restart](#wave-restart)

### strip-split

When an infix trial leaves a gap between regions, each affordable script fits wholly on one side and the noninitial strip ranges are disjoint.

**Partial** Subset enumeration uses five postings. Inspect the inclusive endpoints, clipping and integer headroom at maximum widths separately.

**Comparison** Enumerate every subset of a small posting list, including duplicates. Compare an automatic placement and a forced trial with wide traceback across a jump.

[Record](claims/strip.toml#L237) · [Contract](../../docs/graph.md#choose-what-to-align) · [Argument 1](../../docs/proofs/graph-alignment.md#how-can-two-distant-placements-compete)

* Source — [src/graph/strip/seed.rs](../../src/graph/strip/seed.rs), [src/graph/strip/envelope.rs](../../src/graph/strip/envelope.rs), [src/graph/strip.rs](../../src/graph/strip.rs)
* Compare — [src/graph/strip/seed/tests.rs](../../src/graph/strip/seed/tests.rs)
* Regression — [src/graph/strip/seed/tests.rs](../../src/graph/strip/seed/tests.rs)
* Requires [strip-hull](#strip-hull), [strip-index](#strip-index)
* Used by [strip-merge](#strip-merge)

### strip-storage

Changing lane width or declining a packed reservation must leave the next exact attempt with valid, freshly initialized storage.

**Partial** Reservation failures are sampled. Platform allocation limits and third-party casts remain assumptions.

[Record](claims/strip.toml#L499) · [Contract](../../docs/graph.md#reuse-a-worker) · [Argument 1](../../docs/proofs/graph-alignment.md#how-much-space-does-a-score-need) · [Argument 2](../../docs/proofs/graph-alignment.md#how-does-a-shorter-refill-recover-the-same-walk)

* Source — [src/graph/strip.rs](../../src/graph/strip.rs), [src/graph/adaptive.rs](../../src/graph/adaptive.rs)
* Regression — [tests/graph_limits.rs](../../tests/graph_limits.rs), [src/graph/strip/tests.rs](../../src/graph/strip/tests.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Requires [graph-allocation](#graph-allocation)
* Used by [region-replay](#region-replay), [strip-merge](#strip-merge), [strip-retry](#strip-retry)

### strip-width

Saturation cannot create an accepted cheap graph price after subtracting an insertion bias.

**Partial** Check the saturating shifts on each supported vector backend and at the largest admissible slope.

**Comparison** Scatter u128 prices through outgoing edges and compare each live field below the strict ceiling. The mask is shared.

[Record](claims/strip.toml#L1) · [Contract](../../docs/graph.md#choose-a-gap-penalty) · [Argument 1](../../docs/proofs/graph-alignment.md#how-simd-strips-reproduce-the-table)

* Source — [src/graph/strip.rs](../../src/graph/strip.rs), [src/graph/strip/kernel.rs](../../src/graph/strip/kernel.rs)
* Compare — [src/graph/strip/tests.rs](../../src/graph/strip/tests.rs)
* Regression — [src/graph/tests/differential.rs](../../src/graph/tests/differential.rs), [tests/graph_limits.rs](../../tests/graph_limits.rs)
* Requires [graph-tariffs](#graph-tariffs)
* Used by [strip-blocks](#strip-blocks), [strip-renewal](#strip-renewal)

### strip-words

A complete scan offers every eight-byte graph spelling at its last rank and returns the shortest complete graph length.

**Partial** Path enumeration bypasses the visit budget to inspect all spellings. Exhaustion, capacity and hash collisions have separate examples.

**Comparison** Enumerate complete raw paths on padded small DAGs, deduplicate eight-ID windows and compare the entire multiset of hit positions and the shortest length.

[Record](claims/strip.toml#L178) · [Contract](../../docs/graph.md#prepare-two-alternatives) · [Argument 1](../../docs/proofs/graph-alignment.md#how-can-words-cover-every-free-start)

* Source — [src/graph/strip/seed.rs](../../src/graph/strip/seed.rs), [src/graph/dag.rs](../../src/graph/dag.rs)
* Compare — [src/graph/strip/seed/tests.rs](../../src/graph/strip/seed/tests.rs)
* Regression — [src/graph/strip/seed/tests.rs](../../src/graph/strip/seed/tests.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Requires [graph-dag](#graph-dag), [graph-allocation](#graph-allocation)
* Used by [strip-hull](#strip-hull), [strip-index](#strip-index)


## support

[Full records](claims/support.toml)

### support-atomic

An observation or merge either commits all increments or leaves every counter unchanged.

**Partial** This invariant depends on acyclicity and one winner per read. The table cannot detect duplicate submissions.

[Record](claims/support.toml#L128) · [Contract](../../docs/graph.md#count-support-on-a-fixed-graph) · [Argument 1](../../docs/proofs/graph-alignment.md#count-one-placement-per-read)

* Source — [src/graph/support.rs](../../src/graph/support.rs), [src/graph/support/table.rs](../../src/graph/support/table.rs)
* Regression — [src/graph/support/table.rs](../../src/graph/support/table.rs), [tests/graph_support.rs](../../tests/graph_support.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Requires [support-counts](#support-counts)
* Used by [report-python-support](#report-python-support), [report-sdk-support](#report-sdk-support), [support-prefix](#support-prefix)

### support-counts

An accepted read contributes one event per charged vertex and one traversal per consecutive pair of charged IDs.

**Partial** The aggregate loses read identity and the correlation of separated choices. Summing marginal counts cannot reconstruct read paths.

**Comparison** Expand columns independently, zip the non-insertions with IDs and count adjacent pairs from walk windows. The input placements are shared.

[Record](claims/support.toml#L99) · [Contract](../../docs/graph.md#count-support-on-a-fixed-graph) · [Argument 1](../../docs/proofs/graph-alignment.md#count-one-placement-per-read)

* Source — [src/graph/support/table.rs](../../src/graph/support/table.rs), [src/graph/support.rs](../../src/graph/support.rs)
* Compare — [tests/graph_support.rs](../../tests/graph_support.rs)
* Regression — [tests/graph_support.rs](../../tests/graph_support.rs)
* Requires [support-filter](#support-filter), [support-replay](#support-replay)
* Used by [report-counts](#report-counts), [support-atomic](#support-atomic)

### support-filter

Each observation contributes once to reads and exactly one of misses, unpaired hits, exclusions or accepted placements.

**Partial** Canonical votes can reflect deterministic tie choices. No filter measures a probability or resolves different histories on one walk.

**Comparison** Independently partition selected placements and interpret the runs. Separate strand calls and a witness score comparison share the underlying Rust solvers.

[Record](claims/support.toml#L35) · [Contract](../../docs/graph.md#count-support-on-a-fixed-graph) · [Argument 1](../../docs/proofs/graph-alignment.md#count-one-placement-per-read)

* Source — [src/graph/support.rs](../../src/graph/support.rs), [src/graph/support/table.rs](../../src/graph/support/table.rs)
* Compare — [tests/graph_support.rs](../../tests/graph_support.rs)
* Regression — [tests/graph_support.rs](../../tests/graph_support.rs)
* Requires [support-target](#support-target), [evidence-outcomes](#evidence-outcomes), [walk-choice](#walk-choice)
* Used by [support-counts](#support-counts)

### support-prefix

Integrated counting chooses only the requested evidence and commits the ordered valid prefix with the failure index relative to this call.

**Partial** An input iterator can already have been pulled through the buffered group when an alignment fails. The prefix describes updates, not the input cursor.

**Comparison** Compare integrated calls against checked scalar observations and a separate column interpreter. All call the same aligner.

[Record](claims/support.toml#L154) · [Contract](../../docs/graph.md#count-support-on-a-fixed-graph) · [Argument 1](../../docs/proofs/graph-alignment.md#count-one-placement-per-read) · [Argument 2](../../docs/proofs/graph-alignment.md#ordered-queries-on-a-fixed-graph)

* Source — [src/graph/support.rs](../../src/graph/support.rs), [src/graph/support/table.rs](../../src/graph/support/table.rs), [src/graph/batch/alternatives.rs](../../src/graph/batch/alternatives.rs), [src/graph/batch/evidence.rs](../../src/graph/batch/evidence.rs), [src/graph/batch/strands.rs](../../src/graph/batch/strands.rs)
* Compare — [tests/graph_support.rs](../../tests/graph_support.rs)
* Regression — [tests/graph_support.rs](../../tests/graph_support.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Requires [support-atomic](#support-atomic), [walk-window](#walk-window), [evidence-order](#evidence-order)
* Used by [report-delivery](#report-delivery), [report-python-support](#report-python-support), [report-sdk-support](#report-sdk-support)

### support-replay

Caller-supplied placements and evidence must agree with the policy, query, graph, each other and the charged edits before any count changes.

**Partial** Arbitrary evidence from another request may be structurally indistinguishable. Use direct alignment to bind the solve to the observation.

[Record](claims/support.toml#L65) · [Contract](../../docs/graph.md#count-support-on-a-fixed-graph) · [Argument 1](../../docs/proofs/graph-alignment.md#count-one-placement-per-read) · [Argument 2](../../docs/proofs/graph-alignment.md#validate-a-walk-before-formatting-it)

* Source — [src/graph/support.rs](../../src/graph/support.rs), [src/graph/io/replay.rs](../../src/graph/io/replay.rs), [src/graph/support/table.rs](../../src/graph/support/table.rs), [src/graph/strand.rs](../../src/graph/strand.rs)
* Regression — [tests/graph_support.rs](../../tests/graph_support.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Requires [support-target](#support-target), [wire-replay](#wire-replay), [evidence-outcomes](#evidence-outcomes), [walk-choice](#walk-choice)
* Used by [report-python-support](#report-python-support), [report-sdk-support](#report-sdk-support), [support-counts](#support-counts)

### support-target

One table on one immutable graph exports each real byte and directed byte edge exactly once in stable ID order, including zeros.

**Partial** DAG identity is by instance. The caller must keep the handle stable and start a new table for a different target.

[Record](claims/support.toml#L1) · [Contract](../../docs/graph.md#count-support-on-a-fixed-graph) · [Argument 1](../../docs/proofs/graph-alignment.md#count-one-placement-per-read)

* Source — [src/graph/support.rs](../../src/graph/support.rs), [src/graph/support/table.rs](../../src/graph/support/table.rs)
* Regression — [tests/graph_support.rs](../../tests/graph_support.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Requires [graph-dag](#graph-dag)
* Used by [support-filter](#support-filter), [support-replay](#support-replay)


## unit

[Full records](claims/unit.toml)

### unit-backend

Global restarts preserve the trimmed problem, inclusive bound and exact error distinction across the backend boundary.

**Partial** This checks the caller and locked inputs. The external solver, target-specific SIMD and alternative resolutions by downstream builds require separate review.

**Comparison** Count unmatched marker bytes on large pairs and replay returned paths in both directions on reused workers.

[Record](claims/unit.toml#L255) · [Contract](../../docs/alignment.md#comparing-a-read-with-a-reference) · [Argument 1](../../docs/proofs/algorithm-selection.md#when-an-early-density-estimate-was-optimistic) · [Argument 2](../../docs/proofs/exact-corridors.md#why-checking-the-first-exit-suffices) · [Argument 3](../../docs/proofs/exact-corridors.md#which-ties-must-survive) · [Argument 4](../../docs/proofs/exact-corridors.md#how-much-must-the-rest-of-a-path-cost)

* Source — [src/global.rs](../../src/global.rs), [src/alignment.rs](../../src/alignment.rs), [src/path.rs](../../src/path.rs), [Cargo.toml](../../Cargo.toml), [Cargo.lock](../../Cargo.lock)
* Compare — [src/tests.rs](../../src/tests.rs)
* Regression — [src/global.rs](../../src/global.rs), [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Requires [unit-handoff](#unit-handoff)
* Used by [partition-certify](#partition-certify), [shortcut-screen](#shortcut-screen), [unit-diagonal](#unit-diagonal), [unit-distance](#unit-distance)

### unit-band

Pruning a unit front retains every diagonal still able to reach an eligible end at or below the inclusive limit.

**Partial** The coordinate test exercises arithmetic without giant allocations. Verify stale right guards when narrowing a reused row.

**Comparison** Use unbanded scalar distances for rows crossing the initial and expanded width bounds.

[Record](claims/unit.toml#L123) · [Contract](../../docs/alignment.md#choose-a-function) · [Argument 1](../../docs/proofs/algorithm-selection.md#which-solver-should-try-the-displaced-diagonals) · [Argument 2](../../docs/proofs/traceback.md#replaying-only-the-rows-that-matter)

* Source — [src/wavefront.rs](../../src/wavefront.rs), [src/global.rs](../../src/global.rs), [src/flank.rs](../../src/flank.rs)
* Compare — [src/tests.rs](../../src/tests.rs)
* Regression — [src/tests.rs](../../src/tests.rs)
* Requires [unit-reach](#unit-reach)
* Used by [unit-handoff](#unit-handoff)

### unit-checkpoints

Each saved row and narrowed replay tile reproduce all predecessors needed to undo a known unit exit.

**Partial** The cone argument assumes correct slice indexing, capacity and clipping. These are implementation checks.

**Comparison** Check marker lower bounds, backend scores and anchored scalar rows, then replay paths across both stride changes.

[Record](claims/unit.toml#L389) · [Contract](../../docs/alignment.md#reading-the-edit-path) · [Argument 1](../../docs/proofs/traceback.md#replaying-only-the-rows-that-matter)

* Source — [src/alignment/checkpoint.rs](../../src/alignment/checkpoint.rs), [src/alignment.rs](../../src/alignment.rs)
* Compare — [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Regression — [src/alignment/checkpoint.rs](../../src/alignment/checkpoint.rs)
* Requires [unit-leaf](#unit-leaf), [unit-undo](#unit-undo), [unit-meeting](#unit-meeting)
* Used by [unit-trace](#unit-trace)

### unit-diagonal

A substitution-only traceback can finish a handed-off path only with the necessary price and optimality evidence.

**Partial** An attractive displacement sample is insufficient to force an edit script.

**Comparison** Use full scalar scores and replay on substitutions, matching islands and a cheaper displaced alternative.

[Record](claims/unit.toml#L425) · [Contract](../../docs/alignment.md#reading-the-edit-path) · [Argument 1](../../docs/proofs/algorithm-selection.md#what-a-restart-can-prove) · [Argument 2](../../docs/proofs/exact-corridors.md#from-the-pilot-to-a-certified-region)

* Source — [src/alignment/checkpoint.rs](../../src/alignment/checkpoint.rs), [src/alignment.rs](../../src/alignment.rs), [src/dispatch.rs](../../src/dispatch.rs)
* Compare — [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Requires [unit-backend](#unit-backend)
* Used by [unit-trace](#unit-trace)

### unit-distance

Global score returns the exact literal minimum for both full inputs or a certified inclusive miss.

**Partial** Finite checks do not cover all lengths, feature sets or interactions between successive probes.

**Comparison** Compare against scalar edit rows, including asymmetric lengths on either side of a word boundary.

[Record](claims/unit.toml#L294) · [Contract](../../docs/alignment.md#comparing-a-read-with-a-reference) · [Argument 1](../../docs/proofs/algorithm-selection.md#what-a-restart-can-prove)

* Source — [src/global.rs](../../src/global.rs)
* Compare — [src/tests.rs](../../src/tests.rs)
* Regression — [src/tests.rs](../../src/tests.rs)
* Requires [unit-short](#unit-short), [unit-subsequence](#unit-subsequence), [unit-meeting](#unit-meeting), [unit-gap-probe](#unit-gap-probe), [unit-backend](#unit-backend), [partition-schedule](#partition-schedule)
* Used by [pairs-engine](#pairs-engine), [poa-diverse](#poa-diverse), [robust-baseline](#robust-baseline)

### unit-gap-probe

Widening a long-gap unit trial restarts from the origin. Failed trials leave the entire remaining problem available.

**Partial** Agreement with the dependency is weaker on delegated inputs. Check a constructed optimum independently of the selected route.

**Comparison** Use an unbounded rust-edlib price as the control for bounded retries. The fallback itself can use that backend.

[Record](claims/unit.toml#L226) · [Contract](../../docs/alignment.md#comparing-a-read-with-a-reference) · [Argument 1](../../docs/proofs/algorithm-selection.md#which-solver-should-try-the-displaced-diagonals)

* Source — [src/global.rs](../../src/global.rs), [src/dispatch.rs](../../src/dispatch.rs)
* Compare — [src/global.rs](../../src/global.rs)
* Regression — [src/global.rs](../../src/global.rs), [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Requires [unit-handoff](#unit-handoff), [unit-length](#unit-length)
* Used by [unit-distance](#unit-distance)

### unit-handoff

Only a certified hit or exhaustion through the caller's effective inclusive cutoff can finalize a speculative unit search.

**Partial** Sampling blocks cannot exclude a path or anchor recovery. Future callers of Probe must justify their own exhaustion bounds.

**Comparison** Count bytes absent from the other string, construct a script attaining the count and compare bounded calls and replay in both directions.

[Record](claims/unit.toml#L187) · [Contract](../../docs/alignment.md#choose-a-function) · [Argument 1](../../docs/proofs/algorithm-selection.md#what-a-restart-can-prove) · [Argument 2](../../docs/proofs/algorithm-selection.md#four-pairs-with-a-known-distance) · [Argument 3](../../docs/proofs/algorithm-selection.md#what-the-wavefront-sees)

* Source — [src/dispatch.rs](../../src/dispatch.rs), [src/global.rs](../../src/global.rs), [src/alignment.rs](../../src/alignment.rs)
* Compare — [src/tests.rs](../../src/tests.rs)
* Regression — [src/tests.rs](../../src/tests.rs), [src/tests/alignment.rs](../../src/tests/alignment.rs), [src/alignment/checkpoint.rs](../../src/alignment/checkpoint.rs), [src/dispatch.rs](../../src/dispatch.rs)
* Requires [unit-band](#unit-band)
* Used by [flank-score](#flank-score), [infix-window](#infix-window), [partition-index](#partition-index), [unit-backend](#unit-backend), [unit-gap-probe](#unit-gap-probe), [unit-leaf](#unit-leaf)

### unit-leaf

A reduced trace cone produces a valid path at the first attainable depth. Only exhaustive search to the effective caller limit may reject the request.

**Partial** The history cap excludes output and active frontiers. A replay check establishes consumption separately from minimality.

**Comparison** Use marker-byte lower bounds and replay scripts across the short history threshold and long gaps.

[Record](claims/unit.toml#L328) · [Contract](../../docs/alignment.md#reading-the-edit-path) · [Argument 1](../../docs/proofs/traceback.md#replaying-only-the-rows-that-matter) · [Argument 2](../../docs/proofs/algorithm-selection.md#what-a-restart-can-prove)

* Source — [src/alignment/trace.rs](../../src/alignment/trace.rs), [src/alignment.rs](../../src/alignment.rs), [src/wavefront.rs](../../src/wavefront.rs)
* Compare — [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Regression — [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Requires [unit-handoff](#unit-handoff), [flank-trim](#flank-trim)
* Used by [unit-checkpoints](#unit-checkpoints)

### unit-length

The absolute length gap is a necessary lower bound. At equality the shorter input must be an ordered subsequence of the longer.

**Partial** The containment implementation resides in the locked dependency. Inspect it again on a version change.

**Comparison** Enumerate all short binary inputs and derive the optimum from a full scalar row, including all equal-length and empty pairs.

[Record](claims/unit.toml#L30) · [Contract](../../docs/alignment.md#comparing-a-read-with-a-reference) · [Argument 1](../../docs/proofs/algorithm-selection.md#which-solver-should-try-the-displaced-diagonals)

* Source — [src/global.rs](../../src/global.rs), [src/alignment.rs](../../src/alignment.rs)
* Compare — [src/tests.rs](../../src/tests.rs), [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Regression — [src/tests.rs](../../src/tests.rs), [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Requires [unit-trim](#unit-trim)
* Used by [unit-gap-probe](#unit-gap-probe), [unit-subsequence](#unit-subsequence)

### unit-meeting

The first overlap of complementary forward and reverse diagonals gives the exact global score.

**Partial** Summing progress on different diagonals is a forecast only. Odd combined depths can have one more forward row.

**Comparison** Compute scalar prices and replay the recovered paths across complementary-front and storage boundaries.

[Record](claims/unit.toml#L157) · [Contract](../../docs/alignment.md#comparing-a-read-with-a-reference) · [Argument 1](../../docs/proofs/algorithm-selection.md#what-a-restart-can-prove) · [Argument 2](../../docs/proofs/traceback.md#when-the-fronts-go-past-one-another)

* Source — [src/global.rs](../../src/global.rs), [src/wavefront.rs](../../src/wavefront.rs)
* Compare — [src/tests.rs](../../src/tests.rs)
* Regression — [src/global.rs](../../src/global.rs)
* Requires [unit-reach](#unit-reach)
* Used by [unit-checkpoints](#unit-checkpoints), [unit-distance](#unit-distance)

### unit-reach

At each unit edit depth a live diagonal stores its furthest reachable target prefix after free matches.

**Partial** Score and path share this primitive. Equality between those callers cannot by itself detect a common error.

**Comparison** Compare observable prices with scalar rows on short inputs and on diagonal offsets across word boundaries.

[Record](claims/unit.toml#L94) · [Contract](../../docs/alignment.md#choose-a-function) · [Argument 1](../../docs/proofs/traceback.md#when-the-fronts-go-past-one-another)

* Source — [src/wavefront.rs](../../src/wavefront.rs)
* Compare — [src/tests.rs](../../src/tests.rs)
* Regression — [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Requires [unit-trim](#unit-trim)
* Used by [infix-window](#infix-window), [unit-band](#unit-band), [unit-meeting](#unit-meeting), [unit-undo](#unit-undo)

### unit-short

The two-ended small-core test can return two or three only at the least feasible edit count.

**Partial** The meeting argument explains clipping. The explicit cases for three edits still need separate enumeration at the word boundary.

**Comparison** Check short binary pairs against the scalar recurrence at and around the optimum.

[Record](claims/unit.toml#L54) · [Contract](../../docs/alignment.md#comparing-a-read-with-a-reference) · [Argument 1](../../docs/proofs/traceback.md#when-the-fronts-go-past-one-another)

* Source — [src/global.rs](../../src/global.rs), [src/wavefront.rs](../../src/wavefront.rs)
* Compare — [src/tests.rs](../../src/tests.rs)
* Regression — [src/tests.rs](../../src/tests.rs)
* Requires [unit-trim](#unit-trim)
* Used by [unit-distance](#unit-distance)

### unit-subsequence

For long highly unequal inputs the earliest attainable end at each of zero, one and two excess edits suffices to certify a hit.

**Partial** Exhausting all three states excludes only this small excess. Larger budgets still require an exact solver.

**Comparison** Compute a full scalar distance on long-gap examples requiring edits beyond the length difference.

[Record](claims/unit.toml#L77) · [Contract](../../docs/alignment.md#comparing-a-read-with-a-reference)

* Source — [src/global.rs](../../src/global.rs)
* Compare — [src/tests.rs](../../src/tests.rs)
* Regression — [src/tests.rs](../../src/tests.rs)
* Requires [unit-length](#unit-length)
* Used by [unit-distance](#unit-distance)

### unit-trace

The pinned and single-anchor path calls recover one full-query optimal script at the reported score in original coordinates.

**Partial** Replay establishes a path at the returned price. Optimality still requires each scoring route. Exact tied runs are not promised across calls.

**Comparison** Replay runs and compare scores with scalar rows or attainable marker-byte lower bounds across ordinary and restarted requests.

[Record](claims/unit.toml#L454) · [Contract](../../docs/alignment.md#reading-the-edit-path) · [Argument 1](../../docs/proofs/traceback.md#when-the-fronts-go-past-one-another) · [Argument 2](../../docs/proofs/algorithm-selection.md#what-a-restart-can-prove)

* Source — [src/alignment.rs](../../src/alignment.rs), [src/path.rs](../../src/path.rs)
* Compare — [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Regression — [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Requires [path-ops](#path-ops), [unit-checkpoints](#unit-checkpoints), [unit-diagonal](#unit-diagonal), [partition-replay](#partition-replay), [flank-range](#flank-range)
* Used by [infix-start](#infix-start), [local-global](#local-global), [pairs-ranges](#pairs-ranges), [robust-estimation](#robust-estimation)

### unit-trim

Removing identical pinned ends preserves the global literal distance. Each shared byte is removed once.

**Partial** This cancellation can select a different optimal script. Free target ends need their own argument.

**Comparison** Use scalar edit rows on the original inputs and replay returned paths without first cancelling their flanks.

[Record](claims/unit.toml#L1) · [Contract](../../docs/alignment.md#comparing-a-read-with-a-reference)

* Source — [src/wavefront.rs](../../src/wavefront.rs), [src/global.rs](../../src/global.rs)
* Compare — [src/tests.rs](../../src/tests.rs), [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Regression — [src/tests.rs](../../src/tests.rs)
* Used by [flank-trim](#flank-trim), [unit-length](#unit-length), [unit-reach](#unit-reach), [unit-short](#unit-short)

### unit-undo

Undoing one paid unit edit at an exact-cost cell yields an exact predecessor and the correct trailing matches.

**Partial** This argument requires exact cost at the recovered position, beyond simply being reachable in a larger budget.

**Comparison** Replay paths from exhaustive binary and long meeting cases against scalar prices on the original inputs.

[Record](claims/unit.toml#L360) · [Contract](../../docs/alignment.md#reading-the-edit-path) · [Argument 1](../../docs/proofs/traceback.md#recovering-an-edit-at-a-clipped-cell) · [Argument 2](../../docs/proofs/traceback.md#when-the-fronts-go-past-one-another)

* Source — [src/alignment.rs](../../src/alignment.rs), [src/alignment/trace.rs](../../src/alignment/trace.rs), [src/alignment/checkpoint.rs](../../src/alignment/checkpoint.rs)
* Compare — [src/tests/alignment.rs](../../src/tests/alignment.rs), [src/tests.rs](../../src/tests.rs)
* Regression — [src/tests/alignment.rs](../../src/tests/alignment.rs)
* Requires [unit-reach](#unit-reach)
* Used by [unit-checkpoints](#unit-checkpoints)


## walk

[Full records](claims/walk.toml)

### walk-chain

On a global request, exactly one incoming edge per non-source rank rules out a different charged walk.

**Partial** The test counts graph paths, independent of query bytes. It cannot rule out multiple histories or identify a unique pairing.

**Comparison** Compare global and clipped results with all charged lists obtained from complete scripts, without a structural shortcut.

[Record](claims/walk.toml#L221) · [Contract](../../docs/graph.md#is-there-an-equally-good-way-through-the-graph) · [Argument 1](../../docs/proofs/graph-alignment.md#how-can-one-entire-walk-be-excluded)

* Source — [src/graph/dag.rs](../../src/graph/dag.rs), [src/graph/batch/alternatives.rs](../../src/graph/batch/alternatives.rs)
* Compare — [src/graph/tests/walks.rs](../../src/graph/tests/walks.rs)
* Regression — [tests/graph_alternatives.rs](../../tests/graph_alternatives.rs)
* Requires [graph-dag](#graph-dag), [walk-identity](#walk-identity)
* Used by [walk-choice](#walk-choice)

### walk-choice

The ordinary primary is unchanged. The competitor is best among all qualifying different lists across every requested strand, including the winning strand.

**Partial** Equal charged IDs do not certify unique edits or base placement. An orientation-only change is never a new walk.

**Comparison** Combine both oriented sets of complete scripts before grouping, compare the canonical winner with the ordinary selector and check all fields of the next group.

[Record](claims/walk.toml#L244) · [Contract](../../docs/graph.md#is-there-an-equally-good-way-through-the-graph) · [Argument 1](../../docs/proofs/graph-alignment.md#how-can-one-entire-walk-be-excluded) · [Argument 2](../../docs/proofs/graph-alignment.md#which-query-strand-wins)

* Source — [src/graph/batch/alternatives.rs](../../src/graph/batch/alternatives.rs), [src/graph/walks.rs](../../src/graph/walks.rs), [src/graph/strand.rs](../../src/graph/strand.rs), [src/graph/batch/strands.rs](../../src/graph/batch/strands.rs)
* Compare — [src/graph/tests/walks.rs](../../src/graph/tests/walks.rs)
* Regression — [tests/graph_alternatives.rs](../../tests/graph_alternatives.rs)
* Requires [walk-chain](#walk-chain), [walk-trial](#walk-trial), [evidence-outcomes](#evidence-outcomes), [strand-choice](#strand-choice), [strand-range](#strand-range)
* Used by [report-cli](#report-cli), [report-python](#report-python), [report-sdk](#report-sdk), [support-filter](#support-filter), [support-replay](#support-replay), [walk-window](#walk-window)

### walk-identity

The restricted field at a cut excludes exactly the charged prefix of the winner through that cut, or the empty list off the winner.

**Partial** Cyclic targets or repeated visits to a stable ID would require a different representation.

**Comparison** Enumerate complete scripts, group by the full sequence including deletions and remove the entire winning group before ranking again. No restriction bits are used.

[Record](claims/walk.toml#L1) · [Contract](../../docs/graph.md#is-there-an-equally-good-way-through-the-graph) · [Argument 1](../../docs/proofs/graph-alignment.md#how-can-one-entire-walk-be-excluded)

* Source — [src/graph/alternative.rs](../../src/graph/alternative.rs), [src/graph/dag.rs](../../src/graph/dag.rs), [src/graph/batch/alternatives.rs](../../src/graph/batch/alternatives.rs)
* Compare — [src/graph/tests/walks.rs](../../src/graph/tests/walks.rs)
* Regression — [tests/graph_alternatives.rs](../../tests/graph_alternatives.rs)
* Requires [graph-dag](#graph-dag), [graph-canonical](#graph-canonical)
* Used by [walk-chain](#walk-chain), [walk-offers](#walk-offers)

### walk-offers

After exclusion the best remaining price is attained by the completed and paid fields with the original boundary rules.

**Partial** Exhaustion covers only small graphs. Changes to starts, restart conventions or whole-gap prices require a new dominance argument.

**Comparison** Group legal scripts on tiny spellings. For longer inputs solve complete runs on individual raw walks and compare remaining candidates. Both controls use the documented tie rules.

[Record](claims/walk.toml#L79) · [Contract](../../docs/graph.md#is-there-an-equally-good-way-through-the-graph) · [Argument 1](../../docs/proofs/graph-alignment.md#how-can-one-entire-walk-be-excluded) · [Argument 2](../../docs/proofs/graph-alignment.md#which-overlaps-are-legal) · [Argument 3](../../docs/proofs/graph-alignment.md#where-can-local-alignment-restart)

* Source — [src/graph/alternative.rs](../../src/graph/alternative.rs), [src/graph/clipped.rs](../../src/graph/clipped.rs), [src/graph/alternative/price.rs](../../src/graph/alternative/price.rs)
* Compare — [src/graph/tests/walks.rs](../../src/graph/tests/walks.rs)
* Regression — [tests/graph_alternatives.rs](../../tests/graph_alternatives.rs)
* Requires [walk-identity](#walk-identity), [walk-prices](#walk-prices), [region-axes](#region-axes), [region-reset](#region-reset), [graph-wide](#graph-wide)
* Used by [walk-recovery](#walk-recovery)

### walk-prices

Temporary prices preserve every qualifying value and distinguish an unreachable field from a reachable cost above the machine limit.

**Partial** The argument uses nonnegative costs and one charge per byte step. A new charge on closure would need a new guard.

**Comparison** The complete-script oracle prices whole runs independently and checks optimum and witness. The extreme-width regressions separately force the fallback.

[Record](claims/walk.toml#L41) · [Contract](../../docs/graph.md#is-there-an-equally-good-way-through-the-graph) · [Argument 1](../../docs/proofs/graph-alignment.md#when-do-all-the-prices-fit-in-32-bits) · [Argument 2](../../docs/proofs/graph-alignment.md#how-can-one-entire-walk-be-excluded)

* Source — [src/graph/alternative/price.rs](../../src/graph/alternative/price.rs), [src/graph/scalar.rs](../../src/graph/scalar.rs), [src/graph/dag.rs](../../src/graph/dag.rs), [src/graph/alternative.rs](../../src/graph/alternative.rs)
* Compare — [src/graph/tests/walks.rs](../../src/graph/tests/walks.rs)
* Regression — [src/graph/alternative/price.rs](../../src/graph/alternative/price.rs), [tests/graph_alternatives.rs](../../tests/graph_alternatives.rs)
* Requires [graph-overflow](#graph-overflow), [graph-tariffs](#graph-tariffs)
* Used by [walk-offers](#walk-offers)

### walk-ranks

Every global history through an inclusive trial limit stays in the retained rank interval, including inside open gaps.

**Partial** This argument gives no compact interval for free clips or local starts. Full rows remain necessary there.

**Comparison** Force compact recovery and compare against full history at varied strides. The two implementations share the cursor. On small cases compare against complete scripts too.

[Record](claims/walk.toml#L163) · [Contract](../../docs/graph.md#is-there-an-equally-good-way-through-the-graph) · [Argument 1](../../docs/proofs/graph-alignment.md#narrow-global-trials)

* Source — [src/graph/alternative.rs](../../src/graph/alternative.rs), [src/graph/scalar.rs](../../src/graph/scalar.rs), [src/graph/dag.rs](../../src/graph/dag.rs), [src/graph/batch/alternatives.rs](../../src/graph/batch/alternatives.rs)
* Compare — [src/graph/tests/walks.rs](../../src/graph/tests/walks.rs)
* Regression — [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Requires [graph-dag](#graph-dag), [graph-tariffs](#graph-tariffs), [walk-recovery](#walk-recovery)
* Used by [walk-trial](#walk-trial)

### walk-recovery

The selected terminal and reverse steps recover the preferred remaining legal walk, script, cuts and oriented query range.

**Partial** Complete script checks are finite and the long comparison uses global spellings. Repeat for new recovery schedules or tie keys.

**Comparison** Rank scripts from raw paths and compare both placements. Longer cases use an independent whole-run table on each spelling. Full-width runs share the cursor and check compact indexing only.

[Record](claims/walk.toml#L122) · [Contract](../../docs/graph.md#is-there-an-equally-good-way-through-the-graph) · [Argument 1](../../docs/proofs/graph-alignment.md#how-can-one-entire-walk-be-excluded)

* Source — [src/graph/alternative.rs](../../src/graph/alternative.rs), [src/graph/alternative/price.rs](../../src/graph/alternative/price.rs), [src/graph/trace.rs](../../src/graph/trace.rs)
* Compare — [src/graph/tests/walks.rs](../../src/graph/tests/walks.rs)
* Regression — [tests/graph_alternatives.rs](../../tests/graph_alternatives.rs)
* Requires [walk-offers](#walk-offers), [graph-end](#graph-end), [graph-trace](#graph-trace), [graph-checkpoint](#graph-checkpoint)
* Used by [walk-ranks](#walk-ranks)

### walk-trial

A compact trial either decides the original comparison exactly or yields to the original full search. An error never proves uniqueness.

**Partial** The chosen prices and width determine whether a trial is useful. Their timing gives no additional certificate.

[Record](claims/walk.toml#L195) · [Contract](../../docs/graph.md#is-there-an-equally-good-way-through-the-graph) · [Argument 1](../../docs/proofs/graph-alignment.md#narrow-global-trials)

* Source — [src/graph/alternative.rs](../../src/graph/alternative.rs), [src/graph/batch/alternatives.rs](../../src/graph/batch/alternatives.rs), [src/graph/strand.rs](../../src/graph/strand.rs)
* Regression — [tests/graph_alternatives.rs](../../tests/graph_alternatives.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Requires [walk-ranks](#walk-ranks), [strand-errors](#strand-errors)
* Used by [report-refusal](#report-refusal), [walk-choice](#walk-choice)

### walk-window

Ordered streams bound undelivered witness storage while preserving the input limits, item bounds and error slots.

**Partial** The payload bound excludes input storage, result headers, scratch, completed items held by callers and conversions at foreign interfaces.

[Record](claims/walk.toml#L296) · [Contract](../../docs/graph.md#predict-pending-walk-storage) · [Argument 1](../../docs/proofs/graph-alignment.md#bounding-pending-paths)

* Source — [src/graph/batch/alternatives.rs](../../src/graph/batch/alternatives.rs), [src/graph/batch.rs](../../src/graph/batch.rs)
* Regression — [tests/graph_alternatives.rs](../../tests/graph_alternatives.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Requires [walk-choice](#walk-choice), [batch-window](#batch-window)
* Used by [report-delivery](#report-delivery), [report-iterator](#report-iterator), [support-prefix](#support-prefix)


## wave

[Full records](claims/wave.toml)

### wave-clips

A tip supplies all required launches hidden by its earlier diagonal positions, including alternatives needed solely to recover a tie.

**Partial** The clipped-offer argument assumes complete enumeration of legal states. Compare each retained field before testing just the output.

**Comparison** Compare each required live field against scalar layers through joins with reversed incoming order.

[Record](claims/wave.toml#L111) · [Contract](../../docs/graph.md#read-the-result) · [Argument 1](../../docs/proofs/graph-alignment.md#what-does-discarding-an-arrival-say) · [Argument 2](../../docs/proofs/graph-alignment.md#how-a-wavefront-covers-earlier-positions) · [Argument 3](../../docs/proofs/graph-alignment.md#which-clips-and-ties-must-survive)

* Source — [src/graph/wave.rs](../../src/graph/wave.rs), [src/graph/wave/layout.rs](../../src/graph/wave/layout.rs), [src/wavefront.rs](../../src/wavefront.rs)
* Compare — [src/graph/wave/tests.rs](../../src/graph/wave/tests.rs)
* Regression — [src/graph/wave/tests.rs](../../src/graph/wave/tests.rs), [src/graph/tests/adaptive.rs](../../src/graph/tests/adaptive.rs)
* Requires [wave-reserve](#wave-reserve)
* Used by [wave-finish](#wave-finish)

### wave-finish

The first fully drained winning price is optimal and chooses the least eligible stable end ID at that price.

**Partial** Terminal agreement does not establish agreement on the incoming edges used for traceback.

**Comparison** The wide terminal reduction on the last scalar row supplies the expected end and price, including no eligible end.

[Record](claims/wave.toml#L194) · [Contract](../../docs/graph.md#read-the-result) · [Argument 1](../../docs/proofs/graph-alignment.md#draining-one-price-and-reading-its-history) · [Argument 2](../../docs/proofs/graph-alignment.md#which-clips-and-ties-must-survive)

* Source — [src/graph/wave.rs](../../src/graph/wave.rs)
* Compare — [src/graph/wave/tests.rs](../../src/graph/wave/tests.rs)
* Regression — [tests/graph_limits.rs](../../tests/graph_limits.rs), [src/graph/wave/tests.rs](../../src/graph/wave/tests.rs), [src/graph/tests/adaptive.rs](../../src/graph/tests/adaptive.rs)
* Requires [wave-clips](#wave-clips), [wave-queue](#wave-queue), [wave-slots](#wave-slots), [graph-cuts](#graph-cuts)
* Used by [wave-history](#wave-history), [wave-miss](#wave-miss)

### wave-history

At a winning end, first covering prices reproduce the full table’s attaining predecessor tests through both cuts and the chosen edits.

**Partial** Compare individual recovered choices as well as final coalesced runs. A valid replay cannot detect a disfavored optimal trace.

**Comparison** Compare a forced reconstruction with a wide path and compare historical reach prices with the affordable scalar fields.

[Record](claims/wave.toml#L218) · [Contract](../../docs/graph.md#read-the-result) · [Argument 1](../../docs/proofs/graph-alignment.md#draining-one-price-and-reading-its-history) · [Argument 2](../../docs/proofs/graph-alignment.md#which-clips-and-ties-must-survive)

* Source — [src/graph/wave/reach.rs](../../src/graph/wave/reach.rs), [src/graph/wave.rs](../../src/graph/wave.rs), [src/graph/trace.rs](../../src/graph/trace.rs)
* Compare — [src/graph/tests/adaptive.rs](../../src/graph/tests/adaptive.rs), [src/graph/wave/tests.rs](../../src/graph/wave/tests.rs)
* Regression — [tests/graph_limits.rs](../../tests/graph_limits.rs), [src/graph/wave/tests.rs](../../src/graph/wave/tests.rs), [src/graph/tests/adaptive.rs](../../src/graph/tests/adaptive.rs)
* Requires [wave-finish](#wave-finish), [graph-trace](#graph-trace)
* Used by [graph-canonical](#graph-canonical)

### wave-launch

An infix trial keeps the start cut of every whole-query placement within its price budget, including every tied start.

**Partial** The raw suffix enumeration stops at four vertices. Check large interleaved segments and failed launches independently.

**Comparison** Enumerate every raw suffix and every affordable insertion length at small prices, independently of the compact layout.

[Record](claims/wave.toml#L1) · [Contract](../../docs/graph.md#choose-what-to-align) · [Argument 1](../../docs/proofs/graph-alignment.md#which-infix-starts-can-be-skipped)

* Source — [src/graph/wave.rs](../../src/graph/wave.rs), [src/graph/scalar.rs](../../src/graph/scalar.rs), [src/graph/wave/layout.rs](../../src/graph/wave/layout.rs)
* Compare — [src/graph/wave/tests.rs](../../src/graph/wave/tests.rs)
* Regression — [tests/graph_limits.rs](../../tests/graph_limits.rs), [src/graph/tests/adaptive.rs](../../src/graph/tests/adaptive.rs)
* Requires [wave-layout](#wave-layout), [graph-tariffs](#graph-tariffs)
* Used by [wave-reserve](#wave-reserve)

### wave-layout

Compaction preserves the cuts and every branch of the prepared graph, including a stop with children.

**Partial** Check the borrowed-chain shortcut separately from the stored inverse on large sparse IDs.

**Comparison** Compare compact start decisions with suffixes of raw walks, including inside a chain. This observes layout through reachability.

[Record](claims/wave.toml#L32) · [Contract](../../docs/graph.md#supply-explicit-ids-and-endpoints) · [Argument 1](../../docs/proofs/graph-alignment.md#which-infix-starts-can-be-skipped)

* Source — [src/graph/wave/layout.rs](../../src/graph/wave/layout.rs)
* Compare — [src/graph/wave/tests.rs](../../src/graph/wave/tests.rs)
* Regression — [src/graph/wave/tests.rs](../../src/graph/wave/tests.rs)
* Requires [graph-dag](#graph-dag)
* Used by [wave-launch](#wave-launch), [wave-slots](#wave-slots)

### wave-miss

An empty result certifies that no eligible alignment costs at most the caller’s bound only after complete drainage through that bound.

**Partial** An incomplete layer remains inconclusive even if its first observed candidates exceed the cutoff.

[Record](claims/wave.toml#L252) · [Contract](../../docs/graph.md#choose-what-to-align) · [Argument 1](../../docs/proofs/graph-alignment.md#what-a-failed-trial-means)

* Source — [src/graph/wave.rs](../../src/graph/wave.rs), [src/graph/adaptive.rs](../../src/graph/adaptive.rs)
* Regression — [tests/graph_limits.rs](../../tests/graph_limits.rs), [src/graph/wave/tests.rs](../../src/graph/wave/tests.rs)
* Requires [wave-finish](#wave-finish)
* Used by [wave-restart](#wave-restart)

### wave-queue

The queue processes all pending events in nondecreasing price, including free moves generated while draining the current bucket.

**Partial** The price interval excludes aliases if the ring exceeds every effective fee. Recheck the count at each early return and every successful push and pop.

[Record](claims/wave.toml#L171) · [Contract](../../docs/graph.md#read-the-result) · [Argument 1](../../docs/proofs/graph-alignment.md#draining-one-price-and-reading-its-history) · [Argument 2](../../docs/proofs/graph-alignment.md#which-clips-and-ties-must-survive)

* Source — [src/graph/wave.rs](../../src/graph/wave.rs)
* Regression — [tests/graph_limits.rs](../../tests/graph_limits.rs), [src/graph/wave/tests.rs](../../src/graph/wave/tests.rs)
* Requires [wave-width](#wave-width)
* Used by [wave-finish](#wave-finish)

### wave-reserve

After a move, the paid price plus the insertion reserve bounds every completion of that arrival from below. A strict excess excludes only that price and field.

**Partial** Some cheap prefix fields are deliberately absent. Check equality only inside the affordable sublevel and soundness everywhere.

**Comparison** Compute tails by reversed edges and affordable wide fields by scalar rows. Compare fresh and already-paid reserves separately.

[Record](claims/wave.toml#L56) · [Contract](../../docs/graph.md#choose-a-gap-penalty) · [Argument 1](../../docs/proofs/graph-alignment.md#what-does-discarding-an-arrival-say) · [Argument 2](../../docs/proofs/graph-alignment.md#how-much-can-an-open-insertion-save) · [Argument 3](../../docs/proofs/graph-alignment.md#can-a-free-match-lead-to-an-unaffordable-jump)

* Source — [src/graph/wave.rs](../../src/graph/wave.rs)
* Compare — [src/graph/wave/tests.rs](../../src/graph/wave/tests.rs)
* Regression — [tests/graph_limits.rs](../../tests/graph_limits.rs), [src/graph/wave/tests.rs](../../src/graph/wave/tests.rs), [src/graph/tests/adaptive.rs](../../src/graph/tests/adaptive.rs)
* Requires [wave-launch](#wave-launch), [wave-width](#wave-width)
* Used by [wave-clips](#wave-clips)

### wave-restart

A speculative refusal passes the unchanged problem to an independent exact solve. A forecast cannot exclude a cut or certify a miss.

**Partial** Route tests use forced and automatic cases. Reconfirm both with real allocation and work refusals.

**Comparison** Use an unrestricted wide solve at fixed stride, then filter that result at the caller limit and compare both retried interfaces.

[Record](claims/wave.toml#L271) · [Contract](../../docs/graph.md#reuse-a-worker) · [Argument 1](../../docs/proofs/graph-alignment.md#what-a-failed-trial-means) · [Argument 2](../../docs/proofs/graph-alignment.md#an-exact-restart-on-a-fork) · [Argument 3](../../docs/proofs/graph-alignment.md#how-much-work-can-a-trial-add)

* Source — [src/graph/adaptive.rs](../../src/graph/adaptive.rs), [src/graph/wave/layout.rs](../../src/graph/wave/layout.rs), [src/graph/wave.rs](../../src/graph/wave.rs)
* Compare — [src/graph/tests/adaptive.rs](../../src/graph/tests/adaptive.rs)
* Regression — [tests/graph_limits.rs](../../tests/graph_limits.rs), [src/graph/wave/tests.rs](../../src/graph/wave/tests.rs), [src/graph/tests/adaptive.rs](../../src/graph/tests/adaptive.rs)
* Requires [wave-miss](#wave-miss), [strip-retry](#strip-retry), [graph-wide](#graph-wide)
* Used by [graph-optimal](#graph-optimal)

### wave-slots

Every covered offset reads the same address as its advancing event. Failing to store even a losing event declines the whole trial.

**Partial** The predicted span can exceed the allocated share. Correctness still depends on abandoning every failed write.

[Record](claims/wave.toml#L143) · [Contract](../../docs/graph.md#read-the-result) · [Argument 1](../../docs/proofs/graph-alignment.md#how-wide-should-a-diagonal-table-be) · [Argument 2](../../docs/proofs/graph-alignment.md#a-zero-cutoff-can-still-need-distant-diagonals)

* Source — [src/graph/wave/reach.rs](../../src/graph/wave/reach.rs)
* Regression — [src/graph/wave/tests.rs](../../src/graph/wave/tests.rs)
* Requires [wave-width](#wave-width), [wave-layout](#wave-layout)
* Used by [wave-finish](#wave-finish)

### wave-width

Narrow fields, charges, queue prices and diagonal differences represent every value used by a completed trial.

**Partial** Recalculate every cast and allocation bound before raising a trial cap.

**Comparison** Compare clipped charges and affordability decisions against whole-run prices computed in u128.

[Record](claims/wave.toml#L86) · [Contract](../../docs/graph.md#reuse-a-worker) · [Argument 1](../../docs/proofs/graph-alignment.md#how-wide-should-a-diagonal-table-be)

* Source — [src/graph/wave.rs](../../src/graph/wave.rs), [src/graph/wave/layout.rs](../../src/graph/wave/layout.rs), [src/graph/wave/reach.rs](../../src/graph/wave/reach.rs)
* Compare — [src/graph/wave/tests.rs](../../src/graph/wave/tests.rs)
* Regression — [src/graph/wave/tests.rs](../../src/graph/wave/tests.rs)
* Requires [graph-tariffs](#graph-tariffs)
* Used by [wave-queue](#wave-queue), [wave-reserve](#wave-reserve), [wave-slots](#wave-slots)


## wire

[Full records](claims/wire.toml)

### wire-coordinates

A GAF row reports the original read interval and the charged subinterval of the full forward segment path.

**Partial** Semantic preflight cannot prevent partial output if an underlying write fails. The exported mapping quality is an unknown value.

**Comparison** Compute GAF columns from each raw partial interval, with an ambiguous off-walk name and a round trip through a snapshot.

[Record](claims/wire.toml#L101) · [Contract](../../docs/graph-formats.md#gaf-placements) · [Argument 1](../../docs/proofs/graph-alignment.md#validate-a-walk-before-formatting-it)

* Source — [src/graph/io/gaf.rs](../../src/graph/io/gaf.rs), [src/graph/io/mod.rs](../../src/graph/io/mod.rs), [src/search.rs](../../src/search.rs)
* Compare — [tests/graph_io/gaf.rs](../../tests/graph_io/gaf.rs)
* Regression — [tests/graph_io/gaf.rs](../../tests/graph_io/gaf.rs), [tests/graph_io.rs](../../tests/graph_io.rs), [tests/graph_strands.rs](../../tests/graph_strands.rs), [src/graph/io/gaf.rs](../../src/graph/io/gaf.rs)
* Requires [wire-replay](#wire-replay), [wire-snapshot](#wire-snapshot), [wire-gfa](#wire-gfa)
* Used by [cli-graph-rows](#cli-graph-rows), [python-codec](#python-codec)

### wire-gfa

The supported forward GFA profile preserves byte identities, segment boundaries and real path transitions across input orderings.

**Partial** Optional tags outside the supported profile and external name rewriting cannot be checked by a round trip.

[Record](claims/wire.toml#L1) · [Contract](../../docs/graph-formats.md#forward-gfa1-profile)

* Source — [src/graph/io/gfa.rs](../../src/graph/io/gfa.rs), [src/graph/io/mod.rs](../../src/graph/io/mod.rs)
* Regression — [tests/graph_io.rs](../../tests/graph_io.rs)
* Requires [graph-dag](#graph-dag)
* Used by [cli-graph](#cli-graph), [python-codec](#python-codec), [sdk-target](#sdk-target), [wire-coordinates](#wire-coordinates)

### wire-replay

Replay checks structural feasibility of the supplied charged interval, walk and literal edits before GAF emission.

**Limit** Replay cannot establish weighted score, legal mode-specific flanks, optimality or canonicality. Those require the complete scoring request and comparison with competitors.

[Record](claims/wire.toml#L69) · [Contract](../../docs/graph-formats.md#gaf-placements) · [Argument 1](../../docs/proofs/graph-alignment.md#validate-a-walk-before-formatting-it)

* Source — [src/graph/io/gaf.rs](../../src/graph/io/gaf.rs), [src/graph/io/replay.rs](../../src/graph/io/replay.rs), [src/graph/strand.rs](../../src/graph/strand.rs), [src/stats.rs](../../src/stats.rs)
* Regression — [tests/graph_io/gaf.rs](../../tests/graph_io/gaf.rs), [tests/graph_strands.rs](../../tests/graph_strands.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs), [tests/graph_io.rs](../../tests/graph_io.rs)
* Requires [strand-range](#strand-range), [graph-dag](#graph-dag)
* Used by [python-codec](#python-codec), [report-python](#report-python), [support-replay](#support-replay), [wire-coordinates](#wire-coordinates)

### wire-snapshot

A valid version-one snapshot round-trips byte for byte and preserves the frozen graph, mapping and charged decisions.

**Partial** A structurally valid corruption has no checksum to expose it. Cross-width execution needs separate targets.

**Comparison** Construct independent wire records and length fields, then check decoding, mapping, corruption rejection and re-encoding.

[Record](claims/wire.toml#L36) · [Contract](../../docs/graph-formats.md#bfg-snapshot-version-1)

* Source — [src/graph/io/snapshot.rs](../../src/graph/io/snapshot.rs), [src/graph/io/mod.rs](../../src/graph/io/mod.rs)
* Compare — [tests/graph_io.rs](../../tests/graph_io.rs)
* Regression — [tests/graph_io.rs](../../tests/graph_io.rs), [tests/graph_memory.rs](../../tests/graph_memory.rs)
* Requires [graph-dag](#graph-dag)
* Used by [cli-graph](#cli-graph), [python-codec](#python-codec), [sdk-target](#sdk-target), [wire-coordinates](#wire-coordinates)
