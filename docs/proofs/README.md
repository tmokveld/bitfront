# Alignment proofs and worked examples

A path costing three edits proves that three suffice. To prove that three are **necessary**, Bitfront has to rule out every cheaper path, including ones that skip a promising match or leave a narrow band.

Use the [correctness inventory](coverage.md) to find the assumptions,
source locations, tests and open questions for a particular decision.

| Question | Worked example |
| --- | --- |
| [Can we split a global alignment without trusting the cuts?](certified-partitions.md) | Two different target partitions attain the same minimum. [Seed witnesses](certified-partitions.md#how-many-witnesses-must-survive) restrict where a cheaper placement could hide. |
| [What if the best path leaves the band?](exact-corridors.md) | For `ACGT` and `TACG`, following a unique match costs six, staying on the diagonal costs four and the optimum costs two. |
| [What does a known affine path say about the best ones?](contacts.md) | At a shared point the best path can be behind: 12 against 8. Where both paths pair the same bytes it cannot, so a stretch between two such pairs can be replaced. |
| [When do the lengths settle an affine alignment?](affine-proofs.md) | One gap explains the entire difference between `ACGTAC` and `ACGATAC`. Changes to the example show when the proof stops working. |
| [When does an exact match force the displacement?](affine-anchors.md) | Two strings each have a unique embedded copy. Matching the whole copy wins in one case and loses in the other. |
| [Can a periodic alignment use too many copies?](period.md) | A cost of one for `aba` against `bb` needs five query letters. Counting turns tells us when to accept a price. |
| [Can an optimal path leave a short affine band and return?](returns.md) | A path that leaves must cross an inner diagonal on its way back. Comparing prices at both crossings can rule out the excursion. |
| [How can an affine search skip work?](advanced-affine.md) | A gap priced at 43 can require a budget of 86, and a byte can record a step from 253 to 256. |
| [When does the longest exact match win a local alignment?](local-alignment.md) | Three extra matches just pay for a gap. A fourth makes the gapped path better. |
| [Can a seed filter or a window boundary hide a hit?](lossless-search.md) | An eleven-byte hit needs ten bytes of history. Three overlapping hits follow it, even if the filter stops early. |
| [When can a parallel search stop at one hit?](lossless-search.md#when-can-a-parallel-search-stop-at-one-hit) | In IUPAC mode, two spans [tie at one edit](lossless-search.md#which-ties-pass-the-n-limit) for `CA` against `NC`. Only the shorter one passes the 20% N limit, so Alignments finds a hit where All finds none. |
| [How can traceback cross a gap without reopening it?](traceback.md) | The formula that wins on a ten-byte gap loses on both five-byte halves. Checkpoint replay and bidirectional splits recover the whole run. |
| [How can two algorithms return the same graph walk?](graph-alignment.md) | Either byte in `AA` can match a query `A`. Earliest prices recover the preferred deletion. Two-line length tests preserve ties. Shortest flanks identify legal overlaps, and local resets leave no paid gap behind. |
| [Which graph arrivals can we discard?](graph-alignment.md#what-does-discarding-an-arrival-say) | At a cutoff of six, an arrival costing five can be discarded while one costing three at the same position still wins. At a [checkpoint](graph-alignment.md#how-does-a-shorter-refill-recover-the-same-walk), the gap formula that trails after one byte wins after four. |
| [Which consensus walks can edge scores select?](consensus.md) | The incoming rule and summed counts disagree even with two paths. A signed maximum needs reachability and a backwards tie order. Read linkage can require a different objective. |
| [When does consensus recover the original sequence?](consensus.md#when-is-the-generating-word-forced) | Even an exact, supported draft can lose. Robust replaces `ACCCCT` with `ACCCT`, reducing the total edit distance to the reads from four to three. |
| [Why switch algorithms at the same edit distance?](algorithm-selection.md) | Move the same 81 edits and compare how far a wavefront gets before Bitfront decides whether to continue. |
| [When do these checks save time or space?](measurements.md) | Four expensive requests account for most of the recovery time saved by a prefix price table. Other panels expose the cost of unsuccessful checks. |

These are written correctness arguments for the Rust implementation.
The [measurements](measurements.md) identify the compared revisions,
exercise both fresh and reused workspaces and include commands for
the corresponding regression tests.

The examples compare bytes literally unless they specify [IUPAC matching](lossless-search.md#which-span-pays-for-an-end), where two symbols match if they share a possible base. Run the short pairwise checks with the [CLI](../cli.md#aligning-two-strings). The graph examples use the Rust API. The choice of algorithm also depends on input size, scoring, cutoff and whether you request a path. See the [benchmark methodology](../benchmarks.md) and [GitHub Actions results](https://github.com/tmokveld/bitfront/actions/workflows/benchmark.yml) for performance measurements.
