# Same edit distance, different search

Move one substitution from position 39 to position 362. The input lengths stay the same, the optimal distance stays at 81 and the first 64 edits of a two-ended wavefront cover exactly as much of the target. But now one of the blocks Bitfront checks before switching algorithms no longer matches. How much should that one block matter?

## Four pairs with a known distance

Start with a 4,096-byte query containing no `T`. To make the target, replace 80 bytes with `T`, then insert one more `T` just before query position 2,048. Positions start at zero, before the insertion.

| Benchmark case | Positions of the 80 substitutions |
| --- | --- |
| `placement-ends` | First 40 and last 40 |
| `placement-probe` | As above, but move the substitution at 39 to 362 |
| `placement-even` | $\lfloor 4095i/79\rfloor$ for $i=0,\ldots,79$ |
| `placement-middle` | Positions 2,008 through 2,087 inclusive |

**Proof of distance.** The target contains 81 more `T`s than the query. A single unit edit can increase the count by at most one, so every global alignment costs at least 81. The construction uses exactly 81 edits. This count proves the optimum independently of the aligner, even if repeated letters allow other paths.

Run this example with Python 3 and the [Bitfront CLI](../cli.md#aligning-two-strings) on your path. A query of all `A`s makes the matching blocks easy to see.

```python
from subprocess import check_output

query = 'A' * 4096
ends = set(range(40)) | set(range(4056, 4096))
placements = {
    'ends': ends,
    'probe': (ends - {39}) | {362},
    'even': {4095 * i // 79 for i in range(80)},
    'middle': set(range(2008, 2088)),
}
for name, positions in placements.items():
    target = ''.join('T' if i in positions else c for i, c in enumerate(query))
    target = target[:2048] + 'T' + target[2048:]
    score = int(check_output(['bitfront', 'distance', query, target]))
    assert score == target.count('T') == 81
    print(name, score)
```

## What the wavefront sees

The following decisions describe the current [unbounded global scorer](../../src/global.rs) for this example. A cutoff or a request for a path can change the schedule. The CLI prints the result, not the route.

A wavefront tracks the furthest position reachable on each diagonal for a given edit budget. After each edit it skips matching bytes for free. Bitfront can advance from both ends, alternating one level at a time. At a combined depth of 64, each end has spent 32 edits.

**Edits at the ends.** Neither front has got past the initial `T`s. Together they have covered just 64 target bytes. Extrapolating that rate across the whole input would suggest thousands of edits. In fact, only 17 more edits are needed.

Before switching, Bitfront looks for a 32-byte match 128 bytes in from each end of the common coordinate range. It allows a shift, then checks the same shift at a second block 362 bytes in. Both ends pass, so Bitfront keeps the existing fronts. They meet before the next scheduled check.

**One moved substitution.** There are still 39 substitutions at the left end, so the front there still stops after 32 bytes. The first interior block matches at its original position. But the second block now starts with `T`, so confirmation fails. Switching to bit-parallel Myers here would discard both fronts with only 17 edits to go.

The right end still passes. When the ends disagree, Bitfront looks for fresh evidence on **both** sides. On the left it compares positions 394–425, just beyond the failed confirmation, and 1,888–1,919, leaving room for a shift before the midpoint. It checks the mirror positions on the right. Both pairs match, so the fronts continue to the same meeting depth as before. Each new pair can have its own shift: one insertion or deletion could have changed the displacement between the original blocks.

The retry requires room in each half for two disjoint blocks beyond the original pair and the observed progress. If both ends fail, there is no retry. Even a successful check buys only the next doubling of the search depth. Exact blocks don't tell us the cost of the intervening gaps.

**Evenly spaced edits.** With 32 edits each front can reach the next `T` after skipping the intervening matches. Together they cover 3,317 target bytes, well above the slow-progress threshold of $12\times64=768$. There is no need to sample the interior.

**Edits in the middle.** Removing identical ends leaves only 80 `A`s against 81 `T`s. The scorer defers a long-range prediction at its first check, depth 8. At depth 16 it switches to Myers on the trimmed strings. There isn't room for the interior checks.

### Counting the work before a switch

For these inputs a front at depth $s$ updates $2s+1$ diagonal positions. From depth 1 through $s$ that gives $s(s+2)$ updates. At distance 81 the two depths are 41 and 40. Switching at 64 instead would throw away 2,176 updates to save 1,267 more.

| Placement | Final forward and reverse depths | Wavefront updates | How the score finishes |
| --- | ---: | ---: | --- |
| Ends | 41 and 40 | 3,443 | Fronts meet |
| Moved substitution | 41 and 40 | 3,443 | Fronts meet after a second sample |
| Even | 41 and 40 | 3,443 | Fronts meet |
| Middle | 8 and 8 | 160 | Myers on 80 by 81 bytes |

These are counts from the [row widths](../../src/wavefront.rs), not timings. They exclude match extension, trimming, the interior checks and all work done by Myers. Fewer wavefront updates alone do not imply a faster alignment.

A [path request](../../src/alignment.rs) first tries a smaller cone through 16 edits. It then uses [two fronts with history](../../src/alignment/checkpoint.rs). The same interior checks protect the first two placements at depth 64. The evenly spaced edits again need no sample. For the trimmed middle, the path search switches at 64 rather than 16. Restarting a path search can be particularly expensive because the new backend needs its own traceback storage.

## What a restart can prove

The sum of the two furthest reaches is useful for estimating work, but the positions may be on incompatible diagonals. To finish, the two fronts must overlap on the **same** diagonal after converting the reverse coordinates to forward coordinates. Such an overlap joins two paths. Conversely, splitting any optimal path at the two edit budgets gives an overlap once the budgets sum to the optimum. Testing successive sums makes the first meeting exact.

The [decision to switch](../../src/dispatch.rs) needs no such proof. It can suggest a first band for Myers, but cannot discard a competing path. An unsuccessful search through 64 edits establishes at most that the distance exceeds 64. With an inclusive caller cutoff of 81, the search must still consider 65 through 81. A prediction alone rules out no scores at all.

The same distinction applies to [proposed partitions](certified-partitions.md) and [narrow corridors](exact-corridors.md): when a proof fails, Bitfront retains the original cutoff. Tied optimal paths can differ between algorithms.

## Compare the measurements

The [benchmark panel](../../tools/align-bench/README.md#default-panel) uses four seeded `A/C/G` queries instead of the all-`A` illustration, reusing each query across all four placements. In the [GitHub Actions benchmark results](https://github.com/tmokveld/bitfront/actions/workflows/benchmark.yml), compare the `placement-` rows of the Levenshtein table within one run. Compare score with score and path with path. The table reports whole calls, not a trace of the decisions above.

To measure just these score cases from the repository root with the benchmark dependencies installed:

```sh
for placement in ends probe even middle; do
    sh tools/align-bench/run.sh --task score --case "placement-$placement"
done
```

## Selected prior work

[Myers (1999)](https://doi.org/10.1145/316542.316550) packs dynamic programming updates into machine words. [Edlib](https://doi.org/10.1093/bioinformatics/btw753) combines bit vectors with banded alignment. [Marco-Sola et al. (2021)](https://doi.org/10.1093/bioinformatics/btaa777) describe wavefront alignment. Bitfront uses the observed progress of a search to decide when to switch to [rust-edlib](https://github.com/tmokveld/rust-edlib).
