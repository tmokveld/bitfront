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

Bitfront also retains the original cutoff when it cannot certify [proposed partitions](certified-partitions.md) or [narrow corridors](exact-corridors.md). Pairwise solvers can choose different tied optimal paths. The [graph solvers](graph-alignment.md) must agree on the walk as well, because the next read can depend on the choice.

## Which solver should try the displaced diagonals?

For a global score let $m$ be the shorter length after trimming common
ends and $D$ the absolute difference of the lengths. Every path needs
at least $D$ edits. With an inclusive cutoff $k\ge D$, write $w=k-D$.
At score $s$ a diagonal $j$ (target minus query) can still contribute
only if

$$
|j|\le s,\qquad |D-j|\le k-s .
$$

The lower endpoint is at least $D-(k-s)=s-w$ and the upper endpoint
at most $s$. Thus at most $w+1$ diagonals survive at any score.
For $m=16{,}384$, $D=768$ and $k=776$, even a deep trial needs only
nine such positions at once. This bound counts positions. Equal
runs can add substantial work to a position.

Both [Bitfront](../../src/global.rs) and [rust-edlib](https://github.com/tmokveld/rust-edlib/blob/e7b7631a9865f691e6a609ea9eb7bb510857f5ed/docs/proofs/narrow-wavefront.md)
can try a narrow wavefront. Repeating an inconclusive trial in the
other library would also repeat its match extensions. [The dispatch rules](../../src/dispatch.rs)
choose one owner when $m\ge4096$ and
$\max(128,\lfloor m/128\rfloor)< D\le\lfloor m/8\rfloor$.

- After the gap-only test, an unrestricted score can go directly to
  rust-edlib. Its first probe can widen or restart in a Myers band.
- For a bounded request with $0<w\le8$, one narrow backend
  trial suffices to cover the budget. For $8<w\le\lceil m/64\rceil$ Bitfront
  keeps a single local pass. Its width is comparable to the number
  of words in one full Myers column. Above that range Bitfront
  allows the backend to choose the search.
- A cutoff below $D$ fails immediately. At $D$ a subsequence suffices.
  A cutoff covering the longer length permits an unrestricted search.
  The checks precede the subtraction or delegation as appropriate.

The width estimate cannot reject a score. A successful backend call
returns either the exact answer or an inclusive cutoff miss. An error
in this optional call leaves the original path available. The
conditions apply to literal global scores. Locations, affine
penalties and path reconstruction have different dispatch rules.

### When an early density estimate was optimistic

Suppose a wavefront reaches a long matching prefix at its first
checkpoint, while most of the remaining bytes differ. A linear
diagonal scan might now be cheaper than continuing the search.
The two ends need not describe compatible paths. Bitfront uses their
progress only as an estimate. At a later checkpoint $s\ge64$,
`paid_scan` permits a previously untried classification on equal
lengths $n\ge1024$ once $s^2\ge n$. In a bounded search this extra
opportunity also requires $2s\le k$. The comparison estimates the
cost of a scan relative to unpruned wavefront work. It makes no
assumption that every diagonal has been visited.

`GlobalProbe` keeps the classification, including an inconclusive
result. A proved diagonal score can finish the search. Otherwise a
later handoff can skip both that test and the backend's standalone
wavefront. The caller retains its cutoff. The handoff does not
transfer cell values between a wavefront and a Myers column.
The [partition schedule](certified-partitions.md#when-to-build-a-witness-index)
can also use this object. The coordinate check
$m+n<2^{31}-1$ for lengths $m,n$ in a local front bounds checkpoint
depths. Squaring a depth in `u64` therefore fits.

See [the measured handoffs](measurements.md#sharing-the-global-score-search)
and the tests `bounded_displacement_has_one_probe_owner` and
`global_diagonal_after_a_one_sided_match` in [global.rs](../../src/global.rs).

## Compare the measurements

The [benchmark panel](../../tools/align-bench/README.md#default-panel) uses four seeded `A/C/G` queries instead of the all-`A` illustration, reusing each query across all four placements. In the [GitHub Actions benchmark results](https://github.com/tmokveld/bitfront/actions/workflows/benchmark.yml), open a weekly, release or manual run and compare the `placement-` rows of the Levenshtein table within it. Compare score with score and path with path. The table reports whole calls, not a trace of the decisions above.

To measure just these score cases from the repository root with the benchmark dependencies installed:

```sh
for placement in ends probe even middle; do
    sh tools/align-bench/run.sh --task score --case "placement-$placement"
done
```

## Selected prior work

[Myers (1999)](https://doi.org/10.1145/316542.316550) packs dynamic programming updates into machine words. [Edlib](https://doi.org/10.1093/bioinformatics/btw753) combines bit vectors with banded alignment. [Marco-Sola et al. (2021)](https://doi.org/10.1093/bioinformatics/btaa777) describe wavefront alignment. Bitfront uses the observed progress of a search to decide when to switch to [rust-edlib](https://github.com/tmokveld/rust-edlib).
