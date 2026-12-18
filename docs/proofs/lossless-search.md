# Why approximate search keeps every qualifying end

Search `ABCDEZFGHIJABCDEFGHIJ!` for `ABCDEFGHIJ` with at most one edit. The `Z` interrupts the first copy. The second copy is exact, but two neighboring ends also qualify.

| Exclusive end | One best target span | Cost |
| ---: | --- | ---: |
| 11 | `ABCDEZFGHIJ` | 1 |
| 20 | `ABCDEFGHI` | 1 |
| 21 | `ABCDEFGHIJ` | 0 |
| 22 | `ABCDEFGHIJ!` | 1 |

The first hit needs **all eleven bytes**. Put a window boundary just before the first `J` and the new window needs ten bytes of history to report it. The last three hits share most of their bytes. Discarding overlaps would lose two of them.

## What must survive a filter?

For a literal query $Q$ of length $n$, target $T$ of length $m$ and inclusive unit-edit cutoff $k$, define

$$
D(b)=\min_{0\leq a\leq b}\operatorname{dist}(Q,T[a..b]).
$$

The [endpoint API](../alignment.md#finding-overlapping-hits) reports $(b,D(b))$ once, in increasing order, for every $b$ with $D(b)\leq k$. This is a claim about **ends**, not every start or every script. The [record searcher](../search.md#choosing-which-hits-to-report) can then select minima or one best hit. For the table above, `--all` keeps all four ends, the default keeps 11 and 21, and `--best` keeps 21.

A filter may predict too many ends. It needs to cover every qualifying one, and the verifier must have enough text to recover its true minimum. Consider $0\leq k<n$ first.

## At least one seed survives

Choose $k+1$ nonempty, disjoint query words called seeds. They need not cover the entire query. In an alignment costing at most $k$:

- A substitution or a query-only byte can damage just the seed containing that byte.
- A target-only byte can interrupt just the seed whose interior contains that cut. At a seed boundary it need not damage either seed.

At most $k$ seeds can be damaged. At least one occurs intact in the target span. It need not be unique, and it need not be at its original offset.

**Why striding does not skip a seed.** Suppose a seed has length $L$, the lookup key has width $w$ and the stride is $s\leq L-w+1$. For a true occurrence starting at $j$, the first multiple of $s$ at or after $j$ is $j+r$ with $0\leq r<s$. The key at that probe lies entirely inside the occurrence, even if the seed ends at the last target byte. The [seed index](../../src/seed.rs) includes every such offset $r$. A hash collision can add candidates, but the scan compares full bytes before accepting a seed. An interrupted scan needs the fallback below.

### Stronger filters need their own witnesses

**Neighboring seeds.** Group adjacent seeds into pairs. Charge each edit at a shared boundary to at most one piece, consistently with a cut through the alignment. A pair costing zero supplies two exact seeds. A pair costing one supplies at least one exact seed with a neighbor reachable from it in at most one edit. The [neighbor check](../../src/endpoints/packed.rs) allows a substitution or a gap on either side, reading away from the intact seed. A pair costing $x\geq2$ need supply nothing. In all cases it supplies at least $2-x$ supporting seeds. With $c$ paired seeds, at least $c-k$ support the true end. If the $k+1$ seeds include an unpaired last seed, either some pair costs at most one or that last seed must be exact.

**Shorter suffixes.** Cut the query prefix and its corresponding alignment columns off a qualifying path. The remaining query suffix still aligns to a suffix ending at the same $b$, at no greater cost. Mapping bytes to a smaller alphabet cannot increase that cost either: equal pairs stay equal. A [projected suffix](../../src/endpoints/suffix.rs) can therefore reject an end on a miss, but a hit still needs full verification.

**Blocks in a batch.** With $k=2h-1$, one of $h$ disjoint blocks costs at most one, or the total would reach $2h$. This justifies indexing [one-edit spellings](../../src/endpoints/batch/neighborhood.rs). The [twelve-byte filter](../../src/endpoints/batch/triads.rs) uses a related observation: a block costing at most two has an exact six-byte half or two halves costing one each. Two disjoint blocks suffice at $k=5$. At $k=3$ or $4$ the outer blocks can overlap, so one edit can affect both. If both blocks cost at least three, each complementary outer segment costs at most $k-3$. Bitfront checks those edges too.

## From a seed to possible ends

Let an intact seed begin at query offset $i$ and occupy target bytes $[j,j+L)$. If no further gaps intervened, the end would be $c=j+n-i$. Every gap byte changes this prediction by one. An end containing that seed must therefore lie in the **inclusive** interval

$$
[\max(j+L,c-k),\;\min(m,c+k)].
$$

In the first copy, `ABCDE` starts at 0 and predicts ends 9 through 11. `FGHIJ` starts at 6, one byte later than its query offset 5. It predicts 10 through 12 before clipping, but the seed itself ends at 11, leaving 11 through 12. Both intervals cover 11. A verifier can merge them and check 9 through 12 once.

Seeds can arrive out of order. The [pending interval](../../src/endpoints.rs) waits until the scan has passed every probe that could support its last end. In the strided scan, a later candidate may start earlier than the current one, but it must contain the probed byte. A probe at position $p$ cannot support an exclusive end $b\leq p$. For the paired count, all true supporting intervals contain the same end, so their evidence belongs together before testing the threshold.

## Read overlapping bytes, own disjoint ends

Any alignment costing at most $k$ consumes between $n-k$ and $n+k$ target bytes: each unit edit changes the length difference by at most one. To verify ends $[f,l]$, read

$$
T[\max(0,f-(n+k))..l].
$$

For every qualifying end in that interval the slice contains an optimal suffix, so verification cannot overestimate its cost. Every suffix found in the slice is also a suffix at the same end in the original text, so verification cannot underestimate it. Ignore results before $f$.

A chunk owning ends $(a,b]$ has $f=a+1$. It needs at most **$n+k-1$ bytes before $a$**, since its first end already includes one new byte. In the example, $a=10$, $n=10$ and $k=1$. Reading only nine old bytes loses the initial `A`. `BCDEZFGHIJ` already needs two edits, and no shorter suffix ending here qualifies. Ten old bytes suffice. End 10 still belongs to the preceding chunk.

## What if candidates become too frequent?

Suppose the algorithm has settled every end through $r$: each has been excluded by a proof or scored exactly, with qualifying ends already reported. The next work must cover **all unsettled ends**, not just candidates collected before the budget ran out.

- During a [streaming seed scan](../../src/endpoints.rs), a collision or work limit triggers full verification from $r+1$ to the end of the search region, including pending predictions. If 11 is settled and a repeat interrupts the next scan, verification resumes at 12, even if the first pending candidate was 20.
- A [batch tile](../../src/endpoints/batch.rs) collects candidates **before** emitting hits. If collection overflows, none of its ends have escaped. Bitfront discards those predictions, scores the entire owned tile densely and can try filtering the next tile again.

In both cases the settled prefix grows without gaps or duplicates. History bytes may be read again; previously reported ends are never emitted again. For multiple queries the argument applies separately to each input index, even for duplicate patterns.

At $k\geq n$ the empty suffix qualifies at every end, including zero. The low-level API covers this case without a positive-end seed requirement. `Searcher` and the CLI instead require $k<n$. The proof above concerns literal, unclipped hits. [Ambiguity, clipping and span filters](../search.md) have separate rules: for example, a literal probe cannot exclude a match just because `R` and `A` differ as bytes under IUPAC matching.

## Check the ends

```sh
printf 'ABCDEZFGHIJABCDEFGHIJ!\n' | bitfront search --input-format text -p ABCDEFGHIJ -k 1 --all --no-stats | cut -f3,6
printf '%300s%s\n' '' 'ABCDEZFGHIJABCDEFGHIJ!' | bitfront search --input-format text -p ABCDEFGHIJ -k 1 --all --no-stats | cut -f3,6
```

The columns are `cost` and `end`. The short input illustrates the geometry. The 300 leading spaces make the second input long enough for the five-byte seed index. Costs stay `1, 1, 0, 1` and ends shift to `311, 320, 321, 322`. The [endpoint tests](../../src/tests/endpoints.rs) compare against scalar scores at every end, including hits after dense tiles and at the last possible probe phase.

## Selected prior work

[Navarro (2001)](https://doi.org/10.1145/375360.375365) surveys approximate string matching and filtering. [Myers (1999)](https://doi.org/10.1145/316542.316550) describes bit-vector verification. Here the key distinction is between the bytes a verifier must read and the ends it may report.
