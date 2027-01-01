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

## Which span pays for an end?

Take one oriented query of length $n$ and one record of length $m$.
Fold the inputs as configured before testing symbols. In IUPAC mode
two base sets need only intersect. For example, A matches R and R
matches G, but A differs from G. Search the reverse complement
separately if requested and different as a byte string. Equal masks
alone cannot suppress a lane.

Give a path a start $(a,b)$ and a finish $(i,j)$ in query and target
coordinates. Both differences must be positive. A positive left clip
$a$ requires $b=0$. A positive right clip $r=n-i$ requires $j=m$.
Each side has cap $c<n$. On column zero the first $h$ query bytes
buy $\min(h,c)$ clipped bytes and pay one per remaining insertion.
Row zero permits a free start anywhere. Charge both clips separately,
plus one for each mismatch and gap byte. For example two one-byte
clips at half cost together cost zero. A single two-byte clip costs one.

The [penalty](../../src/search.rs) floors a binary32 product through
$2^{24}$ clipped bytes. Above that length it uses the integer length
times the binary significand and shifts by the exponent. All paths
at virtual end $v=j+r$ share $j=\min(v,m)$ and $r=\max(0,v-m)$.
Process the initial $\min(m,n+k)$ real ends with the left discount.
No later real end can start at zero, since even an unclipped path
consumes at most $n+k$ target bytes. Append the virtual ends once,
in increasing $r$, at the true record boundary.

At an edge the [cell comparison](../../src/search/overhang.rs)
minimizes price, left clip and target start, in that order. For a
fixed incoming move the same price is added to each parent candidate,
so retaining the first minimum suffices. Every noninitial word ends
with a pair, deletion or insertion. Testing those offers in order
covers every word, preserving that priority on identical triples.
A positive row and column have an optimum consuming both axes.
An insertion-only word can pair the last target byte instead and
start earlier on a tie. A deletion-only word can release one clipped
query byte and pair the first target byte. The clip price cannot
increase and fewer bytes are clipped.

### Which ties pass the N limit?

In IUPAC mode count only **target** Ns on the actual span. Convert
count and length to binary32, divide and compare inclusively.
At an ordinary end recover the chosen optimum before deciding.
For an unclipped price $d$, put $L=n-d$ and $H=\min(j,n+d)$.
The chosen length lies between $L$ and $H$. Its N count lies
between the counts on those two suffixes. The count on $H$
divided by $L$ gives an upper bound. The count on $L$ divided by
$H$ gives a lower bound. The conversions and division preserve this
order for positive lengths. If the upper bound passes or the lower
bound fails, [skip traceback](../../src/search/dna.rs) for this test.
Otherwise use the same longest optimal suffix as recovery.

At end five, `AAGTA` against `CANTA` costs one by mismatching the
first pair or by inserting one A against `ANTA`. The longer optimum
passes at one N in five. The four-byte tie fails. The opposite
danger appears for `AA` against `NCA` at end three. Both `1=1D1=`
and `1X1=` cost one. The chosen three-byte span fails at 20 percent.
The shorter span cannot rescue the ordinary end. It does yield
an alternative. The smallest such disagreement uses `CA` against
`NC` with one edit. The longer `1=1X` fails, while `1=1I` on
the final C passes. A positive price needs a query of at least
two bytes here. Two distinct nonempty spans at one end need at
least two target bytes.

## How do selected hits cross a seam?

For each orientation put price $k+1$ at missing or rejected ends
and immediately outside the sequence of ends. All keeps one optimum
at each price at most $k$. Best takes the least triple of price,
strand number and virtual end per input pattern. A later end on the
same strand needs a strict improvement. A later forward tie beats
a reverse hit even at zero.

For Minima, a plateau starts just after a different price and
continues through the last consecutive equal price. Report that
last end exactly when both outside prices are higher. The
[streaming state](../../src/search/hits.rs) remembers whether the
price fell at the start of the current plateau. Equal consecutive
prices preserve the flag. A rise closes a minimum if the flag
was set. A fall sets it for the next plateau. A gap closes the
old plateau against $k+1$ and starts a new one against $k+1$.
The final flush supplies the right sentinel. Thus processing a
constant run by its first and last ends gives the same answer as
individual pushes, even if a chunk splits the run. Prices
`1 1 1 missing 1` give ends three and five.

A paired scan can send forward results while retaining reverse
runs. Reaching 4,096 stored runs triggers a reverse rescan. At a
worker boundary only the first incoming run can merge with a stored
one, and then at least one run was already present. Combining a
full worker buffer therefore still reaches the limit. No provisional
reverse run may have escaped. A [batch](../../src/search/batch.rs)
with a full raw window or selected-hit buffer instead abandons
that record's entire provisional report. Restart from its first
lane. Neither restart can revoke an earlier callback.

## Which alternative words survive?

Use the optimum **without** N filtering to find candidate ends.
Every affordable word has an optimum costing no more. For a fixed
suffix let $s$ include its right clip. A prefix cost lower bound
$d$ at the joining vertex allows rejection only when $s+d>k$.
Otherwise examine each possible last edit once. Distinct words
have a first different edit in traceback order, so a single cheapest
parent would be insufficient. For `GATTC` against `GATC` the two
insertions give `2=1I2=` and `3=1I1=`.

The [alternative walk](../../src/search/alternatives.rs) excludes
target-only terminal gaps and opposing gap directions unless an
exact pair separates them. A mismatch leaves the direction in force.
For each gap, check two possible exact replacements.

1. At its right vertex $(i,j)$ a zero-price prefix consists of exact
   pairs after any free left clip. Its target start is $\max(0,j-i)$.
   It suppresses a gap only if the resulting span passes the N test.
2. From its left vertex follow the same diagonal to the first later
   vertex on that diagonal. An exact stretch to that point rejoins
   the suffix without changing either end. If there is no crossing,
   test a straight continuation through the full query instead.
   It must fit the record and its **new** span must pass. Extending
   a passing span without adding Ns is safe. Shortening it may
   raise the fraction even if the removed part contains no N.
   For `AC` against `NCC`, replacing `1=1D1=` with `2=` raises
   the fraction from one third to one half.

Keep any unresolved new-end tests until the start is known. In a
backward walk the last saved vertex on a diagonal is the first
later one in forward order. Restore the previous entry, deferred
tests and run length before exploring a sibling. Prune removes
only extensions of the current suffix. Break stops the entire
search. A visitor error preserves that exact prefix of calls,
including the failing call. A successful record gets one End,
even on a miss.

The [forward enumerator](../../tests/search_paths.rs) tries all
affordable words from legal starts. It checks each crossing on
the finished word and compares the full multiset within an end.
For ordinary ties it accepts any permitted optimal word and
checks the promised order across records, patterns, strands and
ends. The wider product is available with

```sh
cargo +1.91.1 test --release --locked --no-default-features --test search_paths -- --include-ignored
```

## When can a parallel search stop at one hit?

[`contains` and `Detail::Presence`](../search.md#streaming-and-prepared-records)
ask whether **any** pattern has a result in this record. One admitted
end proves that All and Best each have a result. It also suffices
for Minima. Take a maximal plateau at the lowest admitted price for
that pattern and strand. Both neighbors cost more, counting gaps and
boundaries as $k+1$, so its rightmost end survives. In the opening
example, finding end 20 already proves the record matches, even
though both Minima and Best drop it in favor of end 21.

For Alignments the witness is a complete permitted path. Consider
the [tied spans](#which-ties-pass-the-n-limit) for `CA` against `NC`
in forward-only IUPAC search with one edit, no clipping and a 20%
N limit. End one sees only `N`. At end two the chosen two-byte span
also fails. All, Best and Minima therefore answer false. Alignments
answers true because `1=1I` on the final `C` passes. A candidate end
alone cannot settle that mode.

The [parallel chunk scan](../../src/search/hits.rs) combines successful
probes by logical OR. Each chunk has enough
[left context](#read-overlapping-bytes-own-disjoint-ends) to check
its own ends. With span filtering it ignores earlier ends in the
overlap. Seeing only the final `C` of `NC` would make the shorter
span win. In an unclipped, unfiltered literal search, any affordable
occurrence in the window proves existence in the record, even if
another chunk also sees it.

Once one worker has a valid witness, no remaining chunk can undo it.
That is why `Chunks::contains` can use `find_map_any`. Different runs
can visit different numbers of chunks. A false answer requires ruling
out every witness across all patterns and searched strands. A search
error is never a miss. On success,
the [Presence visitor](../../src/search.rs) receives just one
`End { found }` per record, in record order.

## Check the ends

```sh
printf 'ABCDEZFGHIJABCDEFGHIJ!\n' | bitfront search --input-format text -p ABCDEFGHIJ -k 1 --all --no-stats | cut -f3,6
printf '%300s%s\n' '' 'ABCDEZFGHIJABCDEFGHIJ!' | bitfront search --input-format text -p ABCDEFGHIJ -k 1 --all --no-stats | cut -f3,6
```

The columns are `cost` and `end`. The short input illustrates the geometry. The 300 leading spaces make the second input long enough for the five-byte seed index. Costs stay `1, 1, 0, 1` and ends shift to `311, 320, 321, 322`. The [endpoint tests](../../src/tests/endpoints.rs) compare against scalar scores at every end, including hits after dense tiles and at the last possible probe phase.

## Selected prior work

[Navarro (2001)](https://doi.org/10.1145/375360.375365) surveys approximate string matching and filtering. [Myers (1999)](https://doi.org/10.1145/316542.316550) describes bit-vector verification. Here the key distinction is between the bytes a verifier must read and the ends it may report.
