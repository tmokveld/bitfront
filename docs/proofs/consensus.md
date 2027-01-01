# Which consensus walks can edge scores select?

Start with the [progressive graph](../graph.md#grow-the-graph). A read
contributes one count to each step of its path, from the source to the
sink. Even a read of length zero contributes one step. Every byte-to-byte
edge goes to a strictly later column. The endpoint edges put the source
first and the sink last. A node's stable ID need not increase along a path.

## What can the last edge decide?

With mismatch 2 and gap cost 5 + k, add `A` three times, then `BCD`
twice. Both paths have constant edge count.

| Walk | Last count | Sum | Sum of squares |
| --- | ---: | ---: | ---: |
| `A` | 3 | 6 | 18 |
| `BCD` | 2 | 8 | 16 |

The [incoming rule](../../src/poa/consensus.rs) picks `A` at the sink.
At each destination the incoming count takes priority, followed by the
sum accumulated at that predecessor, then the smaller stable predecessor
ID. There is a winner because each non-source vertex was reached by
some read. Every predecessor has already settled its own tie. Applying
the rule at the sink and following the selected steps backwards gives
one deterministic supported walk.

Heaviest path chooses `BCD`. Here one extra pair of edges outweighs the
minority vote. Squaring each count reverses that choice again. The
reported total on `A` is still 6.

## When does one prefix per vertex suffice?

Fix an allowed subset of edges and a signed score `s(u,v)` on each one.
The [additive solver](../../src/poa/consensus/score.rs) starts with a
reachable source of value zero. For each subsequent vertex v, consider
each allowed incoming step from a reachable u. Its offer is the selected
value at u plus `s(u,v)`. Keep the maximum, breaking equal offers by the
smallest stable ID u. No offer means unreachable. This matters even when
the best score is the smallest representable integer.

Induct on topological rank. Every path to v ends with one such step.
By induction an offer uses a prefix at least as good as that path's
prefix. Adding the same score preserves the comparison. Conversely each
offer extends a real prefix by a real step. Thus precisely the reachable
vertices have winners, and the value at the sink is the maximum over
complete allowed walks.

To compare equal totals, list the predecessors encountered backwards,
including the source. Different last steps settle the comparison on the
first ID. With the same last step, induction picks the lexicographically
smallest remaining list. This gives a total order even on different walks
with identical labels. For example, in the graph of `A, AA, AB, AAB`,
`[1,4]` and `[2,3]` both spell `AB`. Allow just their edges at score
zero. `[2,3]` wins because 3 precedes 4. A direct edge ties in favor of
the empty walk since the source has ID zero.

For weights, each step charges its edge and its destination byte. The
sink adds zero byte support. This charges every visited byte exactly
once. The proof uses exact integers. A failed checked product, sum or
reachable offer stops the calculation, including on a losing branch.
No saturation, offset per step or unreachable sentinel is needed.
The statement concerns the actual supplied edge scores. It assumes
nothing about how accurately those scores predict a hidden original.

## How do we know the returned evidence belongs to the path?

Recovery follows one winning edge per step. Each predecessor strictly
decreases rank, so it reaches the source in at most V + 1 edges. Copy
the origin byte and ID for each non-source origin, and the raw count
for every edge. Reverse these buffers together. Incoming already has
the sum along this chain by induction. Other objectives add up the raw
counts while sizing the result. A storage or count failure returns an
error without a partial answer.

For a [submitted walk](../../src/poa/consensus/walk.rs), insert the two
implicit endpoints and check every consecutive ordered pair. The private
edge store holds one entry per pair in sorted order. It is enough to find
each pair and reject any explicit endpoint or unknown ID. A repeat would
force a nonincreasing step, impossible in this graph. A failed lookup
can check the preceding IDs to diagnose a repeat. The same copy rule
now works in forward order. A sequence of labels alone cannot establish
that a particular walk carried those counts.

## Where does read linkage matter?

Consider `AXXC` twice, `AXXE` twice and `BXXD` three times. Incoming
combines the common start `A` with the common end `D`. Choosing the pair
most often observed together instead gives `BXXD`. The graph supports
both. The [examples](../../examples/consensus.rs) implement that second
rule by inspecting the recorded paths.

Take just the starts `A,B` and ends `C,D`. All four combinations pass
through the same middle. With any fixed independent step scores, the
scores for `AXXC` and `BXXD` sum to exactly the sum for `AXXD` and
`BXXC`. Each edge occurs equally often on the two sides. Thus a preference
for **both** observed pairs over **both** crossed pairs cannot be expressed
by such scores. Excluding edges while retaining both observed paths
also retains the crossed paths. A caller can make a joint decision and
submit the selected IDs.

Run `cargo test --no-default-features --test consensus` for
[caller checks](../../tests/consensus.rs). The
[small-stream oracle](../../src/poa/tests/choices.rs) enumerates
complete alternatives independently.

## Which read owns a path after reordering?

The [diverse order](../graph.md#choose-a-batch-order) permutes indices.
The key (length, bytes, index) gives a total order. In a batch of n > 0
reads the seed occupies position `(n − 1) / 2` rounded down. Move that
index to the front, then sort only the remaining indices by decreasing
unit distance to that seed, breaking ties by increasing bytes and index.
Even identical empty records occupy different positions. Permuting the
input can change the index used to break a tie between equal words.
It cannot change the resulting sequence of words fed to the aligner.

Let p(j) be the input index at construction step j. Ordinary progressive
construction stores exactly one path for each j. Moving that path to slot
p(j) writes each slot once because p is a permutation. The move preserves
the sequence of IDs in each path, so counting visits to any node or edge
gives the same sum. A row still has the same bytes in the same columns.
The next addition sees the same target graph and appends at index n.
A selector that reads the restored paths in sequence can still depend
on input order. These facts give no guarantee about the quality of a
particular backbone or its alignments.

## Which word does estimation return?

Each [batch](../../src/poa/consensus/robust/template.rs) appends one
owned copy after checking both the next count and the byte limits.
An empty record consumes one slot. The incremental builder stores
paths spelling those same words. Thus an input-order batch can pass
its observations straight to the fit, while a graph call reconstructs
them in path order. Both first check the graph dimensions and Incoming.

There are two [draft states](../../src/poa/consensus/robust.rs).
With complete agreement, keep Incoming. Outside the detailed domain,
keep the supported baseline. In both cases its spelling is the estimate.
In the remaining case a proposal holds a word and a supported answer.
The estimate takes the word even when revision has stopped. Only walk
selection goes on to the final decision. In particular the graph for
`AA, AB, BC, CC` under the default prices can spell exactly the four
observations. The estimate `AC` has no path to replay. Its bytes confer
no traversal counts. The [executable example](../../tests/consensus.rs)
enumerates the spellings and checks the separate supported result.

## Which scores may be grouped?

In a single [polishing pass](../../src/poa/consensus/robust/baseline/polish.rs)
fix the draft, alphabet, band, weights and candidate edits. Every copy
of a complete observation now makes the same decision. A declined pass
discards all scores. Checking distinct observations in order of first
occurrence finds the same first decline. A successful pass adds one
rounded integer gain per applicable observation and candidate. For k
copies this gives k times the **rounded** gain. Rounding a scaled
logarithm instead could change a tie. The ratio clamp bounds a single
gain in magnitude by 142,000. Every subtotal covers at most 512
observations, so each product and sum fits a signed 64-bit integer.
Disjoint groups start from zero and merging their sums once gives
the same candidate scores. Fitting the weights still uses all reads.

The [detailed fit](../../src/poa/consensus/robust/fit/observations.rs)
can give two identical observations different scales. It processes
each separately. Here the ratio clamp and multiplier bound each rounded
gain by 472,000, again safe for every subtotal. Floating point addition
can depend on grouping. For each observation save the count updates in
the same reverse position order as the serial loop. Visit occupied slots
in input order, adding one log likelihood and replaying each individual
update before advancing. Induction on this sequence gives the serial
accumulators for the same elementary arithmetic. This argument assumes
successful storage and a fixed build. Parallel execution needs extra
scratch space and does not provide an accuracy guarantee.

## What does a projection guarantee?

[Robust](../graph.md#robust-consensus) forms a draft from read paths.
The draft can contain a combination of bytes the graph cannot spell.
Projection finds a walk minimizing global unit edit distance to that
**draft**. For example, after reads `empty, AA` the graph spells only
those two words. Both cost one edit against `A`. Returning the empty
walk is optimal for this projection but two edits away from `AA`.

The [ordinary projection](../../src/poa/consensus/robust/project.rs)
uses the global graph aligner with mismatch 1 and gap price k for k
bytes. An available walk spelling the draft already has price zero.
Keep its identity when supplied. Otherwise take the aligner's walk
at price zero or outside the secondary table budget.

For a positive price within that budget, use a second criterion. Let
N be the read count. Each traversed edge with count c contributes
`2c − N`. If the total edit distance from the baseline to all reads
is at most N times the baseline length divided by twelve, replace N
in each contribution with the destination byte support, zero at the
sink. The second criterion favors a larger sum. This convention uses
the same evidence for all walks in this comparison.

For prefix length i and vertex v, store the least cost to end at v and
the largest secondary sum attaining that cost. Source starts at (i, 0).
Each candidate appends one of the following to a winning prefix.

| Move | Previous state | Added cost | Added secondary score |
| --- | --- | ---: | --- |
| Pair with byte v | i − 1, parent u | 0 on equality, else 1 | contribution of u → v |
| Graph byte only | i, parent u | 1 | contribution of u → v |
| Draft byte only | i − 1, v | 1 | 0 |

Omit moves with negative indices. Adding the same pair of increments
preserves the order of two prefixes. Each possible last move decreases
i or moves to a lower rank on the same row. Induction in that order
establishes both claims for every state. At the last row append the
real sink edge and its contribution with zero edit cost. Include a
direct source edge if it exists. This is a complete list of endings.

Break remaining ties by table order above, then smaller predecessor
ID. At the sink prefer smaller predecessor ID. Recovery follows those
same choices, consuming each graph byte at most once. The source can
have a remaining draft prefix which contributes no IDs. With at most
131,072 byte nodes and 512 reads, absolute secondary sums are at most
`2 × 512 × 131,073`, within `i32`. The position and move code
`3 × parent + move` fits `u32`. Projected IDs go through the same
supported-walk checks as a user submission. The [tiny oracle](../../src/poa/consensus/robust/project/tests.rs)
enumerates scripts and walks independently.

The ordinary projection gives the minimum edit price d before the
second pass. At vertex v let a and b be the shortest and longest
prefix lengths ending there, counting v. Each is one plus its
respective extreme over incoming neighbors, starting at zero for
the source. A route consuming i draft bytes and j graph bytes costs
at least the absolute difference of i and j. Every prefix of every
route at price d therefore satisfies

    a ≤ i + d,    i ≤ b + d.

The second pass discards leading ranks while b + d < i and trailing
ranks while i + d < a. As i increases the first exclusion remains
valid. As i decreases the second remains valid. Lengths can vary
nonmonotonically across ranks, so the solver keeps all intervening
ranks. Both inequalities include equality. The source, real endpoint
edges and every transition between retained cells remain available.
Every winning route therefore survives with the same cost, support
and tie keys. Scores for an absent parent are unreachable, even if
that parent appeared on an earlier row.

The baseline can also use `2c − N` alone, breaking ties by the sum of
raw counts, then the additive ID order. For B input bytes all traversals
including endpoints sum to B + N. Multiplying the first score by
B + N + 1 before adding raw counts preserves both priorities. This
standalone vote has no draft edit criterion.

## Why does the position of a gap matter?

The [segment model](../../src/poa/consensus/robust/segments.rs) masks
long gaps before scoring short changes. It charges 4 per mismatch and
the smaller of `2 + 3k` and `19 + k` per gap of length k. A minimum
price alone does not determine a mask. For example, aligning `GTGGCCG`
to `ATG` can place four inserted bytes before the final match or after
it. Both scripts cost 18. In a longer repeat, moving the gap can change
which read bytes are compared in a segment.

The internal worker therefore permits the same global grid search on
targets without hardware vector instructions. It uses the existing
[recurrence and traceback](advanced-affine.md) and the usual price,
dimension and storage checks. This keeps a hardware dispatch choice
from changing the evidence used here. It places no additional tie
requirement on the public pairwise aligner.

## Can a change be bounded without the original?

Let a and b be two supported spellings and T any proposed original.
An edit script from b to a followed by one from a to T witnesses
`d(b,T) ≤ d(a,T) + d(a,b)`. Thus a small movement bounds the possible
loss relative to that particular answer. Two accurate answers can
also be close, so a short distance alone gives no direction of change.

The [local correction](../../src/poa/consensus/robust/splice.rs) can
spend up to four edits on parts between common nodes of two walks.
Common nodes occur in the same order, by strict rank growth. Taking
one whole part or the other retains each adjoining edge. Concatenating
the independent edit scripts gives a global script costing at most the
sum charged. Global alignment may find a cheaper one.

For each exact spend keep the greatest total gain among positive-gain
parts processed so far. A downward scan reads the previous layer
because charged costs are positive. Skipping the current part or taking
it once exhausts all possibilities. Equal gains at a fixed spend favor
the earlier list of part indices in lexicographic order. Neither tied
list can be a strict prefix of the other at equal spend. Appending
common future choices preserves their order. Prefer lower total spend
across equal final gains. This optimizes the sum of the separate gains,
which need not predict the joint effect on a read.

This bound applies only to that local correction relative to its
baseline. Other branches can make larger changes. Draft generation,
likelihood fitting and the final decision among alternatives are
heuristics. Even an exactly projected walk can be the wrong one.
