# Which consensus walks can edge scores select?

Start with the [progressive graph](../graph.md#grow-the-graph). A read
contributes one count to each step of its path, from the source to the
sink. Even a read of length zero contributes one step. Every byte-to-byte
edge goes to a strictly later column. The endpoint edges put the source
first and the sink last. A node's stable ID need not increase along a path.

## What survives a failed addition?

An [addition](../../src/poa/mod.rs) first solves on the old target.
The returned alignment belongs to that target. A second path, built by
[staging the edit script](../../src/poa/update.rs), belongs to the read.
Induct over the consumed bytes. A deletion advances only the old path.
A pair contributes the ID for this byte in the old column, creating it
only when absent. The script never revisits that column. Each insertion
creates a distinct column before the next old step, even a deletion, or
at the end. Their insertion ranks never decrease. Merging at these ranks
in query order keeps the old relative order and makes the new path
strictly increasing. Reading its labels gives exactly the consumed bytes.
New byte IDs start at the old node count plus one. New column IDs start
at the old column count. Both advance in creation order, subject to
checked sizes and the reserved sink ID.

Consequently a read has one outgoing step per visited ID, including the
source. In a sorted unique edge store each marked pair matches at most
once. There are K + 1 marks for K bytes. If all are found and no new
objects were planned, checking every marked edge and node increment,
then reserving one path slot, suffices. Applying those increments and
appending the path cannot return an error. Otherwise the sorted union
keeps each unmarked edge, increments each coincidence and inserts each
missing step at count one. Build the new counts, ranks and target
separately. Checking the inverse ranks and every byte edge rules out
a cycle through aligned alternatives, even across different paths.
Reserve the path slot before installing the result.

Until these checks succeed the owner has exactly its old paths, columns,
labels, counts and next IDs. A failed optional reservation can still lead
to success by a smaller allocation. Any **returned error** leaves the
logical state unchanged. The next successful attempt with the same
alignment and inputs gives the same result as a clean addition. Worker
buffers and spare capacity may differ. This argument assumes fallible
allocation and checked arithmetic at the stated boundaries. It excludes
panics and process aborts.

Walking the columns now consumes the next ID of a row exactly at its
column. Old rows can gain gaps, while their ungapped bytes and IDs stay
fixed. A [snapshot](../../src/graph/dag.rs) copies the target arrays
and has no access to the owner's votes. The
[allocation test](../../tests/graph_memory.rs) compares the whole owner
before retry, after retry and after another new ID allocation. It also
queries a snapshot after dropping the owner.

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

If a strict majority of paths use the **same IDs**, each of their steps
has a strict majority at its destination. Any one read can cast at most
one incoming vote there. The winner at the sink and each earlier choice
are therefore forced, including for a direct edge. Equal spellings need
not have the same IDs. With the prices above, `A, AC, AA, AA, AAC, AA, AA`
can give `A` despite four copies of `AA`.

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

The callback order follows from building one list per destination.
For fixed v the sorted pairs arrive in increasing order of u. Prepending
reverses that subsequence and preserves every edge exactly once. Visit
vertices in target order, then the sink. Score before testing predecessor
reachability. An error stops the scan there. Only after finishing a list
can its head be reused for the winning edge. Later offers need the
winner and its total, and recovery calls no scorer.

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

## When is a proposal eligible?

Keep the word, supported answer, origin and stop flag together.
[Estimation](../../src/poa/consensus/robust/estimate.rs) starts with
one proposal. A contained word or bridge skips the equal-length
revision. Otherwise try it even for a stopped proposal. Then try
regional marks only if the **current** proposal is still live and has
regional or revised origin. At either step a decline preserves all four
fields, success replaces them together and a hard failure propagates.
Thus these outer tests can neither invent a word nor revive an earlier
answer independently of its word. Which inner models propose a change
depends on the observations and arithmetic.

[Final choice](../../src/poa/consensus/robust/choose.rs) first projects
the word, keeping a prior walk that already spells it. In order, the
possible overrides are a flank adjustment, the baseline on a dominant
letter, a stopped answer, the baseline on a distant projection, the
baseline on strong opposition, the baseline on a small adverse change,
a compromise and Incoming. An enabled optional search that finds no
candidate passes control to the next test. If nothing succeeds keep the
projection. No ordering over *all* walks follows from these tests.

For a compromise, retain the first occurrence of each candidate
spelling at distance one from both incumbents. The pool contains the
generated common-ID splices and projections of short joins. Remove
the largest floor(N / 5) read distances for each eligible word. Minimize
the remaining sum, then maximize raw support, then prefer the earlier
candidate. A scan keeping the best key so far implements exactly that
order. Membership comes from the original walks, validated splices
and projections. Neither read errors nor fitted scores replace the
edge counts.

## What can two columns tell us?

Take two-byte reads, mismatch 2 and gap price 5 + k. A paired alignment
costs at most four. Leaving the diagonal and returning costs at least
twelve. By induction the only columns are the original two. The next
ID goes to the first occurrence of a byte in its column. Each internal
edge identifies exactly one observed word. For word xy its three counts
are the frequency of x in column one, of xy, and of y in column two.

In this case unit edit distance equals the number of unequal positions.
A single edit preserving length must be a substitution. Thus the
[plurality](../../src/poa/consensus/robust/baseline.rs) test passes,
preferring the Incoming byte and then the smaller byte on a column tie.
Complete agreement already gives that answer. Otherwise the baseline
is a nearest word, with ties by last ID then first ID. There is always
a word agreeing at the first position, so the price is at most one.
The fits requiring 40 or 64 bytes and joins requiring at least nine
bytes cannot run. If plurality moved off the graph the initial estimate
keeps Incoming as its supported answer and the plurality as its word.
For a supported plurality the baseline itself spells the estimate.

For an unsupported word at depth up to seven, the
[comparison](../../tests/consensus_paths.rs) checks that eight times
baseline loss exceeds twice the depth. This also rules out the
twelvefold test. Every cheapest script uses two pairs. The constant
penalty for three edges cancels, leaving maximum raw support, then
the two IDs in reverse order. Distances between these walks are at most
two. The only possible veto is a return to the baseline if the offer
spells Incoming, loses on at least four fifths of the reads and has
greater total loss. The comparison rules that out per input.

Over A, C and G the test uses all orders through four reads and one
sorted order of every multiset of five through seven reads. Among
18,105 streams there are 360 unsupported drafts. Support leaves 324
ties and 36 unique winners. It changes the ordinary nearest choice 75
times. This predicts the final ID path and counts directly from the
observations in this domain.

## When is the generating word forced?

Consider a successful call reaching final choice. Write q for the
draft, w for its nearest supported offer and z for the actual answer.
For any proposed original T and any supported spelling y, concatenating
scripts and using the defining inequality for w gives

    d(z,T) ≤ d(z,w) + d(w,q) + d(q,T)
           ≤ d(z,w) + 2 d(q,T) + d(y,T).

For supported T take y = T. If every other supported spelling is
strictly farther from T than this bound, z spells T. Equal bytes can
still come from different ID paths.

There is also a sufficient test independent of the final answer.
Assume T is supported and every other spelling is more than
`2 d(q,T)` away from T. Then w spells T, by the same calculation
with no final movement. Suppose T differs from the baseline by one
through four edits and its total distance to the reads is no larger.
The first three overrides require a larger movement. Each of the
next three needs a strictly worse read total. The last two require
zero movement from the baseline. All fail. The answer spells T.

The read-total hypothesis matters. Use mismatch 2 and gap price 5 + k
on `ACCCCC, ACCCT, ACCCCT, ACCCT, ACCCT`. Let the third read be T.
It is also the draft, with projection price zero and raw support 27.
Incoming and the baseline spell `ACCCT`. Their read loss is three
against four for T. The baseline differs by one edit, the small-change
allowance is zero and eight times three is at most 25. The adverse
change is rejected. Robust returns `ACCCT` with support 26.

Other [small examples](../../tests/consensus_paths.rs) isolate different
questions. Reversing `A, C` changes both answers. For `empty, A, AA`
both choose `AA` at total distance three although `A` costs two.
Incoming can spell `CAA` after `AA, CAC`, and Robust can do so after
adding an empty read. A supported answer can be new. None of these
rules estimates a calibrated probability of being correct.
