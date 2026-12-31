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
