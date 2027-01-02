# Exact scores and reproducible walks on a graph

[Graph alignment in Rust](../graph.md) shows how to prepare a graph and read the resulting walk.

Align a query `A` globally to the path `AA`. With free matches, either deletion gives the minimum. Matching immediately and deleting the second byte gives the right **score**. Bitfront deletes the first byte and matches the second. Walking backwards, a pair takes priority over a deletion.

This distinction matters when [adding a read](../../src/poa/mod.rs). The paired node gains support. Two equally cheap answers can change which node the next read encounters. The [graph worker](../../src/graph/adaptive.rs) can choose a different algorithm for each read, so each algorithm must preserve the same backward decisions.

```rust
use bitfront::{Op, graph::Aligner, poa::Graph};

fn main() -> Result<(), bitfront::graph::Error> {
    let mut g = Graph::from_read(b"AA")?;
    let mut a = Aligner::new(2, 5, 1)?;
    let hit = g.add(&mut a, b"A")?;
    assert_eq!(hit.score, 6);
    assert_eq!(hit.walk, [1, 2]);
    assert_eq!((hit.runs[0].op, hit.runs[1].op), (Op::Delete, Op::Match));
    assert_eq!(g.paths().last().unwrap(), [2]);
    assert_eq!(g.node(1).unwrap().support, 1);
    assert_eq!(g.node(2).unwrap().support, 2);
    Ok(())
}
```

## Cuts and prices

A cut names the last graph byte consumed, or the source before the first byte. A cut can start or end the charged part of a path. The sink has no byte. Let $i$ count query bytes consumed and let $v$ name the cut.

| Rust call | Allowed initial cuts | Allowed final cuts |
| --- | --- | --- |
| `align` | Source | Cuts with an edge to the sink |
| `align_prefix` | Source | All cuts |
| `align_infix` | All cuts | All cuts |

All three consume the whole query. The `score` calls use the same choices. For each of these objectives, `TwoPieceAligner` can charge either of two affine prices per gap. The [overlap](#which-overlaps-are-legal) and [local](#where-can-local-alignment-restart) objectives also allow free query flanks.

Write $H(i,v)$ for the cheapest prefix. Keep $I_f(i,v)$ for a query insertion and $D_f(i,v)$ for a graph deletion on each line $f$. Line $f$ charges $o_f+n e_f$ for $n>0$. Write $a_f=o_f+e_f$ for its first byte. A pair costs $c(i,v)$, zero on equal bytes and the mismatch fee otherwise. The [scalar calculation](../../src/graph/scalar.rs) takes the following minima over real incoming edges $u\to v$.

$$
\begin{aligned}
I_f(i,v)&=\min\{H(i-1,v)+a_f,\ I_f(i-1,v)+e_f\},\\
D_f(i,v)&=\min_{u\to v}\{H(i,u)+a_f,\ D_f(i,u)+e_f\},\\
H(i,v)&=\min\{\min_{u\to v} \bigl(H(i-1,u)+c(i,v)\bigr),\ \min_f I_f(i,v),\ \min_f D_f(i,v)\}.
\end{aligned}
$$

Missing moves have infinite cost. Each allowed initial cut offers zero at row zero. With a free start, a paid deletion along that row can only extend along it or return to an already free cut. The table can leave those deletion fields absent. A later row always has to pay for graph bytes it deletes.

Closing a gap returns to $H$ for free. This permits opposite gaps in succession. Splitting one uninterrupted gap between lines cannot beat the cheapest whole line. Among the pieces, take one with minimum extension. Using it for the whole gap costs at most the sum of the extensions and needs only its own opening. A line that is expensive now can still win later. For instance, $3n$ wins at length one, ties $4+n$ at two, and loses at eight.

First choose the smallest stable end ID among ties. The [backward cursor](../../src/graph/trace.rs) then tests pairs before deletions before insertions. Within a gap it considers all tying lines and tests extensions before openings. Otherwise tied graph steps use the smallest predecessor ID. This includes the predecessor just **outside** an infix. Topological order and the order of the edge list have no vote.

**What a gap remembers.** Suppose the cursor has consumed $n$ bytes of one gap backwards from a completed price $z$. At the new cut $u$, retain line $f$ exactly when its paid price there plus $n e_f$ equals $z$. At entry this tests every line against the completed price. If the next extension wins, intersect those marks with every tight extension on its chosen edge. This gives the same test with $n+1$. One direction adds the extension. In the other direction the best paid offer at the intermediate cut is at least as good as that extension, and following the fixed suffix cannot improve on $z$. Both inequalities must therefore be equalities. The argument for a positive local score subtracts the extension instead. A positive endpoint excludes truncation on such a suffix.

When no extension qualifies, some marked price must have an opening. Each active paid field was attained by one of the two moves. The opening plus the selected extensions charges the cheapest whole run, since a cheaper line could follow the very same edges. The preceding completed state cannot tie a paid gap in that direction. Otherwise merging would be no more expensive, by the minimum-extension argument above, and an extension would have qualified. Thus reversing the selected IDs and coalescing edits charges each gap once. The steps terminate because a pair or insertion decreases the query row, and a deletion decreases topological position. These arguments require all tight predecessors at each comparison, including across a reloaded border.

## Which overlaps are legal?

A cut names a particular vertex, even when several paths enter it. Let a complete path spell $T$ of length $n$ and the query $Q$ have length $m$. A charged subpath from cut $u$ to cut $v$ spells $T[a..b]$. Charge $Q[i..j]$ against it. Write $q_p,q_s,g_p,g_s$ for the four allowances.

Define $P(v)$ as the shortest number of graph bytes from the source **through** $v$, and $S(v)$ as the shortest number **after** $v$ to a legal stop. In forward order set $P(\mathrm{source})=0$ and $P(v)=1+\min_{u\to v}P(u)$ at byte vertices. In reverse order take the minimum of zero for a direct sink edge and $1+S(w)$ for each byte successor $w$. These are the [two distance passes](../../src/graph/clipped.rs). Each minimum is attained because every vertex is on a complete path. In particular $S(v)=0$ exactly at the cuts with a sink edge, even if they can also continue.

| Boundary cell | Allowed when |
| --- | --- |
| Start $(i,u)$ | $i=0$ and $P(u)\le g_p$, or $u=\mathrm{source}$ and $i\le q_p$ |
| Stop $(j,v)$ | $j=m$ and $S(v)\le g_s$, or $S(v)=0$ and $m-j\le q_s$ |

**Necessity.** An actual prefix gives $P(u)\le a$ and an actual suffix gives $S(v)\le n-b$. Skipping any query prefix forces $a=0$. Skipping any query suffix forces $b=n$. These are exactly the two tests above.

**Sufficiency.** Attach an attaining prefix at $u$ and an attaining suffix at $v$. Each attachment shares the indicated vertex, which is counted only once. A repeated vertex elsewhere would form a directed cycle. This constructs a single complete path with both allowances satisfied. The same construction works for $u=v$, including an empty charged walk with insertions, and for a direct source-to-sink edge. It would fail if one combined a short prefix at one vertex with a continuation at a different vertex carrying the same byte.

For example, two arms spell `AB` and `CFB` with distinct final `B` vertices. With one free graph prefix byte, only the short arm can start a zero-cost `B` match, even when the longer arm has the smaller end ID. If the two final vertices are fused, the short prefix can reach the shared `B` and any of its outgoing paths. No difference of IDs or topological ranks measures either flank.

**Initialization and termination.** Give each allowed start $H=0$ with all gap fields absent. Elsewhere use the cost recurrence, including deletions on row zero and insertions at the source. At a free axis cell a paid arrival loses strictly. A gap crossing the cell could instead start there, pay its opening once and avoid every earlier extension. Positive extensions make discarding that arrival safe on both lines. Inspect the eligible stops on every row, including row zero. Choose the least triple of cost, end ID and query end. Trace to an allowed start. In the completed state on an axis, zero identifies precisely such a start. At an interior zero the trace must still follow free matches.

For `XA` against `YA` with $q_p=g_p=1$ and the other allowances zero, seeding the entire $1\times1$ rectangle would align just `A` at zero cost. The two-axis test excludes that seed. With mismatch two and gap $3+n$ the answer costs two. The analogous illegal interior stop arises for `AX` against `AY` with one free suffix byte on each side.

**Reductions.** With the query anchored, starts are confined to row zero and stops to row $m$. Zero graph allowances select the source and direct stops, a free graph suffix admits every end, and two free graph flanks also admit every initial cut. These are precisely the three rows of the earlier mode table. The query-end key is constant, so the same endpoint and backward decisions recover every ID and run.

## Where can local alignment restart?

Let $r>0$ reward an equal pair and $x>0$ penalize a mismatch. Write $s(i,v)=r$ on equality and $-x$ otherwise. Use $[z]_+=\max(0,z)$. Set all fields on row zero and at the source to zero. At each byte vertex the [wide recurrence](../../src/graph/clipped.rs) computes

$$
\begin{aligned}
I_f(i,v)&=\max\{[H(i-1,v)-a_f]_+,[I_f(i-1,v)-e_f]_+\},\\
D_f(i,v)&=\max_{u\to v}\{[H(i,u)-a_f]_+,[D_f(i,u)-e_f]_+\},\\
H(i,v)&=\max\{0,\max_{u\to v}(H(i-1,u)+s(i,v)),\max_f I_f(i,v),\max_f D_f(i,v)\}.
\end{aligned}
$$

Only $H$ restarts. Zero in a paid field means no positive arrival. A gap extension strictly decreases a positive offer and cannot turn a nonpositive offer positive. The next opening must still pay $a_f$. For example, with reward two, mismatch two and gap cost $2n$, `AXBB` against `AYBB` scores zero after `AX` and `AY`. The best region is the final `BB`. Keeping a paid state through the reset would let a later gap evade its opening.

**Why per-field maxima suffice.** Induct on row and then on topological position. An attaining predecessor for a pair, deletion or insertion extends along the corresponding legal edge or stays at the same cut. It supplies an actual script. Conversely every nonempty script ends in one of these moves. A nonpositive prefix can be discarded at its cut. A gap in progress with nonpositive value only gets worse until it closes. Thus discarding it loses no positive optimum. The operation and the line determine the adjustment to each predecessor, so taking an extremum commutes with that adjustment. At a join the witnesses for $H$, $D_1$ and $D_2$ may be different paths. A single traceback follows one attaining field and one edge at a time. Every resulting subpath extends to a complete path. The same induction with minima and the permitted axis starts proves the overlap recurrence.

Select the largest $H$ anywhere. On a positive tie choose the earliest query end, then the smallest stable graph end ID. Walk backwards with the cost priorities above. At a positive penalized step of value $h$ the predecessor must have exactly $h+\mathrm{penalty}$, so a truncated zero cannot introduce a new tying step. A rewarded pair can come from zero. On reaching a completed zero, restart wins over all zero-valued predecessors. When the maximum is zero, choose row zero at the source with two identical cuts and no edits. The six equal pairs and one deleted byte in `xxABCDEFy` against `zABC!DEFww` give $6\cdot 2-2=10$ on query $[2,8)$. Minimum ten accepts it and eleven rejects it.

**Two orders on the same pairs.** Let a graph spell either the single byte `A` at ID 31 or `C` at ID 7. For query `AC` with one free byte at each query end, overlap has two zero-cost matches. It takes ID 7 at row two. Local alignment takes ID 31 at row one because either match earns the same reward. Both choices use a real spelling, and neither uses the numerical order of the vertices to infer a path.

**Representability.** With $i$ query bytes a path earns at most $i r$. The product of two machine-sized unsigned values fits in 128 bits on supported targets. Subtractions clamp at zero. Check the maximum against `usize::MAX` before applying a similarity threshold. For costs, nonnegative charges mean a value already above machine range can never contribute to a representable minimum. Saturating wide addition preserves the exact machine maximum. An exhausted narrow range proves nothing about either cutoff.

## Which query strand wins?

Let $Q$ have length $m$ and let $R$ reverse the order of bytes and
complement each one. On the [accepted DNA alphabet](../graph.md#select-a-dna-query-strand)
each case-preserving complement is its own inverse or belongs to a pair.
Thus $R(R(Q))=Q$. Reversing maps the cut at $i$ to $m-i$. The interval map
$[a,b)\mapsto[m-b,m-a)$ reverses the two cuts and is an involution, even
when $a=b$. The slice $R(Q)[a:b]$ equals $R(Q[m-b:m-a])$. This explains
why replay keeps the graph walk and edit script in their existing order.
The equality test is literal in both calls.

Skipping $a$ bytes at the start and $m-b$ at the end of $R(Q)$ skips
$m-b$ original prefix bytes and $a$ original suffix bytes. Exchanging
the two query allowances therefore gives exactly the allowed flanks.
The anchor test still applies to the *oriented* query and forward graph
together. Reversing the query changes neither the graph allowances nor
the cuts that define a graph prefix or infix.

For each requested orientation take the ordinary canonical optimum.
The candidate space is the union of those two sets of alignments,
labelled by orientation. Compare costs in increasing order or local
similarities in decreasing order, and put forward first on equal values.
No endpoint or edit priority crosses the strand boundary. The winning
ordinary traceback is already canonical. The score-only comparison uses
the same values and needs no walk. If a bounded call misses, every
alignment on that strand fails the inclusive test. A hit on the other
strand therefore wins. Two misses mean no winner. This argument also
covers minimum similarity zero and a maximum cost of `usize::MAX`.

An error supplies no such exclusion. For example, an exact forward cost
can coexist with an unrepresentable reverse cost on an unbounded call.
[Selection](../../src/graph/strand.rs) validates the full DNA query before
either solve, then propagates the first failure in forward, reverse order.
It keeps the caller's threshold unchanged and traces both distinct
requests for placements. It reuses the forward result only if the bytes
**and** mode including all allowances agree. Graph, prices, bound and
operation are common by construction. Reusing that single evaluation
preserves its error, miss or winning forward hit. Equal bytes alone fail
for `ACGT` against `ACG` with query limits $(1,0)$. At cost zero,
forward cannot skip the final T. Reverse can skip it, so its oriented
interval is $[0,3)$ and the original interval is $[1,4)$.

For a [gapped local example](../../tests/graph_limits.rs), align
`AGTCTT` against `ZGNNNNNACY` with reward 12, mismatch 20 and gaps
$3n$ and $4+n$. The reverse complement `AAGACT` earns 36 for
`GAC` and spends nine crossing the five literal Ns. Fewer than three
matches cannot earn 27. The consumed query is $[2,5)$ oriented and
$[1,4)$ original. The script stays `1=5D2=` in graph order. A
minimum of 27 accepts this path and 28 rejects it.

## How can one entire walk be excluded?

Take the ordinary canonical winner and call its charged ID list $W$.
For every cut $v$ define $B(v)$ to be the prefix of $W$ through $v$
if present and the empty list otherwise. A DAG visits each ID at most
once. A single pass over topological ranks can mark every member and
its preceding member, with a separate mark for the first byte.

The [second search](../../src/graph/alternative.rs) keeps two copies
of every completed and paid gap field. The free copy admits every
history. The restricted copy admits exactly those histories whose
charged list differs from $B(v)$. The restriction propagates **backward**
as a deterministic choice of which predecessor field to read.

* A start or restart has empty history, so it is legal in the restricted
  copy exactly at cuts on $W$. Query insertions preserve the copy.
* A pair or deletion on edge $u$ to $v$ appends $v$ to a history at $u$.
  Off $W$, that nonempty result necessarily differs from $B(v)$.
  Use the free predecessor.
* At the first byte of $W$, exclude precisely the empty histories at
  every predecessor. All of those cuts precede $W$ in rank, so their
  restricted copies implement this test, regardless of the left cut.
* At any later byte of $W$, equality requires the previous charged
  byte to be the preceding member of $W$. A nonempty history at $u$
  ends in $u$. Read its restricted copy if $u$ is that member and
  the free copy otherwise. A deviation before a merge thus survives
  arbitrarily many further common bytes.
* At a legal end use the restricted copy if $W$ is empty or the cut
  is its last byte. All histories at other ends already differ.
  This retains shorter prefixes and longer continuations.

These equivalences give induction on query row and topological rank.
Every remaining history contributes to the appropriate field.
For a fixed reverse move the predecessor copy is predetermined. It
adds no tie key. Take the ordinary best in each field separately,
including every paid line, and trace the usual attaining transitions
in their original order. An opening and extension use the same copy
rule. A tied split of a whole gap can be joined without changing its
list of IDs. Extension still has priority. Apply the original endpoint
order within each orientation, then compare orientations with forward
first on equal values. Excluding $W$ only on the winning strand would
allow an identical walk to return on the other strand.

On the cost axes a paid arrival can now be essential. With an empty
query and free graph flanks, dropping a deletion can change a nonempty
walk into the excluded empty one. Keep these arrivals. For local
alignment only completed fields may restart, and only when the empty
history is admitted. A nonpositive prefix discards its history. Paid
fields continue only at positive similarity. At any positive endpoint
the same affine dominance holds because improving a live predecessor
cannot make a later positive prefix fail. A zero end is never a local
competitor. If the best primary similarity is zero, there is no
positive placement in any requested orientation.

An unreachable field is distinct from a reachable cost above the
machine maximum. All charges are nonnegative. Clamping a reachable
cost to one more than that maximum preserves every representable
decision and distinguishes unbounded overflow from actual absence.
Similarity obeys the reward bound above. The threshold is applied to
each orientation unchanged. A refusal or overflow fails the request.

A complete global walk is forced when the edge count is the number of
non-source vertices including the sink. Each has positive indegree, so
all have exactly one predecessor. Following those predecessors from
the sink determines the whole list. Otherwise a row of the second
search takes linear time in the prepared graph. Complete checkpoints
and a single active slab use [the same spacing](../../src/graph/trace.rs)
as ordinary wide traceback with twice the width. Keep both copies,
rank, tying lines and current restriction at seams. Each layer is
filled at most twice per attempt. With $V$ cuts, $E$ edges and $m$ query bytes this
costs $O((m+1)(V+E))$ time and $O(V(1+√m))$ temporary cells. The
[small independent reference](../../src/graph/tests/walks.rs) instead
enumerates complete scripts and groups them by the full list.

### When do all the prices fit in 32 bits?

Let $n$ count real bytes, $m$ query bytes and $d$ the largest of the
mismatch price, local reward and the price of opening each gap **with**
its first extension. This covers each extension too. At query row $i$
and topological rank $v$, every finite offer is at most $d(i+v)$.
Starts have value zero. Each pair or gap byte increases the sum of
the two coordinates by at least one and adds at most $d$. A local
penalty can only reduce the value or discard the history. Closing
a gap preserves the value. Taking an extremum selects an existing
offer. This applies to both copies, both gap lines and even offers
that lose. Restricting predecessors cannot invalidate it.

The [storage test](../../src/graph/alternative/price.rs) requires
$d\max(1,m+n) < 2^{32}-1$. This leaves the top value for unreachable
fields and covers conversion of every fee even if both inputs are
empty. Saturating the test product in 128 bits can only reject the
short representation on overflow. Recovery widens exact values and
translates the unreachable marker before testing tied transitions.
On equality or failure of the strict test, use 128-bit fields from
the start. The checkpoint boundaries and selected ranks are identical
for either representation.

### Narrow global trials

Number the source and $n$ real bytes by topological rank $0,\ldots,n$.
Every byte step increases the rank. At a cut of rank $v$, at most $v$
graph bytes have been consumed and at most $n-v$ remain. For a price
limit $k$ let $r$ be the largest gap length it can buy on either line.
The cost of a gap of length $a+b$ is at most the sum of the costs of
two gaps of lengths $a,b$. For instance, following the lower of the
two extension rates chosen by those gaps pays just one opening.
All charges are nonnegative. A global alignment through $k$ therefore
inserts at most $r$ query bytes in total. At **every** cut, including
inside an open gap,

$$i \le v+r,\qquad m-i \le n-v+r.$$

Store ranks starting at $\max(0,i-r)$ in a row of $b=n+1+2r-m$
positions clipped at $n$. Where $i<r$ this can admit extra ranks.
Each qualifying history remains in the stored interval, with all its
predecessors, paid fields and restriction choices. Thus the same
optimal values and tie order through $k$ survive. Read every incoming
arc. A rank outside the row is unreachable. Each active rank is written
before use, and the unused tail corresponds only to ranks above $n$.
Recovery recomputes each origin from its absolute query row, including
at a checkpoint.

The [caller](../../src/graph/batch/alternatives.rs) tries a cap up to
eight cost units above the winner, clipped to the caller's limit. The
read length and width tests only decide whether to try it. A hit wins
against every omitted history on **either** requested strand. A miss
is conclusive only at the caller's actual bound. Otherwise discard the
temporary rows and retry at full width with the original request.
On unbounded calls, skip the trial unless even inserting the entire
query and deleting any complete spelling has a representable price on
one line. This prevents a cheap competitor on one strand from hiding
an overflow on the other. Failed allocations still propagate.

The trial takes $O(V+E+(m+1)b+A)$ time for $A$ incoming arcs counted
over retained ranks and rows, and $O(V+b(1+√m))$ temporary cells.
The worst case including a retry retains the full search bounds.
The [tests](../../src/graph/tests/walks.rs) force narrow recovery against
complete scripts and the full search with different checkpoint spacings.

## Can clipped queries use packed strips?

Keep the full graph width. An expensive query row can precede a future restart. A cheap overlap can skip query bytes that a whole-query bound would require it to insert. Therefore neither mode uses a whole-query mask, launch filter, intermediate-row failure test or wavefront. Overlap uses the [cost kernel](../../src/graph/strip/kernel.rs) below, starting the source tile with zero through the free query prefix. It uses the same strict cost ceiling as a whole-query strip.

**Common units.** For a packed trial divide the mismatch, both opening and extension charges and any match reward by their positive greatest common divisor $d$. The original gap of length $n$ costs $d$ times the smaller-unit price, including at a crossover. Multiplication by $d$ preserves order and equality, commutes with taking extrema and satisfies $d[x-y]_+=[dx-dy]_+$. Thus every finite field, zero restart, winning endpoint and attaining predecessor has the same interpretation. Leave the threshold in the original units. Multiply the trial score back with checked arithmetic before comparing it. For example, a similarity of three in units of ten qualifies at 30 and fails at 31. If restoration overflows, retry in wide arithmetic to apply the original overflow rule.

The [local kernel](../../src/graph/strip/region/similarity.rs) uses eight lanes of unsigned 16-bit similarity. Write $B_i$ for the maximum of zero, the pair and the deletion arrivals at one vertex. For each insertion line, the first lane takes the best opening or extension from the incoming border. Later lanes start with $[B_{i-1}-a_f]_+$. In three rounds shift by $d=1,2,4$ lanes, subtract $d e_f$ clamped at zero, and take the maximum with the unshifted vector. After each round the covered window doubles. The right half contributes its old value. The left half pays for $d$ extra extensions. Clipping $d e_f$ to 65535 before subtracting it has the same effect on every possible lane. Zero fills missing lanes.

Call these independent results $U_f(i)$. Their maximum with $B_i$ gives the exact $H_i$ by the whole-gap argument. A border can already contain a paid gap. If a continuation changes line, it can either stay on the previous cheaper slope or pay the new opening immediately at the border. Both alternatives occur in the scans. A losing field may still improve by reopening from a different line. Store

$$
I_f(i)=\max\{U_f(i),[H_{i-1}-a_f]_+\}.
$$

Here is a direct check that a correction need only reach one lane. Number lanes from one and take $B_0=H_0$ at the incoming border. Suppose the previous correction for line $f$ is extended once more. Its extra offer at $i$ is $[H_{i-2}-a_f-e_f]_+$. If the old winner was the base, $U_f$ already opened there. If it was an insertion on a line $g$ with $e_g\le e_f$, extending $g$ to $i-1$ and opening $f$ there is at least as good.

For the remaining case $e_f<e_g$, the independent scans satisfy $U_g(k)\le U_f(k)+o_f$ for every $k\ge1$. At lane one both incoming paid fields are at most $H_0$, and $f$ can open from $H_0$. Each later step preserves the inequality because both lines can open from the same base and $f$ has the cheaper extension. Thus if $H_{i-2}=U_g(i-2)$, extending $U_f$ twice already gives at least the extra offer. This proves the correction by induction. With a single line, extending already covers reopening from that same insertion.

The [strip driver](../../src/graph/strip/region.rs) scans every live $H$ before a tile is released. A saturated rewarded pair forces $H=65535$ at that cell. Reject the trial on observing such a maximum, even if a later penalty would reduce it. Padding lanes never supply an endpoint or a refusal. Carry the restored fields to the next vector and strip. The score ring visits every retired tile once. Endpoint order uses actual query indices and IDs regardless of retirement order.

**Recovery.** Save complete borders, including losing lines. A winning endpoint can lie in any slab. Only the last slab filled is still intact. Recompute earlier slabs from their own checkpoints, visiting at most one slab at a time. Hand a seam to the slab above so a deletion at that query index still sees every predecessor. Preserve the pending direction and every surviving gap line across this handoff. Trace row zero explicitly when needed. Scores skip the entire recovery pass. Each operation either lowers the row or moves to a lower rank. At each step the ordered equality tests pick the first possible backward key among all optimal continuations. Retaining every attaining family for that key preserves all possible next keys. Induction therefore gives the same canonical result across wide and packed storage.

## Which infix starts can be skipped?

Consider this graph. Both paths spell `ACG`.

```text
          9 A
        /     \
source         3 C ── 7 G ── sink
        \     /
          5 A
```

An exact infix `CG` must start after `5` or `9`. Both cuts have room for two bytes. Only one byte remains after `3`, and none after `7`. The source has space, so the length test keeps it even though its next byte is wrong. Backward recovery chooses `5`, giving cuts `(5, 7)` and walk `[3, 7]`.

```rust
use bitfront::graph::{Aligner, Dag, SINK, SOURCE};

fn main() -> Result<(), bitfront::graph::Error> {
    let dag = Dag::new(
        &[(9, b'A'), (3, b'C'), (7, b'G'), (5, b'A')],
        &[(SOURCE, 9), (9, 3), (SOURCE, 5), (5, 3), (3, 7), (7, SINK)],
    )?;
    let mut a = Aligner::new(2, 5, 1)?;
    let hit = a.align_infix_at_most(b"CG", &dag, 0)?.unwrap();
    assert_eq!((hit.start, hit.end), (5, 7));
    assert_eq!(hit.alignment.walk, [3, 7]);
    Ok(())
}
```

This short input illustrates the answer. The wavefront trial is for longer queries.

**Claim.** Let $m$ be the query length and $B$ the smaller of the trial price limit and the inclusive cutoff. The maximum affordable number of inserted bytes before any opening has been paid is

$$
A(B)=\max_f\left\lfloor\frac{\max(0,B-o_f)}{e_f}\right\rfloor .
$$

Keep a cut $v$ whenever the longest continuation $L(v)$ satisfies $L(v)\ge\max(0,m-A(B))$.

**Proof.** Every completion needs at least $d=\max(0,m-L(v))$ insertions. If $d>0$, the whole-gap argument gives a lower bound of $\min_f(o_f+d e_f)$, even when the insertions are interspersed with other operations. For $d=0$ the bound is zero. This bound is affordable exactly when $d\le A(B)$. All extensions are positive, so $A(B)\le B$ even for zero openings. The [launch filter](../../src/graph/wave.rs) keeps equality. A longer continuation forces no deletions because the suffix can be free.

For $m=6$, $L=4$ and gap $5+n$, a budget of six excludes the cut and seven keeps it. For `ABxxxxxCD` inside `ZZABCD`, the cut after `ZZ` has $m=9$ and $L=4$. With gap prices $3n$ and $4+n$ and budget nine, five insertions fit on the second line. Looking only at the first would discard that cut because it allows just three insertions. With mismatch fifteen the result costs nine and yields `2=5I2=`. Appending `ZZ` to the graph spelling raises $L$ to six, so the length test alone can no longer force five insertions. The same placement still wins, leaving the extra suffix free. The filter is for the initial launch. At a later point an already open insertion may cost less to extend, as shown below.

The [segment layout](../../src/graph/wave/layout.rs) joins adjacent bytes only when the predecessor has one exit and the successor one parent. An edge to the sink counts as an exit. The source is an empty segment. Each jump enters the first byte of a later segment even when ranks from different segments interleave. In reverse segment order, add the segment length to the largest successor total, using zero for no successors. Subtract the local offset already consumed to get $L(v)$. Each byte step decreases this bound by at least one. Parallel alternatives contribute their maximum, never their sum.

## How a wavefront covers earlier positions

The [wavefront](../../src/graph/wave.rs) drains prices in increasing order. Within a segment, let $j$ count its consumed bytes. For each diagonal $i-j$ store the furthest offset reached, separately for $H$ and each paid gap field. A match can advance $H$ at zero cost. Stops, joins and forks remain explicit. A deletion crossing a segment boundary keeps its line and can extend across a join.

**Why an earlier offset costs no more.** First consider an alignment of two nonempty prefixes. Remove the last byte of each. If the last step is a pair, remove it. If the last step is a gap, shorten that gap by one and inspect the step just before the run. A pair there can give up its other byte and contribute its remaining byte to the gap, keeping the run length unchanged. An opposite gap there can itself shorten by one. Empty runs disappear and merging adjacent gaps cannot raise the price. Thus the shorter prefixes admit a price no higher. On an empty side just shorten the other side.

Apply this argument along the particular graph spelling that attained $H$. Inside a segment, the preceding cut is forced. If a free placement has consumed no graph bytes, move its starting cut back too.

For an open gap, keep its price line. Consider only a retreat to a legal earlier field. In particular an insertion still needs a query byte and a deletion still needs a graph byte. In the free-start case, shortening a graph prefix that contains no charged steps means moving the starting cut to an incoming predecessor. A non-source cut always has one.

- For an insertion, move its opening back one query byte and one graph byte using the prefix argument. Reapply the same run. If the gap opened at query row zero, shorten the insertion by one and shorten the preceding graph prefix by one.
- For a deletion, move the opening back the same way. Prepend the last edge of the old graph prefix to the deletion and omit its final edge. If the run started at the source, shorten the deletion by one and shorten the preceding query prefix by one. When the opening is at query row zero and follows graph bytes, shorten that preceding graph prefix alone.

The result bounds the price in the full problem at every legal earlier offset covered by a tip.

**Which moves still need launching?** A pair from an earlier offset stays within the coverage of the later tip. A gap move from the tip covers earlier moves of that kind on the neighboring diagonal. At the last query row the tip cannot insert. At a segment end it cannot delete another byte within the segment. In each blocked direction, launch also from the immediately preceding legal diagonal point, if one exists. This covers all earlier launches in that direction. At a boundary consider **every** successor, including the ones reached by deleting their first byte. A tip with an open gap must also be able to close it at zero charge.

For example, charge $5+n$ per gap and compare `AA` with `AAA`. Both global alignments below cost six. Only $H$ is reachable at the source before the first query byte. After two free matches, $H$ is at $(i,j)=(2,2)$.

| Query | Graph | Blocked move | Offer from $(1,1)$ |
| --- | --- | --- | --- |
| `AA` | `AAA` | The query is finished, so the tip cannot insert. | $I(2,1)=6$ |
| `AAA` | `AA` | The segment is finished, so the tip cannot delete. | $D(1,2)=6$ |

These are prices of prefixes. Neither is the completed answer. A solver that drops them could still report six on both examples. The [field tests](../../src/graph/wave/tests.rs) check that an insertion offer can fit at six while the deletion needs a budget of thirteen to remain affordable. A segment's first byte has no earlier byte **in that segment**. A clip must never invent a predecessor at local offset zero.

### Can a free match lead to an unaffordable jump?

Yes. Give a chain of 512 identical bytes an extra edge from 32 to 481. Suppose the query consists of 512 copies of that byte and the cutoff is zero. Starting at the source, a match across the shortcut reaches byte 481 after consuming 33 query bytes. Only 31 graph bytes remain. At least $512-33-31=448$ insertions would be needed. The ordinary walk through byte 480 can still finish at zero.

When a move crosses into a new segment, use the destination **after** paying for the move. The new cut has already consumed the first byte of that segment. Write $i$ for the new row, $w$ for the price and $d=\max(0,m-i-L(v))$ for the number of query bytes that still cannot fit. Let $G(0)=0$ and $G(n)=\min_f(o_f+n e_f)$ for positive $n$. A pair or deletion that crosses can be skipped if

$$
w + G(d) > B.
$$

Neither field has an insertion opening to its credit. Even a deletion extended across a join still needs to pay for a fresh insertion. Equality stays eligible.

### How much can an open insertion save?

Charge a reserve $R$ for unavoidable insertions. Use $G(d)$ in $H$ and in both deletion fields. In $I_f$ use

$$
F_f(d) = \min\{G(d),d e_f\}.
$$

The current insertion has paid its opening. At $5+n$ the second byte can cost just one. On the other hand, a different line can still save money. Align `XAYYY` to `A` at mismatch price 13 with lines $3n$ and $4+n$. Insert `X` for three. Three query bytes still cannot fit. Continuing on the first tariff for three bytes would cost nine. Matching `A` and opening an insertion of `YYY` on the second tariff costs seven. At a budget of ten the first insertion must survive.

To verify the bound, set the opening on line $f$ to zero and leave all other charges alone. The cheapest whole gap on that schedule costs $F_f$. As for $G$, splitting a gap cannot reduce its cost. Both functions are nondecreasing. For every $n\ge 0$,

$$
F_f(n+1)\le F_f(n)+e_f,\qquad
F_f(n)\le G(n)\le o_f+F_f(n).
$$

The first inequality follows by paying for one extra byte on the modified line. The last follows by restoring its opening once if needed. These arguments include ties and crossovers.

For a step $x\to y$ of price $c$ we therefore have $R(x)\le c+R(y)$.

| Move | Why the bound holds |
| --- | --- |
| Pair | The row increases by one and the remaining capacity falls by at least one. The deficit cannot shrink. |
| Open or extend a deletion | Only the remaining capacity decreases. Use monotonicity of $G$. |
| Extend an insertion | The deficit decreases by at most one. Pay $e_f$. |
| Open an insertion | Pay $o_f$ as well as the extension. |
| Close an insertion | $F_f(d)\le G(d)$. |
| Close a deletion | The reserve is unchanged. |

At a whole-query end the deficit and reserve are zero. The worker checks every destination on a two-line trial and when the caller's cutoff fits within the trial price limit. On other one-line trials it uses the test only at jumps. The reserve still bounds the price of every completion even where the worker skips the test.

### What does discarding an arrival say?

Let a move arrive at $y$ for $w$ in a trial of budget $B$. Summing the step inequalities over any suffix of price $s$ that finishes the query gives $R(y)\le s$. Closing to $H$ lets that suffix change tariffs. Thus $w>B$ or $R(y)>B-w$ rules out **that price**. Equality survives. A cheaper arrival at exactly the same position and field can still win. Align `XX` to the empty path with lines $3n$ and $4+n$ and budget six. After one byte on the second line, closing at five leaves a mandatory fresh insertion costing three. Discard that closure. The same completed position at price three can finish for six. Even the line at five can still win by extending for one instead of closing.

Three other reasons for missing work require different arguments.

* An invalid launch buys no legal step. A clip cannot move an insertion back to row zero or move a deletion to the source.
* A covered height leaves the earlier record in force. Even if a later tip cannot take a particular suffix itself, the departures from the covered legal offset are represented as described below. At each successive destination on an affordable completion, the remaining suffix still pays its reserve. The same final cut remains reachable for no more.
* A refusal discards all pending and provisional results together. [Restart](#what-a-failed-trial-means) even if the event that fails to fit looks uncompetitive.

### Which clips and ties must survive?

On a segment with total $T$, the deficit is $\max(0,m-T-(i-j))$. At a fixed price, field and line, every legal point on the diagonal passes the same test. A local insertion lands one diagonal higher, a deletion one lower and a closure on the same one. Thus a departure from the tip and the corresponding departure from an earlier point have equal destination reserves. This includes the legal clips at a blocked tip. A crossing starts at the last byte of a segment or at the source, where no later offset can hide it.

Two examples distinguish a cheap prefix from a required tie.

* At one per edit, align `AB` globally to `BA`. A tip at $(1,2)$ costs one. Its clip through $(0,1)$ offers $D(0,2)=2$, but still needs two insertions. Testing that destination at budget two discards the offer. The optimum stays two.
* Let `AB` fork to a final `B` or `C` with IDs 3 and 4. Align `AB` globally at mismatch price two and gap price $5+n$. Matching the first two bytes and deleting the third costs six. On the branch ending at 3, deleting the middle `B` and pairing the final `B` also costs six. This is the preferred script. The clip from $(2,2)$ via $(1,1)$ reaches $D(1,2)$ with one graph byte and one query byte left. Its reserve is zero. Dropping this offer can change the script even when the score and walk agree.

Suppose a required field at $y$ has true price $p$ and $p+R(y)$ is within the drained price. Every attaining predecessor $x$ then has price $p-c$ and satisfies the corresponding bound. Following those steps backwards reaches retained starts. Going forwards, the earlier-offset argument supplies the necessary departures, the crossing test permits every required jump and the collector covers the field at its exact price.

Conversely, coverage cannot understate a full price by the retreat argument. If a saved predecessor appears to tie, its true price is at most the saved price. It too passes the reserve test and is exact. Thus the incoming equalities used in recovery agree in both directions.

Suppose one branch spells `AB` and another spells `A`. For the exact prefix `A` both first vertices tie. The smaller ID must win, even if it belongs to the branch visited last. A free transition can still reach a smaller end ID at the winning price. Drain that entire price, including new free transitions. For traceback, [save each strict advance](../../src/graph/wave/reach.rs) and read the earliest one covering the requested offset. In the `AA` example this preserves the pair at the second byte. A score needs no such history.

### Draining one price and reading its history

Let $r$ be the number of buckets. Every single fee after clipping is less than $r$, including an extension since its opening is nonnegative. At the start of price $p$, all pending prices lie in $[p,p+r)$. This holds at launch. A pop from bucket $p\bmod r$ therefore has price $p$. Sends from it stay in the same interval. Once the bucket is empty the remaining prices lie in $[p+1,p+1+r)$, establishing the next step even across a hole. An accurate zero count then permits every remaining empty step to be skipped.

At a fixed address and field, strict advances increase height and never decrease price. Traversing the links newest first overwrites the candidate price until the first short record. All older heights are smaller still. The final price is the least price covering this offset, including equal-price advances. Keeping only the maximum height loses this argument. When visiting a gap predecessor retain **every** still-attaining line through the selected ID. A later opening decision can depend on which line survived.

The [placement examples](../../tests/graph_limits.rs) include a chain of 385 identical bytes with IDs decreasing from 385 to 1. A query of length 384 matches at zero from the source and after ID 385. Ending at 1 wins in infix mode. Anchoring the start leaves only the end at 2.

### How wide should a diagonal table be?

A window for winning walks can be too narrow for the events the queue actually visits. Consider a speculative one-line infix trial that checks only jumps. Align `CA` to `AA` at one per edit with trial budget one. Inserting `C` and pairing the first `A` gives the preferred end. From the free start after the first `A` the trial can also delete the second `A` at price one. That [row-zero event](../../src/graph/wave/tests.rs) reaches diagonal $-2$ while draining the winning price. Testing every interior move would remove that event. In either case the cursor reads a paid deletion on the free first row as absent. In the full problem a free start at the destination dominates this deletion. The trial excludes that start because the empty suffix cannot accommodate two query bytes within budget one.

Let $S$ be the longest complete spelling, $T$ the total of the current segment and $K=\min(S,m)$. At row $i$, offset $j$ and price $w\le B$, put $P=i+T-j$. This counts the query bytes consumed plus the remaining graph capacity. Every arrival satisfies

$$
K-B-w\ \le\ P\ \le\ S+w.
$$

The source has $P=S$. Each retained free start has at least $m-B$ bytes left and at most $S$. A pair within a segment preserves $P$. An insertion raises it by one and a local deletion lowers it by one, each paying at least one. Closing a gap leaves it unchanged. Stepping back one position on the same diagonal for a clip also preserves it. A jump cannot raise $P$. If accepted, its new row and price satisfy $P\ge m-(B-w)$ by the crossing test. These cases cover launches that will later be discarded as well as the ones that advance a field.

Substitute $w\le B$ to place the diagonal $i-j$ in

$$
[K-T-2B,\ S-T+B].
$$

This interval uses at most $\max(0,S-m)+3B+1$ slots per segment. If every destination is tested, every admitted deficit is at most $B$, even in a paid insertion. Keep the anchored source at $P=S$ as well. The lower end then tightens to $K-T-B$. This saves $B$ slots per segment before clamping.

The [table](../../src/graph/wave/reach.rs) keeps the interval within the physical range from minus the segment length to $m$, taking that whole range when shorter. When neither range fits, the worker can center a smaller interval on the first arrival. For infix alignment this can leave too little room for another cluster arriving through a join. If there are at least two slots, use two equal intervals in the same space, rounding down. The first arrival outside the first interval sets the second. Neither moves. Reads and writes both try the first interval first, even when the second overlaps it. Distinct keys within an interval have distinct offsets, and the intervals occupy disjoint storage. A write with no slot cancels the attempt. An absent key in a completed table cannot hide an earlier offset, since all offsets covered by a record share its segment and diagonal.

## How SIMD strips reproduce the table

The [packed kernel](../../src/graph/strip/kernel.rs) processes consecutive query rows at a vertex. Earlier vertices have already supplied the pair and deletion candidates. Take each predecessor minimum separately. The best completed price and the cheapest open deletion need not come from the same parent.

Write $P_i$ for the minimum of the pair and deletion offers. Insertions depend on earlier lanes. For one line, an opening from $P_j$ offers $P_j+o+(i-j)e$ at $i>j$. Bias every offer to the end of the register, take running minima and subtract the unused extensions in each lane. Include the incoming insertion from the preceding group. Shifts by 1, 2, 4 and, for sixteen lanes, 8 double the covered distance each time. No live lane depends on the padding after the last query byte.

For two lines, scan each separately starting with the correct incoming price. Call the results $U_f(i)$. The minimum of $P_i$ and these raw prices gives $H(i)$ because an uninterrupted gap cannot improve by switching lines. But a losing paid field can be too expensive. Restore it with

$$
I_f(i)=\min\{U_f(i), H(i-1)+a_f\}.
$$

To see why one extra comparison is enough, consider switching from line $g$ to line $f$ inside an insertion. If $e_g\le e_f$, postpone the switch to the last byte. Otherwise use $f$ from the beginning of the run inside the group. If the run entered across the border, the border's $H$ is no greater than the incoming paid price on $g$, and opening $f$ there costs no more than switching later. This accounts for every possible opening. Carry the corrected fields across group and checkpoint boundaries.

**A losing field can still change.** Align `AXXXXXX` globally to the single vertex `A`. Charge 31 for a mismatch and use lines $a(n)=3n$ and $b(n)=4+n$ for nonempty gaps. All seven rows fit in one register. At the vertex, $P_1=0$ and $P_i=4+i+3$ for $2\le i\le7$. The latter pays for inserting the query prefix at the source and deleting the vertex.

At row seven the raw scan for $a$ offers 18 from row one. Its best offer is 16 from row six. Line $b$ gives the winning 10. But $H(6)=9$ by matching `A` and inserting five bytes on $b$. Opening $a$ from there gives $9+3=12$. The [register test](../../src/graph/strip/tests.rs) checks the corrected 12 even though the final score stays 10. It checks both line orders and both lane widths.

With lane maximum $T$ and $N$ lanes, subtracting a bias from a saturated value can leave as little as $T-(N-1)\max_f e_f$. Accept only a price **strictly below** that value. Nonnegative future charges cannot turn a clipped high price into an accepted winner. For unit extension the largest accepted scores are 239 for sixteen byte lanes and 65,527 for eight halfword lanes. Unsupported fees or inconclusive trials lead to a wider calculation.

This also covers the **temporary** prices. Let $K$ be one more than the trial limit. For any subtraction $d$ here, $K+d\le T$. Thus clipping an input or sum to $T$ before subtracting $d$ cannot affect the result clipped to $K$. This applies even when $N e_f$ or the first charge plus the bias exceeds $T$. Clipping commutes with minimum, so the statement survives all shift rounds. In a partial register, every shift and the one-lane slide read only earlier lanes. A padded zero may match a graph label, but its price can never feed a real lane or serve as an endpoint.

### Which cells can a narrow trial skip

A trial with a price limit $k$ can leave out every vertex that no alignment within $k$ visits. The [length mask](../../src/graph/strip/envelope.rs) finds them from path lengths alone. First count the gap bytes that $k$ can buy. Line $f$ opens for $o_f$ and extends for $e_f$ per byte. All $n$ gap bytes of an alignment, however many gaps and lines they use, cost at least $\min_f(o_f+e_fn)$, because merging two gaps or moving one to the flatter line never costs more. So $n\le r$ with

$$
r=\max_f\left\lfloor\frac{k-o_f}{e_f}\right\rfloor,
$$

taking a line as zero when $k<o_f$. Let $[S,L]$ give the fewest and the most bytes on a complete path and $[s,t]$ the same after a vertex, where a stop offers zero even when there are also outgoing bytes. Suppose an alignment has consumed $i$ query bytes at that vertex and used $n$ gap bytes. Its path so far and the longest suffix form a complete path, so $S-n\le i+t\le L+n$. If $i+t<m$, the remaining query needs at least $d=m-i-t$ more gap bytes. With $n+d\le r$,

$$
i+t\ge m-r,\qquad i+t\ge S-r,\qquad 2(i+t)\ge m+S-r,\qquad i+t\le L+r.
$$

The third bound adds $i+t\ge S-n$ to $i+t\ge m-d$. A prefix alignment may stop at any vertex, and these are all the bounds it has. A global alignment must also spell at least $s$ more bytes. It needs $i+s-m$ gap bytes if that is positive, which adds $i+s\le m+d$. With $s$ and $t$ at the same vertex, $t+S\le L+s$. Adding these to $i+t\le L+n$ and rounding down gives

$$
i+t\le L+\left\lfloor (m+r-S)/2\right\rfloor .
$$

If the length difference alone exceeds $r$, no alignment costs $k$ or less and there is no mask. Every bound includes equality, so all walks within $k$ keep all their cells. Tied ends and tied predecessors survive too. An infix can start anywhere. It needs a [different argument](#how-can-words-cover-every-free-start).

Retain the union of these ranks across a strip. A pair into its first row reads the previous border even outside the new span. Binary search for the ranks requires the longest remaining lengths to be nonincreasing. A topological order alone need not have that property. For instance, [a one-byte branch](../../src/graph/strip/tests.rs) can precede the first byte of a 128-byte branch. Their remaining lengths are zero and 127. The worker checks the order and can retry on the full width.

**Which prices must agree?** A cheap prefix can still require more gap bytes than the remaining budget buys. Take a global `A` against `A` with unit costs and a limit of one. Here $S=L=m=r=1$. The upper bound is $i+t\le1$. Inserting at the source gives a price of one at $i=t=1$. A deletion is still owed, so the mask can drop this field. The perfect pair enters from the full initial row. This illustrates the mask formula even though a query this small would ordinarily use another route.

For a sharper comparison, charge the prefix plus a lower bound on the remaining cost. If the outstanding query is longer than the longest suffix, charge the unavoidable insertions. For global alignment also check the opposite deficit against the shortest suffix. For an already open gap take the smaller of a fresh run and the extensions on its own line. Closing the gap can only increase this bound. Along a paid byte the bound can drop by at most that byte's charge. Along a pair the graph drops one byte and the query does too. At a legal end the bound is zero.

Follow any attaining predecessor backward from a qualifying end. Its price plus its own bound still fits, so the length inequalities keep that cell. A paid gap uses just its own extensions until it closes. In the other direction, every retained offer was legal in the full table. Applying this argument in order of increasing row and rank gives equal prices whenever either value plus its bound fits. It preserves ties even when the two tables disagree at other cheap cells. A winning walk would have a retained field on every intervening query row, with $H$ there no more expensive. This justifies abandoning a trial on an empty span or an over-budget border without reading the rest.

### How far can the next strip move?

Consider a single gap line and a global alignment. A topological
rank can jump by hundreds on a single edge. For each rank $v>0$ take
$a(v)$ to be the smallest parent rank of **any** byte ranked at least
$v$. Set $p(0)=0$ and $p(v)=1+p(a(v))$. This is a
[backward minimum followed by a forward scan](../../src/graph/strip/progress.rs).
Every byte has a parent, so $a(v)<v$. The minima are nondecreasing.
Induction gives nondecreasing levels $p$. On each edge $u\to v$,
$a(v)\le u$, so $p(v)\le p(u)+1$. Even an edge from rank 10 to
rank 500 gains at most one level.

Start with the length mask. On a route costing at most $k$, each gap
byte costs at least the extension $e>0$. Up to row $i$ at most $i$
pairs and $\lfloor k/e\rfloor$ deletions can have advanced the graph.
Keep only levels up to their sum. This also bounds the width to reserve
before seeing the first price.

Now suppose that the route has survived through a complete strip.
Take a cut at its final row, possibly inside a gap. Let $v$ be its
rank and $h$ the saved minimum at that rank. Every prefix step on
the route was present, so $h$ is at most the price paid to reach the
cut, even when the route uses a more expensive field there. Clipping
preserves this inequality through $k$. For $l$ query bytes left put
$r_v=\lfloor(k-h)/e\rfloor$. Charge no new opening. The remaining
insertions $I$ and deletions $D$ satisfy

$$
I+D\le r_v,\qquad s(v)\le l-I+D\le t(v).
$$

Thus skip cuts with $h>k$, $s(v)>l+r_v$ or $t(v)+r_v<l$. Otherwise
$D\le d_v=\min(r_v,\lfloor(t(v)+r_v-l)/2\rfloor)$. With 65 bytes left,
64 available and three extensions affordable, at most one deletion
can remain. Two deletions would also need at least three insertions.

For the next $b=\min(64,l)$ rows, a route through this cut

* stays at ranks at least $v$,
* reaches levels at most $p(v)+b+d_v$, since all remaining deletions
  might come first, and
* still needs a longest suffix of at least $l-b-r_v$ bytes, since
  only insertions can cover the deficit.

Use the least eligible rank, greatest $p(v)+d_v$ and greatest $r_v$
across the border. Intersect these inclusive bounds with the initial
span. The first step to any omitted cell, even over a jump followed
immediately by a join, would violate a bound from its own preceding
cut. Every complete route crosses the intervening row. Induction from
the full row zero therefore retains every affordable route, including
every attaining choice on tied walks. The score solver reads the
whole surviving border before retiring any of its entries.

For one-line global alignments of at least 128 bytes the worker
tries an initial length mask when available. From 2,048 bytes the
mask can move with the border. If the longest and shortest complete
spellings differ by at least $\lfloor m/8\rfloor$, try byte prices
first. The moving halfword pass uses the smaller of its lane limit
and $\lfloor m/8\rfloor$. Each widening starts from row zero,
restoring every newly possible predecessor and paid field.

### How can words cover every free start?

A single good placement leaves open the possibility of a cheaper one
elsewhere. The [infix scan](../../src/graph/strip/seed.rs) instead
encloses **all** placements of price at most $k$. It assumes one gap
line, a positive integral extension, and charges of at least two for
a mismatch and for the first byte of a gap.

**Disjoint blocks.** Take the first $n=\min(256,\lfloor m/9\rfloor)$
complete blocks of nine query bytes. Split any qualifying script just
after consuming the ninth byte of each block. Charge intervening
deletions exactly once. At most $\lfloor k/2\rfloor$ blocks cost two
or more. In a cheaper block no mismatch or new gap fits. An open gap
can extend by one byte. If it extends an insertion it consumes the
first query byte. A continuing deletion must end before the first pair.
After the first query byte the last eight bytes must therefore be
consecutive literal matches on the graph. This explains the extra byte
even for a word that begins at a join. The trial sets
$k\le\lfloor 3n/2\rfloor$, so $c=n-\lfloor k/2\rfloor$ is positive.

**All spellings.** At each vertex with a single parent append its byte
to the parent's rolling word. Count how many trailing bytes are forced,
capped at eight. At a join only its own byte is forced. With eight
forced bytes one word suffices. Otherwise enumerate backwards through
*every* incoming edge to depth eight, dropping short prefixes at the
source. This includes words across forks, joins and recombinations.
Byte order is the same in both searches. Check all 64 key bits and
retain duplicate block numbers and occurrences. Equal hash buckets
cannot hide a word. Each cheap block contributes its own entry, even
if several entries have the same coordinate.

The same forward pass takes one plus the minimum parent distance to
find the shortest spelling to each byte. The source has distance zero.
Take the minimum distance over **all** parents of the sink, giving the
shortest complete length $S$. For $W$ ranks including the source the
ring has at least as many slots as the longest byte edge in ranks and
as $W-u$ for each sink parent $u$. Read parents before writing the
current rank. Even the oldest parent is still present on an exact
wrap, all sink parents remain until the end, and the source is
available separately.

**Displacement.** Mark a cut at row $i$, rank $v$ by $z=i+W-1-v$.
An insertion adds one. A pair across $d$ ranks subtracts $d-1$,
and a deletion subtracts $d$. Extend the graph portion of the
placement back to the source and forward to a legal stop. This is
possible for every free start and stop. On that complete spelling
at least $S$ byte ranks are consumed. At most $W-1-S$ ranks are
skipped. Thus between **any two cuts** the absolute change in $z$ is
at most

$$
B=W-1-S+k,
$$

counting all skipped ranks and at most $k$ gap bytes. The graph
order bounds skipped ranks even when it greatly overstates the
distance along a path.

**Every window.** For block $j$ numbered from one record the mark at
row $9j$ of every matching word end. Sort the marks. Within the
interval of marks of any qualifying placement there are at least
$c$ entries. Even with unrelated marks interleaved there is a
consecutive window of $c$ entries inside it. If the window runs
from $x$ to $y$, then $y-x\le B$ and every cut of that placement
lies in $[y-B,x+B]$. For instance, a window from 58 to 62 at spread
six permits marks 56 through 64. Take the outer endpoints over
**all** windows with $y-x\le B$, clipping a negative mark to zero.
Convert this inclusive interval to ranks by solving for $v$ at
the first and last rows of each strip. Keep row zero in full. As
in the unrestricted recurrence, a paid deletion on that row loses
to starting for free at its destination. It cannot be part of a
winning tie.

If the hit list, prefix storage, enumeration or lookup budget would
truncate a search, abandon it. Too little support and a forecast of
an expensive final stretch can also skip the trial. None of these
decisions excludes a start in the full solver. A completed trial
with a qualifying price retains all cheaper and tied scripts.
Conversely every offer in the retained region is legal in the original
problem. Thus every backward equality relevant to a winning script
is preserved, including the choice of endpoint by stable ID. A trial
without a qualifying finish restarts from the original request.

### How can two distant placements compete?

Suppose a query of 198 bytes occurs at both ends of a chain of
1,600 bytes. With $B=k=33$, the two copies alone contribute mark
intervals $[165,231]$ and $[1567,1633]$. Taking their outer
endpoints would cover most of the graph. Keeping only the first
interval would lose the earlier copy, which could have the
smaller stable end ID.

**A whole script on one side.** The [window scan](../../src/graph/strip/seed.rs)
keeps the largest gap **between successive qualifying intervals**.
Both endpoints are nondecreasing because the windows have fixed
size in the sorted list. If one interval ends at $L$ and the
next starts at $R>L$, every earlier interval ends by $L$ and
every later one starts at or above $R$. Rejected windows have no
contribution. Keep the outer endpoints and both $L$ and $R$.
The supporting window for each affordable script is on one side.
Its interval contains the entire script, even if a step jumps
many ranks. Other gaps may remain inside either region.

For a strip of rows $i$ through $j$, the region above the gap
has exclusive upper rank $W+j-R$. The one below has lower rank
$W-1+i-L$. If $R-L\ge j-i+1$, the first bound is at most the
second. Clipping both into $[0,W]$ preserves that order. Thus
the two rank ranges are disjoint even on the final partial strip.
Row zero stays complete in both.

**Comparing ends.** Start both regions at row zero with the
same trial limit. Each [score pass](../../src/graph/strip/score.rs)
reports its minimum price and preferred end rank, or no candidate
when no end fits. Convert ranks to stable end IDs before comparing
the two results, even if one end is already a perfect match.
Choose the lower price and break ties by the smaller ID. A score
call stops here. So does a path call if the price exceeds the
caller's cutoff. An end tied at that price would also miss.

**Recovering one path.** A qualifying end occurs in just one
final strip range. All affordable walks to that end therefore
compete in the same region. Filling that region again from row
zero with the same limit and mask keeps all predecessor ties for
traceback. Check both the price and the end ID before accepting
the path. If neither region has a candidate, a computation fails
or the recovered path disagrees, discard the trial and resume
the original request. A [refused allocation](../../tests/graph_memory.rs)
in the second pass cannot promote the first result.

**When to try.** A single interval of span $d$ is eligible when
$d<\lfloor W/2\rfloor$. Split only at a gap
$g=R-L\ge\max(128,\lfloor W/16\rfloor)$. A mark span of $s$
uses at most $s+64$ ranks per strip. Splitting replaces $d$ by
two spans summing to $d-g$ and incurs a second row allowance.
If the single interval was too wide, also require
$d-g+64\le\lfloor W/8\rfloor$. The example above costs 196 by
this test, within the allowance of 200. These thresholds limit
the work at risk. They cannot exclude a competing placement.

### How does a shorter refill recover the same walk?

The [trace table](../../src/graph/strip.rs) saves the initial row at full width. For a slab of $s$ strips it keeps one permanent border per later slab and reuses $s-1$ border slots inside a slab. A saved border contains every field, with offsets relative to the span that **wrote** it. Starting at row zero recreates the original charged or free start. On any other slab, load that border before writing the temporary rows. In either case the first inputs agree up to the strict ceiling.

If the cursor is at rank $v$, recompute only through $v$ inclusive. For a moving band save each forward span and clip it to this prefix. Recomputing the next span from a shortened border could change its offsets. The first diagonal still reads the old span. Every incoming rank is smaller and insertion keeps the same rank. Induction over rows and ranks recovers the clipped values throughout this prefix. In particular a deletion on the top seam can keep moving left at the same row. Give it to the preceding slab. The same induction works for a [wide checkpoint](../../src/graph/trace.rs) at any stride, using wide prices and all ranks.

Start at the cheapest eligible end, breaking ties by ID. Each backward test now has the same answer in both tables, since an equality at a qualifying field requires an affordable predecessor. Preserve *all* lines attaining the chosen key and carry them through each refill. Induction gives the same ordered keys, initial cut, walk and coalesced edits. The [boundary examples](../../tests/graph_limits.rs) use four extra bytes after 63 or 127 matches. At the first extra byte $3n$ beats $4+n$ by two. Three bytes later the uninterrupted $4+n$ line wins at eight. Keeping only the line that led at the seam would charge at least ten.

### One narrow trial after a wavefront

For prefixes, infixes and two-piece global alignments of at least 128 bytes the worker can propose one narrow table [after a wavefront has given up](../../src/graph/strip.rs). A large infix for which the worker never ran a front can instead use the complete word scan above. The following choice and sampling estimate apply to the retry after a front.

1. Look for the largest limit whose mask holds at most half of the cells. If that is at least twice what one-byte prices can report, use two-byte prices with that limit and mask.
2. Otherwise use one-byte prices up to their own limit, with the mask if there is one.

Both cost at most about half of a full table with two-byte prices, since a register holds twice as many one-byte prices. A successful trial saves the rest. After an unsuccessful one the worker fills the full table. Lengths and prices determine which table to propose. How far the wavefront came is a poor guide, since its errors can all lie at one end.

For example, align 1,152 query bytes to a prefix of a chain of as many bytes, with mismatches at 2 and gaps at $5+2n$. One-byte lanes can report a price of up to 224, since the insertion scan needs some headroom. A mask with half of the cells allows more than twice that, so the trial uses two-byte prices. On a chain of 512 bytes a mask for such a limit would hold most cells, and the trial uses one-byte prices. [The test](../../src/graph/strip/tests.rs) follows both choices on a branching graph, each with a query that the trial can finish and one that it cannot.

### When is it worth trying the table?

Before filling the proposed table, the worker samples one incoming edge at each vertex to form eight-byte words. It folds each byte to two bits and marks the words in a bitmap. It estimates a price from runs of overlapping query words missing from this sample. A single edit can disrupt eight words. Longer runs can suggest a gap, but substitutions every seventh byte can also erase every word. If the estimate exceeds the proposed limit, the worker still tries the table when comparing query bytes with vertices in order from either end suggests few substitutions. Equality at the limit keeps the trial. So does a failure to reserve the sample.

No part of this estimate bounds the cost of a walk. Different bytes can collide, an alternative parent can supply a missing word and the vertex order need not be a walk. A [shift by one byte](../../src/graph/strip/tests.rs) can make the estimate exceed the limit even though the alignment fits. Skipping the entire trial starts the same full solve as an inconclusive trial, with the original graph, endpoints and cutoff. No estimate removes a cell or changes a tie. The scan takes linear time in the number of vertices and query bytes, using a temporary two-byte word per rank and an 8 KiB bitmap.

## What a failed trial means

A drained wavefront through the caller's limit can establish a miss. A lower speculative limit cannot. A trial with a low price ceiling can also give up early if it has covered little of the query. Leading differences can fool this forecast. When the caller's cutoff is already within the trial ceiling, the worker skips the progress forecast and can certify a miss at that cutoff. Running out of work, representation space or storage during a trial discards the attempt. The next engine solves the original problem with the original cutoff. The wide calculation compares prices before narrowing, so an exact `usize::MAX` remains reportable. A cost above it is a miss for a bounded call and `ScoreOverflow` for an unbounded call.

A progressive addition may also use a [column restriction](../../src/graph/restrict.rs) if every omitted path is strictly more expensive. The graph changes once after canonical recovery and checks on the proposed update. A failed addition does not change the graph. Each addition is exact for its current graph. The resulting multiple alignment can depend on read order.

For a sequence of trials, start with the required solve, which can also return a documented error. Prepending any refused trial changes nothing. Prepending an empty trial with a smaller ceiling also changes nothing. A completely drained negative through the caller's limit proves a miss. An exact optimum from a completed trial decides the inclusive comparison directly. These cases prove the same contract by induction, whatever sequence the worker selects. In particular a provisional end followed by an allocation failure has no priority over a later exact solve. The [history pressure test](../../tests/graph_limits.rs) needs 66 mismatches at one each. It must distinguish bounds 65 and 66 even if score and traceback finish in different engines.

### A zero cutoff can still need distant diagonals

Number 768 identical bytes along a chain. Give it shortcuts from 32 to 289 and from 353 to 610. Each skips 256 bytes. A query of 512 copies can match globally at cost zero by taking **either** shortcut. When it reaches vertex 289 it has consumed 33 or 289 query bytes. Both arrivals can finish without edits.

For global alignment, the last join chooses predecessor 353 over 609, so the preferred walk takes only the second shortcut. For prefix alignment, staying on the chain ends at ID 512, earlier than either shortcut solution. The [diagonal interval](#how-wide-should-a-diagonal-table-be) has room for 257 diagonals even when the caller allows no edits.

Now add eight more paths, each spelling a single `C` between source and sink. None can give an exact answer. Each adds a segment that shares the space available for the table. The smaller share at the join can no longer fit the two arrivals together. [The test](../../src/graph/tests/adaptive.rs) checks that a wavefront succeeds on the first graph and a retry agrees with a wider wavefront on the second, under both endpoint rules.

### An exact restart on a fork

Take a 512-byte chain with IDs 1 through 512 and byte $73i\bmod 251$ at zero-based index $i$. Add a parallel byte 252 with ID `SINK − 1` at index 170. Both paths still have 512 bytes. Charge two for a mismatch and $5+n$ for a nonempty gap.

| Query | Optimum | Choice at the fork |
| --- | ---: | --- |
| Follow the parallel byte and replace byte 341 by 253 | 2 | Parallel branch |
| Keep the first 256 bytes of that query and fill the rest with 255 | 512 | Parallel branch |
| Fill all 512 bytes with 255 | 1,024 | Original chain |

For each row let $h$ count query bytes absent from the entire graph. Any global alignment with $t$ insertions has exactly $t$ deletions. It pays for at least $\max(0,h-t)$ mismatches and $2t$ gap bytes, so its total is at least $2h$. Pairing every byte on the indicated path achieves this. In the last row both paths tie. Recovery at the join uses the smaller predecessor ID, 171.

The [route tests](../../src/graph/tests/adaptive.rs) require both score and traceback to finish by wavefront on the first query. On the second, a long match gives the trial reason to keep searching before it runs out of budget. On the third, an early progress check declines the trial. Both retries finish in SIMD strips. On the second query a cutoff of 511 must miss, while 512 must recover the parallel branch. The trial's own smaller budget cannot distinguish those answers.

## How much work can a trial add?

Let $V$ count byte vertices, $E$ edges and $m$ query bytes. A [trial](../../src/graph/adaptive.rs) has separate limits on prices, queue entries, outgoing edges examined, byte comparisons, diagonal slots and trace records. The trial can stop for any of these reasons. No caller has to predict the optimum.

Denote the initial event allowance by $Q$. After draining a price, a speculative global or prefix trial that has reached at least two thirds of the query can increase the event allowance once. The new total cannot exceed $2Q$ or 400,000. The queue can then hold up to twice its initial capacity limit, capped at 32,768 entries for these trials. The independent limits on exit lists, local comparisons and saved advances stay fixed. The progress check concerns the furthest query row reached by any field. A promising prefix can still lead to a restart.

An exit list costs its length once per expansion. The best field can use it for a pair and for a deletion on each line. An open deletion can only extend on its own line. Comparing the first byte across a jump is included in this work. Inside a chain, charge the number of matched bytes plus the first mismatch if present.

A speculative infix with many possible starts may be expensive even when it has a long exact prefix. When the longest spelling is more than one quarter longer than the query, the worker can check up to 128 disjoint 10-byte words from the query end. It looks for each in the labels packed by segment. Finding three of the sampled words ends this test early. A match need not represent a real path. Conversely, a word can be absent even when the alignment matches it exactly across a branch.

Consider a walk in a graph with $C$ nonempty segments. Consecutive segment numbers occupy adjacent portions of the label array. A word can be split in that array by a jump of at least two segment numbers. On a single walk the numbers increase strictly, so there are at most $\lfloor(C-1)/2\rfloor$ such jumps. With trial budget $B$ there can also be at most $B$ disjoint words disrupted by paid edits. Each substituted or inserted byte belongs to just one word. A deletion can interrupt at most one word per deleted byte. This motivates waiting for $B+\lfloor(C+1)/2\rfloor$ missing words before declining the trial. If there are too few samples, keep trying. Only DP can answer a request declined by this check. The test never drops an individual start, certifies a cutoff miss or chooses a cut. The scan budget is separate from matching inside the queue and adds at most 128 linear searches with fixed word length.

The queue groups events by price. Let $c$ be the largest single charge after clipping charges greater than the budget to the budget plus one. While draining price $w$, all outstanding prices lie in $[w,w+c]$. A ring with more than $c$ buckets keeps those prices distinct. A free move goes into the current bucket. An empty bucket alone tells us nothing about larger prices.

Preparation takes $O(V+E)$ time and space. Apart from matches and edge scans, each removal takes constant amortized work. Buckets and the trace log grow geometrically, with a final partial reservation possible at each cap. There are at most two gap lines. Each diagonal slot has three or five field heads. Score calls store heights. Trace calls follow at most 64 strict advances per head. During recovery, a graph-consuming step moves to a smaller rank. Repeated insertions at one rank stay in the paid insertion state and need no further edge scan until the gap opens. If two consecutive insertions could form separately opened runs, a single line could cover both at no greater cost. That line would offer an extension, which wins the tie. Thus recovery adds $O(m+V+E)$ time, including the checks for tied predecessors.

A full dynamic program takes $O((m+1)(V+E))$ time. Scores keep a fixed number of rows. For a long traceback, saving a border about every $\sqrt m$ rows and reconstructing one group at a time needs $O((V+1)(1+\sqrt m))$ cells. Each group is recomputed at most once.

### How much space does a score need?

Let $W=V+1$ count the byte vertices and the source. Each position has $F$ prices, three for one gap line or five for two. The [wide solver](../../src/graph/scalar.rs) uses two rows of 16-byte prices, or $32FW$ bytes.

A packed score fills 64 rows at a time. A strip needs the last row of the strip above it and, at each vertex, all 64 rows of every predecessor. Number the vertices in the order they are filled and let $\rho$ be the largest difference across an edge between two byte vertices. Once vertex $v+\rho$ is done, no edge can read the 64 rows of $v$ again. Only their last row matters to the next strip. The old entry for $v$ in the row above is no longer needed either, so that row can be replaced in place. Edges from the source may span any distance. Its rows stay in a slot of their own. A whole-query cost uses terminal prices on the final row. For overlap inspect direct stops on every eligible row before retiring the tile. For local inspect every live lane.

The [score solver](../../src/graph/strip/score.rs) therefore keeps a ring of $R$ slots, the smallest power of two that is at least $\rho+32$. It fills up to $R-\rho$ vertices at a time, at least 32 in a full batch. At the start of a batch with first rank $b$, the oldest potentially live byte rank is $b-\rho$. The last new rank is at most $b+R-\rho-1$. All these ranks have distinct residues modulo $R$, so even the longest edge still sees its tile. Retire every byte rank strictly below the next batch start minus $\rho$, then the remaining ranks at the end. Each retirement reads the last genuine row from that slot before any later batch can write it. Only retired ranks have changed their old borders, so every next diagonal and insertion still sees its own old input. An incoming rank below the current span has no tile to read, but its old diagonal can still be present. [One test](../../tests/graph_limits.rs) alternates a walk across a 31-rank jump with a long edge out of the source, using decreasing IDs. With $w$ bytes per price the ring needs

$$
wF\bigl(W+64(R+1)\bigr)
$$

bytes. If the ring would be no smaller than the strip, the solver keeps the entire strip instead. That takes $65wFW$ bytes. Traceback always keeps entire strips because it has to walk back through them.

For example, take a score with one gap line on a chain of 999 bytes. The two wide rows need 96,000 bytes. Here $\rho=1$ and $R=64$. The packed score needs $2\cdot3\cdot(1000+64\cdot65)=30{,}960$ bytes with two-byte prices and half of that with one-byte prices. The 65 slots take most of it, so on a chain of fewer than about 280 bytes the wide rows would be smaller. Now add an edge from the first byte to the last. It has $\rho=998$, so the solver keeps the entire strip. That takes 390,000 bytes, or 195,000 with one-byte prices. These counts exclude spare capacity. If the allocator refuses the packed workspace, [the worker](../../src/graph/adaptive.rs) can drop it and use the wide rows with the original cutoff. [The tests](../../tests/graph_memory.rs) refuse each allocation of a call in turn and check that a shortage never turns into a miss.

The length mask uses two machine words per rank. A moving band adds
one level per rank and a linear scan of the preceding border per strip.
Only traceback saves the chosen spans, two words per strip. A moving
trial requires $m\le V+\lfloor m/8\rfloor$ to fit its length mask,
so even this list uses $O(V+1)$ space. All these reservations are
optional and released before a full retry.

The infix scan holds at most 256 query words, 4,096 prefix slots and
2,048 hit coordinates. It allows at most $4W$ backward visits and
bucket comparisons combined for a direct scan. Building a shared
table and probing it have separate limits of $4W$ each. Traversing
the graph costs $O(V+E)$ in addition to these visits. Ordering the
hits takes $O(h\log h)$ for $h$ hits. Finding the largest gap
takes one pass with constant extra space. The scan releases its
private buffers before the first fill. Two regions reuse the same
scratch. A path call can pay for a third fill, but only the winning
region saves borders for traceback.

Overlap also needs two machine-word distances per cut, released on return. A worker keeps at most 2 MiB of requested cell storage between calls. A new wavefront can run while the worker still holds that storage. Its temporary tables are released before a retry. The retention limit excludes the graph, temporary allocations and the returned answer.

## Ordered queries on a fixed graph

Every query is solved against the same immutable DAG. The [batch
worker](../../src/graph/batch.rs) chooses a serial loop or an indexed
parallel collection. Query length and edge count estimate the cost of
splitting a group. They cannot select a path, omit a query or change a
threshold. For either route the scalar worker receives the same bytes,
prices, objective and inclusive bound. It starts a fresh solve even after
an error. Workers can reuse scratch and read a shared table of graph
words. No query supplies a price or traceback decision to another.
The canonical backward decisions therefore give the same walks, cuts
and runs on any worker.

### Sharing graph words

For ordinary infix calls in a group of at least eight queries, the
[word table](../../src/graph/strip/seed/index.rs) can reverse the
lookup order. Build a list of occurrences at each graph word hash.
For each query block visit the entire list and compare full keys.
This enumerates the same pairs of block number and graph occurrence
as visiting all matching block numbers at each occurrence. In
particular two equal blocks still contribute twice. Only the sorted
multiset enters the [window test](#how-can-words-cover-every-free-start).
If either enumeration exceeds a limit, that enumeration contributes
no partial result.

The first eligible query initializes a shared table once. Its owner
borrows the very same immutable DAG through the join. Each lookup
checks the identity of that borrow. At most $2W$ heads and $2W$
occurrences fit the chosen widths, with at most 1 MiB of requested
table storage across all workers. A failed build leaves individual
scans available. A failed lookup can still use full dynamic
programming. The table drops before the consumer sees even one
result. No later group can observe it, even when a worker or a
vertex ID is reused for another graph.

### Bounding pending paths

The caller takes whole inputs up to the count or byte target. For
ordinary traceback it admits a contiguous prefix of at most
[`placement_window`](../graph.md#predict-pending-walk-storage) records.
Each admitted input has exactly one slot. During the join, unfinished and
finished slots together cannot exceed that prefix length, even if the
first input finishes last. The indexed collection places slot `i` at
offset `i`. Even with [two regions](#how-can-two-distant-placements-compete)
one orientation builds [only the winning path](../../tests/graph_memory.rs).
In a two-strand search, at most one extra path per active
worker is live during comparison. Only the winner can occupy its slot.
All workers finish before the first result leaves the group. Admission
of the next group requires the consumer to drain this one.
Thus a stalled reader cannot grow the queue. Even if one path alone
exceeds the estimate, every nonempty prefix admits at least one input.

For [two witnesses](../../src/graph/batch/alternatives.rs), halve
the ID budget per path and the record cap. Let $W$ be the resulting
number of admitted reads and $P$ the pool size. During primary
selection a slot can have two live orientations. During the next
selection it can hold that one primary and two competitors. A completed
slot holds at most two paths. Only a worker still selecting a competitor
can need the third path, and it processes one slot at a time. Thus
$2W + \min(P,W)$ bounds the number of live walk and run payloads.
A trial that retries has produced no qualifying competitor to retain.
The bound excludes caller-owned results and worker scratch. Offsets,
scores and slot storage are separate. An exhausted result vector can
still own its slot storage while the next group is computed.

Rust returns errors in their slots. Python drains earlier slots before
raising a saved input exception. The CLI writes the valid prefix in
order, flushes the output for the batch and then reports an earlier
row error ahead of a later parse error. A failed flush can itself
prevent publication of the valid prefix.

### Validate a walk before formatting it

A public placement may come from another graph. [GAF replay](../../src/graph/io/gaf.rs)
checks the query range and end cut, rejects empty or overflowing runs
and checks both consumed lengths. The start cut must be the source or
a known byte. A guessed topological rank is usable only if its stored
ID equals the supplied ID. Each step must have the previous rank as
a predecessor. Paired steps must agree with the indicated match or
mismatch in the selected orientation. For a reverse hit, replay
uses the original query interval in reverse order, complementing each
paired byte. This checks the path's structure, without claiming optimality
or recomputing its score.

An imported segment contains consecutive IDs and has no internal
branch, entry or exit. GFA construction and snapshot validation enforce
this. After checking all steps, the writer can advance to the end of
each segment or the end of the walk. Only the first segment can have
an uncharged prefix. Only the last can have an uncharged suffix. The
path interval starts at the first offset and extends by exactly the
walk length, including deletions. Adding the last suffix gives the full
path length, including when both cuts fall inside one segment. The DAG
cannot revisit a segment, so this sum fits in the vertex count.

Segment ranges partition the vertices. With one nonempty segment per
vertex and maximum ID equal to the vertex count, ID order is exactly
`1..=V`. Otherwise the writer checks a predicted segment's range and
falls back to binary search on a miss. Import records whether any name
can be misread as an orientation or a stable interval. If so, check
every name on the charged walk before emitting a byte. Ambiguity off
the walk does not suppress a valid row. No temporary path string is
needed. Missing placements and valid scripts without a paired column
have no GAF row.

### Count one placement per read

The [support table](../../src/graph/support/table.rs) consumes either a
solver result for its own immutable DAG or a caller result that has passed
the same structural replay. Thus each consumed ID is real and distinct.
Repeating one would make a directed cycle. Each charged edge also occurs
at most once. Expanding just the non-insertion runs assigns exactly one
of match, mismatch or deletion to each ID. Carrying the previous ID across
insertions enumerates the consecutive edges, starting only at the second
ID. A reverse hit uses the same order.

When testing both kinds of tie, record the two independent diagnostics
before classifying the hit. A hit with no paired column increments only
the unpaired category. Otherwise the logical union of the two exclusion
reasons decides between one exclusion and one vote. A bounded miss on
the competitor cannot hide a tie because the primary qualified at the
same threshold. No competitor ever contributes a second vote.

When both comparisons are supplied, an alternative is also a qualifying
placement before exclusion. Its strand's original optimum cannot be
worse than that alternative or better than the primary. This orders the
three scores for either objective and can expose mismatched input parts
without solving the problem again.

Each accepted read with walk length $n$ contributes $n$ visits and $n-1$
edges. Each individual counter and each diagnostic is bounded by the
number of processed reads, including after merging tables for disjoint
inputs. Checking the sums of reads, visits and edge traversals before
updating therefore suffices to prevent any overflow. The table needs
no fallible allocation during an update. It checks the graph identity and
policies before merging, so the two sorted tables correspond row for row.

## Check the examples and boundaries

Run these from the Bitfront repository. [Small cases](../../src/graph/tests/intervals.rs) enumerate complete paths, legal intervals and every edit script. They price maximal gap runs directly and compare the keys of whole reversed scripts. The [larger reference](../../src/graph/tests/whole.rs) tries whole runs in a full matrix. Neither calls a production transition. The tests compare ranges, cuts, walks, runs, CIGAR and thresholds across routes. They also inspect losing fields, partial strips, memory refusals and the progressive state after each read.

The [strand oracle](../../src/graph/tests/strands.rs) supplies its own
complement table, interval transformation, allowance swap and comparator.
It uses complete scripts on tiny graphs and a whole-gap table on larger
ones. It also exchanges the input orientations and checks the tie rule.
[Caller tests](../../tests/graph_strands.rs) include malformed placements
and [allocation tests](../../tests/graph_memory.rs) refuse the second solve.

```sh
cargo +1.91.1 test --locked --release --lib -- graph:: poa:: --include-ignored
cargo +1.91.1 test --locked --no-default-features --test graph --test poa --test graph_strands --test graph_memory
cargo +1.91.1 test --locked --no-default-features --test graph_batch --test graph_io --test graph_limits
cargo +1.91.1 test --locked --release --test graph_evidence --test graph_alternatives --test graph_support
cargo +1.91.1 run --locked --no-default-features --example graph_evidence
RAYON_NUM_THREADS=1 cargo +1.91.1 run --locked --release --no-default-features --example graph_batch
cargo +1.91.1 run --locked --no-default-features --example graph_modes
cargo +1.91.1 run --locked --no-default-features --example poa
```
