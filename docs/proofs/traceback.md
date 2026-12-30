# Exact traceback across boundaries

A score tells us what an alignment costs. To return an [edit path](../alignment.md#reading-the-edit-path), Bitfront must also recover where each edit occurred. Two shortcuts make this harder: discarding intermediate rows and searching from both ends. A cut through an affine gap can even change which gap formula looks cheapest.

The examples use global alignment. A cell $(i,j)$ has consumed $i$ query bytes and $j$ target bytes. Its diagonal is $z=j-i$. A wavefront records how far a search reaches on each diagonal at a given cost.

## Replaying only the rows that matter

Suppose a unit-cost search reaches a known cell on diagonal 2 at edit depth 35. The previous saved row is at depth 32. Which diagonals must we reconstruct?

| Depth | Edits left to the cell | Possible diagonals |
| ---: | ---: | --- |
| 32 | 3 | −1 through 5 |
| 33 | 2 | 0 through 4 |
| 34 | 1 | 1 through 3 |
| 35 | 0 | 2 |

**Claim.** To trace an exit at depth $D$ on diagonal $z$, it suffices to replay row $s$ on

$$
[z-(D-s),\;z+(D-s)]
$$

intersected with the original search band.

**Proof.** A substitution preserves the diagonal. A gap byte changes it by one. Any number of free matches leaves it unchanged. So a path outside this interval cannot reach the exit with the remaining edits. Conversely, each retained diagonal reads only itself and its two neighbors in the preceding row, where the interval is one wider on each side. Starting with the saved row, induction gives exactly the original reaches throughout the replay region. Positions excluded by the original band retain their original unreachable status.

The [checkpoint code](../../src/alignment/checkpoint.rs) saves a row when **leaving** it. If the exit itself is a checkpoint depth, tracing the last edit still requires the previous checkpoint. At depth 256 the previous checkpoint is 240; at 257 it is 256. The change from 16 to 64 rows between saves changes the amount of replay, not which predecessors are available.

## When the fronts go past one another

```text
Query    XABCY
Target   ZABCW
```

One substitution from the left reaches $(4,4)$ after matching `ABC`. One from the right reaches $(1,1)$ in forward coordinates. The fronts overlap by three matches. Joining at $(4,4)$ leaves just `Y` versus `W` for the reverse trace. Adding both complete traces would count `ABC` twice.

**Why an earlier cell is reachable.** Shortening both prefixes by one cannot increase their optimal cost. If the last column pairs two bytes, drop it. Otherwise suppose the path ends in a run of target-only bytes. If the preceding column pairs two bytes, remove its query byte and make its target byte the first byte of the run, dropping the run's last byte. The gap length stays the same. If the preceding run consumes only query bytes, shorten both runs by one. The other direction is symmetric. Repeat as far as needed. This argument also works for whole-run affine costs.

For lengths $n,m$, the reverse diagonal corresponding to $z$ is $(m-n)-z$. On corresponding diagonals, forward and reverse target reaches $F$ and $R$ overlap when $F+R\geq m$. The shortening argument lets us use the forward endpoint and trim the reverse reach to it. Conversely, splitting an optimal unit-cost path after the forward share of its edits gives such an overlap once the two budgets sum to the optimum. Testing successive sums makes the [first unit-cost meeting](../../src/wavefront.rs) optimal.

### Recovering an edit at a clipped cell

The meeting cell need not be the furthest one in the replayed row. Consider an exact-cost cell $(i,j)$ with cost $s>0$ and both coordinates positive. Let $B$ be the largest target coordinate offered by one edit from row $s-1$ on the three possible predecessor diagonals, **before** extending matches.

- If $B\leq j$, some optimal last edit ends at or before $B$. All columns from there to $j$ match, so the suffix from $B$ to $j$ does too.
- If $B>j$, shorten the chosen predecessor by $B-j$ on its diagonal. It now places that edit exactly at $(i,j)$ and costs at most $s-1$.

In either case the predecessor cannot cost less than $s-1$, or this path would improve the known score. For the same reason a paid substitution cannot actually be a free match. Thus [undoing one edit](../../src/alignment.rs) and its trailing matches returns another exact-cost cell. At an axis only the remaining gap is possible. This is why replay can start inside an overlap without storing the original path to that point.

## Bounding sparse history before recording it

Consider a fixed-end global alignment. Let $D$ be the signed final
displacement, $g$ the cheaper cost of a whole gap and $e$ the smallest
extension price. A script must pay at least $g(|D|)$. When the prices
are large, many score levels are unreachable. The
[sparse search](../../src/affine/compute.rs) processes reachable scores
in order and can first try a small budget above this compulsory cost.

Suppose a trial has ceiling $B$. At score $s$ keep only diagonals $z$
satisfying

$$
s + e |D-z| \le B.
$$

This test must preserve the predecessor history as well as the optimum.
A transition from $(s',z')$ costs at least $e |z-z'|$, even if the gap
is already open. By the triangle inequality,

$$
s' + e |D-z'| \le s + e |D-z| \le B.
$$

So every predecessor of a retained state is itself inside the bound.
Free matching extensions keep the same price and diagonal. Induction
in score order gives the same reaches and the same ties in the
retained cells as a full sparse pass. A successful trial therefore
has enough history for ordinary recovery.

For example, take $g(l)=100+l$ for $l>0$, a displacement of 1,000
and mismatch price 70. The compulsory cost is 1,100. A trial allowing
four more substitutions has ceiling 1,380. At cost 1,300 a diagonal
901 is too far from the sink. Diagonal 920 is still eligible, even
though opening a *new* gap there would be too expensive. The gap
might already be open.

The allowance of four times the smaller of a mismatch and $g(1)+e$
is a scheduling choice. It need not describe a feasible script.
The implementation tries it only on substantial fixed displacement
when it consumes at most one eighth of the remaining budget. A miss
or failed allocation restarts at the original limit. A subproblem
with an already certified recovery price skips this trial.

### A large score can have a small offset

A completed sparse match row stores the furthest **target coordinate**.
Every real value lies between zero and the target length inclusive.
A missing predecessor uses $-2$ so that even an increment leaves a
negative value. A candidate step is computed in a wider integer,
checked against the diagonal's last legal vertex and extended before
the completed offset is stored. A temporary step past the right edge
therefore never needs to fit in the narrow cell.

With target length at most 32,767, a signed 16-bit cell represents
the full completed row, including absence. A target of length 32,768
requires wider cells. Score labels, query coordinates, gap states and
row indices keep their own widths. The [storage selector](../../src/affine/compute/dense/offsets.rs)
can promote an existing workspace permanently, so alternating large
and small requests need not alternate allocations. This halves the
bytes per compact match offset. It does not halve the whole workspace.
Dense kernels have different temporary values and retain their own
width checks.

[Regression tests](../../src/affine/compute/sparse_tests.rs) cover
the width boundary, large prices, inclusive limits, tied placements
and reuse after promotion.

## Recovering the same path from prefix prices

For fixed global endpoints, a long sparse search can visit many more
score and diagonal pairs than there are cells in the input rectangle.
The [price table](../../src/affine/compute/band.rs) can then replace the
history of completed reaches. Keeping only a minimum price per cell is
enough to reproduce the existing [Singletrack walk](../../src/affine/trace.rs).
The reason depends on **which** cells the walk visits.

Write $D(i,j)$ for the least price from the origin to a pair of prefix
lengths. Opens are nonnegative, extensions and mismatches strictly
positive, matches free. The cheaper whole gap is strictly increasing
and subadditive. These facts hold for either order of the two pieces.

### Prices increase weakly along a diagonal

Take an optimal path to $(i+1,j+1)$ and remove the last byte on each
side. A final pair simply disappears. For a final gap preceded by the
opposite gap, shorten both. For a final gap preceded by a pair, drop
one byte of the gap and unpair the last pair. Put its surviving byte
at the front of the gap, restoring the old length. None of these
operations increases the price. Thus $D(i,j)\le D(i+1,j+1)$.
The argument also works after appending arbitrary bytes to either input.

A binary search can now find the last real point at a requested price
on a diagonal. This point need not appear in a greedy wavefront. For
two equal one-byte inputs, for example, an optimum prefix ending at
$(1,0)$ uses a gap, but greedy extension from the origin already
reached $(1,1)$.

### Which frontier points matter

Start at the sink. Maintain two facts about the current point $P$ of
price $s$.

1. An optimal prefix to $P$ followed by the recovered suffix is globally
   optimal. We can price the two pieces separately without losing any
   discount.
2. $P$ is the last real point on its diagonal with prefix price $s$.

Consider the last paid move of an optimum prefix to $P$, from $R$,
followed by $a$ matches. Advancing $R$ to the last point of its price
on its diagonal advances both coordinates by some $b\ge0$.
**We claim $b\le a$.**

For a mismatch, $b>a$ would reach or pass $P$ at a smaller prefix
price. For a target-only gap, write $P=(i,j)$ and let $c=b-a>0$.
If $P$ is interior, finish the gap from the advanced point, extending
the target with arbitrary bytes if needed. This reaches $(i+c,j+c)$
at cost at most $s$. Diagonal monotonicity sandwiches the price at
$(i+1,j+1)$ between $s$ and $s$, contradicting maximality. The query
coordinate $i+c$ already exists, so the only possible boundary case
is that $j$ ends the target. Stop the gap $c$ bytes early. This reaches
$(i+c,j)$ strictly more cheaply, even when the gap disappears. The
remaining query-only suffix can only get cheaper too. This contradicts
global optimality. A query-only gap is symmetric.

Consequently the advanced predecessor can make the same paid move
and keep the remaining $a-b$ trailing matches. A cheaper move there
would contradict the prefix optimum. The advanced predecessor thus
satisfies both facts at a strictly smaller score.

### Why greedy extension preserves the predecessor tests

Induct on $s$. At zero the maximal point is the initial literal
extension. At positive $s$ the advanced predecessor is recorded by
induction. During a gap, a further reach at the same price in the
same open piece can displace the intended reach. Apply the preceding
argument to the outstanding extensions of that piece. They cost the
same per byte from either reach. An overrun beyond the $a$ matches
would again violate maximality in the interior or save at least one
extension at the edge. A smaller advance leaves enough identical bytes
to finish at $P$. The same reasoning at the completed move permits
greedy matching up to $P$, and maximality forbids passing it. The
[return bound](#bounding-sparse-history-before-recording-it) retains
all these states. Thus the completed wavefront records $P$.

Every predecessor accepted by the ordinary walk has the exact minimum
prefix price at its location. A cheaper prefix would improve the
current path. Applying the argument above to that particular move
shows that the wavefront recorded the last representative of that
price. Conversely any successful test using the table supplies an
optimal prefix followed by the indicated edit and literal matches.
Its predecessor satisfies both facts and hence occurs in the original
history. The two walks therefore accept exactly the same tests at each
step. The shared order tries a mismatch first, then shorter gaps,
then piece order and finally target-only before query-only. Both the
match count and every run agree, even when other optimal paths exist.

### Storage and limits

The switch requires a fixed origin and sink, forward sparse traceback,
no recursive recovery, at least 32 bytes on each side, aspect ratio
at most two and at most $2^{20}$ cells including the axes. Each
one-byte operation costs at most 65,535. With these dimensions even
the bound $(n+m)\cdot65535$ fits in 32 bits. It opens the entire
rectangle in the rolling solver. All offers use signed 64-bit prices.

The match buffer stores a saturated copy of each minimum. The caller's
active limit is strictly below the saturation value. A successful
trace can therefore ask only for exact, unsaturated prices. Missing
prices are rejected before interpreting an offset. The table uses
one signed 16- or 32-bit value per cell plus one row of gap offers.
The search estimates work by counting visited match-row slots. For $p$
active gap lines, it tries the table after $\lfloor(n+1)(m+1)/(4p)\rfloor$
slots. A sparse update considers opening and extending both directions
per piece. This work estimate affects scheduling only. Reserving the
rolling row and enlarging the existing match buffer must succeed before
discarding any rows. If either fails the ordinary sparse recurrence
continues. One table lookup takes logarithmic time. The
[tests](../../src/affine/compute/sparse_tests.rs) compare runs with
the unchanged sparse walk and check the sentinel and shape limits.

## Cutting a gap without paying twice

Take a mismatch price of 61 and the two-piece gap cost

$$
g(l)=\min(40+16l,\;4+20l),\qquad l>0.
$$

Align `AC` to `A` followed by ten `T`s and `C`. A single ten-byte gap attains the [length lower bound](affine-proofs.md#direct-proof-a-lower-bound-from-the-sequence-lengths). Now imagine a cut halfway through it.

| Formula | Five bytes | Ten bytes |
| --- | ---: | ---: |
| $40+16l$ | 120 | **200** |
| $4+20l$ | **104** | 204 |

Choosing the cheaper piece on each half and refunding its opening gives $104+104-4=204$. The correct answer is **200**. The winning formula loses on **both** halves.

For a gap priced by $a+bl$, a forward half of length $x$ and a reverse half of length $y$ must use the **same direction and formula**. They then contribute

$$
(a+bx)+(a+by)-a=a+b(x+y).
$$

Here the two reaches priced at 120 each give $120+120-40=200$. A meeting outside a gap gets no refund. Reversing both strings preserves which string consumes the gap bytes.

### Which score differences must the search keep?

Assume the usual wavefront recurrence, with separate reaches for each gap direction and formula. Call the ordinary best state $M$. Let $X$ be the mismatch price and $P$ the largest of $X$ and all first-byte prices $a+b$. Bitfront needs to compare $M$ rows up to $P$ cost units apart. Within a gap priced by $a+bl$, it needs only $b$ units of separation.

**Proof.** Take an optimal path of price $C$, pricing each gap by a formula attaining its whole cost. Look for a cut near $C/2$ in cumulative cost. If a boundary between whole operations lies within $P/2$ of that midpoint, the prefix and suffix costs differ by at most $P$. This gives an ordinary split.

Otherwise the midpoint lies inside a gap: no single mismatch could jump across the whole interval. Let $A$ and $B$ be the prices before and after this gap of length $l$. At an interior cut after $x$ gap bytes, the difference between the independently opened half costs is

$$
\Delta(x)=(A+a+bx)-(B+a+b(l-x)).
$$

Before the gap the ordinary difference is less than $-P$; after it the difference is greater than $P$. Including the extra opening at each respective end gives $\Delta(0)<-P+a\leq-b$ and $\Delta(l)>P-a\geq b$. Each byte changes $\Delta$ by $2b$, so some **interior** integer cut has $|\Delta(x)|\leq b$. With a zero opening that cut can also be treated as an ordinary split.

At an ordinary cut, replacing either side by a cheaper path would improve the whole alignment. At a gap cut the same argument holds for a cheaper half in the **same gap state**, because the opening refund stays fixed. The furthest reaches for those states therefore meet or pass the cut. The search has retained the rows it needs to compare them.

The **first** affine overlap need not win. If the larger half costs $s$, an ordinary candidate costs at least $2s-P$. A gap candidate costs at least $2s-b-a\geq2s-P$ after the refund. The [bidirectional search](../../src/affine/compute/dense/bidirectional.rs) can stop looking for a cheaper split when this lower bound reaches the best complete cost.

### Rejecting disjoint projections

During traceback a long query-only gap can leave both searches at the same target
position for hundreds of successive prices. Their target reaches
already overlap. They may still be far apart in the query.

A forward reach at target position $h$ on diagonal $k$ has consumed
$h-k$ query bytes. A reverse reach at $h'$ must be on
$k'=n-m-k$, where $m$ and $n$ are the query and target lengths.
Every meeting, including a paid gap, requires $h+h' \ge n$. Thus

$$
(h-k)+(h'-k') = h+h'-(n-m) \ge m.
$$

Within a block of 32 diagonals starting at $l$, subtract $l$ from
the largest target reach to bound every query reach in the block.
A short final block obeys the same inequality. At a fixed price and
diagonal, $M$ dominates both gap directions of every formula. The
maximum block bound across the retained $M$ rows therefore covers
every candidate. A stale maximum can only delay rejection. Negative
sentinels cannot win the full overlap test since a live target reach
is at most $n$.

The radius and both running target maxima never decrease. When they
first permit a meeting and the projection is still active, scan the
retained $M$ rows including the pending row. Include each new row
until the projection retires. Exact prices can have holes, so
inspecting only the newest row would be unsound. If the query bounds
sum to less than $m$ the search skips all joins for this price. Equality still requires
testing the original diagonals, directions, formulas and lags in order.

Score-only searches always use the original target test and joins.
During traceback, retire the projection when $2s$ reaches the incumbent cost $C$,
initially the inclusive limit plus one. Any later tested round $t$
satisfies $2t<C+P$, so $2(t-s)<P$. With so few rounds left the search
can go straight to the original joins. Since $s$ increases and $C$
can only decrease, a skipped projection update is never needed later.

### Recovering the whole run

For an ordinary overlap, shorten one side along the diagonal as above. For a gap overlap, keep the forward reach and append the reverse half of the gap there. Moving the join forward by $t$ diagonal positions shortens both inputs of the remaining reverse subproblem by $t$. Its cost cannot rise. If the reverse gap would run past the end, shorten it to fit: the remaining suffix then lies on an axis and can only get shorter. The saved extension cost would strictly improve the candidate, so this cannot happen at a winning split.

Bitfront records the cost just **before** each half opened. For example, if the forward state costs $s_f$ and its opening followed a prefix of cost $A$, the gap consumed $(s_f-A-a)/b$ bytes on that side. The two origins identify the whole run. A score alone does not supply these origins.

A trial script can suggest that its midpoint lies inside a long gap.
In that case the search tracks origins immediately. When the last edit
exhausts the budget, an equal remaining suffix still completes the
trial. A wrong prediction changes the amount of work. Origins travel
alongside the same maxima, with openings winning ties. A deferred gap
winner still gets an exact-price second pass.

**Why tightening preserves the cut.** Let $D(k)$ be the minimum
extension price times the distance from diagonal $k$ to the allowed
end diagonals. A paid step from $k$ to $j$ of price $p$ satisfies
$D(k) \le p+D(j)$. Thus every predecessor of a cell retained by the
return bound is also retained. At a winning pair of prices $f,r$,
the reverse half must pay at least $D(k)$ even after refunding a
shared opening, since each gap byte still pays its extension. Hence
$f+D(k)$ fits the optimum, and the symmetric inequality holds on the
other side. All winning pairs and their predecessors survive tightening
to that optimum. The same ordered comparison selects the same split.

[Reconstruction](../../src/affine/trace.rs) removes that run, solves the two remaining spans with ordinary endpoints and inserts the gap once. A cheaper solution to either span would give a cheaper complete alignment. Joining adjacent runs of the same kind cannot raise the price. The reconstructed path therefore attains the optimum, though another optimal path can put the gap elsewhere.

## The same split at a grid checkpoint

A tiled affine grid saves incoming edges rather than wavefront rows. Refilling a tile from those edges reproduces the needed prefix: each cell depends only on earlier cells and the incoming states. A cut through the ten-byte gap shows why the best prefix cost alone is insufficient.

At byte five the best prefix costs $H=104$, but continuing the winning formula needs its gap-ending state $G=120$. Its excess over the best prefix is **16**. Relative to opening a fresh gap from $H$, continuation saves $c=H+a-G=24$. The next five bytes therefore add $120-24=96$ to $H$, giving 200.

In general, when a continuation wins over a fresh opening, its excess is $G-H=a-c$. [Grid traceback](../../src/affine/grid/trace.rs) carries that excess, direction and piece into the preceding tile. Until it finds the opening, it must recover this state, not switch to a cheaper prefix that cannot supply the continuation. The [byte difference proof](advanced-affine.md#recovering-scores-that-wrap-around-a-byte) explains how to recover the costs even when absolute values wrap.

If two paths tie, the edge of a tile can decide which one is returned. Inside a tile, traceback takes the shortest gap that fits. At an edge it first follows a gap that is already open there. Align `0010` to `111001` with a mismatch of 2 and gaps of $\min(1+2n,3+n)$. Both `3D3=1I` and `2X2=2D` cost 9, and normally the one-byte gap at the end wins. With an edge just before the last target byte, the two-byte deletion wins. Either path is optimal. The tiles depend on the input and the build, not on the cutoff, so a cutoff that admits the path doesn't change it.

## Check the paths

```sh
bitfront align --output-format cigar XABCY ZABCW                           # 1X3=1X
bitfront align --output-format cigar --two-piece 61,40,16,4,20 AC ATTTTTTTTTTC  # 1=10D1=
```

The short examples illustrate the arithmetic. The ten-byte gap alone can be solved before any split. To exercise the larger case from the [split regression](../../src/affine/tests.rs), add long, unmatched query flanks and keep the gap between two matching runs:

```python
import json
import subprocess

query = 'X' * 768 + 'A' * 32 + 'C' * 32 + 'Y' * 768
target = 'A' * 32 + 'T' * 10 + 'C' * 32
hit = json.loads(subprocess.check_output([
    'bitfront', 'align', '--output-format', 'json',
    '--two-piece', '61,40,16,4,20', query, target,
]))
assert hit['score'] == 2 * (40 + 16 * 768) + 200
assert hit['cigar'] == '768I32=10D32=768I'
```

The [unit path tests](../../src/tests/alignment.rs) replay across both checkpoint strides. The [grid tests](../../src/affine/grid/tests.rs) exercise gaps crossing actual tile boundaries in both directions.

## Experimental results

The [history measurements](measurements.md#choosing-how-much-history-to-keep) report the allocation and time effects of trial prices and compact offsets. The [prefix price comparisons](measurements.md#switching-from-reaches-to-prefix-prices) include controls that keep the original history.

## Selected prior work

[BiWFA, Sections 2.3–2.5](https://doi.org/10.1093/bioinformatics/btad074) derives balanced breakpoints and the opening refund for a single affine formula. [Singletrack](https://doi.org/10.1093/bioinformatics/btag183) addresses wavefront traceback. Bitfront keeps the whole-run formula at a two-piece split, so the two smaller alignments can be recovered without asking either one to choose the formula again.
