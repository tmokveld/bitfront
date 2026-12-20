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

### Recovering the whole run

For an ordinary overlap, shorten one side along the diagonal as above. For a gap overlap, keep the forward reach and append the reverse half of the gap there. Moving the join forward by $t$ diagonal positions shortens both inputs of the remaining reverse subproblem by $t$. Its cost cannot rise. If the reverse gap would run past the end, shorten it to fit: the remaining suffix then lies on an axis and can only get shorter. The saved extension cost would strictly improve the candidate, so this cannot happen at a winning split.

Bitfront records the cost just **before** each half opened. For example, if the forward state costs $s_f$ and its opening followed a prefix of cost $A$, the gap consumed $(s_f-A-a)/b$ bytes on that side. The two origins identify the whole run. A score alone does not supply these origins.

[Reconstruction](../../src/affine/trace.rs) removes that run, solves the two remaining spans with ordinary endpoints and inserts the gap once. A cheaper solution to either span would give a cheaper complete alignment. Joining adjacent runs of the same kind cannot raise the price. The reconstructed path therefore attains the optimum, though another optimal path can put the gap elsewhere.

## The same split at a grid checkpoint

A tiled affine grid saves incoming edges rather than wavefront rows. Refilling a tile from those edges reproduces the needed prefix: each cell depends only on earlier cells and the incoming states. A cut through the ten-byte gap shows why the best prefix cost alone is insufficient.

At byte five the best prefix costs $H=104$, but continuing the winning formula needs its gap-ending state $G=120$. Its excess over the best prefix is **16**. Relative to opening a fresh gap from $H$, continuation saves $c=H+a-G=24$. The next five bytes therefore add $120-24=96$ to $H$, giving 200.

In general, when a continuation wins over a fresh opening, its excess is $G-H=a-c$. [Grid traceback](../../src/affine/grid/trace.rs) carries that excess, direction and piece into the preceding tile. Until it finds the opening, it must recover this state, not switch to a cheaper prefix that cannot supply the continuation. The [byte difference proof](advanced-affine.md#recovering-scores-that-wrap-around-a-byte) explains how to recover the costs even when absolute values wrap.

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

## Selected prior work

[BiWFA, Sections 2.3–2.5](https://doi.org/10.1093/bioinformatics/btad074) derives balanced breakpoints and the opening refund for a single affine formula. [Singletrack](https://doi.org/10.1093/bioinformatics/btag183) addresses wavefront traceback. Bitfront keeps the whole-run formula at a two-piece split, so the two smaller alignments can be recovered without asking either one to choose the formula again.
