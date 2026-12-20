# Splitting a global alignment without trusting the cuts

A long exact match suggests a place to cut two strings. If we align the pieces separately and join them, could a path that misses the match cost less?

For [global Levenshtein distance](../alignment.md#comparing-a-read-with-a-reference), Bitfront can sometimes settle that question by keeping the cuts in the **query** and letting the cuts in the **target** move. Each substitution, insertion or deletion costs one.

## Two optimal ways to cut the same pair

Align `ACGTTAGCC` to `ACCTAGTCC`. The bars separate pieces and the dashes mark gaps. Both alignments cost three edits:

```text
              First cut after AC     First cut after ACC
Query         ACG | TTA | G-CC       ACG | TTA | G-CC
Target        AC- | CTA | GTCC       ACC | T-A | GTCC
Edits          1     1      1          1     1      1
```

Could a different split cost only two? It would have to align at least one query piece for free. Check the **whole target**, `ACCTAGTCC`:

| Query piece | Where could it match for free? | What rules that out? |
| --- | --- | --- |
| `ACG` | At the start | The target starts with `ACC`. |
| `TTA` | Anywhere | The target has no consecutive `T`s. |
| `GCC` | At the end | The target ends with `TCC`. |

Every piece costs at least one. Either split attains all three lower bounds, so the global minimum is **3**. The first cut belongs to an optimal path in each example. Neither position is compulsory.

## When the piece costs add up

Let $d_i$ be the minimum cost between the proposed cuts for piece $i$. The proposed target pieces must cover the target in order, without omissions or overlap. Write $D=\sum_i d_i$.

Now let $L_i$ be the minimum cost for the same query piece when its internal target boundaries are free. Keep the first piece pinned to the start of the target and the last pinned to the end. This gives a prefix search, infix searches for the interior pieces and a suffix search. The independent winners need not fit together.

**Claim.** If every $L_i=d_i$, joining optimal paths between the proposed cuts gives an optimal global path.

**Proof.** Split any global alignment when it reaches each query cut. If several target-only steps occur at a cut, assign each step to exactly one side. Each resulting path is an allowed placement for its query piece, so it costs at least $L_i$. In the other direction, the proposed paths do fit together. Thus

$$
\sum_i L_i \leq \operatorname{ED}(Q,T) \leq \sum_i d_i.
$$

Equality piece by piece closes both bounds. For a piece costing $d_i>0$, Bitfront need only rule out placements costing at most $d_i-1$. A zero-cost piece needs no check.

**When the test fails.** Split `AAAA` into `AA | AA` against `AAA`. Both the prefix and suffix `AA` match for free, but they share the middle target byte. The independent lower bound is zero. The true distance is one, forced by the lengths. A cheaper placement in isolation need not improve the full path.

## Where to look for a cheaper placement

Scanning the whole target afresh for every piece would be expensive. Two observations restrict the search.

First, let the query and target have lengths $m$ and $n$. After consuming $i$ query bytes and $j$ target bytes, the path is on diagonal $z=j-i$. Every path costing at most $B$ satisfies

$$
|z|+|n-m-z| \leq B.
$$

It must get from diagonal zero to $z$ and then to $n-m$. Only a gap byte changes the diagonal, by one. Bitfront can restrict the lower-bound tests to this strip **provided the completed sum $D$ is at most $B$**. The proposed path then proves that an optimum lies in the strip too.

Second, a cheap placement must leave several recognizable groups of short matches, called **witnesses**. Their locations narrow the strip further.

### How many witnesses must survive?

Divide a query piece into $s$ disjoint eight-byte seeds, leaving any short tail aside. Suppose a placement costs at most $k$ edits, with $s-k\geq4$. There are at least **$s-k-3$ distinct starting seeds** from which the next one, two, three and four seeds together cost at most zero, one, two and three edits respectively. The groups can overlap.

**Proof.** Split the placement at seed boundaries as before. Let $C_j$ count edits through the first $j$ seeds, with $C_0=0$. Set

$$
A(j)=j-C_j.
$$

This starts at zero, rises by at most one per seed and ends at or above $s-k$. For each level $r=0,\ldots,s-k-4$, take the **last** boundary $j$ with $A(j)=r$. At least four seeds remain because the sequence must still climb at least four levels. Every later value exceeds $r$: if it fell below, it would have to visit $r$ again on the way up. Consequently, for $1\leq h\leq4$,

$$
A(j+h)>A(j) \quad\Longrightarrow\quad C_{j+h}-C_j\leq h-1.
$$

Different levels choose different boundaries. The next seed after each boundary starts a witness.

For example, ten seeds with three edits give at least four witnesses. Here two edits land in the second seed:

```text
Seeds consumed j     0  1  2  3  4  5  6  7  8  9 10
Cumulative edits     0  0  2  2  2  2  3  3  3  3  3
A(j)                 0  1  0  1  2  3  3  4  5  6  7
Last visit to 0..3         ^  ^  ^     ^
```

Boundaries 2, 3, 4 and 6 give starting seeds 3, 4, 5 and 7, numbering seeds from one. The first visit to level zero would have failed: the first two seeds cost two edits.

### From witnesses to a window

Bitfront verifies the first seed literally after hashing and checks the nearby sequence for evidence compatible with the edit limits. A witness on diagonal $z$ puts **both** endpoint diagonals of the piece within $[z-k,z+k]$. Reaching either endpoint from the witness cannot use more than the piece's entire budget.

For a repeated seed, Bitfront can keep the interval from the first to the last plausible diagonal. Filling holes in this interval admits extra candidates, so it is safe for exclusion. If a window is too wide, each endpoint still needs support from at least $s-k-3$ distinct starting seeds. Many copies of one seed cannot supply that support. Bitfront checks the resulting window with an exact bounded infix search.

The small strings above illustrate the proof. The [partition search](../../src/partition.rs) runs on long inputs and can retry with larger pieces. An incomplete [witness scan](../../src/witness.rs) cannot establish absence. If the partition fails, Bitfront can continue the wavefront. At handoff, rust-edlib can try an [adaptive corridor](exact-corridors.md) before falling back to ordinary Myers with the original cutoff.

## When to build a witness index

A certificate that discards most cuts can still cost more to build
than the remaining search. Let $N$ be the longer length, $s$ the
current score depth and $r$ the observed reach. If progress continued
at the same rate, the final distance would be about $sN/r$. Squaring
this estimate and comparing it with $cN$ units of preparation gives

$$
r^2 < (s^2/c) N .
$$

[`sampled_score`](../../src/partition.rs) uses integer division on the
right. At depth 512 it uses $c=32$. An earlier switch uses $c=64$
because an early sample can underestimate later progress. The
multiplication test also works at $r=0$. The local wavefront's
coordinate check bounds the sum of the two reaches below $2^{32}$,
so the square fits in `u64`. Depth is at most 512 in this test.
The estimate is a scheduling rule. It supplies no lower bound on
the optimal score.

Over a binary alphabet, a literal word of eight bytes takes only
$2^8$ values. A single-word index can return many candidate positions.
For scores, Bitfront may ask rust-edlib to try its overlapping
[witness pairs](https://github.com/tmokveld/rust-edlib/blob/e7b7631a9865f691e6a609ea9eb7bb510857f5ed/docs/proofs/partitions.md) instead. The shorter length must be at least 65,536,
the longer at most $2^{20}$, the length difference at most the
shorter length divided by eight, and the remaining allowance above
that difference at least 2,048. The shorter input must pass the
repetition screen and show exactly two byte values in its first 128
positions. The rest can contain any bytes. These checks choose a
complete score solver. A false prediction can waste time but never
rules out a placement.

The explicit probe can reuse a classification. An exact score or an
exhausted inclusive cutoff settles the request. An error leaves the
ordinary partition attempt available. Alignment requests retain
their original reconstruction policy. See [the measurements](measurements.md#sharing-the-global-score-search)
and [the search schedule](algorithm-selection.md#which-solver-should-try-the-displaced-diagonals).

## Check the scores

```sh
bitfront distance --mode prefix ACG ACCTAGTCC  # 1
bitfront distance --mode infix  TTA ACCTAGTCC  # 1
bitfront distance --mode suffix GCC ACCTAGTCC  # 1
bitfront distance ACGTTAGCC ACCTAGTCC          # 3
bitfront distance AAAA AAA                     # 1
```

## Selected prior work

[Deng, Li and Feng (2014)](https://doi.org/10.1145/2588555.2593675) use sums of substring distance bounds to filter candidates. [Pigeonring](https://doi.org/10.14778/3275536.3275539) considers cumulative error limits over consecutive fragments. [A*PA2](https://doi.org/10.4230/LIPIcs.WABI.2024.17) tests whether seed matches extend cheaply, and [Groot Koerkamp's research note](https://curiouscoding.nl/posts/path-pruning/) discusses merging adjacent matches. Bitfront uses the bounds to check whether one compatible partition attains them all, then reconstructs the path one certified piece at a time.
