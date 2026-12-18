# Bounding an affine search and recovering the path

The [elementary affine proofs](affine-proofs.md) can settle a global alignment before a general search starts. Even when those tests fail, Bitfront can sometimes rule out a gap formula, reject an unaffordable alignment or skip a whole block of the grid.

A match is free, a mismatch costs $X>0$ and a nonempty gap costs $g(k)=a+bk$, or the cheaper of two such formulas for the **whole** run. Write $g(0)=0$, $u=g(1)$ and $e$ for the smallest extension cost. Two facts will be useful:

- [Combining gaps](affine-proofs.md#general-bound-for-affine-and-two-piece-gaps) in one direction cannot increase their total price.
- Extending a gap by $t$ bytes increases its price by at least $et$. Each formula rises by at least that much, even if a different formula wins at the new length.

## When one gap formula suffices

Take the two-piece penalty

$$
g(k)=\min(6+2k,\;24+k),\qquad k>0.
$$

Both formulas charge 42 for 18 bytes. At 19 bytes the second charges 43 instead of 44. Does a budget of 43 mean we need both formulas? For **equal-length global** inputs the answer is no. A 19-byte gap needs at least 19 gap bytes in the opposite direction to get back to the final diagonal. Those cost at least another 43.

More generally, let $\ell$ be the first length at which the long-gap formula **strictly** wins, and $d$ the absolute difference in input lengths. Any alignment that benefits from the second formula costs at least

$$
g(\ell)+g\bigl(\max(0,\ell-d)\bigr).
$$

**Proof.** Some run must have length at least $\ell$. Even if it points in the direction of the length difference, at most $d$ of its bytes can go uncompensated. Combine all opposing runs to lower-bound their price. Shorter gaps, including any tie at the crossover, already have the same cost under the first formula.

For equal lengths the first formula therefore suffices through **85**, but not necessarily at **86**. Compare 19 `A`s with 19 `C`s and charge 6 per mismatch. Two opposing gaps cost 86. With $j$ gap bytes in each direction, the price is at least $6(19-j)+2g(j)$. This is 114 at zero, at least 90 for $1\leq j\leq18$, and 86 at 19. Using only the first formula would give 88.

```sh
bitfront distance --two-piece 6,6,2,24,1 AAAAAAAAAAAAAAAAAAA CCCCCCCCCCCCCCCCCCC  # 86
bitfront distance --affine 6,6,2 AAAAAAAAAAAAAAAAAAA CCCCCCCCCCCCCCCCCCC        # 88
```

With free ends, overhangs can absorb some displacement. Bitfront's [reduction](../../src/affine/mod.rs) accounts for the permitted start and end diagonals. A trial below the requested budget must still retry with both formulas if it misses and the remaining budget could afford a long gap.

## Rejecting an affine cutoff with unit edits

Let $L$ be the ordinary Levenshtein distance and $D=g(d)$ the price forced by the length difference. Then the optimal global affine cost $W$ satisfies

$$
W\geq D+(L-d)\min(X,e).
$$

**Proof.** Consider any alignment with $s$ substitutions and $j$ gap bytes in the less-used direction. The other direction has $d+j$ gap bytes. Combining runs, their total price is at least $g(j)+g(d+j)\geq D+2ej$. The same alignment uses $s+d+2j\geq L$ unit edits. Charging at least $\min(X,e)$ for each edit beyond $d$ gives the bound.

For a cutoff $K\geq D$, it suffices to ask a [bounded unit-cost search](../../src/affine/compute/adaptive.rs) whether

$$
L\leq d+\left\lfloor\frac{K-D}{\min(X,e)}\right\rfloor.
$$

A **miss** rules out the affine cutoff. A hit alone proves nothing about affordability under the weighted model.

The search can skip a unit test known to succeed. Suppose the quick script has already paired $r$ equal bytes in order on inputs of lengths $n$ and $m$. Keeping those pairs and deleting or inserting every other byte costs at most $n+m-2r$ unit edits. The witness holds even if the script stopped early. It can save a probe but cannot decide the weighted result.

For `ACGTAC` and `ACGATGC`, $d=1$ and $L=2$. With `--affine 6,4,3`, the bound gives $7+(2-1)\times3=10$. A cutoff of 9 is impossible. At 10 the unit test passes, but the [actual minimum is 13](affine-proofs.md#unequal-lengths).

```sh
bitfront distance ACGTAC ACGATGC                     # 2
bitfront distance --affine 6,4,3 -k 10 ACGTAC ACGATGC  # no output, exit status 1
bitfront distance --affine 6,4,3 -k 13 ACGTAC ACGATGC  # 13
```

## How one corner can rule out an entire edge

A large grid is filled in rectangular tiles. Consider the bottom edge of a tile ending at cell $(i,j)$, with query bytes counted downwards and target bytes to the right. A path can leave this row at any earlier column $k$ on the edge. Looking only at the best cost at the corner can overcharge a competitor.

For example, align `AC` to `ACGG` with $g(k)=4+3k$ for positive $k$. Consider the corner after `A` and `AC`. Reaching it costs 7. The remaining strings `C` and `GG` differ in length by one, apparently requiring another 7. Yet a path that left the row one column earlier can match `C` and pay **10** for `GG`:

```text
                 corner after A versus AC
                         v
Target prefixes      - A C G G
Query prefix  -      0 7 . . .
              A      7 0 7 . .
              C      . . 0 7 10
```

The corner's 7 includes a gap opening of 4. The earlier path need not pay it. Subtracting that opening gives the safe bound $7-4+7=10$.

### The continuation credit

Let $H(i,j)$ be the best prefix cost in the computed region. Pick the gap formula with extension $e$ and opening $a$. Let $G(i,j)$ be the best prefix cost ending in a horizontal gap under **that formula**. The credit for continuing it instead of opening a fresh gap is

$$
c=\max(0,H(i,j)+a-G(i,j)).
$$

It lies between zero and $a$ since $G\geq H$. For any earlier column $k<j$ on this edge we can reach the corner from $(i,k)$ by paying $a+e(j-k)$. Thus

$$
H(i,j)-c\leq G(i,j)-a\leq H(i,k)+e(j-k).
$$

For $k=j$ the outer inequality follows directly from $c\geq0$.

Suppose the target has $b\geq0$ more bytes left than the query at the corner. A path taking its **last** point on this row at column $k$ must leave by a nonhorizontal step. Any subsequent horizontal gap opens afresh. It needs at least $b+j-k$ horizontal bytes, costing at least $g(b)+e(j-k)$. Adding the prefix cost and applying the inequality gives one lower bound for every such departure:

$$
H(i,j)-c+g(b).
$$

If this **exceeds** the search limit, Bitfront can exclude those departures together. Equality must survive. Transposing the argument covers the other direction. The [tile search](../../src/affine/grid/band.rs) can also use evidence from missing words to strengthen the bound. The tiny grid illustrates the arithmetic; Bitfront uses tiles on much larger inputs.

## Recovering scores that wrap around a byte

With the same gap penalty, a prefix consisting of 83 gap bytes costs 253. One more costs 256. Storing these values modulo 256 gives 253 and 0. Subtracting with wraparound gives **3**, the correct increase.

Why is the direction unambiguous? Adjacent horizontal or vertical prefix scores differ by at most $u=g(1)$ in either direction. Adding a byte costs at most a one-byte gap. Removing the last byte from an optimal prefix path either shortens a gap or leaves its partner to be consumed by a one-byte gap, possibly extending an existing one. On a tile boundary this argument uses the monotone walls: moving the trailing steps onto the adjacent column or row stays inside the computed region when both cells are present.

A diagonal step spans two such differences. In normalized score units the [byte grid](../../src/affine/grid.rs) requires the mismatch price and the sum of the two one-byte gap prices to fit in 127, counting a single formula twice. Thus $2u\leq126$. Every adjacent or diagonal difference fits in a signed byte, so its residue identifies it uniquely.

For a direct single-piece global trace, the AVX2 strips can store **two residues per byte** when $2u+X<16$. Adjacent differences fit in four signed bits because $u\leq7$. A diagonal difference can be as low as $-2u$ by the adjacent-step bound, but cannot exceed the price of taking the pair, at most $X$. The entire interval $[-2u,X]$ is narrower than 16. Comparing residues modulo 16 therefore decides whether a pair attains the optimum without having to decode a signed diagonal difference.

A long jump does **not** have this guarantee. A 100-byte gap costs 304, whose residue is only 48. [Traceback](../../src/affine/grid/trace.rs) sums consecutive signed differences in a wider integer until a whole gap explains the cost. [Across a tile boundary](traceback.md#the-same-split-at-a-grid-checkpoint) it retains the gap direction, formula and excess of the gap-ending cost over the best prefix cost. Otherwise it could reopen a gap or switch formulas halfway through. Score-only calls need no traceback history.

## Selected prior work

[Suzuki and Kasahara (2018)](https://doi.org/10.1186/s12859-018-2014-8) derive bounded difference recurrences for SIMD alignment. [Li (2018, Section 2.2)](https://doi.org/10.1093/bioinformatics/bty191) describes the two-piece formulation and its difference recurrence in minimap2. The corner test above uses a continuation credit from the lower-extension formula, even when the other formula is cheaper for a single byte.
