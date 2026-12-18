# Proving an affine alignment is optimal

An alignment of cost 7 establishes that the minimum cost is **at most 7**. If the sequence lengths alone imply that every alignment costs **at least 7**, the alignment is optimal. Bitfront can establish both bounds in some cases without running a wavefront or SIMD grid search.

The proofs below apply to [global alignment](../../README.md#choosing-an-alignment-mode), where both sequences must align in full. A free overhang could otherwise absorb a length difference without incurring a gap penalty.

## Scoring and notation

Let $m$ and $n$ be the sequence lengths and $d = |m - n|$ their absolute difference. A match costs zero and a substitution costs $X > 0$. A **gap run** is a maximal stretch of consecutive dashes in one sequence, each opposite a base in the other. For example, `---` counts as one run and three **gap columns**. Both sequences pay the same gap penalties, including at their ends. With [affine gap penalties](../alignment.md#affine-gap-penalties), a gap of length $k > 0$ costs

$$
g(k) = a + bk,
$$

where $a \ge 0$ is the opening cost and $b > 0$ is the cost per base, including the first. Define $g(0) = 0$ for the absence of a gap.

The examples use `--affine 6,4,3`, so $X = 6$, $a = 4$ and $b = 3$. A one-base gap costs $g(1) = 7$ and a two-base gap costs $g(2) = 10$. In the diagrams, `|` marks a match, `.` a substitution and `-` a gap.

## Direct proof: a lower bound from the sequence lengths

**Claim.** Every global alignment costs at least $g(d)$. If a matching prefix and a nonoverlapping matching suffix cover the shorter sequence, the minimum cost is exactly $g(d)$.

**Proof.** Suppose $d > 0$. Let $r$ count the gap runs and $k$ count all columns containing a gap. Each paired column consumes one base from each sequence, so only gap columns can account for the length difference. Thus $k \ge d$ and $r \ge 1$. The gap penalties alone give the bound

$$
\text{cost} \ge ra + bk \ge a + bd = g(d).
$$

If the matching ends cover the shorter sequence, the remaining $d$ bases of the longer sequence form one gap. This alignment attains the lower bound. For $d = 0$, the bound is zero and identical sequences attain it.

**Example.** The sequences from the [quick start](../../README.md#quick-start) have lengths six and seven:

```text
ACG-TAC
||| |||
ACGATAC
```

The prefix `ACG` and suffix `TAC` cover all six bases of the shorter sequence. The single gap opposite the extra `A` costs **7**, the minimum forced by the lengths.

## Bounded proof: a lower bound on competing alignments

When the direct proof is inconclusive, Bitfront can divide the alignments into two classes:

- Alignments with the fewest possible gap runs: zero for equal lengths, one otherwise. Let $U$ be the minimum cost within this class.
- Alignments with more runs. Let $T$ be a lower bound on the cost of every alignment in this class.

If $U \le T$, the first class contains a globally optimal alignment. Equality is sufficient because another alignment may tie without improving the score.

### Equal lengths

There is only one gapless alignment. If the sequences differ at $h$ positions, its cost is $U = hX$. Any gapped alignment must contain at least one gap in each sequence to preserve equal lengths. The gaps alone cost at least $T = 2g(1)$. The gapless alignment is therefore optimal whenever

$$
hX \le 2g(1).
$$

**Example.** Moving the first `C` in `ACGTAC` one position to the right produces `AGCTAC`. Compare the gapless alignment with one that pairs the two `G` bases:

```text
Two substitutions     Two gaps
ACGTAC                ACG-TAC
|..|||                | | |||
AGCTAC                A-GCTAC
```

The substitutions cost $2 \times 6 = 12$. The alignment on the right costs $7 + 7 = 14$. The bound rules out every other gap placement as well: even if every paired base matches, no gapped alignment can cost less than 14. The minimum is **12**.

**When the bound is inconclusive.** Moving the same `C` one position farther produces `AGTCAC`:

```text
Three substitutions   Two gaps
ACGTAC                ACGT-AC
|...||                | || ||
AGTCAC                A-GTCAC
```

The gapless alignment now costs $3 \times 6 = 18$. The inequality $18 > 14$ alone does not establish that a cheaper alignment exists. In this case the alignment on the right attains the lower bound of **14**, proving that it is optimal.

### Unequal lengths

A single gap must have length $d$. Its placement determines how many substitutions remain. If $s$ is the minimum number of substitutions over **all** single-gap placements, the best such alignment costs $U = g(d) + sX$.

**Example.** Change one base in the target from the direct proof example:

```text
ACG-TAC
||| |.|
ACGATGC
```

The proof has two parts:

1. **Minimize the single-gap cost.** The longest matching prefix `ACG` and suffix `C` cover only four of the six bases. No single gap can make all six match. The alignment shown requires just one substitution, so $s = 1$ and $U = 7 + 6 = 13$.
2. **Bound the cost of additional runs.** If all runs occurred in the same sequence, two or more runs would imply a length difference of at least two. Since $d = 1$, any alternative with multiple runs must have at least one gap column in the longer sequence and at least two in the shorter one. Even grouping those bases into one run per sequence costs at least $T = g(1) + g(2) = 17$.

Since $13 < 17$, the minimum cost is **13**. The length difference alone established a lower bound of only 7.

Bitfront can evaluate single-gap placements without rescanning both sequences for each placement. Before the gap, position $i$ in the shorter sequence aligns with position $i$ in the longer one. After the gap, it aligns with position $i + d$. These are the only two diagonals on which bases can pair.

For each substitution count, Bitfront keeps only the furthest position reached on each diagonal. It can delay opening the gap across exact matches: doing so keeps those matches and leaves fewer pairs to compare on the shifted diagonal. The first count that reaches the end after the gap gives $s$. This search uses constant extra space.

## General bound for affine and two-piece gaps

With [two-piece scoring](../alignment.md#charging-less-per-base-for-long-gaps), each whole gap costs

$$
g(k) = \min(a_1 + b_1 k,\; a_2 + b_2 k), \qquad k > 0.
$$

For example, with $g(k) = \min(4 + 3k, 8 + k)$, gaps of lengths 1, 2, 3 and 4 cost 7, 10, 11 and 12. The first base costs 7, the second adds 3 and the next two add just 1 each.

This illustrates **concavity**: the cost of adding one more base never increases. The bounds work for any nondecreasing gap cost with $g(0) = 0$ and nonincreasing increments $\Delta g(k) = g(k) - g(k - 1)$, starting at $k = 1$. Extending an existing run by $j$ bases then costs at most $g(j)$, so merging runs cannot increase their total cost.

### How many substitutions can the proof allow?

The candidate spends $g(d)$ on gaps, leaving $T - g(d)$ for substitutions. Subtracting that gap cost from both sides of $U \le T$ gives the following tests for ordinary affine scoring:

| Length difference | Lower bound $T$ for more runs | Affine test | Max. substitutions with `--affine 6,4,3` |
| --- | --- | --- | ---: |
| $d = 0$ | $2g(1)$ | $hX \le 2a + 2b$ | 2 |
| $d = 1$ | $g(1) + g(2)$ | $sX \le a + 2b$ | 1 |
| $d \ge 2$ | $g(1) + g(d - 1)$ | $sX \le a$ | 0 |

For $d \ge 2$, splitting the required gap into two runs in the same sequence adds one opening but no extra gap columns. Both sides pay $bd$, so the proof allows up to $\lfloor a/X \rfloor$ substitutions **regardless of the gap length or extension cost**.

For a concave gap cost and $d \ge 2$, the same subtraction gives

$$
s_{\max} = \left\lfloor \frac{g(1) + g(d - 1) - g(d)}{X} \right\rfloor
         = \left\lfloor \frac{g(1) - \Delta g(d)}{X} \right\rfloor.
$$

This budget can grow as the gap gets longer, but it cannot shrink. In the two-piece example above, with $X = 6$, the second gap base costs 3, leaving $7 - 3 = 4$ for substitutions. The third costs only 1, leaving $7 - 1 = 6$, enough for one substitution.

**Example.** Lengthen the gap in the earlier example from one base to three:

```text
ACG---TAC
|||   |.|
ACGAAATGC
```

The longest matching prefix and suffix are still `ACG` and `C`, so a single gap still requires at least one substitution. Here $U = g(3) + 6 = 17$ and $T = g(1) + g(2) = 17$. The proof succeeds on equality.

Bitfront computes the substitution budget before searching. The adaptive proof also respects the caller's cost cutoff and checks at most three substitutions. That work limit does not restrict the final alignment. If the proof is inconclusive, the exact search continues.

### Why the bound holds for two or more runs

More generally, for $1 \le r \le d$, every alignment with **at least** $r$ gap runs costs at least

$$
L_r(d) = (r - 1)g(1) + g(d - r + 1).
$$

**Proof.** Consider only the run lengths, ignoring their directions. Merge runs until $r$ remain, then shorten them to a total of $d$ gap columns, keeping each run nonempty. Neither step increases the cost. By concavity, moving a base from any other run of length at least two to a longest run saves at least as much as it costs. Repeat until $r - 1$ runs have length one. The remaining run has length $d - r + 1$.

Taking $r = 2$ gives the last row of the table. For ordinary affine scoring, $L_r(d) = ra + bd$. For example, when $d \ge 3$, if the minimum cost among alignments with at most two runs is at most $3a + bd$, no alignment with three or more runs can improve it.

## Check the scores

Run these with the [Bitfront CLI](../cli.md). Replace `distance` with `align` to see an optimal path.

```sh
bitfront distance --affine 6,4,3 ACGTAC ACGATAC           # 7
bitfront distance --affine 6,4,3 ACGTAC AGCTAC            # 12
bitfront distance --affine 6,4,3 ACGTAC ACGATGC           # 13
bitfront distance --affine 6,4,3 ACGTAC AGTCAC            # 14
bitfront distance --two-piece 6,4,3,8,1 ACGTAC ACGAAATGC  # 17
```

When neither proof settles the score, [unique words can sometimes certify a split into two gaps](affine-anchors.md). Otherwise Bitfront can still [rule out a gap formula, reject a cutoff or skip blocks of the alignment grid](advanced-affine.md).

## Selected prior work

These references cover individual ideas used in the proofs. The list may be incomplete and does not establish priority for either proof.

- **Length difference.** [Van Dijk et al. (2025, Section 2.2)](https://pmc.ncbi.nlm.nih.gov/articles/PMC11755094/#mthst1) adapt the pairwise gap-cost heuristic to sequence-to-graph alignment. They bound the number of remaining gap columns by comparing the remaining query length with the shortest and longest paths to the end of the graph.
- **Matching ends.** For unit-cost Levenshtein distance, [RapidFuzz](https://github.com/rapidfuzz/rapidfuzz-cpp/blob/v3.0.5/rapidfuzz/distance/Levenshtein_impl.hpp#L878-L883) removes the common prefix and suffix. If one sequence is then empty, the remaining length gives the distance. The direct proof above uses the same observation but charges for the remaining bases as one affine gap.
- **Equal lengths.** When choosing the alignment band, [BWA-MEM](https://github.com/lh3/bwa/blob/v0.7.18/bwamem.c#L818-L826) uses the fact that a gapped alignment of equal-length sequences requires at least two gaps. In short-read mode, [minimap2](https://github.com/lh3/minimap2/blob/v2.30/align.c#L823-L834) compares the ungapped score with a threshold based on the cost of two one-base gaps before attempting gapped alignment.
- **A single gap with mismatches.** [Flouri et al. (2011)](https://doi.org/10.1145/2147805.2147879) studied approximate string matching with a single gap. [Alachiotis et al. (2013)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3821552/) describe its use in `libgapmis` for short-read extension. In the bounded proof for unequal lengths, the single-gap restriction applies only to the search for $U$. If $U \le T$, the candidate is optimal even when additional gaps are allowed.
- **Two-piece gap costs.** [Gotoh (1990)](https://doi.org/10.1007/BF02458577) studied optimal alignment with long gaps. [Li (2018, Section 2.2.1)](https://pmc.ncbi.nlm.nih.gov/articles/PMC6137996/#E7) gives the two-piece affine formula used in the general bound above.
