# When an exact match proves an affine alignment optimal

A shorter string occurs **exactly once** inside a longer one. Should we match that entire copy and put the extra bytes into two gaps? With the same lengths, gap costs and flanks, the answer can be yes or no.

```text
                    Unique words                    Repeated words
Shorter       --ABCDEFGH IJKLMNOP QRSTUVWX--   --ATATATAT ATATATAT ATATATAT--
Longer        XTABCDEFGH IJKLMNOP QRSTUVWXAY   XTATATATAT ATATATAT ATATATATAY
```

Spaces separate eight-byte words. Both are **global** alignments. A match is free, a substitution costs 5 and a nonempty gap of length $l$ costs

$$
g(l)=\min(2+3l,\;6+l).
$$

Both displayed paths cost $g(2)+g(2)=8+8=16$. The lengths force only $g(4)=10$. Even the [lower bound for two or more runs](affine-proofs.md#why-the-bound-holds-for-two-or-more-runs) gives only $g(1)+g(3)=14$.

## Why the repeat costs less

On the right, the whole shorter string occurs only at offset 2. But align it to the **first** 24 bytes instead. Only the first pair differs. The last four target bytes now form one gap:

```text
ATATATAT ATATATAT ATATATAT ----
XTATATAT ATATATAT ATATATAT ATAY
```

That costs $5+g(4)=15$. No path with a substitution can beat this price. Without substitutions, both ends must be gaps because both terminal pairs differ. With two gaps in the same direction, the unique copy forces the original split. Opposing gaps cost at least $g(1)+g(5)=16$, and three or more runs cost at least $2g(1)+g(2)=18$. So the minimum is **15**.

On the left, each of the three words occurs only at its displayed position. A path avoiding that displacement must disrupt **all three**. To see why this costs at least 16, we need to account for a single gap that can disrupt several words at once.

## How many words can a cheaper path disrupt?

Write $S$ for the shorter string and $T$ for the longer, with $d=|T|-|S|$. The argument applies to one or two [affine gap formulas](affine-proofs.md#general-bound-for-affine-and-two-piece-gaps), with substitution price $X$, smallest extension price $e$ and one-byte gap price $u=g(1)$. Choose disjoint words of at least two bytes in $S$. A word survives if its bytes match consecutive bytes of $T$ without interruption. A gap **between** words need not disrupt either one.

**Claim.** If an alignment disrupts $r$ chosen words, its cost is at least

$$
ed+rz,\qquad z=\min(X,\;u-e,\;4e).
$$

**Proof.** Subtract $ed$ from the cost. Each target-only byte contributes $+1$ to the length difference and each short-side-only byte contributes $-1$. We can therefore subtract $e$ from the price of each target-only byte and add $e$ for each short-side-only byte. Since every gap formula rises by at least $e$ per byte, $g(l)\geq u+e(l-1)$ for $l\geq1$.

- A substitution can disrupt one word and still costs $X$.
- A run consuming only $T$ interrupts the shorter string at a single position. It can break at most one word and costs $g(l)-el\geq u-e$ after the subtraction.
- A run consuming only $S$ costs $g(l)+el\geq u-e+2el$. The first term pays for one word. To touch $h\geq2$ words the run must consume at least one byte from each outer word and at least two from each intervening word. Thus $l\geq2(h-1)$, and $2el\geq4e(h-1)$ pays for the others.

Every disrupted word has at least one of these causes. Charging it only once gives the bound. This accounting starts at a global endpoint with **no gap already open**.

## Forcing a displacement

Suppose we have verified $T[p..p+|S|]=S$ for $0<p<d$. The displayed kind of alignment costs $U=g(p)+g(d-p)$. For $z>0$, select

$$
c=\left\lceil\frac{U-ed}{z}\right\rceil
$$

disjoint words. Require that each word starting at offset $i$ in $S$ occurs in $T$ **only** at $i+p$.

A path costing strictly less than $U$ cannot disrupt all $c$ words, since $ed+cz\geq U$. Any survivor puts the path at displacement $p$: it has consumed $p$ more bytes of $T$ than of $S$. The part before the word must therefore cost at least $g(p)$, and the part after it at least $g(d-p)$. The matched word separates those gaps, so neither side can share an opening with the other. Their sum is already $U$, a contradiction.

For the left example, $d=4$, $e=1$, $u=5$ and $z=4$. We need $(16-4)/4=3$ words. Their only target starts are 2, 10 and 18. **Any one** of them forces the two-byte displacement. The minimum is **16**. The proof rules out cheaper paths; it does not require every tied optimum to preserve a particular word.

## Check the scores

```sh
bitfront distance --two-piece 5,2,3,6,1 ABCDEFGHIJKLMNOPQRSTUVWX XTABCDEFGHIJKLMNOPQRSTUVWXAY  # 16
bitfront distance --two-piece 5,2,3,6,1 ATATATATATATATATATATATAT XTATATATATATATATATATATATATAY  # 15
```

The [global shortcut](../../src/affine/compute/proof.rs) checks the full embedding before trying this certificate on the trimmed inputs. It can first settle some cases by [excluding cheaper one-gap paths](affine-proofs.md#bounded-proof-a-lower-bound-on-competing-alignments). Here 16 exceeds the two-run bound of 14, so that argument alone cannot certify either embedding.

Why is trimming safe here? If the first bytes agree, an optimal path can start with that match. If it instead begins with a gap followed by a pair, move the pair to the front: it becomes a free match and the gap keeps its length. If it begins with opposing gaps, remove one byte from each and match them. Neither change increases cost. Repeat at both ends, reversing the argument for the suffix. This leaves a global problem with no incoming gap.

Bitfront skips the word test if the [disruption charge](../../src/affine/grid.rs) is zero, if it needs more than 32 words or if fewer than eight bytes per word are available. It checks up to 24 bytes per word and looks for other occurrences on both sides, including overlaps. Failing a uniqueness check leaves the exact search open. A successful certificate gives a path that can be [split inside the matching copy](traceback.md) without cutting a gap.

## Selected prior work

[Li (2018)](https://doi.org/10.1093/bioinformatics/bty191) describes chaining anchors and scoring two-piece gaps. [A*PA2](https://doi.org/10.4230/LIPIcs.WABI.2024.17) uses seed evidence to lower-bound edit distance. Here the remaining cost after accounting for the length difference determines how many unique words suffice to certify one proposed embedding.
