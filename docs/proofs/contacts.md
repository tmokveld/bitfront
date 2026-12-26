# Replacing a path between two contacts

Suppose we have some alignment of two long strings, not necessarily the best one. What does it tell us about the best ones?

Take a mismatch price of 4 and gaps of length $l$ at $g(l)=\min(6+2l,\;24+l)$. Align `A` to `CAC`:

```text
A known path     An optimal path
-A-              --A
CAC              CAC
8 + 8 = 16       10 + 4 = 14
```

The optimal path could also start with the mismatch and end with the gap. Then it visits a point of the known path, where `A` and `CA` have been used. Up to there the known path has paid 8, but this one 4 + 8 = 12. So at a shared point an optimal path can be **behind**. It catches up because its gap is already open, and the last `C` costs it only 2.

This cannot happen where both paths pair the same two bytes. No gap is open there.

## Contacts

Choose a feasible global alignment $K$ as a guide. Mark any subset of its paired steps, including substitutions if desired. A **contact** with a path $S$ is a marked step pairing the same two bytes in $S$, or a corner. For an interval between contacts, use the **end** of the earlier paired step as $a$ and the **start** of the later one as $b$. A corner is its own endpoint. Write $S(a,b)$ and $K(a,b)$ for the corresponding costs.

**Claim.** If $S$ is optimal, then $S(a,b)\leq K(a,b)$.

**Proof.** Keep both shared steps and replace the part of $S$ from $a$ to $b$ by that part of $K$. Neither boundary cuts a gap. A cheaper replacement would contradict optimality. It suffices to know an upper price for a feasible replacement, even if it pays for some openings twice.

Take consecutive contacts. An intermediate vertex $v$ may lie **inside a gap**. Let $L(a,b\mid v)$ bound from below the cost of a whole path from $a$ to $b$ through $v$ with no marked pair in between. Then

$$
L(a,b\mid v)\;\leq\;S(a,b)\;\leq\;K(a,b).
$$

For example, to split a bound at $v$, let $\sigma$ describe the incoming step, either a pair or a gap with its direction and chosen affine piece. Include a closed state for the start. For each state, bound the prefix ending in that state and the suffix **starting in the same state**. Take the minimum over states of the two bounds added together. Continuing the incoming gap pays only its extension price. Two independent closed subproblems at $v$ can overcharge. In the example a gap of two costs 10, while two one-byte gaps cost 16.

The contacts of $S$ are unknown, so the test must cover every possible bracketing pair.

- **Excluding a vertex.** If the lower bound strictly exceeds the replacement price for every such pair, no optimum visits $v$ in an excursion. Shared steps and corners themselves must also be retained. Equality cannot exclude a tied path.
- **Forcing a cut.** Instead bound the cost of avoiding a proposed cut. If every such interval costs at least a feasible replacement through the cut, an optimum that avoids it can switch without paying more. This gives existence of an optimum through the cut. The word test below uses its own contacts and also handles several cuts at once.

Bitfront's ways to skip cells of a global affine alignment differ in the contacts they consider and in how they get $L$.

| Method | Contacts | Lower bound $L$ | Use |
| --- | --- | --- | --- |
| Band for a known price | The corners | Gaps to leave the diagonal and return | Excludes |
| [Strip](../../src/affine/grid/strip/scan.rs) | Marked pairs of the guide | Gap bytes, less what new matches can save | Excludes |
| [Cuts](../../src/affine/grid/cuts.rs) | Words that occur once | Damaged words and the drift | Forces |

The [corridor](exact-corridors.md#when-opening-a-gap-has-its-own-price) is **not** in this table. It prices a point only by the paths that stay inside it, while a path could have been outside before. It needs the separate argument about the [first exit](exact-corridors.md#why-checking-the-first-exit-suffices).

## The corners alone

Let $d$ be the final diagonal and $k$ a diagonal the path visits. Put $r$ equal to the distance from $k$ to the closed interval with endpoints $0$ and $d$. Across the **whole path**, the two total lengths of gaps in opposite directions differ by $|d|$, and the smaller is at least $r$. Combining runs of one direction only lowers or preserves their cost. With $g(0)=0$ the path therefore costs at least

$$
g(r)+g(r+|d|).
$$

The [band](../../src/affine/grid/band.rs) keeps all diagonals where this is at most the guide price. Inside the interval it charges only $g(|d|)$. A single gap can go straight through $k$.

The [search for nearly clean pairs](../../src/affine/compute/near.rs) jumps over whole gaps. At a **boundary between complete steps**, each side pays for its own drift, so $g(|k|)+g(|d-k|)$ is valid there. The search subtracts the compulsory $g(|d|)$ and indexes these states by excess. Its separate test for other occurrences of a word includes the entire interval between the endpoint diagonals.

## A strip around the known path

Between two consecutive contacts $S$ uses no marked pair of $K$. Every other match, including an unmarked pair on $K$, has to be covered by the balance or counted as an event.

Set aside enough of each price to pay for the credit of matches, and let $h$ be what is left per gap byte. An excursion from $a$ that reaches $v$ and returns to $b$ then costs at least $h$ times its distance, less the credit of the matches it can meet, less a fixed allowance. Because this must stay within $K(a,b)$, the distance is limited.

This charges the excursion once, without restarting a gap or resetting the allowance at $v$. To test all pairs $a$, $b$ at once, split the inequality into one part that depends on $a$ and one that depends on $b$. The largest value of each part over all contacts before and after a row gives the two walls. Both only move forward, so two scans suffice. Rounding a contact to its block of rows or columns, or counting a match that cannot be used, makes the strip wider and never narrower.

### Pricing displacement and matches separately

Let $X$ be the actual mismatch price, $e$ the cheapest extension and $u=g(1)$. Choose $0<b\le e$ and $0<x\le X$. Reserve $b$ per gap byte for displacement and use $x$ as the match reward. At scale $k$ the potential and its reflection are

$$
P(i,j)=kbj+(x-kb)i,\qquad Q(i,j)=P(j,i),\qquad Q-P=h(i-j),\qquad h=2kb-x>0.
$$

Track the change in $P$ plus $h$ per vertical byte, less $k$ times the **actual** price. On a match this gains $x$. A mismatch spends $kX-x\ge(k-1)x$. A gap of length $l$ in either direction spends $k(g(l)-bl)\ge k(u-b)$. Clamp this balance to $[0,C]$ after each whole step. Let $O$ bound the sum of the positive overflows. Clipping at zero can only increase the account, so on an excursion from $a$ to $c$ with $V$ vertical bytes,

$$
P(c)-P(a)+hV-k\,\mathrm{cost}(a,c)\le C+O.
$$

Every intermediate vertex $(i,j)$ satisfies $V\ge i-j-(a_i-a_j)$, even inside a gap. On an optimum the cost is at most the difference of the two guide prices. Therefore

$$
h(i-j)\le Q(a)-kK(a)+kK(c)-P(c)+C+O.
$$

Exchange the axes for the other wall. The guide is still priced in the original units. No step inside the excursion uses a new opening at the intermediate vertex.

Here are the choices in the diagonal test. Each cap fits within a single gap charge, so a gap resets the balance. Expressed in units of $x$ the gain is one and the loss on a mismatch is at least $k-1$. These are the same two allowances used to select the necessary terminal matches. A larger loss can only decrease the set of possible overflows.

| Condition | $b$ | $x$ | $C/x$ |
| --- | --- | --- | --- |
| $e=1$, $X=2$, $u=4$ | 1 | 2 | $\lfloor3k/2\rfloor$ |
| $e=1$, $X=4$, $u=8$ | 1 | 4 | $\lfloor7k/4\rfloor$ |
| $e\ge2$, $4\le X\le u=7$ | 2 | 3 | $\lfloor3k/2\rfloor$ |
| $e\ge2$, $4\le X\le u=8$ | 2 | 4 | $\lfloor3k/2\rfloor$ |

The separate higher-cap refinement allowing credit to survive a gap still requires $b=1$, $X=x=4$, $u=8$ and $g(4)\ge14$. The extension to other prices is a mathematical argument only.

### Immediately after a marked stretch

For a score or a location the guide can store only the ends of literal stretches and prices of the intervening intervals. The following test rules out some events without learning how the intervals were aligned.

Use the strip's scale $k\ge3$ and the balance above. Count positive overflow as an event. Put $r=4$ for the shorter allowance $\lfloor3k/2\rfloor$ and $r=5$ for the other allowance. Both the cap and the gap charge are at least $rx$ at all the rates used here, including the higher cap for short gaps.

At the end of a marked stretch an excursion cannot arrive by its last paired step. It can start there with zero credit or arrive by a whole gap. Thus it is at least $r$ match rewards below the cap. The same holds at the initial corner. Follow the diagonal from there, keeping a lower bound $d$ on the deficit in match rewards. Initially $d=r$. While $d>0$ the next pair cannot overflow. Replace $d$ by $d-1$ on equality and by $\min(r,d+2)$ on inequality. This allows a gap arrival or a new start at each vertex, since either leaves at least $r$ rewards unpaid. Stop at zero or at the next marked row. These omitted events create no new contact and force no step on the optimal path. The argument concerns the vertices at the ends of whole steps, never a gap split at a wall.

## Cuts at words that occur once

Choose disjoint words in the shorter string, each at least two bytes long. Select a chain of words that occur exactly once in the longer string, with their centers in increasing order. Take a vertex strictly inside each word as its center. For this test an interior contact is a **complete intact word of the chain on the original path** $S$. It passes through its center between two matches. Price a feasible route $K$ through all centers, solving or overpricing each interval independently. This route need only visit the centers. Even neighboring occurrences that overlap in the longer string can be used.

Between consecutive intact words or corners $a,b$ of $S$, every intervening chain word and every counted word that occurs nowhere is damaged. [Each damaged word costs at least](affine-anchors.md#how-many-words-can-a-cheaper-path-disrupt) $z=\min(X,\;g(1)-e,\;4e)$ on top of $e$ per byte of drift. With $d_a$ the bytes that the longer string is ahead at $a$,

$$
L(a,b)=e\,(d_b-d_a)+z\cdot(\text{words damaged between } a \text{ and } b).
$$

Collect everything that depends on one contact in

$$
P_c=K(0,c)-e\,d_c-z\cdot(\text{words up to } c),
$$

counting chain words through $c$ and words known to occur nowhere. The near corner counts as zero words and the far corner adds one. Between consecutive contacts the count increases by the number of charged damaged words plus one. Then $L(a,b)\geq K(a,b)$ says that $P_a\geq P_b+z$. A word is a safe cut if the smallest $P$ before it is at least the largest $P$ after it plus $z$.

**Several cuts at once.** Partition an original optimal path at all its intact chain words, using the centers and the two corners. No gap crosses these boundaries. In every interval that skips a selected center, take the corresponding independently priced route through all intervening centers. The inequality above pays for each replacement from the old cost of that interval. Other intervals stay unchanged. This uses only the contacts on the original path, so a replacement need not preserve a whole word around its endpoints.

The pieces now end at every selected center, and their separate closed prices sum to at most the optimum. Conversely any concatenation is feasible, and merging neighboring gaps can only lower the price. Hence the sum of independent optima is exactly the global optimum. The same reasoning applies to a fresh set of words inside a piece.

## What is proved

- The existing machine check for the paired-step strip establishes coverage of every vertex of every optimum, including gap interiors, under the mathematical model’s price, guide and event hypotheses. It does not check the Rust implementation.
- The argument for cuts is the one above. It has **not** been checked by machine.
- That band, strip and cuts follow from one claim is an observation on paper. The machine-checked proof of the strip was not derived from this page.
- The tests compare each method with a full table under many prices. Wrong versions of the rules, such as a larger credit for a damaged word, have to fail them.

## Check the scores

```sh
bitfront distance --two-piece 4,6,2,24,1 A CAC  # 14
bitfront distance --two-piece 4,6,2,24,1 A AC   # 8
bitfront distance --two-piece 4,6,2,24,1 A C    # 4
```

The second line is one gap of the known path. Two of them cost 16. The third is the mismatch of the optimal path, which leaves 10 for its gap of two.

## Selected prior work

The idea of cuts at unique words comes from earlier published work. Bitfront's [cuts](../../src/affine/grid/cuts.rs) and [strip](../../src/affine/grid/strip.rs) were written independently and contain no code from it.
