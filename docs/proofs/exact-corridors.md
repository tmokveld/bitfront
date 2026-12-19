# When a narrow alignment search misses the best path

In `ACGT` and `TACG`, the `T` occurs exactly once in each string. Forcing those two bytes to match gives the most expensive of these three global alignments:

```text
Match the T     Stay on the diagonal     Leave and return
ACGT---         ACGT                     -ACGT
   |            ....                      |||
---TACG         TACG                     TACG-
6 edits         4 edits                  2 edits
```

The last alignment is optimal. One edit cannot suffice: a single gap would change the length, and a single substitution would leave three mismatches.

For long strings, Bitfront can use exact matches to guide a narrow first search, called the **pilot**. The pilot gives the cost of a real path. To find out whether another path costs less, Bitfront checks where paths could first leave the region it searched.

## From the pilot to a certified region

Each cell below represents two prefixes. Rows count query bytes consumed, columns count target bytes consumed. A right or down step costs one. A diagonal step costs zero for a match and one otherwise. Numbers are the cheapest costs **within the displayed region**; dots are unvisited cells.

```text
Diagonal pilot       Possible first exits     Widened by one
    - T A C G             - T A C G               - T A C G
  - 0 . . . .           - 0 ? . . .             - 0 1 . . .
  A . 1 . . .           A ? 1 ? . .             A 1 1 1 . .
  C . . 2 . .           C . ? 2 ? .             C . 2 2 1 .
  G . . . 3 .           G . . ? 3 ?             G . . 3 2 1
  T . . . . 4           T . . . ? 4             T . . . 3 2
```

The first pilot pairs every byte with its opposite. The question marks show where an omitted step could land. Widening the search admits the initial right step, three free matches and a final down step. The cost at the bottom right falls from 4 to 2.

Why stop there? An omitted path would now have to reach a diagonal at least two steps from the center and then get back. That takes at least four gap bytes. The widened region already contains a path costing two.

This example uses individual cells to show the argument. Bitfront hands the remaining global Levenshtein search to [rust-edlib](https://github.com/tmokveld/rust-edlib). Its corridor works on blocks, and its boundaries can move as the two strings drift apart and back together.

## Why checking the first exit suffices

Let $P$ be the cost of a path inside the region. Consider an omitted step starting at cell $v$. Let $F(v)$ be the least cost of reaching $v$ while staying inside. Let $H(v)$ be a lower bound on the remaining cost from $v$ to the end, allowing travel anywhere, including back into the region.

**Claim.** If every possible first omitted step starts at a cell satisfying

$$
F(v)+H(v)\geq P,
$$

then the best path inside is globally optimal.

**Proof.** Take any path that uses an omitted step. Before its *first* such step, the path stayed inside, so it paid at least $F(v)$. The rest, starting at $v$ and including that step, costs at least $H(v)$. The path therefore costs at least $P$. A path inside already attains $P$ or better.

The restriction to the first exit matters. By the second exit, a path may have returned with a cheaper prefix than any path confined to the region. And a diagonal step can cross a corner even when neither a horizontal nor a vertical step enters the same cell.

rust-edlib starts the checking pass at the origin. It keeps uncertain rows or widens a boundary until it can exclude the omitted steps. Widening can lower every later score, as it did in the diagram, so traceback uses the checked boundaries rather than the pilot's saved scores.

## How much must the rest of a path cost?

The remaining length difference is always a lower bound. It says little when equally long strings contain a displaced match. Bitfront can also [bound where each remaining query piece can align cheaply](certified-partitions.md#where-to-look-for-a-cheaper-placement).

For each whole piece, suppose we know a minimum charge and a range of diagonals containing both endpoints of every placement costing less than some price. A competitor can either pay that price or use a cheaper placement inside the range. It need not follow the pilot.

Consider the **first** remaining piece placed below its price. Suppose the preceding pieces must cost at least 3 in total, and reaching the cheap placement requires moving at least 5 diagonals. The prefix must cost at least $\max(3,5)=5$. Adding 3 and 5 would count some gap bytes twice. If the piece itself costs at least 1 and finishing from any of its possible ends costs at least 2, this case costs at least $5+1+2=8$.

The solver takes the minimum over all such choices, including paying every price. It can compute the bounds backwards, allowing the best start and end in each range even if they cannot occur together. That relaxation can only lower the estimate. The suffix calculation skips partially consumed pieces and uses placement evidence only for paths within the cost budget covered by the scan.

## Which ties must survive?

A second pass containing the pilot can ignore an outside tie at $P$: it already has an equally good path. Two other limits work differently:

- A separate guide may have established a cost $U$ before the corridor moved. Its path might now be outside. If the pilot costs 257 and the guide costs 256, discarding every path costing **at least** 256 could lose the only recoverable optimum.
- A caller asking for distance at most $K$ must get a hit at exactly $K$. A path costing $K+1$ cannot qualify.

For integer costs, Bitfront can discard a first exit when its bound reaches $\min(P,U+1,K+1)$, omitting limits that do not apply. If the checking pass runs out of work or storage before it proves the result, the [exact fallback](algorithm-selection.md#what-a-restart-can-prove) still has the original problem.

## Check the score

```sh
bitfront distance ACGT TACG       # 2
bitfront distance -k 2 ACGT TACG  # 2
bitfront distance -k 1 ACGT TACG  # no output, exit status 1
```

The rust-edlib corridor tests also force a misleading pilot and check a path that leaves and returns against an independent dynamic program. [Bitfront's handoff tests](../../src/tests.rs) check the original cutoff and replay the returned runs in both directions.

## Selected prior work

[A*PA](https://doi.org/10.1093/bioinformatics/btae032) chains seed matches to bound remaining edit costs. [A*PA2](https://doi.org/10.4230/LIPIcs.WABI.2024.17) combines such bounds with bit-parallel dynamic programming and band doubling. [QuickEd](https://doi.org/10.1093/bioinformatics/btaf112) uses preliminary alignments to bound an exact search. The corridor used here checks first exits using costs from the restricted search and bounds on the remaining placements.
