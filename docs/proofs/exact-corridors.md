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

## When opening a gap has its own price

Affine and two-piece alignment use the same argument for long global pairs, inside Bitfront itself. A path is then in one of five states at each cell: between runs, or inside an insertion or deletion of either piece. The claim holds if every first exit is tested **in every state**. One test per cell is enough. The price of the best path to a cell is no larger than that of a gap still open there, so Bitfront tests that price against a bound $H$ that is valid for all five.

Such a bound cannot charge an opening, because the open gap has already paid it. Take a mismatch of 2 and gaps of $3+n$, and suppose four query bytes remain and no target. Inside a gap that costs 4 more, not 7. Let $e$ be the smallest extension price. These bounds hold in every state:

- **Length:** finishing with $d$ more bytes on one side costs at least $e\,d$. A path that leaves a row downwards has closed any gap along that row. If the target then has $d$ bytes to spare, it needs a new gap for them and pays $g(d)$ in full. The same holds for a column that it leaves to the right with query bytes to spare.
- **Pieces:** cut the query into pieces of 512 bytes and give each a floor, the least it can cost against any target bytes, also when entered inside an open gap. Floors of pieces that lie wholly ahead add up. A piece that the path is already inside counts for nothing.
- **Missing words:** a word of eight query bytes that occurs nowhere within reach in the target must be broken. If the target has bytes to spare, each further broken word costs at least $\min(X, g(1)-e, 4e)$ on top of the length, with $X$ the mismatch. The first one can lie in a gap that is already open, so it is not charged. The same holds for target words while the query has bytes to spare.

Missing words add to the length. A floor and the length must not be added to each other. One long gap can skip several pieces and make up the length difference with the same bytes. Bitfront takes the larger one.

A floor comes from three facts. Near the guide, the alignment kernel itself prices the piece against a window of target bytes. A placement that touches the guide's columns and sticks out of the window takes many more target bytes than the piece has, and each extra one costs at least $e$. Wholly to one side of the guide only inserted and deleted bytes count, with a mismatch as two. This needs a mismatch price of at least $2e$. Where mismatches are cheaper, Bitfront keeps its ordinary search.

If the corridor would still be wide, the bound can also depend on the column. A table then holds the cheapest way through all remaining pieces from each group of columns. To pass a piece costs its own price or $e$ times the net shift, **whichever is larger**, for the same reason as above.

The walls drop a cell only if its bound **exceeds** the price of a known path. All tied paths stay inside, and traceback finds the same one as in the full grid with the same tiles. For a path, Bitfront keeps some rows of the corridor and fills the blocks between them again while it walks back. A shorter pair uses the length and the missing words, and keeps all its tiles unless they are too many. If the path crosses a kept row inside a gap, the block is limited by the price of that open gap. The cheaper price of a completed path to the same cell would cut it off.

## Check the score

```sh
bitfront distance ACGT TACG       # 2
bitfront distance -k 2 ACGT TACG  # 2
bitfront distance -k 1 ACGT TACG  # no output, exit status 1
```

The [affine corridor tests](../../src/affine/grid/moving/tests.rs) compare every bound with the price that is really left, in all five states, and the resulting path with the full grid. The rust-edlib corridor tests also force a misleading pilot and check a path that leaves and returns against an independent dynamic program. [Bitfront's handoff tests](../../src/tests.rs) check the original cutoff and replay the returned runs in both directions.

## Selected prior work

[A*PA](https://doi.org/10.1093/bioinformatics/btae032) chains seed matches to bound remaining edit costs. [A*PA2](https://doi.org/10.4230/LIPIcs.WABI.2024.17) combines such bounds with bit-parallel dynamic programming and band doubling. [QuickEd](https://doi.org/10.1093/bioinformatics/btaf112) uses preliminary alignments to bound an exact search. The corridor used here checks first exits using costs from the restricted search and bounds on the remaining placements.

A global affine alignment has two further ways to skip cells, [cuts and strips](contacts.md). They compare a path with a known one between two steps that both share.
