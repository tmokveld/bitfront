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

## When only one gap can fit

For fixed endpoints let $d$ be the absolute length difference.
A path containing both gap directions pays at least $g(1)+g(d+1)$.
Indeed, combining all the runs in each direction can only reduce the
cost, and even one byte in the shorter direction requires $d+1$
bytes in the other.

If all gaps have one direction and $d \ge 2$, combine them into
two positive runs of lengths $r$ and $d-r$. On positive lengths
$g$ is the minimum of affine functions, hence concave. Its discrete
increments cannot increase. Moving a byte from the shorter run
to the longer one cannot raise the sum, so

$$
g(r)+g(d-r) \ge g(1)+g(d-1).
$$

For $d=0$ or $1$, two positive runs in the same direction are impossible.
Consequently the price of any path with at least two gaps is at least

$$
L =
\begin{cases}
g(1)+g(d+1) & d < 2,\\
g(1)+g(d-1) & d \ge 2.
\end{cases}
$$

For example, with $g(l)=100+l$ for $l>0$, $d=3$ and a mismatch
price of 10, one gap costs 103 and two cost at least 203. Below 203
we need only test one gap with up to nine substitutions. At 203 a
split gap can tie and must remain eligible.

[`sparse_placement`](../../src/affine/compute/proof.rs) uses this
strict boundary when a large opening or extension would otherwise
require sparse history. For $d=0$ only the diagonal remains. Otherwise
a single gap has a fixed length and a movable position. At each allowed
substitution count, keep the furthest reach before opening the gap and
the furthest after opening it. A path on the shifted diagonal either
spends another substitution there or enters it from the unshifted
diagonal. Taking the later position and extending through literal
matches covers both possibilities. A substitution predecessor wins a
tie, as in ordinary recovery. The winning split records the prices
on its two sides and charges the gap once.

For cutoff $K$ examine prices through $\min(K,L-1)$. If the rival
price overflows the score type, every representable cutoff is strictly
smaller. A hit settles the optimum. A failed scan rules out the request
only when the entire cutoff was covered. Otherwise the complete search
remains necessary, including at equality. Free ends can absorb drift
and do not use this fixed-end argument.

### Testing the only affordable opening first

For a single gap formula and $d>0$, write $R=a+ed$ for the
mandatory price. A script with $r$ gap runs and $z$ gap bytes in the
direction opposing the displacement uses $d+2z$ gap bytes in all.
Before charging any substitutions, it costs

$$
ra+e(d+2z)=R+(r-1)a+2ez.
$$

Hence if $R\le K$ and $K-R<a$, every affordable path has exactly
one gap of length $d$ and at most $\lfloor(K-R)/X\rfloor$
substitutions. Subtracting $R$ after the affordability check avoids
forming $R+a$ in the score type. The strict inequality matters.
With $g(l)=64+l$ and $d=192$, two separated runs can attain 320.
A cutoff of 319 excludes them, while 320 must allow them. A zero
opening never passes this test.

When the SIMD grid is unavailable, the
[fixed-end scheduler](../../src/affine/compute/adaptive.rs) already
passes small displacements below 128 bytes to the next solver for
this positive-opening formula. At larger displacements the inequality
lets it skip a scan for multiple separated runs. This applies to scores
and locations as well as traceback. The
[two-diagonal search](../../src/affine/compute/proof.rs) examines the
permitted substitutions using constant extra space.
It settles a miss only after covering the permitted range. If a
cutoff-dependent traceback shortcut could change the choice between
tied gap positions by avoiding a split, the
[caller](../../src/affine/compute.rs) retains ordinary recovery.

[Flouri et al. (2011)](https://doi.org/10.1145/2147805.2147879)
study matching with a single gap. Here the price bound justifies
restricting a general affine search to that case. See also the
[unequal-length argument](affine-proofs.md#unequal-lengths).

## Charging separate openings

Suppose the short input has length $m$, the long one $m+d$, with $d>0$.
Call a long-only gap an insertion. The [group test](../../src/affine/compute/groups.rs)
first produces a real script of price at most $C$. To return its score or
reject cutoff $K$, the test must exclude every script through $B=\min(K,C-1)$.
A failed test leaves the full search available.

After paying $e$ per inserted byte, an insertion of length $\ell$ still
costs the premium $P(\ell)=g(\ell)-e\ell$. This premium is nondecreasing
and subadditive by the same properties of the two gap lines after
subtracting their common slope $e$. Charge $ed$ for mandatory drift.
Each short-only gap of length $\ell$ costs at least $g(\ell)+e\ell$
including the extra insertion bytes needed to compensate it. In particular
every short byte that fails to match costs at least $v=\min(X,2e)$ beyond
drift and insertion premiums.

Mark positions in the long input so at most $L$ marked positions can match.
Let $N$ count the unmarked positions. Starting from the certain premium
$P(d)$, set $S=B-ed-P(d)$. A negative remainder excludes the budget.
Otherwise at least $m-\lfloor S/v\rfloor$ short bytes must match.
No insertion can span more than

$$
N+L+\lfloor S/v\rfloor-m
$$

unmarked positions, since all remaining matches must fit outside it.
Groups of marks separated by more than this many unmarked positions
therefore require disjoint sets of insertions. A group of $r$ marks
has at least $\max(0,r-L-\lfloor S/X\rfloor)$ inserted bytes.
Charge their combined premium by subadditivity. We may discard marks,
including after a group's premium reaches its ceiling. If this sum of
premiums exceeds $P(d)$, it tightens the separator for a second pass.
Use the larger charge from the two passes. Adding them could count an
opening twice.

For example, insert three runs of 100 private bytes into 144 other bytes,
at positions 0, 2 and 144. At $X=2$ and $g(\ell)=3+\ell$ the script
costs 309. Through 308 the first separator is two. The last run forces a
second opening, reducing the separator to one. Now the first two runs
also separate, so three premiums are mandatory.

### Where the marks come from

- Mark every occurrence of selected long symbols. Their total count in
  the short input bounds $L$, even for symbols shared by both inputs.
  For short symbols in deficit on the long side, a separate rolling
  minimization charges a mismatch or a compensating deletion, treating
  every other pair as free. Subtract $X$ per possible actual match of
  those symbols. Use the larger of this lower bound and
  $v\max(0,m-N-L)$ for the cost beyond drift and premiums.
  With no short deficit this minimization is zero. A block of equal
  marked bytes contributes its length to the current group and cannot
  contain a separator. Adding a full block can overshoot the mark count
  at which the premium stops increasing. This costs exactly the same
  as ignoring the remaining marks in that block. For equal slopes
  the premium is constant at positive lengths. Unequal integer slopes
  differ by at least one. By the time the length reaches the larger
  opening, the line with the lower slope is already minimal.
- Alternatively mark a position when one of the two overlapping
  eight-byte words ending at that position and its predecessor is
  absent from the short input. A hash collision can hide an absence.
  Nine consecutive matched bytes always have both words present.
  Thus only eight matches after each interruption could be marked.
  Every mismatch or gap run costs at least
  $t=\min(X,2e,P(1))$ beyond drift. Skip this test if $t=0$.
  For $c=\lfloor(B-ed)/t\rfloor>0$, some insertion covers at least
  $\lceil d/c\rceil$ bytes. Charge $P(\lceil d/c\rceil)-t$ extra
  before counting affordable interruptions again. When the final bytes
  differ, a final interruption cannot be followed by a match.

### When the gap positions are forced

A price certificate alone cannot select a traceback. After the simpler
one- and two-gap tests, [structural recovery](../../src/affine/compute/groups/recovery.rs)
tries a script that matches all $m$ short bytes around $r$ long-only
runs, with $2\le r\le 4$. Use the full inputs because trimming a matching
flank can hide a tied position for a gap. Let $b>0$ be the least opening
of a line with slope $e$. We require every proposed run to pay the maximum
premium $b$, for a total $C=ed+rb$.

Consider **all** paths costing at most $C$, including ties. Since
$P(d)=b$, at most $S=(r-1)b$ remains after drift and one premium.

- If every proposed gap byte is absent from the short input, the other
  $m$ long bytes are unmarked. Require more than $\lfloor S/v\rfloor$
  unmarked bytes between consecutive gaps, and a premium of $b$
  for each gap even after removing up to $\lfloor S/X\rfloor$ bytes.
  The [separator bound](#charging-separate-openings) then forces $r$
  distinct premiums. They exhaust the budget, so all short bytes
  match. The $d$ absent bytes have to be exactly the inserted bytes.
- For shared symbols use the [overlapping words](#where-the-marks-come-from)
  with the conservative allowance $L=8\lfloor rb/t\rfloor$. Discount
  $L+\lfloor S/X\rfloor+1$ marks per group. Require the resulting
  premiums to sum to $rb$. Each completed group charges $b$, and the
  last group charges between zero and $b$. Thus exactly $r$ groups
  charge $b$. No insertion touches two charged groups.

The extra discounted byte rules out splitting a charged group across
multiple insertions. For total run length $h$, two or more runs pay
**more** than $P(h-1)$. If a run pays $b$, each other run adds a positive
premium. Otherwise every winning line has positive integer slope after
subtracting $e$. Shortening any run by one byte then saves at least one
unit of premium. Combine the shortened runs to obtain the bound.
The discount guarantees $P(h-1)=b$ for any charged group that could
split. The only possible optima therefore use exactly $r$ insertions,
with every short byte matched.

To locate those insertions in the shared-symbol case, take $r+1$
disjoint words from each intervening match block. At most $r$ words
can be interrupted by insertions. Require every word to occur at just
the proposed displacement among diagonals $0$ through $d$. An intact
word forces each internal diagonal. Together with $0$ and $d$ these
are $r+1$ distinct diagonals in order, so they fix all $r$ gap lengths.

A later start would have to match the first unequal pair where the
greedy extension stopped. An earlier start, even by many positions,
would pair the preceding short byte with the last proposed gap byte.
The forced diagonals on either side prevent a neighboring gap from
intervening. Check that these bytes differ whenever such a move is
possible. If any test fails, retain the ordinary traceback.

## Capping a costly substitution

The cheapest gap of length one costs $u=g(1)$. At a fixed start and
end, suppose $X>2u$. Replacing $X$ by $2u$ can only lower the optimum.
In the other direction, replace each mismatch in an optimal cheaper
path by two opposite one-byte gaps. This consumes exactly the same
bytes for $2u$ under the original prices. Merging any adjacent runs in
the same direction cannot increase their cost. The two optima therefore
agree for **every** pair of endpoints, even with two crossing gap lines.
For example, with $X=81$ and $g(\ell)=\min(40\ell,120+20\ell)$,
two opposing gaps cost 80, and the longer gap family eventually wins.

The [reduced search](../../src/affine/compute/reprice.rs) checks the
one-byte price and its double for overflow. It divides all charges by
their new greatest common divisor $U$. Every feasible price of the
reduced model is a multiple of $U$ before division. A limit $K$
therefore becomes $\lfloor K/U\rfloor$. Restoring the scale of a hit
cannot overflow because its original price is at most $K$.
The affordable displacement is unchanged, since the least extension
price was divided by the same factor. A limit rounded to zero only
allows literal matches between permitted endpoints.

This transformation applies to scores and locations. Ordering equally
priced endpoints gives the same answer. An actual mismatch may tie the
two gaps in the cheaper model, so summaries and paths keep the original
prices. If the compact solver cannot represent the new prices, or if
its workspace cannot grow, the original sparse search is still available.

### Sparse scores before a dense ring

[Score-indexed wavefronts](https://doi.org/10.1093/bioinformatics/btaa777)
can leave many early prices empty. Suppose the mismatch price exceeds
the dense solver’s lag limit of 64 and repricing makes the ring
feasible. For a single active gap formula, write $A$ and $E$
for the opening and extension charges after division by $U$. Each
mismatch now costs $2(A+E)$. Count it as two one-byte gaps, each with
its own opening. Keep adjacent openings separate in this count so
the price stays unchanged.

If a path prefix has $b>0$ paid gap bytes under this convention, its
price is $bE+rA$ for some $1\le r\le b$. This includes a prefix ending
inside a gap, whose opening has already been charged. Through price
$B=Eh$ for $h=\lfloor E/2\rfloor$, at most $h$ bytes can be paid for.
The number of distinct positive prices is therefore at most

$$
\sum_{b=1}^{h} b = h(h+1)/2.
$$

The [dense representation](../../src/affine/compute/dense.rs) requires
padding $P=\max(2(A+E),A+E+1)\le64$. Thus $E\le32$ and the
[sparse prefix](../../src/affine/compute/reprice.rs) has at most 136
reachable positive price levels. Each level can still span several
diagonals and extend long matches.

The [scheduler](../../src/affine/compute.rs) first offers the repriced
request to the [two-sided band](#a-two-sided-band-for-expensive-moves).
If it declines, a trial with two fixed endpoints requires
$B\ge4P$ and enough trial budget to pay at least $E$ per diagonal
of displacement. Comparing $B$ with $4P$ estimates work on the same
scale as the dense meeting search. For example, $A=3$
and $E=22$ give $P=50$ and $B=242$, with at most 66 positive levels.
The trial can save the cost of setting up padded rings on an early
hit. A failed trial can add work and leave capacity in the workspace.

Let $C$ be the inclusive limit in reduced units. The sparse search
runs through $\min(C,B)$. A hit is optimal because all cheaper
prices were in scope. A miss settles the request only when $C\le B$.
On a miss with $C>B$, the dense search starts over with limit $C$.
A failed sparse reservation also leaves that search available.
The caller restores the same scale $U$ on a hit from either solver.
Traceback retains the original mismatch charge.

#### Several free starts and ends

Let $S$ and $T$ be the inclusive start and end diagonal intervals, with
diagonal equal to target position minus query position. Free clipping
selects a root or an end at zero cost. It adds no positive price to the
count above. There can still be more diagonals in each row. After
paying for $b$ bytes a path can be at most $b$ diagonals from its start,
so a row contains at most $\max S-\min S+2b+1$ diagonals.

With a free edge, the scheduler estimates how many prices can be
skipped. It requires $h\ge8$, so $B\ge128$ spans at least twice the
largest possible dense padding. The fraction of positive prices that
could be reached through $B$ is bounded by

$$
\frac{h(h+1)}{2Eh}=\frac{h+1}{2E}\le\frac{h+1}{4h}\le\frac9{32}.
$$

At a smaller positive limit $L$, put $b=\lfloor L/E\rfloor$.
For $b>0$ the same fraction is at most $(b+1)/(2E)$ because $L\ge bE$.
For $b=0$ there is no positive reachable price. This bound concerns
occupied levels. It gives no bound on time spent matching bytes.

For $S=[a,b]$ and $T=[c,d]$, the largest distance from a point of
$S$ to its nearest point in $T$ is $\max(0,c-a,b-d)$. Inside $T$ the
distance vanishes. Outside it, the distance grows towards one of the
two extremes of $S$. Taking the maximum over both directions gives
the Hausdorff distance $\max(|a-c|,|b-d|)$. The scheduler requires

$$
\max(b-a,d-c,|a-c|,|b-d|)\le\lfloor h/2\rfloor.
$$

This bounds the extra row width. From each root, at least half the
nominal radius remains after the smallest necessary displacement,
in either orientation. For example, $[0,6]$ and $[7,13]$ are one
diagonal apart at their closest points. The first start and the last
end each need seven steps. At $h=13$ the scheduler declines this
trial. The code uses unsigned absolute differences on checked signed
coordinates.

This is a work estimate. Affordable displacement alone need not buy
a gap opening or the other edits needed to complete a path. The
actual trial must also afford the minimum displacement. With two
singleton intervals the fixed-end price and drift tests apply.

Write $L=\min(B,C)$. Any path through price $L$ begins in
$S\cap(T+[-\lfloor L/E\rfloor,\lfloor L/E\rfloor])$. The analogous
intersection for $C$ contains this entire set. The implementation
keeps that larger interval and the exact reach already computed for
its first diagonal. The scheduling intersection never replaces the
roots. Reusing the first reach after changing the first diagonal could
associate a matched prefix with a different start.

At price $s$ a completion must be within $\lfloor(L-s)/E\rfloor$
diagonals of $T$, including inside an open gap. Thus the return bound
keeps every optimal path within the trial limit. At a fixed price
the [sparse rows](../../src/affine/compute.rs) visit diagonals in
ascending order, selecting the smallest target end and then the
largest query end. With that end pinned, reversal maps a diagonal
$k$ to $\Delta-k$, where $\Delta$ is the pinned length difference.
The same order therefore selects the largest original start diagonal.
Only a request for the score alone may reverse the whole search. The
[tests](../../src/affine/compute/reprice.rs) check both orientations,
ties, rescaling and scratch reuse across a restart.

The [paired measurements](measurements.md#high-extension-prices-and-a-single-affordable-opening)
cover this trial and the [single-opening guard](#testing-the-only-affordable-opening-first).

## When only insertions and deletions matter

Suppose $g(\ell)=s\ell$ throughout the affordable domain and $X\geq 2s$.
The [gap-family test](#when-one-gap-formula-suffices) above can establish
the first condition even if another line wins eventually. Replace every
unequal pair by two opposite one-byte gaps at no extra cost. Conversely
any insertion/deletion script is a legal weighted script at no greater
price than $s$ times its number of gap bytes. For a global cost query,
[divide the cutoff](../../src/affine/compute/adaptive.rs) by $s$, rounding
down, and multiply any returned hit by $s$. This argument preserves the
price. It need not preserve the choice of traceback.

The [specialized search](../../src/affine/grid/indel.rs) writes $a,b$ for
the counts of unpaired bytes in the longer and shorter inputs. After $h$
matches the position is $(a+h,b+h)$. At fixed $a,b$, a height can always
be shortened. Removing one byte from each prefix loses at most one match
from an increasing chain, since the two removed ends cannot have different
partners in the same chain. Take the larger predecessor height from
$(a-1,b)$ or $(a,b-1)$ and extend its literal matches. A longer reach
would need a longer predecessor or a match where extension stopped.
A virtual reach past the boundary can be clipped to the real diagonal.

For lengths $m+d,m$ the endpoint requires $a=d+b$. Through a cutoff $k$,
$b\leq\lfloor(k-d)/2\rfloor$. Restrict both counts accordingly and test
the budgets $d,d+2,\dots$ in order. A two-sided search splits the candidate
gap count in half and checks complementary counts on both arms. If the
heights sum to at least $m-b$, trim the overlap to obtain exactly that
many matches and join the two scripts. Conversely, any affordable script
can be cut after the required number of gap steps. A speculative miss
through a smaller budget leaves the original cutoff in force.

For a speculative meeting capped by the cost of the full stripe search,
the aligner checks progress halfway through the allowed shorter-side gap
counts. If the two frontiers cover less than one third of the required
matches, it also checks for missing disjoint words. Dense edits at both
ends can otherwise hide a long matching interior. If most words are
absent, the search may hand off early to the stripes. This decision only
schedules work. A meeting covering the caller's full limit always finishes.

For a full stripe search, adjacent prefix costs differ by exactly one.
Adding or dropping a byte costs at most one and the parity must change.
Encode a vertical increase by a set bit in $P$ and a horizontal decrease
by $h=1$. For equality mask $E$ the local recurrence across a word is

$$
S=P+(P\mathbin{\&}E)+h \pmod{2^{64}},
\qquad P'=(P\mathbin{\&}\neg E)\mathbin{|}S.
$$

The carry after each bit is the corresponding bit of
$P\mathbin{\&}(E\mathbin{|}\neg S)$. It propagates the outgoing horizontal
decrease. For a final block of width $w$, read bit $w-1$ and count only
the low $w$ vertical bits. At the right edge the price changes by twice
that count minus $w$. Each remaining row can lower it by at most one.

## Keeping a complete forecast

For fixed global endpoints, the [solver selector](../../src/affine/compute/adaptive.rs)
prices a [greedy script](../../src/affine/compute/dense.rs). It can
charge a substitution, skip a run to resume matching, or pair a tail
and pay the remaining length difference. Joining adjacent runs in the
same direction can only lower the price. Restoring the common prefix
and suffix costs nothing.

Let $H$ be the price at which the estimate is clipped. The threshold
for choosing the wavefront never exceeds $H$. A forecast strictly
below that threshold is therefore a complete script of price at most
$B$, the returned estimate. The same holds for the wider second pass.
With optimum $D$ and caller cutoff $K$,

$$
D \le B \quad\Longrightarrow\quad
(D\le K) \iff (D\le \min(K,B)).
$$

Bitfront passes the smaller cutoff to the selected exact solver. Every
optimal path still fits, including ties. The original scoring limit
continues to control whether a traceback representation is safe.
A clipped estimate alone cannot narrow the search.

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

### When to ask the unit question

Each substitution or gap byte costs at least $\min(X,e)$. Suppose
the first [forecast](#keeping-a-complete-forecast) has found $r$
matching pairs with $r\min(X,e)\ge H$. An alignment through price $H$
could afford at most $r$ edits. Bitfront then tries wider shifts before
asking for a separate unit search. A complete estimate below the
wavefront threshold and at most
$2K$ sends the request directly to the weighted solver. Otherwise the
original unit test remains available.

The factor of two is a scheduling choice. In a quadratic estimate
of wavefront work, doubling the price quadruples the work. The estimate
can overcharge an optimal script. Neither the number of paired bytes
nor the schedule ever establishes a miss. A skipped test leaves that
decision to the exact weighted search.

### Finishing a bounded trial

At price $s$ the gap extensions permit at most $s/e$ bytes of drift.
Summing this width over successive scores gives a quadratic work
estimate proportional to $K^2/e$, before literal match extension.
Here $n,m$ are the lengths after removing common flanks.
For small displacement and short score lags, the selector can extend
an existing rolling trial through $K$ when $K^2\le 2e\min(n,m)$.
This compares the cone estimate with a linear scan. It does not
bound the actual running time.

The disjoint-word lower bound still runs first. A complete search
through $K$ decides the request. A shorter trial can settle a hit,
but a miss must leave the larger budget available. The change applies
only when no traceback is needed.

## A two-sided band for expensive moves

Write $k=j-i$ at cell $(i,j)$. Let $[a,b]$ contain the allowed start
diagonals and $[c,d]$ the allowed end diagonals. Pair the common length
from the origin and pay for any suffix that cannot be free. This is a
complete legal script, so its cost can tighten the caller's cutoff.
Call the resulting budget $B$ and put $h=\lfloor B/e\rfloor$.

The number of gap bytes on a path through $k$ is at least the sum of
its distances to both intervals. This sum is at least $2k-b-d$ and at
least $a+c-2k$. Every affordable path therefore stays inside

$$
a+c-h\leq 2k\leq b+d+h.
$$

The [rolling band](../../src/affine/compute/band.rs) may widen these
bounds to include the corners. At each cell it keeps the cheapest
prefix price and a vertical offer for each gap formula. Horizontal
offers move along the current row. An offer extends its own line or
opens from the current best prefix. Reopening a gap or switching
lines cannot improve on pricing the whole merged run. If no gap is
affordable, test the diagonals in the intersection directly. A
diagonal can stop after any complete chunk whose accumulated price
exceeds $B$. Mismatches only add to that price. Equality still matters.

A noisy origin diagonal can hide a cheap shifted alignment. The restart
decision also considers disjoint eight-byte words in the shorter input.
When most are present, the sparse search also looks for a literal
24-byte block sampled at the center of each quarter. Finding any
one of them keeps that search running. This helps distinguish a shift
from unrelated inputs over a small alphabet. Neither word sampling nor the work
estimate excludes any alignment. After a substitution price reduction
the same samples can select a rolling band over a wide dense wavefront.

Among all affordable ends, minimize price first, then target end,
then prefer the largest query end. A search on reversed prefixes with
that endpoint fixed recovers the preferred start in the original
orientation. No traceback decisions are inferred from the band.

## Seeding the compulsory part of a free-end query

Suppose the permitted free query prefix and suffix have lengths $p$
and $q$. Every legal alignment must consume the middle after removing
those two flanks, even when it also consumes part of a flank. A seed
at offset $i$ of this middle is at query position $p+i$. Thus a match
at target position $j$ suggests **original** diagonal $j-i-p$. A
forgotten shift by $p$ can lose the optimum at either boundary.

Consider disjoint seeds of length $w$. For a gap formula $a+b l$ a
query-only gap touching $r\ge 2$ seeds must consume at least
$2+(r-2)w$ bytes. Allocate half its opening and one extension to each
outer seed, and $w$ extensions to each interior seed. A shorter gap
touching one seed can pay at least that seed's charge. An insertion
strictly inside a seed disrupts just that seed. A mismatch affects one.
Consequently a safe price per disrupted seed is

$$
c = \min\left(X,\min_{(a,b)}\{\lfloor a/2\rfloor+b, wb\}\right).
$$

This works across a crossover because it holds separately for every
whole-run formula. With $h$ seeds and budget $B<hc$, at least one
literal seed survives. More generally if an interval misses $r$
required seed rows then its price is at least $rc$. The scan records
distinct seed rows, even if a word occurs many times.

Expand the hit intervals by the affordable diagonal drift. A change of
$t$ diagonals needs at least $g(t)$ in gap costs for $t>0$, even when
several runs achieve it. For any candidate through the budget, its
surviving seed and both endpoints are therefore covered by a common
expanded interval $C$. Let $S$ and $E$ be the allowed start and end
diagonal intervals. When $S$ and $E$ overlap, $C$ must meet $S\cap E$.
Indeed the three intervals intersect pairwise, so their largest left
endpoint is at most their smallest right endpoint. Recheck this after
tightening the budget. The start and end themselves may still differ.

For example, suppose $S=[-4,20]$ and $E=[12,30]$. A seed interval
$[4,10]$ cannot reach a legal end. An interval $[8,15]$ can, even if
the path starts at 9 and ends at 14. A literal copy of the entire
middle at diagonal 14 settles a zero-cost placement only if the
remaining required flanks also match. A failed flank check preserves
the literal hits and allows later occurrences.

The [regional search](../../src/affine/compute/dense/regions.rs)
requires a complete scan and a conclusive decision for every eligible
region to certify a miss. An interrupted scan, including excessive
duplicate hits, leaves the full search available. A miss at a small
trial budget covers only that budget. For locations, equally priced
regions remain eligible whenever they could improve the preferred end.
Recovery retains the existing choice between full history and recovery
at a fixed endpoint, since the two can choose different tied starts.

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

A diagonal step spans two such differences. In normalized score units the [byte grid](../../src/affine/grid.rs) requires the sum of the two one-byte gap prices to fit in 127, counting a single formula twice. Thus $2u\leq126$. Every adjacent or diagonal difference fits in a signed byte. The grid can cap the mismatch price at 127 because two opposing gaps still cost strictly less.

For a direct single-piece global trace, the AVX2 strips can store **two residues per byte** when $u\leq7$. Adjacent differences fit in four signed bits. The diagonal difference $H(i+1,j+1)-H(i,j)$ is between zero and $2u$. For the upper bound append two one-byte gaps. For the lower bound remove the last byte of each input from an optimal path. If they pair together, drop that pair. If both occur in gaps, shorten both gaps. Otherwise one byte ends a trailing gap and the other belongs to the preceding pair. Drop that pair and shift the gap of unchanged length to cover the partner left behind. None of these operations raises the price.

The diagonal difference therefore lies in $[0,14]$. Subtraction modulo 16 recovers it exactly, including a tie at $2u$. Compare it with zero for a match and $\min(X,15)$ for a mismatch. Code 15 always loses. Simply truncating $X$ would allow a price of 16 to alias a zero increase.

A long jump does **not** have this guarantee. A 100-byte gap costs 304, whose residue is only 48. [Traceback](../../src/affine/grid/trace.rs) sums consecutive signed differences in a wider integer until a whole gap explains the cost. [Across a tile boundary](traceback.md#the-same-split-at-a-grid-checkpoint) it retains the gap direction, formula and excess of the gap-ending cost over the best prefix cost. Otherwise it could reopen a gap or switch formulas halfway through. Score-only calls need no traceback history.

## Experimental results

The [paired measurements](measurements.md#paired-public-calls) compare each score certificate, the rolling band, recovery and the order of unit and weighted probes. Separate panels test [expensive substitutions](measurements.md#repricing-and-the-dense-fallback) and [free-end placements](measurements.md#cropping-local-and-free-end-searches).

## Selected prior work

- [Gotoh (1982)](https://doi.org/10.1016/0022-2836(82)90398-9)
  gives the affine dynamic program. The band keeps one vertical and
  one horizontal offer per line. The whole-run minimum determines the
  cost of merging gaps, even when the cheaper line changes with length.
- [Ukkonen (1992)](https://doi.org/10.1016/0304-3975%2892%2990143-4)
  studies short substrings as filters for approximate matching. Here
  an absent word rules out a literal match. To charge several openings
  we also need the drift, the allowance for lost marks and the
  separation argument. A hash match by itself never certifies a pair.
- [Myers (1986)](https://doi.org/10.1007/BF01840446) relates an
  insertion/deletion edit script to a longest common subsequence and
  gives a diagonal search. [Allison and Dix (1986)](https://doi.org/10.1016/0020-0190%2886%2990091-8)
  use bit strings for subsequence length. Bitfront's use of the binary
  boundary requires the gap-price and substitution tests above.
- [Marco-Sola et al. (2021)](https://doi.org/10.1093/bioinformatics/btaa777)
  describe score-indexed affine wavefronts. The forecasts in Bitfront
  estimate which search will be cheaper. Only an actual script, an
  admissible lower bound or an exact search can settle a threshold.

[Suzuki and Kasahara (2018)](https://doi.org/10.1186/s12859-018-2014-8) derive bounded difference recurrences for SIMD alignment. [Li (2018, Section 2.2)](https://doi.org/10.1093/bioinformatics/bty191) describes the two-piece formulation and its difference recurrence in minimap2. The corner test above uses a continuation credit from the lower-extension formula, even when the other formula is cheaper for a single byte.
