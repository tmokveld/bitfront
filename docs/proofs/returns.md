# Certifying a short band by its return prices

This argument concerns the small global band in
`grid/corridor/returning.rs`. The first case uses normalized mismatch
price 2 and a single gap price $G(l)=3+l$ for $l>0$. The second case
has mismatch price 4, two gap pieces, $G(1)=8$ and minimum extension
price 1. Neither case has been machine checked.

Write $i,j$ for consumed lengths and $d=j-i$ for displacement.
Let $H_d(i)$ be the best prefix price **inside** the band at
$(i,i+d)$, in any state. The band includes the origin and destination.
On the right choose an outer diagonal $R$ at its boundary and an
inner one $r$ with $R>r>0$ and $r$ at least the final displacement.
Exchange the two strings for the left test.

## One excursion

Consider an optimal path's first step outside the band, on the right
from row $i$ on $R$. The path must return. Stop at the first visit
to $r$, at row $t$. The first step consumes only target, possibly
continuing a gap. The last consumes only query, in a **different**
run which opened within the excursion. Let $P$ count paired steps,
$V$ query-only steps and $U$ target-only steps. Then

$$
P+V=t-i,\qquad V-U=R-r,\qquad U\ge1.
$$

Measure cost in doubled units. Give a match reward 1 and a mismatch
reward $-3$, so paired reward is paired length minus doubled price.
Start a balance at zero after the first gap. Add paired rewards and
subtract 6 at every internal gap, the doubled opening. Clamp after
each update to $[0,6]$. Each internal gap resets the balance. Each
overflow loses exactly one unit, while flooring at zero can only
increase the balance.

Let $E(i,t)$ bound the number of overflows. Up to the start of the
last gap the total paired reward minus internal openings is at most
$6+E(i,t)$. Charge two per gap byte, ignore any initial opening, and
reserve the final opening. The doubled excursion price, **less that
reserve**, is therefore at least

$$
P-E(i,t)-6+2(V+U)
=t-i-E(i,t)+(R-r)+3U-6
\ge t-i-E(i,t)+(R-r)-3.
$$

The reserve matters. A replacement ending at $H_r(t)$ could restart
the final gap in the remaining suffix. That costs at most the reserved
6, even if the replacement ends in another state. The actual prefix
through row $i$ is still inside the band and costs at least $H_R(i)$.
Thus this first exit is impossible on an optimum if

$$
2H_R(i)+(t-i)-E(i,t)+(R-r)-3 > 2H_r(t).
$$

Strict inequality on both sides of the band for all such excursions
keeps even tied optima inside. On failure the ordinary search continues.

### Two pieces

Keep the paired rewards but use ordinary price units, so paired
reward is still paired length minus price. An internal run of length
$l$ costs at least $7+l$ on either piece. Each piece charges at least
8 for its first byte and at least 1 for each continuation. Cap the
balance at 7 and subtract 7 at each such run. Charge 1 per byte of
the initial and last gaps. Reserve the opening on the **actual**
piece of the final gap. This is sufficient to continue that piece
after replacing the prefix, even if the piece is expensive to open.

The excursion price less this reserve is at least

$$
P-E(i,t)-7+V+U=t-i-E(i,t)+U-7
\ge t-i-E(i,t)-6.
$$

Thus the strict test becomes
$H_R(i)+(t-i)-E(i,t)-6>H_r(t)$. It needs no assumption about
the length at which the gap prices cross.

## Counting possible overflows

At an overflow at least seven pairs have followed the last gap.
Every suffix of those pairs has strictly positive total reward,
provided it starts after the last reset to zero. Indeed the balance
at its start was at most the cap and a previous overflow could only remove
reward. Reaching overflow requires at least seven pairs since that
reset. The last four therefore match. Among the last eight there is
at most one mismatch, since a suffix of length $l$ with $z$ mismatches
has reward $l-4z$. When just seven pairs followed the reset, all seven
match and an eighth arbitrary letter is harmless.

Each row has at most one paired step. At row $h$ an overflowing pair
must end at a column strictly larger than $h+r$. Test whether any
such column has the necessary suffix. Replace every byte by two bits.
This may add possibilities, never remove one. For a fixed last four
letters, either the preceding three agree, or they differ in at most
one position and the eighth letter agrees. The two membership masks
test exactly this disjunction on the projected letters. Read the query
before adding the target suffix at $h+r$. The reverse scan has then
indexed precisely the allowed endpoints. Pad absent eighth letters.

## The reverse scan

Let $F(i)$ count rows after $i$ through the last row on $r$ with
no possible overflow. Taking all other rows as potential overflows
gives $(t-i)-E(i,t)=F(i)-F(t)$. At each exit row it suffices to
test the largest $2H_r(t)+F(t)$ over all $t\ge i$, a superset of
possible returns. Maintain this maximum while scanning backwards.

On each diagonal the forward price change is between zero and the
mismatch price. A paired step proves the upper bound. For the lower bound remove the last
letter of each string from a path. If they were paired together
delete that pair. Otherwise a terminal gap follows the step consuming
the other last letter. If that step was paired, replace it by the
first byte of the terminal gap and shorten the gap at the end. If it
was a gap step, remove it and shorten the terminal gap. This costs
no more and the changed part stays between the original extreme
displacements. Thus signed differences of byte residues recover the
changes exactly, including next to an axis.

The scan accumulates prices relative to the last tested vertex
on each diagonal. Call these relative prices $a$ on $R$ and $b$
on $r$. Both diagonals start on the axis, so their absolute starting
prices differ by $G(R)-G(r)$. With one piece this is $R-r$. The maximum of
$2b(t)+F(t)-2a(i)-F(i)$, minus $2(b(0)-a(0))$, must be strictly
less than $3(R-r)-3$. For the second case take the maximum of
$b(t)+F(t)-a(i)-F(i)$ instead. Subtract $b(0)-a(0)$ and compare
strictly against $G(R)-G(r)-6$. The reverse pass needs just four
diagonals of prices and no path.
