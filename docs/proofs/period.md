# Folding a periodic global alignment

A calculation on a repeating word can use more copies than the input contains. For example, take `aba` against `bb` with mismatch cost four, opening zero and extension one. Reading `ababa` gives two matches with three skipped letters. Deduct a point per query letter, then restore the price for the three available letters. This gives a lower bound of one. It uses **five** letters. On the real input the optimum is three, attained by one match and three gap bytes. A bound like this cannot be returned as an answer.

This is a mathematical argument for the global search in `src/affine/grid/period.rs`. It has executable checks against absolute costs and replay. It has no machine-checked proof.

## Partition by vertical price

Write $Q$ for the longer input, $T$ for the shorter, with lengths $n>m$. Exchange the gap directions on output if necessary. A vertical run consumes only $Q$. Verify by byte comparison that $Q$ is a prefix of the infinite repetition of its first $p$ bytes.

Choose a minimizing affine piece for every run of an optimal path. Since at least $n-m$ query letters go into vertical runs, there is a least extension $e$ among their pieces. Try each possible $e$ separately. Only vertical pieces of slope at least $e$ are allowed. Require at least one of slope exactly $e$. Horizontal runs can use every piece. Equal slopes need only the smaller opening.

Deduct $e$ per query letter consumed. This changes the price of every path on the original inputs by the same $en$. A pair costs its usual price minus $e$. A vertical run of length $l$ on piece $(o,f)$ costs $o+(f-e)l$. Replace $l$ by $1+((l-1)\bmod p)$, keeping a positive run with its opening. This cannot raise the adjusted price. All subsequent pairs see the same query letters.

Use states $(j,u,s)$ for $j$ target letters, query residue $u$ and a bit $s$ recording whether a vertical run of slope $e$ has been used. Start at $(0,0,0)$ and end at $(m,n\bmod p,1)$. Permit one vertical run per column, including before the first and after the last target byte. Use the ordinary affine recurrence on horizontal runs with separate continuing prices for each piece. Pairs advance the residue and horizontal steps preserve it. This includes the reduction of each original optimal path. Restoring $en$ to the least price over the classes gives a lower bound on the optimum.

## Compute a column in linear time in the period

Order labels lexicographically by adjusted price then query span. For each copy let $B(u)$ be the best label after a target letter, before any vertical step. In the first column only the origin is finite. A vertical run from $u$ to $v$ uses $d=v-u+p[v\le u]$ query letters. Its label increment is $(o+(f-e)d,d)$.

* At $f=e$, take the minimum over **both** copies of $B(u)-(0,u)$, breaking ties in favor of the smallest $u$. The second component is an integral number of periods in letters since the span ends at $u$. For each $v$ add $(o,v+p[v\le u])$ to this one minimum. A wrap costs one complete turn in length. A start with more complete turns can at best tie it. Among tied starts the smallest residue wraps only when every tied start wraps. The destination is marked.
* At $f>e$ stay in the same copy. Put $D=(f-e,1)$. First compute $V(0)=\min_u(B(u)+(o,0)+(p-u)D)$. For $1\le v<p$ take $V(v)=\min(B(v-1)+(o,0),V(v-1))+D$. This scans every possible start. A run longer than $p$ cannot win, since dropping a full turn preserves both endpoints and lowers the price. The same recurrence therefore holds across zero using the final $V(p-1)$. It also supplies the continuation bit for recovery there.

Take the minimum of $B$ and the allowed vertical arrivals. The total work per class is $O(mp)$, with $O(p)$ live costs. Only a path or summary call needs the predecessor bytes. Each column stores two copies of $p$ bytes and one shared origin for the minimum of slope $e$. Vertical continuation chains terminate since traversing an extra turn costs a positive label.

## Lift or decline

If the selected minimum has span $h\le n$, then $n-h$ is divisible by $p$. Add those letters to the run where the mark first changed. This consumes exactly $Q$, changes no paired letter and leaves the adjusted price unchanged. Pricing each resulting run at its cheapest piece and merging any adjacent gaps in the same direction can only decrease the price. Thus a feasible path costs at most the lower bound. Both inequalities must be equalities. This argument also rules out a winning use of a clipped mismatch strictly dearer than two opposing one-byte gaps.

If $h>n$, the relaxation need not be tight. Return to the other exact searches. A class with least slope $f$ costs at least $f(n-m)$ after the constant is restored, even in the relaxation. Indeed, its pairs can deduct at most $fm$, and all remaining adjusted costs are nonnegative. Such a class can be skipped if it cannot lower the running bound. This may forgo a tied lift but cannot certify a wrong answer. The external cutoff never changes the class or the lift.

## Packed arithmetic

The implementation limits $m<n\le10^6$ and $p\le64$. A reduced path consumes at most $m+(m+1)p\le65{,}000{,}064$ query bytes. Packing the span below the price with radix $2^{27}$ preserves the order, even for a negative price. Each byte has absolute adjusted charge at most 127, so a finite label has magnitude below $2^{60}$. Sentinels start at $2^{61}$ and only pairs can decrease them, by at most $127m$ price units in total. Thus an unreachable predecessor cannot beat an attainable one and all arithmetic fits signed 64 bits. A lifted path on the real inputs costs at most $127(n+m)$, which fits even a 32-bit result.
