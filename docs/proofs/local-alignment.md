# When the longest exact match wins a local alignment

[Local alignment](../alignment.md#aligning-two-substrings) chooses a substring of each input to maximize similarity. Joining two exact matches can beat either one alone, but the extra matches have to pay for the edits between them.

Suppose a match earns 4, a mismatch costs 20 and a gap of length $k>0$ costs $8+4k$. Consider `ABCDEFGHIJ` and `ABCZDEFGHIJDEFGHIJ`:

```text
Query    ABC-DEFGHIJ
         ||| |||||||
Target   ABCZDEFGHIJDEFGHIJ
```

Either copy of `DEFGHIJ` scores $7\times4=28$. Adding `ABC` earns 12 and skipping `Z` costs 12. The longer alignment ties at 28. Could a different combination of matches score more?

## What can we clip for free?

Let $r>0$ be the reward per match, $X>0$ the mismatch penalty and $g(k)$ the [affine or two-piece cost](affine-proofs.md#general-bound-for-affine-and-two-piece-gaps) of a gap. The cheapest edit costs

$$
C=\min(X,g(1)).
$$

A **run** is a stretch of consecutive exact matches along one diagonal. Two separate runs in an alignment have at least one edit between them.

**Claim.** If the best similarity is positive, some optimal alignment consists of a single run or starts and ends with runs each worth strictly more than $C$.

**Proof.** Clip any leading or trailing edits. Local alignment charges nothing for omitted ends. If at least two runs remain and the first run earns at most $C$, clip it and all edits up to the next run. We lose at most $C$ in matches and save at least $C$ in penalties. This cannot lower the score. Apply the same argument at either end until one run remains or both end runs earn more than $C$.

Equality matters: in the example, clipping `ABC` and the gap loses exactly as much as it saves. Clipping an interior run would not be free, since we would still have to connect the matches on either side.

## Bounding all the matches that can fit

Find the longest common **substring**, of length $L$. Next, consider all maximal exact runs in the two strings: extend each diagonal match as far as possible in both directions. Keep the runs worth more than $C$ and draw the smallest rectangle enclosing them in the alignment grid. Let its height and width be $h$ query bytes and $w$ target bytes. An empty rectangle has both dimensions zero.

**Claim.** If $\min(h,w)\leq L$, the maximum similarity is $rL$.

**Proof.** The longest run attains $rL$. A single run cannot do better. In the multi-run case from the clipping proof, each end run belongs to a maximal run inside the rectangle. The alignment moves only forward, so every match between those ends lies inside it too, even a short run we did not use to draw the rectangle. Each match consumes a distinct byte on both axes. There can be at most $\min(h,w)$ matches, and edits only subtract from their value. If there are no matches, the empty alignment scores zero.

In the example, $C=12$. Only runs of at least four matches qualify. Both copies of `DEFGHIJ` use **the same seven query bytes**:

```text
Query    ABC[DEFGHIJ]           height 7
Target  ABCZ[DEFGHIJDEFGHIJ]    width 14
```

The shorter dimension is 7, exactly $L$. The score of **28** is optimal even though the target has room for fourteen matches.

## One extra match changes the answer

Prepend `K` to both strings. The left run now earns 16, enough to pay for the gap and still add 4:

```text
Query    KABC-DEFGHIJ
         |||| |||||||
Target   KABCZDEFGHIJDEFGHIJ
```

The longest exact match still scores 28, but the rectangle now spans eleven query bytes. The certificate is inconclusive. The gapped alignment scores $11\times4-12=32$. That is optimal here: any alignment with an edit pays at least 12 and can match at most eleven bytes.

## Check the scores

```sh
bitfront distance --mode local --match 4 --affine 20,8,4 ABCDEFGHIJ ABCZDEFGHIJDEFGHIJ    # 28
bitfront distance --mode local --match 4 --affine 20,8,4 KABCDEFGHIJ KABCZDEFGHIJDEFGHIJ  # 32
```

Try `--min-score 29`: the first pair misses and the second qualifies. With `--mode local`, even `distance` returns a similarity to maximize.

These small examples illustrate the proof. Bitfront tries the [run certificate](../../src/local/affine/hull.rs) for **score-only** calls with configurable local scoring when equal byte pairs are sparse. It counts those pairs before indexing them. With $P$ equal pairs and input lengths $m,n$, enumerating the runs takes $O(m+n+P)$ work: extend only from the first pair of each maximal run. If the scan would cost too much or the rectangle is too large, the exact search continues. The proof does not pick a location or a path among ties.

## Cropping long overhangs

Let the shorter input have length $m$, so a perfect local match earns
$rm$. Keep the selected span on the longer input and count clipped short
bytes as deletions. Write $a$ for the number of short bytes that fail
to match, including those clipped bytes, and $b$ for the number of
long-only bytes in the span. The loss from $rm$ is at least

$$
ra+g(b) \;\ge\; \min(r(a+b),g(a+b)).
$$

The first bound charges each lost reward and combines the long-only gaps
using subadditivity. For the second, $g(0)=0$ and $g(s)/s$ is nonincreasing
for positive lengths. Thus $g(b)$ pays at least $b$ times the average
price at $a+b$, and the other $a$ bytes each pay $r$.

Choose $c$ disjoint seeds from the shorter input. Any path scoring at least
$rm-\min(rc,g(c))+1$ has $a+b<c$. A missing match can disrupt one seed,
as can a long-only byte between two of its letters. At least one seed
remains intact. If that seed occurs at diagonal $k$ (long offset minus
short offset), then both the start and the end minus $m$ on the longer
input lie between $k-(c-1)$ and $k+(c-1)$. This includes paths clipping
short bytes at either end.

The [window search](../../src/local/window.rs) uses the existing
[seed index](../../src/seed.rs) to find a crop covering every such
placement. Each hash candidate is checked byte for byte. An incomplete
scan leaves the complete search in charge. A qualifying hit on the crop
is optimal on the original inputs, since every better path would also
fit. A miss is conclusive only if the caller required at least the trial
floor. Otherwise the full search restarts. Locations translate both
ranges back to the original inputs. Any tied optimum satisfies the local
contract.

### Placements far apart

A single crop is too wide if the seeds occur in distant places. Often
most of these places cannot win. Join seed hits into one **region** if
their diagonals differ by at most $2(c-1)$. The intact seeds of a
qualifying path all lie within $c-1$ of its start, so they share a region.

**Claim.** If $M$ of the $c$ seeds have no hit in a region, no qualifying
path of that region scores more than $rm-M\min(r,g(1))$.

**Proof.** All its intact seeds lie in the region, so the path breaks each
of the $M$ seeds. Either a short byte of
the seed fails to match, which loses its reward $r$, or long-only bytes
separate two of its letters, which costs at least $g(1)$. The seeds are
disjoint, so they share no byte, and a run of long-only bytes lies inside
at most one of them. These losses add up.

Search the regions by falling support. Once a qualifying path scores $S$, a
region whose bound is at most $S$ cannot improve on it, and neither can any
region after it. A better path would qualify as well.

Take a query of 150 bytes with twelve seeds, a reward of 2, a mismatch
penalty of 4 and gaps of $4+2k$. A copy with one mismatch scores
$300-6=294$. A stray seed elsewhere misses eleven others and scores at most
$300-11\times2=278$, so it needs no search. A second copy with two
mismatches in different seeds scores 288, but its two missing seeds only
prove a bound of 296. It has to be searched.

[Configurable local scoring](../../src/local/affine.rs) crops each region
in turn and asks for more than the best score so far. It turns to the
complete search if a region is too wide, if the crops together would cost
as much, or if none of them is likely to reach the trial floor. These
estimates only pick the next search. The fixed-price functions use a crop
only if it covers every placement.

## When simple local paths are optimal

Consider two unequal strings of the same length $m$. They cannot earn
$m$ rewards. If clipping one terminal byte from each input leaves matching
spans of length $m-1$, those spans are optimal. Otherwise any path with
$m-1$ matches must pay at least $\min(X,g(1))$. A full diagonal with a
single mismatch therefore wins when $X\leq\min(r,g(1))$. A path with
even fewer matches loses at least one additional reward.

### Forced matches on both sides

For more general [simple paths](../../src/local/affine/near.rs), let the
lengths be $m,m+d$ and let a candidate lose $B>0$ from the ceiling $rm$.
A strictly better path misses at most $k=\lfloor(B-1)/r\rfloor$ rewards.
Its match with zero-based ordinal $x$ therefore uses short position
$x$ through $x+k$ and long position $x$ through $x+d+k$.

Check disjoint four-byte seeds in an exact flank of the candidate. A
seed beginning at short position $i$ can match intact only at long
positions $i-k$ through $i+d+k$. Keep seeds with no other occurrence
there. Each disrupted seed requires a lost short reward or an insertion
inside the seed, each costing at least $\min(r,g(1))$. One insertion run
cannot interrupt two disjoint seeds. If the number of retained seeds
exceeds $\lfloor(B-1)/\min(r,g(1))\rfloor$, a better path must match at
least one on the proposed diagonal.

- For an exact prefix and suffix separated by one gap of length $d$,
  force diagonal zero before the gap and diagonal $d$ after it.
  Reaching both requires at least $d$ long-only bytes. Their gaps
  together cost at least $g(d)$, the loss of the proposed path.
- For equal lengths with isolated mismatches, force diagonal zero before
  and after each internal mismatch. The intervening equal-length spans
  differ, so at least one reward is lost and the path must pay for a
  substitution or two opposing gaps. When $X\leq2g(1)$ this charges at
  least $r+X$ per interval. The forced matches keep these charges
  separate. A differing first or last byte outside the anchors costs
  at least one lost reward on that end, exactly the cost of clipping it.

In both cases a better path would have to lose at least $B$. Once the
score is certified the aligner can emit the candidate's runs directly.
A short or ambiguous flank leaves the usual search available.

## Experimental results

The [local measurements](measurements.md#cropping-local-and-free-end-searches) separate the window from direct scripts. They report both fixed-price scores and configurable similarity calls.

## Selected prior work

[Smith and Waterman (1981)](https://doi.org/10.1016/0022-2836(81)90087-5) introduced the local alignment objective. [Gotoh (1982)](https://doi.org/10.1016/0022-2836(82)90398-9) gave an efficient recurrence for affine gap costs. The clipping argument above uses free ends and positive edit penalties; it does not apply to global alignment.
