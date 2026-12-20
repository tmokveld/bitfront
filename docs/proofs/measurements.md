# Measurements for alignment algorithms

These experiments compare changes in Bitfront's public alignment calls.
The [affine proofs](advanced-affine.md) give the conditions under which
a search can stop or a script can be returned. The timings measure
when checking those conditions saves work and how much an unsuccessful
check costs.

For routine results see the [GitHub Actions benchmark workflow](https://github.com/tmokveld/bitfront/actions/workflows/benchmark.yml)
and [benchmark guide](../benchmarks.md). The experiments below used
supplementary workloads. The run numbers identify those measurements.

## Protocol

Each pair ran on one native x86-64 Linux runner, one executable at a
time. Release builds used Rust 1.91.1, thin LTO and one code generation
unit. Production builds kept runtime SIMD selection and rust-edlib's
`avx2`, `avx512` and `neon` features. Scalar controls disabled the
optional SIMD implementations in both libraries and LLVM loop and
SLP vectorization. Both configurations excluded the CLI.
Unless indicated, rust-edlib was fixed at [dc5d2e9b].

A fresh call constructed and dropped its own aligner. A reused call
used an aligner already exercised on the same input and cutoff.
Input generation, reference answers and process startup were outside
the timed loop. Batch sizes doubled up to 65,536 calls or a calibration
time of 0.5 ms. Each request contributed the median time per call over
seven batches, followed by the median of two rounds with reversed
execution order. Separate executables measured dispatch and peak live
heap bytes. The latter include retained scratch and exclude inputs,
stack and allocator overhead.

Each arrow gives the measured control and candidate, in that order.
Some changes were tested on separate development branches and later
combined. Compare within a row. Multiplying ratios across rows would
confound workloads, hosts and earlier changes to the solver.

| Change | Bitfront revisions | CPU | Run |
|---|---|---|---|
| Groups | [b534d7ee] → [7abcbe47] | Xeon 8573C | 50598098557 |
| Markers | [3b3185c4] → [2e7340d9] | Xeon 6975P-C | 50603267529 |
| Indels | [7abcbe47] → [38e5d657] | EPYC 7763 | 50599174194 |
| Density | [c5816087] → [16cf5fad] | EPYC 9V74 | 50603267529 |
| Band | [38e5d657] → [e9884678] | EPYC 7763 | 50599174194 |
| Shift trial | [16cf5fad] → [154667b7] | Xeon 6975P-C | 50603267529 |
| Early proof | [58d4668f] → [f95e9fbc] | EPYC 7763 | 50608639177 |
| Reordering | [f95e9fbc] → [4ad631e9] | EPYC 9V45 | 50610034545 |
| Reordered proof | [58d4668f] → [4ad631e9] | EPYC 9V45 | 50610034545 |
| Reordered, scalar | [58d4668f] → [4ad631e9] | EPYC 7763 | 50610034545 |
| Guard, scalar | [4ad631e9] → [03fd679d] | EPYC 9V74 | 50611755288 |
| Guarded, scalar | [58d4668f] → [03fd679d] | EPYC 9V74 | 50611755288 |
| Guard | [4ad631e9] → [03fd679d] | EPYC 7763 | 50611755288 |
| Guarded | [58d4668f] → [03fd679d] | EPYC 7763 | 50611755288 |
| Forecast | [45340495] → [923f9e97] | Xeon 6975P-C | 50610741946 |
| Delay | [923f9e97] → [3090995a] | EPYC 9V74 | 50611755288 |
| Delay, revised | [923f9e97] → [3090995a], rust-edlib [219f6753] | EPYC 9V74 | 50611755288 |
| Dependency first | [923f9e97], rust-edlib [dc5d2e9b] → [219f6753] | EPYC 9V74 | 50611755288 |
| Dependency last | [3090995a], rust-edlib [dc5d2e9b] → [219f6753] | EPYC 9V74 | 50611755288 |
| Delay repeat | [923f9e97] → [3090995a], rust-edlib [219f6753] | Xeon 8573C | 50612325310 |
| Full trial | [3090995a] → [ae52a3b0], rust-edlib [219f6753] | Xeon 8573C | 50612325310 |
| Delay + trial | [923f9e97] → [ae52a3b0], rust-edlib [219f6753] | Xeon 8573C | 50612325310 |
| Delay + trial, scalar | [923f9e97] → [ae52a3b0], rust-edlib [219f6753] | Xeon 6973P-C | 50612325310 |

## Paired public calls

F denotes a fresh aligner and R a reused aligner. W/L/T counts faster,
slower and equal requests at the recorded precision. The median, 95th
percentile (nearest rank) and maximum use individual candidate/control
time ratios. The sum divides the sum of candidate times by the sum of
control times. Each request contributes once, so expensive requests
carry more weight in the sum. Values below 1 favor the candidate.
Small differences near 1 can include timing noise.

| Change | Panel | F W/L/T | F median | F sum | R W/L/T | R median | R sum | R p95 | R max |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Groups | Displacement | 216/0/0 | 0.02042 | 0.01613 | 216/0/0 | 0.02112 | 0.0159 | 0.1432 | 0.1934 |
| Markers | Displacement | 157/59/0 | 0.1941 | 0.1586 | 158/58/0 | 0.1937 | 0.1586 | 1.045 | 1.331 |
| Indels | Indels | 242/14/0 | 0.3585 | 0.3838 | 246/10/0 | 0.3804 | 0.3944 | 0.9933 | 1.098 |
| Density | Indels | 159/97/0 | 0.9953 | 0.7194 | 167/89/0 | 0.9961 | 0.7215 | 1.098 | 1.333 |
| Band | Free ends | 32/8/0 | 0.09422 | 0.02036 | 32/8/0 | 0.09379 | 0.02027 | 1.342 | 1.4 |
| Shift trial | Free ends | 7/33/0 | 1.02 | 1.076 | 7/33/0 | 1.019 | 1.049 | 1.303 | 1.473 |
| Early proof | Scripts | 340/428/0 | 1.005 | 0.6646 | 306/462/0 | 1.007 | 0.6623 | 27.61 | 149.6 |
| Reordering | Scripts | 484/284/0 | 0.9632 | 0.9788 | 489/279/0 | 0.9542 | 0.9824 | 1.218 | 3.647 |
| Reordered proof | Scripts | 481/287/0 | 0.9818 | 0.6451 | 535/233/0 | 0.9772 | 0.6483 | 1.072 | 1.465 |
| Reordered, scalar | Scripts | 420/348/0 | 0.9967 | 0.9159 | 394/374/0 | 0.9995 | 0.9208 | 8.643 | 178.5 |
| Guard, scalar | Scripts | 328/440/0 | 1.002 | 0.9911 | 315/451/2 | 1.002 | 0.9921 | 1.039 | 1.34 |
| Guarded, scalar | Scripts | 503/265/0 | 0.9926 | 0.9163 | 505/262/1 | 0.9933 | 0.9227 | 1.102 | 1.747 |
| Guard | Scripts | 519/249/0 | 0.9708 | 1.012 | 443/325/0 | 0.994 | 1.023 | 1.102 | 1.43 |
| Guarded | Scripts | 590/178/0 | 0.963 | 0.6614 | 592/176/0 | 0.96 | 0.6622 | 1.043 | 1.452 |
| Forecast | Long scores | 66/62/0 | 0.9996 | 0.9819 | 69/59/0 | 0.9997 | 0.981 | 1.039 | 1.343 |
| Forecast | Scripts | 528/240/0 | 0.9855 | 0.7225 | 498/270/0 | 0.9867 | 0.7207 | 1.052 | 1.373 |
| Forecast | Other paths | 109/90/0 | 0.9993 | 0.9542 | 98/101/0 | 1 | 0.9548 | 1.05 | 1.462 |
| Delay | Long scores | 57/71/0 | 1.004 | 0.1172 | 56/72/0 | 1.008 | 0.1125 | 1.311 | 1.638 |
| Delay, revised | Long scores | 87/41/0 | 0.9915 | 0.9443 | 88/40/0 | 0.9908 | 0.9362 | 1.098 | 1.556 |
| Dependency first | Long scores | 40/88/0 | 1.044 | 0.1317 | 40/88/0 | 1.061 | 0.1265 | 1.334 | 1.746 |
| Dependency last | Long scores | 54/74/0 | 1.012 | 1.062 | 57/71/0 | 1.012 | 1.053 | 1.373 | 1.494 |
| Delay repeat | Misses | 52/128/0 | 1.005 | 1.005 | 62/118/0 | 1.002 | 1.004 | 1.074 | 1.684 |
| Full trial | Misses | 76/104/0 | 1.002 | 0.2454 | 79/100/1 | 1.001 | 0.2422 | 1.101 | 1.316 |
| Delay + trial | Misses | 58/122/0 | 1.006 | 0.2465 | 77/103/0 | 1.003 | 0.2432 | 1.244 | 1.772 |
| Delay + trial | Long scores | 103/25/0 | 0.9347 | 0.9045 | 108/20/0 | 0.9443 | 0.9026 | 1.025 | 1.428 |
| Delay + trial, scalar | Misses | 142/38/0 | 0.9769 | 0.9803 | 146/33/1 | 0.9758 | 0.938 | 1.029 | 1.387 |

### Separated insertions

The [group certificate](advanced-affine.md#charging-separate-openings)
was tested on 216 global score requests with one or two gap formulas.
Pairs included two or three separated runs with a length difference
up to one million bytes. Some runs used symbols absent from the shorter
string. Others shared symbols or required examining windows.
Of these 216 requests, the symbol checks settled 152 and the
window checks settled the other 64. Peak heap fell from 4,001,099
to zero bytes on this panel.

Of 40 further requests per model with decoys, scrambled runs or
competing placements, 32 were decided by the certificate and eight
continued to a full search. The candidate won 32 of 40 fresh calls
in each model. The worst fresh ratio was 1.561 on a
two-piece hit. A scrambled 512-by-2,560 pair added 230 µs on reuse
when the certificate was inconclusive.

The **Markers** row isolates counting equal marked bytes in 16-byte
blocks. That change retained zero heap use on the displacement panel.
On the subset requiring windows, each model won just 3 of 32 reused
requests. The ratios of sums were 1.052 and 1.007 for one and two
pieces respectively.

### Insertion and deletion prices

The [indel reduction](advanced-affine.md#when-only-insertions-and-deletions-matter)
was tested on 256 global score requests including unrelated strings,
unevenly distributed edits, lengths around word boundaries and
two-piece crossovers. A million-byte tight hit added 21.74 µs
fresh. Panel peak heap fell from 43,840 to 16,384 bytes. The largest
individual increase was 15,848 bytes. Reused requests making any
allocation fell from six to zero.

**Density** measures an additional decision halfway through a speculative
bidirectional search. If the two reaches cover less than a third of
the needed matches and most disjoint words are missing, the search
can switch to packed stripes. Abandoning a probe leaves the decision
to the complete solver. Peak heap stayed at 16,384 bytes. The reused
median changed by less than 0.5% and the sum fell by 28%. A loose cutoff on a
352-by-333 crossover pair cost 1.333 times as much.

### High prices with free ends

Ten input pairs with four cutoff regimes exercised the
[two-sided band](advanced-affine.md#a-two-sided-band-for-expensive-moves).
Eight pairs allowed some free overhang at each end. Two used zero
allowances. Prices included crossing gap families and individual
charges above one million. Restarting expensive searches in a rolling
band lowered peak heap from 35,946,496 to 2,331,200 bytes. The largest fresh
time loss was 357 µs on a 1,024-byte binary pair. On 80 additional
semiglobal scores the reused sum ratio was 1.018, with 12 wins.

The shift trial combined a check for pure diagonals with a 24-byte
sample for shifted matches. Peak heap fell further to 1,238,816 bytes
in that comparison. The reused sum rose 4.9% and one binary miss cost
an additional 1.78 ms. On 800 other shifted global and free-end
requests the reused sum ratio was 1.001. This trial measures the two
checks together.

### Recovery with forced gap positions

The Scripts panel used 96 pairs, both `summary` and `align`, and four
regimes per pair. It included unique scripts, alternate gap positions
and repeated or damaged copies. The
[position proof](advanced-affine.md#when-the-gap-positions-are-forced)
initially ran before a cheaper flanking-gap check. It reduced the sum
while increasing the cost of one periodic miss by a factor of 149.6.

**Reordering** isolates the change in test order. **Reordered proof** compares
the combined algorithm to the original solver. On the same EPYC 9V45
runner, a reused `summary_at_most` miss on 1,536 and 2,321 bytes cost
50 ns originally, 5,740 ns with the early proof and 49 ns after
reordering.

A similar loss remained on the scalar path. **Guard** skips the proof for
a single gap formula without a grid model when the cutoff leaves too
little for another opening. **Guarded** includes this check, the proof
and its revised order. On the EPYC 9V74 scalar run that periodic miss
cost 62 ns originally, 10,933 ns after reordering and 62 ns with the
guard. A second-copy hit still had a ratio of 1.747. In production
the guard alone had a reused sum ratio of 1.023. The combined change
reduced fresh allocating calls from 520 to 430 with the panel peak
unchanged at 2,400,672 bytes.

### Global forecasts

The [forecast](advanced-affine.md#keeping-a-complete-forecast)
comparison used a separate branch without the direct recovery above.
The 128 long score requests spanned 32,768 to one million query bytes.
The largest reused time loss was 3.47 ms on a million-byte loose
cutoff. On Scripts, peak heap fell from 2,400,672 to 936,118 bytes.
The 199 other path requests included a 2,155-by-1,153 deletion case
where exact recovery used 210,088 bytes instead of 2,642,624.
A tight hit on a 6,200-by-4,096 pair cost 1.462 times as much
on reuse. The scalar control bypasses this forecast. Its reused sum
ratios on the same three panels were 0.9975, 1.002 and 0.9966 on an
EPYC 9V74 in run 50610741946.

### Ordering the unit test

The [delayed unit test](advanced-affine.md#when-to-ask-the-unit-question)
lets a wider forecast select a weighted search before Bitfront asks
rust-edlib to rule out the cutoff. On the long scores, this changed the reused sum from
121.4 to 13.66 ms with the original rust-edlib, despite 72 of 128
individual calls slowing down. Reused peak heap fell from 32,501,952
to 106,864 bytes. Dispatch counters on fresh calls recorded rust-edlib
word operations on 27 requests before the change and none after it.
The original build used AVX2 on 19 requests and AVX-512F on one.

The **Delay, revised** row fixes both builds at rust-edlib [219f6753].
The reused sum fell from 15.36 to 14.38 ms, but a million-byte tight
miss took 99.55 µs longer. **Dependency first** and **Dependency last** change
only rust-edlib, before and after the scheduling change respectively.
Their reused sums moved in opposite directions. This is consistent with
the two changes avoiding some of the same work. In a separate Xeon 6975P-C job
in run 50611755288, the delay with revised rust-edlib had reused sum
ratios of 1.005 on Displacement and 1.004 on Indels.

### Bounded weighted trials

The [bounded trial](advanced-affine.md#finishing-a-bounded-trial)
used a separate panel of 180 global `score_at_most` misses. Twelve
patterns included dense unrelated strings, large shifts, oscillating
shifts and expensive substitutions. For $n$ in 4,096, 16,384, 65,536, 262,144 and
900,000 query bytes, take the lower extension price $e$ and let
$h=\lfloor\sqrt{2ne}\rfloor$. Test $\min(32,h)$, $\min(128,h)$ and $h$.
Twelve cutoffs coincide on the smallest pairs, giving 168 distinct
input and cutoff combinations.

Independent lower bounds exceeded each cutoff. They used length
difference, symbols absent from the other input and disjoint
32-byte query words absent from the target. For example, a gap
consuming parts of two outer words must consume all intervening
words. Its opening can be split across the two outer words, and each
inner word pays 32 extensions. The test uses the maximum of separate
bounds to avoid double counting. No exact optimum is assumed.

**Delay repeat** changes only the order of the unit test. **Full trial**
extends the bounded weighted search after this change. **Delay + trial**
measures the two together. All three comparisons fix rust-edlib at
[219f6753]. Of the 180 misses, 36 had cutoffs above 256. On these the
full trial alone gave sum ratios of 0.2443 fresh and 0.2412 reused.
On the remaining 144 they were 1.029 and 1.025.

The largest reused ratio for the full trial was 1.316.
Fresh peak heap changed from 3,968,715 to 3,657,131 bytes. No individual peak increased.
Across one measured call per miss, fresh allocation requests went
from 5,176 to 6,125 and reused requests from 38 to 30.

The scalar comparison is a negative control. With the SIMD grid
unavailable the scheduling change is inactive. Even here the
reused sum ratio was 0.938, illustrating the limits of attributing
small differences to the selected algorithm.

## Checking comparable inputs

The [group tests](../../src/affine/compute/groups/tests.rs) include
shared markers, hash collisions and ambiguous scripts. The
[indel tests](../../src/affine/grid/indel/tests.rs) exercise partial
words and failed meetings. The [band tests](../../src/affine/compute/band/tests.rs)
check endpoint order and large prices. Tests in the
[solver selector](../../src/affine/compute/adaptive.rs) cover crossover
ties, shifts and dense misses. Run these checks from the Bitfront root
on an integrated revision.

```sh
cargo +1.91.1 test --locked --release --lib --no-default-features -- \
  affine::compute::groups:: affine::grid::indel:: \
  affine::compute::band:: affine::compute::adaptive::
```

These are correctness checks. For comparable measurements use the
same generated pairs for both revisions, in both orientations.
For an optimum $d>0$, compare an unbounded call, a hit at $d$, a miss
at $d-1$ and a loose cutoff. Keep score, summary and path measurements
separate. Include failed proofs, for example by giving a gap two
possible placements in a repetitive string. Check each score and
replay each script before timing.

### Two reproducible regression cases

Use wrapping 64-bit unsigned arithmetic in both constructions.

* **Periodic miss.** Repeat the bytes 0, 1, 2, 3 to length 1,536.
  Copy this query and insert 393 bytes at offset 1,024, then 392 at
  offset 512. Start with `s = 0xa2db510cd31b6843 ^ 1536`. For each
  inserted byte set `s = 6364136223846793005 * s + 1` and take
  `(s >> 34) & 3`. At offset $i$, toggle the low bit of the first
  inserted byte if it equals query byte $i$, and of the last if it
  equals query byte $i-1$. With mismatch 3 and gap cost $2+L$,
  global `summary_at_most` must miss at 788. The two gaps cost 789.
  A cheaper script would require one gap and no substitutions, but
  matching flanks cover just 512 bytes each.
* **Binary free ends.** Start at `x = 0xab532e63f5802407`. For each
  byte apply `x ^= x << 13`, `x ^= x >> 7`, `x ^= x << 17` in order.
  Use the low bit for 1,024 query bytes followed by 1,024 target
  bytes. Allow query and target prefixes of 5 and 9 bytes and suffixes
  of 10 and 16 bytes respectively. Mismatch 131 and gap cost
  $\min(12+2L,4L)$ give score 1,552. The loose cutoff was 3,104.

[03fd679d]: https://github.com/tmokveld/bitfront/commit/03fd679d7077a72205008b93d8310e4465bb2446
[154667b7]: https://github.com/tmokveld/bitfront/commit/154667b7ce9de74274354856a0f99f0ad3b4705e
[16cf5fad]: https://github.com/tmokveld/bitfront/commit/16cf5fad1759d10808f36fdcef91ba67656c8925
[219f6753]: https://github.com/tmokveld/rust-edlib/commit/219f6753dfc51812c6019c6f881940b979e752d7
[2e7340d9]: https://github.com/tmokveld/bitfront/commit/2e7340d9f09e14f8f0813f4b3ca237e8864fad9c
[3090995a]: https://github.com/tmokveld/bitfront/commit/3090995ad34ac100021770f63766b3be44786990
[38e5d657]: https://github.com/tmokveld/bitfront/commit/38e5d657a1fd22e61203f289d2a09bad5c259281
[3b3185c4]: https://github.com/tmokveld/bitfront/commit/3b3185c4f799545e6f4ec85070d334c8e9d3c658
[45340495]: https://github.com/tmokveld/bitfront/commit/45340495cd0e65d9949507761dd589255197aa24
[4ad631e9]: https://github.com/tmokveld/bitfront/commit/4ad631e9083682f109ef751426a0deb73e78bf8b
[58d4668f]: https://github.com/tmokveld/bitfront/commit/58d4668fb9b0b7e1375a376ae65bea063ce803c7
[7abcbe47]: https://github.com/tmokveld/bitfront/commit/7abcbe47f3664209cd3a4a2232f1e878bca26342
[923f9e97]: https://github.com/tmokveld/bitfront/commit/923f9e97d9d1e8851cf6a9df240f1b3788dbe251
[ae52a3b0]: https://github.com/tmokveld/bitfront/commit/ae52a3b0531e3bbf8a43dae44c8932333fcb2173
[b534d7ee]: https://github.com/tmokveld/bitfront/commit/b534d7ee0d1f33a418c6022d48b22a94aa4e7d8b
[c5816087]: https://github.com/tmokveld/bitfront/commit/c58160873639b1eafdff05b60c0e60d58e8e6b36
[dc5d2e9b]: https://github.com/tmokveld/rust-edlib/commit/dc5d2e9b77c01c4f446ed02abbbc56a459941c73
[e9884678]: https://github.com/tmokveld/bitfront/commit/e9884678bf9c106e062108d5dada72b099f94dd2
[f95e9fbc]: https://github.com/tmokveld/bitfront/commit/f95e9fbc7b6392e564650c32351b92e09aa294fa

## Sparse history, local and free-end searches

The following comparisons use the same definitions and the original
rust-edlib [dc5d2e9b]. The local score API has no reused workspace.
The tests below exercise the corresponding cases without requiring
the timing harness.

| Change | Bitfront revisions | CPU | Run |
|---|---|---|---|
| History trial | [b534d7ee] → [ea355a3a] | EPYC 7763 | 50598098557 |
| Offset width | [ea355a3a] → [86044113] | Xeon 6973P-C | 50600844867 |
| Gap floor | [86044113] → [06dfdfac] | EPYC 9V45 | 50603267529 |
| Price table | [45340495] → [c0ba1b3c] | EPYC 9V74 | 50610927682 |
| Price table, scalar | [45340495] → [c0ba1b3c] | EPYC 7763 | 50610927682 |
| Work threshold | [cdb57389] → [c0ba1b3c] | EPYC 9V74 | 50610927682 |
| Local windows | [e9884678] → [340bddc3] | Xeon 6975P-C | 50603267529 |
| Simple scripts | [340bddc3] → [c5816087] | Xeon 6975P-C | 50603267529 |
| Both local changes | [e9884678] → [c5816087] | Xeon 6975P-C | 50603267529 |
| Required query | [154667b7] → [23d0a589] | Xeon 8573C | 50605497939 |
| Flank checks | [154667b7] → [58d4668f] | EPYC 9V74 | 50608395606 |
| Repricing | [154667b7] → [03d212ef] | EPYC 9V45 | 50609751497 |

| Change | Panel | F W/L/T | F median | F sum | R W/L/T | R median | R sum | R p95 | R max |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| History trial | Paths | 72/127/0 | 1.007 | 0.6415 | 84/115/0 | 1.002 | 0.6429 | 1.058 | 1.328 |
| Offset width | Paths | 125/74/0 | 0.997 | 0.9565 | 127/72/0 | 0.9955 | 0.9492 | 1.018 | 1.175 |
| Gap floor | Openings | 356/124/0 | 0.07115 | 0.6718 | 353/127/0 | 0.05033 | 0.6713 | 1.049 | 1.152 |
| Price table | Paths | 93/106/0 | 1.002 | 0.3465 | 94/105/0 | 1.005 | 0.3466 | 1.091 | 1.255 |
| Price table | High prices | 149/91/0 | 0.394 | 0.1978 | 146/94/0 | 0.42 | 0.1985 | 1.102 | 1.243 |
| Price table, scalar | Paths | 113/86/0 | 0.9969 | 0.7724 | 104/95/0 | 0.999 | 0.7863 | 1.057 | 1.516 |
| Price table, scalar | High prices | 174/66/0 | 0.5085 | 0.2079 | 176/64/0 | 0.4756 | 0.2094 | 1.011 | 1.602 |
| Work threshold | High prices | 135/105/0 | 0.8087 | 0.9613 | 138/102/0 | 0.791 | 0.9574 | 1.062 | 1.166 |
| Local windows | Similarity | 30/50/0 | 1.001 | 0.5773 | 36/44/0 | 1.001 | 0.5767 | 1.028 | 1.457 |
| Simple scripts | Similarity | 52/28/0 | 0.9965 | 0.9709 | 55/25/0 | 0.9957 | 0.9713 | 1.068 | 1.075 |
| Both local changes | Local score | 25/39/0 | 1.001 | 0.3544 | — | — | — | — | — |
| Both local changes | Similarity | 52/28/0 | 0.9915 | 0.5605 | 53/27/0 | 0.9895 | 0.5601 | 1.056 | 1.064 |
| Required query | Overhang | 96/8/0 | 0.06429 | 0.1089 | 94/10/0 | 0.05584 | 0.11 | 1.015 | 1.096 |
| Required query | Regions | 98/62/0 | 0.997 | 1.005 | 67/93/0 | 1.002 | 0.9987 | 1.143 | 1.351 |
| Flank checks | Flanks | 229/91/0 | 0.8933 | 0.9328 | 206/114/0 | 0.8962 | 0.9357 | 1.19 | 1.622 |
| Repricing | Penalty grid | 550/122/0 | 0.4679 | 0.4833 | 539/133/0 | 0.47 | 0.479 | 1.041 | 1.27 |
| Repricing | Dense controls | 681/39/0 | 0.4254 | 0.4181 | 695/25/0 | 0.4154 | 0.4234 | 0.8839 | 2.024 |

[03d212ef]: https://github.com/tmokveld/bitfront/commit/03d212ef26bbc8bcf49d95181d15b9fc7da33837
[06dfdfac]: https://github.com/tmokveld/bitfront/commit/06dfdfac55a37be8a058dbf001c925f79d8d5fca
[23d0a589]: https://github.com/tmokveld/bitfront/commit/23d0a589439820548f32013243a0e7ae783772f4
[340bddc3]: https://github.com/tmokveld/bitfront/commit/340bddc39c960a37b6a712398d1cdd35931d10f0
[86044113]: https://github.com/tmokveld/bitfront/commit/8604411312055dcd4d4dd9e0395acd470a7b190d
[c0ba1b3c]: https://github.com/tmokveld/bitfront/commit/c0ba1b3cfe231479004ed1328ea91cafeb975d74
[cdb57389]: https://github.com/tmokveld/bitfront/commit/cdb573890d0af2d312dc93e882f7a421f1cffdc3
[ea355a3a]: https://github.com/tmokveld/bitfront/commit/ea355a3a4b7050dbaa21116a3357b00cb897b946

### Choosing how much history to keep

The 199 path requests include large displacements, many reachable
scores and controls where a sparse trial misses.
[A tighter trial](traceback.md#bounding-sparse-history-before-recording-it)
reduced the largest live allocation total on one set of 87 requests
from 19,087,712 to 2,642,624 bytes. A different set still needed
17,969,664 bytes. [Signed target offsets](traceback.md#a-large-score-can-have-a-small-offset)
then brought the overall maximum down to 9,581,056 bytes without
changing the number of allocating requests. A workspace that has
already promoted its rows to 32 bits can retain them.

The 480 opening-price requests test [the strict gap bound](advanced-affine.md#when-only-one-gap-can-fit).
For example, set $q_i=i^2\bmod 7$ at lengths 65, 257 and 513.
Replace the two end bytes with 254 and 253 and set the mismatch
price to $X=|q|+1$. Extension costs one. At opening price $X-1$,
two opposing single-byte gaps cost exactly two substitutions.
The tests include prices on both sides of this tie, unequal lengths,
two-piece gaps crossing at seven bytes, both orientations, and
score, location, summary and path requests. The observed maximum
fell from 1,106,080 to 647,328 bytes. The median ratio of 0.05033
overstates the reduction on expensive calls. The reused sum ratio
was 0.6713.

### Switching from reaches to prefix prices

Only four of the 199 path requests switched to
[a full prefix price table](traceback.md#recovering-the-same-path-from-prefix-prices).
They use length 513 on both axes, a four-symbol alphabet, mismatch
price 31 and gaps priced by $\min(3+41k,71+24k)$. Across these four
requests the reused sum fell from 159.637 ms to 10.522 ms. Their peak
live heap fell from 9,581,056 to 676,408 bytes. Most requests retained
the original algorithm. More than half of all 199 were slower in the
production run despite the reduction in total time.

The 240 high-price requests vary the shorter length over 42, 105,
226, 377 and 514. The main construction compares independent
eight-symbol strings with a length difference of seven. It includes
one and two gap formulas, a near-copy, a mode with up to three free
query suffix bytes and dense controls.
Each pair has summary and alignment requests under four cutoff
policies. The table ran on 120 requests. Peak live heap fell from
36,972,032 to 17,969,664 bytes. Fresh allocation events fell from
12,219 to 10,307. Reused requests recorded 439 in both builds.
The work threshold row compares a switch after half the rectangle
with a switch after $1/(4p)$ of its area, where $p$ counts the gap
formulas. A table can require quadratic space. It is restricted to
eligible fixed-end sparse searches after substantial work.

The [sparse tests](../../src/affine/compute/sparse_tests.rs) compare
the emitted runs with the original traceback order. They include
the spare sentinel, the largest compact target and the first wider
one. Additional small-grid checks enumerated 1,475,375 scored pairs
and compared 15,362,873 predecessor decisions on globally optimal
paths. This is a finite check of the argument, separate from timing.

### Cropping local and free-end searches

The local panels contain 64 fixed-price score calls and 80 configurable
similarity requests. [Window selection](local-alignment.md#cropping-long-overhangs)
accounts for most of the time saved. The [simple script tests](local-alignment.md#when-simple-local-paths-are-optimal)
compare the remaining gain with the window already enabled. The fixed
panel illustrates the distinction between frequency and total cost.
Only 25 of 64 calls improved, yet the sum fell to 0.3544 of the
control. The worst time ratio was 1.273.

A [compulsory query interval](advanced-affine.md#seeding-the-compulsory-part-of-a-free-end-query)
helps when long overhangs contain few useful placements. The 104
overhang requests improved substantially. The 160 region controls
changed little in total. The 320 flank requests include tied edges,
a misleading middle match, repeated seeds and partial target limits.
Capping duplicate hits helped all 32 repeated cases relative to the
uncapped trial. This subset still took about 17% longer than the
original search. The [region tests](../../src/affine/tests/regions.rs)
include late winners beyond repeated inconclusive hits.

### Repricing and the dense fallback

[Replacing an expensive mismatch by opposing gaps](advanced-affine.md#capping-a-costly-substitution)
can change which algorithm is affordable. The penalty grid includes
672 requests below, at and above the replacement price. Some use
crossing pieces or coprime penalties. The 720 dense controls include
independent strings, shifts and matching fragments. With price
replacement alone the coprime group took 1.947 times as long in
total on reused calls. A [rolling band](../../src/affine/compute/band.rs)
remained useful after repricing. The measured version also samples
longer literal blocks when gap extensions are expensive. The samples
choose a solver. They cannot reject a score. On the dense controls
a small reused request still cost 2.024 times the original time.

Run 50609751497 also compares [the earlier band rule](https://github.com/tmokveld/bitfront/commit/7b81412005b84b1ad48167a13a0ed0f7a1c5dc34)
with [03d212ef]. The extra sampling raised the production reused sums
by 7.1% on the penalty grid and 7.7% on the dense controls (EPYC
9V45). One dense location took 4.127 times as long. The isolated
scalar ratios on EPYC 9V74 were 0.8940 and 0.4197. The latter
comparison explains keeping the filter on hosts without a SIMD
grid. The two hosts do not isolate the effect of the instruction
set. A separate rule for fast grids still needs a paired comparison.

Run these checks from the library root with Rust 1.91.1 or later.

```sh
cargo test --locked --release --lib -- \
  affine::compute::sparse_tests:: affine::tests::regions:: \
  repriced_ local::window:: unique_seeds_certify_a_gap
```

## Sharing the global score search

Which solver should first explore the [displaced diagonals](algorithm-selection.md#which-solver-should-try-the-displaced-diagonals)?
A direct call lets rust-edlib use its own narrow trial. After Bitfront
has explored a prefix of the search, the existing `GlobalProbe`
handoff can supply bounds while suppressing the automatic trial.
The [binary partition rule](certified-partitions.md#when-to-build-a-witness-index)
also changes the cost of choosing between the two solvers.

Run 50615368496 measured 2,974 fresh global score calls per build on
EPYC 9V45 runners in two rounds with the order reversed. The earlier
routing code is [e12c8a17](https://github.com/tmokveld/bitfront/commit/e12c8a17cfee1a4740c7058b351acfbb732b5075)
and the later code is [d5fb5454](https://github.com/tmokveld/bitfront/commit/d5fb5454694bb7710412bafd88d4293777117b4d).
Both use the same weighted algorithms. Each was built with the earlier
rust-edlib [dc5d2e9b] and the later [06b79ae5](https://github.com/tmokveld/rust-edlib/commit/06b79ae5f90227f4ce43e5f877a1cadc49c2e459)
in separate executables. The first two ratios change only the routing,
once with each backend. The third changes only the backend with the
later routing. All three are ratios of sums. The remaining columns
describe routing changes with the later backend, in production.

| Requests | Routing, earlier backend | Routing, later backend | Backend, later routing | Faster / slower | Median | P95 | Worst |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Original 448 | 0.9124 | 0.7935 | 0.8979 | 342 / 106 | 0.9871 | 1.054 | 1.309 |
| Structural 48 | 0.6133 | 0.1889 | 0.3116 | 42 / 6 | 0.5906 | 1.063 | 1.375 |
| Split gaps 504 | 0.9520 | 0.4423 | 0.4593 | 413 / 91 | 0.8569 | 1.272 | 2.887 |
| Refusal controls 208 | 0.5549 | 0.3691 | 0.6678 | 128 / 80 | 0.9950 | 1.020 | 1.053 |
| Skewed lengths 1,190 | 1.0090 | 0.9877 | 0.9788 | 426 / 764 | 1.0070 | 1.105 | 1.466 |
| Extension controls 576 | 0.8189 | 0.4420 | 0.5355 | 329 / 247 | 0.9915 | 1.297 | 1.490 |

The earlier backend made some direct calls expensive. One structural
miss took 71.98 times as long with the later routing. On the scalar
control the split sum rose to 1.136 with the earlier backend and fell
to 0.4805 with the later one. Routing and backend changes interact.
Even with the later backend, the production split panel's worst loose
request at lengths 67,584 and 65,536 added about 11.4 ms. Its panel
peak rose from 294,912 to 299,520 live heap bytes.

There were 780 direct displacement calls on each build with both
changes. In production 672 entered a rust-edlib wavefront. It found
220 scores and 22 misses. The other 430 continued with a different
solver. The remaining 108 direct calls used AVX-512F Myers. In the
scalar control all 780 entered the wavefront. No direct request also
ran an outer Bitfront wavefront. This checks which solver did the work
independently of clock measurements.

A separate panel illustrates a limitation. For lengths 45,270 and
44,677, distance 743 and cutoff 6,327, the earlier Bitfront front
finished in about 0.73 ms. The later delegation took about 6.43 ms.
After 5,377 wavefront reaches the broad Myers search processed
4,129,854 words. The earlier backend took almost the same time with
that routing. Peak heap rose from 20,480 to 1,453,920 bytes. A large
cutoff alone does not predict this result. On the other 294 loose
direct calls in the routing experiment, 280 improved and the sum
fell to 0.2677 of the earlier routing.

A later local comparison on an Apple M5 Pro held Bitfront fixed at
[123f7706](https://github.com/tmokveld/bitfront/commit/123f7706305409cd08cc94ee9cdf9f9214c21166)
and changed only the backend from [06b79ae5](https://github.com/tmokveld/rust-edlib/commit/06b79ae5f90227f4ce43e5f877a1cadc49c2e459)
to [efdc062b](https://github.com/tmokveld/rust-edlib/commit/efdc062b97208d39951a1936c6cba67304b6f382).
At the same 6,327 cutoff, 4,054,178 Myers word updates gave way to
two bounded trials with 136,686 total reaches. The result stayed 743.
Time fell from 3,882 to 148 µs. The four heap requests with peak live
storage of 1,486,560 bytes were unnecessary. The stack buffer remains.
Across 480 further calls the ratio of sums was 0.776. Of 98 additional
attempts, 50 restarted. A failed trial before a dense suffix took up
to 1.302 times the previous call time. The earlier x86 measurements
above use different hosts and software.

The following tests check ownership of the first trial and the
conditions for the later diagonal scan.

```sh
cargo test --locked --release --lib -- \
  bounded_displacement_has_one_probe_owner global_diagonal_after_a_one_sided_match
```

## High extension prices and a single affordable opening

### Avoiding a redundant scan

When the next fixed-end solver can already enforce
[one affordable opening](advanced-affine.md#testing-the-only-affordable-opening-first),
scanning for several gap groups can rediscover a cheap rejection.
Run 50617767476 changed only this ordering, comparing
[d5fb5454](https://github.com/tmokveld/bitfront/commit/d5fb5454694bb7710412bafd88d4293777117b4d)
with [71d42260](https://github.com/tmokveld/bitfront/commit/71d4226048d309471a636b116c6411d1330102c7).
Both used the later global backend. The production job ran on Xeon
6975P-C, the scalar job on Xeon 6973P-C. Each used two rounds.

For example, take lengths 4,506 and 1,229, mismatch cost 7 and gap
price $13+2k$. The mandatory run costs 6,567. The limit 6,579 permits
one substitution and no second opening. The optimum of 6,580 narrowly
misses. Without the SIMD grid, checking the two possible diagonals
first cut the reused time from 9.108 to 0.040 µs. The original
implementation also settled it quickly. Production already avoided the scan.
Neither ordering needed heap storage on this call.

On all 212 separate weighted controls the fresh and reused sums
changed to 0.9931 and 0.9941 of the previous schedule in production
and to 1.019 and 1.035 without the SIMD grid. On 480 opening-price
requests the scalar ratios were 0.9229 and 0.9253. A win on one
miss does not predict the total time of a mixed workload.

### A sparse start for a repriced search

Run 50618055986 compared the first integration with
[3407ba8a](https://github.com/tmokveld/bitfront/commit/3407ba8a708ffa0fddb88a181e844e22a51be02d),
changing only the [sparse start](advanced-affine.md#sparse-scores-before-a-dense-ring).
This version also uses the later global backend. Consider lengths
1,025 and 1,026 and mismatch cost 91 with gap charges $1+24k$ and
$99+25k$. Only the first charge matters for positive lengths.
Capping a substitution at 50 makes a dense ring representable.
With extension 24 the first 288 prices include at most 78 reachable
positive levels. The example has optimum 224. Four requests include
exact scoring, a tight hit, a tight miss and a loose cutoff.

| Build | Sum of four fresh calls, µs | Sum of four reused calls, µs | Maximum live heap, bytes |
| --- | ---: | ---: | ---: |
| Production, EPYC 9V74 | 501.76 → 26.12 | 411.74 → 21.66 | 68,424 → 2,752 |
| Scalar, EPYC 7763 | 1,589.82 → 24.78 | 1,481.85 → 20.11 | 68,424 → 2,752 |

An additional 864 calls use lengths 67, 283 or 911 on the query side,
one extra target byte and two alphabet sizes. They vary the gap
price, the number of shared blocks and endpoint allowances. These
controls were added after identifying the regression. They include
scores and locations. Each build used two rounds.

| Build | Fresh wins / losses | Fresh median | Fresh sum | Reused wins / losses | Reused median | Reused sum | Worst reused |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Production | 409 / 455 | 1.001 | 0.9706 | 416 / 448 | 1.001 | 0.9661 | 1.488 |
| Scalar | 303 / 561 | 1.010 | 0.9914 | 243 / 621 | 1.013 | 0.9935 | 1.548 |

Of 32 production attempts, 12 found a score and 20 exhausted the
trial's entire requested limit. An inner miss can still trigger
another search at a larger limit. The scalar build made 56 attempts.
The 24 hits and eight conclusive misses all saved time on fresh
calls. The 24 restarts all cost time, up to 1.051 times the dense
version. Their peak heap rose from 86,728 to 90,632 bytes because
the workspace can retain both representations.

One limitation remains visible against [the earlier Bitfront revision](https://github.com/tmokveld/bitfront/commit/b534d7ee0d1f33a418c6022d48b22a94aa4e7d8b). With
lengths 283 and 284, substitution cost 127, gap price $3+26k$, free
prefix allowances 1 and 2 and suffix allowances 3 and 1, the optimum
is 194. At 292, the reused score cost 169.35 µs versus 5.11 µs in
production and 608.88 µs versus 4.29 µs without the SIMD grid.
That revision restricted the sparse start to fixed endpoints. The
[later comparison](#narrow-free-edges-on-apple-silicon) checks the
extension to free ends.

The following tests cover the inclusive boundary and score scaling
across a restart.

```sh
cargo test --locked --release --lib -- \
  a_single_affordable_opening_precedes_multiple_group_checks \
  sparse_prefix_preserves_repriced_hits_misses_and_restarts \
  sparse_prefix_reserves_room_beyond_the_nearest_free_edges \
  narrow_free_edges_can_use_sparse_prices_below_the_meeting_threshold \
  free_sparse_prices_preserve_tied_ends_and_restart_at_the_original_limit
```

## Narrow free edges on Apple silicon

These comparisons use a local Apple M5 Pro and Rust 1.91.1. Each
request contributes the median of two seven-batch medians with the
arm order reversed in the second round. The
[control](https://github.com/tmokveld/bitfront/commit/123f7706305409cd08cc94ee9cdf9f9214c21166)
uses the fixed-end sparse start above. The
[first extension](https://github.com/tmokveld/bitfront/commit/fc4c1cabed7abc337295e07aeeaa9ef7635f1899)
let narrow intervals try the same sparse prefix whenever the closest
pair of diagonals could meet. On 1,152 additional requests, 144 with
a long inserted run tried that search and restarted. One fresh locate
miss took 39.5% longer. The ratio of summed times on the drift group
was 1.061 fresh and 1.062 with reuse.

A [second version](https://github.com/tmokveld/bitfront/commit/08c7ef2c3435f55d1687d30bb95b2743459c6c64)
reserved half the nominal displacement radius and used the number
of reachable prices to schedule extensions down to 16. On a separate
set of 864 requests this reduced the short-gap sum to 0.310 fresh and
0.304 with reuse. For an internal block of six bytes the fresh and
reused sums rose to 1.098 and 1.086. Some starts remained much farther
from a legal end than the closest pair suggested. The
[two-sided test](advanced-affine.md#several-free-starts-and-ends)
therefore budgets the nearest completion from both extremes.

The [implementation](https://github.com/tmokveld/bitfront/commit/62f9c3e2c117b57dc7bf33bdbfe5b219ba9594c5)
keeps the same starting row, endpoint order and full-price fallback.
The estimates apply to the repriced one-family score and location
searches. Neither two active families nor traceback takes this route.

For the 283 by 284 pair above, the endpoints allow free prefixes of
one and two bytes and free suffixes of three and one. Both the
previous scheduler and the two-sided estimate returned the following
scores at the indicated limits. Times are in µs on the M5 Pro.

| Mismatch | Gap price for length k | Limit | Score | Fresh before → after | Reused before → after | Peak live bytes before → after |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 83 | 1 + 17k | 185 | 123 | 24.68 → 1.98 | 19.77 → 1.38 | 39,220 → 2,688 |
| 127 | 3 + 26k | 292 | 194 | 58.77 → 2.45 | 49.79 → 1.75 | 89,892 → 3,584 |

The sparse searches through 136 and 292 both settled the request.
Fresh allocations fell from 222 to 19 and from 346 to 20 respectively.
All four reused calls required zero further allocations. These are
specific low-cost alignments. Large reductions on these two examples
do not imply a comparable reduction across the rest of the panel.

| Inputs | Requests | Fresh ratio of sums | Reused ratio of sums |
| --- | ---: | ---: | ---: |
| Earlier extension controls | 864 | 0.9912 | 0.9926 |
| Varying edges and prices | 1,152 | 0.9990 | 1.001 |
| Nearby inputs from the preceding set | 384 | 0.5666 | 0.5703 |
| Long inserted runs from that set | 384 | 0.9994 | 0.9995 |
| Further controls | 864 | 1.020 | 1.021 |
| Short gaps from the further controls | 288 | 0.3144 | 0.3109 |

The two-sided test removed the extra attempts on long inserted runs
and on the six-byte blocks. It retained 198 conclusive calls among
nearby inputs and 240 among the short gaps. A matching prefix followed
by an unrelated suffix remains costly. In the further controls 240 such
requests restarted and one request needed 58,624 more live heap bytes.

The initial comparison showed appreciable variation on the further
controls. With the same binaries, a separate three-round repeat gave
ratios of 0.9946 fresh and 0.9964 reused on those 864 requests. On
the six-byte blocks the repeat gave 0.9985 and 0.9959. The reused
extension-26 call still fell from 49.80 to 1.70 µs. Thus the measured
saving on this call repeated. The overall timing of the broader
workload was close to the control in both comparisons.

The 912-byte maximum input across the three sets excludes a change
from the rust-edlib retry, which needs at least 193 complete 64-byte
words. This separates the source of the dispatch changes even though
the integrated comparison also updates the dependency.

With the SIMD grid, optional backend features and compiler
vectorization disabled, the extension-26 call fell from 677.44 to
2.17 µs fresh and from 674.00 to 1.50 µs with reuse. The scalar
ratios of sums for the earlier 864 controls were 0.9934 fresh and
0.9939 reused. For the 864 further controls they were 0.9962 and
0.9965. Disabling the default features alone would still enable
the explicit SIMD dependency features.

An independent dynamic program using the original prices checked
13,188 requests with narrow free intervals. Tests compared locations
and replayed 4,638 paths. An additional run forced 399 growth failures
on paid sparse rows in this set. Scores and paths agreed after the
fallback. These exercises test the Rust implementation and its
resource handling.

## Combining the two libraries

Run 50618306979 compared all four combinations of two Bitfront and
two rust-edlib revisions. Each group ran in one job with two rounds,
one in each order. Different jobs can use different CPUs. The
registry version of rust-edlib in the original package corresponds
to [dc5d2e9b]. For these comparisons each build used a separate
source checkout and the recorded feature set.

| Arm | Bitfront | rust-edlib |
| --- | --- | --- |
| A | [b534d7ee](https://github.com/tmokveld/bitfront/commit/b534d7ee0d1f33a418c6022d48b22a94aa4e7d8b) | dc5d2e9b |
| B | b534d7ee | [06b79ae5](https://github.com/tmokveld/rust-edlib/commit/06b79ae5f90227f4ce43e5f877a1cadc49c2e459) |
| C | [8ca84ad7](https://github.com/tmokveld/bitfront/commit/8ca84ad722ab6f335b92b317d7885808bf7ac4de) | dc5d2e9b |
| D | 8ca84ad7 | 06b79ae5 |

### Global Levenshtein scores

These are ratios of summed times on an EPYC 7763 with AVX2.
Changing the backend alone (B/A) had little effect on these sums.
Changing it after Bitfront's dispatch changes (D/C) reduced the
structural sum to 0.3030. On this class of inputs, moving the
decision earlier allowed the narrow backend to do useful work.

| Requests | B/A | C/A | D/C | D/B | D/A | D/A wins / losses / ties | D/A median | D/A worst |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Original 448 | 0.9959 | 0.8498 | 0.8941 | 0.7629 | 0.7598 | 175 / 272 / 1 | 1.005 | 1.524 |
| Challenges within the 448 | 0.9930 | 0.9766 | 1.0020 | 0.9853 | 0.9784 | 49 / 67 / 0 | 1.002 | 1.277 |
| Structural 48 | 1.0000 | 0.7195 | 0.3030 | 0.2180 | 0.2180 | 42 / 6 / 0 | 0.653 | 1.376 |

The original panel took 1,021 → 776 ms in sum. Most individual
requests slowed down. The long traversals now build many separate
partition profiles. Total allocation events rose from 60,914 to
73,897, while the largest live allocation total stayed at 2,129,920
bytes. The separate 45,270 × 44,677 loose request described above
took 0.891 → 11.830 ms on this host, a factor of 13.28. A future
comparison should vary the allowed price independently of the
displacement near one gap byte per 64 input bytes.

### Weighted scores and recovery

The displacement, insertion/deletion and recovery groups ran on Xeon
8573C hosts. The long group ran on an EPYC 9V45. Each line compares
D with A within one job. A group includes the same requests in both
workspace states. The last column gives the largest live heap total
across fresh calls in each build. It excludes the input and the stack.

| Group | Calls | Fresh wins / losses | Median | Sum | Worst | Reused wins / losses | Median | Sum | Worst | Peak bytes A → D |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Displacement | 216 | 216 / 0 | 0.004058 | 0.002332 | 0.1948 | 216 / 0 | 0.004203 | 0.002341 | 0.1875 | 4,001,099 → 0 |
| Insertion/deletion | 256 | 241 / 15 | 0.3417 | 0.2906 | 1.266 | 240 / 16 | 0.3803 | 0.2955 | 1.395 | 43,840 → 16,384 |
| Long | 128 | 80 / 48 | 0.9874 | 0.1001 | 1.442 | 77 / 51 | 0.9786 | 0.09458 | 1.425 | 32,500,000 → 106,864 |
| Weighted recovery | 199 | 92 / 107 | 1.001 | 0.2089 | 1.179 | 106 / 93 | 0.9979 | 0.2130 | 1.273 | 19,087,712 → 697,830 |

On fresh calls the C/A ratios were 0.002369 for displacement, 0.2885
for insertion/deletion and 0.2089 for recovery. These gains persisted
with the older backend. Insertion/deletion allocation counts fell from
8,908 to 394, although an individual call required up to 15,848
additional bytes. For recovery the count fell from 4,313 to 4,002.
Several expensive paths accounted for most of the time saved. More
than half of fresh path calls became slightly slower.

On long weighted scores the two changes saved much of the same work.
The B/A ratio was 0.1479 and C/A was 0.09849. Both reduced the peak
to 106,864 bytes, and combining the changes gave D/C of 1.017.
Separate dense two-piece controls took 15.6% longer in sum with fresh
workspaces and 2% longer with reuse. Their peak fell from 1,345,120
to 755,296 bytes.

### Free ends and local similarity

On an EPYC 7763 the 384 free-end requests took 0.01961 of the fresh
sum and 0.01905 of the reused sum. The 40 expensive band requests
accounted for 6.089 of the 6.150 seconds saved across fresh calls.
All 40 improved. The 80 semiglobal controls took 1.003 and 1.008
times as long. The full set had 189 wins and 195 losses when fresh,
173 wins and 211 losses with reuse. Median ratios were 1.001 and
1.004 and the worst cases cost 1.432 and 1.437 times as much.
Peak live heap fell from 35,946,496 to 1,275,872 bytes. Fresh
allocation counts increased from 10,733 to 10,822.

The 160 regional similarity requests on this host took 0.5775 of
the fresh sum and 0.5755 with reuse. Their peak stayed at 571,912
bytes. A separate local group included 144 fresh and 80 reused
requests, with summed ratios of 0.4815 and 0.5381. These groups
have different mixtures of score, location and path calls.
