# Benchmark results

The benchmarks use one thread and the [WFA2-lib fork at `24748ec`](https://github.com/tmokveld/WFA2-lib/commit/24748eca999013d464e36e9e29e15596dafa8f3a) via [rust-wfa2 at `83d1b29`](https://github.com/tmokveld/rust-wfa2/tree/83d1b29cd06f8a7f8051b316d95ab0c5de7af073), with WFA2 heuristics disabled.

The runners check scores and replay paths before timing. Ratios divide the other library's median time by Bitfront's, so **above 1× favors Bitfront**. Each ratio compares libraries on the same machine.

## ARM64 and AVX-512

The [cross-platform benchmark](../tools/align-bench/README.md#arm64-and-avx-512-figures) uses identical inputs on an Apple M5 Pro and an AMD EPYC 9654P. Both runs use Rust 1.99.1 with native CPU optimizations for Rust and WFA2. The runner reports median times over nine rounds and measures peak live heap in a separate process. Both ratios use the fastest competing method for that workload. Heap includes indexes, working buffers and results, but excludes inputs and stack space.

### Sassy: one best hit

Find one best forward match per record within `k` edits, including the edit path. Half the records contain a planted match. The three 128 bp cases use the same records with different cutoffs. Each case compares Bitfront with the faster of `search` and `search_texts` from [Sassy 0.3.1](https://crates.io/crates/sassy/0.3.1).

### Sassy2: multiple patterns

Sassy2 is the `search_encoded_patterns` engine in the same release. Both libraries compile the panel once and return paths at local minima on both strands. One scan covers 16,777,216 bases of GRCh38. Each larger panel includes all the patterns from the smaller panels.

### WFA2-lib: global affine alignment

Return the score and path for each of four seeded pairs per length. Matches are free, mismatches cost 2 and gaps of length `n` cost `5 + n`. At each length, compare Bitfront with the faster of Singletrack and BiWFA.

## Levenshtein

The pairwise tables below use four fixed-seed DNA pairs per workload. Edit rates describe changes to the template. Path timings include creating and dropping the result.

These [Levenshtein results](../tools/align-bench/README.md) used 30 Criterion samples per engine on ARM64. Bitfront's Myers fallback and the direct comparison both used the portable kernel from [rust-edlib 0.7.1](https://crates.io/crates/rust-edlib/0.7.1). WFA2 used `MemoryHigh`.

Times are in **ns/pair**. Ratios in parentheses use unrounded times. For the 1,024 bp targets, the extra 768 bases follow the template for global and prefix, precede it for suffix, and split evenly between both ends for infix.

### Score only

| Search | Template bp | Query bp | Target bp | Edits | Distance | Bitfront | rust-edlib | WFA2 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Global | 64 | 64 | 64 | 0% | 0 | 4 | 4 (1.04×) | 30 (7.10×) |
| Global | 1000 | 1001–1006 | 1000 | 5% | 48–49 | 1446 | 4920 (3.40×) | 2243 (1.55×) |
| Global | 10000 | 9996–10030 | 10000 | 10% | 938–966 | 126357 | 162009 (1.28×) | 553891 (4.38×) |
| Global | 256 | 253–261 | 1024 | 5% | 765–771 | 930 | 2025 (2.18×) | 127796 (137.43×) |
| Prefix | 256 | 253–261 | 1024 | 5% | 12–13 | 191 | 1511 (7.93×) | 397 (2.09×) |
| Suffix | 256 | 253–261 | 1024 | 5% | 12–13 | 204 | 1553 (7.60×) | 14020 (68.61×) |
| Infix | 256 | 253–261 | 1024 | 5% | 12–13 | 742 | 5027 (6.78×) | 13721 (18.49×) |

### Score + path

| Search | Template bp | Query bp | Target bp | Edits | Distance | Bitfront | rust-edlib | WFA2 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Global | 64 | 64 | 64 | 0% | 0 | 17 | 17 (1.04×) | 57 (3.46×) |
| Global | 1000 | 1001–1006 | 1000 | 5% | 48–49 | 2263 | 10037 (4.44×) | 2773 (1.23×) |
| Global | 10000 | 9996–10030 | 10000 | 10% | 938–966 | 345144 | 394714 (1.14×) | 580365 (1.68×) |
| Global | 256 | 253–261 | 1024 | 5% | 765–771 | 3804 | 3740 (0.98×) | 130949 (34.43×) |
| Prefix | 256 | 253–261 | 1024 | 5% | 12–13 | 324 | 4481 (13.81×) | 1894 (5.84×) |
| Suffix | 256 | 253–261 | 1024 | 5% | 12–13 | 343 | 4521 (13.16×) | 15744 (45.84×) |
| Infix | 256 | 253–261 | 1024 | 5% | 12–13 | 1091 | 9048 (8.29×) | 15416 (14.13×) |

<details>
<summary>Cutoff hits and misses (ns/pair)</summary>

Replacing 32 bases of each 256 bp query with `N` gives an exact distance of 32. All four pairs hit at 32 and miss at 31. The global target is 256 bp. The other targets are 1,024 bp.

| Search | Cutoff | Task | Bitfront | rust-edlib | WFA2 |
|---|---|---|---:|---:|---:|
| Global | 32 | Score | 615 | 475 (0.77×) | 1132 (1.84×) |
| Global | 32 | Path | 773 | 2643 (3.42×) | 1310 (1.70×) |
| Global | 31 | Score | 586 | 475 (0.81×) | 1087 (1.85×) |
| Global | 31 | Path | 522 | 1228 (2.35×) | 1001 (1.92×) |
| Prefix | 32 | Score | 931 | 1426 (1.53×) | 1686 (1.81×) |
| Prefix | 32 | Path | 1137 | 4086 (3.59×) | 3237 (2.85×) |
| Prefix | 31 | Score | 890 | 1415 (1.59×) | 1629 (1.83×) |
| Prefix | 31 | Path | 895 | 1523 (1.70×) | 1580 (1.76×) |
| Suffix | 32 | Score | 940 | 1486 (1.58×) | 34456 (36.67×) |
| Suffix | 32 | Path | 1117 | 4318 (3.87×) | 36375 (32.56×) |
| Suffix | 31 | Score | 891 | 1466 (1.64×) | 33768 (37.88×) |
| Suffix | 31 | Path | 883 | 1526 (1.73×) | 34010 (38.54×) |
| Infix | 32 | Score | 395 | 4558 (11.53×) | 34054 (86.16×) |
| Infix | 32 | Path | 1535 | 9089 (5.92×) | 36095 (23.52×) |
| Infix | 31 | Score | 397 | 4471 (11.27×) | 33691 (84.94×) |
| Infix | 31 | Path | 397 | 4477 (11.29×) | 34000 (85.71×) |

</details>

## Affine

The [affine benchmark](../tools/align-bench/README.md#affine-searches) reuses aligners and rotates execution order over nine rounds. Both libraries use native CPU optimizations. Matches are free.

| Model | Mismatch | Gap of length `n` |
|---|---:|---|
| Affine | 2 | `5 + n` |
| Two-piece | 4 | `min(6 + 2n, 24 + n)` |

For each workload, the comparison uses the faster validated WFA2 mode: High or BiWFA for `score`, Singletrack or BiWFA for `align`. The pinned fork supports BiWFA with free ends. The table shows the **median WFA2 / Bitfront ratio** across the workloads in each group, giving each workload equal weight.

| Workloads | Model | Score only | Score + path |
|---|---|---:|---:|
| 15 short | Affine | 2.83× | 2.75× |
| 15 short | Two-piece | 4.75× | 4.65× |
| 9 long | Affine | 1.65× | 2.25× |
| 9 long | Two-piece | 2.20× | 2.40× |

Bitfront was faster in 95 of the 96 comparisons. WFA2 High scored the 93 bp affine workload in 1,119 ns/pair versus 1,238 for Bitfront. Bitfront used less peak heap than either WFA2 mode in all 36 long-read comparisons.

### Long reads: score + path

The runner measures **ms/pair** and **peak live heap in MiB** in separate processes. Heap includes aligner storage and returned paths, but excludes the inputs. Bitfront can split a long traceback into smaller pieces that share storage, so peak heap can drop as the input grows.

**Global alignment, 1% edits**

| Template | Model | Bitfront ms | Singletrack ms | BiWFA ms | Bitfront MiB | Singletrack MiB | BiWFA MiB |
|---|---|---:|---:|---:|---:|---:|---:|
| 10 kb | Affine | 0.083 | 0.178 | 0.261 | 0.26 | 4.33 | 12.77 |
| 10 kb | Two-piece | 0.180 | 0.433 | 2.092 | 0.55 | 8.41 | 16.85 |
| 20 kb | Affine | 0.301 | 0.704 | 0.996 | 0.98 | 8.64 | 13.08 |
| 20 kb | Two-piece | 0.676 | 1.830 | 6.940 | 2.00 | 24.97 | 17.16 |
| 50 kb | Affine | 2.087 | 4.689 | 5.750 | 12.16 | 37.90 | 13.94 |
| 50 kb | Two-piece | 7.025 | 12.080 | 29.492 | 1.86 | 74.65 | 26.29 |
| 100 kb | Affine | 10.481 | 19.350 | 22.310 | 1.67 | 112.50 | 15.43 |
| 100 kb | Two-piece | 27.589 | 47.733 | 92.436 | 4.16 | 217.61 | 36.00 |

**10 kb templates, 5% edits**

Prefix, suffix and infix targets include 512 extra bases in total. The four-free-end case adds 32 bases on each side of the template and allows up to 64 free bases at each end of both inputs.

| Mode | Model | Bitfront ms | Singletrack ms | BiWFA ms | Bitfront MiB | Singletrack MiB | BiWFA MiB |
|---|---|---:|---:|---:|---:|---:|---:|
| Global | Affine | 2.076 | 3.688 | 4.897 | 6.29 | 30.85 | 12.72 |
| Global | Two-piece | 4.666 | 10.659 | 26.708 | 0.99 | 53.37 | 20.99 |
| Prefix | Affine | 2.879 | 5.326 | 21.885 | 0.56 | 28.87 | 12.74 |
| Prefix | Two-piece | 7.432 | 14.694 | 114.267 | 1.13 | 53.38 | 25.09 |
| Suffix | Affine | 4.590 | 30.148 | 22.750 | 0.78 | 102.28 | 12.74 |
| Suffix | Two-piece | 9.685 | 58.748 | 127.174 | 1.26 | 155.34 | 41.41 |
| Infix | Affine | 5.398 | 30.193 | 54.297 | 0.76 | 102.28 | 12.74 |
| Infix | Two-piece | 13.389 | 58.549 | 387.964 | 1.21 | 155.34 | 33.25 |
| Four free ends | Affine | 1.868 | 5.698 | 5.304 | 5.07 | 29.79 | 12.72 |
| Four free ends | Two-piece | 5.258 | 14.546 | 28.025 | 1.23 | 53.37 | 20.99 |

<details>
<summary>Long reads: score only (ms/pair and peak heap in MiB)</summary>

These runs use the same pairs without traceback. WFA2 uses `MemoryHigh` or BiWFA.

**Global alignment, 1% edits**

| Template | Model | Bitfront ms | High ms | BiWFA ms | Bitfront MiB | High MiB | BiWFA MiB |
|---|---|---:|---:|---:|---:|---:|---:|
| 10 kb | Affine | 0.082 | 0.170 | 0.153 | 0.02 | 4.13 | 12.45 |
| 10 kb | Two-piece | 0.180 | 0.491 | 1.107 | 0.07 | 4.15 | 12.48 |
| 20 kb | Affine | 0.284 | 0.659 | 0.469 | 0.02 | 4.17 | 12.56 |
| 20 kb | Two-piece | 0.670 | 1.906 | 2.759 | 0.13 | 8.30 | 12.60 |
| 50 kb | Affine | 2.079 | 4.518 | 2.686 | 0.15 | 4.32 | 12.88 |
| 50 kb | Two-piece | 6.168 | 11.874 | 10.768 | 0.53 | 12.55 | 21.13 |
| 100 kb | Affine | 9.218 | 19.130 | 10.859 | 0.31 | 4.53 | 13.39 |
| 100 kb | Two-piece | 25.836 | 47.993 | 34.169 | 1.06 | 25.12 | 29.87 |

**10 kb templates, 5% edits**

| Mode | Model | Bitfront ms | High ms | BiWFA ms | Bitfront MiB | High MiB | BiWFA MiB |
|---|---|---:|---:|---:|---:|---:|---:|
| Global | Affine | 1.630 | 3.638 | 2.160 | 0.15 | 4.19 | 12.50 |
| Global | Two-piece | 4.533 | 10.894 | 9.970 | 0.52 | 12.43 | 20.76 |
| Prefix | Affine | 2.735 | 5.522 | 15.103 | 0.12 | 4.19 | 12.50 |
| Prefix | Two-piece | 7.243 | 14.165 | 78.595 | 0.56 | 12.43 | 24.83 |
| Suffix | Affine | 3.560 | 29.943 | 15.180 | 0.12 | 4.19 | 12.50 |
| Suffix | Two-piece | 9.186 | 59.446 | 81.832 | 0.56 | 12.43 | 24.83 |
| Infix | Affine | 4.327 | 29.966 | 42.722 | 0.17 | 4.19 | 12.50 |
| Infix | Two-piece | 11.372 | 59.161 | 323.193 | 0.67 | 12.43 | 28.91 |
| Four free ends | Affine | 1.812 | 5.522 | 2.372 | 0.15 | 4.19 | 12.50 |
| Four free ends | Two-piece | 5.032 | 14.602 | 10.539 | 0.81 | 12.43 | 20.76 |

</details>

<details>
<summary>Short alignments: all four Bitfront results and WFA2 comparisons (ns/pair)</summary>

The first four timing columns are Bitfront methods. WFA2 score uses High unless marked **B** for BiWFA. Singletrack was the fastest validated WFA2 path in every row. For two-piece infix with a 19 bp or 21 bp gap, BiWFA returned the right score but its CIGAR failed replay, so only Singletrack qualified for the path comparison. WFA2 ratios compare equivalent results: `score` or `align`, not `locate` or `summary`.

| Workload | Model | `score` | `locate` | `summary` | `align` | WFA2 score | WFA2 path |
|---|---|---:|---:|---:|---:|---:|---:|
| Global, 64 bp, 1% | Affine | 97 | 99 | 44 | 57 | 110 (1.13×) | 136 (2.39×) |
| Global, 64 bp, 1% | Two-piece | 35 | 37 | 46 | 59 | 134 (3.83×) | 159 (2.69×) |
| Global, 93 bp, 4% | Affine | 1238 | 1267 | 806 | 852 | 1119 (0.90×) | 1109 (1.30×) |
| Global, 93 bp, 4% | Two-piece | 493 | 501 | 541 | 578 | 1293 (2.62×) | 1261 (2.18×) |
| Global, 128 bp, 5% | Affine | 1666 | 1674 | 1287 | 1343 | 1831 (1.10×) | 1789 (1.33×) |
| Global, 128 bp, 5% | Two-piece | 792 | 773 | 811 | 892 | 2984 (3.77×) | 2900 (3.25×) |
| Global, 512 bp, 20% | Affine | 44742 | 44289 | 59737 | 61268 | 82313 (1.84×) | 83099 (1.36×) |
| Global, 512 bp, 20% | Two-piece | 132229 | 128927 | 189031 | 190511 | 280490 (2.12×) | 256688 (1.35×) |
| Global, 96 bp deletion | Affine | 5486 | 5428 | 5833 | 5784 | 15513 (2.83×) B | 15934 (2.75×) |
| Global, 96 bp deletion | Two-piece | 11092 | 11041 | 10640 | 11064 | 28906 (2.61×) | 27556 (2.49×) |
| Prefix, 128 bp, 5% | Affine | 1222 | 1216 | 1244 | 1316 | 2092 (1.71×) | 2295 (1.74×) |
| Prefix, 128 bp, 5% | Two-piece | 1247 | 1248 | 1268 | 1334 | 3171 (2.54×) | 3449 (2.59×) |
| Suffix, 128 bp, 5% | Affine | 1246 | 1253 | 5656 | 5646 | 19188 (15.40×) B | 33341 (5.91×) |
| Suffix, 128 bp, 5% | Two-piece | 1268 | 1268 | 2793 | 2774 | 44148 (34.82×) B | 46328 (16.70×) |
| Infix, 128 bp, 5% | Affine | 8353 | 9730 | 8342 | 8348 | 31617 (3.79×) | 32893 (3.94×) |
| Infix, 128 bp, 5% | Two-piece | 3264 | 4247 | 3214 | 3280 | 46591 (14.27×) | 45758 (13.95×) |
| Infix, 64 bp, one edit | Affine | 472 | 573 | 499 | 520 | 15063 (31.91×) | 15944 (30.66×) |
| Infix, 64 bp, one edit | Two-piece | 459 | 552 | 487 | 506 | 11037 (24.05×) | 12466 (24.64×) |
| Four free ends, 256 bp, 5% | Affine | 4462 | 7945 | 4744 | 4772 | 7759 (1.74×) | 8012 (1.68×) |
| Four free ends, 256 bp, 5% | Two-piece | 13540 | 15915 | 8838 | 8865 | 15189 (1.12×) | 14672 (1.66×) |
| Infix, two copies | Affine | 1546 | 1904 | 2052 | 2083 | 91037 (58.89×) | 94188 (45.22×) |
| Infix, two copies | Two-piece | 1398 | 1698 | 1735 | 1796 | 70432 (50.38×) | 75042 (41.78×) |
| Infix, two copies + 21 bp gap | Affine | 5576 | 6670 | 8287 | 8342 | 267677 (48.01×) | 265229 (31.79×) |
| Infix, two copies + 21 bp gap | Two-piece | 9600 | 11571 | 15324 | 15202 | 450344 (46.91×) | 447261 (29.42×) |
| Infix, repeat with `N` | Affine | 55 | 56 | 60 | 166 | 19820 (360.36×) | 20417 (122.99×) |
| Infix, repeat with `N` | Two-piece | 58 | 60 | 61 | 170 | 37180 (641.03×) | 36081 (212.24×) |
| Infix, repeat with DNA edits | Affine | 9443 | 9856 | 9391 | 9447 | 19975 (2.12×) | 20375 (2.16×) |
| Infix, repeat with DNA edits | Two-piece | 7800 | 8196 | 7813 | 7978 | 37016 (4.75×) | 37102 (4.65×) |
| Infix, 19 bp gap | Affine | 4094 | 5011 | 4186 | 4075 | 25311 (6.18×) | 26146 (6.42×) |
| Infix, 19 bp gap | Two-piece | 3962 | 5768 | 4074 | 4066 | 48581 (12.26×) | 46831 (11.52×) |

The short workloads extend the [seeded benchmark inputs](../tools/align-bench/src/workload.rs). Lengths refer to the template. The 93 bp case uses the held-out seeds.

- The 96 bp deletion adds 32 copies of `CAG` to the middle of a 512 bp target after 1% edits to the query.
- The 128 bp prefix, suffix and infix cases use 1,024 bp targets. The 64 bp infix case uses a 4,096 bp target. Four free ends allows 16 bp per end against a 280 bp target.
- The two-copy cases put the same sequence 17 bp from each end of the target. One uses a 256 bp template with 1% query edits in 8,448 bp. The other adds seven copies of `CAG` to the middle of each 768 bp copy in 8,960 bp.
- Both repeats use an 8 bp motif, a 256 bp query and a 1,024 bp target. Eight query bases change to `N` or to another DNA base. When `N` is absent from the target, Bitfront can prove the substitution cost is optimal without a full search.
- The 19 bp gap splits a 192 bp template between two 384 bp flanks. At 19 bases, `24 + n` first beats `6 + 2n`.

</details>

<details>
<summary>Affine infix cutoffs: misses and hits (ns/pair)</summary>

Each `_at_most` call uses a cutoff one cost unit below, exactly at or one above that pair's optimum. Only the first misses. The WFA2 resource limit does not provide the same inclusive cost test.

| Workload | Model | Cutoff | `score` | `locate` | `summary` | `align` |
|---|---|---|---:|---:|---:|---:|
| Infix, 128 bp, 5% | Affine | below | 7638 | 7684 | 7458 | 7452 |
| Infix, 128 bp, 5% | Affine | at | 7649 | 8910 | 7626 | 7769 |
| Infix, 128 bp, 5% | Affine | above | 7660 | 8881 | 7633 | 7679 |
| Infix, 128 bp, 5% | Two-piece | below | 2427 | 2410 | 2441 | 2434 |
| Infix, 128 bp, 5% | Two-piece | at | 2499 | 3554 | 2561 | 2651 |
| Infix, 128 bp, 5% | Two-piece | above | 3162 | 4249 | 3219 | 3340 |
| Infix, repeat with `N` | Affine | below | 52 | 51 | 51 | 54 |
| Infix, repeat with `N` | Affine | at | 56 | 57 | 58 | 165 |
| Infix, repeat with `N` | Affine | above | 56 | 54 | 56 | 164 |
| Infix, repeat with `N` | Two-piece | below | 54 | 54 | 54 | 55 |
| Infix, repeat with `N` | Two-piece | at | 59 | 58 | 59 | 167 |
| Infix, repeat with `N` | Two-piece | above | 59 | 57 | 58 | 168 |
| Infix, 19 bp gap | Affine | below | 1528 | 1532 | 1480 | 1522 |
| Infix, 19 bp gap | Affine | at | 3507 | 4478 | 3527 | 3572 |
| Infix, 19 bp gap | Affine | above | 3468 | 4387 | 3551 | 3515 |
| Infix, 19 bp gap | Two-piece | below | 1420 | 1411 | 1361 | 1383 |
| Infix, 19 bp gap | Two-piece | at | 2454 | 4198 | 2597 | 2635 |
| Infix, 19 bp gap | Two-piece | above | 2601 | 4345 | 2683 | 2695 |

</details>
