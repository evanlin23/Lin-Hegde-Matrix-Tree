# Benchmark results: LH tree vs. lazy segment trees

All numbers below come from one machine: a 4-vCPU cloud VM (Intel Xeon @ 2.30 GHz, 48 KB L1D and 2 MB L2 per core), Ubuntu 24.04, g++ 13.3 `-O2`, CPython 3.13, PyPy 7.3.15. Unless noted otherwise, timing runs are pinned to one core with `taskset` and interleaved across structures. Each figure is a median with a 95% bootstrap confidence interval. Every structure is checked against brute force, and against the others, before it is timed.

## Summary

Compared with a lazy segment tree optimized with the same tricks, the LH tree with breadth-first record layout:
- **is faster while the tree fits in cache:** 0.89–0.97× the time for n ≤ 256,000;
- **ties beyond that:** 0.99–1.01× for n from 1 million to 16 million, and 0.99–1.02× on Library Checker's official tests;
- **uses 0.72–0.75× the memory** of the standard segment tree, provably at most 3/4.

A segment tree that folds its bottom level uses 0.50× the memory but runs 10–26% slower. Overall the LH tree is as fast as or faster than an equally optimized lazy segment tree at every size tested, on less memory than the standard one. It is not faster by a large margin anywhere outside the cache.

## Structures

| Name | What it is |
|---|---|
| ACL | `atcoder::lazy_segtree` from the AtCoder Library, the standard generic implementation |
| segment tree | AtCoder-style iterative lazy segment tree, hand-specialized: inlined pushes, read-only "walk" query that carries the tag down (or the best of three query styles, in `bench.cpp`) |
| folded seg. tree | the same, but leaves stored in pairs without tags (the LH tree's bottom-level trick) |
| LH tree (BFS layout) | this repo's structure, with node records stored breadth-first (heap order, level by level, unreachable nodes trimmed). The recommended C++ layout |
| LH tree, in-order layout | the same algorithm with records stored in in-order position, as in `lh_tree.py` |

## 1. Library Checker: Range Affine Range Sum (official tests)

`bench/library_checker/run.sh`. This runs the official problem's generators (`max_random`, `random`, seeds as in `info.toml`), with n, q up to 500,000, the range update `a_i <- b*a_i + c` and range sum queries, all mod 998244353. All solutions match the official reference on all 19 tests, and on 300–400 extra brute-force cases. Time is the data structure only, measured inside each program after reading input. 15 runs each, in rotating order.

| test | segment tree (ms) | LH, in-order (ms) | LH, BFS (ms) | in-order / seg | BFS / seg |
|---|---|---|---|---|---|
| random_00 | 170.5 [167.6, 171.5] | 176.2 [173.7, 179.0] | 168.0 [166.7, 168.7] | 1.03 | **0.99** |
| random_01 | 177.2 [175.3, 178.7] | 185.9 [185.0, 187.5] | 178.6 [175.9, 181.4] | 1.05 | 1.01 |
| max_random_00 | 217.5 [215.0, 220.9] | 234.3 [228.4, 240.3] | 221.6 [218.2, 228.4] | 1.08 | 1.02 |
| max_random_01 | 217.7 [215.6, 218.5] | 236.3 [228.0, 239.6] | 219.8 [217.5, 221.7] | 1.09 | 1.01 |
| max_random_02 | 218.4 [215.1, 220.3] | 234.0 [230.7, 238.7] | 220.6 [211.3, 221.8] | 1.07 | 1.01 |

Data-structure bytes on max tests: segment tree 8.4 MB, LH BFS 7.0 MB (0.83×), ACL 12.6 MB.

The AtCoder Library itself is about 1.85× slower than both: 406 ms on the max tests in an earlier run, against 217 ms for the specialized segment tree. That gap is generic library code versus specialized code, not the layout.

## 2. Cache-size sweep (range affine, range min)

`REPS=11 taskset -c 3 bench/bench <sizes>`. That is 2,000,000 mixed operations: a third each Shift, Scale and Minimum, half the ranges short. Values are ns per operation, and the ratios are against the segment tree.

| n | segment tree | folded seg. tree | LH, in-order | LH, BFS | in-order | BFS | LH memory |
|---|---|---|---|---|---|---|---|
| 1,000 | 155.3 [153.7, 158.0] | 195.7 | 134.3 [133.0, 135.4] | 138.9 [138.6, 142.0] | 0.86 | **0.89** | 0.73 |
| 4,000 | 186.4 [185.5, 188.0] | 231.9 | 167.6 [166.2, 168.9] | 175.4 [173.8, 177.1] | 0.90 | **0.94** | 0.73 |
| 16,000 | 215.5 [214.5, 217.8] | 262.8 | 199.8 [198.7, 203.9] | 207.8 [205.6, 211.1] | 0.93 | **0.96** | 0.73 |
| 64,000 | 262.2 [257.3, 267.5] | 299.9 | 247.6 [245.4, 252.0] | 250.7 [247.8, 252.9] | 0.94 | **0.96** | 0.73 |
| 256,000 | 346.4 [340.6, 353.8] | 387.2 | 337.8 [331.3, 345.8] | 335.4 [320.9, 343.2] | 0.97 | 0.97 | 0.73 |
| 1,000,000 | 475.4 [465.1, 504.4] | 526.8 | 502.8 [478.0, 523.6] | 478.1 [444.2, 493.8] | 1.06 | 1.01 | 0.72 |
| 4,000,000 | 702.5 [653.0, 716.7] | 772.1 | 773.0 [741.8, 800.2] | 698.9 [676.9, 712.7] | 1.10 | 0.99 | 0.72 |
| 16,000,000 | 899.8 [871.8, 906.3] | 989.4 | 968.0 [907.2, 1011.0] | 903.1 [862.9, 920.4] | 1.08 | 1.00 | 0.72 |

Bold marks sizes where the BFS layout's confidence interval lies entirely below the segment tree's. The in-order layout is slightly faster for tiny n, because its records are adjacent in memory. The BFS layout is what keeps the LH tree even with the segment tree at large n. The folded segment tree uses 0.50× the memory.

Other workloads with the in-order layout, at n = 1e3 / 1e5 / 1e6, unpinned, median of 7 (LH / best segment tree):

| workload | 1e3 | 1e5 | 1e6 |
|---|---|---|---|
| short ranges only (< 64) | 0.86 | 0.87 | 0.71 |
| long ranges only | 0.85 | 0.98 | 1.13 |
| 80% queries | 0.85 | 0.90 | 0.94 |
| 80% updates | 0.86 | 0.95 | 1.13 |
| mixed, clang++ -O2 | 0.96 | 0.99 | 1.03 |
| mixed, g++ -O3 -march=native | 0.93 | 1.01 | 1.04 |

## 3. Instruction, cache and branch counts

`python bench/cachegrind.py bench/bench 1000 256000 4000000`. This VM exposes no hardware performance counters (`perf stat` reports `<not supported>`). So these come from cachegrind, simulating a 32 KB L1D and a 32 MB last-level cache, over 200,000 mixed operations, with workload generation subtracted. Values are per operation.

| n | structure | instructions | L1D misses | LL misses | branch mispredicts |
|---|---|---|---|---|---|
| 1,000 | segment tree | 1105 | 2.98 | 0.00 | 18.2 |
| | folded seg. tree | 1571 | 0.42 | 0.00 | 26.5 |
| | LH, in-order | 785 | 1.37 | 0.00 | 18.4 |
| | LH, BFS | 832 | 1.21 | 0.00 | 18.1 |
| 256,000 | segment tree | 2172 | 42.2 | 0.98 | 27.6 |
| | folded seg. tree | 3149 | 39.0 | 0.49 | 37.3 |
| | LH, in-order | 1672 | 42.1 | 0.73 | 32.6 |
| | LH, BFS | 1754 | **28.6** | 0.72 | 32.1 |
| 4,000,000 | segment tree | 2842 | 73.3 | 29.7 | 30.7 |
| | folded seg. tree | 4000 | 63.3 | 17.9 | 41.0 |
| | LH, in-order | 2185 | 69.0 | 20.6 | 38.2 |
| | LH, BFS | 2281 | **51.0** | 19.4 | 37.7 |

The LH tree runs 19–29% fewer instructions than the segment tree. The BFS layout cuts L1D misses by about 30% against the in-order layout, to well below the segment tree's. Branch mispredictions are higher for the LH tree at large n. But section 4 shows that removing them makes it slower, not faster, so they are not what limited it.

## 4. Things that did not help

Each was implemented in `bench/bench.cpp`, checked against brute force, and timed. Run `VARIANTS=all bench/bench ...` to reproduce.

| Idea | Result | Why (likely) |
|---|---|---|
| Branch-free walks: compute direction and coverage as values, apply tags through a bit-mask select, push unconditionally | **1.11–1.33× slower** than the branchy LH tree (0.98–1.42× the segment tree's time) | Branches let the CPU guess the next node and start loading it early. Branch-free code makes each level wait for the previous load. Unconditional pushes also write every record on the path. |
| Replace the sign branch in "apply a tag to an interval" with min/max of the two endpoint images | about 1.09–1.16× slower than the branchy LH tree | The sign branch is cheaper than it looked. Computing both endpoints puts more work on the critical path. |
| Compact bottom level: nodes whose children are pseudo-children store only their 3 values (24 bytes instead of 72) | **0.48× memory**, the smallest of all, below the folded segment tree's 0.50×; but 1.26–1.45× the segment tree's time | More instructions and more mispredicted branches at the leaf level. Still slower even with branch-free leaf code. A memory-first option. |
| **Breadth-first (heap-order) record layout** | **adopted**: 1.06–1.10× → 0.99–1.01× at n ≥ 1e6 | The in-order layout spreads the top levels across the whole array, so every walk touches many cache lines and pages. Breadth-first order keeps the top levels together and hot. |

The earlier explanation in this file, that branch mispredictions caused the large-n gap, was wrong. The experiments above disproved it. The cause was memory layout.

## 5. Peak memory (RSS)

`ONLY=<structure> /usr/bin/time -f %M bench/bench 10000000`, minus a run that only generates the workload (50 MB). The LH row is the in-order layout; the BFS layout stores slightly fewer records.

| structure | peak RSS above baseline | vs segment tree |
|---|---|---|
| segment tree | 786 MB | 1.00 |
| folded seg. tree | 393 MB | 0.50 |
| LH tree | 442 MB | 0.56 |

This matches the array accounting. The bound "LH tree memory is at most 3/4 of the standard segment tree's, for every n" is proven in the paper (Section 6). The test suite checks it for every n ≤ 5000. The BFS layout stores exactly the reachable nodes, a subset of what the in-order layout stores, so the bound holds for it too.

## 6. Python

`taskset -c 3 python bench/benchmark.py 1000 100000 1000000` (and `pypy3 ...`). The Python implementation uses the in-order layout. Values are 100,000 mixed operations, median of 9 with 95% CI, in µs per operation.

| n | CPython seg | CPython LH | PyPy seg | PyPy LH |
|---|---|---|---|---|
| 1,000 | 9.42 [9.37, 9.49] | **7.76** [7.70, 7.90] | **1.67** [1.53, 2.54] | 2.76 [2.38, 3.89] |
| 100,000 | 21.61 [20.84, 23.27] | 20.10 [18.95, 21.07] | 2.84 [2.75, 3.64] | 3.50 [3.20, 3.73] |
| 1,000,000 | 31.43 [29.39, 31.99] | 31.11 [29.91, 32.29] | 5.15 [4.20, 5.33] | 5.21 [4.50, 5.62] |

On CPython, fewer bytecodes favor the LH tree at small n. On PyPy, the JIT favors the segment tree's simpler loops. Both tie at a million.

## Limitations

- **One machine.** A single cloud VM, which can't turn off frequency scaling or isolate cores. Pinning and interleaving reduce the noise, but some intervals at n ≥ 1e6 are still about ±5–10%.
- **No hardware counters, so no TLB data.** These are cachegrind's simulated counts, not measured hardware events. Cachegrind does not model the TLB, so the layout explanation is supported by the L1D miss counts and the timings, not measured directly.
- **No official judge.** The Library Checker comparison uses the official tests locally, not the judge's own machines.
- **Only one CPU.** One Intel CPU family; AMD and ARM may rank the structures differently.
