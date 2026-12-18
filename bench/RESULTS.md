# Benchmark results: LH tree vs. lazy segment trees

All numbers below come from one machine: a 4-vCPU cloud VM (Intel Xeon @ 2.30 GHz, 48 KB L1D and 2 MB L2 per core), Ubuntu 24.04, g++ 13.3 `-O2`, CPython 3.13, PyPy 7.3.15. Unless noted otherwise, timing runs are pinned to one core with `taskset` and interleaved across structures. Each figure is a median with a 95% bootstrap confidence interval. Every structure is checked against brute force, and against the others, before it is timed.

**Summary.** Against a segment tree optimized with the same tricks, the LH tree:
- is faster (by 4–12%) while the data fits in L1/L2;
- is slower (by 4–10%) once it doesn't;
- is 0–9% slower on Library Checker's official tests.

It runs 23–29% fewer instructions and has fewer cache misses, but has more branch mispredictions. It uses 0.56–0.75× the memory of the standard segment tree, and provably at most 3/4. A segment tree that folds its bottom level uses 0.50×.

## Structures

| Name | What it is |
|---|---|
| ACL | `atcoder::lazy_segtree` from the AtCoder Library, the standard generic implementation |
| segment tree | AtCoder-style iterative lazy segment tree, hand-specialized: inlined pushes, read-only "walk" query that carries the tag down (or the best of three query styles, in `bench.cpp`) |
| folded seg. tree | the same, but leaves stored in pairs without tags (the LH tree's bottom-level trick) |
| LH tree | this repo's structure: flat array of 9-number node records, loop-based walks, read-only query |

## 1. Library Checker: Range Affine Range Sum (official tests)

`bench/library_checker/run.sh`. This runs the official problem's generators (`max_random`, `random`, seeds as in `info.toml`), with n, q up to 500,000, the range update `a_i <- b*a_i + c` and range sum queries, all mod 998244353. All three solutions match the official reference on all 19 tests, and on 300 extra brute-force cases. Time is the data structure only, measured inside each program after reading input. 15 runs each, in rotating order.

| test | ACL (ms) | segment tree (ms) | LH tree (ms) | LH / segment tree | data-structure bytes (ACL / seg / LH) |
|---|---|---|---|---|---|
| random_00 | 311.9 [298.3, 320.0] | 171.7 [169.8, 175.3] | 179.2 [176.5, 179.8] | 1.04 | 12.0 / 8.0 / 5.3 MB |
| random_01 | 332.9 [327.6, 336.1] | 177.6 [176.0, 182.0] | 187.6 [185.6, 193.3] | 1.06 | 12.0 / 8.0 / 6.6 MB |
| random_02 | 164.2 [163.7, 166.3] | 99.9 [99.7, 100.7] | 99.5 [99.1, 100.3] | 1.00 | 1.5 / 1.0 / 0.8 MB |
| max_random_00 | 405.8 [393.6, 412.4] | 216.7 [213.5, 222.5] | 235.8 [230.2, 239.9] | 1.09 | 12.0 / 8.0 / 6.8 MB |
| max_random_01 | 406.2 [390.4, 412.3] | 217.7 [211.7, 221.4] | 235.8 [229.8, 240.2] | 1.08 | 12.0 / 8.0 / 6.8 MB |
| max_random_02 | 405.1 [395.0, 417.8] | 217.8 [212.3, 220.9] | 234.7 [229.7, 240.9] | 1.08 | 12.0 / 8.0 / 6.8 MB |

- **Versus ACL:** the LH tree takes about 0.57× ACL's time, but so does the hand-specialized segment tree (0.53–0.61×). The gap is generic library code versus specialized code, not the layout.
- **Versus the specialized segment tree:** the LH tree is 0–9% slower, and the confidence intervals separate on the max tests.
- **Memory:** the LH tree stores the least: 0.57× ACL and 0.85× the specialized segment tree. Peak RSS (60 vs 61 vs 69 MB on max tests) is dominated by input buffers.

## 2. Cache-size sweep (range affine, range min)

`taskset -c 3 bench/bench <sizes>` with `REPS=9`. That is 2,000,000 mixed operations: a third each Shift, Scale and Minimum, half the ranges short. Values are ns per operation.

| n | data size (seg) | segment tree | folded seg. tree | LH tree | LH / seg (time) | LH / seg (memory) |
|---|---|---|---|---|---|---|
| 1,000 | 48 KB | 154.5 [154.0, 157.5] | 198.9 [196.6, 201.0] | 136.5 [134.2, 138.0] | **0.88** | 0.74 |
| 4,000 | 0.2 MB | 188.5 [185.2, 191.4] | 232.2 [231.2, 234.8] | 169.0 [166.6, 170.6] | **0.90** | 0.74 |
| 16,000 | 0.8 MB | 214.7 [214.5, 215.2] | 261.8 [260.3, 266.2] | 199.3 [197.2, 201.1] | **0.93** | 0.74 |
| 64,000 | 3 MB | 264.4 [262.7, 267.7] | 298.2 [297.4, 300.6] | 247.7 [245.4, 252.5] | **0.94** | 0.74 |
| 256,000 | 12 MB | 371.4 [364.9, 375.7] | 394.8 [391.3, 400.9] | 357.4 [355.7, 361.6] | **0.96** | 0.74 |
| 1,000,000 | 48 MB | 533.4 [508.3, 565.5] | 577.9 [545.6, 608.2] | 552.1 [528.5, 607.7] | 1.04 | 0.73 |
| 4,000,000 | 192 MB | 697.7 [666.8, 708.1] | 773.8 [714.7, 792.1] | 756.1 [719.5, 783.0] | 1.08 | 0.73 |
| 16,000,000 | 768 MB | 850.1 [774.0, 894.3] | 969.3 [955.3, 999.4] | 939.1 [922.0, 974.3] | 1.10 | 0.73 |

The crossover is between 256,000 and 1,000,000 values. Bold marks sizes where the LH tree's confidence interval lies entirely below the segment tree's.

Other workloads at n = 1e3 / 1e5 / 1e6, unpinned, median of 7 (LH / best segment tree):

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
| | folded seg. tree | 1571 | 0.40 | 0.00 | 26.8 |
| | LH tree | **785** | 1.35 | 0.00 | 18.5 |
| 256,000 | segment tree | 2172 | 42.2 | 0.98 | 27.6 |
| | folded seg. tree | 3149 | 38.9 | 0.49 | 37.5 |
| | LH tree | **1672** | 42.1 | 0.73 | 32.6 |
| 4,000,000 | segment tree | 2842 | 73.3 | 29.7 | **30.7** |
| | folded seg. tree | 4000 | 63.2 | 17.9 | 41.2 |
| | LH tree | **2185** | 69.0 | 20.6 | 38.3 |

The LH tree always runs the fewest instructions (23–29% fewer than the segment tree) and has fewer last-level misses. But it mispredicts more branches once n is large (38 vs 31 per operation at 4M). At roughly 15–20 cycles each, the extra ~7.5 mispredicts come to about 50 ns per operation. That matches the measured gap of about 60 ns at 4M. The likely cause is the three-way, data-dependent branch at each level of the LH tree's walks. That is a possible target for further work, for example branch-free walks.

## 4. Peak memory (RSS)

`ONLY=<structure> /usr/bin/time -f %M bench/bench 10000000`, minus a run that only generates the workload (50 MB):

| structure | peak RSS above baseline | vs segment tree |
|---|---|---|
| segment tree | 786 MB | 1.00 |
| folded seg. tree | 393 MB | 0.50 |
| LH tree | 442 MB | 0.56 |

This matches the array accounting. The bound "LH tree memory is at most 3/4 of the standard segment tree's, for every n" is proven in the paper (Section 6). The test suite checks it for every n ≤ 5000.

## 5. Python

`taskset -c 3 python bench/benchmark.py 1000 100000 1000000` (and `pypy3 ...`). Values are 100,000 mixed operations, median of 9 with 95% CI, in µs per operation.

| n | CPython seg | CPython LH | PyPy seg | PyPy LH |
|---|---|---|---|---|
| 1,000 | 9.42 [9.37, 9.49] | **7.76** [7.70, 7.90] | **1.67** [1.53, 2.54] | 2.76 [2.38, 3.89] |
| 100,000 | 21.61 [20.84, 23.27] | 20.10 [18.95, 21.07] | 2.84 [2.75, 3.64] | 3.50 [3.20, 3.73] |
| 1,000,000 | 31.43 [29.39, 31.99] | 31.11 [29.91, 32.29] | 5.15 [4.20, 5.33] | 5.21 [4.50, 5.62] |

On CPython, fewer bytecodes favor the LH tree at small n. On PyPy, the JIT favors the segment tree's simpler loops. Both tie at a million.

## Limitations

- **One machine.** A single cloud VM, which can't turn off frequency scaling or isolate cores. Pinning and interleaving reduce the noise, but some intervals at n ≥ 1e6 are still about ±10%.
- **No hardware counters.** These are cachegrind's simulated counts, not measured hardware events. Real caches and branch predictors differ from cachegrind's models.
- **No official judge.** The Library Checker comparison uses the official tests locally, not the judge's own machines.
- **Only one CPU.** One Intel CPU family; AMD and ARM may rank the two structures differently.
