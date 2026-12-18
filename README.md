# Lin-Hegde Matrix Tree

The LH tree stores a sequence of n numbers (any n), all initially 0. It supports range Shift (add a value), range Scale (multiply by any value, including negative values and 0) and range Minimum/Maximum in O(log n) time. Init is O(1) with `lazy=True`.

Evan Lin and Roshan Hegde wrote it for Homework 7 of the CS 225 Honors Supplement at the University of Illinois Urbana-Champaign, Spring 2024, before we knew about segment trees. It turns out to be a lazy segment tree with an in-order layout.

In a fair comparison against an equally optimized lazy segment tree (C++, pinned, with confidence intervals, on one Intel cloud VM), the LH tree with breadth-first node layout is 3–11% faster while it fits in cache, and ties beyond that. Other CPUs may rank them differently. That holds both on our own range-min benchmark and on Library Checker's official Range Affine Range Sum tests. It provably uses at most 3/4 of the standard segment tree's memory. A segment tree that folds its bottom level uses less memory (but runs slower), so the LH tree is a competitive variant, not a better structure. See Section 6 of the PDF and `bench/RESULTS.md`.

| File | What it is |
|---|---|
| `lh_tree.pdf` | The writeup (revised December 2026) |
| `paper/lh_tree.tex` | LaTeX source for the writeup |
| `lh_tree.py` | Standalone Python implementation |
| `test_lh_tree.py` | Tests against a brute-force list |
| `bench/` | Fair benchmarks against lazy segment trees: C++ (`bench.cpp`), Python (`benchmark.py`), Library Checker's official tests (`library_checker/run.sh`), cachegrind counts. All results are in `bench/RESULTS.md` |
| `homework225.pdf` | The original April 2024 version, kept for reference |

```python
from lh_tree import LHTree
t = LHTree(10)
t.shift(2, 7, 5)        # add 5 to positions 2..7 (inclusive)
t.scale(4, 9, -2)       # multiply positions 4..9 by -2
t.minimum(0, 9)         # -10
```

- Tests: `python -m pytest test_lh_tree.py`
- Benchmarks: `python bench/benchmark.py` (also runs under `pypy3`), and
  `g++ -O2 -std=c++17 -o bench/bench bench/bench.cpp && bench/bench` (`MIX=short|long|queries|updates` for other workloads)
- PDF: `cd paper && latexmk -pdf lh_tree.tex && cp lh_tree.pdf ..`

## Running the benchmarks on a Mac

Everything runs on macOS (Intel or Apple silicon). On a Mac, `g++` is Apple clang; everything here also builds cleanly with clang.

Commands are grouped below without inline comments, so they paste cleanly into zsh, the macOS default shell. zsh doesn't treat `#` as a comment at the prompt unless you run `setopt interactivecomments`.

Tools, once. `xcode-select` installs clang and git; PyPy is optional:

```sh
xcode-select --install
brew install pypy3.10
```

Get the code. The checkout is needed until the PR is merged:

```sh
git clone https://github.com/evanlin23/Lin-Hegde-Matrix-Tree.git
cd Lin-Hegde-Matrix-Tree
git checkout fix/lh-tree-writeup
```

Correctness, then the C++ benchmark. Homebrew's Python refuses system-wide `pip install`, so pytest goes in a virtual environment. The benchmark checks correctness first, then times sizes from in-cache to far beyond. `MIX` can be `short`, `long`, `queries` or `updates`, and `VARIANTS=all` adds the experiments that lost:

```sh
python3 -m venv .venv
source .venv/bin/activate
pip install pytest
python -m pytest test_lh_tree.py
g++ -O2 -std=c++17 -o bench/bench bench/bench.cpp
REPS=11 bench/bench 1000 4000 16000 64000 256000 1000000 4000000 16000000
MIX=short bench/bench 1000 100000 1000000
VARIANTS=all bench/bench 1000 1000000
```

Library Checker's official tests (fetches the generators and ACL, verifies, times), then Python:

```sh
bench/library_checker/run.sh
python3 bench/benchmark.py
pypy3 bench/benchmark.py
```

Peak memory of one structure (macOS reports bytes):

```sh
ONLY=lhe /usr/bin/time -l bench/bench 10000000 2>&1 | grep "maximum resident"
ONLY=seg /usr/bin/time -l bench/bench 10000000 2>&1 | grep "maximum resident"
```

Notes for a fair run on a Mac:
- **Keep the machine quiet.** macOS has no way to pin a process to one core (no `taskset`), so the scripts just skip pinning. Plug in power, turn off Low Power Mode, and close other apps. The benchmarks interleave the structures, so background noise hits them all equally.
- **Compare the ratios, not the raw times.** The "LH / segment tree" column is what to compare against `bench/RESULTS.md`; absolute times depend on the machine.
- **Cache and branch counts.** `bench/cachegrind.py` needs valgrind, which doesn't run on Apple silicon; skip it. For real hardware counters, Xcode's Instruments has a CPU Counters template you can attach to `bench/bench`.
- **The PDF (optional).** Install `brew install --cask mactex-no-gui`, then run `cd paper && latexmk -pdf lh_tree.tex`.
