# Lin-Hegde Matrix Tree

The LH tree stores a sequence of n numbers (any n), all initially 0. It supports range Shift (add a value), range Scale (multiply by any value, including negative values and 0) and range Minimum/Maximum in O(log n) time. Init is O(1) with `lazy=True`.

Evan Lin and Roshan Hegde wrote it for Homework 7 of the CS 225 Honors Supplement at the University of Illinois Urbana-Champaign, Spring 2024, before we knew about segment trees. It turns out to be a lazy segment tree with an in-order layout.

In a fair comparison against an equally optimized lazy segment tree (C++, pinned, with confidence intervals), the LH tree with breadth-first node layout is 3–11% faster while it fits in cache, and ties beyond that. That holds both on our own range-min benchmark and on Library Checker's official Range Affine Range Sum tests. It provably uses at most 3/4 of the standard segment tree's memory. A segment tree that folds its bottom level uses less memory (but runs slower), so the LH tree is a competitive variant, not a better structure. See Section 6 of the PDF and `bench/RESULTS.md`.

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
