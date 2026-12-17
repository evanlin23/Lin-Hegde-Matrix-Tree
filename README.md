# Lin-Hegde Matrix Tree

The LH tree stores a sequence of n numbers (any n), all initially 0. It supports range Shift (add a value), range Scale (multiply by any value, including negative values and 0) and range Minimum/Maximum in O(log n) time. Init is O(1) with `lazy=True`.

Evan Lin and Roshan Hegde wrote it for Homework 7 of the CS 225 Honors Supplement at the University of Illinois Urbana-Champaign, Spring 2024, before we knew about segment trees. It turns out to be a lazy segment tree with an in-order layout. In pure Python it is about 10-20% faster than a comparable lazy segment tree for small and medium n, about the same at n = 10^6, and uses 25% less array memory.

| File | What it is |
|---|---|
| `lh_tree.pdf` | The writeup (revised December 2026) |
| `paper/lh_tree.tex` | LaTeX source for the writeup |
| `lh_tree.py` | Standalone Python implementation |
| `test_lh_tree.py` | Tests against a brute-force list |
| `bench/` | Benchmark against a lazy segment tree |
| `homework225.pdf` | The original April 2024 version, kept for reference |

```python
from lh_tree import LHTree
t = LHTree(10)
t.shift(2, 7, 5)        # add 5 to positions 2..7 (inclusive)
t.scale(4, 9, -2)       # multiply positions 4..9 by -2
t.minimum(0, 9)         # -10
```

- Tests: `python -m pytest test_lh_tree.py`
- Benchmark: `python bench/benchmark.py`
- PDF: `cd paper && latexmk -pdf lh_tree.tex && cp lh_tree.pdf ..`
