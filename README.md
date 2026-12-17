# Lin-Hegde Matrix Tree

The LH tree stores a sequence of n = 2^k - 1 numbers, all initially 0. It supports range Shift (add a value), range Scale (multiply by any value, including negative values and 0) and range Minimum in O(log n) time, and Init in O(1) time.

Evan Lin and Roshan Hegde wrote it for Homework 7 of the CS 225 Honors Supplement at the University of Illinois Urbana-Champaign, Spring 2024.

| File | What it is |
|---|---|
| `lh_tree.pdf` | The writeup (revised December 2026) |
| `paper/lh_tree.tex` | LaTeX source for the writeup |
| `lh_tree.py` | Standalone Python implementation |
| `test_lh_tree.py` | Tests against a brute-force list |
| `homework225.pdf` | The original April 2024 version, kept for reference |

Run the tests with `python -m pytest test_lh_tree.py`.

To rebuild the PDF, run `cd paper && latexmk -pdf lh_tree.tex && cp lh_tree.pdf ..`.

Section 7 of the writeup lists what changed from the 2024 version.
