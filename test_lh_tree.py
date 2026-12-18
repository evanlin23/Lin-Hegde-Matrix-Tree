"""Tests for lh_tree.py. Run with: python -m pytest test_lh_tree.py"""
import random
from fractions import Fraction as F

import os
import sys

import pytest

from lh_tree import LHTree

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "bench"))
from segtree import LazySegTree  # noqa: E402  (benchmark baseline, tested here too)

SIZES = [2 ** k - 1 for k in range(1, 8)] + [2, 4, 5, 10, 33, 100]  # 2^k - 1 and others
MODES = {"dense": lambda n: LHTree(n), "lazy": lambda n: LHTree(n, lazy=True),
         "segtree": LazySegTree}


class Brute:
    def __init__(self, n):
        self.v = [0] * n

    def shift(self, i, j, d):
        self.v[i:j + 1] = [x + d for x in self.v[i:j + 1]]

    def scale(self, i, j, a):
        self.v[i:j + 1] = [x * a for x in self.v[i:j + 1]]

    def minimum(self, i, j):
        return min(self.v[i:j + 1])

    def maximum(self, i, j):
        return max(self.v[i:j + 1])


def random_range(rng, n):
    i = rng.randrange(n)
    if rng.random() < 0.3:
        return i, i  # single-element range
    return i, rng.randrange(i, n)


ALPHAS = {
    "positive": [2, 3, F(1, 2)],
    "negative": [-1, -2, F(-1, 3), 2],
    "zero": [0, 0, 2, -1],
}


@pytest.mark.parametrize("mode", list(MODES))
@pytest.mark.parametrize("n", SIZES)
@pytest.mark.parametrize("alphas", list(ALPHAS), ids=list(ALPHAS))
def test_random_against_brute_force(mode, n, alphas):
    rng = random.Random(f"{n}-{alphas}")
    for _ in range(40):
        t, b = MODES[mode](n), Brute(n)
        for _ in range(40):
            i, j = random_range(rng, n)
            op = rng.random()
            if op < 0.35:
                d = rng.randint(-9, 9)
                t.shift(i, j, d)
                b.shift(i, j, d)
            elif op < 0.6:
                a = rng.choice(ALPHAS[alphas])
                t.scale(i, j, a)
                b.scale(i, j, a)
            else:
                assert t.minimum(i, j) == b.minimum(i, j)
                assert t.maximum(i, j) == b.maximum(i, j)
        assert [t.minimum(p, p) for p in range(n)] == b.v
        assert t.minimum(0, n - 1) == min(b.v)


@pytest.mark.parametrize("lazy", [False, True])
@pytest.mark.parametrize("n", [1, 2, 3, 6, 7, 12, 15, 31])
def test_every_range_after_random_ops(n, lazy):
    rng = random.Random(n)
    t, b = LHTree(n, lazy=lazy), Brute(n)
    for _ in range(30):
        i, j = random_range(rng, n)
        if rng.random() < 0.5:
            d = rng.randint(-5, 5)
            t.shift(i, j, d)
            b.shift(i, j, d)
        else:
            a = rng.choice([-2, -1, 0, 2, 3])
            t.scale(i, j, a)
            b.scale(i, j, a)
        for x in range(n):
            for y in range(x, n):
                assert t.minimum(x, y) == b.minimum(x, y)
                assert t.maximum(x, y) == b.maximum(x, y)


# Each failing case found in the original PDF code (ranges inclusive).
REGRESSIONS = [
    ("A1 fix-up skipped on one-sided descent", 15, [("S", 13, 13, -2)], (0, 14), -2),
    ("A2 stale min under a subtree tag", 15, [("S", 0, 7, 5)], (0, 3), 5),
    ("A3 negative scale under a subtree tag", 15, [("S", 2, 2, 4), ("C", 0, 7, -1)], (0, 3), -4),
    ("A4 shift ignored ancestor scale", 7, [("C", 3, 6, 3), ("S", 5, 5, -1)], (5, 5), -1),
    ("A5 float rounding", 3, [("S", 2, 2, -4), ("C", 1, 2, 3), ("S", 2, 2, 5)], (2, 2), -7),
    ("A6 alpha = 0", 3, [("C", 0, 2, 0)], (0, 2), 0),
    ("A6b shift after alpha = 0", 7, [("S", 0, 6, 4), ("C", 0, 6, 0), ("S", 2, 4, 3)], (0, 6), 0),
    ("A7 n = 1 shift", 1, [("S", 0, 0, 1)], (0, 0), 1),
    ("A7b n = 1 scale then shift", 1, [("S", 0, 0, 3), ("C", 0, 0, -2), ("S", 0, 0, 1)], (0, 0), -5),
]


@pytest.mark.parametrize("lazy", [False, True])
@pytest.mark.parametrize("name,n,ops,q,expected", REGRESSIONS, ids=[r[0] for r in REGRESSIONS])
def test_regressions(name, n, ops, q, expected, lazy):
    t = LHTree(n, lazy=lazy)
    for kind, i, j, x in ops:
        (t.shift if kind == "S" else t.scale)(i, j, x)
    got = t.minimum(*q)
    assert got == expected and type(got) is int


def test_lazy_init_is_constant_time():
    # A8: lazy Init stores nothing, however large n is; updates store O(log n).
    n = 10 ** 18
    t = LHTree(n, lazy=True)
    assert all(len(arr) == 0 for arr in (t.AL, t.BL, t.V, t.AR, t.BR, t.LL, t.LH, t.RL, t.RH))
    t.shift(5, n // 2, 7)
    assert t.minimum(0, n - 1) == 0
    assert t.minimum(5, 5) == 7 and t.maximum(0, n - 1) == 7
    assert len(t.V) <= 2 * n.bit_length()


@pytest.mark.parametrize("n", [2 ** k - 1 for k in range(2, 13)] + [5, 100, 1000])
def test_visits_are_logarithmic(n):
    # Lemma: an update enters at most 2H + 1 real nodes, H = log2(N+1) - 2,
    # where N >= n is the padded size. Queries follow the same paths.
    t = LHTree(n)
    bound = 2 * ((t.N + 1).bit_length() - 3) + 1
    rng = random.Random(n)
    worst = 0
    for _ in range(300):
        i, j = random_range(rng, n)
        r = rng.random()
        if r < 0.5:
            t.shift(i, j, 1)
        else:
            t.scale(i, j, -1)
        worst = max(worst, t.visits)
    assert worst <= bound


@pytest.mark.parametrize("n", [0, -3, 2.0])
def test_bad_size(n):
    with pytest.raises(ValueError):
        LHTree(n)


@pytest.mark.parametrize("i,j", [(-1, 0), (2, 1), (0, 7)])
def test_bad_range(i, j):
    with pytest.raises(IndexError):
        LHTree(7).minimum(i, j)


def _entries(t):
    return sum(len(v) for v in vars(t).values() if isinstance(v, (list, dict)))


def test_memory_at_most_three_quarters_of_segment_tree():
    # Theorem (paper, Section 6): with s the smallest power of two >= n, the
    # standard lazy segment tree stores 6s numbers and the LH tree at most
    # 9(s/2 + 1). Check it for every n up to 5000 and around large powers of 2.
    sizes = list(range(1, 5001)) + [2 ** k + d for k in range(13, 21) for d in (-1, 0, 1)]
    for n in sizes:
        lh, seg = _entries(LHTree(n)), _entries(LazySegTree(n))
        s = 1 << max(1, (n - 1).bit_length())
        assert seg == 6 * s
        assert lh <= 9 * (s // 2 + 1), n
        if n >= 8:
            assert lh <= 0.75 * seg + 9, n
