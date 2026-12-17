"""Tests for lh_tree.py. Run with: python -m pytest test_lh_tree.py"""
import random
from fractions import Fraction as F

import pytest

from lh_tree import LHTree

SIZES = [2 ** k - 1 for k in range(1, 8)]  # 1, 3, 7, ..., 127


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


@pytest.mark.parametrize("n", SIZES)
@pytest.mark.parametrize("alphas", list(ALPHAS), ids=list(ALPHAS))
def test_random_against_brute_force(n, alphas):
    rng = random.Random(f"{n}-{alphas}")
    for _ in range(60):
        t, b = LHTree(n), Brute(n)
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
        assert t.values() == b.v
        assert t.minimum(0, n - 1) == min(b.v)
        assert t.maximum(0, n - 1) == max(b.v)


@pytest.mark.parametrize("n", SIZES[:5])
def test_every_range_after_random_ops(n):
    rng = random.Random(n)
    t, b = LHTree(n), Brute(n)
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


@pytest.mark.parametrize("name,n,ops,q,expected", REGRESSIONS, ids=[r[0] for r in REGRESSIONS])
def test_regressions(name, n, ops, q, expected):
    t = LHTree(n)
    for kind, i, j, x in ops:
        (t.shift if kind == "S" else t.scale)(i, j, x)
    got = t.minimum(*q)
    assert got == expected and type(got) is int


def test_init_is_constant_time():
    # A8: Init creates only the root, however large n is.
    t = LHTree(2 ** 60 - 1)
    assert t.root.left is None and t.root.right is None
    t.shift(5, 2 ** 59, 7)
    assert t.minimum(0, 2 ** 60 - 2) == 0
    assert t.minimum(5, 5) == 7 and t.maximum(0, 2 ** 60 - 2) == 7


@pytest.mark.parametrize("n", [2 ** k - 1 for k in range(2, 13)])
def test_visits_are_logarithmic(n):
    # Lemma: any operation enters at most 2H + 1 real nodes, H = log2(n+1) - 2.
    bound = 2 * ((n + 1).bit_length() - 3) + 1
    rng = random.Random(n)
    t = LHTree(n)
    worst = 0
    for _ in range(300):
        i, j = random_range(rng, n)
        r = rng.random()
        if r < 0.4:
            t.shift(i, j, 1)
        elif r < 0.7:
            t.scale(i, j, -1)
        else:
            t.minimum(i, j)
        worst = max(worst, t.visits)
    assert worst <= bound


@pytest.mark.parametrize("n", [0, 2, 4, 6, 8])
def test_bad_size(n):
    with pytest.raises(ValueError):
        LHTree(n)


@pytest.mark.parametrize("i,j", [(-1, 0), (2, 1), (0, 7)])
def test_bad_range(i, j):
    with pytest.raises(IndexError):
        LHTree(7).minimum(i, j)
