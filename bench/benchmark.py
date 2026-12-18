"""Time LHTree against a lazy segment tree on the same random operations.

Usage: python bench/benchmark.py [n ...]
"""
import os
import random
import statistics
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lh_tree import LHTree  # noqa: E402
from segtree import LazySegTree  # noqa: E402

M = 100_000  # operations per run


def workload(n, seed=0):
    rng = random.Random(seed)
    ops = []
    for _ in range(M):
        i = rng.randrange(n)
        j = i + rng.randrange(min(n - i, 64)) if rng.random() < 0.5 else rng.randrange(i, n)
        r = rng.random()
        if r < 1 / 3:
            ops.append((0, i, j, rng.randint(-9, 9)))
        elif r < 2 / 3:
            ops.append((1, i, j, rng.choice((-1.0, 0.5, 1.5, -0.75))))
        else:
            ops.append((2, i, j, None))
    return ops


def entries(t):
    """Array entries the structure allocated (8 bytes each as C doubles)."""
    return sum(len(v) for v in vars(t).values() if isinstance(v, (list, dict)))


def run(make, n, ops):
    t0 = time.perf_counter()
    t = make(n)
    t1 = time.perf_counter()
    mem = entries(t)
    shift, scale, minimum = t.shift, t.scale, t.minimum
    out = []
    t2 = time.perf_counter()
    for k, i, j, x in ops:
        if k == 0:
            shift(i, j, x)
        elif k == 1:
            scale(i, j, x)
        else:
            out.append(minimum(i, j))
    t3 = time.perf_counter()
    return t1 - t0, t3 - t2, (mem, entries(t)), out


STRUCTS = {
    "lazy segment tree": LazySegTree,
    "LH tree": LHTree,
    "LH tree (lazy=True)": lambda n: LHTree(n, lazy=True),
}

REPS = 9


def median_ci(xs, B=2000):
    """Median and a 95% bootstrap confidence interval for it."""
    rng = random.Random(12345)
    meds = sorted(statistics.median(rng.choices(xs, k=len(xs))) for _ in range(B))
    return statistics.median(xs), meds[int(0.025 * B)], meds[int(0.975 * B)]


if __name__ == "__main__":
    sizes = [int(a) for a in sys.argv[1:]] or [1_000, 100_000, 1_000_000]
    print(f"{M:,} random operations (1/3 Shift, 1/3 Scale, 1/3 Minimum), "
          f"{sys.implementation.name} {sys.version.split()[0]}; median of {REPS} interleaved runs")
    print(f"{'n':>10}  {'structure':22} {'us/op [95% CI]':>22} {'init':>9} {'entries':>11} {'(MB at 8 B)':>11}")
    for n in sizes:
        ops = workload(n)
        times = {name: [] for name in STRUCTS}
        info, ref = {}, None
        for _ in range(REPS):
            for name, make in STRUCTS.items():  # interleave to spread out machine noise
                init, t, mem, out = run(make, n, ops)
                times[name].append(t)
                info[name] = (init, mem)
                if ref is None:
                    ref = out
                assert all(abs(a - b) <= 1e-6 * max(1, abs(b)) for a, b in zip(out, ref)), name
        for name in STRUCTS:
            t, lo, hi = median_ci(times[name])
            init, (mem0, mem1) = info[name]
            mem = max(mem0, mem1)  # lazy mode grows as it is used: report the end state
            print(f"{n:>10,}  {name:22} {t/M*1e6:7.2f} [{lo/M*1e6:5.2f},{hi/M*1e6:6.2f}] "
                  f"{init*1e3:7.1f}ms {mem:11,} {mem*8/2**20:9.1f}")
