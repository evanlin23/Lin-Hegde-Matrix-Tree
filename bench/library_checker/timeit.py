"""Time the three solutions on the given tests: rotating order, pinned to one
core, REPS runs each. Reports the median data-structure time (measured inside
each program) with a 95% bootstrap CI, wall time, peak RSS and structure bytes.
Run from the directory holding the binaries; see run.sh. Works on Linux and macOS."""
import os, subprocess, sys, statistics, random, re
tests = sys.argv[1:]
progs = ["acl_sum", "seg_sum", "lh_sum"]
REPS = int(os.environ.get("REPS", "15"))
res = {(t, p): [] for t in tests for p in progs}

# Linux: pin to one core (taskset) and use GNU time. macOS: no pinning exists, and
# /usr/bin/time -l reports peak RSS in bytes.
if sys.platform == "darwin":
    CMD = ["/usr/bin/time", "-l"]
    def wall_rss(err):
        wall = float(re.search(r"([\d.]+) real", err).group(1))
        rss = int(re.search(r"(\d+)\s+maximum resident set size", err).group(1)) // 1024
        return wall, rss
else:
    CMD = ["taskset", "-c", os.environ.get("CPU", "2"), "/usr/bin/time", "-f", "TIME %e %M"]
    def wall_rss(err):
        wall, rss = re.search(r"TIME ([\d.]+) (\d+)", err).groups()
        return float(wall), int(rss)
for rep in range(REPS):
    for t in tests:
        order = progs[rep % 3:] + progs[:rep % 3]   # rotate order
        for p in order:
            r = subprocess.run(CMD + [f"./{p}"], stdin=open(t), stdout=subprocess.DEVNULL,
                               stderr=subprocess.PIPE, text=True)
            ds = float(re.search(r"ds_ms ([\d.]+)", r.stderr).group(1))
            mb = int(re.search(r"bytes (\d+)", r.stderr).group(1))
            wall, rss = wall_rss(r.stderr)
            res[(t, p)].append((ds, wall, rss, mb))

def ci(xs, B=4000):
    rng = random.Random(1); meds = sorted(statistics.median(rng.choices(xs, k=len(xs))) for _ in range(B))
    return meds[int(.025 * B)], meds[int(.975 * B)]

print(f"{'test':22} {'solution':8} {'DS ms (median, 95% CI)':>28} {'wall s':>7} {'peak RSS':>9} {'DS bytes':>10}")
for t in tests:
    meds = {}
    for p in progs:
        xs = res[(t, p)]; ds = [x[0] for x in xs]
        lo, hi = ci(ds); meds[p] = statistics.median(ds)
        print(f"{t.split('/')[-1]:22} {p[:-4]:8} {meds[p]:10.1f} [{lo:7.1f}, {hi:7.1f}] "
              f"{statistics.median(x[1] for x in xs):7.2f} {statistics.median(x[2] for x in xs)/1024:7.1f}MB {xs[0][3]/2**20:8.1f}MB")
    print(f"{'':22} LH/ACL {meds['lh_sum']/meds['acl_sum']:.2f}   LH/seg {meds['lh_sum']/meds['seg_sum']:.2f}   seg/ACL {meds['seg_sum']/meds['acl_sum']:.2f}")
