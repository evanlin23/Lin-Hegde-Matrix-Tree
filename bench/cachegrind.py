"""Instruction, cache-miss and branch-mispredict counts per operation, using
cachegrind (works without hardware counters, e.g. in VMs).
Usage: python bench/cachegrind.py <path to compiled bench.cpp> n [n ...]
Simulates a 32 KB L1D and a 32 MB last-level cache, and subtracts a run that
only generates the workload (ONLY=none)."""
import subprocess, re, sys
OPS = 200000
BIN = sys.argv[1]
def run(only, n):
    r = subprocess.run(["valgrind", "--tool=cachegrind", "--cache-sim=yes", "--branch-sim=yes",
                        "--D1=32768,8,64", "--I1=32768,8,64", "--LL=33554432,16,64",
                        "--cachegrind-out-file=/dev/null", BIN, str(n)],
                       env={"ONLY": only, "OPS": str(OPS), "PATH": "/usr/bin:/bin"},
                       capture_output=True, text=True)
    def g(label):
        m = re.search(label + r"\s+([\d,]+)", r.stderr)
        return int(m.group(1).replace(",", ""))
    return dict(Ir=g(r"I\s+refs:"), D1=g(r"D1  misses:"), LL=g(r"LLd misses:"),
                Bm=g(r"Mispredicts:"))
print(f"cachegrind, {OPS} mixed ops, simulated 32 KB L1D and 32 MB LL; per operation, workload generation subtracted")
print(f"{'n':>9} {'structure':10} {'instr':>8} {'L1D miss':>9} {'LL miss':>8} {'br mispred':>11}")
for n in map(int, sys.argv[2:]):
    base = run("none", n)
    for s in ["seg", "fold", "lh", "lhe"]:
        x = run(s, n)
        d = {k: (x[k] - base[k]) / OPS for k in x}
        print(f"{n:>9} {s:10} {d['Ir']:8.0f} {d['D1']:9.2f} {d['LL']:8.2f} {d['Bm']:11.2f}", flush=True)
