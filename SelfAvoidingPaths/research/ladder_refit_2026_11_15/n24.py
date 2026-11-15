"""n=24 --crt --bits 12 --mitm --ladder: the planner's choice and prediction, old vs refitted constants.
Replays ResidueLadder.PlanNow/Simulate (DenseCounter.Ladder.cs) including the disk-budget check."""
import math
from itertools import combinations
from fit import OLD, NEW

N, RUNS, CHECKS, LAST = 24, 36, 2, 12
S = 5_850_000_000 * 1.5 / 1e9          # GB per rung file (5.85e9 states, 12-bit)


def moduli(count):
    out, c = [4096], 4095
    while len(out) < count:
        if all(math.gcd(c, m) == 1 for m in out[1:]):
            out.append(c)
        c -= 2
    return out


ORDER = moduli(RUNS + 8)


def required(k):
    need, p, j = 1 << (math.ceil(0.78 * N * (k - 1)) + 2), 1, 0
    while p < need:
        p *= ORDER[j]; j += 1
    return j + 1


def simulate(rungs, c, join, checks, trow, rd, wr, cores):
    req = {k: required(k) for k in rungs}
    t, peak, prev, ready, pref = checks * (LAST - 1 + join) * trow, 0.0, 0.0, 1, False
    for i in range(1, RUNS + 1):
        if ready > 1:
            j = req[ready] - 1
            if pref and ready < LAST:
                steal = c["steal"] * j * trow
                prep = max(j * S / rd + S / wr, steal * cores)
                t += max(S / rd, c["pre"] * trow) + steal + max(0, prep - prev)
            else:
                t += max(j * S / rd, c["load"] * j * trow)
            pref = True
        sweep = (LAST - ready + join) * trow
        t += sweep; prev = sweep
        files = 0
        for k in rungs:
            if k > ready:
                if i <= req[k]: t += max(S / wr, c["dump"] * trow)
                files += min(i, req[k])
        peak = max(peak, (files + (req[ready] - 1 + 2 if ready > 1 else 0)) * S)
        for k in rungs:
            if req[k] == i and k > ready:
                j = req[k] - 1
                t += max((c["b2"] * j * j + c["b1"] * j) * trow, (j + 1) * S / rd + (j - 1) * S / wr)
                ready, pref = k, False
    return t, peak


def best(c, join, checks, budget, **m):
    plain = (RUNS + checks) * (LAST - 1 + join) * m["trow"]
    cands = [k for k in range(2, LAST + 1) if required(k) < RUNS]
    bt, br, bp = plain, (), 0.0
    for r in range(1, 4):
        for rungs in combinations(cands, r):
            t, peak = simulate(rungs, c, join, checks, **m)
            if peak <= budget and t < bt * 0.99: bt, br, bp = t, rungs, peak
    return plain, bt, br, bp


if __name__ == "__main__":
    print("residues needed per rung row:", {k: required(k) for k in range(2, LAST + 1)})
    machines = [("test box, NVMe 2.5/2.13 GB/s, row 100 s", dict(trow=100.0, rd=2.5, wr=2.13, cores=4)),
                ("dev box, SATA 0.5/0.5 GB/s, row 26 s", dict(trow=26.0, rd=0.5, wr=0.5, cores=6)),
                ("dev box, NVMe 2.5/2.0 GB/s (assumed), row 26 s", dict(trow=26.0, rd=2.5, wr=2.0, cores=6))]
    for name, m in machines:
        print(name)
        for budget in (90, 133, 400):
            for label, c, join, checks in (("old", OLD, 0.075 * 22, 0), ("new", NEW, 0.075 * 22, CHECKS)):
                plain, t, rungs, peak = best(c, join, checks, budget, **m)
                print(f"  budget {budget:3d} GB  {label}: rungs {str(rungs):12s} {t/3600:6.2f} h vs plain {plain/3600:6.2f} h"
                      f" = {t/plain:.2f}x, peak disk {peak:5.0f} GB")
