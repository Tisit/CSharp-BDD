"""Replica of ResidueLadder.Simulate (DenseCounter.Ladder.cs) to compare constant sets with the n=22 test-box logs."""
OLD = dict(load=0.15, pre=0.28, steal=0.06, dump=0.18, b2=0.015, b1=0.22)
NEW = dict(load=0.21, pre=0.33, steal=0.04, dump=0.26, b2=0.021, b1=0.32)


def simulate(rungs, req, c, *, runs, last, join, trow, S, rd, wr, cores, verify=0):
    t, prev, ready, pref = 0.0, 0.0, 1, False
    parts = dict(sweep=0.0, load=0.0, dump=0.0, build=0.0, verify=0.0)
    for i in range(1, runs + 1):
        if ready > 1:
            j = req[ready] - 1
            if pref and ready < last:
                steal = c["steal"] * j * trow
                prep = max(j * S / rd + S / wr, steal * cores)
                x = max(S / rd, c["pre"] * trow) + steal + max(0, prep - prev)
            else:
                x = max(j * S / rd, c["load"] * j * trow)
            parts["load"] += x
            pref = True
        sweep = (last - ready + join) * trow
        parts["sweep"] += sweep
        prev = sweep
        for k in rungs:
            if k > ready and i <= req[k]:
                parts["dump"] += max(S / wr, c["dump"] * trow)
        for k in rungs:
            if req[k] == i and k > ready:
                j = req[k] - 1
                parts["build"] += max((c["b2"] * j * j + c["b1"] * j) * trow, (j + 1) * S / rd + (j - 1) * S / wr)
                ready = k
                pref = False
    parts["verify"] = verify * (last - 1 + join) * trow
    return sum(parts.values()), parts


if __name__ == "__main__":
    base = dict(runs=30, last=11, trow=10.8, S=729055547 * 1.5 / 1e9, rd=2.5, wr=2.13, cores=4)
    # measured from the logs (auto / r4811): totals, and phase sums read off parse.py's table
    cases = [("auto 4,7,11", [4, 7, 11], {4: 6, 7: 10, 11: 16}, 2798.8),
             ("given 4,8,11", [4, 8, 11], {4: 6, 8: 12, 11: 16}, 2857.5),
             ("plain", [], {}, 3987.8)]
    for label, cset, join, ver in [("old constants, as logged by the planner", OLD, 1.5, 0),
                                   ("new constants, uncached join 1.48 rows, + 2 verify runs", NEW, 1.48, 2),
                                   ("new constants, cached join 0.95 rows, + 2 verify runs", NEW, 0.95, 2)]:
        print(label)
        plain = None
        for name, rungs, req, actual in reversed(cases):
            t, p = simulate(rungs, req, cset, join=join, verify=ver, **base)
            if not rungs: plain = t
            print(f"  {name:13s} model {t:7.0f}s ({t/plain:.3f} of plain)  measured {actual:7.1f}s ({actual/3987.8:.3f})  "
                  + " ".join(f"{k}={v:.0f}" for k, v in p.items()))
