"""Replays the planner's --exact-join model (ResidueLadder.Simulate/ExactCost) against recorded campaigns."""
import math
from fit import NEW as C, simulate

M = [1, 2, 8, 42, 262, 1828, 13820, 110954, 933458, 8152860, 73424650, 678390116]


def required(n, k):
    order, c = [4096], 4095
    while len(order) < 60:
        if all(math.gcd(c, m) == 1 for m in order[1:]): order.append(c)
        c -= 2
    p = j = 1
    need, j = 1 << (math.ceil(0.78 * n * (k - 1)) + 2), 0
    while p < need: p *= order[j]; j += 1
    return j + 1, math.prod(order[:j])


def campaign(n, states, trow, lower, rd, wr, cores, disk=False, old=False):
    mid, S = n // 2, states * 1.5 / 1e9
    rungs = [*lower, mid]
    req = {k: required(n, k)[0] for k in rungs}
    joinrows = (0.048 if n <= 22 else 0.075) * (n - 2)
    t, _ = simulate(rungs, req, C, runs=req[mid], last=mid, join=joinrows, trow=trow, S=S, rd=rd, wr=wr, cores=cores)
    j, prod = req[mid] - 1, required(n, mid)[1]
    bits = (prod - 1).bit_length(); L = (bits + 63) // 64
    pps = sum(math.comb(n, k) / 2 * M[k // 2] for k in range(1, n + 1, 2)) / states
    if old:     # scalar kernel and regrouped copy (before 2026-12-21)
        join = (3.0 * L * pps / (n - 1) + 0.5) * trow
        load, read, g = 0.16 * j * L * trow, j * S / rd, states * (4 + (bits + 7) // 8) / 1e9
        e = max(read + g / wr, load * 1.4) + max(join, g / rd) if disk else max(read, load) + join
        return t, e, j * S + (g if disk else 0)
    join = (0.6 * ((bits + 47) // 48) * pps / (n - 1) + 0.5) * trow
    return t, max(j * S / rd, 0.12 * j * L * trow + join), j * S


if __name__ == "__main__":
    dev, box = dict(rd=2.5, wr=2.0, cores=6), dict(rd=2.5, wr=2.13, cores=4)
    for name, a, kw, meas, mexact in [
        ("box n=16 rung 3,8", (16, 1503944, .111, [3]), box, 3.6, .19),
        ("box n=18 rungs 3,9", (18, 11667851, .25, [3]), box, 18.7, 1.08),
        ("box n=24 rungs 4,7,12", (24, 5850674704, 100., [4, 7]), box, 0, 0)]:
        t, e, gb = campaign(*a, **kw)
        print(f"{name:28s} model {t+e:8.1f} s (exact join {e:7.1f}), measured {meas} ({mexact}), end-of-campaign disk {gb:.1f} GB")
    print("before 2026-12-21:")
    for name, a, kw, meas, mexact in [
        ("box n=18 rungs 3,9 RAM", (18, 11667851, .237, [3]), box, 17.9, 1.4),
        ("box n=18 rungs 3,9 disk", (18, 11667851, .237, [3]), {**box, "disk": True}, 18.3, 1.8),
        ("dev n=20 rungs 5,10 RAM", (20, 91695540, .322, [5]), dev, 70.7, 6.3),
        ("dev n=20 rungs 3,6,10 RAM", (20, 91695540, .322, [3, 6]), dev, 61.4, 6.3),
        ("dev n=20 rungs 3,6,10 disk", (20, 91695540, .322, [3, 6]), {**dev, "disk": True}, 69.6, 9.0),
        ("box n=24 rungs 4,7,12 disk", (24, 5850674704, 100., [4, 7]), {**box, "disk": True}, 0, 0)]:
        t, e, gb = campaign(*a, **kw, old=True)
        print(f"{name:28s} model {t+e:8.1f} s (exact join {e:7.1f}), measured {meas} ({mexact}), end-of-campaign disk {gb:.1f} GB")
