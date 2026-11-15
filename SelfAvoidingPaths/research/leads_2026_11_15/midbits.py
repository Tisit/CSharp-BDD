"""Exact middle-row vector f of the corner-to-corner path sweep (even n), and the
distribution of entry bit lengths. Question: how much smaller than (max bits x states)
is the real information content of a middle rung?"""
import sys, math
from collections import defaultdict

E, S = -1, -2  # empty plug, free end of the start segment


def half_sweep(n, rows):
    L = n  # index of the in-flight (left) plug
    cur = {tuple([E] * (n + 1)): 1}
    for r in range(rows):
        for c in range(n):
            nxt = defaultdict(int)
            right_ok = c < n - 1
            for st, v in cur.items():
                up, lf = st[c], st[L]
                if r == 0 and c == 0:
                    t = list(st); t[L] = S; nxt[tuple(t)] += v
                    t = list(st); t[0] = S; nxt[tuple(t)] += v
                    continue
                if up == E and lf == E:
                    nxt[st] += v
                    if right_ok:
                        t = list(st); t[c] = L; t[L] = c; nxt[tuple(t)] += v
                elif up != E and lf != E:
                    if up == L:
                        continue  # closes a loop
                    t = list(st); t[c] = E; t[L] = E
                    if up == S: t[lf] = S
                    elif lf == S: t[up] = S
                    else: t[up] = lf; t[lf] = up
                    nxt[tuple(t)] += v
                elif up != E:
                    nxt[st] += v  # straight down
                    if right_ok:
                        t = list(st); t[c] = E; t[L] = up
                        if up != S: t[up] = L
                        nxt[tuple(t)] += v
                else:
                    if right_ok:
                        nxt[st] += v  # straight right
                    t = list(st); t[L] = E; t[c] = lf
                    if lf != S: t[lf] = c
                    nxt[tuple(t)] += v
            cur = nxt
    return cur


def main(n):
    f = half_sweep(n, n // 2)
    N = len(f)
    bl = [(v.bit_length(), sum(1 for x in st[:n] if x != E)) for st, v in f.items()]
    mx = max(b for b, _ in bl)
    mean = sum(b for b, _ in bl) / N
    print(f"n={n} states={N} maxbits={mx} meanbits={mean:.1f} ({mean/mx:.3f} of max)")
    srt = sorted(b for b, _ in bl)
    qs = [0.01, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99]
    print("  quantiles(bits/max): " + " ".join(f"{q}:{srt[int(q*N)]/mx:.2f}" for q in qs))
    for D in (8, 12):
        full = math.ceil(mx / D)
        per_state = sum(math.ceil(max(b, 1) / D) for b, _ in bl) / N
        byk = defaultdict(int)
        cnt = defaultdict(int)
        for b, k in bl:
            byk[k] = max(byk[k], b); cnt[k] += 1
        per_k = sum(math.ceil(byk[k] / D) * cnt[k] for k in byk) / N
        print(f"  {D}-bit digits: full={full}  adaptive per state={per_state:.2f} ({per_state/full:.3f})"
              f"  static per k={per_k:.2f} ({per_k/full:.3f})")
    byk = defaultdict(list)
    for b, k in bl: byk[k].append(b)
    print("  k: states, min/mean/max bits")
    for k in sorted(byk):
        v = byk[k]
        print(f"   {k:2d}: {len(v):8d}  {min(v):3d} {sum(v)/len(v):6.1f} {max(v):3d}")


if __name__ == "__main__":
    for a in sys.argv[1:]:
        main(int(a))
