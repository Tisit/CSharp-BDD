"""Exact small-n checks of the leads:
  1. odd-n mitm with a straight cut:  a(2m+1) = f_{m+1}^T J rot(f_m)
  2. A271507 from the same middle vector: b(n) = f^T J f (flip, no reversal)
  3. two-ended (mirror-symmetric) row order: same row-boundary vector, state counts
  4. mirror sectors: f+-Rf, entry sizes; a+-b
"""
import sys
from collections import defaultdict

E, S = -1, -2
A007764 = [0, 1, 2, 12, 184, 8512, 1262816, 575780564, 789360053252, 3266598486981642,
           41044208702632496804, 1568758030464750013214100, 182413291514248049241470885236,
           64528039343270018963357185158482118]
A271507 = [0, 1, 2, 11, 178, 8590, 1246850, 550254085, 741333619848, 3046540983075504,
           38141694646516492843, 1453908228148524205711098, 168707605740228097581729005751,
           59588304533380500951726150179910606]


def vertex(cur, ins, outs, start=False):
    nxt = defaultdict(int)
    for st, v in cur.items():
        occ = [i for i in ins if st[i] != E]
        k = len(occ)
        if start:
            for o in outs:
                t = list(st); t[o] = S; nxt[tuple(t)] += v
        elif k == 0:
            nxt[st] += v
            if len(outs) == 2:
                t = list(st); t[outs[0]] = outs[1]; t[outs[1]] = outs[0]; nxt[tuple(t)] += v
        elif k == 1:
            i = occ[0]
            for o in outs:
                if o == i:
                    nxt[st] += v
                else:
                    t = list(st); m = t[i]; t[i] = E; t[o] = m
                    if m != S: t[m] = o
                    nxt[tuple(t)] += v
        elif k == 2:
            i, j = occ
            a, b = st[i], st[j]
            if a == j:
                continue
            t = list(st); t[i] = E; t[j] = E
            if a == S: t[b] = S
            elif b == S: t[a] = S
            else: t[a] = b; t[b] = a
            nxt[tuple(t)] += v
    return nxt


def sweep(n, rows, two_ended=False, stats=None):
    """Slots 0..n-1 vertical, n = right-moving in-flight edge, n+1 = left-moving one."""
    L, R = n, n + 1
    cur = {tuple([E] * (n + 2)): 1}
    for r in range(rows):
        if not two_ended:
            for c in range(n):
                cur = vertex(cur, [c, L], [c, L] if c < n - 1 else [c], start=(r == 0 and c == 0))
                if stats is not None: stats.append((r, c, len(cur)))
        else:
            half = n // 2
            for j in range(half):
                cl, cr = j, n - 1 - j
                last = (n % 2 == 0 and j == half - 1)
                cur = vertex(cur, [cl, L], [cl, L], start=(r == 0 and cl == 0))
                if last:
                    cur = vertex(cur, [cr, R, L], [cr])
                else:
                    cur = vertex(cur, [cr, R], [cr, R])
                if stats is not None: stats.append((r, j, len(cur)))
            if n % 2 == 1:
                cur = vertex(cur, [half, L, R], [half])
                if stats is not None: stats.append((r, half, len(cur)))
    out = {}
    for st, v in cur.items():
        assert st[L] == E and st[R] == E
        out[st[:n]] = v
    return out


def rot(st):
    n = len(st)
    return tuple((st[n - 1 - i] if st[n - 1 - i] < 0 else n - 1 - st[n - 1 - i]) for i in range(n))


def single_path(top, bot):
    """top, bot: mate tuples with the same occupancy. One path free end to free end, no loop?"""
    k = sum(1 for x in top if x != E)
    p = top.index(S)
    seen = 0
    while True:
        seen += 1
        q = bot[p]
        if q == S:
            return seen == k
        seen += 1
        p = top[q]


def join(f, g, mapper):
    """sum f(s) J(s, mapper(u)) g(u)"""
    byocc = defaultdict(list)
    for u, v in g.items():
        mu = mapper(u)
        byocc[tuple(x != E for x in mu)].append((mu, v))
    tot = 0
    for s, v in f.items():
        for mu, w in byocc.get(tuple(x != E for x in s), ()):
            if single_path(s, mu):
                tot += v * w
    return tot


def main(nmax):
    ident = lambda u: u
    for n in range(4, nmax + 1):
        m = n // 2
        s1, s2 = [], []
        f = sweep(n, m, stats=s1)
        f2 = sweep(n, m, two_ended=True, stats=s2)
        assert f == f2, "two-ended order changes the row-boundary vector"
        Sb = len(f)
        # peaks over the last row swept
        p1 = max(c for r, _, c in s1 if r == m - 1)
        p2 = max(c for r, _, c in s2 if r == m - 1)
        line = f"n={n:2d} S={Sb:7d} one-ended peak={p1/Sb:.3f}S two-ended peak={p2/Sb:.3f}S (half={p2/Sb/2:.3f}S)"
        if n % 2 == 0:
            a = join(f, f, rot)
            b = join(f, f, ident)
            assert a == A007764[n], (n, a)
            assert b == A271507[n], (n, b)
            Rf = {rot(tuple(reversed(s))) if False else None: 0}  # placeholder, replaced below
            line += f"  a ok, b ok, b/a={b/a:.5f} bits a={a.bit_length()} a-b={(a-b).bit_length()}"
        else:
            g = sweep(n, m + 1)
            a = join(g, f, rot)
            assert a == A007764[n], (n, a)
            line += "  odd-n straight-cut join ok"
        print(line, flush=True)
        if n % 2 == 0:
            mirror = lambda st: tuple((st[n - 1 - i] if st[n - 1 - i] < 0 else n - 1 - st[n - 1 - i]) for i in range(n))
            # mirror keeps paren partners, reverses positions (same map as rot on the tuple level)
            fixed = sum(1 for s in f if mirror(s) == s)
            mx = max(v.bit_length() for v in f.values())
            plus = max((v + f.get(mirror(s), 0)).bit_length() for s, v in f.items())
            minus = max(abs(v - f.get(mirror(s), 0)).bit_length() for s, v in f.items())
            small = sum(1 for s, v in f.items() if abs(v - f.get(mirror(s), 0)).bit_length() <= mx - 12)
            print(f"      mirror-fixed states={fixed}  max bits f={mx} f+Rf={plus} f-Rf={minus}"
                  f"  antisym entries >=12 bits below max: {small/Sb:.3f}", flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]))
