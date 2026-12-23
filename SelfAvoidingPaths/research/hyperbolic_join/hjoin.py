"""Port of fukashigi-challenge frontier/fuse.hpp (get_prog, transform, metric_dot) for
measuring its residue join against our open-meander pair lists.

Usage:  python hjoin.py verify [mmax]      brute-force check of the port, m = 1, 3, .. mmax
        python hjoin.py count  [mmax]      stage-table entries per class vs partner pairs

Source read 2026-12-23 from github.com/ActiveTK/fukashigi-challenge; re-implemented here for
measurement only.
"""
import random
import sys
import time

PR = 65521
MAXL = 33
GW = [[0] * (MAXL + 8) for _ in range(MAXL + 3)]
GW[0][0] = 1
for k in range(1, MAXL + 2):
    for h in range(0, MAXL + 5):
        GW[k][h] = GW[k - 1][h + 1] + (GW[k - 1][h - 1] if h > 0 else 0)


def gw(k, h):
    if k < 0 or h < 0:
        return 0
    return GW[k][h]


def mulm(a, b): return a * b % PR
def addm(a, b): return (a + b) % PR
def subm(a, b): return (a - b) % PR
def invm(a): return pow(a, PR - 2, PR)


def rank_w(L, h0, bits):
    r, h = 0, h0
    for i in range(L):
        if (bits >> i) & 1:
            r += gw(L - 1 - i, h + 1)
            h -= 1
        else:
            h += 1
    return r


def unrank_w(L, h0, r):
    bits, h = 0, h0
    for i in range(L):
        c0 = gw(L - 1 - i, h + 1)
        if r < c0:
            h += 1
        else:
            r -= c0
            bits |= 1 << i
            h -= 1
    return bits


class Dia:
    __slots__ = ("n", "h", "to", "out")


def enum_monic(n, h):
    res = []
    ncap = (n - h) // 2
    sym = [0] * (n + 2)

    def rec(pos, depth, nt, opened):
        if pos == n:
            if depth != 0 or nt != h:
                return
            d = Dia()
            d.n, d.h = n, h
            d.to = [0] * (n + 2)
            d.out = [0] * (n + 2)
            st, k = [], 0
            for i in range(n):
                if sym[i] == 0:
                    d.to[i] = n + k
                    d.out[k] = i
                    k += 1
                elif sym[i] == 1:
                    st.append(i)
                else:
                    o = st.pop()
                    d.to[i] = o
                    d.to[o] = i
            res.append(d)
            return
        if n - pos < depth + (h - nt):
            return
        if depth == 0 and nt < h:
            sym[pos] = 0
            rec(pos + 1, depth, nt + 1, opened)
        if opened < ncap:
            sym[pos] = 1
            rec(pos + 1, depth + 1, nt, opened + 1)
        if depth > 0:
            sym[pos] = 2
            rec(pos + 1, depth - 1, nt, opened)

    rec(0, 0, 0, 0)
    return res


def cup_compose(c, q):
    n = c.n
    a, b = c.to[q], c.to[q + 1]
    if a == q + 1:
        return None
    if a >= n and b >= n:
        return None

    def f(i):
        return i - 2 if i >= n else (i if i < q else i - 2)

    key = [0] * (n - 1)
    key[0] = q + 1
    for i in range(n):
        if i == q or i == q + 1:
            continue
        t = c.to[i]
        if t == q or t == q + 1:
            continue
        key[1 + f(i)] = f(t) + 1
    if a < n:
        key[1 + f(a)] = f(b) + 1
    if b < n:
        key[1 + f(b)] = f(a) + 1
    return tuple(key)


def gram_pair(c, e):
    n = c.n
    mask = 0
    for k in range(c.h):
        i = c.out[k]
        while True:
            mask |= 1 << i
            y = e.to[i]
            if y >= n:
                if y - n != k:
                    return 0
                break
            mask |= 1 << y
            z = c.to[y]
            if z >= n:
                return 0
            i = z
    return 1 if mask == (1 << n) - 1 else 0


def solve_null(j, cols, free_idx, free_vals):
    nc = len(cols)
    rowid, rows = {}, []
    for q in range(j - 1):
        for ci in range(nc):
            key = cup_compose(cols[ci], q)
            if key is None:
                continue
            r = rowid.get(key)
            if r is None:
                r = len(rows)
                rowid[key] = r
                rows.append([0] * nc)
            rows[r][ci] = addm(rows[r][ci], 1)
    isfree = [False] * nc
    for f in free_idx:
        isfree[f] = True
    order = [i for i in range(nc) if not isfree[i]]
    pivrow = [-1] * nc
    rr, nr = 0, len(rows)
    for col in order:
        sel = next((r for r in range(rr, nr) if rows[r][col]), -1)
        if sel < 0:
            raise RuntimeError(f"solve_null: column without pivot j={j} col={col}")
        rows[rr], rows[sel] = rows[sel], rows[rr]
        iv = invm(rows[rr][col])
        rows[rr] = [mulm(x, iv) for x in rows[rr]]
        piv = rows[rr]
        for r in range(nr):
            if r == rr:
                continue
            fct = rows[r][col]
            if fct:
                rows[r] = [subm(x, mulm(fct, y)) for x, y in zip(rows[r], piv)]
        pivrow[col] = rr
        rr += 1
    for r in range(rr, nr):
        if any(rows[r]):
            raise RuntimeError(f"solve_null: free column constrained j={j}")
    sols = []
    for fv in free_vals:
        a = [0] * nc
        for k, fi in enumerate(free_idx):
            a[fi] = fv[k]
        for col in order:
            s = 0
            for k, fi in enumerate(free_idx):
                s = addm(s, mulm(rows[pivrow[col]][fi], fv[k]))
            a[col] = subm(0, s)
        sols.append(a)
    return sols


def gram_form(cols, a, b):
    s = 0
    for x in range(len(cols)):
        if not a[x]:
            continue
        for y in range(len(cols)):
            if b[y] and gram_pair(cols[x], cols[y]):
                s = addm(s, mulm(a[x], b[y]))
    return s


def find_caps(cols, caps):
    for i, c in enumerate(cols):
        if all(c.to[p] == q for p, q in caps):
            return i
    return -1


class Branch:
    __slots__ = ("h", "s1", "s2", "dia", "coef")


BR, MU, M0 = {}, {}, {}


def push_branch(j, h, s1, s2, cols, a):
    b = Branch()
    b.h, b.s1, b.s2 = h, s1, s2
    b.dia = [cols[i] for i in range(len(cols)) if a[i]]
    b.coef = [a[i] for i in range(len(cols)) if a[i]]
    BR[j].append(b)


def build_branches(j):
    if j in BR:
        return
    BR[j] = []
    n = j + 2
    cols = enum_monic(n, n)
    push_branch(j, n, 0, 0, cols, [1])
    cols = enum_monic(n, j)
    iP = find_caps(cols, [(j, j + 1)])
    iV = find_caps(cols, [(j - 1, j)])
    aP, aV = solve_null(j, cols, [iV, iP], [[0, 1], [1, 0]])
    mPP, mPV, mVV = gram_form(cols, aP, aP), gram_form(cols, aP, aV), gram_form(cols, aV, aV)
    if mPP != 0 or mPV == 0:
        raise RuntimeError(f"unexpected metric j={j}")
    adj = subm(0, mulm(mVV, invm(mulm(2, mPV))))
    aV = [addm(aV[i], mulm(adj, aP[i])) for i in range(len(cols))]
    assert gram_form(cols, aV, aV) == 0
    M0[j] = mPV
    push_branch(j, j, 0, 1, cols, aP)
    push_branch(j, j, 1, 0, cols, aV)
    if j >= 3:
        cols = enum_monic(n, j - 2)
        iN = find_caps(cols, [(j - 1, j), (j - 2, j + 1)])
        (s0,) = solve_null(j, cols, [iN], [[1]])
        MU[j] = gram_form(cols, s0, s0)
        if MU[j] == 0:
            raise RuntimeError(f"zero norm j={j}")
        push_branch(j, j - 2, 1, 1, cols, s0)


def word_match(j, L, u):
    dp = [0] * (j + L + 2)
    st = list(range(j))
    for k in range(L):
        node = j + k
        if (u >> k) & 1:
            o = st.pop()
            dp[node] = o
            dp[o] = node
        else:
            st.append(node)
    return dp


def compose(j, L, dp, c):
    n = j + 2
    tot = j + L
    np_ = [None] * (tot + 2)
    mask = 0
    for k in range(c.h):
        i = c.out[k]
        while True:
            mask |= 1 << i
            x = dp[i]
            if x >= n:
                np_[x] = -1 - k
                break
            mask |= 1 << x
            y = c.to[x]
            if y >= n:
                return None
            i = y
    for r in range(n, tot):
        x = dp[r]
        if x >= n:
            np_[r] = x
            continue
        while True:
            mask |= 1 << x
            y = c.to[x]
            if y >= n:
                break
            mask |= 1 << y
            x2 = dp[y]
            if x2 >= n:
                np_[r] = x2
                break
            x = x2
    if mask != (1 << n) - 1:
        return None
    bits = 0
    for r in range(n, tot):
        if np_[r] < r:
            bits |= 1 << (r - n)
    return bits


def local_apply(j, L, u):
    dp = word_match(j, L, u)
    out = []
    for bi, b in enumerate(BR[j]):
        if L - 2 < 0 or gw(L - 2, b.h) == 0:
            continue
        acc = {}
        for t, d in enumerate(b.dia):
            ob = compose(j, L, dp, d)
            if ob is None:
                continue
            acc[ob] = addm(acc.get(ob, 0), b.coef[t])
        for ob, cf in acc.items():
            if cf:
                out.append((ob, cf, bi))
    return out


LT = {}


def get_ltab(j, L):
    key = (j, L)
    if key in LT:
        return LT[key]
    build_branches(j)
    nw = gw(L, j)
    off, ent = [0], []
    for r in range(nw):
        u = unrank_w(L, j, r)
        for ob, cf, bi in local_apply(j, L, u):
            ent.append((rank_w(L - 2, BR[j][bi].h, ob), cf, bi))
        off.append(len(ent))
    LT[key] = (off, ent)
    return LT[key]


def enum_prefix(m, s):
    lst = []

    def rec(pos, h, off):
        if pos == 2 * s:
            if gw(m - pos, h) > 0:
                lst.append((off, h))
            return
        if gw(m - pos - 1, h + 1) > 0:
            rec(pos + 1, h + 1, off)
        if h > 0 and gw(m - pos - 1, h - 1) > 0:
            rec(pos + 1, h - 1, off + gw(m - 1 - pos, h + 1))

    rec(0, 1, 0)
    return lst


def block_match(m, bits):
    partner = [0] * m
    st, fe = [], -1
    for i in range(m):
        if (bits >> i) & 1:
            if not st:
                fe = i
                partner[i] = -1
            else:
                o = st.pop()
                partner[i] = o
                partner[o] = i
        else:
            st.append(i)
    return partner, fe


def rev_word(m, bits):
    partner, fe = block_match(m, bits)
    out = 0
    for i in range(m):
        ni = m - 1 - i
        if i == fe:
            out |= 1 << ni
        else:
            if m - 1 - partner[i] < ni:
                out |= 1 << ni
    return out


def glue_words(m, a, b):
    pa, fa = block_match(m, a)
    pb, fb = block_match(m, b)
    cur, cnt = fb, 1
    while cur != fa:
        cur = pa[cur]
        cnt += 1
        cur = pb[cur]
        cnt += 1
    return 1 if cnt == m else 0


def metric_of(m, bits):
    n = (m - 1) // 2
    j, sw, scale = 1, bits, 1
    for s in range(n):
        a = (bits >> (2 * s)) & 1
        b = (bits >> (2 * s + 1)) & 1
        if a != b:
            sw ^= 3 << (2 * s)
            if M0[j] != 1:
                scale = mulm(scale, invm(M0[j]))
        elif a == 1:
            scale = mulm(scale, invm(MU[j]))
            j -= 2
        else:
            j += 2
    return sw, scale


class Prog:
    pass


def get_prog(m, build_trips=True):
    P = Prog()
    P.m, P.n, P.D = m, (m - 1) // 2, gw(m, 1)
    P.stage_nnz = []
    P.trips = []
    for s in range(P.n):
        L = m - 2 * s
        stage, nnz = [], 0
        for off, j in enum_prefix(m, s):
            toff, tent = get_ltab(j, L)
            boff = []
            for b in BR[j]:
                o, h = off, j
                if b.s1:
                    o += gw(m - 1 - 2 * s, h + 1)
                    h -= 1
                else:
                    h += 1
                if b.s2:
                    o += gw(m - 2 - 2 * s, h + 1)
                boff.append(o)
            nnz += len(tent)
            if build_trips:
                for r in range(gw(L, j)):
                    for e in range(toff[r], toff[r + 1]):
                        d, cf, bi = tent[e]
                        stage.append((off + r, boff[bi] + d, cf))
        P.stage_nnz.append(nnz)
        P.trips.append(stage)
    for j in range(1, (m + 1) // 2 + 1, 2):
        build_branches(j)
    if build_trips:
        P.mperm, P.mscale, P.rperm = [0] * P.D, [0] * P.D, [0] * P.D
        for i in range(P.D):
            bits = unrank_w(m, 1, i)
            sw, sc = metric_of(m, bits)
            P.mperm[i] = rank_w(m, 1, sw)
            P.mscale[i] = sc
            P.rperm[i] = rank_w(m, 1, rev_word(m, bits))
    return P


def transform(P, x):
    for stage in P.trips:
        tmp = [0] * P.D
        for src, dst, cf in stage:
            tmp[dst] += cf * x[src]
        x = [v % PR for v in tmp]
    return x


def metric_dot(P, x, y):
    acc = 0
    for i in range(P.D):
        if x[i]:
            v = y[P.mperm[i]]
            if v:
                acc += mulm(x[i], P.mscale[i]) * v
    return acc % PR


def verify(mmax):
    rnd = random.Random(1)
    for m in range(1, mmax + 1, 2):
        P = get_prog(m)
        words = [unrank_w(m, 1, i) for i in range(P.D)]
        pairs = sum(glue_words(m, a, b) for a in words for b in words)
        ok = True
        for trial in range(3):
            x = [rnd.randrange(PR) for _ in range(P.D)]
            yt = [rnd.randrange(PR) for _ in range(P.D)]
            y = [0] * P.D
            for i in range(P.D):
                y[P.rperm[i]] = yt[i]
            got = metric_dot(P, transform(P, x), transform(P, y))
            # candidate brute-force conventions
            b1 = sum(x[a] * y[b] * glue_words(m, words[a], words[b]) for a in range(P.D) for b in range(P.D)) % PR
            b2 = sum(x[a] * yt[b] * glue_words(m, words[a], words[b]) for a in range(P.D) for b in range(P.D)) % PR
            if got != b1 and got != b2:
                ok = False
            conv = "y" if got == b1 else ("yt" if got == b2 else "none")
        print(f"m={m:2} D={P.D:6} pairs={pairs:8} stages={P.stage_nnz} match={ok} ({conv})")


def count(mmax):
    # A005316 open meanders, odd k (pairs per class in a one-defect join)
    a5316 = {1: 1, 3: 2, 5: 8, 7: 42, 9: 262, 11: 1828, 13: 13820, 15: 110954, 17: 933458,
             19: 8152860, 21: 73424650, 23: 678390116, 25: 6405031050}
    print(" m        D   stage-table nnz (sum)  per-stage max   transform x2 + dot   pairs A005316   ratio pairs/ours")
    for m in range(1, mmax + 1, 2):
        t0 = time.time()
        P = get_prog(m, build_trips=False)
        nnz = sum(P.stage_nnz)
        ours = 2 * nnz + P.D
        print(f"{m:2} {P.D:9} {nnz:22} {max(P.stage_nnz, default=0):14} {ours:20} {a5316[m]:15} {a5316[m] / ours:17.2f}"
              f"   ({time.time() - t0:.1f}s)", flush=True)


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "verify"
    mmax = int(sys.argv[2]) if len(sys.argv) > 2 else (9 if mode == "verify" else 19)
    verify(mmax) if mode == "verify" else count(mmax)
