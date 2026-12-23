using System.Runtime.CompilerServices;
using System.Runtime.Intrinsics;
using System.Runtime.Intrinsics.X86;

namespace SelfAvoidingPaths;

// Staged (hyperbolic-basis) form of one join class, ported from fukashigi-challenge
// frontier/fuse.hpp (github.com/ActiveTK/fukashigi-challenge, read 2026-12-23; see
// RESEARCH-BRIEF "Hyperbolic-basis join" and research/hyperbolic_join/hjoin.py).
//
// For one class of m crossing edges (m odd) the join is the bilinear form
//   B(x, y) = sum_{a,b} x[a] y[b] glue(w_a, w_b),   glue = 1 iff the top pattern w_a and the
// bottom pattern w_b, on the same m positions, form one path and no loop,
// over the D = Catalan((m+1)/2) one-defect patterns w (bit i = 1: position i is ')' or the
// free end; ranked by RankWord). The Gram matrix of glue factors as B(x, y) = (T x)^T M (T y):
// T is (m-1)/2 sparse stages of about 1-2.5 D entries each, M is a permutation (MPerm) times a
// diagonal (MScale). The basis is built by solving small null spaces mod p, so p must be an
// odd prime for which every pivot and metric value is nonzero (Build returns null otherwise).
// It does not exist at loop weight 0 as a diagonal form: isotropic vectors come in hyperbolic
// pairs (P, V) with <P,P> = <V,V> = 0, <P,V> != 0, which MPerm pairs up.
//
// Cost per class and column: about 2 x (stage entries) + D multiply-adds, against A005316(m)
// partner additions for the pair lists: 74x fewer at m = 23, 1.6x at m = 13, more for m <= 11.
internal sealed class StagedJoin
{
    public readonly int M;
    public readonly uint P;
    public readonly int D;
    public readonly int[] StageOff;          // trip range of stage s: [StageOff[s], StageOff[s+1])
    public readonly int[] Src, Dst;
    public readonly uint[] Coef;
    public readonly int[] MPerm;
    public readonly uint[] MScale;
    public readonly int MaxIn;               // most trips into one destination within a stage

    private StagedJoin(int m, uint p, int d, int[] stageOff, int[] src, int[] dst, uint[] coef, int[] mperm, uint[] mscale, int maxIn)
    {
        M = m; P = p; D = d; StageOff = stageOff; Src = src; Dst = dst; Coef = coef; MPerm = mperm; MScale = mscale; MaxIn = maxIn;
    }

    public int Stages => StageOff.Length - 1;
    public long Trips => Src.Length;

    // ---- one-defect words: ballot counts, rank/unrank (fuse.hpp gw, rank_w, unrank_w)

    private const int MaxL = 27;
    private static readonly long[,] GW = BuildGw();

    private static long[,] BuildGw()
    {
        var g = new long[MaxL + 3, MaxL + 8];
        g[0, 0] = 1;
        for (int k = 1; k <= MaxL + 2; k++)
            for (int h = 0; h <= MaxL + 6; h++)
                g[k, h] = g[k - 1, h + 1] + (h > 0 ? g[k - 1, h - 1] : 0);
        return g;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static long Gw(int k, int h) => k < 0 || h < 0 ? 0 : GW[k, h];

    /// <summary>Rank of an m-position word starting at height 1 (bit i = 1: ')' or the free end at position i).</summary>
    public static int RankWord(int m, int bits) => (int)RankW(m, 1, (uint)bits);

    private static long RankW(int len, int h0, uint bits)
    {
        long r = 0;
        int h = h0;
        for (int i = 0; i < len; i++)
        {
            if ((bits >> i & 1) != 0) { r += Gw(len - 1 - i, h + 1); h--; }
            else h++;
        }
        return r;
    }

    private static uint UnrankW(int len, int h0, long r)
    {
        uint bits = 0;
        int h = h0;
        for (int i = 0; i < len; i++)
        {
            long c0 = Gw(len - 1 - i, h + 1);
            if (r < c0) h++;
            else { r -= c0; bits |= 1u << i; h--; }
        }
        return bits;
    }

    public static bool IsOddPrime(ulong p)
    {
        if (p < 3 || p % 2 == 0 || p > uint.MaxValue) return false;
        for (ulong d = 3; d * d <= p; d += 2) if (p % d == 0) return false;
        return true;
    }

    /// <summary>Tables for class size m (odd) mod prime p, or null if the construction fails mod p.</summary>
    public static StagedJoin? Build(int m, uint p)
    {
        if (m < 1 || m % 2 == 0 || m > 25 || !IsOddPrime(p)) return null;
        try { return new Builder(p).Prog(m); }
        catch (ArithmeticException) { return null; }
    }

    // ---- the construction (fuse.hpp: enum_monic .. get_prog), mod p

    private sealed class Dia
    {
        public int N, H;
        public int[] To = [], Out = [];
    }

    private sealed class Branch
    {
        public int H, S1, S2;
        public Dia[] Dias = [];
        public uint[] Coefs = [];
    }

    private sealed class Builder(uint p)
    {
        private readonly uint _p = p;
        private readonly Dictionary<int, Branch[]> _br = [];
        private readonly Dictionary<int, uint> _mu = [], _m0 = [];
        private readonly Dictionary<(int, int), (int[] Off, int[] Dst, uint[] Coef, int[] B)> _lt = [];

        private uint Mul(uint a, uint b) => (uint)((ulong)a * b % _p);
        private uint Add(uint a, uint b) => (uint)(((ulong)a + b) % _p);
        private uint Sub(uint a, uint b) => (uint)(((ulong)a + _p - b) % _p);
        private uint Inv(uint a)
        {
            if (a % _p == 0) throw new ArithmeticException("no inverse");
            ulong r = 1, x = a, e = _p - 2;
            while (e != 0) { if ((e & 1) != 0) r = r * x % _p; x = x * x % _p; e >>= 1; }
            return (uint)r;
        }

        private static List<Dia> EnumMonic(int n, int h)
        {
            var res = new List<Dia>();
            int ncap = (n - h) / 2;
            var sym = new int[n + 2];
            void Rec(int pos, int depth, int nt, int opened)
            {
                if (pos == n)
                {
                    if (depth != 0 || nt != h) return;
                    var d = new Dia { N = n, H = h, To = new int[n + 2], Out = new int[n + 2] };
                    var st = new Stack<int>();
                    int k = 0;
                    for (int i = 0; i < n; i++)
                    {
                        if (sym[i] == 0) { d.To[i] = n + k; d.Out[k] = i; k++; }
                        else if (sym[i] == 1) st.Push(i);
                        else { int o = st.Pop(); d.To[i] = o; d.To[o] = i; }
                    }
                    res.Add(d);
                    return;
                }
                if (n - pos < depth + (h - nt)) return;
                if (depth == 0 && nt < h) { sym[pos] = 0; Rec(pos + 1, depth, nt + 1, opened); }
                if (opened < ncap) { sym[pos] = 1; Rec(pos + 1, depth + 1, nt, opened + 1); }
                if (depth > 0) { sym[pos] = 2; Rec(pos + 1, depth - 1, nt, opened); }
            }
            Rec(0, 0, 0, 0);
            return res;
        }

        private static string? CupCompose(Dia c, int q)
        {
            int n = c.N;
            int a = c.To[q], b = c.To[q + 1];
            if (a == q + 1) return null;
            if (a >= n && b >= n) return null;
            int F(int i) => i >= n ? i - 2 : (i < q ? i : i - 2);
            var key = new char[n - 1];
            key[0] = (char)(q + 1);
            for (int i = 0; i < n; i++)
            {
                if (i == q || i == q + 1) continue;
                int t = c.To[i];
                if (t == q || t == q + 1) continue;
                key[1 + F(i)] = (char)(F(t) + 1);
            }
            if (a < n) key[1 + F(a)] = (char)(F(b) + 1);
            if (b < n) key[1 + F(b)] = (char)(F(a) + 1);
            return new string(key);
        }

        private static bool GramPair(Dia c, Dia e)
        {
            int n = c.N;
            ulong mask = 0;
            for (int k = 0; k < c.H; k++)
            {
                int i = c.Out[k];
                while (true)
                {
                    mask |= 1UL << i;
                    int y = e.To[i];
                    if (y >= n) { if (y - n != k) return false; break; }
                    mask |= 1UL << y;
                    int z = c.To[y];
                    if (z >= n) return false;
                    i = z;
                }
            }
            return mask == (1UL << n) - 1;
        }

        private List<uint[]> SolveNull(int j, List<Dia> cols, int[] freeIdx, uint[][] freeVals)
        {
            int nc = cols.Count;
            var rowId = new Dictionary<string, int>();
            var rows = new List<uint[]>();
            for (int q = 0; q + 1 < j; q++)
                for (int ci = 0; ci < nc; ci++)
                {
                    string? key = CupCompose(cols[ci], q);
                    if (key is null) continue;
                    if (!rowId.TryGetValue(key, out int r)) { r = rows.Count; rowId[key] = r; rows.Add(new uint[nc]); }
                    rows[r][ci] = Add(rows[r][ci], 1);
                }
            var isFree = new bool[nc];
            foreach (int f in freeIdx) isFree[f] = true;
            var order = new List<int>();
            for (int i = 0; i < nc; i++) if (!isFree[i]) order.Add(i);
            var pivRow = new int[nc];
            int rr = 0, nr = rows.Count;
            foreach (int col in order)
            {
                int sel = -1;
                for (int r = rr; r < nr; r++) if (rows[r][col] != 0) { sel = r; break; }
                if (sel < 0) throw new ArithmeticException("column without pivot");
                (rows[rr], rows[sel]) = (rows[sel], rows[rr]);
                uint iv = Inv(rows[rr][col]);
                uint[] piv = rows[rr];
                for (int c = 0; c < nc; c++) piv[c] = Mul(piv[c], iv);
                for (int r = 0; r < nr; r++)
                {
                    if (r == rr) continue;
                    uint f = rows[r][col];
                    if (f == 0) continue;
                    uint[] row = rows[r];
                    for (int c = 0; c < nc; c++) if (piv[c] != 0) row[c] = Sub(row[c], Mul(f, piv[c]));
                }
                pivRow[col] = rr++;
            }
            for (int r = rr; r < nr; r++)
                foreach (uint v in rows[r]) if (v != 0) throw new ArithmeticException("free column constrained");
            var sols = new List<uint[]>();
            foreach (uint[] fv in freeVals)
            {
                var a = new uint[nc];
                for (int k = 0; k < freeIdx.Length; k++) a[freeIdx[k]] = fv[k];
                foreach (int col in order)
                {
                    uint s = 0;
                    for (int k = 0; k < freeIdx.Length; k++) s = Add(s, Mul(rows[pivRow[col]][freeIdx[k]], fv[k]));
                    a[col] = Sub(0, s);
                }
                sols.Add(a);
            }
            return sols;
        }

        private uint GramForm(List<Dia> cols, uint[] a, uint[] b)
        {
            uint s = 0;
            for (int x = 0; x < cols.Count; x++)
            {
                if (a[x] == 0) continue;
                for (int y = 0; y < cols.Count; y++)
                    if (b[y] != 0 && GramPair(cols[x], cols[y])) s = Add(s, Mul(a[x], b[y]));
            }
            return s;
        }

        private static int FindCaps(List<Dia> cols, (int, int)[] caps)
        {
            for (int i = 0; i < cols.Count; i++)
            {
                bool ok = true;
                foreach (var (a, b) in caps) if (cols[i].To[a] != b) ok = false;
                if (ok) return i;
            }
            return -1;
        }

        private static Branch MakeBranch(int h, int s1, int s2, List<Dia> cols, uint[] a)
        {
            var d = new List<Dia>();
            var c = new List<uint>();
            for (int i = 0; i < cols.Count; i++) if (a[i] != 0) { d.Add(cols[i]); c.Add(a[i]); }
            return new Branch { H = h, S1 = s1, S2 = s2, Dias = [.. d], Coefs = [.. c] };
        }

        private Branch[] Branches(int j)
        {
            if (_br.TryGetValue(j, out var got)) return got;
            var list = new List<Branch>();
            int n = j + 2;
            list.Add(MakeBranch(n, 0, 0, EnumMonic(n, n), [1]));
            var cols = EnumMonic(n, j);
            int iP = FindCaps(cols, [(j, j + 1)]);
            int iV = FindCaps(cols, [(j - 1, j)]);
            var sols = SolveNull(j, cols, [iV, iP], [[0, 1], [1, 0]]);
            uint[] aP = sols[0], aV = sols[1];
            uint mPP = GramForm(cols, aP, aP), mPV = GramForm(cols, aP, aV), mVV = GramForm(cols, aV, aV);
            if (mPP != 0 || mPV == 0) throw new ArithmeticException("unexpected metric");
            uint adj = Sub(0, Mul(mVV, Inv(Mul(2, mPV))));
            for (int i = 0; i < cols.Count; i++) aV[i] = Add(aV[i], Mul(adj, aP[i]));
            if (GramForm(cols, aV, aV) != 0) throw new ArithmeticException("mVV not cleared");
            _m0[j] = mPV;
            list.Add(MakeBranch(j, 0, 1, cols, aP));
            list.Add(MakeBranch(j, 1, 0, cols, aV));
            if (j >= 3)
            {
                cols = EnumMonic(n, j - 2);
                int iN = FindCaps(cols, [(j - 1, j), (j - 2, j + 1)]);
                uint[] s0 = SolveNull(j, cols, [iN], [[1]])[0];
                uint mu = GramForm(cols, s0, s0);
                if (mu == 0) throw new ArithmeticException("zero norm");
                _mu[j] = mu;
                list.Add(MakeBranch(j - 2, 1, 1, cols, s0));
            }
            return _br[j] = [.. list];
        }

        private static int[] WordMatch(int j, int len, uint u)
        {
            var dp = new int[j + len + 2];
            var st = new int[j + len + 2];
            int sp = 0;
            for (int i = 0; i < j; i++) st[sp++] = i;
            for (int k = 0; k < len; k++)
            {
                int node = j + k;
                if ((u >> k & 1) != 0) { int o = st[--sp]; dp[node] = o; dp[o] = node; }
                else st[sp++] = node;
            }
            return dp;
        }

        private static bool Compose(int j, int len, int[] dp, Dia c, int[] np, out uint outBits)
        {
            int n = j + 2, tot = j + len;
            outBits = 0;
            ulong mask = 0;
            for (int k = 0; k < c.H; k++)
            {
                int i = c.Out[k];
                while (true)
                {
                    mask |= 1UL << i;
                    int x = dp[i];
                    if (x >= n) { np[x] = -1 - k; break; }
                    mask |= 1UL << x;
                    int y = c.To[x];
                    if (y >= n) return false;
                    i = y;
                }
            }
            for (int r = n; r < tot; r++)
            {
                int x = dp[r];
                if (x >= n) { np[r] = x; continue; }
                while (true)
                {
                    mask |= 1UL << x;
                    int y = c.To[x];
                    if (y >= n) break;
                    mask |= 1UL << y;
                    int x2 = dp[y];
                    if (x2 >= n) { np[r] = x2; break; }
                    x = x2;
                }
            }
            if (mask != (1UL << n) - 1) return false;
            uint bits = 0;
            for (int r = n; r < tot; r++) if (np[r] < r) bits |= 1u << (r - n);
            outBits = bits;
            return true;
        }

        private (int[] Off, int[] Dst, uint[] Coef, int[] B) LTab(int j, int len)
        {
            if (_lt.TryGetValue((j, len), out var got)) return got;
            Branch[] brs = Branches(j);
            long nw = Gw(len, j);
            var off = new int[nw + 1];
            var dst = new List<int>();
            var coef = new List<uint>();
            var bix = new List<int>();
            var np = new int[j + len + 2];
            var accDst = new List<uint>();
            var accCoef = new List<uint>();
            for (long r = 0; r < nw; r++)
            {
                uint u = UnrankW(len, j, r);
                int[] dp = WordMatch(j, len, u);
                for (int bi = 0; bi < brs.Length; bi++)
                {
                    Branch b = brs[bi];
                    if (len - 2 < 0 || Gw(len - 2, b.H) == 0) continue;
                    accDst.Clear(); accCoef.Clear();
                    for (int t = 0; t < b.Dias.Length; t++)
                    {
                        if (!Compose(j, len, dp, b.Dias[t], np, out uint ob)) continue;
                        int f = accDst.IndexOf(ob);
                        if (f < 0) { accDst.Add(ob); accCoef.Add(b.Coefs[t]); }
                        else accCoef[f] = Add(accCoef[f], b.Coefs[t]);
                    }
                    for (int e = 0; e < accDst.Count; e++)
                    {
                        if (accCoef[e] == 0) continue;
                        dst.Add((int)RankW(len - 2, b.H, accDst[e]));
                        coef.Add(accCoef[e]);
                        bix.Add(bi);
                    }
                }
                off[r + 1] = dst.Count;
            }
            return _lt[(j, len)] = (off, [.. dst], [.. coef], [.. bix]);
        }

        private void MetricOf(int m, uint bits, out uint sw, out uint scale)
        {
            int n = (m - 1) / 2, j = 1;
            sw = bits;
            scale = 1;
            for (int s = 0; s < n; s++)
            {
                uint a = bits >> (2 * s) & 1, b = bits >> (2 * s + 1) & 1;
                Branches(j);
                if (a != b) { sw ^= 3u << (2 * s); if (_m0[j] != 1) scale = Mul(scale, Inv(_m0[j])); }
                else if (a == 1) { scale = Mul(scale, Inv(_mu[j])); j -= 2; }
                else j += 2;
            }
        }

        public StagedJoin Prog(int m)
        {
            int nst = (m - 1) / 2;
            int d = (int)Gw(m, 1);
            var stageOff = new List<int> { 0 };
            var src = new List<int>();
            var dst = new List<int>();
            var coef = new List<uint>();
            int maxIn = 0;
            var inCount = new int[d];
            for (int s = 0; s < nst; s++)
            {
                int len = m - 2 * s;
                int start = src.Count;
                void Prefix(int pos, int h, long off)
                {
                    if (pos == 2 * s)
                    {
                        if (Gw(m - pos, h) > 0) Emit(off, h);
                        return;
                    }
                    if (Gw(m - pos - 1, h + 1) > 0) Prefix(pos + 1, h + 1, off);
                    if (h > 0 && Gw(m - pos - 1, h - 1) > 0) Prefix(pos + 1, h - 1, off + Gw(m - 1 - pos, h + 1));
                }
                void Emit(long off, int j)
                {
                    var t = LTab(j, len);
                    Branch[] brs = Branches(j);
                    var boff = new long[brs.Length];
                    for (int bi = 0; bi < brs.Length; bi++)
                    {
                        long o = off;
                        int h = j;
                        if (brs[bi].S1 != 0) { o += Gw(m - 1 - 2 * s, h + 1); h--; }
                        else h++;
                        if (brs[bi].S2 != 0) o += Gw(m - 2 - 2 * s, h + 1);
                        boff[bi] = o;
                    }
                    long nw = Gw(len, j);
                    for (long r = 0; r < nw; r++)
                        for (int e = t.Off[r]; e < t.Off[r + 1]; e++)
                        {
                            src.Add((int)(off + r));
                            dst.Add((int)(boff[t.B[e]] + t.Dst[e]));
                            coef.Add(t.Coef[e]);
                        }
                }
                Prefix(0, 1, 0);
                Array.Clear(inCount);
                for (int e = start; e < dst.Count; e++) maxIn = Math.Max(maxIn, ++inCount[dst[e]]);
                stageOff.Add(src.Count);
            }
            var mperm = new int[d];
            var mscale = new uint[d];
            for (int i = 0; i < d; i++)
            {
                uint bits = UnrankW(m, 1, i);
                MetricOf(m, bits, out uint sw, out uint sc);
                mperm[i] = (int)RankW(m, 1, sw);
                mscale[i] = sc;
            }
            return new StagedJoin(m, _p, d, [.. stageOff], [.. src], [.. dst], [.. coef], mperm, mscale, maxIn);
        }
    }

    // ---- evaluation: 16 columns at a time

    /// <summary>Scratch for Eval16 (one per worker).</summary>
    public sealed class Scratch(int d)
    {
        public readonly uint[] X = new uint[16 * d], Y = new uint[16 * d], T = new uint[16 * d];
    }

    /// <summary>True if Eval16's 32-bit lanes cannot overflow: MaxIn (p-1)^2 and 16 (p-1)^2 below 2^32.</summary>
    public bool Fast32 => Avx2.IsSupported && (ulong)Math.Max(MaxIn, 16) * (P - 1) * (P - 1) < 1UL << 32;

    /// <summary>
    /// sum over the 16 columns c of B(x_c, y_c) mod P, with x rows already placed by word rank:
    /// X[a*16 + c] and Y[b*16 + c] hold residues &lt; P (they are overwritten).
    /// </summary>
    public ulong Eval16(Scratch sc)
    {
        if (Fast32) { Transform32(sc.X, sc.T); Transform32(sc.Y, sc.T); return Dot32(sc.X, sc.Y); }
        TransformScalar(sc.X, sc.T); TransformScalar(sc.Y, sc.T);
        return DotScalar(sc.X, sc.Y);
    }

    private unsafe void Transform32(uint[] x, uint[] tmp)
    {
        uint p = P;
        uint c = (uint)((1UL << 32) / p);
        var pv = Vector256.Create(p);
        var cv = Vector256.Create(c);
        fixed (uint* xp = x, tp = tmp)
        fixed (int* sp = Src, dp = Dst)
        fixed (uint* cp = Coef)
        {
            for (int s = 0; s < Stages; s++)
            {
                new Span<uint>(tp, 16 * D).Clear();
                for (int e = StageOff[s], ee = StageOff[s + 1]; e < ee; e++)
                {
                    var k = Vector256.Create(cp[e]);
                    uint* a = xp + 16L * sp[e];
                    uint* t = tp + 16L * dp[e];
                    (Vector256.Load(t) + Vector256.Load(a) * k).Store(t);
                    (Vector256.Load(t + 8) + Vector256.Load(a + 8) * k).Store(t + 8);
                }
                for (long i = 0; i < 16L * D; i += 8)
                {
                    var v = Vector256.Load(tp + i);
                    // Barrett: q = floor(v c / 2^32) is floor(v / p) or one less, so r < 2p
                    var e0 = Avx2.Multiply(v, cv);
                    var o0 = Avx2.Multiply(Avx2.ShiftRightLogical(v.AsUInt64(), 32).AsUInt32(), cv);
                    var q = Avx2.Blend(Avx2.ShiftRightLogical(e0, 32).AsUInt32(), o0.AsUInt32(), 0b10101010);
                    var r = v - q * pv;
                    Vector256.Min(r, r - pv).Store(xp + i);
                }
            }
        }
    }

    private unsafe ulong Dot32(uint[] x, uint[] y)
    {
        uint p = P;
        ulong acc = 0;
        fixed (uint* xp = x, yp = y)
        {
            for (int a = 0; a < D; a++)
            {
                uint* xa = xp + 16L * a, yb = yp + 16L * MPerm[a];
                var v = Vector256.Load(xa) * Vector256.Load(yb) + Vector256.Load(xa + 8) * Vector256.Load(yb + 8);
                // 16 products < (p-1)^2 each: the lane sums fit 32 bits (Fast32)
                ulong s = 0;
                for (int t = 0; t < 8; t++) s += v.GetElement(t);
                if (s == 0) continue;
                acc += s % p * MScale[a];
                if (acc >> 62 != 0) acc %= p;
            }
        }
        return acc % p;
    }

    private void TransformScalar(uint[] x, uint[] tmpU)
    {
        ulong p = P;
        var tmp = new ulong[16 * D];
        for (int s = 0; s < Stages; s++)
        {
            Array.Clear(tmp);
            for (int e = StageOff[s], ee = StageOff[s + 1]; e < ee; e++)
            {
                ulong k = Coef[e];
                long a = 16L * Src[e], t = 16L * Dst[e];
                for (int c = 0; c < 16; c++) tmp[t + c] = (tmp[t + c] + k * x[a + c]) % p;
            }
            for (long i = 0; i < 16L * D; i++) x[i] = (uint)tmp[i];
        }
    }

    private ulong DotScalar(uint[] x, uint[] y)
    {
        ulong p = P, acc = 0;
        for (int a = 0; a < D; a++)
        {
            long xa = 16L * a, yb = 16L * MPerm[a];
            ulong s = 0;
            for (int c = 0; c < 16; c++) s = (s + (ulong)x[xa + c] * y[yb + c]) % p;
            acc = (acc + s * MScale[a]) % p;
        }
        return acc;
    }
}
