using System.Diagnostics;
using System.Numerics;

namespace SelfAvoidingPaths;

// Exact join off the middle rung (--exact-join, with --crt --mitm --ladder, even n).
//
// With --mitm the answer is a quadratic form a(n) = f^T J R f in the middle-row
// vector f. Once the residue ladder has made f exact (its rung at row n/2, about
// 47% of a(n)'s bits, with one extra residue checked on every state), every later
// run of the campaign would only load f mod m and join, and each of those loads
// reads the whole rung. Instead, the join is evaluated ONCE in exact multi-limb
// arithmetic, which gives a(n) itself: no further runs, no held-out verification
// sweeps. The runs that built the rung each joined their own residue vector, so
// a(n) mod m_i is checked against every recorded residue (that checks the exact
// join's arithmetic; the rung's per-state check residue covers the sweeps).
//
// The rung's files hold the states in JOIN ORDER, not code order (JoinOrder below):
// every sweep writes its middle row that way, and building the rung (Garner, state by
// state) does not care about the order. So the join streams the files front to back,
// one group of columns at a time, and needs no second, regrouped copy on disk.

public sealed partial class DenseCounter
{
    /// <summary>
    /// The states of the middle row in the order the join consumes them (even width n): by class k
    /// (odd number of crossing edges), then by column = occupancy pattern P &lt; reverse(P), then the
    /// states s on P followed by the states s on reverse(P). Every state's occupancy Q has odd
    /// popcount and, for even n, Q != reverse(Q), so each state appears exactly once.
    /// </summary>
    internal sealed class JoinOrder
    {
        private readonly MateCodec _mc;
        private readonly int _n;
        public readonly int[] K, Rows;           // per class
        public readonly int[][] Pats;            // columns of the class
        public readonly long[] Base;             // first position of the class
        private readonly ulong[][] _mini;
        /// <summary>Number of states; the files are as long as the code space, zero past this.</summary>
        public readonly long Count;

        public JoinOrder(DenseCounter o)
        {
            _mc = o._mc;
            _n = o._cols;
            if (_n % 2 != 0) throw new NotSupportedException("--exact-join: even width only");
            int c = _n / 2;
            K = new int[c]; Rows = new int[c]; Pats = new int[c][]; Base = new long[c]; _mini = new ulong[c][];
            for (int i = 0; i < c; i++)
            {
                var cls = new MeanderClass(K[i] = 2 * i + 1);
                Rows[i] = cls.Count;
                _mini[i] = cls.Mini;
                Pats[i] = Patterns(_n, K[i], true);
                Base[i] = Count;
                Count += 2L * Rows[i] * Pats[i].Length;
            }
            if (Count > _mc.CodeSize) throw new InvalidOperationException("join order: more states than codes (internal error)");
        }

        /// <summary>codes[i] = code of the state at position start + i, or -1 past the last state.</summary>
        public void Codes(long start, Span<long> codes)
        {
            int i = 0;
            while (i < codes.Length)
            {
                long pos = start + i;
                if (pos >= Count) { codes[i..].Fill(-1); return; }
                int c = Array.BinarySearch(Base, pos);
                if (c < 0) c = ~c - 1;
                int rows = Rows[c];
                long off = pos - Base[c], half = off / rows;
                int s = (int)(off % rows), p = Pats[c][half / 2];
                ulong mask = Spread((half & 1) == 0 ? p : Reverse(p, _n));
                ulong[] mini = _mini[c];
                for (; s < rows && i < codes.Length; s++, i++) codes[i] = _mc.Encode(new Mate(Deposit(mini[s], mask)));
            }
        }
    }

    private JoinOrder? _joinOrder;
    internal JoinOrder MiddleOrder => _joinOrder ??= new JoinOrder(this);

    // Per-worker accumulator. Partner sums and products are added limb-wise into 128-bit
    // cells without carry propagation (each add is < 2^64, far fewer than 2^64 adds), and
    // carried once at the end.
    private sealed class ExactAcc(MeanderClass cls, int limbs, int cols = 1)
    {
        public readonly UInt128[] Acc = new UInt128[2 * limbs + 2];
        public readonly UInt128[] S128 = new UInt128[(long)limbs * cols];
        public readonly ulong[] S = new ulong[limbs + 1];
        public readonly MeanderGen Gen = new(cls);

        public BigInteger Value()
        {
            BigInteger v = BigInteger.Zero;
            for (int i = Acc.Length - 1; i >= 0; i--) v = (v << 64) + (BigInteger)Acc[i];
            return v;
        }
    }

    /// <summary>One class's columns [J0, J0 + Cols), small enough to hold in RAM; First = its first position in the rung.</summary>
    private sealed record ExactGroup(int K, int Rows, int J0, int Cols, long First);

    /// <summary>
    /// a(n) = f^T J R f exactly from ready rung <paramref name="rung"/> (stored in join order). Group by
    /// group: read the digits, evaluate them into G[s][col] = f(s on P_col) and H[s][col] = f(s on
    /// reverse(P_col)), and join as the modular join does. The next group loads during the join, so
    /// two groups of <paramref name="groupBytes"/> each are in RAM.
    /// </summary>
    internal unsafe BigInteger ExactJoin(ResidueLadder lad, int rung, long groupBytes, ParallelOptions opts, Action<string>? log)
    {
        // Test hook: SAP_EJ_FAIL=1 aborts here (as a crash would), to test that a rerun resumes into the join.
        if (Environment.GetEnvironmentVariable("SAP_EJ_FAIL") == "1")
            throw new OperationCanceledException("test stop before the exact join");
        var order = MiddleOrder;
        int L = lad.ExactLimbs(rung, out _);
        var groups = new List<ExactGroup>();
        for (int c = 0; c < order.K.Length; c++)
        {
            int rows = order.Rows[c], all = order.Pats[c].Length;
            int cap = (int)Math.Clamp(groupBytes / (2L * rows * L * 8), 1, all);
            for (int j0 = 0; j0 < all; j0 += cap)
                groups.Add(new ExactGroup(order.K[c], rows, j0, Math.Min(cap, all - j0), order.Base[c] + 2L * rows * j0));
        }
        long cells = groups.Max(g => (long)g.Rows * g.Cols * L);
        var bufs = new (ulong[] G, ulong[] H)[] { (new ulong[cells], new ulong[cells]), (new ulong[cells], new ulong[cells]) };

        double Load(int g)
        {
            long t = Stopwatch.GetTimestamp();
            var gr = groups[g];
            var (G, H) = bufs[g & 1];
            lad.ExactRange(rung, gr.First, gr.First + 2L * gr.Rows * gr.Cols, opts, (start, len, vals) =>
            {
                fixed (ulong* gp = G, hp = H, v0 = vals)
                {
                    long off = start - gr.First, half = off / gr.Rows;
                    int s = (int)(off % gr.Rows);
                    ulong* v = v0;
                    for (int i = 0; i < len; half++, s = 0)
                    {
                        ulong* dst = ((half & 1) == 0 ? gp : hp) + ((long)s * gr.Cols + half / 2) * L;
                        for (; s < gr.Rows && i < len; s++, i++, dst += (long)gr.Cols * L)
                            for (int t = 0; t < L; t++) dst[t] = *v++;
                    }
                }
            });
            return Stopwatch.GetElapsedTime(t).TotalSeconds;
        }

        var sw = Stopwatch.StartNew();
        BigInteger total = BigInteger.Zero;
        double tLoad = 0, tWait = 0, tJoin = 0;
        Task<double> next = Task.Run(() => Load(0));
        try
        {
            for (int g = 0; g < groups.Count; g++)
            {
                long t = Stopwatch.GetTimestamp();
                tLoad += next.GetAwaiter().GetResult();
                tWait += Stopwatch.GetElapsedTime(t).TotalSeconds;
                if (g + 1 < groups.Count) { int gn = g + 1; next = Task.Run(() => Load(gn)); }
                t = Stopwatch.GetTimestamp();
                total += JoinGroup(groups[g], bufs[g & 1].G, bufs[g & 1].H, L, opts);
                tJoin += Stopwatch.GetElapsedTime(t).TotalSeconds;
            }
        }
        catch { try { next.Wait(); } catch (AggregateException) { } throw; }
        log?.Invoke($"exact join: {order.Count:N0} states, {L} limbs, {groups.Count} groups in {sw.Elapsed.TotalSeconds:F2}s " +
                    $"(loads {tLoad:F2}s, waited for them {tWait:F2}s, joins {tJoin:F2}s)");
        return 2 * total;   // P and reverse(P) contribute equally
    }

    /// <summary>One group's sum over its columns and rows s of G[s][col] * sum_{r partner of s} H[r][col].</summary>
    private BigInteger JoinGroup(ExactGroup gr, ulong[] G, ulong[] H, int L, ParallelOptions opts)
    {
        int threads = opts.MaxDegreeOfParallelism > 0 ? opts.MaxDegreeOfParallelism : Environment.ProcessorCount;
        bool fly = MitmForceFly || gr.K > MitmListMaxK;
        var (cls, _, lists) = MitmClass(gr.K, fly, opts, kk => Patterns(_n, kk, true), out _);
        int rows = gr.Rows, cols = gr.Cols;
        // Column batch: H[*][batch] near 4 MB, so the partner sums stay in cache. Generated partner
        // lists (large k) are expensive, so those take every column at once.
        int w = lists is null ? cols : (int)Math.Clamp((4L << 20) / ((long)rows * L * 8), 1, cols);
        int batches = (cols + w - 1) / w;
        BigInteger total = BigInteger.Zero;
        object gate = new();
        if (batches >= 4 * threads)
        {
            Parallel.For(0, batches, opts, () => new ExactAcc(cls, L, w), (b, _, a) =>
            {
                EvalGroup(G, H, cols, L, b * w, Math.Min(w, cols - b * w), 0, rows, lists, a);
                return a;
            }, a => { var v = a.Value(); lock (gate) total += v; });
            return total;
        }
        const int RowChunk = 64;
        int chunks = (rows + RowChunk - 1) / RowChunk;
        for (int b = 0; b < batches; b++)
        {
            int c0 = b * w, wc = Math.Min(w, cols - c0);
            Parallel.For(0, chunks, opts, () => new ExactAcc(cls, L, w), (c, _, a) =>
            {
                EvalGroup(G, H, cols, L, c0, wc, c * RowChunk, Math.Min(rows, (c + 1) * RowChunk), lists, a);
                return a;
            }, a => { var v = a.Value(); lock (gate) total += v; });
        }
        return total;
    }

    /// <summary>acc += sum over rows s in [s0, s1) and columns [c0, c0+wc) of G[s][col] * sum_{r partner of s} H[r][col].</summary>
    private static unsafe void EvalGroup(ulong[] G, ulong[] H, int cols, int L, int c0, int wc, int s0, int s1, int[][]? lists, ExactAcc a)
    {
        long stride = (long)cols * L;
        int span = wc * L;
        ulong[] S = a.S;
        fixed (ulong* gp = G, hp = H)
        fixed (UInt128* s128 = a.S128, acc = a.Acc)
        {
            for (int s = s0; s < s1; s++)
            {
                ReadOnlySpan<int> part = lists is not null ? lists[s] : a.Gen.Partners(s);
                if (part.Length == 0) continue;
                new Span<UInt128>(s128, span).Clear();
                foreach (int r in part)
                {
                    ulong* h = hp + r * stride + (long)c0 * L;
                    for (int t = 0; t < span; t++) s128[t] += h[t];
                }
                ulong* grow = gp + s * stride + (long)c0 * L;
                for (int jj = 0; jj < wc; jj++)
                {
                    UInt128* sc = s128 + jj * L;
                    UInt128 carry = 0;
                    for (int i = 0; i < L; i++)
                    {
                        UInt128 v = sc[i] + carry;
                        S[i] = (ulong)v;
                        carry = v >> 64;
                    }
                    S[L] = (ulong)carry;
                    ulong* g = grow + jj * L;
                    for (int i = 0; i < L; i++)
                    {
                        ulong gi = g[i];
                        if (gi == 0) continue;
                        for (int t = 0; t <= L; t++)
                        {
                            ulong hi = Math.BigMul(gi, S[t], out ulong lo);
                            acc[i + t] += lo;
                            acc[i + t + 1] += hi;
                        }
                    }
                }
            }
        }
    }
}
