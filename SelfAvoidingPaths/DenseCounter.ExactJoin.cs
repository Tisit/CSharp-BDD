using System.Diagnostics;
using System.Numerics;
using System.Runtime.Intrinsics;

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

    // Per-worker accumulator. Products are added limb-wise into 128-bit cells without carry
    // propagation (each add is < 2^64, far fewer than 2^64 adds), and carried once at the end.
    private sealed class ExactAcc(MeanderClass cls, int limbs, int digits, int cols)
    {
        public readonly UInt128[] Acc = new UInt128[2 * limbs + 2];
        public readonly ulong[] Sum = new ulong[(long)digits * cols];   // partner sums, D digits per column
        public readonly ulong[] S = new ulong[limbs + 2];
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
        int L = lad.ExactLimbs(rung, out int bits);
        // H is kept as digits of W bits, so that adding up to `rows` partners cannot overflow a lane.
        int W = 64 - (32 - BitOperations.LeadingZeroCount((uint)order.Rows.Max())), D = (bits + W - 1) / W;
        ulong mask = (1UL << W) - 1;
        var groups = new List<ExactGroup>();
        for (int c = 0; c < order.K.Length; c++)
        {
            int rows = order.Rows[c], all = order.Pats[c].Length;
            int cap = (int)Math.Clamp(groupBytes / ((long)rows * (L + D) * 8), 1, all);
            for (int j0 = 0; j0 < all; j0 += cap)
                groups.Add(new ExactGroup(order.K[c], rows, j0, Math.Min(cap, all - j0), order.Base[c] + 2L * rows * j0));
        }
        long cells = groups.Max(g => (long)g.Rows * g.Cols);
        var bufs = new (ulong[] G, ulong[] H)[] { (new ulong[cells * L], new ulong[cells * D]), (new ulong[cells * L], new ulong[cells * D]) };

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
                        long cell = (long)s * gr.Cols + half / 2;
                        if ((half & 1) == 0)
                            for (; s < gr.Rows && i < len; s++, i++, cell += gr.Cols, v += L)
                                for (int t = 0; t < L; t++) gp[cell * L + t] = v[t];
                        else
                            for (; s < gr.Rows && i < len; s++, i++, cell += gr.Cols, v += L)
                                for (int d = 0; d < D; d++)
                                {
                                    int word = d * W >> 6, sh = d * W & 63;
                                    ulong x = v[word] >> sh;
                                    if (sh > 64 - W && word + 1 < L) x |= v[word + 1] << (64 - sh);
                                    hp[cell * D + d] = x & mask;
                                }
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
                total += JoinGroup(groups[g], bufs[g & 1].G, bufs[g & 1].H, L, D, W, opts);
                tJoin += Stopwatch.GetElapsedTime(t).TotalSeconds;
            }
        }
        catch { try { next.Wait(); } catch (AggregateException) { } throw; }
        log?.Invoke($"exact join: {order.Count:N0} states, {L} limbs ({D} x {W}-bit digits), {groups.Count} groups in {sw.Elapsed.TotalSeconds:F2}s " +
                    $"(loads {tLoad:F2}s, waited for them {tWait:F2}s, joins {tJoin:F2}s)");
        return 2 * total;   // P and reverse(P) contribute equally
    }

    // SAP_EJ_BATCH_KB: partner rows of one column batch, sized for the cache.
    private static readonly long ExactBatchBytes =
        (long.TryParse(Environment.GetEnvironmentVariable("SAP_EJ_BATCH_KB"), out long eb) && eb > 0 ? eb : 2048) << 10;

    /// <summary>One group's sum over its columns and rows s of G[s][col] * sum_{r partner of s} H[r][col].</summary>
    private BigInteger JoinGroup(ExactGroup gr, ulong[] G, ulong[] H, int L, int D, int W, ParallelOptions opts)
    {
        int threads = opts.MaxDegreeOfParallelism > 0 ? opts.MaxDegreeOfParallelism : Environment.ProcessorCount;
        bool fly = MitmForceFly || gr.K > MitmListMaxK;
        var (cls, _, lists) = MitmClass(gr.K, fly, opts, kk => Patterns(_cols, kk, true), out _);
        int rows = gr.Rows, cols = gr.Cols;
        // Column batch: its H rows are packed into a buffer of about ExactBatchBytes, so the partner
        // sums (random rows) stay in cache instead of striding through the whole group. At least 4
        // columns, so that the row additions vectorize.
        int w = (int)Math.Clamp(ExactBatchBytes / ((long)rows * D * 8), Math.Min(4, cols), cols);
        int batches = (cols + w - 1) / w;
        BigInteger total = BigInteger.Zero;
        object gate = new();
        if (lists is not null && batches >= 4 * threads)
        {
            Parallel.For(0, batches, opts, () => (new ExactAcc(cls, L, D, w), new ulong[(long)rows * w * D]), (b, _, st) =>
            {
                int c0 = b * w, wc = Math.Min(w, cols - c0);
                PackRows(H, cols, D, c0, wc, 0, rows, st.Item2);
                EvalGroup(G, st.Item2, cols, L, D, W, c0, wc, 0, rows, lists, st.Item1);
                return st;
            }, st => { var v = st.Item1.Value(); lock (gate) total += v; });
            return total;
        }
        const int RowChunk = 64;
        int chunks = (rows + RowChunk - 1) / RowChunk;
        if (lists is null) (w, batches) = (cols, 1);   // generating the partner lists (large k) dominates: do it once
        var pack = new ulong[(long)rows * w * D];
        for (int b = 0; b < batches; b++)
        {
            int c0 = b * w, wc = Math.Min(w, cols - c0);
            Parallel.For(0, chunks, opts, c => PackRows(H, cols, D, c0, wc, c * RowChunk, Math.Min(rows, (c + 1) * RowChunk), pack));
            Parallel.For(0, chunks, opts, () => new ExactAcc(cls, L, D, w), (c, _, a) =>
            {
                EvalGroup(G, pack, cols, L, D, W, c0, wc, c * RowChunk, Math.Min(rows, (c + 1) * RowChunk), lists, a);
                return a;
            }, a => { var v = a.Value(); lock (gate) total += v; });
        }
        return total;
    }

    /// <summary>Rows [s0, s1) of columns [c0, c0 + wc) of H, copied to a buffer of row stride wc * D.</summary>
    private static void PackRows(ulong[] H, int cols, int D, int c0, int wc, int s0, int s1, ulong[] pack)
    {
        for (int s = s0; s < s1; s++)
            Array.Copy(H, ((long)s * cols + c0) * D, pack, (long)s * wc * D, wc * D);
    }

    /// <summary>
    /// acc += sum over rows s in [s0, s1) and columns [c0, c0+wc) of G[s][col] * sum_{r partner of s} H[r][col].
    /// H (packed, columns [c0, c0+wc) only) holds D digits of W bits per value, one per 64-bit lane, with enough headroom that a whole
    /// partner sum needs no carries: plain vector adds. The sum is then put back into 64-bit limbs
    /// and multiplied by G (L limbs per value) once per (s, col).
    /// </summary>
    private static unsafe void EvalGroup(ulong[] G, ulong[] H, int cols, int L, int D, int W, int c0, int wc, int s0, int s1, int[][]? lists, ExactAcc a)
    {
        int span = wc * D;            // also H's row stride: it is the packed batch
        ulong[] S = a.S;
        fixed (ulong* gp = G, hp = H, sum = a.Sum)
        fixed (UInt128* acc = a.Acc)
        {
            for (int s = s0; s < s1; s++)
            {
                ReadOnlySpan<int> part = lists is not null ? lists[s] : a.Gen.Partners(s);
                if (part.Length == 0) continue;
                new Span<ulong>(sum, span).Clear();
                int i = 0;
                for (; i + 4 <= part.Length; i += 4)
                    AddRows4(sum, hp + part[i] * (long)span, hp + part[i + 1] * (long)span, hp + part[i + 2] * (long)span, hp + part[i + 3] * (long)span, span);
                for (; i < part.Length; i++) AddRow(sum, hp + part[i] * (long)span, span);

                ulong* g = gp + ((long)s * cols + c0) * L;
                ulong* sc = sum;
                for (int jj = 0; jj < wc; jj++, g += L, sc += D)
                {
                    Array.Clear(S);
                    for (int d = 0; d < D; d++)
                    {
                        int word = d * W >> 6, sh = d * W & 63;
                        UInt128 v = (UInt128)sc[d] << sh;
                        for (int t = word; v != 0; t++)
                        {
                            v += S[t];
                            S[t] = (ulong)v;
                            v >>= 64;
                        }
                    }
                    for (int u = 0; u < L; u++)
                    {
                        ulong gu = g[u];
                        if (gu == 0) continue;
                        for (int t = 0; t <= L; t++)
                        {
                            ulong hi = Math.BigMul(gu, S[t], out ulong lo);
                            acc[u + t] += lo;
                            acc[u + t + 1] += hi;
                        }
                    }
                }
            }
        }
    }

    private static unsafe void AddRows4(ulong* sum, ulong* a, ulong* b, ulong* c, ulong* d, int n)
    {
        int i = 0;
        if (Vector256.IsHardwareAccelerated)
            for (; i + 4 <= n; i += 4)
                Vector256.Store(Vector256.Load(sum + i) + (Vector256.Load(a + i) + Vector256.Load(b + i))
                    + (Vector256.Load(c + i) + Vector256.Load(d + i)), sum + i);
        for (; i < n; i++) sum[i] += a[i] + b[i] + c[i] + d[i];
    }

    private static unsafe void AddRow(ulong* sum, ulong* a, int n)
    {
        int i = 0;
        if (Vector256.IsHardwareAccelerated)
            for (; i + 4 <= n; i += 4) Vector256.Store(Vector256.Load(sum + i) + Vector256.Load(a + i), sum + i);
        for (; i < n; i++) sum[i] += a[i];
    }
}
