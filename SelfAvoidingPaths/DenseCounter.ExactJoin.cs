using System.Buffers.Binary;
using System.Diagnostics;
using System.Numerics;
using System.Runtime.InteropServices;
using System.Runtime.Intrinsics.X86;
using Microsoft.Win32.SafeHandles;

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
// Two modes: the exact vector held in RAM (count x limbs x 8 bytes: ~2.2 GB at
// n = 20), or, when that is too big (n = 24: ~160 GB), class-ordered group files on
// disk that the join reads one at a time (ExactJoinBuckets, below).

public sealed partial class DenseCounter
{
    /// <summary>An exact row vector: <see cref="Limbs"/> little-endian 64-bit limbs per state, in code order.</summary>
    internal sealed unsafe class ExactVector : IDisposable
    {
        public ulong* P { get; private set; }
        public readonly int Limbs;
        public readonly long Count;

        public ExactVector(long count, int limbs)
        {
            Count = count;
            Limbs = limbs;
            P = (ulong*)NativeMemory.AllocZeroed((nuint)(count * limbs), sizeof(ulong));
        }

        public void Dispose()
        {
            if (P != null) NativeMemory.Free(P);
            P = null;
        }
    }

    // Gathered rows of one occupancy pattern P: G[s] = f(s on P), H[s] = f(s on reverse(P)), L limbs each.
    private sealed class ExactBatch(int rows, int limbs)
    {
        public readonly ulong[] G = new ulong[(long)rows * limbs], H = new ulong[(long)rows * limbs];
    }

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

    /// <summary>a(n) = f^T J R f exactly, from the exact middle-row vector (even n).</summary>
    internal unsafe BigInteger ExactJoin(ExactVector f, ParallelOptions opts, Action<string>? log = null)
    {
        if (_n % 2 != 0) throw new NotSupportedException("--exact-join: even n only");
        int n = _n, L = f.Limbs, threads = opts.MaxDegreeOfParallelism > 0 ? opts.MaxDegreeOfParallelism : Environment.ProcessorCount;
        BigInteger total = BigInteger.Zero;
        object gate = new();
        for (int k = 1; k <= n; k += 2)
        {
            bool fly = MitmForceFly || k > MitmListMaxK;
            var (cls, pats, lists) = MitmClass(k, fly, opts, kk => Patterns(n, kk, true), out _);
            int rows = cls.Count;
            if (pats.Length >= 4 * threads)
            {
                // many patterns: one pattern per work item
                Parallel.For(0, pats.Length, opts, () => (new ExactBatch(rows, L), new ExactAcc(cls, L)), (j, _, w) =>
                {
                    GatherExact(f, cls, pats[j], 0, rows, w.Item1);
                    EvalExact(w.Item1, 0, rows, L, lists, w.Item2);
                    return w;
                }, w => { var v = w.Item2.Value(); lock (gate) total += v; });
                continue;
            }
            // few patterns with many rows: share one batch, split its rows
            const int RowChunk = 64;
            int chunks = (rows + RowChunk - 1) / RowChunk;
            var batch = new ExactBatch(rows, L);
            foreach (int p in pats)
            {
                Parallel.For(0, chunks, opts, c => GatherExact(f, cls, p, c * RowChunk, Math.Min(rows, (c + 1) * RowChunk), batch));
                Parallel.For(0, chunks, opts, () => new ExactAcc(cls, L), (c, _, a) =>
                {
                    EvalExact(batch, c * RowChunk, Math.Min(rows, (c + 1) * RowChunk), L, lists, a);
                    return a;
                }, a => { var v = a.Value(); lock (gate) total += v; });
            }
        }
        return 2 * total;   // P and reverse(P) contribute equally (even n: no P is its own reverse)
    }

    private unsafe void GatherExact(ExactVector f, MeanderClass cls, int pattern, int s0, int s1, ExactBatch b)
    {
        int L = f.Limbs;
        ulong mp = Spread(pattern), mr = Spread(Reverse(pattern, _n));
        ulong* fp = f.P;
        for (int s = s0; s < s1; s++)
        {
            ulong* g = fp + _mc.Encode(new Mate(Deposit(cls.Mini[s], mp))) * L;
            ulong* h = fp + _mc.Encode(new Mate(Deposit(cls.Mini[s], mr))) * L;
            long o = (long)s * L;
            for (int i = 0; i < L; i++) { b.G[o + i] = g[i]; b.H[o + i] = h[i]; }
        }
    }

    // ------------------------------------------------------------ on-disk groups (n = 24)
    //
    // The join only ever needs, together, the states of one occupancy pattern P and of
    // reverse(P). Every state's occupancy Q has odd popcount and, for even n, Q != reverse(Q),
    // so each state belongs to exactly one such pair {P, reverse(P)} with P < reverse(P).
    // Pairs are cut into groups (one class k, a contiguous range of its patterns as columns),
    // each sized to fit in RAM.
    //   Pass 1 (regroup): stream the rung in code order as exact values and append every state
    //     to its group's file as a (slot, value) record. Appends go through per-thread buffers
    //     to offsets reserved with one atomic add, so the disk sees large sequential writes,
    //     never scattered ones (delayed placement, as in Korf's external-memory search).
    //   Pass 2: per group, read its file (the next group's file is read in the background),
    //     place the records into G[s][col] = f(s on P_col) and H[s][col] = f(s on reverse(P_col)),
    //     and join, as the modular join does with gathered column batches.
    // Disk: the group files (~count x (4 + value bytes)) live next to the rung's digit files.

    private sealed record ExactGroup(int K, int Rows, int J0, int Cols);

    private sealed class GroupRouter(int groups)
    {
        public readonly byte[]?[] Buf = new byte[groups][];
        public readonly int[] Fill = new int[groups];
    }

    /// <summary>Bytes of free space the group files need for ready rung k (approximate: padding codes excluded).</summary>
    internal static long ExactBucketBytes(ResidueLadder lad, int k)
    {
        lad.ExactLimbs(k, out int vb);
        return lad.StateCount * (4L + vb);
    }

    /// <summary>a(n) = f^T J R f exactly from ready rung <paramref name="rung"/>, through class-ordered group files.</summary>
    internal unsafe BigInteger ExactJoinBuckets(ResidueLadder lad, int rung, long groupBytes, ParallelOptions opts, Action<string>? log)
    {
        int n = _n;
        if (n % 2 != 0) throw new NotSupportedException("--exact-join: even n only");
        int L = lad.ExactLimbs(rung, out int vb);
        int rec = 4 + vb;

        // ---- plan: classes, pair ids, groups
        var cls = new MeanderClass[n + 1];
        var pairOf = new int[1 << n];
        Array.Fill(pairOf, -1);
        var groups = new List<ExactGroup>();
        var pairGroup = new List<int>();
        var pairCol = new List<int>();
        for (int k = 1; k <= n; k += 2)
        {
            var c = cls[k] = new MeanderClass(k);
            int rows = c.Count;
            int[] pats = Patterns(n, k, true);
            long perCol = 2L * rows;
            long cap = Math.Max(1, Math.Min(groupBytes / (perCol * L * 8), 1_900_000_000L / (perCol * rec)));
            for (int j0 = 0; j0 < pats.Length; j0 += (int)cap)
            {
                int cols = (int)Math.Min(cap, pats.Length - j0);
                int g = groups.Count;
                groups.Add(new ExactGroup(k, rows, j0, cols));
                for (int j = j0; j < j0 + cols; j++)
                {
                    int pid = pairGroup.Count;
                    pairGroup.Add(g);
                    pairCol.Add(j - j0);
                    pairOf[pats[j]] = pid * 2;
                    pairOf[Reverse(pats[j], n)] = pid * 2 + 1;
                }
            }
        }
        var gs = groups.ToArray();
        int[] pg = [.. pairGroup], pc = [.. pairCol];

        string dir = lad.Dir;
        string GroupPath(int g) => Path.Combine(dir, $"sapexact_{n}_g{g}.bin");
        foreach (string f in Directory.EnumerateFiles(dir, $"sapexact_{n}_g*.bin")) File.Delete(f);
        var handles = new SafeFileHandle?[gs.Length];
        try
        {
            // ---- pass 1: regroup
            var sw = Stopwatch.StartNew();
            for (int g = 0; g < gs.Length; g++)
                handles[g] = File.OpenHandle(GroupPath(g), FileMode.Create, FileAccess.ReadWrite, FileShare.Read, FileOptions.None,
                    2L * gs[g].Rows * gs[g].Cols * rec);
            var glen = new long[gs.Length];
            long blocks = _mc.CodeSizeL;
            var bases = new long[blocks];
            for (long b = 0; b < blocks; b++) bases[b] = _mc.Table(b).Base;
            const int BufBytes = 1 << 16;
            using var routers = new ThreadLocal<GroupRouter>(() => new GroupRouter(gs.Length), trackAllValues: true);
            long bad = 0;

            void Flush(GroupRouter r, int g)
            {
                int fill = r.Fill[g];
                if (fill == 0) return;
                long off = Interlocked.Add(ref glen[g], fill) - fill;
                RandomAccess.Write(handles[g]!, r.Buf[g].AsSpan(0, fill), off);
                r.Fill[g] = 0;
            }

            lad.ExactChunks(rung, opts, (start, len, vals) =>
            {
                var r = routers.Value!;
                long end = start + len;
                long b = Array.BinarySearch(bases, start);
                if (b < 0) b = Math.Max(0, ~b - 1);
                fixed (ulong* v0 = vals)
                {
                    for (; b < blocks && bases[b] < end; b++)
                    {
                        ref readonly var tbl = ref _mc.Table(b);
                        long lo = Math.Max(start, tbl.Base), hi = Math.Min(end, tbl.Base + tbl.Size);
                        for (long c = lo; c < hi; c++)
                        {
                            ulong id = tbl.MateL.Id | tbl.MateR[c - tbl.Base].Id;
                            ulong occ = Extract(id | id >> 1, 0x5555_5555_5555_5555UL);   // bit p: position p occupied
                            int po = pairOf[occ];
                            int k = BitOperations.PopCount(occ);
                            int s = po < 0 ? -1 : cls[k].Rank[ReverseLow((uint)Extract(Extract(id >> 1, 0x5555_5555_5555_5555UL), occ), k)];
                            if (s < 0) { Interlocked.Increment(ref bad); continue; }
                            int pid = po >> 1, side = po & 1, g = pg[pid];
                            var gr = gs[g];
                            uint slot = (uint)(((long)side * gr.Rows + s) * gr.Cols + pc[pid]);
                            byte[] buf = r.Buf[g] ??= new byte[BufBytes];
                            if (r.Fill[g] + rec > BufBytes) Flush(r, g);
                            int at = r.Fill[g];
                            BinaryPrimitives.WriteUInt32LittleEndian(buf.AsSpan(at), slot);
                            new ReadOnlySpan<byte>(v0 + (c - start) * L, vb).CopyTo(buf.AsSpan(at + 4));
                            r.Fill[g] = at + rec;
                        }
                    }
                }
            });
            foreach (var r in routers.Values)
                for (int g = 0; g < gs.Length; g++) Flush(r, g);
            if (bad != 0) throw new InvalidOperationException($"exact join: {bad} states did not map to a join slot (internal error)");
            for (int g = 0; g < gs.Length; g++)
            {
                handles[g]!.Dispose();
                handles[g] = null;
                long want = 2L * gs[g].Rows * gs[g].Cols * rec;
                if (glen[g] != want) throw new InvalidOperationException($"exact join: group {g} has {glen[g]} bytes, expected {want}");
            }
            double tRegroup = sw.Elapsed.TotalSeconds;
            // Test hook: SAP_EJ_FAIL=1 aborts here (as a crash would), to test that a rerun resumes into the join.
            if (Environment.GetEnvironmentVariable("SAP_EJ_FAIL") == "1")
                throw new OperationCanceledException("test stop after the exact-join regroup");
            log?.Invoke($"exact join: regrouped {lad.StateCount:N0} states into {gs.Length} group files ({glen.Sum() / 1e9:F2} GB, " +
                        $"{vb} B/value) in {tRegroup:F1}s");

            // ---- pass 2: join group by group, reading the next group's file ahead
            sw.Restart();
            long maxCells = gs.Max(g => (long)g.Rows * g.Cols * L);
            var G = new ulong[maxCells];
            var H = new ulong[maxCells];
            BigInteger total = BigInteger.Zero;
            double tWait = 0, tPlace = 0;
            Task<byte[]> next = Task.Run(() => File.ReadAllBytes(GroupPath(0)));
            for (int g = 0; g < gs.Length; g++)
            {
                long tw = Stopwatch.GetTimestamp();
                byte[] data = next.Result;
                tWait += Stopwatch.GetElapsedTime(tw).TotalSeconds;
                File.Delete(GroupPath(g));
                if (g + 1 < gs.Length) { int gn = g + 1; next = Task.Run(() => File.ReadAllBytes(GroupPath(gn))); }
                var gr = gs[g];
                long half = (long)gr.Rows * gr.Cols;
                long tp = Stopwatch.GetTimestamp();
                Array.Clear(G, 0, (int)(half * L));
                Array.Clear(H, 0, (int)(half * L));
                long recs = data.Length / rec;
                const int PlaceChunk = 1 << 16;
                Parallel.For(0L, (recs + PlaceChunk - 1) / PlaceChunk, opts, ch =>
                {
                    long e = Math.Min(recs, (ch + 1) * PlaceChunk);
                    fixed (byte* d0 = data)
                    fixed (ulong* gp = G, hp = H)
                    {
                        for (long i = ch * PlaceChunk; i < e; i++)
                        {
                            byte* p = d0 + i * rec;
                            uint slot = BinaryPrimitives.ReadUInt32LittleEndian(new ReadOnlySpan<byte>(p, 4));
                            ulong* dst = slot < half ? gp + slot * L : hp + (slot - half) * L;
                            Buffer.MemoryCopy(p + 4, dst, (long)L * 8, vb);
                        }
                    }
                });
                tPlace += Stopwatch.GetElapsedTime(tp).TotalSeconds;
                total += JoinGroup(gr, G, H, L, opts);
            }
            log?.Invoke($"exact join: {gs.Length} groups joined in {sw.Elapsed.TotalSeconds:F1}s " +
                        $"(waiting for reads {tWait:F1}s, placing {tPlace:F1}s)");
            return 2 * total;   // P and reverse(P) contribute equally
        }
        finally
        {
            foreach (var h in handles) h?.Dispose();
            foreach (string f in Directory.EnumerateFiles(dir, $"sapexact_{n}_g*.bin")) File.Delete(f);
        }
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

    private static ulong Extract(ulong v, ulong mask)
    {
        if (Bmi2.X64.IsSupported) return Bmi2.X64.ParallelBitExtract(v, mask);
        ulong r = 0;
        for (ulong bb = 1; mask != 0; mask &= mask - 1, bb <<= 1)
            if ((v & mask & (~mask + 1)) != 0) r |= bb;
        return r;
    }

    /// <summary>The low k bits of v in reverse order.</summary>
    private static int ReverseLow(uint v, int k)
    {
        uint r = 0;
        for (int i = 0; i < k; i++, v >>= 1) r = (r << 1) | (v & 1);
        return (int)r;
    }

    /// <summary>acc += sum over rows s in [s0, s1) of G[s] * sum_{r partner of s} H[r].</summary>
    private static void EvalExact(ExactBatch b, int s0, int s1, int L, int[][]? lists, ExactAcc a)
    {
        ulong[] G = b.G, H = b.H, S = a.S;
        UInt128[] s128 = a.S128, acc = a.Acc;
        for (int s = s0; s < s1; s++)
        {
            ReadOnlySpan<int> part = lists is not null ? lists[s] : a.Gen.Partners(s);
            if (part.Length == 0) continue;
            Array.Clear(s128);
            foreach (int r in part)
            {
                long o = (long)r * L;
                for (int i = 0; i < L; i++) s128[i] += H[o + i];
            }
            UInt128 carry = 0;
            for (int i = 0; i < L; i++)
            {
                UInt128 v = s128[i] + carry;
                S[i] = (ulong)v;
                carry = v >> 64;
            }
            S[L] = (ulong)carry;
            long go = (long)s * L;
            for (int i = 0; i < L; i++)
            {
                ulong gi = G[go + i];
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
