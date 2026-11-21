using System.Numerics;
using System.Runtime.InteropServices;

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
// Prototype: the exact vector is held in RAM (count x limbs x 8 bytes: ~2.2 GB at
// n = 20), so this is for n <= 20. At n = 24 (~150 GB) the rung build would write
// f into class-ordered bucket files instead and the join would stream them.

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
    private sealed class ExactAcc(MeanderClass cls, int limbs)
    {
        public readonly UInt128[] Acc = new UInt128[2 * limbs + 2];
        public readonly UInt128[] S128 = new UInt128[limbs];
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
