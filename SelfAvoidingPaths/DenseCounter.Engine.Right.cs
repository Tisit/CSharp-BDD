using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using System.Runtime.Intrinsics;
using System.Runtime.Intrinsics.X86;

namespace SelfAvoidingPaths;

// Updates in the right half of the frontier (p < RightWidth): tables, scalar and 12-bit AVX2 loops.

public sealed partial class DenseCounter
{
    private sealed partial class Engine<TArith, TStore>
    {
        // ---- table-driven form of the p < RightWidth update ----
        //
        // For p < RightWidth every transition depends only on the right mate
        // (and p): the left half is block-fixed, so each target code is a
        // block-invariant base (block.Base for the value array, dBase for the
        // deferred array) plus an offset that is a pure function of
        // (p, split height h, right-mate index i). Those offsets are tabulated
        // once per counter: one ulong per (p, h, i), laid out in MateR order so
        // the update streams it exactly like it used to stream MateR, instead of
        // doing the pair decode, the paren-matching scans (the dominant branch
        // mispredicts in the VTune profile) and the random _codeR gathers per state.
        //   bits 0..2   kind (RtNone/RtNN/RtSwap/RtEmit/RtEscape)
        //   bits 3..7   escape only: unmatched ')' count carried into the left half
        //   bits 8..35  A: value-array offset (NN/swap: cc; emit/escape at p == 1: target)
        //   bits 36..63 D: deferred offset (NN/swap: d; emit/escape at p > 1: target)
        // Offsets are within one right-half block (< 3^16 even at width 32), so 28 bits suffice.
        private const int RtNone = 0, RtNN = 1, RtSwap = 2, RtEmit = 3, RtEscape = 4;
        private const ulong RtMask28 = (1UL << 28) - 1;

        private static ulong RtPack(int kind, long a, long d, int esc = 0)
        {
            if ((ulong)a > RtMask28 || (ulong)d > RtMask28 || (uint)esc > 31)
                throw new InvalidOperationException("transition-table field overflow");
            return (ulong)kind | ((ulong)esc << 3) | ((ulong)a << 8) | ((ulong)d << 36);
        }

        private static ulong[][][] BuildRightTransitions(MateCodec mc, MateCodec wc)
        {
            int wR = mc.RightWidth;
            var rt = new ulong[wR][][];            // index p in 1..wR-1; [0] unused
            for (int p = 1; p < wR; p++)
            {
                rt[p] = new ulong[mc.MaxSplitHeight + 1][];
                for (int h = 0; h <= mc.MaxSplitHeight; h++)
                {
                    Mate[] block = mc.RightBlock(h);
                    var t = rt[p][h] = new ulong[block.Length];
                    for (int i = 0; i < block.Length; i++)
                        t[i] = RightTransition(mc, wc, block[i].Id, p);
                }
            }
            return rt;
        }

        // One table entry: the GGCount transition cases for a right-half pair.
        private static ulong RightTransition(MateCodec mc, MateCodec wc, ulong rightId, int p)
        {
            int wR = mc.RightWidth;
            int pair = RawGetPair(rightId, p);
            switch (pair)
            {
                case MP.NN:
                    return RtPack(RtNN, mc.CodeRAt(RawSetPair(rightId, p, MP.LR)), wc.CodeRAt(RawShrink(rightId, p)));
                case MP.NL:
                case MP.NR:
                    return RtPack(RtSwap, mc.CodeRAt(RawSetPair(rightId, p, pair == MP.NL ? MP.LN : MP.RN)),
                        wc.CodeRAt(RawShrink(rightId, p)));
                case MP.LL:
                {
                    if (p == 1) throw new InvalidOperationException("unexpected '((' at pair (1,0)");
                    ulong r2 = RawSetPair(rightId, p, MP.NN);
                    int q = p - 1, s = 1;
                    while (s > 0)
                    {
                        q--;
                        ulong v = (r2 >> (2 * q)) & 3;
                        if (v == (ulong)MV.L) s++;
                        else if (v == (ulong)MV.R) s--;
                    }
                    r2 = RawSetPos(r2, q, (ulong)MV.L);
                    return RtPack(RtEmit, 0, wc.CodeRAt(RawShrink(r2, p - 1)));
                }
                case MP.RR:
                {
                    ulong r2 = RawSetPair(rightId, p, MP.NN);
                    int q = p, s = 1;
                    while (s > 0)
                    {
                        q++;
                        if (q >= wR)
                        {
                            // Matching '(' is in the left half; s ')'s remain
                            // unmatched. The right half of the result is r2 as is.
                            return p == 1 ? RtPack(RtEscape, mc.CodeRAt(r2), 0, s)
                                          : RtPack(RtEscape, 0, wc.CodeRAt(RawShrink(r2, p - 1)), s);
                        }
                        ulong v = (r2 >> (2 * q)) & 3;
                        if (v == (ulong)MV.L) s--;
                        else if (v == (ulong)MV.R) s++;
                    }
                    r2 = RawSetPos(r2, q, (ulong)MV.R);
                    return p == 1 ? RtPack(RtEmit, mc.CodeRAt(r2), 0)
                                  : RtPack(RtEmit, 0, wc.CodeRAt(RawShrink(r2, p - 1)));
                }
                case MP.RL:
                {
                    ulong r2 = RawSetPair(rightId, p, MP.NN);
                    return p == 1 ? RtPack(RtEmit, mc.CodeRAt(r2), 0)
                                  : RtPack(RtEmit, 0, wc.CodeRAt(RawShrink(r2, p - 1)));
                }
                default:
                    return RtPack(RtNone, 0, 0);
            }
        }

        // Per-(p, h) index lists of the table entries grouped by kind, so the
        // update runs one tight loop per kind instead of a per-state switch
        // (whose indirect jump was the dominant mispredict) and never visits
        // no-op states. Kinds run NN, Swap, Emit, Escape: every emission
        // (Emit/Escape) lands in the deferred slot (or, at p == 1, the value)
        // of an NN state, which must already have consumed that slot this
        // update — so all NN/Swap entries of a block must run before any of
        // its emitters. (The original single pass got this implicitly from the
        // '.', ')', '(' enumeration order, which puts each NN target ahead of
        // its emitter; escaped emissions go to a sibling block of the same
        // group that UpdateGroup visits first.) Within a kind, order is free.
        // (RtKinds itself lives on DenseCounter so every arith shares it.)
        private static RtEntry[][][] BuildRightEntries(ulong[][][] rt, RtKinds[][] rk)
        {
            var re = new RtEntry[rt.Length][][];
            for (int p = 1; p < rt.Length; p++)
            {
                re[p] = new RtEntry[rt[p].Length][];
                for (int h = 0; h < rt[p].Length; h++)
                {
                    RtKinds kinds = rk[p][h];
                    var list = re[p][h] = new RtEntry[kinds.EmitEnd];
                    for (int k = 0; k < kinds.EmitEnd; k++)
                    {
                        int i = kinds.Idx[k];
                        ulong e = rt[p][h][i];
                        list[k] = new RtEntry { I = i, A = (int)((e >> 8) & RtMask28), D = (int)(e >> 36) };
                    }
                }
            }
            return re;
        }

        // Run lists for the 12-bit vector passes. In the recursive ranking the
        // positions below the updated pair are the innermost recursion levels, so
        // a transition maps whole sub-blocks onto sub-blocks in order: consecutive
        // entries whose I, A and D all step by one (runs grow ~2.8x per p, ~350 at
        // p = 9 for n = 20). A run is kept only if it is long enough to vectorize
        // and its A range misses its I range, so doing its entries all at once
        // (reads before writes) matches the sequential loop. Flat pairs (first
        // entry k, length), ascending: [0] = number of NN pairs, then the NN
        // pairs, then the swap pairs (none at p == 1, the row edge's other form).
        private const int MinRun = 16;

        private static int[][][] BuildRightRuns(RtEntry[][][] re, RtKinds[][] rk)
        {
            var rr = new int[re.Length][][];
            for (int p = 1; p < re.Length; p++)
            {
                rr[p] = new int[re[p].Length][];
                for (int h = 0; h < re[p].Length; h++)
                {
                    RtEntry[] l = re[p][h];
                    var runs = new List<int> { 0 };
                    void Scan(int from, int to)
                    {
                        for (int k = from; k < to;)
                        {
                            int j = k + 1;
                            while (j < to && l[j].I == l[j - 1].I + 1 && l[j].A == l[j - 1].A + 1 && l[j].D == l[j - 1].D + 1) j++;
                            int len = j - k;
                            if (len >= MinRun && Math.Abs((long)l[k].A - l[k].I) >= len) { runs.Add(k); runs.Add(len); }
                            k = j;
                        }
                    }
                    Scan(0, rk[p][h].NnEnd);
                    runs[0] = (runs.Count - 1) / 2;
                    if (p > 1) Scan(rk[p][h].NnEnd, rk[p][h].SwapEnd);
                    rr[p][h] = runs.ToArray();
                }
            }
            return rr;
        }

        // Straddle ('.'-left) passes: entries k whose state i = Idx[k], partner
        // offset A[i] and deferred offset lt[i] >> 2 all step by one, within one
        // top-value group (runs ~1000 at n = 20). The passes read and write
        // different buffers for v, the partner block and d, so any run is safe.
        // Flat pairs (first entry k, length), ascending.
        private static int[][] BuildStraddleRuns(StraddleTable[] st, uint[][] lt)
        {
            var sr = new int[st.Length][];
            for (int h = 0; h < st.Length; h++)
            {
                var runs = new List<int>();
                StraddleTable t = st[h];
                if (t is not null)
                {
                    int[] idx = t.Idx;
                    int[] cuts = [0, t.NEnd, t.REnd, idx.Length];
                    for (int g = 0; g < 3; g++)
                        for (int k = cuts[g]; k < cuts[g + 1];)
                        {
                            int j = k + 1;
                            while (j < cuts[g + 1] && idx[j] == idx[j - 1] + 1 && t.A[idx[j]] == t.A[idx[j - 1]] + 1
                                   && (lt[h][idx[j]] >> 2) == (lt[h][idx[j - 1]] >> 2) + 1) j++;
                            if (j - k >= MinRun) { runs.Add(k); runs.Add(j - k); }
                            k = j;
                        }
                }
                sr[h] = runs.ToArray();
            }
            return sr;
        }

        private static RtKinds[][] BuildRightKinds(ulong[][][] rt)
        {
            var rk = new RtKinds[rt.Length][];
            for (int p = 1; p < rt.Length; p++)
            {
                rk[p] = new RtKinds[rt[p].Length];
                for (int h = 0; h < rt[p].Length; h++)
                {
                    ulong[] t = rt[p][h];
                    var lists = new List<int>[5];
                    for (int k = 0; k < 5; k++) lists[k] = new List<int>();
                    for (int i = 0; i < t.Length; i++) lists[(int)(t[i] & 7)].Add(i);
                    var idx = new List<int>();
                    idx.AddRange(lists[RtNN]);
                    int nnEnd = idx.Count;
                    idx.AddRange(lists[RtSwap]);
                    int swapEnd = idx.Count;
                    idx.AddRange(lists[RtEmit]);
                    int emitEnd = idx.Count;
                    idx.AddRange(lists[RtEscape]);
                    rk[p][h] = new RtKinds { Idx = idx.ToArray(), NnEnd = nnEnd, SwapEnd = swapEnd, EmitEnd = emitEnd };
                }
            }
            return rk;
        }

        // Specialized update for p < RightWidth, driven by the precomputed
        // transition table (see BuildRightTransitions) in per-kind passes (see
        // RtKinds for why NN/Swap must precede Emit/Escape). Also gates on zero
        // counts: adding zero is a no-op, so skipping it saves the
        // random-access read-modify-write entirely.
        private void UpdateBlockRight(int p, in MateCodec.CodeTable block, ulong[] tmp)
        {
            var a = _a;                          // locals: lets the JIT keep them in registers
            TStore value = _value, deferred = _deferred;
            int wR = _o._mc.RightWidth;
            long cBase = block.Base;
            long dBase = _o._wc.CodeLRAt(block.MateL.Id >> (2 * wR));
            ulong[] t = _rt[p][block.Height];
            RtKinds rk = _rk[p][block.Height];
            int[] idx = rk.Idx;
            bool edge = p == 1;
            int k = 0;

            if (a.Scalar)
            {
                if (Simd12) UpdateBlockRight12(block, t, rk, idx, _re[p][block.Height], _rr[p][block.Height], cBase, dBase, edge);
                else UpdateBlockRightScalar(block, t, rk, idx, cBase, dBase, edge);
                return;
            }

            for (; k < rk.NnEnd; k++)
            {
                int i = idx[k];
                ulong e = t[i];
                long c = cBase + i;
                long d = dBase + (long)(e >> 36);
                if (!a.IsZero(value, c))
                    a.Add(value, cBase + (long)((e >> 8) & RtMask28), value, c);
                if (!a.IsZero(deferred, d))
                {
                    a.Add(value, c, deferred, d);
                    a.SetZero(deferred, d);
                }
            }

            if (edge)
            {
                for (; k < rk.SwapEnd; k++)
                {
                    int i = idx[k];
                    ulong e = t[i];
                    long c = cBase + i;
                    long d = dBase + (long)(e >> 36);
                    long cc = cBase + (long)((e >> 8) & RtMask28);
                    a.Add(deferred, d, value, cc);
                    a.Add(value, cc, value, c);
                    a.Add(value, c, deferred, d);
                    a.SetZero(deferred, d);
                }
                for (; k < rk.EmitEnd; k++)
                {
                    int i = idx[k];
                    long c = cBase + i;
                    if (a.IsZero(value, c)) continue;
                    a.Add(value, cBase + (long)((t[i] >> 8) & RtMask28), value, c);
                }
            }
            else
            {
                for (; k < rk.SwapEnd; k++)
                {
                    int i = idx[k];
                    ulong e = t[i];
                    long c = cBase + i;
                    long d = dBase + (long)(e >> 36);
                    long cc = cBase + (long)((e >> 8) & RtMask28);
                    if (a.IsZero(value, c) && a.IsZero(value, cc) && a.IsZero(deferred, d)) continue;
                    a.Save(value, c, tmp);
                    a.Add(value, c, value, cc);
                    a.Add(value, c, deferred, d);
                    a.Restore(tmp, deferred, d);
                }
                for (; k < rk.EmitEnd; k++)
                {
                    int i = idx[k];
                    long c = cBase + i;
                    if (a.IsZero(value, c)) continue;
                    a.Add(deferred, dBase + (long)(t[i] >> 36), value, c);
                }
            }

            if (k < idx.Length) EscapeAll(in block, t, idx, k, edge);
        }

        // UpdateBlockRight for single-word counters: each counter is loaded
        // once into a register, combined there, and stored once, instead of
        // re-decoding it per IArith call (the dominant cost of packed 12-bit).
        // Same passes, same order, same arithmetic as the generic form above.
        private void UpdateBlockRightScalar(in MateCodec.CodeTable block, ulong[] t, RtKinds rk, int[] idx,
            long cBase, long dBase, bool edge)
        {
            var a = _a;
            TStore value = _value, deferred = _deferred;
            int k = 0;

            for (; k < rk.NnEnd; k++)
            {
                int i = idx[k];
                ulong e = t[i];
                long c = cBase + i;
                long d = dBase + (long)(e >> 36);
                ulong vc = a.Load(value, c);
                if (vc != 0)
                {
                    long cc = cBase + (long)((e >> 8) & RtMask28);   // cc != c (NN opens an arc)
                    a.Store(value, cc, a.Sum(a.Load(value, cc), vc));
                }
                ulong vd = a.Load(deferred, d);
                if (vd != 0)
                {
                    a.Store(value, c, a.Sum(vc, vd));
                    a.Store(deferred, d, 0);
                }
            }

            if (edge)
            {
                for (; k < rk.SwapEnd; k++)
                {
                    int i = idx[k];
                    ulong e = t[i];
                    long c = cBase + i;
                    long d = dBase + (long)(e >> 36);
                    long cc = cBase + (long)((e >> 8) & RtMask28);
                    // d += cc; cc += c; c += d; d = 0
                    ulong vc = a.Load(value, c), vcc = a.Load(value, cc);
                    ulong vd = a.Sum(a.Load(deferred, d), vcc);
                    a.Store(value, cc, a.Sum(vcc, vc));
                    a.Store(value, c, a.Sum(vc, vd));
                    a.Store(deferred, d, 0);
                }
                for (; k < rk.EmitEnd; k++)
                {
                    int i = idx[k];
                    long c = cBase + i;
                    ulong vc = a.Load(value, c);
                    if (vc == 0) continue;
                    long tg = cBase + (long)((t[i] >> 8) & RtMask28);
                    a.Store(value, tg, a.Sum(a.Load(value, tg), vc));
                }
            }
            else
            {
                for (; k < rk.SwapEnd; k++)
                {
                    int i = idx[k];
                    ulong e = t[i];
                    long c = cBase + i;
                    long d = dBase + (long)(e >> 36);
                    long cc = cBase + (long)((e >> 8) & RtMask28);
                    // tmp = c; c += cc; c += d; d = tmp
                    ulong vc = a.Load(value, c), vcc = a.Load(value, cc), vd = a.Load(deferred, d);
                    if ((vc | vcc | vd) == 0) continue;
                    a.Store(value, c, a.Sum(a.Sum(vc, vcc), vd));
                    a.Store(deferred, d, vc);
                }
                for (; k < rk.EmitEnd; k++)
                {
                    int i = idx[k];
                    long c = cBase + i;
                    ulong vc = a.Load(value, c);
                    if (vc == 0) continue;
                    long tg = dBase + (long)(t[i] >> 36);
                    a.Store(deferred, tg, a.Sum(a.Load(deferred, tg), vc));
                }
            }

            if (k < idx.Length) EscapeAll(in block, t, idx, k, edge);
        }

        // The escaped-RR entries idx[k..] of one block (see EscapeBase).
        private void EscapeAll(in MateCodec.CodeTable block, ulong[] t, int[] idx, int k, bool edge)
        {
            var a = _a;
            TStore value = _value, deferred = _deferred;
            long cBase = block.Base;
            ulong leftRaw = block.MateL.Id >> (2 * _o._mc.RightWidth);
            // Left-half base code per carried ')' count, block-invariant,
            // filled on first use (-1 = not yet).
            Span<long> escBase = stackalloc long[32];
            escBase.Fill(-1);
            for (; k < idx.Length; k++)
            {
                int i = idx[k];
                long c = cBase + i;
                if (a.IsZero(value, c)) continue;
                ulong e = t[i];
                int esc = (int)(e >> 3) & 31;
                long b = escBase[esc];
                if (b < 0) b = escBase[esc] = EscapeBase(leftRaw, esc, edge);
                if (edge) a.Add(value, b + (long)((e >> 8) & RtMask28), value, c);
                else a.Add(deferred, b + (long)(e >> 36), value, c);
            }
        }

        // Left-half part of an escaped RR target: the carried ')' count s is
        // matched by walking up the left half; that '(' becomes ')'. The result
        // is the left code base of the value codec (row edge, p == 1) or of the
        // deferred codec (the p-1 shrink stays in the right half).
        private long EscapeBase(ulong leftRaw, int s, bool edge)
        {
            int k = -1;
            while (s > 0)
            {
                k++;
                ulong v = (leftRaw >> (2 * k)) & 3;
                if (v == (ulong)MV.L) s--;
                else if (v == (ulong)MV.R) s++;
            }
            ulong l = RawSetPos(leftRaw, k, (ulong)MV.R);
            return edge ? _o._mc.CodeLRAt(l) : _o._wc.CodeLRAt(l);
        }

        // ---- 12-bit left-half loops on unpacked value blocks (AVX2) ----
        //
        // In a left update the value counters of a block (c = cBase + i) and of
        // its partner block (cc = partner + i) are contiguous ranges; only the
        // deferred slots are scattered. So the block's values are unpacked into a
        // plain ushort scratch buffer (AVX2, 16 counters per step), the loop runs
        // on that buffer with scalar packed access for the deferred slots only,
        // and the buffer is packed back if it changed. The NN target block write
        // (V[encBase + i] += V[cBase + i]) is a pure contiguous mod-add. Same
        // arithmetic, same targets; within one block the order of states does not
        // matter (distinct d's, see UpdateBlockStraddle). SAP_NO_SIMD=1 disables.
        private static readonly bool Simd12 = typeof(TStore) == typeof(Packed12Store) && Packed12Simd.Supported
            && Environment.GetEnvironmentVariable("SAP_NO_SIMD") != "1";

        [ThreadStatic] private static ushort[]? t_c, t_cc;

        private static ushort[] Scratch(ref ushort[]? buf, int n)
        {
            if (buf is null || buf.Length < n) buf = new ushort[Math.Max(n, 1024)];
            return buf;
        }

        [ThreadStatic] private static ushort[]? t_d;

        // Lazy modular reduction: inside an unpacked block values are summed with
        // plain adds and reduced once, in PackReduce. Every buffer value enters
        // below m, and no counter gains more than a few terms per block-update
        // (right path: NN target < 2m, swap < 3m, deferred emit target < 4m,
        // row-edge value target < 5m; left and straddle paths < 3m, see there),
        // far below PackReduce's 16m limit.
        // UpdateBlockRight on unpacked buffers: for p < RightWidth every value
        // access of a block (c, cc, edge-emit targets) lies in the block itself and
        // every deferred access (except escapes) in the block's own deferred block
        // D(B). So both are unpacked, the passes run on plain ushorts, both are
        // packed back, and only then do the escapes run (they read the block's
        // values and write other blocks, through the packed store as before).
        private unsafe void UpdateBlockRight12(in MateCodec.CodeTable block, ulong[] t, RtKinds rk, int[] idx, RtEntry[] re,
            int[] runs, long cBase, long dBase, bool edge)
        {
            byte* vb = ((Packed12Store)(object)_value).Ptr;
            byte* db = ((Packed12Store)(object)_deferred).Ptr;
            uint m = ((Mod12Arith)(object)_a).M;
            int n = (int)block.Size;
            BlockOf(_o._wc, block.MateL.Id >> (2 * _o._mc.RightWidth), out _, out int dn);   // see the comment above
            ushort[] cbuf = Scratch(ref t_c, n), dbuf = Scratch(ref t_d, dn);
            int nnEnd = rk.NnEnd, swapEnd = rk.SwapEnd, emitEnd = rk.EmitEnd;
            fixed (ushort* v = cbuf, d = dbuf)
            fixed (RtEntry* ep = re)
            {
                Packed12Simd.Unpack(vb, cBase, n, v);
                Packed12Simd.Unpack(db, dBase, dn, d);
                RtEntry* e = ep, nnStop = ep + nnEnd, swapStop = ep + swapEnd, emitStop = ep + emitEnd;
                int r = 1, nnRunEnd = 1 + 2 * runs[0];
                for (; r < nnRunEnd; r += 2)                        // NN runs, 16 at a time (see BuildRightRuns)
                {
                    RtEntry* rs = ep + runs[r];
                    for (; e < rs; e++)
                    {
                        uint vc = v[e->I];
                        v[e->A] += (ushort)vc;
                        ushort* dd = d + e->D;
                        v[e->I] = (ushort)(vc + *dd);
                        *dd = 0;
                    }
                    ushort* ci = v + rs->I, ca = v + rs->A, cd = d + rs->D;
                    int len = runs[r + 1] & ~15;
                    for (int j = 0; j < len; j += 16)
                    {
                        var vc = Vector256.Load(ci + j);
                        (Vector256.Load(ca + j) + vc).Store(ca + j);
                        (vc + Vector256.Load(cd + j)).Store(ci + j);
                        Vector256<ushort>.Zero.Store(cd + j);
                    }
                    e = rs + len;                                   // the run's tail goes through the scalar loop
                }
                for (; e < nnStop; e++)
                {
                    uint vc = v[e->I];
                    v[e->A] += (ushort)vc;                          // cc += c (old c; an add of 0 is harmless)
                    ushort* dd = d + e->D;
                    v[e->I] = (ushort)(vc + *dd);                   // c += d; d = 0
                    *dd = 0;
                }
                if (edge)
                {
                    for (; e < swapStop; e++)
                    {
                        ushort* cc = v + e->A;
                        ushort* dd = d + e->D;
                        uint vc = v[e->I], vcc = *cc;               // d += cc; cc += c; c += d; d = 0
                        uint vd = *dd + vcc;
                        *cc = (ushort)(vcc + vc);
                        v[e->I] = (ushort)(vc + vd);
                        *dd = 0;
                    }
                    for (; e < emitStop; e++) v[e->A] += v[e->I];
                }
                else
                {
                    for (; r < runs.Length; r += 2)                 // swap runs, 16 at a time
                    {
                        RtEntry* rs = ep + runs[r];
                        for (; e < rs; e++)
                        {
                            ushort* dd = d + e->D;
                            uint vc = v[e->I];
                            v[e->I] = (ushort)(vc + v[e->A] + *dd);
                            *dd = (ushort)vc;
                        }
                        ushort* ci = v + rs->I, ca = v + rs->A, cd = d + rs->D;
                        int len = runs[r + 1] & ~15;
                        for (int j = 0; j < len; j += 16)
                        {
                            var vc = Vector256.Load(ci + j);
                            (vc + Vector256.Load(ca + j) + Vector256.Load(cd + j)).Store(ci + j);
                            vc.Store(cd + j);
                        }
                        e = rs + len;
                    }
                    for (; e < swapStop; e++)
                    {
                        ushort* dd = d + e->D;
                        uint vc = v[e->I];                          // tmp = c; c += cc; c += d; d = tmp
                        v[e->I] = (ushort)(vc + v[e->A] + *dd);
                        *dd = (ushort)vc;
                    }
                    for (; e < emitStop; e++) d[e->D] += v[e->I];
                }
                Packed12Simd.PackReduce(v, vb, cBase, n, m);
                Packed12Simd.PackReduce(d, db, dBase, dn, m);
            }
            if (emitEnd < idx.Length) EscapeAll(in block, t, idx, emitEnd, edge);
        }
    }
}
