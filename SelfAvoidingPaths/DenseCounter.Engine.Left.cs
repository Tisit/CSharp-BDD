using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using System.Runtime.Intrinsics;
using System.Runtime.Intrinsics.X86;

namespace SelfAvoidingPaths;

// Updates in the left half (p > RightWidth) and straddling the split (p == RightWidth).

public sealed partial class DenseCounter
{
    private sealed partial class Engine<TArith, TStore>
    {
        // ---- the canonical 3-block deferred layout of a left/straddle update ----
        //
        // A left (or straddle) update of a block touches up to three deferred
        // blocks, one per top right value v (wc left raw = dTop[4] | v, base
        // dTop[v]). Their split heights are H + delta(v) with delta('.') = 0,
        // delta(')') = -1, delta('(') = +1, where H depends only on the block's
        // height h and the case: H = h for NN, swap, straddle, LL closing in the
        // left half, RR and RL (the shrink removes a '.', or the case removes or
        // flips a balanced pair), H = h - 2 for LL continuing into the right half.
        // So the three blocks' sizes, and hence their offsets in one scratch
        // buffer ('.', ')', '(' in that order), are fixed per (h, case), and the
        // per-state tables can hold final buffer offsets (_lta, _llta). Slot
        // `total` is a dummy that absorbs LtNone entries (branch-free emits).
        private static int WcSize(MateCodec wc, int h) => h >= 0 && h <= wc.MaxSplitHeight ? wc.RightBlock(h).Length : 0;

        private static int LayoutStart(MateCodec wc, int H, int v) => v switch
        {
            (int)MV.N => 0,
            (int)MV.R => WcSize(wc, H),
            _ => WcSize(wc, H) + WcSize(wc, H - 1),
        };

        private static int LayoutTotal(MateCodec wc, int H) => WcSize(wc, H) + WcSize(wc, H - 1) + WcSize(wc, H + 1);

        private static int LayoutSize(MateCodec wc, int H, int v) =>
            WcSize(wc, H + (v == (int)MV.R ? -1 : v == (int)MV.L ? 1 : 0));

        private static uint[][] BuildAbsTable(MateCodec wc, uint[][] lt, int dh)
        {
            var abs = new uint[lt.Length][];
            for (int h = 0; h < lt.Length; h++)
            {
                int H = h + dh;
                uint dummy = (uint)LayoutTotal(wc, H);
                var t = abs[h] = new uint[lt[h].Length];
                for (int i = 0; i < t.Length; i++)
                {
                    uint e = lt[h][i];
                    t[i] = e == LtNone ? dummy : (uint)LayoutStart(wc, H, (int)(e & 3)) + (e >> 2);
                }
            }
            return abs;
        }

        // FillCodeR enumerates a right block by its top symbol first, in the order
        // '.', ')', '(' (= the canonical layout's segment order), and below the top
        // in the same recursive order as the wc right blocks of width wR-1. So for
        // an unchanged right half the canonical offset of state i is i itself, and
        // the 12-bit left loops can run as straight vector passes (LeftNN12 etc.).
        // Checked per h rather than assumed; a false entry keeps the table path.
        private static bool[] IsIdentityLayout(MateCodec wc, uint[][] lta)
        {
            var id = new bool[lta.Length];
            for (int h = 0; h < lta.Length; h++)
            {
                uint[] t = lta[h];
                bool ok = t.Length == LayoutTotal(wc, h);
                for (int i = 0; ok && i < t.Length; i++) ok = t[i] == (uint)i;
                id[h] = ok;
            }
            return id;
        }

        private static uint[][][] BuildAbsLLTables(MateCodec wc, uint[][][] llt)
        {
            var abs = new uint[llt.Length][][];
            for (int s = 1; s < llt.Length; s++) abs[s] = BuildAbsTable(wc, llt[s], -2);
            return abs;
        }

        // Unpack the existing blocks of the canonical layout for height H into buf
        // (seg[v] = canonical start, len[v] = size, 0 when the block does not exist).
        // A size that differs from the layout's would mean the height derivation
        // above is wrong for this case: fail loudly rather than corrupt counts.
        private unsafe void UnpackTops(Span<long> dTop, int H, ushort* buf, int* seg, int* len)
        {
            var wc = _o._wc;
            byte* db = ((Packed12Store)(object)_deferred).Ptr;
            for (int v = 0; v <= 2; v++)
            {
                seg[v] = LayoutStart(wc, H, v);
                len[v] = 0;
                if (!BlockOf(wc, (ulong)dTop[4] | (ulong)v, out long bas, out int size) || bas != dTop[v])
                {
                    new Span<ushort>(buf + seg[v], LayoutSize(wc, H, v)).Clear();   // missing block: zeros, never packed back
                    continue;
                }
                if (size != LayoutSize(wc, H, v))
                    throw new InvalidOperationException($"deferred layout mismatch (H={H}, v={v}: {size} vs {LayoutSize(wc, H, v)})");
                len[v] = size;
                Packed12Simd.Unpack(db, bas, size, buf + seg[v]);
            }
            buf[LayoutTotal(wc, H)] = 0;                    // dummy slot
        }

        private unsafe void PackTops(Span<long> dTop, ushort* buf, int* seg, int* len, uint m)
        {
            byte* db = ((Packed12Store)(object)_deferred).Ptr;
            for (int v = 0; v <= 2; v++)
                if (len[v] > 0) Packed12Simd.PackReduce(buf + seg[v], db, dTop[v], len[v], m);
        }

        private int TopsSize(int H) => LayoutTotal(_o._wc, H) + 1;  // + dummy slot

        // A codec block by raw left id, if that left exists.
        private static bool BlockOf(MateCodec codec, ulong raw, out long bas, out int size)
        {
            ref readonly var tb = ref codec.Table(codec.EncodeL(new Mate(raw)));
            bool ok = (tb.MateL.Id >> (2 * codec.RightWidth)) == raw;
            bas = ok ? tb.Base : 0;
            size = ok ? (int)tb.Size : 0;
            return ok;
        }

        [ThreadStatic] private static ushort[]? t_l, t_r;

        // UpdateBlockStraddle on unpacked buffers (same passes, targets and order).
        // vL == '.': the block, its bottom-'(' and bottom-')' partner blocks (NN
        // target / swap partners, at split height h+1 / h-1, addressed by A[i]) and
        // the three deferred blocks of the shrunk left (by top value, as dTop).
        // vL == '(' / ')': the block (read only) and the one or two emit blocks.
        private unsafe void UpdateBlockStraddle12(in MateCodec.CodeTable block)
        {
            var mc = _o._mc;
            var wc = _o._wc;
            var a = _a;
            byte* vb = ((Packed12Store)(object)_value).Ptr;
            byte* db = ((Packed12Store)(object)_deferred).Ptr;
            int wR = mc.RightWidth;
            ulong leftRaw = block.MateL.Id >> (2 * wR);
            long cBase = block.Base;
            int n = (int)block.Size;
            uint[] lt = _lt[block.Height];
            StraddleTable st = _st[block.Height];
            int[] idx = st.Idx;
            uint[] at = st.A;
            ulong leftN = leftRaw & ~3UL;
            ushort[] cbuf = Scratch(ref t_c, n);

            switch ((MV)(leftRaw & 3))
            {
                case MV.N:
                {
                    BlockOf(mc, leftRaw | (ulong)MV.L, out long baseL, out int nL);
                    BlockOf(mc, leftRaw | (ulong)MV.R, out long baseR, out int nR);
                    Span<long> dTop = stackalloc long[5];
                    for (int x = 0; x <= 2; x++) dTop[x] = wc.CodeLRAt(leftN | (ulong)x);
                    dTop[4] = (long)leftN;
                    ushort[] lbuf = Scratch(ref t_l, nL), rbuf = Scratch(ref t_r, nR), dbuf = Scratch(ref t_d, TopsSize(block.Height));
                    int* seg = stackalloc int[3], len = stackalloc int[3];
                    fixed (ushort* v = cbuf, lv = lbuf, rv = rbuf, dp = dbuf)
                    {
                        Packed12Simd.Unpack(vb, cBase, n, v);
                        if (nL > 0) Packed12Simd.Unpack(vb, baseL, nL, lv);
                        if (nR > 0) Packed12Simd.Unpack(vb, baseR, nR, rv);
                        UnpackTops(dTop, block.Height, dp, seg, len);
                        ushort* d0 = dp + seg[(int)MV.N], dR = dp + seg[(int)MV.R], dL = dp + seg[(int)MV.L];
                        // Scalar entries up to each run, then the run 16 at a time
                        // (see BuildStraddleRuns); its tail rejoins the scalar loop.
                        int[] sruns = _sr[block.Height];
                        int k = 0, sr = 0;
                        int NextRun(int end) => sr < sruns.Length && sruns[sr] < end ? sruns[sr] : end;
                        for (int stop = NextRun(st.NEnd); ; stop = NextRun(st.NEnd))     // [..]: may open [()]
                        {
                            for (; k < stop; k++)
                            {
                                int i = idx[k];
                                uint vc = v[i];
                                if (vc != 0 && nL > 0)                      // a missing target left drops the state
                                    lv[at[i]] += (ushort)vc;                // lazy: one term per target (< 2m)
                                ushort* d = d0 + (lt[i] >> 2);
                                v[i] = (ushort)(vc + *d);
                                *d = 0;
                            }
                            if (k >= st.NEnd) break;
                            int i0 = idx[k], rl = sruns[sr + 1] & ~15;
                            ushort* ci = v + i0, cl = lv + at[i0], cd = d0 + (lt[i0] >> 2);
                            for (int j = 0; j < rl; j += 16)
                            {
                                var vc = Vector256.Load(ci + j);
                                if (nL > 0) (Vector256.Load(cl + j) + vc).Store(cl + j);
                                (vc + Vector256.Load(cd + j)).Store(ci + j);
                                Vector256<ushort>.Zero.Store(cd + j);
                            }
                            k += rl;
                            sr += 2;
                        }
                        for (int g = 1; g <= 2; g++)                        // [.)] <-> [).], then [.(] <-> [(.]
                        {
                            int end = g == 1 ? st.REnd : idx.Length;
                            ushort* pv = g == 1 ? rv : lv, dg = g == 1 ? dR : dL;
                            bool has = (g == 1 ? nR : nL) > 0;
                            for (int stop = NextRun(end); ; stop = NextRun(end))
                            {
                                for (; k < stop; k++)
                                {
                                    int i = idx[k];
                                    ushort* d = dg + (lt[i] >> 2);
                                    uint vc = v[i];
                                    v[i] = (ushort)(vc + (has ? pv[at[i]] : 0u) + *d);   // partners are never NN targets: < 3m
                                    *d = (ushort)vc;
                                }
                                if (k >= end) break;
                                int i0 = idx[k], rl = sruns[sr + 1] & ~15;
                                ushort* ci = v + i0, cp = pv + at[i0], cd = dg + (lt[i0] >> 2);
                                for (int j = 0; j < rl; j += 16)
                                {
                                    var vc = Vector256.Load(ci + j);
                                    var vp = has ? Vector256.Load(cp + j) : Vector256<ushort>.Zero;
                                    (vc + vp + Vector256.Load(cd + j)).Store(ci + j);
                                    vc.Store(cd + j);
                                }
                                k += rl;
                                sr += 2;
                            }
                        }
                        uint m = ((Mod12Arith)(object)a).M;
                        Packed12Simd.PackReduce(v, vb, cBase, n, m);
                        if (nL > 0) Packed12Simd.PackReduce(lv, vb, baseL, nL, m);
                        PackTops(dTop, dp, seg, len, m);
                    }
                    break;
                }
                case MV.L:
                {
                    // [((---)] -> [..---(]
                    if (!BlockOf(wc, leftN, out long dB, out int nd)) break;
                    uint[] df = st.DFlip;
                    ushort[] dbuf = Scratch(ref t_d, nd);
                    fixed (ushort* v = cbuf, d = dbuf)
                    {
                        Packed12Simd.Unpack(vb, cBase, n, v);
                        Packed12Simd.Unpack(db, dB, nd, d);
                        for (int k = st.REnd; k < idx.Length; k++)
                        {
                            int i = idx[k];
                            uint vc = v[i];
                            if (vc == 0) continue;
                            if (df[i] == LtNone) throw new InvalidOperationException("straddle LL: no matching ')' in the right half");
                            d[df[i]] += (ushort)vc;                         // LL is injective: < 2m
                        }
                        Packed12Simd.PackReduce(d, db, dB, nd, ((Mod12Arith)(object)a).M);
                    }
                    break;
                }
                case MV.R:
                {
                    // RR (vR ')'): the '(' matching the bottom-left ')' becomes ')'. RL (vR '('): join.
                    ulong rrRaw = ulong.MaxValue;
                    for (int q = 1, sc = 1; q < mc.LeftWidth; q++)
                    {
                        ulong x = (leftN >> (2 * q)) & 3;
                        if (x == (ulong)MV.R) sc++;
                        else if (x == (ulong)MV.L && --sc == 0) { rrRaw = RawSetPos(leftN, q, (ulong)MV.R); break; }
                    }
                    long dRR = 0;
                    int nRR = 0;
                    bool hasRR = rrRaw != ulong.MaxValue && BlockOf(wc, rrRaw, out dRR, out nRR);
                    bool hasRL = BlockOf(wc, leftN, out long dRL, out int nRL);
                    ushort[] dbuf = Scratch(ref t_d, nRR + nRL);
                    fixed (ushort* v = cbuf, d = dbuf)
                    {
                        Packed12Simd.Unpack(vb, cBase, n, v);
                        ushort* drr = d, drl = d + nRR;
                        if (hasRR) Packed12Simd.Unpack(db, dRR, nRR, drr);
                        if (hasRL) Packed12Simd.Unpack(db, dRL, nRL, drl);
                        for (int k = st.NEnd; k < st.REnd; k++)
                        {
                            int i = idx[k];
                            uint vc = v[i];
                            if (vc == 0) continue;
                            if (!hasRR) throw new InvalidOperationException("straddle RR: no matching '(' in the left half");
                            drr[lt[i] >> 2] += (ushort)vc;                  // injective: < 2m
                        }
                        for (int k = st.REnd; k < idx.Length; k++)
                        {
                            int i = idx[k];
                            uint vc = v[i];
                            if (vc == 0) continue;
                            if (!hasRL) throw new InvalidOperationException("straddle RL: missing deferred block");
                            drl[lt[i] >> 2] += (ushort)vc;                  // injective: < 2m
                        }
                        uint m = ((Mod12Arith)(object)a).M;
                        if (hasRR) Packed12Simd.PackReduce(drr, db, dRR, nRR, m);
                        if (hasRL) Packed12Simd.PackReduce(drl, db, dRL, nRL, m);
                    }
                    break;
                }
            }
        }

        // Identity-layout forms of the left loops (state i <-> canonical slot i):
        // the same lazy sums as the table loops, 16 states per AVX2 step.
        private static unsafe void IdNN(ushort* c, ushort* d, int n)        // c += d; d = 0
        {
            int i = 0;
            for (; i + 16 <= n; i += 16)
            {
                (Vector256.Load(c + i) + Vector256.Load(d + i)).Store(c + i);
                Vector256<ushort>.Zero.Store(d + i);
            }
            for (; i < n; i++) { c[i] += d[i]; d[i] = 0; }
        }

        private static unsafe void IdSwap(ushort* c, ushort* cc, ushort* d, int n)   // tmp = c; c += cc + d; d = tmp
        {
            int i = 0;
            for (; i + 16 <= n; i += 16)
            {
                var vc = Vector256.Load(c + i);
                (vc + Vector256.Load(cc + i) + Vector256.Load(d + i)).Store(c + i);
                vc.Store(d + i);
            }
            for (; i < n; i++) { ushort vc = c[i]; c[i] = (ushort)(vc + cc[i] + d[i]); d[i] = vc; }
        }

        private static unsafe void IdEmit(ushort* c, ushort* d, int n)      // d += c
        {
            int i = 0;
            for (; i + 16 <= n; i += 16)
                (Vector256.Load(d + i) + Vector256.Load(c + i)).Store(d + i);
            for (; i < n; i++) d[i] += c[i];
        }

        // Table forms (state i -> deferred slot t[i]). Kept as static pointer
        // methods: inlined into the Left*12 callers (which use stackalloc and so
        // compile straight to FullOpts) the JIT reloaded the pinned `fixed`
        // pointers from the stack on every iteration.
        [MethodImpl(MethodImplOptions.NoInlining)]
        private static unsafe void TabNN(ushort* c, ushort* d, uint* t, int n)          // c += d; d = 0
        {
            for (int i = 0; i < n; i++) { ushort* dd = d + t[i]; c[i] += *dd; *dd = 0; }
        }

        [MethodImpl(MethodImplOptions.NoInlining)]
        private static unsafe void TabSwap(ushort* c, ushort* cc, ushort* d, uint* t, int n)  // tmp = c; c += cc + d; d = tmp
        {
            for (int i = 0; i < n; i++)
            {
                ushort* dd = d + t[i];
                uint vc = c[i];
                c[i] = (ushort)(vc + cc[i] + *dd);
                *dd = (ushort)vc;
            }
        }

        [MethodImpl(MethodImplOptions.NoInlining)]
        private static unsafe void TabEmit(ushort* c, ushort* d, uint* t, int n)        // d[t] += c
        {
            for (int i = 0; i < n; i++) d[t[i]] += c[i];
        }

        // encValid: the NN target left exists (else its states are dropped, as in
        // the scalar loop, which only wrote there for nonzero counts that cannot occur).
        // at: absolute deferred offsets in the canonical layout for height H.
        private unsafe void LeftNN12(uint[] at, Span<long> dTop, int H, long cBase, long encBase, bool encValid)
        {
            byte* b = ((Packed12Store)(object)_value).Ptr;
            uint m = ((Mod12Arith)(object)_a).M;
            int n = at.Length;
            // cc += c (old c) first, exactly as the per-state loop did.
            if (encValid) Packed12Simd.AddRange(b, encBase, cBase, n, m);
            ushort[] cbuf = Scratch(ref t_c, n), dbuf = Scratch(ref t_d, TopsSize(H));
            int* seg = stackalloc int[3], len = stackalloc int[3];
            fixed (ushort* cp = cbuf, dp = dbuf)
            fixed (uint* tp = at)
            {
                Packed12Simd.Unpack(b, cBase, n, cp);
                UnpackTops(dTop, H, dp, seg, len);
                if (_ltaId[H] && ReferenceEquals(at, _lta[H])) IdNN(cp, dp, n);
                else TabNN(cp, dp, tp, n);                   // c += d; d = 0 (lazy: < 2m)
                Packed12Simd.PackReduce(cp, b, cBase, n, m);
                PackTops(dTop, dp, seg, len, m);
            }
        }

        private unsafe void LeftSwap12(uint[] at, Span<long> dTop, int H, long cBase, long ccBase, bool ccValid)
        {
            byte* b = ((Packed12Store)(object)_value).Ptr;
            uint m = ((Mod12Arith)(object)_a).M;
            int n = at.Length;
            ushort[] cbuf = Scratch(ref t_c, n), ccbuf = Scratch(ref t_cc, n), dbuf = Scratch(ref t_d, TopsSize(H));
            int* seg = stackalloc int[3], len = stackalloc int[3];
            fixed (ushort* cp = cbuf, ccp = ccbuf, dp = dbuf)
            fixed (uint* tp = at)
            {
                Packed12Simd.Unpack(b, cBase, n, cp);
                if (ccValid) Packed12Simd.Unpack(b, ccBase, n, ccp);
                else new Span<ushort>(ccp, n).Clear();    // missing partner: its counts are zero
                UnpackTops(dTop, H, dp, seg, len);
                if (_ltaId[H] && ReferenceEquals(at, _lta[H])) IdSwap(cp, ccp, dp, n);
                else TabSwap(cp, ccp, dp, tp, n);            // tmp = c; c += cc; c += d; d = tmp (lazy: < 3m)
                Packed12Simd.PackReduce(cp, b, cBase, n, m);
                PackTops(dTop, dp, seg, len, m);
            }
        }

        // Branch-free: zero counts add nothing, and LtNone entries point at the
        // dummy slot, which therefore must still be zero afterwards.
        private unsafe void LeftEmit12(uint[] at, Span<long> dTop, int H, long cBase)
        {
            byte* b = ((Packed12Store)(object)_value).Ptr;
            int n = at.Length;
            ushort[] cbuf = Scratch(ref t_c, n), dbuf = Scratch(ref t_d, TopsSize(H));
            int* seg = stackalloc int[3], len = stackalloc int[3];
            fixed (ushort* cp = cbuf, dp = dbuf)
            fixed (uint* tp = at)
            {
                Packed12Simd.Unpack(b, cBase, n, cp);
                UnpackTops(dTop, H, dp, seg, len);
                if (_ltaId[H] && ReferenceEquals(at, _lta[H])) IdEmit(cp, dp, n);
                else TabEmit(cp, dp, tp, n);                 // lazy: one case per block, each target gains one term (< 2m)
                if (dp[LayoutTotal(_o._wc, H)] != 0)
                    throw new InvalidOperationException("left update: no matching ')' in the right half");
                PackTops(dTop, dp, seg, len, ((Mod12Arith)(object)_a).M);
            }
        }

        // ---- tables for the p > RightWidth update ----
        //
        // There the right half passes through unchanged (up to one ')'->'('
        // flip in the LL-continue case), and a state's deferred code is
        //   dTop[top right position] + wc.codeR[right mate minus its top position]
        // where only dTop depends on the block. The per-state half depends only
        // on (split height h, right-mate index i), so it is tabulated once:
        //   bits 0..1  top right position (indexes dTop)
        //   bits 2..31 wc right offset
        // _lt[h][i] covers the unchanged right mate; _llt[s][h][i] the LL case
        // whose matching ')' is the s-th unmatched one inside the right half
        // (uint.MaxValue where the right mate has fewer than s).
        private const uint LtNone = uint.MaxValue;

        private static uint LtPack(MateCodec wc, ulong rightId, int wR)
        {
            ulong off = (ulong)wc.CodeRAt(rightId & ((1UL << (2 * (wR - 1))) - 1));
            if (off >= 1UL << 30) throw new InvalidOperationException("left-update table offset exceeds 30 bits");
            return (uint)(off << 2) | (uint)(rightId >> (2 * (wR - 1)));
        }

        private static uint[][] BuildLeftTable(MateCodec mc, MateCodec wc)
        {
            var lt = new uint[mc.MaxSplitHeight + 1][];
            for (int h = 0; h <= mc.MaxSplitHeight; h++)
            {
                Mate[] block = mc.RightBlock(h);
                lt[h] = new uint[block.Length];
                for (int i = 0; i < block.Length; i++) lt[h][i] = LtPack(wc, block[i].Id, mc.RightWidth);
            }
            return lt;
        }

        private static uint[][][] BuildLeftLLTable(MateCodec mc, MateCodec wc)
        {
            int wR = mc.RightWidth;
            var llt = new uint[wR + 1][][];         // s in 1..wR; [0] unused
            for (int s = 1; s <= wR; s++)
            {
                llt[s] = new uint[mc.MaxSplitHeight + 1][];
                for (int h = 0; h <= mc.MaxSplitHeight; h++)
                {
                    Mate[] block = mc.RightBlock(h);
                    var t = llt[s][h] = new uint[block.Length];
                    for (int i = 0; i < block.Length; i++)
                    {
                        ulong r2 = block[i].Id;
                        int q = wR, s2 = s;
                        while (s2 > 0 && q > 0)
                        {
                            q--;
                            ulong v = (r2 >> (2 * q)) & 3;
                            if (v == (ulong)MV.L) s2++;
                            else if (v == (ulong)MV.R) s2--;
                        }
                        t[i] = s2 == 0 ? LtPack(wc, RawSetPos(r2, q, (ulong)MV.L), wR) : LtNone;
                    }
                }
            }
            return llt;
        }

        // Specialized update for p > RightWidth: the pair (p, p-1) lies entirely
        // in the (block-fixed) left half, so the CASE ITSELF is block-invariant —
        // the whole block runs one tight single-case loop, and blocks whose left
        // pair is inert ('(.'/').'/'()' pointing the wrong way) skip outright.
        // The right half of every produced state is unchanged, so the mc encode
        // is a precomputed base plus the loop index (codeR[MateR[i]] == i); the
        // wc (deferred) encode is a 3-entry base table (dTop, indexed by the top
        // right position, which the shrink pulls into the wc codec's left half)
        // plus a per-state offset streamed from _lt / _llt.
        private void UpdateBlockLeft(int p, in MateCodec.CodeTable block, ulong[] tmp)
        {
            var mc = _o._mc;
            var wc = _o._wc;
            var a = _a;                          // locals: lets the JIT keep them in registers
            TStore value = _value, deferred = _deferred;
            int wR = mc.RightWidth;
            int pl = p - wR;                     // pair position within the left half
            ulong leftRaw = block.MateL.Id >> (2 * wR);
            int pairL = RawGetPair(leftRaw, pl);
            long cBase = block.Base;
            uint[] lt = _lt[block.Height];
            Span<long> dTop = stackalloc long[5];   // [4] = raw wc-left base (for the 12-bit unpacked path)

            // wc-left base table for a shrink at left position k of left id lid:
            // the wc left half is (lid minus k) extended below by the top right
            // position, which varies over only three values.
            void FillDTop(Span<long> t, ulong lid, int k)
            {
                ulong shr = RawShrink(lid, k);
                for (int v = 0; v <= 2; v++) t[v] = wc.CodeLRAt((shr << 2) | (ulong)v);
                t[3] = 0;   // MV.X never occurs in valid strings
                t[4] = (long)(shr << 2);
            }

            switch (pairL)
            {
                case MP.NN:
                {
                    long encBase = mc.CodeLRAt(RawSetPair(leftRaw, pl, MP.LR));
                    FillDTop(dTop, leftRaw, pl);
                    if (Simd12)
                    {
                        LeftNN12(_lta[block.Height], dTop, block.Height, cBase, encBase,
                            BlockOf(mc, RawSetPair(leftRaw, pl, MP.LR), out _, out int encN) && encN == lt.Length);
                        break;
                    }
                    if (a.Scalar)
                    {
                        for (int i = 0; i < lt.Length; i++)
                        {
                            uint e = lt[i];
                            long c = cBase + i;
                            long d = dTop[(int)(e & 3)] + (e >> 2);
                            ulong vc = a.Load(value, c);
                            if (vc != 0)
                                a.Store(value, encBase + i, a.Sum(a.Load(value, encBase + i), vc));
                            ulong vd = a.Load(deferred, d);
                            if (vd != 0)
                            {
                                a.Store(value, c, a.Sum(vc, vd));
                                a.Store(deferred, d, 0);
                            }
                        }
                        break;
                    }
                    for (int i = 0; i < lt.Length; i++)
                    {
                        uint e = lt[i];
                        long c = cBase + i;
                        long d = dTop[(int)(e & 3)] + (e >> 2);
                        if (!a.IsZero(value, c))
                            a.Add(value, encBase + i, value, c);
                        if (!a.IsZero(deferred, d))
                        {
                            a.Add(value, c, deferred, d);
                            a.SetZero(deferred, d);
                        }
                    }
                    break;
                }
                case MP.NL:
                case MP.NR:
                {
                    long ccBase = mc.CodeLRAt(RawSetPair(leftRaw, pl, pairL == MP.NL ? MP.LN : MP.RN));
                    FillDTop(dTop, leftRaw, pl);
                    if (Simd12)
                    {
                        LeftSwap12(_lta[block.Height], dTop, block.Height, cBase, ccBase,
                            BlockOf(mc, RawSetPair(leftRaw, pl, pairL == MP.NL ? MP.LN : MP.RN), out _, out int ccN) && ccN == lt.Length);
                        break;
                    }
                    if (a.Scalar)
                    {
                        for (int i = 0; i < lt.Length; i++)  // tmp = c; c += cc; c += d; d = tmp
                        {
                            uint e = lt[i];
                            long c = cBase + i;
                            long d = dTop[(int)(e & 3)] + (e >> 2);
                            ulong vc = a.Load(value, c), vcc = a.Load(value, ccBase + i), vd = a.Load(deferred, d);
                            if ((vc | vcc | vd) == 0) continue;
                            a.Store(value, c, a.Sum(a.Sum(vc, vcc), vd));
                            a.Store(deferred, d, vc);
                        }
                        break;
                    }
                    for (int i = 0; i < lt.Length; i++)      // p > wR >= 1, so never the p == 1 form
                    {
                        uint e = lt[i];
                        long c = cBase + i;
                        long d = dTop[(int)(e & 3)] + (e >> 2);
                        long cc = ccBase + i;
                        if (a.IsZero(value, c) && a.IsZero(value, cc) && a.IsZero(deferred, d))
                            continue;
                        a.Save(value, c, tmp);
                        a.Add(value, c, value, cc);
                        a.Add(value, c, deferred, d);
                        a.Restore(tmp, deferred, d);
                    }
                    break;
                }
                case MP.LL:
                {
                    // Scan for the matching ')' below p-1: first through the left
                    // bits (block-invariant), possibly continuing into the right.
                    ulong leftNN = RawSetPair(leftRaw, pl, MP.NN);
                    int ql = pl - 1, s = 1;
                    while (s > 0 && ql > 0)
                    {
                        ql--;
                        ulong v = (leftNN >> (2 * ql)) & 3;
                        if (v == (ulong)MV.L) s++;
                        else if (v == (ulong)MV.R) s--;
                    }
                    uint[] t, ta;
                    int H;
                    if (s == 0)
                    {
                        // Closes inside the left half: fully block-invariant.
                        FillDTop(dTop, RawSetPos(leftNN, ql, (ulong)MV.L), pl - 1);
                        (t, ta, H) = (lt, _lta[block.Height], block.Height);
                    }
                    else
                    {
                        // Continues into the right half: the s-th unmatched ')'
                        // there becomes '(' (tabulated per s).
                        FillDTop(dTop, leftNN, pl - 1);
                        (t, ta, H) = (_llt[s][block.Height], _llta[s][block.Height], block.Height - 2);
                    }
                    EmitAllToDeferred(t, ta, H, dTop, cBase);
                    break;
                }
                case MP.RR:
                {
                    // Matching '(' is above p, always within the left half (an
                    // unmatched ')' at p would need ')' at p-1 to dip below 0).
                    ulong leftNN = RawSetPair(leftRaw, pl, MP.NN);
                    int qh = pl, s = 1;
                    while (s > 0)
                    {
                        qh++;
                        ulong v = (leftNN >> (2 * qh)) & 3;
                        if (v == (ulong)MV.L) s--;
                        else if (v == (ulong)MV.R) s++;
                    }
                    FillDTop(dTop, RawSetPos(leftNN, qh, (ulong)MV.R), pl - 1);
                    EmitAllToDeferred(lt, _lta[block.Height], block.Height, dTop, cBase);
                    break;
                }
                case MP.RL:
                {
                    FillDTop(dTop, RawSetPair(leftRaw, pl, MP.NN), pl - 1);
                    EmitAllToDeferred(lt, _lta[block.Height], block.Height, dTop, cBase);
                    break;
                }
                // '(.', ').', '()' as (p,p-1) have no transition: whole block is a no-op.
            }
        }

        // ---- the straddling update p == RightWidth (p > 1) ----
        //
        // The pair is (bottom left position, top right position). The left
        // value vL is block-invariant, so every block runs at most three
        // single-case loops chosen by vL, each over the right mates with one
        // top value vR (per-top index lists: no data-dependent case branch).
        // Every target is a block-invariant base (one left-code lookup per
        // block) plus a tabulated right offset:
        //   value:    mc.CodeLRAt(left') + A[i]           (NN, swaps)
        //   deferred: wc.CodeLRAt(..)    + (lt[i] >> 2)   (right mate below its top)
        //             wc.CodeLRAt(..)    + DFlip[i]       (LL: matching ')' flipped)
        // The shrink at p (NN/swap: drops the '.' at the left bottom) makes the
        // right top the wc left half's bottom; the shrink at p-1 (emits: drops
        // the now-'.' right top) leaves the left with a '.' bottom.
        // Transitions and targets are exactly UpdateBlockGeneric's; iteration
        // order within a block does not matter (all consumed/written d's of one
        // update are distinct, and a block with vL == '.' never emits while the
        // others never consume), and blocks keep their order, so invariant 1 holds.
        // SAP_GENERIC_STRADDLE=1 forces the generic path (A/B testing).
        private static readonly bool GenericStraddle = Environment.GetEnvironmentVariable("SAP_GENERIC_STRADDLE") == "1";

        private void UpdateBlockStraddle(in MateCodec.CodeTable block)
        {
            var mc = _o._mc;
            var wc = _o._wc;
            var a = _a;
            TStore value = _value, deferred = _deferred;
            int wR = mc.RightWidth;
            ulong leftRaw = block.MateL.Id >> (2 * wR);
            long cBase = block.Base;
            uint[] lt = _lt[block.Height];
            StraddleTable st = _st[block.Height];
            int[] idx = st.Idx;
            uint[] at = st.A;
            ulong leftN = leftRaw & ~3UL;          // left with a '.' bottom == (leftRaw >> 2) << 2

            switch ((MV)(leftRaw & 3))
            {
                case MV.N:
                {
                    long baseL = mc.CodeLRAt(leftRaw | (ulong)MV.L);   // bottom '(' (NN target, [.(] partner)
                    long baseR = mc.CodeLRAt(leftRaw | (ulong)MV.R);   // bottom ')' ([.)] partner)
                    long d0 = wc.CodeLRAt(leftN | (ulong)MV.N);
                    long dR = wc.CodeLRAt(leftN | (ulong)MV.R);
                    long dL = wc.CodeLRAt(leftN | (ulong)MV.L);
                    int k = 0;
                    for (; k < st.NEnd; k++)                           // [..]: may open [()]
                    {
                        int i = idx[k];
                        long c = cBase + i;
                        long d = d0 + (lt[i] >> 2);
                        ulong vc = a.Load(value, c);
                        if (vc != 0)
                        {
                            long cc = baseL + at[i];
                            a.Store(value, cc, a.Sum(a.Load(value, cc), vc));
                        }
                        ulong vd = a.Load(deferred, d);
                        if (vd != 0)
                        {
                            a.Store(value, c, a.Sum(vc, vd));
                            a.Store(deferred, d, 0);
                        }
                    }
                    for (; k < st.REnd; k++)                           // [.)] <-> [).]
                    {
                        int i = idx[k];
                        StraddleSwap(value, deferred, cBase + i, baseR + at[i], dR + (lt[i] >> 2));
                    }
                    for (; k < idx.Length; k++)                        // [.(] <-> [(.]
                    {
                        int i = idx[k];
                        StraddleSwap(value, deferred, cBase + i, baseL + at[i], dL + (lt[i] >> 2));
                    }
                    break;
                }
                case MV.L:
                {
                    // [((---)] -> [..---(]
                    long dB = wc.CodeLRAt(leftN);
                    uint[] df = st.DFlip;
                    for (int k = st.REnd; k < idx.Length; k++)
                    {
                        int i = idx[k];
                        ulong vc = a.Load(value, cBase + i);
                        if (vc == 0) continue;
                        if (df[i] == LtNone) throw new InvalidOperationException("straddle LL: no matching ')' in the right half");
                        long tg = dB + df[i];
                        a.Store(deferred, tg, a.Sum(a.Load(deferred, tg), vc));
                    }
                    break;
                }
                case MV.R:
                {
                    // [(---))] -> [)---..]: the '(' matching the bottom-left ')'
                    // lies above it in the left half (block-invariant).
                    long dRR = -1;
                    for (int q = 1, sc = 1; q < mc.LeftWidth; q++)
                    {
                        ulong v = (leftN >> (2 * q)) & 3;
                        if (v == (ulong)MV.R) sc++;
                        else if (v == (ulong)MV.L && --sc == 0) { dRR = wc.CodeLRAt(RawSetPos(leftN, q, (ulong)MV.R)); break; }
                    }
                    for (int k = st.NEnd; k < st.REnd; k++)
                    {
                        int i = idx[k];
                        ulong vc = a.Load(value, cBase + i);
                        if (vc == 0) continue;
                        if (dRR < 0) throw new InvalidOperationException("straddle RR: no matching '(' in the left half");
                        long tg = dRR + (lt[i] >> 2);
                        a.Store(deferred, tg, a.Sum(a.Load(deferred, tg), vc));
                    }
                    // [)(] -> [..]
                    long dRL = wc.CodeLRAt(leftN);
                    for (int k = st.REnd; k < idx.Length; k++)
                    {
                        int i = idx[k];
                        ulong vc = a.Load(value, cBase + i);
                        if (vc == 0) continue;
                        long tg = dRL + (lt[i] >> 2);
                        a.Store(deferred, tg, a.Sum(a.Load(deferred, tg), vc));
                    }
                    break;
                }
            }
        }

        // tmp = c; c += cc; c += d; d = tmp (the p > 1 swap), each counter touched once.
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private void StraddleSwap(TStore value, TStore deferred, long c, long cc, long d)
        {
            var a = _a;
            ulong vc = a.Load(value, c), vcc = a.Load(value, cc), vd = a.Load(deferred, d);
            if ((vc | vcc | vd) == 0) return;
            a.Store(value, c, a.Sum(a.Sum(vc, vcc), vd));
            a.Store(deferred, d, vc);
        }

        // Per split height h: right mates grouped by top value; the mc right
        // offset after the straddle transition changes the top ('.' -> ')' for
        // NN, '(' / ')' -> '.' for the swaps); and for top '(' the wc offset of
        // the mate below the top with the top's matching ')' flipped to '('.
        private static StraddleTable[] BuildStraddleTables(MateCodec mc, MateCodec wc)
        {
            int wR = mc.RightWidth;
            int topShift = 2 * (wR - 1);
            ulong lowMask = (1UL << topShift) - 1;
            var st = new StraddleTable[mc.MaxSplitHeight + 1];
            for (int h = 0; h <= mc.MaxSplitHeight; h++)
            {
                Mate[] block = mc.RightBlock(h);
                var at = new uint[block.Length];
                var df = new uint[block.Length];
                var byTop = new List<int>[] { new(), new(), new() };   // indexed by MV: '.', ')', '('
                for (int i = 0; i < block.Length; i++)
                {
                    ulong r = block[i].Id, low = r & lowMask;
                    int top = (int)(r >> topShift);
                    byTop[top].Add(i);
                    at[i] = (uint)mc.CodeRAt(top == (int)MV.N ? low | ((ulong)MV.R << topShift) : low);
                    df[i] = LtNone;
                    if (top != (int)MV.L) continue;
                    for (int q = wR - 2, sc = 1; q >= 0; q--)
                    {
                        ulong v = (low >> (2 * q)) & 3;
                        if (v == (ulong)MV.L) sc++;
                        else if (v == (ulong)MV.R && --sc == 0)
                        {
                            df[i] = (uint)wc.CodeRAt(RawSetPos(low, q, (ulong)MV.L));
                            break;
                        }
                    }
                }
                st[h] = new StraddleTable
                {
                    Idx = [.. byTop[0], .. byTop[1], .. byTop[2]],
                    NEnd = byTop[0].Count,
                    REnd = byTop[0].Count + byTop[1].Count,
                    A = at,
                    DFlip = df,
                };
            }
            return st;
        }

        // deferred[dTop[top] + off] += value[cBase + i] for every nonzero state
        // of the block (the LL/RR/RL cases of UpdateBlockLeft).
        private void EmitAllToDeferred(uint[] t, uint[] ta, int H, Span<long> dTop, long cBase)
        {
            var a = _a;
            TStore value = _value, deferred = _deferred;
            if (Simd12)
            {
                LeftEmit12(ta, dTop, H, cBase);
                return;
            }
            for (int i = 0; i < t.Length; i++)
            {
                long c = cBase + i;
                if (a.Scalar)
                {
                    ulong vc = a.Load(value, c);
                    if (vc == 0) continue;
                    uint es = t[i];
                    if (es == LtNone) throw new InvalidOperationException("left update: no matching ')' in the right half");
                    long tg = dTop[(int)(es & 3)] + (es >> 2);
                    a.Store(deferred, tg, a.Sum(a.Load(deferred, tg), vc));
                    continue;
                }
                if (a.IsZero(value, c)) continue;
                uint e = t[i];
                if (e == LtNone) throw new InvalidOperationException("left update: no matching ')' in the right half");
                a.Add(deferred, dTop[(int)(e & 3)] + (e >> 2), value, c);
            }
        }

        // Route a transformed state: at the row edge (p == 1) it re-enters the
        // full-width space directly; elsewhere it waits in the deferred array.
        private void Emit(int p, in Mate m2, long c)
        {
            if (p == 1) _a.Add(_value, _o._mc.Encode(m2), _value, c);
            else _a.Add(_deferred, _o._wc.Encode(m2.Shrink(p - 1)), _value, c);
        }
    }
}
