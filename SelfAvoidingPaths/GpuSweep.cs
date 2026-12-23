using System.Runtime.CompilerServices;
using ILGPU;
using ILGPU.Runtime;
using ILGPU.Runtime.Cuda;

namespace SelfAvoidingPaths;

// Experimental GPU sweep (SAP_GPU=1, 12-bit store only): every vertex update runs on an NVIDIA GPU
// through ILGPU, as a port of Engine.UpdateBlockGeneric. One thread per state decodes its mate
// string from the block table, finds the transition and encodes target codes through the codecs'
// rank tables. Phase 1 runs the NN and swap states (their targets are no-op states and distinct
// deferred slots, so no conflicts), phase 2 the emitters with atomic adds (their targets are slots
// phase 1 has already consumed, the same invariant the CPU passes rely on). Counters are held on the
// card as 16-bit fields (default) or, with SAP_GPU_PACK=1, five 12-bit fields per 64-bit word (no field
// straddles a word, so every packed write is one 64-bit compare-and-swap); the CPU's 12-bit store is
// converted in chunks on upload and download. Codes must fit in 32 bits (n <= 23).
public sealed unsafe class GpuSweep : IDisposable
{
    public struct Prm
    {
        public int P, WRm, WRw, Size, BOff, Pk;
        public uint M;
    }

    public struct PrmR
    {
        public int Cnt, Start, NnEnd, SwapEnd, EmitEnd, BOff, Edge, Pk;
        public uint M;
    }

    private sealed class Height
    {
        public required int H;
        public required int Size;
        public required int Blocks;
        public required MemoryBuffer1D<ulong, Stride1D.Dense> MateL;
        public required MemoryBuffer1D<long, Stride1D.Dense> Base;
        public required MemoryBuffer1D<ulong, Stride1D.Dense> Right;
        public required MemoryBuffer1D<uint, Stride1D.Dense> RightW;      // deferred codec's right code of each right mate
        public required ulong[] LeftRaw;                                  // host copy, for the escape bases
        public MemoryBuffer1D<long, Stride1D.Dense>? DBase, Esc, EscEdge; // right-table kernels (SetRightTables)
        public MemoryBuffer1D<int, Stride1D.Dense>?[]? Ent;               // [p]: I, A, D, esc per entry, NN/swap/emit/escape order
        public int[][]? Bounds;                                           // [p]: NnEnd, SwapEnd, EmitEnd, total
    }

    private const int Chunk = (1 << 25) / 20 * 20;   // counters per conversion chunk: whole CPU pairs and GPU words
    private static readonly bool Packed = Environment.GetEnvironmentVariable("SAP_GPU_PACK") == "1";
    private readonly int _pk = Packed ? 1 : 0;
    private static long Words(long n) => Packed ? (n + 4) / 5 + 1 : (n + 3) / 4 + 1;
    public string Layout => Packed ? "12-bit (5 per 64-bit word)" : "16-bit";

    private readonly Context _ctx;
    private readonly Accelerator _acc;
    private readonly List<Height> _hs = new();
    private readonly MemoryBuffer1D<uint, Stride1D.Dense> _lrM, _rM, _lrW, _rW;
    private readonly MemoryBuffer1D<ulong, Stride1D.Dense> _val, _def;
    private readonly MemoryBuffer1D<byte, Stride1D.Dense> _tmp;
    private readonly int _wRm, _wRw;
    private uint _m;
    private readonly long _nVal, _nDef;

    private readonly Action<Index1D, Prm, ArrayView<ulong>, ArrayView<ulong>, ArrayView<ulong>, ArrayView<long>, ArrayView<ulong>, ArrayView<uint>,
        ArrayView<uint>, ArrayView<uint>, ArrayView<uint>, ArrayView<uint>> _k1;
    private readonly Action<Index1D, Prm, ArrayView<ulong>, ArrayView<ulong>, ArrayView<ulong>, ArrayView<long>, ArrayView<ulong>, ArrayView<uint>,
        ArrayView<uint>, ArrayView<uint>, ArrayView<uint>, ArrayView<uint>> _k2;
    private readonly Action<Index1D, ArrayView<byte>, ArrayView<ulong>, int, int> _unpack;
    private readonly Action<Index1D, ArrayView<ulong>, ArrayView<byte>, int, int> _pack;

    public string Name => _acc.Name;

    // The modulus of the next run (12-bit moduli: 1..4096). One instance serves a whole campaign:
    // context, kernels, tables and buffers are kept; each run uploads its own start vector.
    public uint Modulus { get => _m; set => _m = value; }

    internal GpuSweep(MateCodec mc, MateCodec wc)
    {
        _wRm = mc.RightWidth; _wRw = wc.RightWidth;
        _nVal = mc.CodeSize; _nDef = wc.CodeSize;
        if (_nVal >= 1L << 32) throw new NotSupportedException("GPU sweep: codes exceed 32 bits");
        _ctx = Context.Create(b => b.Cuda().Optimize(OptimizationLevel.O2));
        _acc = _ctx.GetCudaDevice(0).CreateAccelerator(_ctx);

        static uint[] Narrow(long[] a) { var r = new uint[a.Length]; for (int i = 0; i < a.Length; i++) r[i] = (uint)a[i]; return r; }
        _lrM = _acc.Allocate1D(Narrow(mc.CodeLRTable)); _rM = _acc.Allocate1D(Narrow(mc.CodeRTable));
        _lrW = _acc.Allocate1D(Narrow(wc.CodeLRTable)); _rW = _acc.Allocate1D(Narrow(wc.CodeRTable));

        var byH = new List<(ulong l, long b)>[mc.MaxSplitHeight + 1];
        for (int h = 0; h < byH.Length; h++) byH[h] = new();
        for (long i = 0; i < mc.CodeSizeL; i++)
        {
            ref readonly var t = ref mc.Table(i);
            if (t.Size > 0) byH[t.Height].Add((t.MateL.Id, t.Base));
        }
        for (int h = 0; h < byH.Length; h++)
        {
            Mate[] rb = mc.RightBlock(h);
            if (byH[h].Count == 0 || rb.Length == 0) continue;
            _hs.Add(new Height
            {
                H = h, Size = rb.Length, Blocks = byH[h].Count,
                LeftRaw = byH[h].Select(x => x.l >> (2 * _wRm)).ToArray(),
                MateL = _acc.Allocate1D(byH[h].Select(x => x.l).ToArray()),
                Base = _acc.Allocate1D(byH[h].Select(x => x.b).ToArray()),
                Right = _acc.Allocate1D(rb.Select(x => x.Id).ToArray()),
                RightW = _acc.Allocate1D(rb.Select(x => (uint)wc.CodeRAt(x.Id & ((1UL << (2 * _wRw)) - 1))).ToArray()),
            });
        }
        _val = _acc.Allocate1D<ulong>(Words(_nVal));
        _def = _acc.Allocate1D<ulong>(Words(_nDef));
        _tmp = _acc.Allocate1D<byte>(Chunk / 2 * 3 + 8);

        _k1 = _acc.LoadAutoGroupedStreamKernel<Index1D, Prm, ArrayView<ulong>, ArrayView<ulong>, ArrayView<ulong>, ArrayView<long>, ArrayView<ulong>, ArrayView<uint>,
            ArrayView<uint>, ArrayView<uint>, ArrayView<uint>, ArrayView<uint>>(Phase1);
        _k2 = _acc.LoadAutoGroupedStreamKernel<Index1D, Prm, ArrayView<ulong>, ArrayView<ulong>, ArrayView<ulong>, ArrayView<long>, ArrayView<ulong>, ArrayView<uint>,
            ArrayView<uint>, ArrayView<uint>, ArrayView<uint>, ArrayView<uint>>(Phase2);
        _unpack = _acc.LoadAutoGroupedStreamKernel<Index1D, ArrayView<byte>, ArrayView<ulong>, int, int>(Unpack);
        _pack = _acc.LoadAutoGroupedStreamKernel<Index1D, ArrayView<ulong>, ArrayView<byte>, int, int>(Pack);
        _l1 = _acc.LoadAutoGroupedStreamKernel<Index2D, Prm, ArrayView<int>, ArrayView<ulong>, ArrayView<ulong>, ArrayView<ulong>, ArrayView<long>,
            ArrayView<ulong>, ArrayView<uint>, ArrayView<uint>, ArrayView<uint>, ArrayView<uint>, ArrayView<uint>>(Phase1L);
        _l2 = _acc.LoadAutoGroupedStreamKernel<Index2D, Prm, ArrayView<int>, ArrayView<ulong>, ArrayView<ulong>, ArrayView<ulong>,
            ArrayView<long>, ArrayView<ulong>, ArrayView<uint>, ArrayView<uint>, ArrayView<uint>, ArrayView<uint>, ArrayView<uint>>(Phase2L);
        _r1 = _acc.LoadAutoGroupedStreamKernel<Index1D, PrmR, ArrayView<ulong>, ArrayView<ulong>, ArrayView<int>, ArrayView<long>, ArrayView<long>>(TPhase1);
        _r2 = _acc.LoadAutoGroupedStreamKernel<Index1D, PrmR, ArrayView<ulong>, ArrayView<ulong>, ArrayView<int>, ArrayView<long>,
            ArrayView<long>, ArrayView<long>>(TPhase2);
    }

    private readonly Action<Index1D, PrmR, ArrayView<ulong>, ArrayView<ulong>, ArrayView<int>, ArrayView<long>, ArrayView<long>> _r1;
    private readonly Action<Index1D, PrmR, ArrayView<ulong>, ArrayView<ulong>, ArrayView<int>, ArrayView<long>,
        ArrayView<long>, ArrayView<long>> _r2;
    private bool _tables;

    private readonly Action<Index2D, Prm, ArrayView<int>, ArrayView<ulong>, ArrayView<ulong>, ArrayView<ulong>, ArrayView<long>, ArrayView<ulong>,
        ArrayView<uint>, ArrayView<uint>, ArrayView<uint>, ArrayView<uint>, ArrayView<uint>> _l1;
    private readonly Action<Index2D, Prm, ArrayView<int>, ArrayView<ulong>, ArrayView<ulong>, ArrayView<ulong>, ArrayView<long>,
        ArrayView<ulong>, ArrayView<uint>, ArrayView<uint>, ArrayView<uint>, ArrayView<uint>, ArrayView<uint>> _l2;
    // Per left-half position p and height: blocks whose pair (p, p-1) is NN/NL/NR (phase 1) or LL/RR/RL (phase 2).
    private readonly Dictionary<(int p, int h, int phase), MemoryBuffer1D<int, Stride1D.Dense>?> _lists = new();
    private static readonly bool NoLists = Environment.GetEnvironmentVariable("SAP_GPU_NOLISTS") == "1";

    private MemoryBuffer1D<int, Stride1D.Dense>? List(int p, Height h, int phase)
    {
        if (_lists.TryGetValue((p, h.H, phase), out var buf)) return buf;
        var l = new List<int>();
        for (int b = 0; b < h.Blocks; b++)
        {
            int pair = (int)(((h.LeftRaw[b] << (2 * _wRm)) >> (2 * (p - 1))) & 0xF);
            bool act = phase == 1 ? pair is MP.NN or MP.NL or MP.NR : pair is MP.LL or MP.RR or MP.RL;
            if (act) l.Add(b);
        }
        buf = l.Count == 0 ? null : _acc.Allocate1D(l.ToArray());
        _lists[(p, h.H, phase)] = buf;
        return buf;
    }

    // Right-half positions (p < RightWidth) through the CPU engine's transition tables (see
    // Engine.BuildRightTransitions): ent[p][h] = I, A, D, esc per entry in NN, swap, emit, escape order,
    // bounds[p][h] = { NnEnd, SwapEnd, EmitEnd, total }. escapeBase(leftRaw, s, edge) and dBase(leftRaw)
    // give the block-invariant bases.
    internal void SetRightTables(int[][][] ent, int[][][] bounds, Func<ulong, int, bool, long> escapeBase, Func<ulong, long> dBase)
    {
        foreach (var h in _hs)
        {
            int maxEsc = 0;
            h.Ent = new MemoryBuffer1D<int, Stride1D.Dense>?[_wRm];
            h.Bounds = new int[_wRm][];
            for (int p = 1; p < _wRm; p++)
            {
                int[] e = ent[p][h.H];
                for (int k = 3; k < e.Length; k += 4) maxEsc = Math.Max(maxEsc, e[k]);
                h.Bounds[p] = bounds[p][h.H];
                if (e.Length > 0) h.Ent[p] = _acc.Allocate1D(e);
            }
            if (maxEsc > 15) throw new NotSupportedException("GPU sweep: escape count above 15");
            var esc = new long[16L * h.Blocks]; var escE = new long[16L * h.Blocks];
            for (int b = 0; b < h.Blocks; b++)
                for (int s = 1; s <= maxEsc; s++)
                {
                    esc[16L * b + s] = escapeBase(h.LeftRaw[b], s, false);
                    escE[16L * b + s] = escapeBase(h.LeftRaw[b], s, true);
                }
            h.Esc = _acc.Allocate1D(esc); h.EscEdge = _acc.Allocate1D(escE);
            h.DBase = _acc.Allocate1D(h.LeftRaw.Select(dBase).ToArray());
        }
        _tables = Environment.GetEnvironmentVariable("SAP_GPU_GENERIC") != "1";
    }

    public long DeviceBytes => _acc.MemorySize;

    internal void Upload(Packed12Store value, Packed12Store deferred)
    {
        Convert(value, _val, _nVal, up: true);
        Convert(deferred, _def, _nDef, up: true);
        _acc.Synchronize();
    }

    internal void Download(Packed12Store value, Packed12Store deferred)
    {
        Convert(value, _val, _nVal, up: false);
        Convert(deferred, _def, _nDef, up: false);
    }

    private void Convert(Packed12Store s, MemoryBuffer1D<ulong, Stride1D.Dense> g, long n, bool up)
    {
        int per = Packed ? 5 : 4;
        for (long i0 = 0; i0 < n; i0 += Chunk)
        {
            int cnt = (int)Math.Min(Chunk, n - i0);
            long off = i0 / 2 * 3;
            int bytes = (cnt + 1) / 2 * 3;                 // whole counter pairs; the store has slack past its end
            var tv = _tmp.View.SubView(0, bytes);
            int words = (cnt + per - 1) / per;
            var gv = g.View.SubView(i0 / per, words);
            if (up)
            {
                tv.CopyFromCPU(ref Unsafe.AsRef<byte>(s.Ptr + off), bytes);
                _unpack(words, tv, gv, cnt, _pk);
            }
            else
            {
                _pack((cnt + 1) / 2, gv, tv, cnt, _pk);
                tv.CopyToCPU(ref Unsafe.AsRef<byte>(s.Ptr + off), bytes);
            }
        }
        _acc.Synchronize();
    }

    // Research hook: SAP_GPU_PTIME=1 synchronizes after every update and prints the time per position.
    private static readonly bool PTime = Environment.GetEnvironmentVariable("SAP_GPU_PTIME") == "1";
    private readonly double[] _pt = new double[64];

    public void Update(int p)
    {
        long t0 = System.Diagnostics.Stopwatch.GetTimestamp();
        UpdateCore(p);
        if (PTime) { _acc.Synchronize(); _pt[p] += System.Diagnostics.Stopwatch.GetElapsedTime(t0).TotalSeconds; }
    }

    private void UpdateCore(int p)
    {
        if (_tables && p < _wRm) { UpdateRight(p); return; }
        if (p > _wRm && !NoLists) { UpdateLeft(p); return; }
        for (int phase = 1; phase <= 2; phase++)
            foreach (var h in _hs)
            {
                int per = Math.Max(1, int.MaxValue / h.Size);
                for (int b0 = 0; b0 < h.Blocks; b0 += per)
                {
                    int nb = Math.Min(per, h.Blocks - b0);
                    var prm = new Prm { P = p, WRm = _wRm, WRw = _wRw, Size = h.Size, BOff = b0, M = _m, Pk = _pk };
                    int threads = nb * h.Size;
                    if (phase == 1)
                        _k1(threads, prm, _val.View, _def.View, h.MateL.View, h.Base.View, h.Right.View, h.RightW.View, _lrM.View, _rM.View, _lrW.View, _rW.View);
                    else
                        _k2(threads, prm, _val.View, _def.View, h.MateL.View, h.Base.View, h.Right.View, h.RightW.View, _lrM.View, _rM.View, _lrW.View, _rW.View);
                }
            }
    }

    private void UpdateLeft(int p)
    {
        for (int phase = 1; phase <= 2; phase++)
            foreach (var h in _hs)
            {
                var list = List(p, h, phase);
                if (list is null) continue;
                var q = new Prm { P = p, WRm = _wRm, WRw = _wRw, Size = h.Size, BOff = 0, M = _m, Pk = _pk };
                var ext = new Index2D(h.Size, (int)list.Length);
                if (phase == 1)
                    _l1(ext, q, list.View, _val.View, _def.View, h.MateL.View, h.Base.View, h.Right.View, h.RightW.View, _lrM.View, _rM.View, _lrW.View, _rW.View);
                else
                    _l2(ext, q, list.View, _val.View, _def.View, h.MateL.View, h.Base.View, h.Right.View, h.RightW.View, _lrM.View, _rM.View, _lrW.View, _rW.View);
            }
    }

    private void UpdateRight(int p)
    {
        int edge = p == 1 ? 1 : 0;
        for (int phase = 1; phase <= 2; phase++)
            foreach (var h in _hs)
            {
                var ent = h.Ent![p];
                if (ent is null) continue;
                int[] bd = h.Bounds![p];
                int start = phase == 1 ? 0 : bd[1], cnt = phase == 1 ? bd[1] : bd[3] - bd[1];
                if (cnt == 0) continue;
                int per = Math.Max(1, int.MaxValue / cnt);
                for (int b0 = 0; b0 < h.Blocks; b0 += per)
                {
                    int nb = Math.Min(per, h.Blocks - b0);
                    var q = new PrmR { Cnt = cnt, Start = start, NnEnd = bd[0], SwapEnd = bd[1], EmitEnd = bd[2], BOff = b0, Edge = edge, M = _m, Pk = _pk };
                    if (phase == 1) _r1(nb * cnt, q, _val.View, _def.View, ent.View, h.Base.View, h.DBase!.View);
                    else _r2(nb * cnt, q, _val.View, _def.View, ent.View, h.Base.View, h.DBase!.View, edge == 1 ? h.EscEdge!.View : h.Esc!.View);
                }
            }
    }

    public void Synchronize() => _acc.Synchronize();

    // Prints and clears the SAP_GPU_PTIME per-position times of the run just finished.
    public void ReportTimes()
    {
        if (!PTime) return;
        for (int p = 63; p >= 1; p--)
            if (_pt[p] > 0) Console.Error.WriteLine($"gpu ptime p={p} {(p < _wRm ? "R" : p > _wRm ? "L" : "G")} {_pt[p]:F3}s");
        Array.Clear(_pt);
    }

    public void Dispose()
    {
        foreach (var h in _hs)
        {
            h.MateL.Dispose(); h.Base.Dispose(); h.Right.Dispose(); h.RightW.Dispose();
            h.DBase?.Dispose(); h.Esc?.Dispose(); h.EscEdge?.Dispose();
            if (h.Ent is not null) foreach (var e in h.Ent) e?.Dispose();
        }
        foreach (var l in _lists.Values) l?.Dispose();
        _lrM.Dispose(); _rM.Dispose(); _lrW.Dispose(); _rW.Dispose();
        _val.Dispose(); _def.Dispose(); _tmp.Dispose();
        _acc.Dispose(); _ctx.Dispose();
    }

    // ---- device code ----

    private static ulong SetPair(ulong id, int p, int w) => (id & ~(0xFUL << (2 * (p - 1)))) | ((ulong)w << (2 * (p - 1)));
    private static ulong SetPos(ulong id, int k, ulong v) => (id & ~(3UL << (2 * k))) | (v << (2 * k));
    private static ulong Shrink(ulong id, int k)
    {
        ulong msk = (1UL << (2 * k)) - 1;
        return ((id & ~msk) >> 2) | (id & msk);
    }
    private static long Enc(ulong id, int wR, ArrayView<uint> lr, ArrayView<uint> r)
        => (long)lr[(long)(id >> (2 * wR))] + r[(long)(id & ((1UL << (2 * wR)) - 1))];
    // Enc with a shortcut: if x keeps the original mate's right-half digits, its right code is known
    // (the state's own index i for the value codec, rightW[i] for the deferred one), so only the
    // left lookup is left, and that one is shared by the whole block.
    private static long EncM(ulong x, ulong mate, int i, int wR, ArrayView<uint> lr, ArrayView<uint> r)
    {
        ulong msk = (1UL << (2 * wR)) - 1;
        return ((x ^ mate) & msk) == 0 ? (long)lr[(long)(x >> (2 * wR))] + i : Enc(x, wR, lr, r);
    }
    private static long EncW(ulong x, ulong mate, int i, int wR, ArrayView<uint> lr, ArrayView<uint> r, ArrayView<uint> rightW)
    {
        ulong msk = (1UL << (2 * wR)) - 1;
        return ((x ^ mate) & msk) == 0 ? (long)lr[(long)(x >> (2 * wR))] + rightW[i] : Enc(x, wR, lr, r);
    }

    private static uint AddM(uint a, uint b, uint m) { uint s = a + b; return s >= m ? s - m : s; }

    // Counter storage: pk = 0: 16-bit fields (counter i = bits 16(i%4).. of word i/4); pk = 1: 12-bit
    // fields, five per word (counter i = bits 12(i%5).. of word i/5, bits 60..63 unused).
    private static uint Ld(ArrayView<ulong> a, long i, int pk)
    {
        if (pk == 0) return a.Cast<ushort>()[i];
        long w = i / 5;
        return (uint)(a[w] >> (int)(12 * (i - 5 * w))) & 0xFFF;
    }

    // Plain store for 16-bit fields; a compare-and-swap for packed ones, whose word neighbours other
    // threads may be writing (nobody else writes this counter in the same phase).
    private static void St(ArrayView<ulong> a, long i, uint v, int pk)
    {
        if (pk == 0) { a.Cast<ushort>()[i] = (ushort)v; return; }
        long w = i / 5;
        int sh = (int)(12 * (i - 5 * w));
        ulong old = a[w];
        while (true)
        {
            ulong neu = (old & ~(0xFFFUL << sh)) | ((ulong)v << sh);
            ulong seen = Atomic.CompareExchange(ref a[w], old, neu);
            if (seen == old) return;
            old = seen;
        }
    }

    private static void AAdd(ArrayView<ulong> a, long i, uint add, uint m, int pk)
    {
        if (pk == 0)
        {
            var w32 = a.Cast<uint>();
            long wi = i >> 1;
            int s16 = (int)(i & 1) * 16;
            uint o32 = w32[wi];
            while (true)
            {
                uint n32 = (o32 & ~(0xFFFFu << s16)) | (AddM((o32 >> s16) & 0xFFFF, add, m) << s16);
                uint seen32 = Atomic.CompareExchange(ref w32[wi], o32, n32);
                if (seen32 == o32) return;
                o32 = seen32;
            }
        }
        long w = i / 5;
        int sh = (int)(12 * (i - 5 * w));
        ulong old = a[w];
        while (true)
        {
            ulong neu = (old & ~(0xFFFUL << sh)) | ((ulong)AddM((uint)(old >> sh) & 0xFFF, add, m) << sh);
            ulong seen = Atomic.CompareExchange(ref a[w], old, neu);
            if (seen == old) return;
            old = seen;
        }
    }

    private static void Phase1(Index1D t, Prm q, ArrayView<ulong> val, ArrayView<ulong> def, ArrayView<ulong> mateL, ArrayView<long> bas,
        ArrayView<ulong> right, ArrayView<uint> rightW, ArrayView<uint> lrM, ArrayView<uint> rM, ArrayView<uint> lrW, ArrayView<uint> rW)
        => Body1(t % q.Size, q.BOff + t / q.Size, q, val, def, mateL, bas, right, rightW, lrM, rM, lrW, rW);

    // Left-half positions: the transition kind is fixed per block, so only the listed blocks run, one
    // thread per (state X, list entry Y).
    private static void Phase1L(Index2D t, Prm q, ArrayView<int> list, ArrayView<ulong> val, ArrayView<ulong> def, ArrayView<ulong> mateL,
        ArrayView<long> bas, ArrayView<ulong> right, ArrayView<uint> rightW, ArrayView<uint> lrM, ArrayView<uint> rM, ArrayView<uint> lrW, ArrayView<uint> rW)
        => Body1(t.X, list[t.Y], q, val, def, mateL, bas, right, rightW, lrM, rM, lrW, rW);

    private static void Phase2L(Index2D t, Prm q, ArrayView<int> list, ArrayView<ulong> val, ArrayView<ulong> def,
        ArrayView<ulong> mateL, ArrayView<long> bas, ArrayView<ulong> right, ArrayView<uint> rightW, ArrayView<uint> lrM, ArrayView<uint> rM,
        ArrayView<uint> lrW, ArrayView<uint> rW)
        => Body2(t.X, list[t.Y], q, val, def, mateL, bas, right, rightW, lrM, rM, lrW, rW);

    private static void Body1(int i, int b, Prm q, ArrayView<ulong> val, ArrayView<ulong> def, ArrayView<ulong> mateL, ArrayView<long> bas,
        ArrayView<ulong> right, ArrayView<uint> rightW, ArrayView<uint> lrM, ArrayView<uint> rM, ArrayView<uint> lrW, ArrayView<uint> rW)
    {
        ulong mate = mateL[b] | right[i];
        int p = q.P;
        int pair = (int)((mate >> (2 * (p - 1))) & 0xF);
        if (pair != MP.NN && pair != MP.NL && pair != MP.NR) return;
        long c = bas[b] + i;
        long d = EncW(Shrink(mate, p), mate, i, q.WRw, lrW, rW, rightW);
        int pk = q.Pk;
        uint vc = Ld(val, c, pk), vd = Ld(def, d, pk);
        if (pair == MP.NN)
        {
            if (vc != 0)
            {
                long cc = EncM(SetPair(mate, p, MP.LR), mate, i, q.WRm, lrM, rM);
                St(val, cc, AddM(Ld(val, cc, pk), vc, q.M), pk);
            }
            if (vd != 0) { St(val, c, AddM(vc, vd, q.M), pk); St(def, d, 0, pk); }
            return;
        }
        long cc2 = EncM(SetPair(mate, p, pair == MP.NL ? MP.LN : MP.RN), mate, i, q.WRm, lrM, rM);
        uint vcc = Ld(val, cc2, pk);
        if (p == 1)
        {
            uint vd2 = AddM(vd, vcc, q.M);                 // d += cc; cc += c; c += d; d = 0
            St(val, cc2, AddM(vcc, vc, q.M), pk);
            St(val, c, AddM(vc, vd2, q.M), pk);
            St(def, d, 0, pk);
        }
        else
        {
            if ((vc | vcc | vd) == 0) return;              // tmp = c; c += cc; c += d; d = tmp
            St(val, c, AddM(AddM(vc, vcc, q.M), vd, q.M), pk);
            St(def, d, vc, pk);
        }
    }

    private static void Phase2(Index1D t, Prm q, ArrayView<ulong> val, ArrayView<ulong> def, ArrayView<ulong> mateL,
        ArrayView<long> bas, ArrayView<ulong> right, ArrayView<uint> rightW, ArrayView<uint> lrM, ArrayView<uint> rM, ArrayView<uint> lrW, ArrayView<uint> rW)
        => Body2(t % q.Size, q.BOff + t / q.Size, q, val, def, mateL, bas, right, rightW, lrM, rM, lrW, rW);

    private static void Body2(int i, int b, Prm q, ArrayView<ulong> val, ArrayView<ulong> def, ArrayView<ulong> mateL,
        ArrayView<long> bas, ArrayView<ulong> right, ArrayView<uint> rightW, ArrayView<uint> lrM, ArrayView<uint> rM, ArrayView<uint> lrW, ArrayView<uint> rW)
    {
        ulong mate = mateL[b] | right[i];
        int p = q.P;
        int pair = (int)((mate >> (2 * (p - 1))) & 0xF);
        if (pair != MP.LL && pair != MP.RR && pair != MP.RL) return;
        uint vc = Ld(val, bas[b] + i, q.Pk);
        if (vc == 0) return;
        ulong m2 = SetPair(mate, p, MP.NN);
        if (pair == MP.LL)
        {
            int k = p - 1, s = 1;
            while (s > 0 && k > 0)
            {
                k--;
                ulong v = (m2 >> (2 * k)) & 3;
                if (v == (ulong)MV.L) s++;
                else if (v == (ulong)MV.R) s--;
            }
            m2 = SetPos(m2, k, (ulong)MV.L);
        }
        else if (pair == MP.RR)
        {
            int k = p, s = 1;
            while (s > 0 && k < 31)
            {
                k++;
                ulong v = (m2 >> (2 * k)) & 3;
                if (v == (ulong)MV.L) s--;
                else if (v == (ulong)MV.R) s++;
            }
            m2 = SetPos(m2, k, (ulong)MV.R);
        }
        if (p == 1) AAdd(val, EncM(m2, mate, i, q.WRm, lrM, rM), vc, q.M, q.Pk);
        else AAdd(def, EncW(Shrink(m2, p - 1), mate, i, q.WRw, lrW, rW, rightW), vc, q.M, q.Pk);
    }

    // Table-driven right-half update, phase 1: NN and swap entries (as Engine.UpdateBlockRightScalar).
    private static void TPhase1(Index1D t, PrmR q, ArrayView<ulong> val, ArrayView<ulong> def, ArrayView<int> ent,
        ArrayView<long> bas, ArrayView<long> dbas)
    {
        int e = q.Start + t % q.Cnt, b = q.BOff + t / q.Cnt;
        long cb = bas[b];
        long c = cb + ent[4 * e], cc = cb + ent[4 * e + 1], d = dbas[b] + ent[4 * e + 2];
        int pk = q.Pk;
        uint vc = Ld(val, c, pk), vd = Ld(def, d, pk);
        if (e < q.NnEnd)
        {
            if (vc != 0) St(val, cc, AddM(Ld(val, cc, pk), vc, q.M), pk);
            if (vd != 0) { St(val, c, AddM(vc, vd, q.M), pk); St(def, d, 0, pk); }
            return;
        }
        uint vcc = Ld(val, cc, pk);
        if (q.Edge != 0)
        {
            uint vd2 = AddM(vd, vcc, q.M);
            St(val, cc, AddM(vcc, vc, q.M), pk);
            St(val, c, AddM(vc, vd2, q.M), pk);
            St(def, d, 0, pk);
        }
        else
        {
            if ((vc | vcc | vd) == 0) return;
            St(val, c, AddM(AddM(vc, vcc, q.M), vd, q.M), pk);
            St(def, d, vc, pk);
        }
    }

    // Phase 2: emit and escape entries, atomic adds (value array at the row edge, deferred otherwise).
    private static void TPhase2(Index1D t, PrmR q, ArrayView<ulong> val, ArrayView<ulong> def, ArrayView<int> ent,
        ArrayView<long> bas, ArrayView<long> dbas, ArrayView<long> esc)
    {
        int e = q.Start + t % q.Cnt, b = q.BOff + t / q.Cnt;
        long cb = bas[b];
        uint vc = Ld(val, cb + ent[4 * e], q.Pk);
        if (vc == 0) return;
        if (e < q.EmitEnd)
        {
            if (q.Edge != 0) AAdd(val, cb + ent[4 * e + 1], vc, q.M, q.Pk);
            else AAdd(def, dbas[b] + ent[4 * e + 2], vc, q.M, q.Pk);
        }
        else
        {
            long eb = esc[16L * b + ent[4 * e + 3]];
            if (q.Edge != 0) AAdd(val, eb + ent[4 * e + 1], vc, q.M, q.Pk);
            else AAdd(def, eb + ent[4 * e + 2], vc, q.M, q.Pk);
        }
    }

    // CPU layout: two 12-bit counters per 3 bytes (counter k at byte 3k/2, shifted by 4 if odd), k from
    // the chunk's (even) first counter. Upload: one thread per GPU word, so no two threads share a word.
    private static uint Get12(ArrayView<byte> src, int k)
    {
        int o = (3 * k) >> 1;
        return ((src[o] | ((uint)src[o + 1] << 8)) >> ((k & 1) * 4)) & 0xFFF;
    }

    private static void Unpack(Index1D w, ArrayView<byte> src, ArrayView<ulong> dst, int cnt, int pk)
    {
        int per = pk != 0 ? 5 : 4, bits = pk != 0 ? 12 : 16;
        ulong word = 0;
        for (int k = 0; k < per; k++)
        {
            int idx = per * w + k;
            if (idx < cnt) word |= (ulong)Get12(src, idx) << (bits * k);
        }
        dst[w] = word;
    }

    // Download: one thread per CPU counter pair (3 bytes), reading from the chunk's GPU words.
    private static void Pack(Index1D j, ArrayView<ulong> src, ArrayView<byte> dst, int cnt, int pk)
    {
        uint w = Ld(src, 2 * j, pk);
        if (2 * j + 1 < cnt) w |= Ld(src, 2 * j + 1, pk) << 12;
        dst[3 * j] = (byte)w;
        dst[3 * j + 1] = (byte)(w >> 8);
        dst[3 * j + 2] = (byte)(w >> 16);
    }
}
