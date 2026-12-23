using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using System.Runtime.Intrinsics;
using System.Runtime.Intrinsics.X86;

namespace SelfAvoidingPaths;

// Dense (GGCount-style) engine — a C# port of the method that holds the
// A007764 record (n = 26, 27):
//
//   H. Iwashita, Y. Nakazawa, J. Kawahara, T. Uno, S. Minato,
//   "Efficient Computation of the Number of Paths in a Grid Graph with
//   Minimal Perfect Hash Functions", TCS-TR-A-13-64, Hokkaido Univ., 2013.
//   Reference implementation: https://github.com/kunisura/GGCount
//
// Key ideas (vs. the hash-table frontier engine in FrontierCounter):
//  * A mate state is a noncrossing parenthesis string ('.', '(', ')') over
//    the frontier. All *valid* strings are ranked into consecutive integers
//    0..codeSize-1 by precomputed Motzkin-number code tables — a minimal
//    perfect hash: encode(mate) = codeLR[leftHalf] + codeR[rightHalf].
//  * Counts live in one dense array indexed by rank: no keys, no hashing,
//    no dedup (duplicate children are literally the same array slot).
//  * The array is updated IN PLACE, one grid vertex at a time, with a small
//    width-(w-1) "deferred" side array — peak memory is one layer, not two.
//  * Lock-free parallelism: codes are grouped by the '.'-vs-paren pattern of
//    the left-part positions; one vertex update never crosses groups
//    (transitions flip '(' <-> ')' but never paren <-> '.', except at the
//    two "ungrouped" positions around the current vertex).
//  * Counts are pluggable: fixed-width limbs (exact) or a single ulong
//    modulo m (8 bytes/state; m = 2^64 is free wraparound) — combine runs
//    over coprime moduli with the Chinese Remainder Theorem for the exact
//    value at a fraction of the RAM.

/// <summary>
/// Counts corner-to-corner self-avoiding paths on the n x n vertex grid
/// (OEIS A007764) with the dense in-place engine. Exact limb mode, single
/// modular mode, or CRT orchestration over coprime moduli.
/// </summary>
public sealed partial class DenseCounter
{
    private readonly int _cols;       // vertices per row = frontier width (n for the square grid)
    private readonly int _rows;
    /// <summary>Names the grid in state and checkpoint files: "n", or "RxC" when not square.</summary>
    private string Tag => _rows == _cols ? $"{_cols}" : $"{_rows}x{_cols}";
    // The grid in checkpoint headers: n for a square one (as always), else both sides.
    private int GridId => _rows == _cols ? _cols : _rows << 8 | _cols;
    private readonly MateCodec _mc;   // full-width codec
    private readonly MateCodec _wc;   // width-1 codec for the deferred array
    private ulong[][][]? _rt;         // right-half transition tables [p][h][i], built on first run
    private RtKinds[][]? _rk;         // per-kind index lists over _rt [p][h]
    private RtEntry[][][]? _re;       // _rt decoded in _rk order (NN, swap, emit) [p][h][k]
    private int[][][]? _rr;           // vectorizable runs of _re's NN and swap entries [p][h] (see BuildRightRuns)
    private GpuSweep? _gpu;           // SAP_GPU=1: device state kept across the runs of a campaign (GpuSweep.cs)
    private int[][]? _sr;             // vectorizable runs of the straddle '.'-left passes [h] (see BuildStraddleRuns)

    // One right-update state in pass order: its index in the block and its two
    // decoded offsets (value target A, deferred D), so the 12-bit loops make one
    // sequential load per state instead of idx[k] then a scattered t[i] plus field
    // extraction. Escapes (after EmitEnd) still use _rt/_rk.
    internal struct RtEntry
    {
        public int I, A, D;
    }

    // See Engine.BuildRightKinds.
    private sealed class RtKinds
    {
        public required int[] Idx;          // entry indices, grouped by kind, ascending within a kind
        public int NnEnd, SwapEnd, EmitEnd; // Idx[0..NnEnd) NN, ..SwapEnd swap, ..EmitEnd emit, ..end escape
    }
    private uint[][]? _lt;            // left-update deferred offsets [h][i]
    private uint[][][]? _llt;         // same after an LL match flip [s][h][i]
    private uint[][]? _lta;           // _lt as absolute offsets in the canonical 3-block layout [h][i]
    private bool[]? _ltaId;           // per h: _lta[h] is the identity (see Engine.IsIdentityLayout)
    private uint[][][]? _llta;        // _llt likewise (layout height h-2) [s][h][i]
    private StraddleTable[]? _st;     // p == RightWidth update tables [h]

    // See Engine.BuildStraddleTables.
    private sealed class StraddleTable
    {
        public required int[] Idx;        // right-mate indices grouped by top value: '.', ')', '('
        public int NEnd, REnd;            // Idx[0..NEnd) top '.', ..REnd top ')', ..end top '('
        public required uint[] A;         // mc right offset after the transition's top change
        public required uint[] DFlip;     // top '(' only: wc right offset (below top) with its matching ')' flipped to '('
    }

    public long StateCount => _mc.CodeSize;
    public long DeferredCount => _wc.CodeSize;
    /// <summary>Bytes of the precomputed update tables (all built from the right-mate lists).</summary>
    public long TransitionTableBytes
    {
        get
        {
            long mates = 0;
            for (int h = 0; h <= _mc.MaxSplitHeight; h++) mates += _mc.RightBlock(h).Length;
            // right transitions (p < wR) + their per-kind index lists (upper bound)
            // + left table + LL table (s in 1..wR)
            return (_mc.RightWidth - 1) * mates * (sizeof(ulong) + sizeof(int))
                + (1 + _mc.RightWidth) * mates * sizeof(uint);
        }
    }

    public DenseCounter(int n) : this(n, n) { }

    /// <summary>
    /// Corner-to-corner paths on the rows x cols vertex grid. Memory grows as 3^cols and time
    /// linearly in rows, so pass the shorter side as cols (the count is the same either way).
    /// </summary>
    public DenseCounter(int rows, int cols)
    {
        if (cols < 2 || rows < 2) throw new ArgumentOutOfRangeException(cols < 2 ? nameof(cols) : nameof(rows), "use sides >= 2 (a side of 1 gives exactly 1 path)");
        if (cols > 32) throw new ArgumentOutOfRangeException(nameof(cols), "mate strings are limited to 32 positions (one ulong)");
        if (rows > 65535) throw new ArgumentOutOfRangeException(nameof(rows), "at most 65535 rows");
        _cols = cols;
        _rows = rows;
        _mc = new MateCodec(_cols, (_cols + 1) / 2, 1, 0);
        // The deferred codec's right width is one LESS than the main codec's:
        // every group-fixed left position q >= mc.wR maps (after Shrink) to
        // q-1 >= wc.wR, i.e. into the deferred codec's LEFT half. States from
        // different parallel groups therefore always hit different deferred
        // BLOCKS, which (with even-aligned block bases) means different bytes —
        // required for lock-free group parallelism under 12-bit packed storage.
        _wc = new MateCodec(_cols - 1, (_cols + 1) / 2 - 1, 1, 0);
    }

    /// <summary>Exact count with fixed-width limb arithmetic.</summary>
    public BigInteger CountExact(int? maxDegreeOfParallelism = null, Action<int, int>? progress = null)
    {
        int valWidth = Math.Max(2, (int)Math.Ceiling(0.25 * _rows * _cols * 3.3219 / 64.0));
        ulong[] answer = Run<LimbArith, ulong[]>(new LimbArith(valWidth), maxDegreeOfParallelism, progress);
        return StateStore.ToBigInteger(answer);
    }

    /// <summary>Count modulo <paramref name="modulus"/> in 64-bit storage (0 = modulo 2^64).</summary>
    public ulong CountMod(ulong modulus, int? maxDegreeOfParallelism = null, Action<int, int>? progress = null, string? checkpointPath = null, LadderRun? ladder = null)
        => Run<Mod64Arith, ulong[]>(new Mod64Arith(modulus), maxDegreeOfParallelism, progress, checkpointPath, modulus, ladder)[0];

    /// <summary>Count modulo <paramref name="modulus"/> in 32-bit storage (0 = modulo 2^32); half the RAM.</summary>
    public ulong CountMod32(uint modulus, int? maxDegreeOfParallelism = null, Action<int, int>? progress = null, string? checkpointPath = null, LadderRun? ladder = null)
        => Run<Mod32Arith, uint[]>(new Mod32Arith(modulus), maxDegreeOfParallelism, progress, checkpointPath, modulus, ladder)[0];

    /// <summary>Count modulo <paramref name="modulus"/> in 12-bit packed storage (0 = modulo 4096); 1.5 bytes/state, chunked.</summary>
    public ulong CountMod12(uint modulus, int? maxDegreeOfParallelism = null, Action<int, int>? progress = null, string? checkpointPath = null, LadderRun? ladder = null)
        => Run<Mod12Arith, Packed12Store>(new Mod12Arith(modulus), maxDegreeOfParallelism, progress, checkpointPath, modulus, ladder)[0];

    /// <summary>Count modulo <paramref name="modulus"/> in 16-bit storage (0 = modulo 65536); 2 bytes/state.</summary>
    public ulong CountMod16(uint modulus, int? maxDegreeOfParallelism = null, Action<int, int>? progress = null, string? checkpointPath = null, LadderRun? ladder = null)
        => Run<Mod16Arith, Native16Store>(new Mod16Arith(modulus), maxDegreeOfParallelism, progress, checkpointPath, modulus, ladder)[0];
}
