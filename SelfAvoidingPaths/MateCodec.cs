using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using System.Runtime.Intrinsics;
using System.Runtime.Intrinsics.X86;

namespace SelfAvoidingPaths;

// Mate strings and their minimal perfect hash (see DenseCounter.cs for the method).

internal enum MV : byte { N = 0, R = 1, L = 2, X = 3 }   // '.', ')', '(', unused

/// <summary>Mate string, 2 bits per frontier position, position 0 = rightmost.</summary>
internal struct Mate(ulong id)
{
    public ulong Id = id;

    public static Mate At(int k, MV u) => new((ulong)u << (2 * k));

    public readonly MV Get(int k) => (MV)((Id >> (2 * k)) & 3);
    public void Set(int k, MV v) => Id = (Id & ~(3UL << (2 * k))) | ((ulong)v << (2 * k));

    /// <summary>Pair (position k, position k-1) as a 4-bit value; high 2 bits = k.</summary>
    public readonly int GetPair(int k) => (int)((Id >> (2 * (k - 1))) & 0xF);
    public void SetPair(int k, int w) => Id = (Id & ~(0xFUL << (2 * (k - 1)))) | ((ulong)w << (2 * (k - 1)));

    /// <summary>Remove position k (higher positions shift down one slot).</summary>
    public readonly Mate Shrink(int k)
    {
        ulong m = (1UL << (2 * k)) - 1;
        return new(((Id & ~m) >> 2) | (Id & m));
    }

    public readonly Mate GetRight(int k) => new(Id & ((1UL << (2 * k)) - 1));
    public readonly Mate ShiftLeft(int k) => new(Id << (2 * k));
    public readonly Mate ShiftRight(int k) => new(Id >> (2 * k));

    public static Mate operator |(Mate a, Mate b) => new(a.Id | b.Id);
}

// Pair constants (high 2 bits = position p, low 2 = position p-1).
internal static class MP
{
    public const int NN = 0x0, NR = 0x1, NL = 0x2;
    public const int RN = 0x4, RR = 0x5, RL = 0x6;
    public const int LN = 0x8, LR = 0x9, LL = 0xA;
}

/// <summary>
/// Minimal perfect hash for mate strings of a fixed width: ranks every valid
/// noncrossing string (left boundary height hL, right boundary height hR)
/// into consecutive integers. Split into left/right halves so the raw-ID
/// lookup tables stay small: encode(m) = codeLR[leftId] + codeR[rightId].
/// </summary>
internal sealed class MateCodec
{
    internal struct CodeTable
    {
        public long Base;      // first code of this left-mate's block
        public long Size;      // number of right mates in the block
        public Mate MateL;     // left half, pre-shifted into full-width position
        public Mate[] MateR;   // the right-mate list shared by all lefts landing at this height
        public int Height;     // split height h: MateR == RightBlock(h)
    }

    private readonly int _wL, _wR, _hL, _hR, _hC;
    private long _codeSize, _codeSizeL;
    private readonly long[] _codeLR;    // left raw id -> block base code
    private readonly long[] _codeL;     // left raw id -> left index (into _codeTable)
    private readonly long[] _codeR;     // right raw id -> offset within its height block
    private readonly Mate[][] _rightBlock;   // per split-height: all right mates
    private readonly long[] _rightFill;      // fill cursor per height block
    private readonly CodeTable[] _codeTable;

    public int LeftWidth => _wL;
    public int RightWidth => _wR;
    public int LeftHeight => _hL;
    public int CenterHeight => _hC;
    public long CodeSize => _codeSize;
    public long CodeSizeL => _codeSizeL;

    public MateCodec(int width, int rightWidth, int leftHeight, int rightHeight)
    {
        if (width < 1) throw new ArgumentOutOfRangeException(nameof(width));
        _wR = (rightWidth < 1) ? 1 : Math.Min(width, rightWidth);
        _wL = width - _wR;
        _hL = leftHeight;
        _hR = rightHeight;
        _hC = Math.Min(_hL + _wL, _hR + _wR);

        long mateSizeL = (_wL >= 1) ? 3L << (2 * (_wL - 1)) : 1;
        long mateSizeR = 3L << (2 * (_wR - 1));
        _codeLR = new long[mateSizeL];
        _codeL = new long[mateSizeL];
        _codeR = new long[mateSizeR];

        _rightBlock = new Mate[_hC + 1][];
        _rightFill = new long[_hC + 1];
        for (int h = 0; h <= _hC; h++)
        {
            _rightBlock[h] = new Mate[Motzkin(_wR, h, _hR)];
            FillCodeR(h, _wR, h, _hR, default);
        }

        long nLeft = 0;
        for (int h = 0; h <= _hC; h++) nLeft += Motzkin(_wL, _hL, h);
        _codeTable = new CodeTable[nLeft];
        FillCodeL(_wL, _hL, default);
    }

    public ref readonly CodeTable Table(long i) => ref _codeTable[i];
    // Raw rank tables, for the GPU sweep (GpuSweep.cs) to copy to the device.
    internal long[] CodeLRTable => _codeLR;
    internal long[] CodeRTable => _codeR;
    /// <summary>Highest split height (right-mate lists exist for 0..MaxSplitHeight).</summary>
    public int MaxSplitHeight => _hC;
    public Mate[] RightBlock(int h) => _rightBlock[h];

    public long Encode(in Mate mate)
    {
        ulong mL = mate.ShiftRight(_wR).Id;
        ulong mR = mate.GetRight(_wR).Id;
        return _codeLR[(long)mL] + _codeR[(long)mR];
    }

    public long EncodeL(in Mate mateL) => _codeL[(long)mateL.Id];

    // Raw halves of Encode, for callers that can hoist the block-invariant part
    // out of an inner loop: Encode(m) == CodeLRAt(leftRaw) + CodeRAt(rightRaw)
    // where leftRaw = m.Id >> 2*RightWidth and rightRaw = m.Id & rightMask.
    public long CodeLRAt(ulong leftRaw) => _codeLR[(long)leftRaw];
    public long CodeRAt(ulong rightRaw) => _codeR[(long)rightRaw];

    /// <summary>Motzkin-style path count: width w, height h1 -> h2, staying >= 0.</summary>
    private static readonly Dictionary<(int, int, int), long> MotzkinCache = new();

    private static long Motzkin(int w, int h1, int h2)
    {
        if (w == 0 && h1 == h2) return 1;
        if (w <= 0 || h1 < 0 || h2 < 0) return 0;
        if (w < Math.Abs(h1 - h2)) return 0;
        if (MotzkinCache.TryGetValue((w, h1, h2), out long m)) return m;
        m = Motzkin(w - 1, h1 + 1, h2) + Motzkin(w - 1, h1, h2) + Motzkin(w - 1, h1 - 1, h2);
        MotzkinCache[(w, h1, h2)] = m;
        return m;
    }

    // Enumerate all right-half strings landing block h; record each mate's
    // offset within its block (the low part of the perfect hash).
    private void FillCodeR(int h, int w, int h1, int h2, Mate mR)
    {
        if (w == 0 && h1 == h2)
        {
            _codeR[(long)mR.Id] = _rightFill[h];
            _rightBlock[h][_rightFill[h]++] = mR;
            return;
        }
        if (w <= 0 || h1 < 0 || h2 < 0) return;
        if (w < Math.Abs(h1 - h2)) return;

        w--;
        FillCodeR(h, w, h1, h2, mR);
        mR.Set(w, MV.R);
        FillCodeR(h, w, h1 - 1, h2, mR);
        mR.Set(w, MV.L);
        FillCodeR(h, w, h1 + 1, h2, mR);
    }

    // Enumerate all left-half strings; assign each a contiguous code block
    // sized by the right-mate list at its landing height. Block bases are
    // padded to EVEN counter indices so that two counters from different
    // blocks never share a byte under 12-bit packed storage (adjacent 12-bit
    // counters share a middle byte; within a block all writes come from one
    // worker, so only cross-block adjacency could race).
    private void FillCodeL(int w, int h, Mate mL)
    {
        if (w == 0 && 0 <= h && h <= _hC)
        {
            if ((_codeSize & 1) != 0) _codeSize++;   // even-align the block base
            Mate[] block = _rightBlock[h];
            _codeTable[_codeSizeL] = new CodeTable
            {
                Base = _codeSize,
                Size = block.Length,
                MateL = mL.ShiftLeft(_wR),
                MateR = block,
                Height = h,
            };
            _codeLR[(long)mL.Id] = _codeSize;
            _codeSize += block.Length;
            _codeL[(long)mL.Id] = _codeSizeL++;
            return;
        }
        if (w <= 0 || h < 0 || w < h - _hC) return;

        w--;
        FillCodeL(w, h, mL);
        mL.Set(w, MV.R);
        FillCodeL(w, h - 1, mL);
        mL.Set(w, MV.L);
        FillCodeL(w, h + 1, mL);
    }
}
