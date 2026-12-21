using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using System.Runtime.Intrinsics;
using System.Runtime.Intrinsics.X86;

namespace SelfAvoidingPaths;

// Counter storage and arithmetic for the dense engine: 64/32/16/12-bit modular counts and exact limbs.

/// <summary>Block-wise raw I/O for large primitive arrays (past the 2 GB span limit).</summary>
internal static class ArrayIO
{
    private const int Block = 1 << 24;   // elements per Write/Read call

    public static void Write<T>(T[] a, Stream s) where T : unmanaged
    {
        for (int off = 0; off < a.Length; off += Block)
        {
            int cnt = Math.Min(Block, a.Length - off);
            s.Write(MemoryMarshal.AsBytes(a.AsSpan(off, cnt)));
        }
    }

    public static void Read<T>(T[] a, Stream s) where T : unmanaged
    {
        for (int off = 0; off < a.Length; off += Block)
        {
            int cnt = Math.Min(Block, a.Length - off);
            Span<byte> bytes = MemoryMarshal.AsBytes(a.AsSpan(off, cnt));
            int got = 0;
            while (got < bytes.Length)
            {
                int k = s.Read(bytes[got..]);
                if (k <= 0) throw new EndOfStreamException("truncated checkpoint");
                got += k;
            }
        }
    }
}

/// <summary>
/// Pluggable count arithmetic over an opaque counter store (flat array,
/// chunked array, or bit-packed chunks). Counter index i is a logical index;
/// the store's layout is the arith's own business. Scratch transfers use a
/// small ulong[TmpLen] buffer.
/// </summary>
internal interface IArith<TStore> where TStore : class
{
    /// <summary>ulongs of scratch needed to hold one counter</summary>
    int TmpLen { get; }
    TStore Allocate(long counters);
    /// <summary>dst[di] += src[si]</summary>
    void Add(TStore dst, long di, TStore src, long si);
    bool IsZero(TStore a, long i);
    /// <summary>tmp = a[i]</summary>
    void Save(TStore a, long i, ulong[] tmp);
    /// <summary>a[i] = tmp</summary>
    void Restore(ulong[] tmp, TStore a, long i);
    void SetZero(TStore a, long i);
    /// <summary>set counter i to the integer 1</summary>
    void SetOne(TStore a, long i);

    // Scalar fast path (counter fits one ulong): load/store a counter as a
    // plain value so a multi-step update decodes and encodes each counter once.
    // Only valid when Scalar is true (a JIT-time constant per arith struct).
    bool Scalar { get; }
    ulong Load(TStore a, long i);
    void Store(TStore a, long i, ulong v);
    /// <summary>(x + y) mod m for reduced x, y</summary>
    ulong Sum(ulong x, ulong y);
    /// <summary>Dump the raw store to a stream (for checkpointing).</summary>
    void Serialize(TStore a, Stream s);
    /// <summary>Reload a store previously written by <see cref="Serialize"/>.</summary>
    void Deserialize(TStore a, Stream s);
}

/// <summary>Single-ulong counts mod m; m == 0 means mod 2^64 (free wraparound).</summary>
internal readonly struct Mod64Arith(ulong modulus) : IArith<ulong[]>
{
    private readonly ulong _m = modulus;
    public int TmpLen => 1;
    public ulong[] Allocate(long counters) => new ulong[counters];

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Add(ulong[] dst, long di, ulong[] src, long si)
    {
        ulong b = src[si];
        ulong s = unchecked(dst[di] + b);
        if (_m == 0) { dst[di] = s; return; }   // 2^64: free wraparound (uniform, predictable)
        // Branch-free reduction (see Mod32Arith.Add): subtract m iff s >= m or the add wrapped.
        ulong wrap = (ulong)-(long)(s < b ? 1UL : 0UL) | (ulong)-(long)(s >= _m ? 1UL : 0UL);
        dst[di] = s - (_m & wrap);
    }

    public bool IsZero(ulong[] a, long i) => a[i] == 0;
    public void Save(ulong[] a, long i, ulong[] tmp) => tmp[0] = a[i];
    public void Restore(ulong[] tmp, ulong[] a, long i) => a[i] = tmp[0];
    public void SetZero(ulong[] a, long i) => a[i] = 0;
    public void SetOne(ulong[] a, long i) => a[i] = 1;
    public bool Scalar => true;
    public ulong Load(ulong[] a, long i) => a[i];
    public void Store(ulong[] a, long i, ulong v) => a[i] = v;
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ulong Sum(ulong x, ulong y)
    {
        ulong s = unchecked(x + y);
        if (_m == 0) return s;
        ulong wrap = (ulong)-(long)(s < y ? 1UL : 0UL) | (ulong)-(long)(s >= _m ? 1UL : 0UL);
        return s - (_m & wrap);
    }
    public void Serialize(ulong[] a, Stream s) => ArrayIO.Write(a, s);
    public void Deserialize(ulong[] a, Stream s) => ArrayIO.Read(a, s);
}

/// <summary>Single-uint counts mod m; m == 0 means mod 2^32 (free wraparound). Half the RAM of Mod64.</summary>
internal readonly struct Mod32Arith(uint modulus) : IArith<uint[]>
{
    // Modulus widened to 64 bits (0 -> 2^32) so the reduction is one uniform
    // branch-free form: with residues uniform in [0, m) the "sum >= m" test is
    // a coin flip, and as a branch it mispredicted ~half the time (a prime
    // modulus swept 1.7x slower than 2^32 before this).
    private readonly ulong _m = modulus == 0 ? 1UL << 32 : modulus;
    public int TmpLen => 1;
    public uint[] Allocate(long counters) => new uint[counters];

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Add(uint[] dst, long di, uint[] src, long si)
    {
        ulong t = (ulong)dst[di] + src[si] - _m;              // in [-m, m): wraps below zero
        dst[di] = (uint)(t + (_m & (ulong)((long)t >> 63)));  // add m back iff negative
    }

    public bool IsZero(uint[] a, long i) => a[i] == 0;
    public void Save(uint[] a, long i, ulong[] tmp) => tmp[0] = a[i];
    public void Restore(ulong[] tmp, uint[] a, long i) => a[i] = (uint)tmp[0];
    public void SetZero(uint[] a, long i) => a[i] = 0;
    public void SetOne(uint[] a, long i) => a[i] = 1;
    public bool Scalar => true;
    public ulong Load(uint[] a, long i) => a[i];
    public void Store(uint[] a, long i, ulong v) => a[i] = (uint)v;
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ulong Sum(ulong x, ulong y)
    {
        ulong t = x + y - _m;
        return t + (_m & (ulong)((long)t >> 63));
    }
    public void Serialize(uint[] a, Stream s) => ArrayIO.Write(a, s);
    public void Deserialize(uint[] a, Stream s) => ArrayIO.Read(a, s);
}

/// <summary>
/// One flat native allocation of packed 12-bit counters (counter i in the 16
/// bits at byte (i*3)/2, shifted up 4 when i is odd). Native because a single
/// .NET array is capped near 2 GB, and n=24 needs ~11 GB; flat (rather than
/// chunked) so every access is plain address arithmetic with no per-access
/// chunk lookup. Zero-initialized. Freed deterministically by Dispose (the
/// engine disposes its stores at the end of a sweep), with a finalizer backstop.
/// </summary>
internal sealed unsafe class Packed12Store : IDisposable
{
    public readonly long Counters;
    public readonly long Bytes;
    private byte* _p;

    public Packed12Store(long counters)
    {
        Counters = counters;
        Bytes = (counters * 3 + 1) / 2 + 1;    // +1 so the u16 access of the last counter stays in bounds
        // +32 slack (not part of Bytes/serialization): Packed12Simd.Unpack reads a
        // few bytes past a 16-counter chunk.
        _p = (byte*)NativeMemory.AllocZeroed((nuint)(Bytes + 32));
        GC.AddMemoryPressure(Bytes);
    }

    public byte* Ptr => _p;

    public void Dispose()
    {
        Free();
        GC.SuppressFinalize(this);
    }

    ~Packed12Store() => Free();

    private void Free()
    {
        if (_p == null) return;
        NativeMemory.Free(_p);
        _p = null;
        GC.RemoveMemoryPressure(Bytes);
    }
}

/// <summary>
/// 12-bit packed counts mod m (m == 0 means mod 4096), 1.5 bytes per counter —
/// the narrowest storage with enough pairwise-coprime moduli (odd values near
/// 4096) to cover 100+ digit answers. Stored in one flat native block (see
/// <see cref="Packed12Store"/>), so the counter count may exceed .NET's
/// single-array limit (required for n >= 24). Thread safety relies on the
/// codecs' even-aligned block bases: counters that share a byte are always in
/// the same block, and one block is only ever touched by one worker in a
/// vertex update.
/// </summary>
internal readonly unsafe struct Mod12Arith(uint modulus) : IArith<Packed12Store>
{
    private readonly uint _m = modulus == 0 ? 4096u : modulus;
    public uint M => _m;
    public int TmpLen => 1;

    public Packed12Store Allocate(long counters) => new(counters);

    // Each access is ONE unaligned little-endian u16 load/store (x64) at the
    // counter's byte offset; the two bytes touched are exactly the two the
    // counter spans, so the even-aligned-block race argument is unchanged.
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static byte* Slot(Packed12Store a, long i, out int sh)
    {
        if (BoundsChecks && (ulong)i >= (ulong)a.Counters) ThrowIndex();
        sh = ((int)i & 1) << 2;
        return a.Ptr + ((i * 3) >> 1);
    }

    private static void ThrowIndex() => throw new IndexOutOfRangeException("12-bit counter index out of range");

    // Off by default: the checks cost instructions on every packed access, and
    // the sweep is instruction-bound. Indices come from the codecs' perfect
    // hash, which the selftests cover; SAP_BOUNDS=1 turns the checks back on
    // (a static readonly bool is a JIT-time constant, so off means no code).
    private static readonly bool BoundsChecks = Environment.GetEnvironmentVariable("SAP_BOUNDS") == "1";

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static uint Get(Packed12Store a, long i)
    {
        byte* r = Slot(a, i, out int sh);
        return ((uint)Unsafe.ReadUnaligned<ushort>(r) >> sh) & 0xFFF;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static void Set(Packed12Store a, long i, uint v)
    {
        byte* r = Slot(a, i, out int sh);
        uint cur = Unsafe.ReadUnaligned<ushort>(r);
        Unsafe.WriteUnaligned(r, (ushort)((cur & ~(0xFFFu << sh)) | (v << sh)));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Add(Packed12Store dst, long di, Packed12Store src, long si)
    {
        uint b = Get(src, si);
        byte* r = Slot(dst, di, out int sh);            // destination addressed once for read + write
        uint cur = Unsafe.ReadUnaligned<ushort>(r);
        // both < m <= 4096; branch-free reduction (see Mod32Arith.Add)
        int t = (int)(((cur >> sh) & 0xFFF) + b) - (int)_m;
        uint sum = (uint)(t + ((int)_m & (t >> 31)));
        Unsafe.WriteUnaligned(r, (ushort)((cur & ~(0xFFFu << sh)) | (sum << sh)));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsZero(Packed12Store a, long i) => Get(a, i) == 0;
    public void Save(Packed12Store a, long i, ulong[] tmp) => tmp[0] = Get(a, i);
    public void Restore(ulong[] tmp, Packed12Store a, long i) => Set(a, i, (uint)tmp[0]);
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void SetZero(Packed12Store a, long i) => Set(a, i, 0);
    public void SetOne(Packed12Store a, long i) => Set(a, i, 1);
    public bool Scalar => true;
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ulong Load(Packed12Store a, long i) => Get(a, i);
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Store(Packed12Store a, long i, ulong v) => Set(a, i, (uint)v);
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ulong Sum(ulong x, ulong y)
    {
        int t = (int)x + (int)y - (int)_m;
        return (uint)(t + ((int)_m & (t >> 31)));
    }

    private const int IoBlock = 1 << 26;

    public void Serialize(Packed12Store a, Stream s)
    {
        for (long k = 0; k < a.Bytes; k += IoBlock)
            s.Write(new ReadOnlySpan<byte>(a.Ptr + k, (int)Math.Min(IoBlock, a.Bytes - k)));
    }

    public void Deserialize(Packed12Store a, Stream s)
    {
        for (long k = 0; k < a.Bytes; k += IoBlock)
            s.ReadExactly(new Span<byte>(a.Ptr + k, (int)Math.Min(IoBlock, a.Bytes - k)));
    }
}

/// <summary>
/// AVX2 bulk conversion between packed 12-bit counters and plain 16-bit
/// values, for contiguous counter ranges that start at an EVEN counter index
/// (all block bases are even), so 16-counter chunks are 24-byte aligned runs.
/// Unpack reads up to 4 bytes past a chunk (the store keeps 32 bytes of
/// slack); Pack writes exactly the range's bytes (8+4-byte stores, scalar
/// tail), never a neighbour's.
/// </summary>
internal static unsafe class Packed12Simd
{
    public static readonly bool Supported = Avx2.IsSupported;

    private static readonly Vector256<byte> UnpackShuffle =
        Vector256.Create((byte)0, 1, 1, 2, 3, 4, 4, 5, 6, 7, 7, 8, 9, 10, 10, 11,
                                                   0, 1, 1, 2, 3, 4, 4, 5, 6, 7, 7, 8, 9, 10, 10, 11);
    private static readonly Vector256<byte> PackShuffle =
        Vector256.Create((byte)0, 1, 2, 4, 5, 6, 8, 9, 10, 12, 13, 14, 0x80, 0x80, 0x80, 0x80,
                                                   0, 1, 2, 4, 5, 6, 8, 9, 10, 12, 13, 14, 0x80, 0x80, 0x80, 0x80);

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static uint Get(byte* b, long i) => ((uint)Unsafe.ReadUnaligned<ushort>(b + ((i * 3) >> 1)) >> (((int)i & 1) << 2)) & 0xFFF;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static void Set(byte* b, long i, uint v)
    {
        byte* r = b + ((i * 3) >> 1);
        int sh = ((int)i & 1) << 2;
        uint cur = Unsafe.ReadUnaligned<ushort>(r);
        Unsafe.WriteUnaligned(r, (ushort)((cur & ~(0xFFFu << sh)) | (v << sh)));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static Vector256<ushort> Load16(byte* p)
    {
        var v = Vector256.Create(
            Vector128.Load(p), Vector128.Load(p + 12));
        var x = Avx2.Shuffle(v, UnpackShuffle).AsUInt16();
        return Avx2.Blend(x & Vector256.Create((ushort)0x0FFF),
            Avx2.ShiftRightLogical(x, 4), 0b10101010);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static void Store16(byte* p, Vector256<ushort> v)
    {
        var x = v.AsUInt32();
        var t = (x & Vector256.Create(0xFFFFu))
              | (Avx2.ShiftRightLogical(x, 4) & Vector256.Create(0xFFF000u));
        var b = Avx2.Shuffle(t.AsByte(), PackShuffle);
        var lo = b.GetLower().AsUInt64();
        var hi = b.GetUpper().AsUInt64();
        Unsafe.WriteUnaligned(p, lo.ToScalar());
        Unsafe.WriteUnaligned(p + 8, lo.AsUInt32().GetElement(2));
        Unsafe.WriteUnaligned(p + 12, hi.ToScalar());
        Unsafe.WriteUnaligned(p + 20, hi.AsUInt32().GetElement(2));
    }

    /// <summary>dst[k] = counter (start + k), k in [0, count).</summary>
    public static void Unpack(byte* b, long start, int count, ushort* dst)
    {
        byte* p = b + ((start * 3) >> 1);
        int k = 0;
        for (; k + 16 <= count; k += 16, p += 24) Load16(p).Store(dst + k);
        for (; k < count; k++) dst[k] = (ushort)Get(b, start + k);
    }

    /// <summary>counter (start + k) = src[k], k in [0, count).</summary>
    public static void Pack(ushort* src, byte* b, long start, int count)
    {
        byte* p = b + ((start * 3) >> 1);
        int k = 0;
        for (; k + 16 <= count; k += 16, p += 24)
            Store16(p, Vector256.Load(src + k));
        for (; k < count; k++) Set(b, start + k, src[k]);
    }

    /// <summary>
    /// Like <see cref="Pack"/>, but first reduces each value mod m. Values may be
    /// any lazily accumulated sum below 16m (m &lt;= 4096, so 16m &lt;= 65536): a
    /// conditional-subtract ladder 8m, 4m, 2m, m, each step min(x, x - km), where
    /// x - km wraps above x exactly when x &lt; km (km &lt;= 32768).
    /// </summary>
    public static void PackReduce(ushort* src, byte* b, long start, int count, uint m)
    {
        byte* p = b + ((start * 3) >> 1);
        var m1 = Vector256.Create((ushort)m);
        var m2 = Vector256.Create((ushort)(2 * m));
        var m4 = Vector256.Create((ushort)(4 * m));
        var m8 = Vector256.Create((ushort)(8 * m));
        int k = 0;
        for (; k + 16 <= count; k += 16, p += 24)
        {
            var x = Vector256.Load(src + k);
            x = Vector256.Min(x, x - m8);
            x = Vector256.Min(x, x - m4);
            x = Vector256.Min(x, x - m2);
            x = Vector256.Min(x, x - m1);
            Store16(p, x);
        }
        for (; k < count; k++) Set(b, start + k, src[k] % m);
    }

    /// <summary>counter (dst + k) += counter (src + k) mod m, k in [0, count); ranges disjoint.</summary>
    public static void AddRange(byte* b, long dst, long src, int count, uint m)
    {
        byte* pd = b + ((dst * 3) >> 1), ps = b + ((src * 3) >> 1);
        var vm = Vector256.Create((ushort)m);
        int k = 0;
        for (; k + 16 <= count; k += 16, pd += 24, ps += 24)
        {
            var s = Load16(pd) + Load16(ps);                                      // < 2m <= 8192: no overflow
            Store16(pd, Vector256.Min(s, s - vm));     // s - m wraps high when s < m
        }
        for (; k < count; k++)
        {
            uint s = Get(b, dst + k) + Get(b, src + k);
            Set(b, dst + k, s >= m ? s - m : s);
        }
    }
}

/// <summary>One flat native allocation of 16-bit counters (native: n=24 exceeds .NET's single-array limit). Zero-initialized.</summary>
internal sealed unsafe class Native16Store : IDisposable
{
    public readonly long Counters;
    public readonly long Bytes;
    private ushort* _p;

    public Native16Store(long counters)
    {
        Counters = counters;
        Bytes = counters * 2;
        _p = (ushort*)NativeMemory.AllocZeroed((nuint)Bytes);
        GC.AddMemoryPressure(Bytes);
    }

    public ushort* Ptr => _p;

    public void Dispose()
    {
        Free();
        GC.SuppressFinalize(this);
    }

    ~Native16Store() => Free();

    private void Free()
    {
        if (_p == null) return;
        NativeMemory.Free(_p);
        _p = null;
        GC.RemoveMemoryPressure(Bytes);
    }
}

/// <summary>
/// 16-bit counts mod m (m == 0 means mod 65536), 2 bytes per counter. Every
/// counter owns whole bytes, so (unlike 12-bit) no block-alignment argument is
/// needed for lock-freedom.
/// </summary>
internal readonly unsafe struct Mod16Arith(uint modulus) : IArith<Native16Store>
{
    private readonly int _m = modulus == 0 ? 65536 : (int)modulus;
    public int TmpLen => 1;

    public Native16Store Allocate(long counters) => new(counters);

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static ushort* Slot(Native16Store a, long i)
    {
        if ((ulong)i >= (ulong)a.Counters) ThrowIndex();
        return a.Ptr + i;
    }

    private static void ThrowIndex() => throw new IndexOutOfRangeException("16-bit counter index out of range");

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Add(Native16Store dst, long di, Native16Store src, long si)
    {
        int b = *Slot(src, si);
        ushort* r = Slot(dst, di);
        // both < m <= 65536; branch-free reduction (see Mod32Arith.Add)
        int t = *r + b - _m;
        *r = (ushort)(t + (_m & (t >> 31)));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsZero(Native16Store a, long i) => *Slot(a, i) == 0;
    public void Save(Native16Store a, long i, ulong[] tmp) => tmp[0] = *Slot(a, i);
    public void Restore(ulong[] tmp, Native16Store a, long i) => *Slot(a, i) = (ushort)tmp[0];
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void SetZero(Native16Store a, long i) => *Slot(a, i) = 0;
    public void SetOne(Native16Store a, long i) => *Slot(a, i) = 1;
    public bool Scalar => true;
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ulong Load(Native16Store a, long i) => *Slot(a, i);
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Store(Native16Store a, long i, ulong v) => *Slot(a, i) = (ushort)v;
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ulong Sum(ulong x, ulong y)
    {
        int t = (int)x + (int)y - _m;
        return (uint)(t + (_m & (t >> 31)));
    }

    private const int IoBlock = 1 << 26;

    public void Serialize(Native16Store a, Stream s)
    {
        byte* p = (byte*)a.Ptr;
        for (long k = 0; k < a.Bytes; k += IoBlock)
            s.Write(new ReadOnlySpan<byte>(p + k, (int)Math.Min(IoBlock, a.Bytes - k)));
    }

    public void Deserialize(Native16Store a, Stream s)
    {
        byte* p = (byte*)a.Ptr;
        for (long k = 0; k < a.Bytes; k += IoBlock)
            s.ReadExactly(new Span<byte>(p + k, (int)Math.Min(IoBlock, a.Bytes - k)));
    }
}

/// <summary>Fixed-width little-endian limb counts (exact); throws on overflow.</summary>
internal readonly struct LimbArith(int width) : IArith<ulong[]>
{
    private readonly int _w = width;
    public int TmpLen => _w;
    public ulong[] Allocate(long counters) => new ulong[checked(counters * _w)];

    public void Add(ulong[] dst, long di, ulong[] src, long si)
    {
        long d = di * _w, s = si * _w;
        ulong carry = 0;
        for (int k = 0; k < _w; k++)
        {
            UInt128 x = (UInt128)dst[d + k] + src[s + k] + carry;
            dst[d + k] = (ulong)x;
            carry = (ulong)(x >> 64);
        }
        if (carry != 0)
            throw new OverflowException("Count exceeded the limb width; increase the value-width margin.");
    }

    public bool IsZero(ulong[] a, long i)
    {
        long b = i * _w;
        for (int k = 0; k < _w; k++) if (a[b + k] != 0) return false;
        return true;
    }

    public void Save(ulong[] a, long i, ulong[] tmp) => Array.Copy(a, i * _w, tmp, 0, _w);
    public void Restore(ulong[] tmp, ulong[] a, long i) => Array.Copy(tmp, 0, a, i * _w, _w);

    public void SetZero(ulong[] a, long i)
    {
        long b = i * _w;
        for (int k = 0; k < _w; k++) a[b + k] = 0;  // no Array.Clear: index may exceed int
    }

    public void SetOne(ulong[] a, long i)
    {
        long b = i * _w;
        a[b] = 1;
        for (int k = 1; k < _w; k++) a[b + k] = 0;
    }

    public bool Scalar => false;
    public ulong Load(ulong[] a, long i) => throw new NotSupportedException();
    public void Store(ulong[] a, long i, ulong v) => throw new NotSupportedException();
    public ulong Sum(ulong x, ulong y) => throw new NotSupportedException();

    public void Serialize(ulong[] a, Stream s) => ArrayIO.Write(a, s);
    public void Deserialize(ulong[] a, Stream s) => ArrayIO.Read(a, s);
}
