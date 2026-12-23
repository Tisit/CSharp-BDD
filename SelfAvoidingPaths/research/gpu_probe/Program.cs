// GPU probe: replays one real right-update position (dumped by SAP_GPU_DUMP, see DenseCounter.GpuDump.cs)
// on the GPU with ILGPU, checks the result against the CPU's, and times it.
// Usage: gpu_probe <dump dir> [modulus=4093] [reps=5]
using System.Diagnostics;
using System.Runtime.InteropServices;
using ILGPU;
using ILGPU.Runtime;
using ILGPU.Runtime.Cuda;

string dir = args[0];
uint m = args.Length > 1 ? uint.Parse(args[1]) : 4093;
int reps = args.Length > 2 ? int.Parse(args[2]) : 5;

// ---- tables ----
var br = new BinaryReader(File.OpenRead(Path.Combine(dir, "tables.bin")));
int numH = br.ReadInt32();
var hdr = new int[numH][]; var ent = new int[numH][];
for (int h = 0; h < numH; h++)
{
    hdr[h] = [br.ReadInt32(), br.ReadInt32(), br.ReadInt32(), br.ReadInt32()];   // nnEnd, swapEnd, emitEnd, total
    ent[h] = new int[hdr[h][3] * 4];
    for (int k = 0; k < ent[h].Length; k++) ent[h][k] = br.ReadInt32();
}
long nBlocks = br.ReadInt64();
var bl = new List<(long b, long d, long[] esc)>[numH];
for (int h = 0; h < numH; h++) bl[h] = new();
for (long i = 0; i < nBlocks; i++)
{
    long b = br.ReadInt64(), d = br.ReadInt64(); int h = br.ReadInt32(), size = br.ReadInt32();
    var esc = new long[16]; for (int s = 0; s < 16; s++) esc[s] = br.ReadInt64();
    if (size > 0) bl[h].Add((b, d, esc));
}

static (uint[] v, uint[] d) ReadState(string path)
{
    using var r = new BinaryReader(new BufferedStream(File.OpenRead(path), 1 << 22));
    uint[] Arr()
    {
        long n = r.ReadInt64(); var a = new uint[n]; var buf = new byte[1 << 22];
        long i = 0;
        while (i < n)
        {
            int take = (int)Math.Min(buf.Length / 2, n - i);
            r.BaseStream.ReadExactly(buf, 0, take * 2);
            var s = MemoryMarshal.Cast<byte, ushort>(buf.AsSpan(0, take * 2));
            for (int k = 0; k < take; k++) a[i + k] = s[k];
            i += take;
        }
        return a;
    }
    var v = Arr(); var d = Arr(); return (v, d);
}
var (v0, d0) = ReadState(Path.Combine(dir, "before.bin"));
var (v1, d1) = ReadState(Path.Combine(dir, "after.bin"));
long nonzero = v0.LongCount(x => x != 0);
Console.WriteLine($"states {v0.Length:N0} (+{d0.Length:N0} deferred), nonzero {nonzero:N0}, heights {numH}, blocks {nBlocks:N0}");
Console.WriteLine(File.ReadAllText(Path.Combine(dir, "info.txt")).Trim());

// ---- GPU ----
using var ctx = Context.Create(b => b.Cuda().Optimize(OptimizationLevel.O2));
using var acc = ctx.GetCudaDevice(0).CreateAccelerator(ctx);
Console.WriteLine($"GPU: {acc.Name}, {acc.MemorySize / (1 << 20)} MiB");

var k1 = acc.LoadAutoGroupedStreamKernel<Index1D, ArrayView<uint>, ArrayView<uint>, ArrayView<int>, ArrayView<long>, ArrayView<long>, int, int, uint>(Phase1);
var k2 = acc.LoadAutoGroupedStreamKernel<Index1D, ArrayView<uint>, ArrayView<uint>, ArrayView<int>, ArrayView<long>, ArrayView<long>, ArrayView<long>, int, int, int, uint>(Phase2);
var kc = acc.LoadAutoGroupedStreamKernel<Index1D, ArrayView<uint>, ArrayView<uint>>(Copy);

using var gv = acc.Allocate1D<uint>(v0.Length);
using var gd = acc.Allocate1D<uint>(d0.Length);
var gEnt = new MemoryBuffer1D<int, Stride1D.Dense>?[numH];
var gB = new MemoryBuffer1D<long, Stride1D.Dense>?[numH];
var gD = new MemoryBuffer1D<long, Stride1D.Dense>?[numH];
var gE = new MemoryBuffer1D<long, Stride1D.Dense>?[numH];
for (int h = 0; h < numH; h++)
{
    if (bl[h].Count == 0 || hdr[h][3] == 0) continue;
    gEnt[h] = acc.Allocate1D(ent[h]);
    gB[h] = acc.Allocate1D(bl[h].Select(x => x.b).ToArray());
    gD[h] = acc.Allocate1D(bl[h].Select(x => x.d).ToArray());
    gE[h] = acc.Allocate1D(bl[h].SelectMany(x => x.esc).ToArray());
}

double best = double.MaxValue;
for (int rep = 0; rep < reps; rep++)
{
    var tu = Stopwatch.StartNew();
    gv.CopyFromCPU(v0); gd.CopyFromCPU(d0); acc.Synchronize();
    double up = tu.Elapsed.TotalSeconds;
    var t = Stopwatch.StartNew();
    for (int h = 0; h < numH; h++)                               // phase 1 everywhere first (escapes cross blocks)
    {
        if (gEnt[h] is null) continue;
        int se = hdr[h][1]; long threads = (long)se * bl[h].Count;
        if (threads > 0) k1((int)threads, gv.View, gd.View, gEnt[h]!.View, gB[h]!.View, gD[h]!.View, hdr[h][0], se, m);
    }
    for (int h = 0; h < numH; h++)
    {
        if (gEnt[h] is null) continue;
        int n2 = hdr[h][3] - hdr[h][1]; long threads = (long)n2 * bl[h].Count;
        if (threads > 0) k2((int)threads, gv.View, gd.View, gEnt[h]!.View, gB[h]!.View, gD[h]!.View, gE[h]!.View, hdr[h][1], n2, hdr[h][2], m);
    }
    acc.Synchronize();
    double sec = t.Elapsed.TotalSeconds;
    best = Math.Min(best, sec);
    Console.WriteLine($"rep {rep}: upload {up:F3}s, update {sec * 1000:F2} ms");
}

// ---- check ----
var rv = gv.GetAsArray1D(); var rd = gd.GetAsArray1D();
long badV = 0, badD = 0;
for (long i = 0; i < rv.Length; i++) if (rv[i] % m != v1[i]) badV++;
for (long i = 0; i < rd.Length; i++) if (rd[i] % m != d1[i]) badD++;
Console.WriteLine($"check: value mismatches {badV:N0}, deferred mismatches {badD:N0}");

// ---- bandwidth reference ----
using var gc = acc.Allocate1D<uint>(v0.Length);
kc((int)v0.Length, gv.View, gc.View); acc.Synchronize();
var tb = Stopwatch.StartNew();
for (int i = 0; i < 10; i++) kc((int)v0.Length, gv.View, gc.View);
acc.Synchronize();
double bw = 10.0 * 2 * 4 * v0.Length / tb.Elapsed.TotalSeconds / 1e9;
Console.WriteLine($"copy bandwidth {bw:F0} GB/s; best update {best * 1000:F2} ms");

static void Copy(Index1D i, ArrayView<uint> a, ArrayView<uint> b) => b[i] = a[i];

// NN and swap entries (p > 1). Thread = (block, entry), entry fastest so neighbours touch neighbouring states.
static void Phase1(Index1D t, ArrayView<uint> val, ArrayView<uint> def, ArrayView<int> ent,
    ArrayView<long> bBase, ArrayView<long> bD, int nnEnd, int swapEnd, uint m)
{
    int e = t % swapEnd, b = t / swapEnd;
    long cb = bBase[b], db = bD[b];
    long c = cb + ent[4 * e], cc = cb + ent[4 * e + 1], d = db + ent[4 * e + 2];
    uint vc = val[c] % m;
    if (e < nnEnd)
    {
        if (vc != 0) val[cc] = (val[cc] % m + vc) % m;
        uint vd = def[d] % m;
        if (vd != 0) { val[c] = (vc + vd) % m; def[d] = 0; }
    }
    else
    {
        uint vcc = val[cc] % m, vd = def[d] % m;
        if ((vc | vcc | vd) == 0) return;
        val[c] = (vc + vcc + vd) % m;
        def[d] = vc;
    }
}

// Emit and escape entries: atomic adds into deferred slots that phase 1 has already consumed.
static void Phase2(Index1D t, ArrayView<uint> val, ArrayView<uint> def, ArrayView<int> ent,
    ArrayView<long> bBase, ArrayView<long> bD, ArrayView<long> bEsc, int start, int n2, int emitEnd, uint m)
{
    int e = start + t % n2, b = t / n2;
    uint vc = val[bBase[b] + ent[4 * e]] % m;
    if (vc == 0) return;
    long target = e < emitEnd ? bD[b] + ent[4 * e + 2] : bEsc[16 * b + ent[4 * e + 3]] + ent[4 * e + 2];
    Atomic.Add(ref def[target], vc);
}
