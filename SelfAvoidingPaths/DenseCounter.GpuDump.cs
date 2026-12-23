using System.Diagnostics;

namespace SelfAvoidingPaths;

// Research hook for the GPU probe (research/gpu_probe): SAP_GPU_DUMP=<dir> with SAP_GPU_DUMP_ROW=<r> and
// SAP_GPU_DUMP_P=<p> (1 < p < RightWidth) writes the right-update tables, the block list, the state
// before and after Update(p) on row r, and the CPU time of that update, then exits. 12-bit store only.
// No effect when unset.

public sealed partial class DenseCounter
{
    private sealed partial class Engine<TArith, TStore>
    {
        private static readonly string? GpuDumpDir = Environment.GetEnvironmentVariable("SAP_GPU_DUMP");
        private static readonly int GpuDumpRow = int.TryParse(Environment.GetEnvironmentVariable("SAP_GPU_DUMP_ROW"), out int r) ? r : -1;
        private static readonly int GpuDumpP = int.TryParse(Environment.GetEnvironmentVariable("SAP_GPU_DUMP_P"), out int q) ? q : -1;

        private void GpuDump(int p)
        {
            var mc = _o._mc;
            int wR = mc.RightWidth;
            if (p <= 1 || p >= wR) throw new InvalidOperationException("SAP_GPU_DUMP_P must be in 2..RightWidth-1");
            Directory.CreateDirectory(GpuDumpDir!);
            using (var w = new BinaryWriter(File.Create(Path.Combine(GpuDumpDir!, "tables.bin"))))
            {
                int numH = mc.MaxSplitHeight + 1;
                w.Write(numH);
                var maxEsc = new int[numH];
                for (int h = 0; h < numH; h++)
                {
                    ulong[] t = _rt[p][h];
                    RtKinds rk = _rk[p][h];
                    w.Write(rk.NnEnd); w.Write(rk.SwapEnd); w.Write(rk.EmitEnd); w.Write(rk.Idx.Length);
                    foreach (int i in rk.Idx)
                    {
                        ulong e = t[i];
                        int esc = (int)(e >> 3) & 31;
                        maxEsc[h] = Math.Max(maxEsc[h], esc);
                        w.Write(i); w.Write((int)((e >> 8) & RtMask28)); w.Write((int)(e >> 36)); w.Write(esc);
                    }
                }
                w.Write(mc.CodeSizeL);
                for (long i = 0; i < mc.CodeSizeL; i++)
                {
                    ref readonly var b = ref mc.Table(i);
                    ulong leftRaw = b.MateL.Id >> (2 * wR);
                    w.Write(b.Base); w.Write(_o._wc.CodeLRAt(leftRaw)); w.Write(b.Height); w.Write((int)b.Size);
                    for (int s = 0; s < 16; s++)
                        w.Write(s >= 1 && s <= maxEsc[b.Height] ? EscapeBase(leftRaw, s, false) : -1L);
                }
            }
            DumpState(Path.Combine(GpuDumpDir!, "before.bin"));
            long t0 = Stopwatch.GetTimestamp();
            Update(p);
            double sec = Stopwatch.GetElapsedTime(t0).TotalSeconds;
            DumpState(Path.Combine(GpuDumpDir!, "after.bin"));
            File.WriteAllText(Path.Combine(GpuDumpDir!, "info.txt"),
                $"p={p} row={GpuDumpRow} wR={wR} cpu_update_s={sec:F4} cores={_opts.MaxDegreeOfParallelism}\n");
            Console.Error.WriteLine($"gpu dump p={p}: cpu update {sec:F4}s");
            Environment.Exit(0);
        }

        // Flatten the right-half transition tables for GpuSweep.SetRightTables.
        private void GpuRightTables(GpuSweep gpu)
        {
            var mc = _o._mc;
            int wR = mc.RightWidth, numH = mc.MaxSplitHeight + 1;
            var ent = new int[wR][][]; var bounds = new int[wR][][];
            for (int p = 1; p < wR; p++)
            {
                ent[p] = new int[numH][]; bounds[p] = new int[numH][];
                for (int h = 0; h < numH; h++)
                {
                    ulong[] t = _rt[p][h];
                    RtKinds rk = _rk[p][h];
                    var e = ent[p][h] = new int[4 * rk.Idx.Length];
                    for (int k = 0; k < rk.Idx.Length; k++)
                    {
                        int i = rk.Idx[k];
                        ulong x = t[i];
                        e[4 * k] = i; e[4 * k + 1] = (int)((x >> 8) & RtMask28); e[4 * k + 2] = (int)(x >> 36); e[4 * k + 3] = (int)(x >> 3) & 31;
                    }
                    bounds[p][h] = [rk.NnEnd, rk.SwapEnd, rk.EmitEnd, rk.Idx.Length];
                }
            }
            gpu.SetRightTables(ent, bounds, EscapeBase, l => _o._wc.CodeLRAt(l));
        }

        private void DumpState(string path)
        {
            using var w = new BinaryWriter(new BufferedStream(File.Create(path), 1 << 20));
            foreach (var (arr, len) in new[] { (_value, _o._mc.CodeSize), (_deferred, _o._wc.CodeSize) })
            {
                w.Write(len);
                for (long i = 0; i < len; i++) w.Write((ushort)_a.Load(arr, i));
            }
        }
    }
}
