using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using System.Runtime.Intrinsics;
using System.Runtime.Intrinsics.X86;

namespace SelfAvoidingPaths;

// The in-place sweep: row loop, checkpoints, ladder I/O, group scheduling and the generic update.
// The specialized updates are in DenseCounter.Engine.Right.cs and DenseCounter.Engine.Left.cs.

public sealed partial class DenseCounter
{
    // ------------------------------------------------------------ the sweep

    /// <summary>Run the full sweep; returns the answer counter (TmpLen ulongs).</summary>
    private ulong[] Run<TArith, TStore>(TArith arith, int? maxDop, Action<int, int>? progress,
        string? checkpointPath = null, ulong modulus = 0, LadderRun? ladder = null)
        where TArith : struct, IArith<TStore> where TStore : class
    {
        var engine = new Engine<TArith, TStore>(this, arith, maxDop, checkpointPath, modulus, ladder);
        try { return engine.Sweep(progress); }
        finally { engine.ReleaseStores(); }
    }

    private sealed partial class Engine<TArith, TStore>
        where TArith : struct, IArith<TStore> where TStore : class
    {
        // "SAC3": v3 = CRC-32C trailer; older checkpoints are rejected and the sweep restarts.
        private const int CkptMagic = 0x53_41_43_33;
        private readonly DenseCounter _o;
        private readonly TArith _a;
        private readonly ParallelOptions _opts;
        private readonly TStore _value;
        private readonly TStore _deferred;
        private TStore? _mid;                // odd-n mitm: the row-m vector kept for the join
        private readonly int[]? _groups;     // '.'-vs-paren patterns of grouped left positions
        private readonly string? _ckpt;      // per-sweep checkpoint path (null = disabled)
        private readonly ulong _modulus;     // stamped into the checkpoint header
        private readonly LadderRun? _ladder; // residue ladder: start row / rung dumps (null = plain sweep)
        private readonly ulong[][][] _rt;    // see BuildRightTransitions
        private readonly RtKinds[][] _rk;    // see RtKinds
        private readonly RtEntry[][][] _re;  // see RtEntry
        private readonly int[][][] _rr;      // see BuildRightRuns
        private readonly int[][] _sr;        // see BuildStraddleRuns
        private readonly uint[][] _lt;       // see BuildLeftTable
        private readonly uint[][][] _llt;    // see BuildLeftLLTable
        private readonly uint[][] _lta;      // see BuildAbsTables
        private readonly bool[] _ltaId;      // _lta[h][i] == i for all i (see IsIdentityLayout)
        private readonly uint[][][] _llta;   // see BuildAbsTables
        private readonly StraddleTable[] _st; // see BuildStraddleTables

        // Checkpoints are written at row boundaries but rate-limited: a full
        // dump is ~10 GB at n >= 23, so writing every row would add ~15-20%
        // sweep time (SATA SSD) and terabytes of wear per CRT campaign. A
        // crash costs at most this interval in recompute. SAP_CKPT_EVERY_SEC
        // overrides; the STOP_AFTER_ROW test hook forces every-row writes so
        // crash/resume tests stay deterministic.
        private readonly Stopwatch _ckptTimer = Stopwatch.StartNew();
        private readonly double _ckptMinSec =
            double.TryParse(Environment.GetEnvironmentVariable("SAP_CKPT_EVERY_SEC"), out double s) ? s
            : Environment.GetEnvironmentVariable("SAP_CKPT_STOP_AFTER_ROW") is not null ? 0
            : 600;

        public Engine(DenseCounter o, TArith a, int? maxDop, string? checkpointPath, ulong modulus, LadderRun? ladder)
        {
            _o = o;
            _a = a;
            _ladder = ladder;
            _opts = new ParallelOptions { MaxDegreeOfParallelism = maxDop ?? Environment.ProcessorCount };
            _ckpt = checkpointPath;
            _modulus = modulus;

            _rt = o._rt ??= BuildRightTransitions(o._mc, o._wc);
            _rk = o._rk ??= BuildRightKinds(_rt);
            _re = o._re ??= BuildRightEntries(_rt, _rk);
            _lt = o._lt ??= BuildLeftTable(o._mc, o._wc);
            _llt = o._llt ??= BuildLeftLLTable(o._mc, o._wc);
            _lta = o._lta ??= BuildAbsTable(o._wc, _lt, 0);
            _llta = o._llta ??= BuildAbsLLTables(o._wc, _llt);
            _ltaId = o._ltaId ??= IsIdentityLayout(o._wc, _lta);
            _st = o._st ??= BuildStraddleTables(o._mc, o._wc);
            _rr = o._rr ??= BuildRightRuns(_re, _rk);
            _sr = o._sr ??= BuildStraddleRuns(_st, _lt);
            _value = a.Allocate(o._mc.CodeSize);
            _deferred = a.Allocate(o._wc.CodeSize);

            if (o._mc.LeftWidth >= 3)
            {
                int groupWidth = o._mc.LeftWidth - 2;
                _groups = new int[1 << groupWidth];
                for (int i = 0; i < _groups.Length; i++) _groups[i] = i;
                // Densest groups first: better load balance under work stealing.
                Array.Sort(_groups, (x, y) => int.PopCount(y) - int.PopCount(x));
            }
        }

        // Free natively allocated counter stores now rather than at finalization
        // (a CRT campaign allocates ~11 GB per run at n=24).
        public void ReleaseStores()
        {
            (_value as IDisposable)?.Dispose();
            (_deferred as IDisposable)?.Dispose();
            (_mid as IDisposable)?.Dispose();
        }

        public ulong[] Sweep(Action<int, int>? progress)
        {
            var mc = _o._mc;
            int cols = _o._cols, rows = _o._rows;

            // Resume from a mid-sweep checkpoint if one matches; else start fresh.
            // At a row boundary the deferred array is fully flushed (the p==1 pass
            // re-absorbs it into _value), so the row index + _value + _deferred is
            // the complete state.
            // The first and last rows are closed-form (E3, research/e3_live_states.py):
            // after row 0 exactly the 2^(n-1) EdgeRowStates are reachable, each
            // with count 1, and before the last row exactly those same states are
            // completable, each in exactly one way. So the sweep starts at row 1
            // from that set and stops before the last row with the sum over it,
            // skipping 2 of n rows. SAP_FULL_SWEEP=1 sweeps all rows (A/B, tests).
            bool full = FullSweep || rows < 2;
            // --mitm: stop at the middle row boundary and join (DenseCounter.Mitm.cs).
            bool mitm = _o.MitmActive;
            bool mitmOdd = _o.MitmOdd;
            int mid = rows / 2;
            int lastRow = mitm ? (mitmOdd ? mid + 1 : mid) : full ? rows : rows - 1;
            ulong[] edgeStates = full ? [] : EdgeRowStates(cols);

            // Odd-n mitm: a checkpoint past row mid would lack the kept copy, so none is used there.
            int startRow = TryLoadCheckpoint(mitmOdd ? mid : lastRow);
            if (startRow == 0 && _ladder is { StartRow: > 0 } lr && !full)
            {
                // Residue ladder: the exact row-boundary vector is already known from
                // earlier runs; load it reduced mod this run's modulus (deferred is empty).
                long t0 = Stopwatch.GetTimestamp();
                LoadRung(lr);
                startRow = lr.StartRow;
                if (LadderTiming) Console.Error.WriteLine($"ladder load row {startRow}: {Stopwatch.GetElapsedTime(t0).TotalSeconds:F2}s");
            }
            else if (startRow == 0)
            {
                if (full) _a.SetOne(_value, mc.Encode(Mate.At(cols - 1, MV.R)));   // root: one open end at the left
                else
                {
                    foreach (ulong id in edgeStates) _a.SetOne(_value, mc.Encode(new Mate(id)));
                    startRow = 1;
                }
            }

            // Test hook: SAP_CKPT_STOP_AFTER_ROW makes a *fresh* sweep abort right
            // after checkpointing the given row, so crash/resume can be tested
            // deterministically. Fires only on a fresh sweep (not a resumed one),
            // so a rerun completes instead of looping. No effect when unset.
            bool fresh = startRow == (full ? 0 : 1) && !_resumed;
            int stopAfter = int.TryParse(Environment.GetEnvironmentVariable("SAP_CKPT_STOP_AFTER_ROW"), out int sr) ? sr : -1;

            // Research hook (E2): SAP_DEFERRED_CENSUS=<csv path> counts live
            // (nonzero) deferred slots after every update. Slow; off when unset.
            string? censusPath = Environment.GetEnvironmentVariable("SAP_DEFERRED_CENSUS");
            var census = censusPath is null ? null : new DeferredCensus(censusPath);

            // Research hook: SAP_PTIME=1 prints wall time per update position p.
            long[]? pTime = Environment.GetEnvironmentVariable("SAP_PTIME") == "1" ? new long[cols] : null;

            // Timing hook: SAP_MITM_JOIN_ONLY=1 skips the sweep and joins the start vector, to time the
            // join at sizes whose sweep is long (the join's cost does not depend on the values; the
            // residue is wrong).
            if (mitm && Environment.GetEnvironmentVariable("SAP_MITM_JOIN_ONLY") == "1") startRow = lastRow;

            int first = full ? 0 : 1;
            int total = (lastRow - first) * (cols - 1), done = (startRow - first) * (cols - 1);

            // Experimental: SAP_GPU=1 runs the updates on an NVIDIA GPU (GpuSweep.cs); the join and the
            // answer stay on the CPU, which gets the arrays back after the sweep.
            GpuSweep? gpu = null;
            if (UseGpu && startRow < lastRow)
            {
                if ((object)_value is not Packed12Store || _a is not Mod12Arith ma)
                    throw new NotSupportedException("SAP_GPU=1 needs --bits 12");
                if (_ladder is not null || RowBits || census is not null || pTime is not null)
                    throw new NotSupportedException("SAP_GPU=1: no ladder or research hooks");
                if (_ckpt is not null) Console.Error.WriteLine("gpu: checkpoints are not written during a GPU sweep");
                long tg = Stopwatch.GetTimestamp();
                bool fresh0 = _o._gpu is null;
                if (fresh0)
                {
                    _o._gpu = new GpuSweep(mc, _o._wc);
                    GpuRightTables(_o._gpu);
                }
                gpu = _o._gpu!;
                gpu.Modulus = ma.M;
                double setup = Stopwatch.GetElapsedTime(tg).TotalSeconds;
                gpu.Upload((Packed12Store)(object)_value, (Packed12Store)(object)_deferred);
                Console.Error.WriteLine($"gpu: {gpu.Name}, {gpu.Layout}, {(fresh0 ? $"setup {setup:F2}s" : "reused")}, upload {Stopwatch.GetElapsedTime(tg).TotalSeconds - setup:F2}s");
            }
            long sweepStart = Stopwatch.GetTimestamp();
            for (int i = startRow; i < lastRow; i++)
            {
                if (mitmOdd && i == mid)
                {
                    gpu?.Download((Packed12Store)(object)_value, (Packed12Store)(object)_deferred);
                    _mid = CloneValue();
                }
                long rowStart = Stopwatch.GetTimestamp();
                for (int j = 0; j < cols - 1; j++)
                {
                    if (GpuDumpDir is not null && i == GpuDumpRow && cols - 1 - j == GpuDumpP) GpuDump(GpuDumpP);
                    long t0 = pTime is null ? 0 : Stopwatch.GetTimestamp();
                    if (gpu is not null) gpu.Update(cols - 1 - j);
                    else Update(cols - 1 - j);
                    if (pTime is not null) pTime[cols - 1 - j] += Stopwatch.GetTimestamp() - t0;
                    census?.Record(this, i, cols - 1 - j);
                    progress?.Invoke(++done, total);
                }
                if (RowBits) ReportRowBits(i + 1);
                // The ladder plans from the first measured row time (and may add dump rows here).
                if (_ladder is not null && !full) _ladder.OnRow?.Invoke(i + 1, Stopwatch.GetElapsedTime(rowStart).TotalSeconds);
                if (_ladder is not null && !full && _ladder.DumpRows.Contains(i + 1))
                {
                    long t0 = Stopwatch.GetTimestamp();
                    DumpRung(_ladder, i + 1);
                    if (LadderTiming) Console.Error.WriteLine($"ladder dump row {i + 1}: {Stopwatch.GetElapsedTime(t0).TotalSeconds:F2}s");
                }
                if (gpu is null && (!mitmOdd || i + 1 <= mid)) SaveCheckpoint(i + 1, lastRow);
                if (fresh && stopAfter == i + 1)
                    throw new OperationCanceledException($"test stop after row {i + 1}");
            }

            if (gpu is not null)
            {
                gpu.Synchronize();
                double sw = Stopwatch.GetElapsedTime(sweepStart).TotalSeconds;
                long tg = Stopwatch.GetTimestamp();
                gpu.Download((Packed12Store)(object)_value, (Packed12Store)(object)_deferred);
                gpu.ReportTimes();
                Console.Error.WriteLine($"gpu: sweep {sw:F2}s, download {Stopwatch.GetElapsedTime(tg).TotalSeconds:F2}s");
            }
            census?.Finish(_o._wc.CodeSize);
            if (pTime is not null)
                for (int q = cols - 1; q >= 1; q--)
                    Console.Error.WriteLine($"ptime p={q} {(q < mc.RightWidth ? "R" : q > mc.RightWidth ? "L" : "G")} {pTime[q] * 1.0 / Stopwatch.Frequency:F3}s");

            var answer = new ulong[_a.TmpLen];
            if (mitm) answer[0] = MitmJoin();
            else if (full) _a.Save(_value, mc.Encode(Mate.At(0, MV.R)), answer);
            else
            {
                TStore acc = _a.Allocate(1);
                foreach (ulong id in edgeStates) _a.Add(acc, 0, _value, mc.Encode(new Mate(id)));
                _a.Save(acc, 0, answer);
                (acc as IDisposable)?.Dispose();
            }
            if (_ckpt is not null && File.Exists(_ckpt)) File.Delete(_ckpt);
            return answer;
        }

        // Residue ladder I/O, in even-aligned chunks (12-bit counters share bytes
        // only within an even/odd pair, so chunks never race).
        // Research hook: SAP_LADDER_TIMING=1 prints the time of each rung load and dump.
        private static readonly bool LadderTiming = Environment.GetEnvironmentVariable("SAP_LADDER_TIMING") == "1";

        private void LoadRung(LadderRun lr)
        {
            long size = _o._mc.CodeSize;
            long chunks = (size + LadderRun.Chunk - 1) / LadderRun.Chunk;
            Parallel.For(0L, chunks, _opts, () => new ulong[LadderRun.Chunk], (c, _, buf) =>
            {
                long start = c * LadderRun.Chunk;
                int len = (int)Math.Min(LadderRun.Chunk, size - start);
                lr.Fill(start, buf.AsSpan(0, len));
                for (int k = 0; k < len; k++) _a.Store(_value, start + k, buf[k]);
                return buf;
            }, _ => { });
        }

        private void DumpRung(LadderRun lr, int boundary)
        {
            long size = _o._mc.CodeSize;
            long chunks = (size + LadderRun.Chunk - 1) / LadderRun.Chunk;
            ulong m = _modulus;
            if (boundary == lr.JoinOrderRow)
            {
                // --exact-join: the middle rung is stored in the order the join reads it.
                var order = _o.MiddleOrder;
                Parallel.For(0L, chunks, _opts, () => (new ulong[LadderRun.Chunk], new long[LadderRun.Chunk]), (c, _, st) =>
                {
                    var (buf, codes) = st;
                    long start = c * LadderRun.Chunk;
                    int len = (int)Math.Min(LadderRun.Chunk, size - start);
                    order.Codes(start, codes.AsSpan(0, len));
                    for (int k = 0; k < len; k++)
                    {
                        ulong v = codes[k] < 0 ? 0 : _a.Load(_value, codes[k]);
                        buf[k] = m == 0 ? v : v % m;
                    }
                    lr.Dump(boundary, start, buf.AsSpan(0, len));
                    return st;
                }, _ => { });
                lr.Dumped.Add(boundary);
                return;
            }
            Parallel.For(0L, chunks, _opts, () => new ulong[LadderRun.Chunk], (c, _, buf) =>
            {
                long start = c * LadderRun.Chunk;
                int len = (int)Math.Min(LadderRun.Chunk, size - start);
                for (int k = 0; k < len; k++)
                {
                    ulong v = _a.Load(_value, start + k);
                    buf[k] = m == 0 ? v : v % m;
                }
                lr.Dump(boundary, start, buf.AsSpan(0, len));
                return buf;
            }, _ => { });
            lr.Dumped.Add(boundary);
        }

        // Research hook: SAP_ROWBITS=1 prints, at every row boundary, the bit length
        // of the largest counter and the nonzero fraction (meaningful in exact mode;
        // sizes the residue-ladder rungs). Slow; off when unset.
        private static readonly bool UseGpu = Environment.GetEnvironmentVariable("SAP_GPU") == "1";
        private static readonly bool RowBits = Environment.GetEnvironmentVariable("SAP_ROWBITS") == "1";

        private void ReportRowBits(int boundary)
        {
            long size = _o._mc.CodeSize;
            int maxBits = 0;
            long nonzero = 0;
            object gate = new();
            Parallel.For(0L, size, _opts, () => (0, 0L, new ulong[_a.TmpLen]), (k, _, acc) =>
            {
                _a.Save(_value, k, acc.Item3);
                int bits = 0;
                for (int w = acc.Item3.Length - 1; w >= 0; w--)
                    if (acc.Item3[w] != 0) { bits = 64 * w + 64 - BitOperations.LeadingZeroCount(acc.Item3[w]); break; }
                return (Math.Max(acc.Item1, bits), acc.Item2 + (bits > 0 ? 1 : 0), acc.Item3);
            }, acc => { lock (gate) { maxBits = Math.Max(maxBits, acc.Item1); nonzero += acc.Item2; } });
            Console.Error.WriteLine($"rowbits boundary={boundary} maxbits={maxBits} nonzero={nonzero * 1.0 / size:F4}");
        }

        // E2 research census: per update, live deferred slots, deferred blocks
        // (left-half code) holding any live slot, and those blocks' total size.
        private sealed class DeferredCensus(string path)
        {
            private readonly StreamWriter _w = new(path) { AutoFlush = false };
            private long _peakLive, _peakBlockSlots;
            private bool _header;

            public void Record(Engine<TArith, TStore> e, int row, int p)
            {
                var wc = e._o._wc;
                long live = 0, liveBlocks = 0, blockSlots = 0;
                object gate = new();
                Parallel.For(0L, wc.CodeSizeL, () => (0L, 0L, 0L), (b, _, acc) =>
                {
                    ref readonly var t = ref wc.Table(b);
                    long nz = 0;
                    for (long k = 0; k < t.Size; k++)
                        if (!e._a.IsZero(e._deferred, t.Base + k)) nz++;
                    return nz == 0 ? acc : (acc.Item1 + nz, acc.Item2 + 1, acc.Item3 + t.Size);
                }, acc => { lock (gate) { live += acc.Item1; liveBlocks += acc.Item2; blockSlots += acc.Item3; } });
                if (!_header) { _w.WriteLine("row,p,live,liveBlocks,liveBlockSlots,deferredSize,blocks"); _header = true; }
                _w.WriteLine($"{row},{p},{live},{liveBlocks},{blockSlots},{wc.CodeSize},{wc.CodeSizeL}");
                _peakLive = Math.Max(_peakLive, live);
                _peakBlockSlots = Math.Max(_peakBlockSlots, blockSlots);
            }

            public void Finish(long size)
            {
                _w.Dispose();
                Console.Error.WriteLine($"deferred census: peak live {_peakLive:N0} / {size:N0} = {100.0 * _peakLive / size:F2}%;"
                    + $" peak live-block slots {_peakBlockSlots:N0} = {100.0 * _peakBlockSlots / size:F2}%");
            }
        }

        // Atomically write value+deferred + the next row to resume at. Written to a
        // temp file then moved into place, so a crash mid-write cannot corrupt a
        // good prior checkpoint.
        private static readonly bool FullSweep = Environment.GetEnvironmentVariable("SAP_FULL_SWEEP") == "1";

        /// <summary>
        /// The 2^(cols-1) row-boundary states reachable after row 0 (each exactly
        /// once) and completable before the last row (each exactly once): reading
        /// from the left, any '.'s, the free end ')', then any sequence of '.' and
        /// '(' '.'* ')' (non-nested arcs with only '.' inside).
        /// </summary>
        internal static ulong[] EdgeRowStates(int cols)
        {
            var list = new List<ulong>(1 << Math.Min(cols - 1, 30));
            void After(int k, ulong id)          // position k is next (descending); free end already placed
            {
                if (k < 0) { list.Add(id); return; }
                After(k - 1, id);                                        // '.'
                for (int close = k - 1; close >= 0; close--)             // '(' at k, ')' at close, '.' between
                    After(close - 1, id | ((ulong)MV.L << (2 * k)) | ((ulong)MV.R << (2 * close)));
            }
            for (int f = cols - 1; f >= 0; f--) After(f - 1, (ulong)MV.R << (2 * f));
            if (list.Count != 1L << (cols - 1)) throw new InvalidOperationException("edge-row state count mismatch");
            return [.. list];
        }

        private void SaveCheckpoint(int nextRow, int lastRow)
        {
            if (_ckpt is null) return;
            if (nextRow >= lastRow) return;    // sweep is done; a final checkpoint would only be deleted
            if (_ckptTimer.Elapsed.TotalSeconds < _ckptMinSec) return;
            string tmp = _ckpt + ".tmp";
            using (var fs = new FileStream(tmp, FileMode.Create, FileAccess.Write, FileShare.None, 1 << 20))
            using (var cs = new CrcStream(fs))
            using (var bw = new BinaryWriter(cs))
            {
                bw.Write(CkptMagic);
                bw.Write(_o.GridId);
                bw.Write(_modulus);
                bw.Write(_o._mc.CodeSize);
                bw.Write(_o._wc.CodeSize);
                bw.Write(nextRow);
                bw.Flush();
                _a.Serialize(_value, cs);
                _a.Serialize(_deferred, cs);
                bw.Write(cs.Crc);
                bw.Flush();
                fs.Flush(flushToDisk: true);
            }
            File.Move(tmp, _ckpt, overwrite: true);
            _ckptTimer.Restart();
        }

        // Load a checkpoint whose header matches this sweep exactly; returns the
        // row to resume at (0 = none/mismatch, i.e. start fresh).
        private bool _resumed;

        private int TryLoadCheckpoint(int lastRow)
        {
            if (_ckpt is null || !File.Exists(_ckpt)) return 0;
            bool touched = false;
            try
            {
                using var fs = new FileStream(_ckpt, FileMode.Open, FileAccess.Read, FileShare.None, 1 << 20);
                using var cs = new CrcStream(fs);
                using var br = new BinaryReader(cs);
                if (br.ReadInt32() != CkptMagic) return 0;
                if (br.ReadInt32() != _o.GridId) return 0;
                if (br.ReadUInt64() != _modulus) return 0;
                if (br.ReadInt64() != _o._mc.CodeSize) return 0;
                if (br.ReadInt64() != _o._wc.CodeSize) return 0;
                int nextRow = br.ReadInt32();
                if (nextRow <= 0 || nextRow > lastRow) return 0;
                touched = true;
                _a.Deserialize(_value, cs);
                _a.Deserialize(_deferred, cs);
                uint crc = cs.Crc;
                if (br.ReadUInt32() != crc) throw new IOException("checksum mismatch");
                _resumed = true;
                return nextRow;
            }
            catch (IOException e)   // covers EndOfStreamException (truncated file)
            {
                Console.Error.WriteLine($"\r  checkpoint {Path.GetFileName(_ckpt)} is damaged ({e.Message}); restarting this sweep");
                if (touched) { ClearStore(_value); ClearStore(_deferred); }   // partly loaded: a fresh sweep needs zeros
                return 0;
            }
        }

        private static unsafe void ClearStore(TStore store)
        {
            switch (store)
            {
                case Packed12Store s: NativeMemory.Clear(s.Ptr, (nuint)s.Bytes); break;
                case Native16Store s: NativeMemory.Clear(s.Ptr, (nuint)s.Bytes); break;
                case Array a: Array.Clear(a); break;
                default: throw new NotSupportedException();
            }
        }

        // One grid-vertex update at pair position (p, p-1), in place.
        private void Update(int p)
        {
            var mc = _o._mc;
            if (_groups is not null)
            {
                int ungroupPos = Math.Max(p - mc.RightWidth, 1);
                // Shared-counter work queue, one group per grab, heaviest first.
                // Parallel.For's default range partitioner hands out growing
                // chunks of consecutive indices, which (with the groups sorted
                // densest-first) lumps several of the heaviest groups onto one
                // worker while the rest idle at the per-update barrier —
                // measured 1.68x slower at n=19 on 6 cores.
                int next = -1;
                Parallel.For(0, _opts.MaxDegreeOfParallelism, _opts, _ =>
                {
                    var tmp = new ulong[_a.TmpLen];
                    int i;
                    while ((i = Interlocked.Increment(ref next)) < _groups.Length)
                        UpdateGroup(p, ungroupPos, _groups[i], default, mc.LeftWidth, mc.LeftHeight, tmp);
                });
            }
            else
            {
                var tmp = new ulong[_a.TmpLen];
                for (long i = 0; i < mc.CodeSizeL; i++)
                    UpdateBlock(p, in mc.Table(i), tmp);
            }
        }

        // Enumerate the left mates belonging to one group. Positions
        // ungroupPos/ungroupPos-1 are free (all of '.', ')', '('); every other
        // left position is fixed by the group bit: 0 -> '.', 1 -> paren.
        private void UpdateGroup(int p, int ungroupPos, int group, Mate mL, int w, int h, ulong[] tmp)
        {
            var mc = _o._mc;
            if (w == 0 && 0 <= h && h <= mc.CenterHeight)
            {
                UpdateBlock(p, in mc.Table(mc.EncodeL(mL)), tmp);
                return;
            }
            if (w <= 0 || h < 0 || w < h - mc.CenterHeight) return;

            w--;
            if (w == ungroupPos || w == ungroupPos - 1)
            {
                mL.Set(w, MV.N); UpdateGroup(p, ungroupPos, group, mL, w, h, tmp);
                mL.Set(w, MV.R); UpdateGroup(p, ungroupPos, group, mL, w, h - 1, tmp);
                mL.Set(w, MV.L); UpdateGroup(p, ungroupPos, group, mL, w, h + 1, tmp);
            }
            else
            {
                int k = (w > ungroupPos) ? w - 2 : w;
                if (((group >> k) & 1) != 0)
                {
                    mL.Set(w, MV.R); UpdateGroup(p, ungroupPos, group, mL, w, h - 1, tmp);
                    mL.Set(w, MV.L); UpdateGroup(p, ungroupPos, group, mL, w, h + 1, tmp);
                }
                else
                {
                    mL.Set(w, MV.N); UpdateGroup(p, ungroupPos, group, mL, w, h, tmp);
                }
            }
        }

        // ---- raw mate-string bit helpers (mirror Mate's ops on bare ulongs) ----
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static int RawGetPair(ulong id, int p) => (int)((id >> (2 * (p - 1))) & 0xF);
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static ulong RawSetPair(ulong id, int p, int w)
            => (id & ~(0xFUL << (2 * (p - 1)))) | ((ulong)w << (2 * (p - 1)));
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static ulong RawSetPos(ulong id, int k, ulong v)
            => (id & ~(3UL << (2 * k))) | (v << (2 * k));
        /// <summary>Remove position k (must hold '.'); identical to Mate.Shrink.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static ulong RawShrink(ulong id, int k)
        {
            ulong m = (1UL << (2 * k)) - 1;
            return ((id & ~m) >> 2) | (id & m);
        }

        // One code block of one grid-cell update. Dispatches to a specialized
        // form depending on where the update pair (p, p-1) falls relative to
        // the codec's left/right split: both specializations hoist the
        // block-invariant half of every Encode out of the per-state loop
        // (the left mate is fixed within a block, and codeR[MateR[i]] == i by
        // construction), turning 2-lookup encodes into <= 1 lookup. The
        // straddling position p == RightWidth keeps the generic form.
        private void UpdateBlock(int p, in MateCodec.CodeTable block, ulong[] tmp)
        {
            int wR = _o._mc.RightWidth;
            if (p < wR) UpdateBlockRight(p, in block, tmp);
            else if (p > wR) UpdateBlockLeft(p, in block, tmp);
            else if (p > 1 && Simd12 && !GenericStraddle) UpdateBlockStraddle12(in block);
            else if (p > 1 && _a.Scalar && !GenericStraddle) UpdateBlockStraddle(in block);
            else UpdateBlockGeneric(p, in block, tmp);
        }

        // The frontier transition table for one grid cell, applied in place to
        // every state of one code block. Faithful port of GGCount updateBlock.
        private void UpdateBlockGeneric(int p, in MateCodec.CodeTable block, ulong[] tmp)
        {
            var mc = _o._mc;
            var wc = _o._wc;

            for (long i = 0; i < block.Size; i++)
            {
                Mate mate = block.MateL | block.MateR[i];
                long c = block.Base + i;

                switch (mate.GetPair(p))
                {
                    case MP.NN: // [..] -> may open a new arc [()]
                    {
                        long d = wc.Encode(mate.Shrink(p));
                        if (!_a.IsZero(_value, c))
                        {
                            Mate m2 = mate;
                            m2.SetPair(p, MP.LR);
                            _a.Add(_value, mc.Encode(m2), _value, c);
                        }
                        _a.Add(_value, c, _deferred, d);
                        _a.SetZero(_deferred, d);
                        break;
                    }
                    case MP.NL: // [.(] <-> [(.]
                    case MP.NR: // [.)] <-> [).]
                    {
                        long d = wc.Encode(mate.Shrink(p));
                        Mate m2 = mate;
                        m2.SetPair(p, mate.GetPair(p) == MP.NL ? MP.LN : MP.RN);
                        long cc = mc.Encode(m2);

                        if (p == 1)
                        {
                            _a.Add(_deferred, d, _value, cc);   // d += cc
                            _a.Add(_value, cc, _value, c);      // cc += c
                            _a.Add(_value, c, _deferred, d);    // c += d
                            _a.SetZero(_deferred, d);
                        }
                        else
                        {
                            _a.Save(_value, c, tmp);            // tmp = c
                            _a.Add(_value, c, _value, cc);      // c += cc
                            _a.Add(_value, c, _deferred, d);    // c += d
                            _a.Restore(tmp, _deferred, d);      // d = tmp
                        }
                        break;
                    }
                    case MP.LL: // [((---)] -> [..---(]
                    {
                        Mate m2 = mate;
                        m2.SetPair(p, MP.NN);
                        int q = p - 1, s = 1;
                        while (s > 0)
                        {
                            q--;
                            MV v = m2.Get(q);
                            if (v == MV.L) s++;
                            else if (v == MV.R) s--;
                        }
                        m2.Set(q, MV.L);
                        Emit(p, in m2, c);
                        break;
                    }
                    case MP.RR: // [(---))] -> [)---..]
                    {
                        Mate m2 = mate;
                        m2.SetPair(p, MP.NN);
                        int q = p, s = 1;
                        while (s > 0)
                        {
                            q++;
                            MV v = m2.Get(q);
                            if (v == MV.L) s--;
                            else if (v == MV.R) s++;
                        }
                        m2.Set(q, MV.R);
                        Emit(p, in m2, c);
                        break;
                    }
                    case MP.RL: // [)(] -> [..]  (join two fragments)
                    {
                        Mate m2 = mate;
                        m2.SetPair(p, MP.NN);
                        Emit(p, in m2, c);
                        break;
                    }
                }
            }
        }
    }
}
