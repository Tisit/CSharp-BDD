using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using System.Runtime.Intrinsics;
using System.Runtime.Intrinsics.X86;

namespace SelfAvoidingPaths;

// CRT campaigns: single-machine (CountWithCrt) and split over several machines (RunCrtPart / MergeCrtParts).

public sealed partial class DenseCounter
{
    /// <summary>
    /// Exact count via independent modular runs over pairwise-coprime moduli
    /// (2^storeBits plus smaller coprime values), combined with the CRT. RAM per
    /// run is storeBits/8 bytes/state — the lowest-memory exact mode (storeBits
    /// 12 = 1.5 bytes/state, chunked; the only width that fits n=24 in 16 GB).
    ///
    /// Robustness: each completed run's (modulus, residue) is appended to
    /// <paramref name="stateFile"/> (if given), and an existing matching file is
    /// resumed — a crash never loses completed runs. Correctness: the target bit
    /// count is only a starting estimate; after combining, EXTRA verification
    /// runs must reproduce the reconstructed value mod fresh moduli (at least
    /// ~24 bits' worth). A failed check folds that run into the CRT set and
    /// verification restarts — so an undershot estimate self-heals instead of
    /// silently returning a wrong value.
    /// </summary>
    /// <para><paramref name="known"/> (--crt-known, for re-deriving a published term):
    /// every residue is checked against the known value as soon as it is computed
    /// (a mismatch is re-run once: a non-reproducible one was a transient glitch, a
    /// reproducible one is an engine error and throws), the campaign stops as soon
    /// as the moduli's product exceeds the known value, and no held-out verification
    /// runs are needed. Not an independent computation of a(n).</para>
    public static BigInteger CountWithCrt(int n, int? maxDegreeOfParallelism = null,
        Action<string>? log = null, Action<int, int>? progress = null, int storeBits = 64,
        string? stateFile = null, BigInteger? known = null, LadderOptions? ladder = null,
        DenseCounter? counter = null, bool mitm = false)
    {
        if (n == 1) return BigInteger.One;
        if (storeBits is not (12 or 16 or 32 or 64)) throw new ArgumentOutOfRangeException(nameof(storeBits));
        if (counter is not null && counter._n != n) throw new ArgumentException("counter is for a different n", nameof(counter));
        // Reuse the caller's counter: its codecs (~0.5 GiB committed at n=24) would
        // otherwise stay alive next to a second copy for the whole campaign.
        var dc = counter ?? new DenseCounter(n);
        dc.Mitm |= mitm;
        if (dc.MitmOdd && ladder is not null) dc.Mitm = false;   // rungs + odd-n mitm: not built; plain laddered sweep
        if (dc.Adjacent && !dc.MitmActive) throw new NotSupportedException("--adjacent needs --mitm");
        BigInteger baseMod = BigInteger.One << storeBits;   // the free-wraparound modulus

        // Starting estimate of the answer size. 0.223 digits/vertex covers every
        // known term (empirical slope ~0.217 at n=23) with a slim margin; the
        // verification loop below makes an undershoot harmless, so this can be
        // much tighter than the limb engine's 0.25 bound (fewer runs).
        double estBits = 0.223 * n * n * 3.3219;
        BigInteger need = BigInteger.One << (int)Math.Ceiling(estBits);

        var moduli = new List<ulong>();     // 0 stands for 2^storeBits
        var residues = new List<ulong>();
        BigInteger product = BigInteger.One;
        ulong maxOdd = storeBits == 12 ? 4095UL : storeBits == 16 ? 65535UL : storeBits == 32 ? uint.MaxValue : ulong.MaxValue;
        ulong candidate = maxOdd | 1UL;     // descend over odd values below 2^storeBits

        string id = $"n={n} bits={storeBits}", header = $"sapcrt v2 {id}";
        void Record(ulong m, ulong r)
        {
            moduli.Add(m);
            residues.Add(r);
            product *= m == 0 ? baseMod : m;
            if (stateFile is not null)
            {
                if (File.Exists(stateFile)) CrtStateFile.Append(stateFile, id, m, r);
                else RewriteState();
            }
        }

        // Resume any completed runs from a previous interrupted campaign.
        if (stateFile is not null && File.Exists(stateFile))
        {
            string text = File.ReadAllText(stateFile);
            string first = text.Split('\n')[0].TrimEnd('\r');
            bool v1 = first == $"sapcrt v1 {id}";
            if (first == header || v1)
            {
                var pairs = CrtStateFile.Parse(text, id, storeBits, checksums: !v1, out int dropped);
                foreach (var (m, r) in pairs)
                {
                    moduli.Add(m);
                    residues.Add(r);
                    product *= m == 0 ? baseMod : m;
                    if (m != 0 && m <= candidate) candidate = m - 2;
                }
                if (moduli.Count > 0) log?.Invoke($"resumed {moduli.Count} completed run(s) from {Path.GetFileName(stateFile)}");
                if (dropped > 0) log?.Invoke($"ignored {dropped} damaged line(s) in {Path.GetFileName(stateFile)}; those runs will be repeated");
                if (dropped > 0 || v1) RewriteState();
            }
            else log?.Invoke($"{Path.GetFileName(stateFile)} is not a state file for {id}; moved to {Path.GetFileName(CrtStateFile.SetAside(stateFile))}");
        }

        // Per-sweep checkpoint path (only when the user opted into persistence via
        // stateFile). Each modulus gets its own file so an interrupted sweep resumes.
        string ckptDir = stateFile is null ? "." : (Path.GetDirectoryName(Path.GetFullPath(stateFile)) ?? ".");
        string? Ckpt(ulong m) => stateFile is null ? null
            : Path.Combine(ckptDir, $"sapckpt_{n}_b{storeBits}_m{m}.bin");

        // Test hook: SAP_CRT_CORRUPT_CALL flips one bit of the N-th sweep's residue,
        // simulating a single transient bit-flip, to exercise the fault-isolation
        // repair path deterministically. Fires once (a later repair re-run has a
        // higher call index, so it returns the correct value). No effect when unset.
        int corruptCall = int.TryParse(Environment.GetEnvironmentVariable("SAP_CRT_CORRUPT_CALL"), out int cc) ? cc : -1;
        int runCall = 0;

        // Residue ladder (--ladder): runs after the first few start mid-grid from an
        // exact row vector rebuilt from earlier runs' dumps. Held-out verification,
        // isolation and repair runs always sweep from scratch (scratch: true), so the
        // final check stays independent of the ladder files.
        ResidueLadder? lad = null;
        if (ladder is not null)
        {
            int planned;
            if (known is BigInteger kp0) planned = CrtKnownRuns(storeBits, kp0);
            else
            {
                var all = CrtModuli(storeBits, (int)Math.Ceiling(estBits) / (storeBits - 1) + 4);
                BigInteger p0 = BigInteger.One;
                planned = 0;
                while (p0 < need && planned < all.Count) { ulong am = all[planned++]; p0 *= am == 0 ? baseMod : am; }
            }
            lad = new ResidueLadder(n, storeBits, dc.StateCount, ladder, planned, log, dc.MitmActive,
                checkRuns: known is null ? Math.Max(1, (24 + storeBits - 1) / storeBits) : 0);
        }

        // Run one modulus in the chosen storage width; m == 0 -> free wraparound.
        ulong RunMod(ulong m, bool scratch = false)
        {
            LadderRun? lr = scratch ? null : lad?.Prepare(m);
            if (lr is { StartRow: > 0 }) log?.Invoke($"  (ladder: starting at row {lr.StartRow})");
            ulong r;
            bool ok = false;
            try
            {
                r = storeBits switch
                {
                    12 => dc.CountMod12((uint)m, maxDegreeOfParallelism, progress, Ckpt(m), lr),
                    16 => dc.CountMod16((uint)m, maxDegreeOfParallelism, progress, Ckpt(m), lr),
                    32 => dc.CountMod32((uint)m, maxDegreeOfParallelism, progress, Ckpt(m), lr),
                    _ => dc.CountMod(m, maxDegreeOfParallelism, progress, Ckpt(m), lr),
                };
                ok = true;
            }
            finally { lad?.Finish(lr, ok); }
            if (++runCall == corruptCall) { r ^= 1; log?.Invoke($"[test] corrupted residue of sweep {runCall}"); }
            return r;
        }

        // Next unused modulus: 2^storeBits first, then odd values coprime to all kept.
        ulong NextModulus()
        {
            if (moduli.Count == 0) return 0;
            while (true)
            {
                bool ok = candidate >= 3;
                if (!ok) throw new InvalidOperationException("ran out of coprime moduli for this storage width");
                foreach (ulong km in moduli)
                    if (km != 0 && BigInteger.GreatestCommonDivisor(candidate, km) != 1) { ok = false; break; }
                if (ok) { ulong m = candidate; candidate -= 2; return m; }
                candidate -= 2;
            }
        }

        // --exact-join: once the ladder's middle rung is exact, one exact join gives a(n) and
        // ends the campaign (DenseCounter.ExactJoin.cs). Every recorded residue came from a
        // run that joined its own residue vector, so each must equal a(n) mod its modulus.
        BigInteger? TryExactJoin()
        {
            if (lad is not { ExactJoin: true } || !lad.IsReady(lad.MiddleRung)) return null;
            var opts = new ParallelOptions { MaxDegreeOfParallelism = maxDegreeOfParallelism ?? Environment.ProcessorCount };
            var sw = Stopwatch.StartNew();
            BigInteger a;
            // In RAM while the exact vector fits comfortably; otherwise class-ordered group files
            // (SAP_EJ_BUCKETS=1 forces them, SAP_EJ_GROUP_MB sets the group size, default 1024).
            bool buckets = !lad.ExactInRam(lad.ReadyDigits(lad.MiddleRung), out int limbs, out _);
            if (buckets)
            {
                long needDisk = ExactBucketBytes(lad, lad.MiddleRung);
                long free = new DriveInfo(lad.Dir).AvailableFreeSpace;
                if (free < needDisk + (1L << 30))
                {
                    log?.Invoke($"exact join: needs ~{needDisk / 1e9:F1} GB free in {lad.Dir}, only {free / 1e9:F1} GB -> continuing with join-only runs");
                    return null;
                }
                long groupMb = long.TryParse(Environment.GetEnvironmentVariable("SAP_EJ_GROUP_MB"), out long gm) && gm > 0 ? gm : 1024;
                a = dc.ExactJoinBuckets(lad, lad.MiddleRung, Math.Min(groupMb, 8192) << 20, opts, log);
                log?.Invoke($"exact join (on disk, {limbs} limbs/state): {sw.Elapsed.TotalSeconds:F1}s in total");
            }
            else
                using (var f = lad.LoadExact(lad.MiddleRung, opts))
                {
                    double tLoad = sw.Elapsed.TotalSeconds;
                    a = dc.ExactJoin(f, opts, log);
                    log?.Invoke($"exact join: middle rung loaded in {tLoad:F2}s ({f.Limbs} limbs/state), joined in {sw.Elapsed.TotalSeconds - tLoad:F2}s");
                }
            // Test hook: SAP_EJ_CORRUPT=1 falsifies the join's result.
            if (Environment.GetEnvironmentVariable("SAP_EJ_CORRUPT") == "1") a += 2;
            // A disagreement means a corrupt residue or a wrong exact join. A from-scratch rerun
            // decides: the residue is replaced, or the exact join is dropped and the campaign goes on.
            for (int i = 0; i < moduli.Count; i++)
            {
                ulong want = (ulong)(a % (moduli[i] == 0 ? baseMod : moduli[i]));
                if (want == residues[i]) continue;
                log?.Invoke($"exact join disagrees with the residue of run {i + 1} (modulus {moduli[i]}); re-running it from scratch");
                ulong again = RunMod(moduli[i], scratch: true);
                if (again != residues[i])
                {
                    residues[i] = again;
                    RewriteState();
                }
                if (again == want) { log?.Invoke("the recorded residue was corrupt; replaced"); continue; }
                log?.Invoke("the rerun disagrees with the exact join too -> dropping the exact join, continuing with ordinary runs");
                lad.DropExactJoin();
                return null;
            }
            if (n >= 2 && !a.IsEven) throw new InvalidOperationException("sanity check failed: A007764(n) must be even for n >= 2");
            log?.Invoke($"exact join matches all {moduli.Count} recorded residues (~2^{(int)BigInteger.Log2(product)} of checks); no further runs");
            if (stateFile is not null && File.Exists(stateFile)) File.Delete(stateFile);
            lad.Cleanup();
            if (stateFile is not null)
                foreach (string ck in Directory.EnumerateFiles(ckptDir, $"sapckpt_{n}_b{storeBits}_m*.bin"))
                    try { File.Delete(ck); } catch (IOException) { }
            return a;
        }

        if (known is BigInteger kv)
        {
            ulong Expected(ulong m) => (ulong)(kv % (m == 0 ? baseMod : m));
            // Residues resumed from a state file are checked too.
            for (int i = 0; i < moduli.Count; i++)
                if (residues[i] != Expected(moduli[i]))
                {
                    log?.Invoke($"resumed residue for modulus {moduli[i]} disagrees with the known value -> re-running it");
                    residues[i] = CheckedRun(moduli[i]);
                    RewriteState();
                }
            if (TryExactJoin() is BigInteger ej0)   // resumed with the middle rung already built
            {
                if (ej0 != kv) throw new InvalidOperationException("exact join differs from the known value");
                return ej0;
            }
            while (product <= kv)
            {
                ulong m = NextModulus();
                log?.Invoke($"run {moduli.Count + 1}: counting mod {(m == 0 ? $"2^{storeBits}" : m.ToString())} (checked against the known value)");
                Record(m, CheckedRun(m));
                if (TryExactJoin() is BigInteger ej)
                {
                    if (ej != kv) throw new InvalidOperationException("exact join differs from the known value");
                    log?.Invoke("exact join equals the known value");
                    return ej;
                }
            }
            BigInteger kres = Combine();
            if (kres != kv) throw new InvalidOperationException("CRT combination differs from the known value despite per-residue checks");
            log?.Invoke($"combined {moduli.Count} runs with CRT (product ~2^{(int)BigInteger.Log2(product)}), every residue checked against the known value");
            if (stateFile is not null && File.Exists(stateFile)) File.Delete(stateFile);
            lad?.Cleanup();
            return kres;

            ulong CheckedRun(ulong m)
            {
                ulong r = RunMod(m), want = Expected(m);
                if (r == want) return r;
                log?.Invoke($"residue mod {m} = {r}, known value gives {want}; re-running to confirm");
                ulong r2 = RunMod(m, scratch: true);
                if (r2 == want) { log?.Invoke(lad is null ? "first run was a transient glitch; the re-run matches" : "the from-scratch re-run matches (transient glitch or a bad ladder rung)"); return r2; }
                throw new InvalidOperationException(
                    $"residue mod {(m == 0 ? $"2^{storeBits}" : m.ToString())} reproducibly differs from the known value " +
                    $"({r}, {r2} vs {want}): engine error");
            }
        }

        if (TryExactJoin() is BigInteger ejr) return ejr;   // resumed with the middle rung already built
        while (product < need)
        {
            ulong m = NextModulus();
            log?.Invoke($"run {moduli.Count + 1}: counting mod {(m == 0 ? $"2^{storeBits}" : m.ToString())}");
            Record(m, RunMod(m));
            if (TryExactJoin() is BigInteger ej) return ej;
        }

        // CRT over the recorded residues, optionally leaving one out (skip < 0 = none).
        BigInteger Combine(int skip = -1) => CrtCombine(moduli, residues, baseMod, skip);

        // Rewrite the whole state file (used after a repair replaces a residue).
        void RewriteState()
        {
            if (stateFile is not null) CrtStateFile.Write(stateFile, header, id, moduli.Zip(residues));
        }

        // Verification: fresh moduli must reproduce the combined value. One check
        // gives a ~2^-storeBits false-pass chance, so require >= ~24 bits of checks.
        // A failed check within the size-estimate uncertainty just means the answer
        // is bigger than estimated (fold the run in and continue). A failed check
        // *past* that bound means a recorded residue is corrupt (a bit-flip over a
        // multi-day run on non-ECC RAM is a real risk) — isolate and repair the one
        // bad residue rather than throwing away the whole campaign.
        int checksNeeded = Math.Max(1, (24 + storeBits - 1) / storeBits);
        BigInteger healLimit = BigInteger.One << ((int)Math.Ceiling(0.25 * n * n * 3.3219) + 2 * storeBits);
        BigInteger result = Combine();
        var checks = new List<(ulong g, ulong s)>();   // passed samples for the current residue set
        int checksPassed = 0, repairs = 0;
        while (checksPassed < checksNeeded)
        {
            ulong m = NextModulus();
            log?.Invoke($"verify: counting mod {m}");
            ulong r = RunMod(m, scratch: true);
            if (result % m == r)
            {
                checks.Add((m, r));
                checksPassed++;
                continue;
            }

            // Estimate was short: fold this run in and restart verification.
            if (product <= healLimit)
            {
                log?.Invoke("verification mismatch -> answer larger than estimated; adding more runs");
                Record(m, r);
                result = Combine();
                checks.Clear();
                checksPassed = 0;
                continue;
            }

            // Past the heal bound. Rule out a transient bad *check* sweep first by
            // re-running the modulus; a non-reproducible result means this sweep
            // (not a stored residue) glitched — discard and retry.
            log?.Invoke($"verification mismatch past heal bound at mod {m}; re-running to confirm");
            ulong r2 = RunMod(m, scratch: true);
            if (r2 != r)
            {
                log?.Invoke("check sweep was non-reproducible (transient) -> retrying");
                if (result % m == r2) { checks.Add((m, r2)); checksPassed++; }
                continue;
            }

            // Reproducible mismatch -> a stored residue is corrupt. Gather enough
            // independent A-measurements (prior passed checks are valid too, since
            // a passed check equals A mod g) to isolate a single fault.
            var samples = new List<(ulong g, ulong s)>(checks) { (m, r) };
            while (samples.Count < checksNeeded)
            {
                ulong g = NextModulus();
                log?.Invoke($"isolation: sampling mod {g}");
                samples.Add((g, RunMod(g, scratch: true)));
            }
            int bad = -1, candidates = 0;
            for (int k = 0; k < moduli.Count; k++)
            {
                BigInteger xk = Combine(skip: k);
                if (samples.All(t => xk % t.g == t.s)) { bad = k; candidates++; }
            }
            if (candidates != 1 || ++repairs > moduli.Count)
                throw new InvalidOperationException(
                    $"CRT residues inconsistent and not repairable by a single-residue fix ({candidates} candidates). " +
                    (stateFile is null ? "Rerun the computation." : $"Inspect or delete \"{stateFile}\" and rerun."));

            ulong badMod = moduli[bad];
            log?.Invoke($"isolated corrupt residue for modulus {(badMod == 0 ? $"2^{storeBits}" : badMod.ToString())} -> re-running it");
            residues[bad] = RunMod(badMod, scratch: true);
            RewriteState();
            result = Combine();
            checks.Clear();
            checksPassed = 0;
        }

        if (n >= 2 && !result.IsEven && !dc.Adjacent)
            throw new InvalidOperationException("sanity check failed: A007764(n) must be even for n >= 2");

        log?.Invoke($"combined {moduli.Count} runs with CRT (product ~2^{(int)BigInteger.Log2(moduli.Aggregate(BigInteger.One, (a, m) => a * (m == 0 ? baseMod : m)))}), verified with {checksNeeded} extra run(s)");
        if (stateFile is not null && File.Exists(stateFile)) File.Delete(stateFile);
        lad?.Cleanup();
        // Sweep up any per-sweep checkpoints (incl. orphans from moduli dropped by
        // self-heal or repair) now that the campaign has completed.
        if (stateFile is not null)
            foreach (string f in Directory.EnumerateFiles(ckptDir, $"sapckpt_{n}_b{storeBits}_m*.bin"))
                try { File.Delete(f); } catch (IOException) { }
        return result;
    }

    // ------------------------------------------------------------ split CRT campaigns
    //
    // A CRT campaign is a list of independent sweeps, so it can be spread over
    // several machines: every machine derives the SAME modulus list (below),
    // runs every N-th entry (--crt-part K/N) into its own state file, and one
    // machine merges the files (--crt-merge). Unlike CountWithCrt, a split
    // campaign cannot add runs after the fact, so its list is sized up front:
    // enough moduli for the answer-size estimate plus a margin, then a few
    // held-out moduli that the merge uses purely for verification.

    private const int SplitMarginBits = 16;

    /// <summary>Deterministic modulus list shared by all parts: 2^storeBits (as 0), then odd values descending, each coprime to all earlier ones.</summary>
    public static List<ulong> CrtModuli(int storeBits, int count)
    {
        var list = new List<ulong>(count);
        if (count <= 0) return list;
        list.Add(0);
        ulong candidate = storeBits == 12 ? 4095UL : storeBits == 16 ? 65535UL : storeBits == 32 ? uint.MaxValue : ulong.MaxValue;
        while (list.Count < count)
        {
            if (candidate < 3) throw new InvalidOperationException("ran out of coprime moduli for this storage width");
            bool ok = true;
            foreach (ulong km in list)
                if (km != 0 && BigInteger.GreatestCommonDivisor(candidate, km) != 1) { ok = false; break; }
            if (ok) list.Add(candidate);
            candidate -= 2;
        }
        return list;
    }

    /// <summary>Verification moduli held out of the combination (>= ~24 bits of checks).</summary>
    public static int CrtCheckCount(int storeBits) => Math.Max(1, (24 + storeBits - 1) / storeBits);

    /// <summary>Runs for a known-value campaign (--crt-known): the shortest prefix of
    /// the deterministic modulus list whose product exceeds the known value.</summary>
    public static int CrtKnownRuns(int storeBits, BigInteger known)
    {
        BigInteger product = BigInteger.One, baseMod = BigInteger.One << storeBits;
        int bits = (int)BigInteger.Log2(known) + 1;
        List<ulong> all = CrtModuli(storeBits, bits / (storeBits - 1) + 4);
        int k = 0;
        while (product <= known) { ulong m = all[k++]; product *= m == 0 ? baseMod : m; }
        return k;
    }

    /// <summary>Default total list length for a split campaign at n (combine set + held-out checks).</summary>
    public static int CrtSplitRuns(int n, int storeBits)
    {
        int bits = (int)Math.Ceiling(0.223 * n * n * 3.3219) + SplitMarginBits;   // same estimate as CountWithCrt, plus margin
        BigInteger need = BigInteger.One << bits, product = BigInteger.One, baseMod = BigInteger.One << storeBits;
        // every modulus has >= storeBits-1 bits, so this many always suffice
        List<ulong> all = CrtModuli(storeBits, bits / (storeBits - 1) + 4);
        int k = 0;
        while (product < need) { ulong m = all[k++]; product *= m == 0 ? baseMod : m; }
        return k + CrtCheckCount(storeBits);
    }

    // The header pins only (n, bits): the list is deterministic and a part's
    // share (i % parts) does not depend on its length, so a campaign can be
    // extended with a larger --crt-runs and existing files stay valid.
    private static string PartHeader(int n, int storeBits) => $"sapcrt-part v3 n={n} bits={storeBits}";

    /// <summary>
    /// Run this machine's share (list indices i with i % parts == part-1) of a
    /// split campaign, appending "modulus residue" lines to <paramref name="stateFile"/>.
    /// Resumable: moduli already in the file are skipped, and each sweep uses
    /// the usual per-sweep checkpoint next to the state file.
    /// </summary>
    public static void RunCrtPart(int n, int storeBits, int part, int parts, int runs, string stateFile,
        int? maxDegreeOfParallelism = null, Action<string>? log = null, Action<int, int>? progress = null,
        BigInteger? known = null)
    {
        if (parts < 1 || part < 1 || part > parts) throw new ArgumentOutOfRangeException(nameof(part));
        if (storeBits is not (12 or 16 or 32 or 64)) throw new ArgumentOutOfRangeException(nameof(storeBits));
        List<ulong> moduli = CrtModuli(storeBits, runs);
        var mine = Enumerable.Range(0, runs).Where(i => i % parts == part - 1).Select(i => moduli[i]).ToList();
        string id = $"n={n} bits={storeBits}", header = PartHeader(n, storeBits);

        var done = new HashSet<ulong>();
        if (File.Exists(stateFile))
        {
            string text = File.ReadAllText(stateFile), first = text.Split('\n')[0].TrimEnd('\r');
            bool v2 = first == $"sapcrt-part v2 {id}";
            if (first != header && !v2)
                throw new InvalidOperationException($"\"{stateFile}\" belongs to a different split campaign ({(first.Length > 0 ? first : "empty")}); move it away first.");
            var pairs = CrtStateFile.Parse(text, id, storeBits, checksums: !v2, out int dropped);
            foreach (var (m, _) in pairs) done.Add(m);
            if (dropped > 0) log?.Invoke($"ignored {dropped} damaged line(s); those runs will be repeated");
            if (dropped > 0 || v2) CrtStateFile.Write(stateFile, header, id, pairs);
            if (done.Count > 0) log?.Invoke($"resumed: {done.Count} of this part's {mine.Count} run(s) already done");
        }
        else CrtStateFile.Write(stateFile, header, id, []);

        var dc = new DenseCounter(n);
        string dir = Path.GetDirectoryName(Path.GetFullPath(stateFile)) ?? ".";
        int k = 0;
        foreach (ulong m in mine)
        {
            k++;
            if (done.Contains(m)) continue;
            string label = m == 0 ? $"2^{storeBits}" : m.ToString();
            log?.Invoke($"part {part}/{parts}: run {k}/{mine.Count}: counting mod {label}");
            string ckpt = Path.Combine(dir, $"sapckpt_{n}_b{storeBits}_m{m}.bin");
            ulong Sweep() => storeBits switch
            {
                12 => dc.CountMod12((uint)m, maxDegreeOfParallelism, progress, ckpt),
                16 => dc.CountMod16((uint)m, maxDegreeOfParallelism, progress, ckpt),
                32 => dc.CountMod32((uint)m, maxDegreeOfParallelism, progress, ckpt),
                _ => dc.CountMod(m, maxDegreeOfParallelism, progress, ckpt),
            };
            ulong r = Sweep();
            if (known is BigInteger kv)
            {
                // --crt-known: check at once (a re-run separates a transient glitch from an engine error)
                ulong want = (ulong)(kv % (m == 0 ? BigInteger.One << storeBits : m));
                if (r != want)
                {
                    log?.Invoke($"residue mod {label} = {r}, known value gives {want}; re-running to confirm");
                    ulong r2 = Sweep();
                    if (r2 != want)
                        throw new InvalidOperationException($"residue mod {label} reproducibly differs from the known value ({r}, {r2} vs {want}): engine error");
                    r = r2;
                }
            }
            CrtStateFile.Append(stateFile, id, m, r);
        }
        log?.Invoke($"part {part}/{parts} complete: {mine.Count} run(s) in {Path.GetFileName(stateFile)}");
    }

    /// <summary>
    /// Merge the state files of a split campaign: checks they belong together and
    /// cover at least the default-length modulus list (the longest covered prefix
    /// is used, so an extended campaign counts), combines all but the held-out
    /// moduli with the CRT, and verifies the result against the held-out residues.
    /// Throws with a description of what is missing or inconsistent.
    /// </summary>
    /// <para><paramref name="knownOf"/> (--crt-known): the known value of a(n), if any.
    /// Then the shortest modulus prefix whose product exceeds it suffices, every
    /// residue is checked against it, and no held-out moduli are needed.</para>
    public static (BigInteger value, int n) MergeCrtParts(IEnumerable<string> stateFiles, Action<string>? log = null,
        Func<int, BigInteger?>? knownOf = null)
    {
        int? n = null, bits = null;
        var res = new Dictionary<ulong, ulong>();
        foreach (string f in stateFiles)
        {
            string text = File.ReadAllText(f), first = text.Split('\n')[0].TrimEnd('\r');
            var h = System.Text.RegularExpressions.Regex.Match(first, @"^sapcrt-part v([23]) (n=(\d+) bits=(\d+))$");
            if (!h.Success) throw new InvalidOperationException($"\"{f}\" is not a split-campaign state file");
            int fn = int.Parse(h.Groups[3].Value), fb = int.Parse(h.Groups[4].Value);
            if ((n ?? fn) != fn || (bits ?? fb) != fb)
                throw new InvalidOperationException($"\"{f}\" is from a different campaign ({first})");
            (n, bits) = (fn, fb);
            var pairs = CrtStateFile.Parse(text, h.Groups[2].Value, fb, checksums: h.Groups[1].Value == "3", out int dropped);
            if (dropped > 0) log?.Invoke($"{Path.GetFileName(f)}: ignored {dropped} damaged line(s)");
            foreach (var (m, r) in pairs)
            {
                if (res.TryGetValue(m, out ulong prev) && prev != r)
                    throw new InvalidOperationException($"conflicting residues for modulus {m}: {prev} vs {r} — rerun that modulus");
                res[m] = r;
            }
        }
        if (n is null) throw new InvalidOperationException("no state files given");

        BigInteger? known = knownOf?.Invoke(n.Value);
        if (known is BigInteger kv)
        {
            int kRuns = CrtKnownRuns(bits!.Value, kv);
            BigInteger kBase = BigInteger.One << bits.Value;
            List<ulong> km = CrtModuli(bits.Value, kRuns);
            var kMissing = km.Where(m => !res.ContainsKey(m)).ToList();
            if (kMissing.Count > 0)
                throw new InvalidOperationException($"{kMissing.Count} of {kRuns} run(s) missing, e.g. modulus " +
                    string.Join(", ", kMissing.Take(5).Select(m => m == 0 ? $"2^{bits}" : m.ToString())) +
                    " — finish the remaining parts first");
            foreach (ulong m in km)
                if (res[m] != (ulong)(kv % (m == 0 ? kBase : m)))
                    throw new InvalidOperationException($"residue for modulus {(m == 0 ? $"2^{bits}" : m.ToString())} differs from the known value — rerun that modulus");
            BigInteger kx = CrtCombine(km, km.Select(m => res[m]).ToList(), kBase);
            if (kx != kv) throw new InvalidOperationException("CRT combination differs from the known value despite per-residue checks");
            log?.Invoke($"merged {kRuns} runs, every residue checked against the known value");
            return (kx, n.Value);
        }

        int defaultRuns = CrtSplitRuns(n.Value, bits!.Value);
        List<ulong> moduli = CrtModuli(bits.Value, defaultRuns + res.Count);
        var missing = moduli.Take(defaultRuns).Where(m => !res.ContainsKey(m)).ToList();
        if (missing.Count > 0)
            throw new InvalidOperationException($"{missing.Count} of {defaultRuns} run(s) missing, e.g. modulus " +
                string.Join(", ", missing.Take(5).Select(m => m == 0 ? $"2^{bits}" : m.ToString())) +
                " — finish the remaining parts first");

        int runs = defaultRuns;
        while (runs < moduli.Count && res.ContainsKey(moduli[runs])) runs++;   // longest covered prefix
        int checks = CrtCheckCount(bits.Value);
        int combineCount = runs - checks;
        BigInteger baseMod = BigInteger.One << bits.Value;
        var cm = moduli.Take(combineCount).ToList();
        BigInteger x = CrtCombine(cm, cm.Select(m => res[m]).ToList(), baseMod);
        foreach (ulong m in moduli.Take(runs).Skip(combineCount))
            if (x % m != res[m])
                throw new InvalidOperationException(
                    $"verification failed at held-out modulus {m}: the answer is larger than the {combineCount}-run " +
                    "estimate or a residue is corrupt. Rerun the parts with a larger --crt-runs (existing results are reused).");
        if (n >= 2 && !x.IsEven)
            throw new InvalidOperationException("sanity check failed: A007764(n) must be even for n >= 2");
        log?.Invoke($"merged {runs} runs: combined {combineCount} (product ~2^{(int)BigInteger.Log2(cm.Aggregate(BigInteger.One, (a, m) => a * (m == 0 ? baseMod : m)))}), verified with {checks} held out");
        return (x, n.Value);
    }

    /// <summary>CRT over (modulus, residue) pairs; modulus 0 stands for <paramref name="baseMod"/>. Optionally leaves index <paramref name="skip"/> out.</summary>
    private static BigInteger CrtCombine(IList<ulong> moduli, IList<ulong> residues, BigInteger baseMod, int skip = -1)
    {
        BigInteger x = BigInteger.Zero, acc = BigInteger.One;
        bool first = true;
        for (int i = 0; i < moduli.Count; i++)
        {
            if (i == skip) continue;
            BigInteger mi = moduli[i] == 0 ? baseMod : moduli[i];
            if (first) { x = residues[i]; acc = mi; first = false; continue; }
            BigInteger t = ((residues[i] - x) % mi + mi) % mi;
            t = t * ModInverse(acc % mi, mi) % mi;
            x += acc * t;
            acc *= mi;
        }
        return x;
    }

    private static BigInteger ModInverse(BigInteger a, BigInteger m)
    {
        (BigInteger old_r, BigInteger r) = (a % m, m);
        (BigInteger old_s, BigInteger s) = (BigInteger.One, BigInteger.Zero);
        while (r != 0)
        {
            BigInteger q = old_r / r;
            (old_r, r) = (r, old_r - q * r);
            (old_s, s) = (s, old_s - q * s);
        }
        if (old_r != 1) throw new InvalidOperationException("moduli not coprime");
        return ((old_s % m) + m) % m;
    }
}
