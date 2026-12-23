# Research brief: faster exact counts of A007764

Handoff for a fresh research session (written 2026-09-24). Goal, current state,
measured costs, invariants, rejected ideas, open directions.

## Goal

- **Near term:** exact A007764(24) in one overnight run (8-10 h) on the current desktop
  (i5-9600K, 6 cores / 6 threads, 16 GB RAM). Current estimate is about 25 h, so this
  needs about 2.5-3x.
- **Research:** a genuinely better algorithm (fewer states, fewer sweeps or cheaper
  sweeps) that would also push toward n = 25+ on commodity hardware. The known
  record frontier is n = 27 (Iwashita et al.); reference values up to n = 27 are
  in `Program.cs` (`known`), so every n <= 27 auto-verifies.

## Current engine (DenseCounter*.cs, MateCodec.cs, CounterStores.cs)

Line numbers quoted for `DenseCounter.cs` below predate its split into several files (2026-12-21).

A C# port of GGCount (Iwashita, Nakazawa, Kawahara, Uno, Minato, TCS-TR-A-13-64):

- **Frontier states** are noncrossing parenthesis strings (`.`, `(`, `)`) over the
  n positions of the sweep line, one grid vertex updated at a time (row-major,
  n-1 updates per row, n*(n-1) per sweep).
- **Minimal perfect hash** ranks every state into a dense counter array (no hash
  table): state = left half + right half, `code = codeLR[left] + codeR[right]`.
  Blocks = all states sharing a left half, contiguous in the array.
- **In-place update** with a *deferred* array (width n-1) holding values in flight
  between consecutive updates, so no second full array.
- **Modular counting + CRT:** each sweep counts mod m in 12/32/64-bit storage;
  independent sweeps over coprime moduli are combined with the CRT and verified
  with extra moduli (self-healing, single-fault repair). Exact limb mode exists
  but only for small n.
- **Parallelism:** left-half patterns are grouped (group bits fix '.' vs paren),
  groups run on a shared-counter work queue; lock-free by construction.
- **Per-update specializations:** `UpdateBlockRight` (pair in the right half,
  table-driven, per-kind passes), `UpdateBlockLeft` (pair in the left half, case
  is block-invariant, per-height offset tables), `UpdateBlockGeneric` (the one
  straddling position).

## Cost model (measured)

Sweep cost is **instruction-bound** (VTune, n=21 12-bit: Retiring 71 %, Memory
Bound 2.6 %, IPC about 3.1). So:

    campaign time ~ (#CRT runs) x (states x updates x instructions/state-update)
    #CRT runs      ~ answer_bits / counter_bits   (+ 1-2 verification runs)

| n | dense states | deferred | 12-bit RAM | answer size |
|---|---:|---:|---:|---|
| 19 | 32.7 M | 11.7 M | 0.06 GB | |
| 21 | 258 M | 91.7 M | 0.5 GB | 97 digits |
| 23 | 2.06 G | 0.73 G | 3.9 GB | 117 digits |
| 24 | 5.85 G | 2.06 G | 11.1 GB | ~128 digits (~40 runs at 12-bit) |
| 25 | 16.6 G | 5.85 G | ~32 GB | |
| 26 | 47.3 G | 16.6 G | ~90 GB | |

States grow about 2.84x per n. Measured sweeps (2026-09-24, all optimizations):

- n=19 single sweep: 32-bit about 6.6-7.8 s, 12-bit about 9.9 s.
- n=21 single sweep: 32-bit about 69 s (160 s in July).
- CRT n=18 (32-bit, end to end): 18.8 s (53 s this morning).
- n=24 projection: about 40 min per 12-bit sweep x about 40 runs, so about 1 day.

`sapaths --dense-info <n>` gives state counts and RAM; `--crt-plan <n> --bits b`
lists the runs.

## Invariants (break these and results are silently wrong)

1. **NN-before-emitter ordering.** Within one update, an emitted state (LL/RR/RL
   join, `..` at (p,p-1)) targets the same deferred slot the NN state `c == m2`
   consumes (`c += d; d = 0`). The NN consumer must run first. The right-mate
   enumeration order (`.`, `)`, `(` from the top) and UpdateGroup's R-before-L
   order guarantee it; `UpdateBlockRight` runs passes NN, Swap, Emit, Escape.
   Negative test: reversing block order mismatches OEIS from n=8.
2. **Even-aligned block bases** (12-bit): two counters sharing a byte are always in
   the same block, and one block is only touched by one worker.
3. **Deferred codec's right width is one less** than the main codec's, so states
   from different groups hit different deferred blocks (lock-freedom).

## Tried and rejected (with evidence)

- Software prefetch: slower (per-element recompute; memory already saturated).
- SIMD gather/scatter: no contiguous loop to vectorize.
- Zero-block skipping: n=19 is 97 % nonzero after row 5, 99.99 % after row 9;
  row time is flat regardless, so the upper bound is about 11 % (n=19) and about
  8-10 % (n=24), and safe skipping would need per-block deferred tracking.
- Lock/GC/segment-heap tuning (hash engine era): no wall-time effect.
- Remaining micro-options judged small: left/right split retune, large pages
  (12-bit bounds checks: done 2026-09-24, 1.05x).
- (2026-09-24, literature survey: `reports/Faster A007764 exact counting.md`)
  - Compacting the deferred array (E2): it is ~100 % live after every update from row 5
    on (`SAP_DEFERRED_CENSUS`), so 16-bit n=24 (14.74 GiB) cannot fit 16 GB.
  - Planar 12-bit layout (low-byte array + nibble array): ~9 % slower than packed.
    Store forwarding is not the 12-bit cost; instruction count per packed access is.
  - Pruning dead states (E3, `research/e3_live_states.py`): every row-boundary state
    is live except rows 1-4 (unreachable; see zero-block skipping) and the last row.
    The first/last rows became closed form instead (see below).
  - Fused two-vertex passes (E4): a cache-hot right update costs 89-93 % of a cold
    one, so locality is worth <= ~5 % of a sweep, before the escape-ordering cost
    (RR escapes deposit into other blocks' deferred slots between the two updates).
  - Head-row block skipping with per-block deferred tracking (prototyped, reverted):
    a "maybe nonzero" byte per value block and per deferred block, static write sets
    flagged before each block, skip when the whole read set is unflagged; verified
    exact (skip check, OEIS n=4..18). With row 0 already closed form, it skipped only
    ~2 % of slot-updates (n=12-19), and the exact block-level ceiling is ~3.6-3.8 %:
    reachability spreads within a row, and a block turns nonzero with any one state.
    Wall time at n=19 12-bit: 7.10 vs 7.13 s (no gain; zero blocks were already cheap).
  - Meet in the middle: Iwashita dropped it (TR 13-64 s6.2); the join matrix has full
    rank mod every CRT prime and a naive join costs ~10^16 ops at n=24.
    Superseded 2026-10-16: the join is sparse (open meanders, ~5e11 MACs at n=24 after
    the rotation symmetry), see "Meet in the middle" below: 1.80x at n=22.

## Done 2026-09-24 (n=19 12-bit sweep 10.07 -> ~7.1 s, 1.41x; n=24 projection ~17.5-18 h)

- `--bits 16` (native store): 16-bit sweeps at 32-bit speed (0.65x the 12-bit time).
- Scalar Load/Store/Sum path (each counter decoded once per update): 1.11x at 12-bit.
- `UpdateBlockStraddle` for p == RightWidth (was 15-19 % of a sweep): 1.10-1.15x.
- 12-bit bounds checks off by default (`SAP_BOUNDS=1`): 1.05x.
- First and last rows closed form (`EdgeRowStates`, 2^(n-1) states each with
  count / completion 1): skips 2 of n rows, 1.10x at n=19 (`SAP_FULL_SWEEP=1` = old).
- Research hooks: `SAP_PTIME=1` (time per update position), `SAP_DEFERRED_CENSUS=<csv>`.
- 12-bit AVX2 unpack/pack (`Packed12Simd`, d85d71d243): each block's value range and
  its deferred blocks (D(B) for right updates, up to 3 for left and straddle updates)
  are unpacked to plain ushorts, the loops run there, and everything is packed back.
  1.59x over the scalar 12-bit path at n=19 (`SAP_NO_SIMD=1` = old). The 12-bit sweep
  now runs at about 16-bit speed (~4.6-5.0 s at n=19, from 10.07 s this morning).
  Projection for n=24 at 12-bit: ~12 h.
- Lazy modular reduction in the unpacked buffers (7433143715): plain adds, one vector
  reduce per pack (bounds < 5m, limit 16m). 1.21x. n=19 12-bit sweep ~4.5-4.8 s; the n=18
  12-bit CRT campaign takes 30 s (65 s at the start of 2026-09-24). n=24 projects to ~11 h.
- `--crt-known` (35d4e7836b): for n <= 27, every residue is checked against the known a(n);
  the campaign stops once the product exceeds it and needs no held-out runs. n=24 12-bit:
  40 -> 36 runs. Not an independent computation.
- Pre-decoded, pass-ordered right-update entries `RtEntry` (9aeea30d13): 1.10x sweep,
  1.21x on right positions. n=19 12-bit sweep ~4.25 s. Projection for n=24 12-bit
  `--crt-known`: 36 runs x ~16 min = ~9.5 h (normal mode ~10.5 h).
- **Calibrated 2026-10-03:** one real n=24 12-bit sweep (`--mod 4093 --bits 12 24`) took
  671 s (11.2 min), peak 11.34 GB; residue 408 matches OEIS. So n=24 `--crt-known` is
  ~6.7 h (36 runs) and normal `--crt` ~7.1-7.5 h, plus checkpoint writes. Both are
  overnight runs. The machine must be otherwise idle: with SQL Server, VS, Steam etc.
  open the first attempt thrashed the pagefile (working set 0.3 GiB of 11.7).
- VTune v2 (2026-10-04, n=21 12-bit): still instruction-bound (Retiring 71 %, Memory
  Bound 9 %, DRAM 4.9 %), ~17 instructions per state-update (55 in September).
  UpdateBlockRight12 35 %, LeftSwap12 12 %, LeftEmit12 12 %, EscapeAll 10 %, unpack/pack ~15 %.
- Canonical deferred layout + absolute offset tables + branch-free left emits
  (b53ce2babe): left positions 1.11x, sweep 1.06x. Expect n=24 at ~10.5 min/sweep.
- Rejected: escapes into unpacked target blocks (no gain; whole-block unpack/pack costs
  as much as the sparse packed writes it replaces).

## Residue ladder (2026-10-04, `--ladder`, DenseCounter.Ladder.cs)

- Idea: the row-boundary vector at row k has max entries of ~0.77·n·(k−1) bits
  (`SAP_ROWBITS=1`, exact mode: n=12 45/98 bits at mid-grid, n=16 85/181, n=18 110/232),
  so after req(k) runs it is fully determined. Later runs start at row k from that vector
  reduced mod their own modulus. One extra residue checks every state when a rung is built.
  Not meet-in-the-middle: there is no join, and the sweep code is unchanged.
- Model (n=24, 36 runs): 1 rung at row 13 → 0.74× work, ~167 GB disk; within 90 GB the best
  is 1 rung at row 6 → 0.83×, 79 GB. Up to n=23 there's room for 3 rungs (~0.65×).
- Measured n=20 `--crt-known --bits 12`: 222 / 224 s plain vs 178 / 173 s ladder (0.79×).
  Overheads at n=19: rung build ≤ 1 s, load 0.13-0.25 s and dump ~0.09 s per run (sweep 2.4 s).
- Kernel lessons: the first load path was slower than the rows it saved. Two fixes were
  needed: (1) pass-structured AVX2/FMA modular arithmetic in double lanes (state-inner
  loops, no dependent chain per state); (2) unpack the packed chunk in 1024-state
  sub-blocks. The first version expanded 14 × 512 KB double arrays per thread and was
  DRAM-bound.
- Test hooks: `SAP_LADDER_SHORT=<bits>` undersizes rungs (the check must reject them),
  `SAP_LADDER_TIMING=1` prints per-run load and dump times.
- n=22 on D: (SATA 860 EVO, ~0.5 GB/s), rungs 7/12/16: 2,559 s vs ~2,370 s plain (estimated).
  No gain: each load read every digit file (up to 24 GB per run, ~45 s on SATA), plus
  50 dumps (~110 s) and builds (230 s). An I/O-aware model reproduced it (2,505 s).
- Fix (same day): the planner is now a time model fed by the measured row time (2nd row
  of run 1) and the measured disk speeds (512 MB unbuffered test, or `--ladder-disk R,W`).
  It picks no rungs when none pays off. A background thread prepares the next run's start
  vector into one file during the current sweep (prefetched load at n=19: 0.04 s vs
  0.1-0.28 s direct). The plan is persisted (`sapladder_<n>_b<bits>.plan`) for resume.
- n=22 on the test box (N100, 4 cores; NVMe 2.34 R / 1.99 W GB/s), `--crt-known --bits 12`,
  disk-aware plan + prefetch: rungs 4/9/14, predicted 1.66 h vs 2.29 h plain (0.73×).
  Measured 6,361 s = 1.77 h, OEIS match (plain baseline not measured; 0.77× vs the model's
  plain). No prefetch waits.
  - Prefetched loads: 2.5-3.6 s. Direct loads (first run after each new rung): 9.7 / 28 / 44 s,
    about 2× the model.
  - Builds: 23 / 72 / 140 s (model ~10 / 59 / 148 s).
  - Dumps: ~2.8 s each, CPU-bound (model 0.55 s).
  The model is ~7% optimistic on this slow CPU. Recalibrate the direct-load and dump costs
  from these numbers.
- n=23 on the test box (2026-10-04/05), `--crt-known --bits 12 --ladder-gb 120`: rungs 3/8/14,
  predicted 5.73 h vs 7.82 h plain (0.73×). Measured 22,174 s = 6.16 h (+7.5%; 0.79× of the
  modelled plain), OEIS match, all rung checks passed, no prefetch waits, peak RAM 4.6 GB.
  - Builds: 48 / 155 / 447 s (model ~19 / 147 / 487 s).
  - Direct loads: 27 / 63 / 118 s, ~2× the model.
  - Prefetched loads: 10.5-13 s each.
  - Dumps: ~7.5 s each (model 1.5 s), CPU-bound on the N100.
  Both n=22 and n=23 on the box overran by ~7%.
- Recalibrated (2026-10-05) from the per-run timings of both campaigns. The model now
  reproduces n=22 within +0.3% and n=23 within -1.0% (was -6% / -7%).
  - The 2nd row, which the planner times, is ~5% faster than the average row
    (`RowTimeFactor` 1.05).
  - Direct load: 0.15 rows/digit.
  - Prefetched load: a constant 0.28 rows.
  - The prefetch thread slows the concurrent sweep by 0.06 rows/digit (+2% at j=4, +14-17%
    at j=19-20).
  - Dump: 0.18 rows.
  - Build: (0.015 j^2 + 0.22 j) rows.
  - The full-sweep runs at the start of each campaign measure plain cost directly
    (14.28 s/row at n=22, 43.2 s/row at n=23). Against that the ladder achieved 0.74× (n=22)
    and 0.75× (n=23).
- Next: rerun n=22 on C: (NVMe) and on D: with the new planner, plus a measured plain
  baseline; then n=23/24. Possible gain: combine 3 digits per Horner step (12-bit: < 2^53).

## Width throughput re-measured (2026-10-04, n=19 single sweep)

| machine | 12-bit (SIMD) | 16-bit | 32-bit | 12-bit SAP_NO_SIMD |
|---|---:|---:|---:|---:|
| dev (i5-9600K, 6 cores) | 3.1-3.3 s | 4.6-5.0 s | 5.1-5.2 s | |
| test box (N100, 4 cores) | 8.0-8.2 s | 11.5 s | 11.3 s | 20.7 s |

- The 12-bit path is now the fastest on both machines, about 1.45× faster than 16/32-bit.
  The earlier "16-bit at 0.65× the 12-bit time" is stale: since then only the 12-bit path got
  the unpack-to-local-buffers, `RtEntry` and layout-table work.
- N100 scaling (1 → 4 cores): 12-bit 3.7×, 32-bit 3.96×, 16-bit 4.06×. It is compute-bound,
  not limited by the single memory channel.
- Per CRT bit, 32-bit is still cheapest (dev 0.16 s/bit vs 0.27 s/bit at 12-bit), where RAM
  allows it.
- Tried and rejected (2026-10-04): giving the 32-bit store the 12-bit path's kernels.
  - Generic `UpdateBlockRightU<TIo,T>` and friends, with `IBlockIo<T>` (Io12 = ushort,
    Io32 = ulong buffers, widening copy in, subtract-ladder reduce out). Residues matched
    the old build, and 12-bit was unchanged (3.05-3.13 s vs 3.14-3.42 s, noise). But 32-bit
    got slower: 7.7 s vs 5.1 s; R 4.05 vs 2.92 s, L 3.49 vs 2.07 s (`SAP_PTIME`). The
    whole-block copy in and out costs more than it saves when counters are cheap to access
    in place.
  - In-place right update on the 32-bit store (`RtEntry`, branch-free reduce per add, no
    copy): R ~2.6-2.8 s vs ~3.1 s, but the sweep was 5.07 s vs 5.17 s (noise).
  - Why 12-bit is faster: both widths scale the same (dev 1 → 6 cores: 32-bit 4.04×,
    12-bit 4.19×), and 32-bit is already 1.63× slower on one core (21.6 vs 13.3 s). So it's
    per-core cost, not bandwidth, and the 12-bit techniques don't remove it.
  - Experiment source kept outside the repo (session scratchpad); code reverted.
- Per CRT bit, the existing 32-bit path is still the cheapest wherever it fits in RAM.

## Non-research levers toward "overnight"

- **RAM.** 64 GB allows `--bits 32` at n=24: 15 runs instead of 40, about 7 h.
- **Split campaigns (built):** `--crt-part K/N` on N machines, then
  `--crt-merge <state files>`. The runs are independent, so this scales linearly.
- A 16-bit storage mode (easy) would give 27 runs on a 32 GB machine.

## Memory: overhead audit and how others handled it (2026-10-16)

**Overhead audit** (`SAP_MEMTRACE` hook, kept as a patch outside the repo). At n=24, 12-bit,
the peak of 11.34 GiB is 11.06 GiB of counters plus ~0.28 GiB of other memory. The other memory is:
- Codecs: raw-id-indexed `long[]` arrays, 526 MiB committed, ~85 MiB actually touched.
- Transition tables: ~42 MiB, the same at n=23 and n=24.
- Sweep scratch and the runtime: ~60 MiB.
- `--ladder`: a flat ~20 MiB over n=18-20, not growing with the state count.

CRT mode was building the codecs twice (dc3af36f49 fixed it; n=20 peak private memory went from 281 to 246 MiB).
What remains is < 1 % each.

**Packing the counters further:** not possible losslessly. Residues mod ~4093 are uniform, so
12-bit storage is 99.99 % efficient, and the arrays are ~100 % nonzero (E2), so there is nothing
to compress. Only the width can change, which trades RAM against runs: at n=24,
11-bit is 10.1 GiB with ~39 runs and 13-bit is 12.0 GiB with ~33 runs.

**Similar problems in the literature:** none stored counters more compactly. Each traded
memory for disk or for time.
- Legal Go positions, L19 (Tromp et al., 2015): border-state transfer matrix, CRT over 9 moduli
  of the form 2^64 - small. Each cell step stream-merges sorted (state, count) files through a
  RAM buffer of bounded size (`golegal`: `jtinsert`/`dumpstates`). Total ~30 PB of disk I/O and
  ~10 months of runs; the recommended machine is 15 TB scratch + 192 GB RAM. Here this is the
  rejected full-pass out-of-core design (~300 TB of I/O per campaign). Only an occupancy-windowed
  variant could work.
- Rubik's cube, 26 moves (Kunkle and Cooperman, 2007/09): a ranked array kept in RAM at 4 bits
  per coset, with updates sent to disk buckets by hash range (delayed duplicate detection) and
  merged one RAM-sized bucket at a time. This shrinks their update buffer, not the array. For
  us, an update (index + residue) is larger than the slot it changes.
- Hamiltonian cycles in grids (Pettersson, 2014): a ranked vector, with CRT over prime powers
  <= 256 so that one byte per counter is enough. The n=26 run still used 4 B/counter: 160 GB and
  ~3 core-years. Here lcm(1..256) ~ 2^363 < a(24) ~ 2^425, so 8-bit needs extra runs at a wider
  width. That is ~7.4 GiB but ~1.6-2x the campaign time.
- Self-avoiding walks and polygons (Jensen; Guttmann and Jensen, 2022): 62-bit primes
  normally, and 15-bit primes "to save memory". The 2022 paper says the in-place update needs
  "no temporary storage", but the published code covers only the hexagonal lattice
  (`hexsaw_rhombus_cross_omp.f90`, one `WalkCount` array). The square-lattice code is not
  public. My inference, not checked: an edge-based kinked boundary on the square lattice has n+1
  edges mid-row, so it would need more states than our main + deferred, not fewer.

Sources: [Tromp, legal Go positions](https://tromp.github.io/go/legal19.html),
[golegal](https://github.com/tromp/golegal);
[Kunkle & Cooperman, JSC 2009](https://www.ccs.neu.edu/home/gene/papers/jsc09.pdf);
[Pettersson, EJC 21(4) P4.7](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v21i4p7);
[Guttmann & Jensen, arXiv:2208.06744](https://arxiv.org/abs/2208.06744),
[code](https://github.com/IwanJensen/Self-avoiding-walks-and-polygons/tree/WCAS(H)).
Earlier survey: `reports/Faster A007764 exact counting.md`.

## Join matrix mod small primes, and is there a recursion? (2026-10-16)

**Join (connection) matrix.** For one occupancy class of k crossing edges at a straight cut,
G[a,b] = 1 if gluing top pattern a to bottom pattern b gives a single path and no loop
(the one-defect Temperley-Lieb Gram matrix at loop weight 0). The free end is never inside an
arc, so G is Catalan((k+1)/2) square. Its rank lower-bounds the state count of any cut-based
method. If it drops mod p, a mod-p^e DP could run in a smaller quotient space, because the
kernel is closed under transitions. Tool: `research/tlgram` (local Smith form; `rank` mode).

| k | size | rank mod 2 | mod 3 | mod 5 | mod 7 |
|---:|---:|---:|---:|---:|---:|
| 9 | 42 | 16 | 41 | full | full |
| 13 | 429 | 64 | 365 | full | full |
| 15 | 1,430 | 128 | 1,094 | full | full |
| 17 | 4,862 | 256 | 3,281 | 4,861 | full |
| 19 | 16,796 | 512 | 9,842 | 16,778 | full |
| 21 | 58,786 | 1,024 | 29,525 | 58,598 | not run |

- **Observed rule:** rank mod p = the number of +-1 paths of length k from height 0 to height 1
  that stay within [0, 2p-2] (`research/tlgram/strip.py`). It holds for every entry above. It was
  fitted on k <= 17, and k=19 and k=21 were predicted before they were computed. Special cases:
  mod 2 = 2^j and mod 3 = (3^j+1)/2, with k = 2j+1; these satisfy r(j+1) = 2r(j) and
  r(j+1) = 3r(j) - 1. So p divides det G iff (k+1)/2 > 2p-2. The first case is k=17 for p=5,
  which corrects the earlier "only 2 and 3", found at k <= 15. This looks like the dimension of
  a simple module of the Temperley-Lieb algebra at q = i in characteristic p (mixed
  characteristic). I have not checked it against the published theory, which predicts further
  corrections at larger k; none appear up to k=21.
  **Update 2026-10-18: the rule is a theorem (no corrections at any k); see "Rank rule proved" below.**
- **Smith form (k <= 17):** the 2- and 3-adic valuations are almost all 1 (at k=17,
  2-adic: 4,488 x 1, 118 x 2; 3-adic: 1,581 x 1). So the quotient saves a fixed ~1 bit per state
  mod 2^e and ~0.5 bit mod 3^e, about 1.5 bits per state over a whole campaign (< 0.4 % of
  a(24)'s 425 bits). It would also need a basis with sparse transitions, which is known only for
  mod 2 (Cygan-Kratsch-Nederlof). For CRT moduli near 4096 the rule gives full rank up to
  k ~ 16,000, so the frontier is minimal for every modulus we use. Not worth engineering.

**Rank rule proved (2026-10-18).** Check script: `research/tlgram/rankrule.py`.
- **G is a Temperley-Lieb Gram matrix.** G is the Gram matrix of the TL standard (cell) module
  W(k,1) (k points, 1 defect) at loop weight delta = 0, i.e. q = i, quantum characteristic l = 2.
  With one defect on each side, the defects always join, so <a,b> = delta^(#loops), which is 1 iff
  there is no loop. That is J. The size C(k,(k-1)/2) - C(k,(k-3)/2) = Catalan((k+1)/2) agrees.
- **Determinant (Di Francesco / Westbury / Ridout-Saint-Aubin form).**
  det G(k,1) = prod_j ([j+2]_q/[j]_q)^dim W(k,1+2j). At q = i the odd-j factors are +-1, and an even
  j = 2t factor tends to +-(t+1)/t. So v_p(det) = sum_t dim W(k,1+4t) (v_p(t+1) - v_p(t)).
  This reproduces the k=17 Smith forms exactly (2-adic total 4,724 = 4,488 + 2x118; 3-adic 1,581),
  and gives p | det iff k >= 4p-3 (17 for p=5, 25 for p=7), matching the table.
- **Rank.** Over a field of characteristic p, rank G = dim of the simple head D(k,1) of W(k,1)
  (cellular algebra; the form is nonzero). Then three known facts:
  1. dim D(k,m) = multiplicity of the indecomposable tilting module T(m) in V^(x)k for quantum SL2
     (Andersen, arXiv:1709.00248, Prop. 6.2).
  2. Steinberg tensor product (same paper, Prop. 5.2 and (5.2)): T(1 + 2 lambda) = St (x)
     T_cl(lambda)^[Frobenius], with St = T(1) at l = 2 and T_cl classical SL2 tilting in char p.
     By characters, St^(x)3 = St (x) X^[F] with X = T_cl(1) + 2 T_cl(0), so
     V^(x)(2j+1) = St (x) (X^(x)j)^[F], and rank G = multiplicity of T_cl(0) in X^(x)j.
  3. Classical char p: the tiltings T_cl(mu) with mu >= p-1 are negligible. The quotient is the
     Verlinde category Ver_p (simples L_0..L_{p-2}, truncated Clebsch-Gordan fusion), and the
     multiplicity of T_cl(0) equals the multiplicity of the unit after the monoidal quotient.
  So rank G = the number of walks of length j = (k-1)/2 from 0 to 0 on {0..p-2}, with steps +-1
  and a weight-2 "stay" step. Pairing the steps of a +-1 walk on [0, 2p-2] (odd heights 2mu+1)
  gives exactly the observed strip rule. Closed form (diagonalize the path graph):
      rank_p(k) = (2/p) sum_{s=1}^{p-1} sin^2(pi s/p) (4 cos^2(pi s/(2p)))^((k-1)/2)
  It grows like (2 cos(pi/(2p)))^k: sqrt2 for p=2 (2^j), sqrt3 for p=3 ((3^j+1)/2), and tends to 2
  (Catalan growth, full rank) as p grows. Verified: strip = Verlinde walk for k <= 201,
  p <= 31; closed form = strip up to float rounding; all table entries reproduced.
- **Is it new?** As representation theory, no: it is a short corollary of Andersen (2019) plus
  Ver_p. The strip model is the mixed Verlinde quotient at level l*p (Sutton-Tubbenhauer-Wedrich-
  Zhu, arXiv:2105.07724). Spencer (arXiv:2011.01328) and Martin-Senecal-Spencer (arXiv:2601.17445)
  treat TL in positive and mixed characteristic diagrammatically. I found no statement of this
  closed form for delta = 0 or for the open-meander matrix. On the CS side, rank-based algorithms
  (Cygan-Kratsch-Nederlof; Curticapean-Lindzey-Nederlof, arXiv:1709.02311) use the non-planar
  matchings matrix, whose rank over Z_p (p odd) is only lower-bounded (Omega(1.979^k)) and left
  open. The planar (noncrossing) analogue is exactly solvable through TL theory, and no planar-
  algorithm paper I found uses this (e.g. Caroppo-Da Lozzo-Di Battista-Vihrovs, arXiv:2610.11944,
  counts meanders, not ranks). Fair summary: a known-theory result with a possibly new
  combinatorial and algorithmic reading; a short note at most, not a main result.
- **For this project:** no speedup. CRT moduli near 4096 give full rank up to k ~ 16,000.
  A mod-3 DP in the quotient would have about sum_k C(n,k) 3^(k/2) = (1+sqrt3)^n = 2.73^n states
  instead of about 3^n, so it only helps for a(n) mod 3 (and needs an explicit sparse basis).

**Recursion in n.**
- No linear recurrence with polynomial coefficients exists, of any order. Such (P-recursive)
  sequences grow at most like (n!)^C K^n. But ln a(n) ~ n^2 ln(lambda): the second difference of
  ln a(n) over the 27 known terms converges to 1.11298 = ln(lambda^2), so lambda = 1.74455, matching
  the literature. So a(n+1) is not a fixed polynomial-coefficient combination of earlier terms.
- What does exist: for a strip of fixed width w, the count in the length L has a rational
  generating function (the transfer matrix), so it satisfies a linear recurrence of order about
  #states(w). The square is the diagonal w = L of a non-rational bivariate series, so there is no
  fixed recurrence. Each n needs the wider transfer matrix, which is exactly the frontier.
- Not ruled out, but no evidence: q-holonomic-type recurrences (coefficients in lambda^n), or
  nonlinear ones. 27 terms cannot test them. Guttmann-Jensen extend the sequence only
  approximately, from asymptotic fits.
- **Congruences:** a(n) is even for n >= 2. Proof: the diagonal reflection fixes both corners,
  and a path fixed by it would have every vertex on the diagonal, where no two vertices are
  adjacent. So a(n)/2 counts the paths whose first step goes right. Beyond that, 2-adic
  valuations are 1-6 with no pattern, and a(n) mod 8, 9, 5, 7 for n <= 27 show no periodicity.

## Meet in the middle (2026-10-16, `--mitm`, DenseCounter.Mitm.cs)

For even n, `--mitm` (with `--mod` or `--crt`) sweeps only rows 1..n/2-1 and then joins the
middle-row vector with itself. The 180-degree rotation swaps the corners, so the completion
count of a middle state from below equals the forward count of its rotation. With rot =
reverse the positions and swap '(' and ')' (the free end stays the free end):
a(n) = sum f(s) * J(s, rot(u)) * f(u), over states with occ(s) == reverse(occ(u)). J = 1 iff
the top arcs and the bottom arcs form one path from free end to free end, with no loop.

- **Structure.** Inside an occupancy class of k crossings, J depends only on the k-symbol
  paren patterns (Catalan((k+1)/2) of them). Its nonzeros are the open meanders, A005316(k).
  `sapaths --meanders 23` reproduces A005316 for every odd k <= 23 (678,390,116 at k=23,
  16 s to generate on 6 cores). The pair list is shared by all C(n,k) occupancy patterns, so
  the join is a sparse-times-dense product: rows = paren patterns, columns = occupancy patterns.
- **The rotation halves the join again.** The term for P equals the term for reverse(P)
  (rotate the whole picture). For even n, no mask with odd popcount is its own reverse, so
  only P < reverse(P) is evaluated and the result doubled. Pair work is
  sum_k C(n,k)·A005316(k)/2: 2.2e9 MACs at n=20, 3.3e10 at n=22, 5.1e11 at n=24.
- **Kernel.** For each batch of occupancy columns, gather G[s][j] = f(s on P_j) and
  H[r][j] = f(r on reverse(P_j)) as 16-bit cells. Each cell costs a pdep and an Encode.
  Over all classes, every state is gathered exactly once. Then T = sum_s G[s]·(sum over the
  partners r of s of H[r]): partner sums are adds in 32-bit AVX2 lanes, with one 32x32->64
  multiply per (s, j). Partners come from a DFS over the bottom pattern with an O(1)
  path-endpoint union/undo. They are stored per s up to k=21 (294 MB at k=21) and regenerated
  per s for k=23, which has only 12 column patterns at n=24. Small classes (few rows, many
  columns) run their column batches in parallel; large ones split rows. The deferred array
  is empty at the row boundary and is freed before the join. The join's scratch (<= ~330 MB
  at n=24) is far below its 3.1 GB, so peak memory does not grow. Other widths (16/32/64-bit,
  2^k) use a scalar 64-bit path.
- **Verified:** residues match OEIS for n=2..18 at 12-bit (4093 and 2^12), 16-bit, 32-bit
  (prime and 2^32) and 64-bit (prime and 2^64). Also checked with forced on-the-fly lists
  (`SAP_MITM_FLY=1`), tiny batches (`SAP_MITM_BATCH_KB=1`), `SAP_FULL_SWEEP=1` and
  `--cores 1`. Plain and mitm residues agree at n=18/20/22. `--selftest --dense --crt --bits 12
  --mitm` passed 40/40, plus `--cores 1` and 32-bit. Full `--crt --bits 12 --mitm` campaigns
  match OEIS at n=14, 18 and 20.
- **Measured** (12-bit, mod 4093, 6 cores, interleaved; sweep = sum of `SAP_PTIME`, join from
  `SAP_MITM_TIMING=1`; total includes ~0.5 s of table setup):

  | n | plain sweep | mitm sweep + join | total plain -> mitm | speedup |
  |---:|---:|---:|---:|---:|
  | 18 | 1.26 s | 0.98 + 0.12 s | 1.45 -> 1.28 s | 1.13x |
  | 20 | 6.40 s | 3.37 + 0.72 s | 6.95 -> 4.45 s | 1.56x |
  | 22 | 56.8 s | 27.2 + 4.3 s | 60.0 -> 33.3 s | **1.80x** |

  32-bit prime at n=20 (scalar join): 16.4 -> 10.5 s total (1.56x). The half sweep is exactly
  half the rows. The join is 11 % of a plain sweep at n=20 and 7.5 % at n=22. At n=22 its
  4.3 s is about 2.0 s gathers (random reads through the codec into the value array), 1.6 s
  building the k=21 partner lists, and under 1 s of pair arithmetic.
- **n=24 projection (not run):** half sweep ~671 s x 27.2/56.8 ~ 320 s. Join: gathers scale
  with states (x8 -> ~16 s), k=21 lists ~1.6 s, k=23 generated on the fly (~16 s + work), pair
  arithmetic x15 -> ~10 s. That is ~45-60 s, so ~370-380 s per residue against 671 s:
  **~1.8x**. A 36-run `--crt-known` campaign would drop from ~6.7 h to ~3.7 h. Peak memory
  should stay at the plain sweep's 11.3 GB, but this is not measured at n=24 yet.
- **Not yet:** `--ladder` together with `--mitm` (rejected for now; rungs and the plan must lie
  in the top half), `--crt-part` with `--mitm`, and odd n (needs a staircase cut).
  Checkpoints work unchanged: one written at row r <= n/2 resumes either mode.

## Beyond one machine's RAM: pooling and windowed out-of-core (2026-10-25, analysis only, nothing built)

Question: can two 16 GB machines (desktop + N100 testbox) pool RAM for ONE sweep, or can a windowed
out-of-core (OOC) sweep reach n=25? Findings of a read-only design study (numbers are model
estimates, calibrated on the 671 s n=24 12-bit sweep and ~3.05x per +1 n; not measured at n>=25).

- **n=25 needs ~34 GB at 12-bit, not 25 GB.** The 24.9 GB figure in the research notes is the main
  array only. A sweep also holds the deferred array: (16.63e9 + 5.85e9) x 1.5 B = 33.7 GB (the
  table above already says ~32 GB). Two 16 GB boxes leave ~27 GB usable, so even pooling would
  need a 9-bit store (55 runs instead of 39).
- **Parity schedule (new): ~1 redistribution per row instead of 2.** Every transition preserves
  the parity of occupancy over the pair {p, p-1}. So f_a = parity of occupancy over positions
  [0..a] is invariant for every update except p = a+1. Switch f_a -> f_{a+1} just before
  p = a+1; it then stays valid for n-2 updates, i.e. one switch per row (the switch position drifts
  by one each row, and the wrap f_{n-2} -> f_0 costs ~0.5 of the array once per n-2 rows). The
  engine's own groups key on left-half occupancy only, which covers right updates only
  (DenseCounter.cs ~1508-1515, 1800-1862). Suffix parities need no separate treatment: every
  state has odd total occupancy (free end + paired arcs), so g_b = 1 xor f_{b-1}.
- **Prototype result (research/parity_window/, 2026-10-25).**
  - *Correctness.* A line-by-line Python transliteration of `UpdateBlockGeneric` (value + deferred)
    was split into two class stores. The literal update ran independently inside each class, with
    the layer, pending deferred entries included, re-keyed at every switch. It reproduces A007764
    for n=3..12 with **zero** cross-class entries (n=10..12 checked against the engine's own
    output). The invariance was also checked exhaustively over all 76 valid states at n=6 and on
    524,699 sampled transitions at n=19 (violations only at (p, a=p-1), as predicted).
  - *The atomic per-update model alone is NOT the engine.* Applying the pair transitions atomically
    gives 13 instead of 12 at n=3. The engine pipelines join emissions through the deferred array
    (they skip the next update's open/swap branches), and the in-place update is order dependent
    (descending state order gives wrong counts). Any partitioned design must keep the engine's
    per-block order, and the deferred array has to be partitioned along with the layer.
  - *Corrected traffic.* The first estimate (0.36 of the array per row, "2.8x less than
    Jensen's scheme") counted only the main array. Pending deferred entries at a switch all have
    '.' at the switch position, so they all move under the alternating labelling that makes the
    main array move only 0.352. Total volume is then 0.352 + deferred/main (0.358) ~ 0.71 of main;
    the plain labelling instead moves the occupied states: **0.648 of the main array and no
    pending entries**, the better choice. That is ~1.6x less than the two-redistribution scheme
    (~1.0), not 2.8x. P('.') is the same at every position (0.357 at n=19, 0.353 at n=24, 0.352
    at n=25), so every drift step costs the same.
  - *n=19 numbers.* 32,652,735 main states (matches the 32.7M above); one switch moves 20.99M
    states = 31.5 MB at 12-bit, 23.6 MB at 9-bit, per row. Desktop compute is ~0.25 s/row for the
    whole array (~0.31 s for half on the N100), so on GbE (~115 MB/s per direction, ~15.7 MB each
    way) the transfer is ~0.14 s/row, not the bottleneck there. At n=25 9-bit: 12.1 GB per row
    (6.05 GB each way, ~53 s) against ~112 s/row for the N100's half: ~165 s/row without overlap,
    ~58 h per campaign (55 runs), or ~39 h if transfer overlaps compute. Still well above the ~22 h
    of one 48 GB box, so the verdict below stands.
- **Pooling over the network: rejected.** At n=25 9-bit about 4.5 GB each way per row = 40 s/row
  on full-duplex GbE (testbox is on Wi-Fi today, GbE port unplugged: ~180 s/row), ~910 s of
  transfer per sweep on top of ~2,600 s compute on the slower N100, x55 runs = ~50 h (~100 h on
  Wi-Fi), versus ~22 h with 48 GB in one box. Needs a 9-bit store, per-row codecs, in-place
  re-ranking and a two-machine failure model. n=26/27 stay out of reach for 2 x 16 GB.
- **Windowed OOC on one machine (the "only variant that could work" noted in the memory section).**
  Keys made of 3 interval parities are invalid at only 3 consecutive values of p: 8 chunks, the
  largest ~21% of the array (7 GB at n=25 12-bit), ~1.13 windows per row. Lay the array out on disk
  as 2D cells (key1, key2) and update in place; disk = the array itself. Per row ~T read + ~T
  written (minus ~10 GB resident), ~27 GB/row at n=25 12-bit against ~89 s compute per row, so it
  overlaps on NVMe at ~1 GB/s. The earlier ~300 TB figure was a full pass per vertex (n^2 passes);
  per-row windows cut it ~25x. Under OOC, wider counters win (I/O per answer bit is
  width-independent, 32-bit compute per bit is ~1.7x cheaper):

  | n=25 option | RAM | wall | disk written |
  |---|---|---|---|
  | 48-64 GB desktop, 12-bit in RAM (no code) | 32 GiB | ~22 h (~18 h --ladder) | none |
  | 128 GB, 32-bit in RAM | 90 GB | ~14-15 h | none |
  | OOC NVMe, 12-bit | ~12 GB | ~25-27 h | ~24 TB |
  | OOC NVMe, 32-bit | ~12 GB | ~16-17 h | ~31 TB (90 GB disk) |

  SSD wear ~8-10% of a 980 PRO's 300 TBW per n=25 campaign. n=26 (96 GB, fits on C:) ~100 TB per
  campaign (~50 TB with --mitm); n=27 needs 274 GB disk and ~300 TB: not realistic.
- **Other options checked and dead:** remote RAM as swap (Windows cannot page to SMB; GbE is ~25x
  slower than NVMe); mitm (the join needs the whole forward vector, so RAM does not drop); 8-bit
  moduli (lcm(1..256) ~ 2^363 < a(24) ~ 2^425; 9-bit 55 runs, 10-bit 48, 12-bit 39); linear
  decomposition of the start vector (every row-boundary state is live from row 5, so sub-sweeps do
  not shrink) - only the occupancy/parity windows above are closed subsets.
- **Where it would plug in (if ever built):** codec region (to ~:833) with a key dimension;
  BuildRightEntries / BuildStraddleTables / BuildAbsLLTables (~1497-1504) per key; sweep loop
  (~1584-1607) gets a window loop; a file-backed chunked Packed12Store (~:376); the deferred array
  must join the partition at mid-row switches; reuse the disk probe + prefetch thread from
  DenseCounter.Ladder.cs. Risks: deferred lock-freedom (invariant 3), race re-testing, SSD wear.
- **Verdict:** buying RAM (2 x 16 GB DDR4-3200 -> 48 GB, if the Z390 board takes it) is the cheapest
  route to n=25; windowed OOC with the parity schedule is the only software route and costs weeks.
  The useful two-machine setup remains independent `--crt-part` runs. Unverified: usable RAM per
  16 GB box (~13 GB assumed), board RAM limit (SMBIOS says 64 GB), the testbox's single SODIMM slot
  (32 GB max, still short of 34 GB).

## Unexploited-properties survey (2026-11-09)

**Ladder + mitm compose, and the rung may sit AT the middle row (built, committed 2026-11-10).**
`a(n) = f^T J f` needs only the middle-row vector f, whose largest entry has ~47% of a(n)'s
bits (`SAP_ROWBITS`: n=14 63/136, n=16 85/181, n=18 110/232). Once f is exact (13 of 25
residues at n=20, 19 of 36 at n=24), the remaining runs skip the sweep: load f mod m, join.
- Patch: `ResidueLadder` takes `mitm` (`_lastBoundary = n/2`, rungs allowed up to n/2, join
  cost in the model); the two "--mitm with --ladder" guards are removed; join-only runs load
  directly on all cores (the single-thread prefetch made them wait 2.3 s each at n=20).
- Verified (OEIS): `--selftest --dense --crt --bits 12 --mitm --ladder`, n=14 `--cores 1`,
  n=16 32-bit, n=18 `--crt-known --rungs 9`, n=18 auto plan, n=18 plain ladder (regression),
  n=20 with rungs 10 / 5,10 / 4,7,10 / auto.
- Measured n=20 `--crt --bits 12 --mitm` (dev, 25 + 2 runs): 102.1 s plain mitm; 77.5 s with
  `--rungs 5,10` (0.76x). A join-only run is 0.72 s load (12 digits) + 0.52 s join against
  ~4.1 s for a half sweep + join. The 2 verification runs still sweep from scratch.
- Model for n=24 (rows of sweep time; not measured): today 38 x 12.7 = 483. Rung 9 only
  (123 GB): ~339 (0.70x). Rungs 6+12: ~318 (0.66x). Rungs 4+8+12: ~304 (0.63x). The middle
  rung needs 19 files x 8.78 GB = 167 GB, more than either machine has free; n=22 needs 17 GB.
- Measured n=22 `--crt --bits 12 --mitm` (test box, N100, 2026-11-09/10, all three match
  OEIS, peak working set ~2.0 GB): plain mitm 3987.8 s; `--rungs 4,8,11` 2857.5 s (0.72x);
  auto plan (rungs 4, 7, 11; residues needed 6, 10, 16; peak disk ~29.5 GB) 2798.8 s (0.70x).
  Rung builds 23 + 52 + 104 s. The planner predicted 0.62x (0.64 h vs 1.03 h plain; actual
  0.78 h vs 1.11 h), so it is ~0.08 optimistic here and the n=24 model above probably is too.
- Phase breakdown, n=20 dev, `--rungs 5,10` (2026-11-10, `SAP_MITM_TIMING` + `SAP_LADDER_TIMING`;
  plain 94.8 s = 27 x (2.9 s sweep + 0.49 s join); laddered 74.5 s): sweeps ~35 s (47%),
  joins 13.1 s (18%), rung dumps ~10 s (14%: ~1.05 s per full run writing two rungs, ~0.6 s
  per row-5 run), rung loads 7.4 s (10%: 0.11 s at row 5, 0.53 s at row 10), rung builds 4.4 s
  (6%), the 2 from-scratch verification sweeps are 6.9 s of the total. A join-only run is
  1.04 s = 0.53 load + 0.48 join. Inside the join the k=19 class spends 0.17-0.29 s building
  pair lists (5.0 of 13.5 s over the campaign). The lists are modulus-independent; DONE
  2026-11-10: the classes, patterns and partner lists are cached in the DenseCounter across
  a campaign's runs (cap `SAP_MITM_CACHE_MB`, default 512; ~0.33 GB at n=22/24, which stays
  allocated through the sweeps). n=20 `--rungs 5,10` dev, 2 runs each: joins 11.7 -> 6.2 s,
  campaign 67.8 -> 63.9 s (0.94x). Verified: selftest (with and without --ladder), n=14 32-bit,
  n=16 12/16-bit, `SAP_MITM_FLY=1`, cache off, 1 MB cap, n=18 `--cores 1` and ladder.
- VTune 2026.6 on the test box (N100 Gracemont, 2026-11-10; n=20 `--mitm --ladder --rungs 10`,
  257 s under the profiler, reports in `vtune/testbox/`). CPU shares: sweep kernels ~70%
  (UpdateBlockRight12 31%), join ~13% (`MeanderGen::Dfs` 17 s, JoinClass 15 s, GatherRows
  5 s), ladder ~7% (`RungReader::Eval` 14 s, Garner 3 s). Dfs is the pair-list build
  (already a Parallel.For, but ~0.66 s wall per run at k=19 on the box); now cached, see above. `RungReader::Eval` retires only 1.3% of slots
  (64% machine clears) and the loads are ~half CPU, half I/O (12 x 2.17 s wall). Caveats:
  the box's CPU-time total looks ~2x low (1.2 of 4 cores, while a plain run uses 3.7), and
  Gracemont shows ~27% machine clears even in the sweep kernel that retires 71% on the dev
  box, so the box's absolute top-down numbers don't transfer.
- Not done: the planner's join/load constants are unfitted for mitm (see the n=22 miss);
  `--crt-part`.

**8-bit sweeps become sufficient under the middle rung (not built).** f needs ~208 bits at
n=24 (226 / 245 / 265 at n=25 / 26 / 27); coprime moduli <= 256 supply ~363. Sweep RAM drops to
1 B/state: n=24 7.9 GB (from 11.9), n=25 22.5 GB (from 33.7). The joins need wider moduli
(product > a(n)) but only the main array: 8.8 GB at n=24 12-bit, 24.9 GB at n=25. So n=25
would fit a 32 GB machine, not 16 GB. Cost: ~27 sweeps instead of ~18, and n=25 needs odd-n mitm.

**Odd-n mitm (not built).** Cut before the centre vertex C: with P = rows above the middle
plus the left part of the middle row, the unprocessed part is rot(P) plus C. The join is the
meander join over the n-1 direct edges, summed over C's 7 local cases (unused, or two of its
four edges). It reads value + deferred. Half the updates, so ~1.7x for n=23/25.

**Checked and dead:**
- Transposition symmetry: only a diagonal or L-shaped cut is invariant under it, and those
  cross ~2n edges.
- Quadrant decomposition (four n/2 x n/2 tensors, each halved by a reflection): building
  them is cheap (~1.5/n of a half sweep) but contracting them costs ~3^(1.5n).
- Dropping the deferred array: it is the fourth value of the active vertex ("done"), not a
  buffer. The kinked edge frontier that avoids it has 2.84x the states, against 1.36x.
- Conditioning on which rows cross a vertical line: halves the live states (parity class)
  for up to 2^(n/2) times the sweeps.
- Floating-point top bits: additions only, so the error bound is rigorous, but a b-bit float
  yields fewer answer bits than a b-bit residue.
- Diagonalising J (seminormal TL basis): singular at loop weight 0 ([2]_q = 0).
- Unreachable states at row boundaries: 0.04% at n=18 (0.45% at n=14).

## Research directions (hypotheses, cheapest evaluation first)

Evaluate every idea at n <= 20 by **state counts and sweep work** before any
engineering; only then prototype.

1. **Meet in the middle / symmetry.** DONE 2026-10-16 (`--mitm`, 1.80x at n=22; see above).
   Original note: sweep to the middle row only and join the
   forward frontier with the backward one; the 180-degree rotation maps the start
   corner to the end corner, so the backward counts may equal the forward counts
   up to a state mapping. Halves the rows; the hard part is the join (the two
   half-frontiers' connections must form one path with no cycle, so it's not a
   plain dot product). Check whether the published record computations used this.
2. **Pruning dead states.** The dense codec includes every noncrossing string,
   including states that can never reach the end corner in the remaining rows
   (e.g. too many open arcs for the rows left, parity constraints). Fewer states
   need a codec that ranks only live states. The hash engine's `--lookahead`
   (Iwashita & Minato TCS-TR-A-13-69 node deletion) is related prior art in this
   repo (`FrontierCounter.CountLookahead`).
3. **Fewer passes per row.** Process two vertices per pass over the array (fused
   transitions) to cut per-state overhead; the in-place/deferred scheme makes this
   non-trivial.
4. **Literature survey** (first step): Iwashita et al. (TCS-TR-A-13-64, and the
   n=26/27 records); Knuth, TAOCP 7.1.4 (SIMPATH / frontier ZDDs); Bousquet-Melou,
   Guttmann, Jensen, "Self-avoiding walks crossing a square" (J. Phys. A, 2005),
   the transfer-matrix work behind A007764 asymptotics; Jensen's transfer-matrix
   pruning for self-avoiding polygons. (Citations from memory; verify.)

## Working rules

- Code is versioned with Fossil: `D:\aplikacje\fossil.exe`, repo
  `D:\projekty\CSharp-BDD\CSharp-BDD.fossil`; commit with `--no-warnings` after each
  verified step.
- Verify with `--selftest`, `--selftest --dense --crt [--bits 12]`, OEIS matches at
  n=17/18, and residue equality against the previous build.
- **Races show up only on repetition:** run `--selftest --dense --crt --bits 12` about
  40 times (and once with `--cores 1` to tell a race from a logic bug). A whole-block
  race (d85d71d243) failed only ~5 % of single runs.
- Any code that touches a block as a whole range (unpack/pack, vector add) must first
  check that the block exists (`BlockOf`). `EncodeL`/`CodeLRAt` of a raw left the codec
  doesn't contain silently returns block 0, which belongs to another group.
- A/B wall-clock with interleaved repeated runs (background load on this machine);
  benchmark with a prime modulus (e.g. 4294967291), not 2^32.
- VTune hardware sampling needs an admin prompt: `vtune_uarch.cmd`.
- Long runs (multi-minute, multi-GB) are launched by the user, not the agent.

## Leads checked 2026-11-15 (odd-n mitm and `--adjacent` built; rest measured or estimated)

Scripts: `research/leads_2026_11_15/leads.py` (exact small-n checks), `midbits.py` (entry sizes).

- **Odd-n mitm, straight cut (BUILT).** n = 2m+1: a(n) = f_{m+1}^T J rot(f_m). Sweep m rows,
  `CloneValue()`, sweep one more row, join G from `_value` with H from the copy, over every
  occupancy pattern (no P/reverse(P) halving, so the join is ~2x the even one). Checked
  exactly in Python for n = 5..11; engine matches OEIS for n = 3..17 at 12/16/32/64-bit,
  `SAP_MITM_FLY=1`, `--cores 1`; selftest 40/40.
  - Measured (dev, 12-bit): n=19 one residue 3.0 -> 2.7 s; n=21 22.4 -> 16.1 s (sweep 10 of
    19 rows; join 3.9 s, of which 1.7 s is the k=21 partner lists, cached in a campaign).
    n=19 `--crt` campaign 57.2 -> 36.2 s (1.58x).
  - Costs one extra main array (n=23 12-bit: +3.1 GB). No checkpoint is written in the last
    row; `--ladder` with odd n falls back to a plain laddered sweep.
- **A271507 from the same vector (BUILT, `--mitm --adjacent`).** b(n) = f^T J f with the
  bottom pattern rot(r) placed on P itself (vertical flip). Matches A271507 for n = 2..14
  (all widths; OEIS has 14 terms). New, each self-verified by held-out moduli, n = 17, 18
  also at 32-bit:
  - b(15) = 209617496245390888123519182185713042119693421592
  - b(16) = 2087592213243689681322520125348917716613683362238267047
  - b(17) = 63276924637396580164784018384445954488509436304730533479999132
  - b(18) = 5837446682231832956480204877504761296371482558037965580728665073408444
  - b(19) = 1638987966403579562043645273814497920194984958613399822488787733425065213764542
  - b(20) = 1400560912771580068368175975364312880394900240381505266056887258831188838233809269263437
  - b(21) = 3642505820163203000660439752707103321300647759436611102939540069630975197682714986989797102371087
    (12-bit, 28 + 2 runs, 401 s on the dev box)
  - b(22) = 28831649252303637426764142588612544020328037559788874938450225558184099527381382865227265419675549103997405
    (12-bit, 30 + 2 runs, 1,257 s on the dev box)
  - b/a = 0.9224 (n=14), 0.9216 (15), 0.9194 (20), 0.9192 (21), 0.9189 (22): consistent with
    the 2^(-1/8) = 0.9170 limit.
- **A271507 does not speed up A007764.** a = f^T J R f and b = f^T J f (R = column mirror).
  The mirror sectors f +- Rf give a + b and a - b, but a - b is only ~4 bits shorter than a
  (n=10: 62 vs 66 bits) and the antisymmetric entries are 1-2 bits shorter than f's, so
  neither needs fewer residues. b is no cheaper than a (same vector).
- **Mirror-sector sweep: no memory gain found.** A two-ended row order (vertices paired from
  both ends inward) gives the same row-boundary vector (checked n = 4..11), and no state is
  its own mirror for even n. But the mid-row peak with two in-flight edges is 3.98 S against
  2.00 S for one in-flight edge in the same naive encoding (n=10, 11), so half of it equals
  the one-ended peak. A gain would need the engine's deferred trick (1.36 S) to work at both
  ends at once; not shown.
- **Middle-rung compression by entry size: dead.** Mean entry bits / max bits at the middle
  row: 0.80 (n=8), 0.84, 0.86, 0.88 (n=14), rising. Under 10% at n=24.
- **Class-ordered streaming middle rung: estimate only.** From the n=20 phase breakdown a
  join-only run is 0.53 s load + 0.48 s join; streaming gathered batches would drop the load
  and the gather, about 0.5 s of 1.04 s per join-only run, ~9% of that campaign. Needs the
  middle rung on disk, so untestable at n=24 on these machines.
- **Also dead:** computed row-2 start (2.8x array in RAM), asymmetric join f_{m+j}/f_{m-j}
  (2j rows per run), partial-class middle rung (tail sweeps repeat), spin basis (~8x states).

## Ladder planner refit for mitm (2026-11-15)

Source: the three n=22 `--crt --bits 12 --mitm` test-box logs of 2026-11-09/10 (`n22ml_base`,
`n22ml_r4811`, `n22ml_auto`; pre list-cache build). The progress lines carry the campaign
clock, so per-run rows, dumps and gaps can be read back (`research/ladder_refit_2026_11_15/
parse.py`; `fit.py` replays `Simulate`). Row time 10.8 s.

| constant (sweep rows) | old | new | measured |
|---|---:|---:|---|
| direct load per digit | 0.15 | 0.21 | 10.3 / 22.2 / 25.3 / 33.7 s at 5 / 9 / 11 / 15 digits |
| prefetched load | 0.28 | 0.33 | 3.4-3.6 s |
| prefetch steal per digit | 0.06 | 0.04 | rows +1.5 s while the thread runs |
| dump | 0.18 | 0.26 | 2.7-3.0 s |
| build a j^2 + b j | 0.015 / 0.22 | 0.021 / 0.32 | 23 / 52 / 67 / 103 s at 5 / 9 / 11 / 15 digits |
| join (uncached lists) | 1.5 | 1.48 | 15.5-16.4 s; join-only runs 15.5 s |

- **Cause of the 0.62 vs 0.70 miss.** (1) Every ladder cost was 1.3-1.45x higher in row units
  than the 2026-10-05 fit: the sweep row is faster now (plain n=22 was 14.28 s/row then, the
  top-half rows are 11.1 s here) while loads, dumps and builds are not. (2) The two
  verification runs (full sweeps, ~250 s) were in neither total.
- **Model vs measured with the new constants (uncached join, 2 verification runs):** plain
  3,967 vs 3,988 s; rungs 4,8,11 2,812 vs 2,858 s (0.709 vs 0.717); auto 4,7,11 2,765 vs
  2,799 s (0.697 vs 0.702).
- **Changed in the planner:** the six constants; `checkRuns` (held-out verification sweeps,
  0 with `--crt-known`) added to both totals; `_joinRows` = 0.048 (n-2) for n <= 22 (lists
  cached: ~65% of the uncached join on the dev box, 3.6 of 5.5 s at n=22) and 0.075 (n-2) for
  n >= 24 (k=23 still regenerated per run).
- **Not measured:** the cached join on the test box (scaled from the dev box); anything at
  n=24. The constants are a test-box fit: the dev box's n=20 figures give ~0.14 rows per load
  digit, so on the dev box the model is now somewhat pessimistic.
- Verified after the change: `--selftest --dense --crt --bits 12 --ladder` with and without
  `--mitm`, n=18 laddered campaigns in both modes (OEIS match).
- `DenseCounter.Ladder.cs` has LF line endings in the repository (every other source file is
  CRLF); left as it was.
- **n=24 recomputed with the refit (2026-11-15, `research/ladder_refit_2026_11_15/n24.py`; 36 + 2 runs,
  join 1.65 rows, model only).** Test box (row ~100 s, NVMe 2.5 / 2.13 GB/s): plain 13.35 h (measured
  13.27 h); within its 133 GB budget rung 9 only, 9.35 h (0.70x, 132 GB); within 90 GB rung 5, 10.89 h
  (0.82x); unlimited disk rungs 4, 7, 11, 8.23 h (0.62x, 254 GB). Dev box (row ~26 s assumed, not
  measured): plain 3.47 h; on D: (SATA) rung 6, 2.90 h (0.84x, 97 GB); on NVMe at an assumed
  2.5 / 2.0 GB/s rung 9, 2.43 h (0.70x, 132 GB). The refit moves the ratios by 0.00-0.02; the earlier
  0.63x needed 254-272 GB, which neither machine has (free on 2026-11-15: dev C: 161 GB, D: 122 GB;
  test box D: ~148 GB). A middle rung (row 12) is no longer chosen at any budget.

## Exact join: join-order rung, AVX2 kernel, refitted model (2026-12-21)

This supersedes the disk figures and constants of the next section.

- **Disk.** The sweeps write the middle row in join order (class, occupancy pattern, paren pattern), so
  the join streams the rung and the regrouped copy is gone: about 167 GB at peak for n=24, not 339 GB.
- **Kernel.** H is held as digits of 46-53 bits in 64-bit lanes, so partner sums need no carries, and each
  column batch is packed into a 2 MB buffer. AVX2 alone, striding through the whole group, gave 2.5-2.9x
  on classes 17-21; packing adds another 1.4x (k=17) to 2.4x (k=21). Kernel alone on the test box, synthetic
  n=24-sized values, same results old and new:

| class k | rows x columns | scalar | AVX2, packed |
|---|---|---:|---:|
| 13 | 429 x 8000 | 0.75 s | 0.36 s |
| 17 | 4,862 x 500 | 2.74 s | 0.80 s |
| 19 | 16,796 x 150 | 12.9 s | 2.5 s |
| 21 | 58,786 x 48 | 56.4 s | 8.6 s |

- **Model.** `ExactCost` = max(disk read, 0.12 rows per digit and limb + join), join = 0.6 D P / (n-1) + 0.5
  rows with D = digits of H. Exact join, model / measured: n=16 0.3 / 0.19 s, n=18 1.1 / 1.08 s. Whole n=18
  campaign: 25.1 / 18.7 s (plain `--mitm` measured 29.7 s, so 0.63x).
- **Not measured above n=18 with this code.** Model only, n=24 on the test box with rungs 4,7,12: 6.6 h
  (exact join 0.57 h) against 13.35 h for plain mitm.

## Exact join in the ladder planner (2026-12-21)

`--exact-join` no longer needs `--rungs`: `PlanExact` tries the middle rung with up to three lower
rungs and takes the fastest that fits the disk budget, else falls back to the ordinary plan.
`Simulate(rungs, exact)` stops when the middle rung is ready and adds `ExactCost`:

- load = 0.16 rows per digit and limb (or the disk read, if longer);
- join = 3.0 L P / (n-1) + 0.5 rows, with L limbs and P partner additions per state
  (sum over odd k of C(n,k)/2 A005316(k), over the states);
- on disk: 1.4x the load (regroup) or read + write, then the join or the read-back.

Fitted to test-box runs at n = 16, 18 and the 2026-11-21 dev-box runs at n = 20 (partly from rounded
notes). `research/ladder_refit_2026_11_15/exact.py` replays them:

| campaign | exact join: model / measured | whole campaign: model / measured |
|---|---:|---:|
| test box n=18, rungs 3,9, RAM | 1.9 / 1.4 s | 24.7 / 17.9 s |
| test box n=18, rungs 3,9, disk | 2.2 / 1.8 s | 25.0 / 18.3 s |
| dev n=20, rungs 5,10, RAM | 5.7 / 6.3 s | 45.3 / 70.7 s |
| dev n=20, rungs 3,6,10, RAM | 5.7 / 6.3 s | 43.9 / 61.4 s |
| dev n=20, rungs 3,6,10, disk | 6.4 / 9.0 s | 44.7 / 69.6 s |

So the campaign totals are off by up to ~40% either way at these small n: the older ladder constants
were fitted at n=22 on the test box. It does rank the two n=20 rung choices correctly.
**Not measured at n >= 22.** Model only, n=24 on the test box with rungs 4,7,12: 7.8 h against
13.35 h for plain mitm (0.58x), 339 GB of disk, more than either machine has free. An automatic plan
cannot use rung 2, because it is made at the second measured row; pass `--rungs` for that.


## Sweep scaling and right-update batching (2026-12-23, measurements only, nothing built)

Dev box, one 12-bit sweep, mod 4093, `SAP_PTIME` summed per update kind (R = right, L = left,
G = straddle). Temporary hooks used for this were reverted.

| n=21 | 1 core | 3 cores | 6 cores |
|---|---:|---:|---:|
| R | 50.8 s | 18.6 s | 11.1 s (4.6x) |
| L | 17.7 s | 7.4 s | 5.7 s (3.1x) |
| sweep | 76.3 s | 29.3 s | 19.1 s (4.0x) |

- **The vectorized 12-bit sweep is partly bandwidth-limited on the 6-core dev box.** Left updates
  barely gain past 3 cores. n=19 shows the same (8.43 / 3.44 / 2.43 s). The N100 still scales 3.7x on
  4 cores (compute-bound). The September "instruction-bound" verdict predates the 12-bit SIMD path.
- **Batching census (right updates).** Every block of one (group, height) runs the same entry list
  `_re[p][h]`, so blocks could be laid side by side in vector lanes and the whole list run 16-wide.
  Share of right-update states in full batches: n=19 57% (16 lanes) / 78% (8), n=21 67% / 85%,
  n=24 82% / 92.5%. Entry mix at n=24: contiguous runs (already vectorized, only at large p) 26%,
  scalar NN/swap 29%, emits 36%, escapes 9% (escapes write other blocks: stay scalar).
- **Ceiling probe** (entry loops skipped, wrong residues, timing only), n=21 R:

  | | 1 core | 6 cores |
  |---|---:|---:|
  | as is | 50.3 s | 12.2 s |
  | no entry loops | 22.6 s | 7.4 s |
  | no entry loops, no escapes | 19.4 s | 7.5 s |

  The entry loops are 38% of a single-core sweep, but only 4.7 of 19.4 s at 6 cores, where the rest
  of R is memory traffic from unpack/pack. So lane batching caps at ~1.3x of a sweep: realistic
  ~1.15-1.2x on the dev box, ~1.3x on the compute-bound N100 (if batched loops cost ~1/3 of scalar).
- **Fused passes deserve a re-measure.** E4 (two updates per pass) was rejected before the SIMD path
  existed. On the dev box R + L now sit on a memory floor of ~14 of 19.4 s, which only fewer passes
  over the arrays can lower. Fusing left updates is the simpler case: no escapes between them.


## Outside work found 2026-12-23: a(28), a(29), and two codebases

Web search on 2026-12-23. Source reading: `fold.hpp` and `fuse.hpp` in full; the layout, storage,
start-vector and join parts of `mirror.hpp` (2,113 lines, its GPU kernels skimmed). The rest is from
READMEs and the preprint, read by a fetch agent.

- **The record moved.** The OEIS b-file now runs to n=29. a(28) is credited to Takumi Fujiishi, and
  a(29) to Fujiishi and Kohei Hamada. Code and run records:
  [fukashigi-challenge](https://github.com/ActiveTK/fukashigi-challenge) (CUDA, by ActiveTK with
  Kicky1618 and Shymohn). a(29) came from 41 primes below 2^16 on 8x B300 and 8x H200 nodes. The first
  unknown term is n=30. Our `known` table in `Program.cs` still stops at 27.
- **Morisaki, [arXiv:2612.31268](https://arxiv.org/abs/2612.31268)** (v1 2026-12-16, not peer reviewed;
  Rust code in [saw-grid-counts](https://github.com/k1832/saw-grid-counts)). It reproduces a(26) and
  a(27) out of core (a(27): ten 61-bit passes of ~83 h on a 16-core, 128 GB server, 68.6 TB written per
  pass).
  - Disk schedule: each row is split at a column j into two phases. Phase A works on windows of suffix
    keys, phase B on prefix buckets, and two files alternate (read one, write the other), with no
    redistribution.
  - One a(25) pass on a 20-thread, 64 GB desktop: 6.28 h, 313 GB of files, 7.8 TB written. Their disk
    mode runs at 0.86e9 transitions/s against ~1.2e9 in RAM.
  - This is a measured version of the windowed out-of-core sweep in "Beyond one machine's RAM" above,
    and the best evidence so far that n=25 on 16 GB is a software problem. At 12-bit our files would be
    ~1.5/8 of theirs (~60 GB).
  - Integrity layer: redundant moduli that locate one wrong residue, chained hashes, 1/64 random
    re-execution. We already have single-fault repair.
- **Join in a hyperbolic basis (`fuse.hpp`, `fold.hpp`): new to us.** For each odd occupancy subset U
  (m crossing edges, D = one-defect link patterns), `glue` gathers the top vector x and the reversed
  bottom vector y. It applies the same staged sparse transform to both (`fz::transform`, (m-1)/2 stages
  of `Trip{src,dst,coef}`, two positions per stage) and finishes with `metric_dot`: a permutation
  (`mperm`) plus a per-entry scale (`mscale`).
  - The stages come from `build_branches`, null spaces solved mod p (`solve_null`). The metric is
    diagonal except for hyperbolic pairs (P, V): the code checks mPP = 0, mPV != 0 and shifts V by a
    multiple of P until mVV = 0. That is how it gets around loop weight 0, where the brief recorded
    "Diagonalising J: singular at loop weight 0". It pairs the isotropic vectors instead of normalising
    them.
  - Needs inverses of 2, M0[j] and MU[j] mod p (the program exits if one is zero). So it works for
    residue joins, not for the multi-limb exact join over Z. An exact join could instead run as one
    such join per small prime over the exact f.
  - Cost is D x (m-1)/2 x (entries per stage) per subset, against our open-meander partner lists
    (~5e11 MACs at n=24). Not measured. **Next:** count `Trip` entries per stage for m = 13..23 (a short
    Python port of `get_prog`) and compare with the partner counts P per class. The residue join is ~12%
    of a `--mitm` run at n=24.
- **Mirror sectors with two-ended rows (`mirror.hpp`): what the 2026-11-15 note said was missing.**
  - Rows are processed from both ends inward. `make_geo` pairs positions j and nb-1-j, and c counts the
    columns done from each end.
  - Three stores: T_M (main, all W positions), T_BL (W-2 positions: one end in flight, the right-end
    family read through reflection) and T_BB (W-4: both ends in flight). That is the deferred trick at
    both ends at once.
  - The start vector is symmetrised: `start_elem` stores f(code) + f(mirror(code)), or the difference
    when `neg` is set. Only canonical orientations are kept (`orient_pk`, `locate`). The other
    orientation is read through a permutation (`pi`) with an optional sign flip (`neg`).
  - With the 180-degree argument, a = f+^T J R f+ + f-^T J R f-: the cross terms cancel because J is
    invariant under reflecting both halves. Our derivation; the code's sector bookkeeping was not traced
    to the final sum.
  - So each sector sweep stores about half of main + one-end + both-ends arrays, and the two sectors
    together do about one sweep's work. **RAM per run roughly halves at the same total work.** n=24
    12-bit: ~6 GB instead of 11.9 GB. n=25: ~17-18 GB instead of 33.7 GB (close to, not under, 16 GB).
  - Uses for us: two residue lanes per sweep at n=24 on 16 GB (the multi-residue idea that was
    RAM-capped), or n=25 on 32 GB.
  - Unverified: the exact sizes of T_BL/T_BB relative to our deferred array (1.36 S), and whether
    two-ended updates cost more per state than ours.
- **Also seen:** `deep.cuh` builds the vector at some depth with dense integer GEMMs (64x64 tiles,
  cuBLAS or tensor cores): GPU-specific. `row6.cuh` is a row engine limited to frontier height 6
  (not six fused updates). Counters are uint16 mod primes below 2^16, with several primes as lanes
  (`core.hpp`).


## Hyperbolic-basis join: stage counts (2026-12-23, `research/hyperbolic_join/hjoin.py`)

A Python port of `fuse.hpp` (`get_prog`, `transform`, `metric_dot`, mod 65521).
`python hjoin.py verify 13` checks it against a brute-force one-defect join for m = 1..13: it matches
on random vectors every time, and the brute-force pair counts equal A005316(m).
`python hjoin.py count 23` gives the stage-table entries.

| m | D | stage entries (all stages) | transform x2 + dot | pairs A005316(m) | pairs / staged |
|---:|---:|---:|---:|---:|---:|
| 11 | 132 | 986 | 2,104 | 1,828 | 0.87 |
| 13 | 429 | 4,065 | 8,559 | 13,820 | 1.6 |
| 17 | 4,862 | 67,742 | 140,346 | 933,458 | 6.7 |
| 19 | 16,796 | 275,050 | 566,896 | 8,152,860 | 14 |
| 21 | 58,786 | 1,114,396 | 2,287,578 | 73,424,650 | 32 |
| 23 | 208,012 | 4,508,142 | 9,224,296 | 678,390,116 | 74 |

- **Stage tables are small.** Each stage has about 1-2.5 D entries. So a class costs O(D m) instead of
  A005316(m) (~3.5^m against D ~ 2^m). Tables for m = 23 build in 17 s in Python.
- **Weighted by pattern counts C(n,k)/2** (the P/reverse(P) halving applies to both methods):

  | n | pair MACs | staged ops | ratio | per-class min (hybrid) |
  |---:|---:|---:|---:|---:|
  | 20 | 2.19e9 | 9.11e8 | 2.4x | 2.5x |
  | 22 | 3.30e10 | 8.28e9 | 4.0x | 4.1x |
  | 24 | 5.09e11 | 7.51e10 | 6.8x | 6.8x |

  The 5.09e11 pair total matches the earlier ~5e11 estimate for n=24. Pairs stay cheaper only for
  k <= 11. Most of the pair cost sits in middle-to-high classes (k=19 is 34% at n=24), where the
  staged transform wins by 14-74x.
- **What it would buy.**
  - Residue join (`--mitm`): ~1.65 rows of a ~13-row run at n=24 (~12%). At equal cost per op it would
    drop to ~0.25 rows, about 10% of the campaign. Our join kernel is AVX2 over packed column batches.
    The transform can be batched the same way (fukashigi's `glue_pack` lays out nc patterns as columns),
    so the 6.8x need not be lost to scalar scatter.
  - Exact join: run one staged join per CRT prime over the exact middle vector, reducing each entry mod
    p while streaming. That is ~36 x ~26 ops per state at n=24, against ~A005316/D x limbs (~13k at
    k=23) for the pair kernel.
  - Not measured in C#.
- **Constraints.** The construction needs p prime (inverses of 2, M0[j], MU[j]; `solve_null` pivots).
  Our 12-bit moduli are only pairwise coprime, so check which are prime, or pick primes. Values of
  M0/MU mod p were nonzero for every j built here (mod 65521).
- **Next step if pursued:** port the transform into `DenseCounter.Mitm.cs` for classes k >= 13 behind a
  switch. Gate on residue equality with the pair join at n = 14..20, then time the n=22 join.


## Staged join in C# (2026-12-23, `StagedJoin.cs`, behind `SAP_MITM_HJOIN`)

- **Built.** `StagedJoin.cs` ports the stage-table construction and evaluation. `JoinClassStaged`
  (DenseCounter.Mitm.cs) gathers 16 occupancy columns per worker, places rows by word rank
  (`word(s) = ~Bits[s]` for G, `word(rot(r))` for H) and runs `Eval16`. The transform is AVX2 in
  32-bit lanes with a Barrett reduction when MaxIn (p-1)^2 < 2^32 (12-bit moduli), and scalar otherwise.
- **Switch.** Off by default. `SAP_MITM_HJOIN=1` turns it on; `=check` also runs the pair join per
  class and throws on a mismatch. `SAP_MITM_HJOIN_MINK` sets the threshold (default 17). Only odd prime
  moduli are covered: 28 of the first 40 12-bit CRT moduli. 4096, 4095 and the other composites keep
  the pair join. `SAP_MITM_JOIN_ONLY=1` skips the sweep and joins the start vector, to time the join
  alone (the residue is then wrong).
- **Verified.** Check mode with every class staged (MINK=1) agrees with the pair join and with OEIS:
  12-bit n = 6..20 (odd n 15, 17, 19), `--adjacent`, 16-bit (65521) and 32-bit (4294967291, scalar
  path), `--cores 1`. Self-tests at 12/16-bit, `--adjacent`, with and without the switch: 15/15 repeated
  12-bit self-tests clean. A full n=20 `--crt --bits 12 --mitm` campaign with the switch on matches
  OEIS (16 of 27 runs used the staged join).
- **Timing (dev box, one residue mod 4093, per class, gather included):**

  | n=22 class | pairs (lists cached in a campaign) | staged (tables rebuilt per modulus) |
  |---|---:|---:|
  | k=15, 85,272 cols | 0.75 s | 0.93 s |
  | k=17, 13,167 cols | 0.65 s | 0.49 s |
  | k=19, 770 cols | 0.36 s (list build 0.19 s) | 0.24 s |
  | k=21, 11 cols | 1.61 s (list build 1.57 s) | 0.19 s |

  - Single run at n=22: join 4.2 s with pairs, 3.0 s staged.
  - Campaigns cache the pair lists (k <= 21), so the per-run saving is smaller. In the n=20 campaign the
    mean join was 0.25 s with pairs and 0.29 s staged (MINK=15).
  - At n <= 22 the join is dominated by gathering values for the classes with many columns (k = 13..17),
    which the staged join does not change.
- **Where it should pay: n=24.** There k=23 has no cached list (it is regenerated by DFS for every run:
  678 M partner pairs), and k=19/21 have 21,252 and 1,012 columns, against 770 and 11 at n=22. Not
  measured: `SAP_MITM_JOIN_ONLY=1 --mitm --mod 4093 --bits 12 24` with and without the switch allocates
  the full n=24 arrays (~11.9 GB).
- **Test box (N100), n=22 join-only, one residue mod 4093, two runs each:** whole join 16.4 / 16.7 s with
  pairs, 11.6 / 12.1 s staged. Without the pair-list builds (cached in a campaign), classes k >= 17 cost
  ~2.8 s with pairs and ~3.2 s staged, so n=22 campaigns gain nothing there either.
- **Test box, n=24 join-only (`SAP_MITM_JOIN_ONLY=1 --mitm --mod 4093 --bits 12 24`, freshly rebooted
  box, peak 8.9 GB):** the whole join took 177.6 s with pairs and 106.8 s staged (0.60x). Both runs give
  the same (join-only) residue.

  | n=24 class | pairs | staged |
  |---|---:|---:|
  | k=17, 173,052 cols | 31.8 s | 25.5 s |
  | k=19, 21,252 cols | 26.0 s | 15.4 s |
  | k=21, 1,012 cols | 13.2 s (list build 4.7 s) | 3.7 s |
  | k=23, 12 cols | 46.0 s (lists regenerated per run) | 1.6 s |

  - In a campaign (pair lists for k <= 21 cached, staged tables rebuilt per modulus, ~2 s) that is
    ~170 s against ~107 s: about 64 s saved per prime-modulus run.
  - Against a ~1,200 s half sweep that is ~4.5% of a run, or ~3% of a campaign (28 of 40 moduli are
    prime): ~25 min of the 13.3 h n=24 campaign.
  - What remains of the join is gathering values for k = 11..17 (~85 s), which is now the larger part.
- **Not done.** Composite moduli (they could go through CRT over their prime factors where each factor
  works), caching the p-independent part of the tables across a campaign, and the exact join.
- **Default since 2026-12-23:** on for n >= 24 (`MitmStagedAutoN`), off below; `SAP_MITM_HJOIN=1`/`0`
  overrides. The automatic switch at n=24 itself was not rerun after the change (same code path as =1).


## GPU probe: one right-update position on the GTX 1660 SUPER (2026-12-23, `research/gpu_probe`)

- **Setup.** ILGPU 1.5.3 (generates PTX itself; only the installed NVIDIA driver is needed, no CUDA
  toolkit). Research hook `SAP_GPU_DUMP=<dir> SAP_GPU_DUMP_ROW=r SAP_GPU_DUMP_P=p` (DenseCounter.GpuDump.cs)
  dumps one real right-update position: tables, block list with escape bases, state before and after,
  and the CPU time of that update. `gpu_probe <dir>` replays it on the GPU and compares.
- **Kernels.** Two per height class: phase 1 runs all NN/swap entries of every block (no conflicts: NN
  targets and swap partners are no-op states, deferred slots are distinct), phase 2 all emits and
  escapes with atomic adds (their targets are deferred slots phase 1 has already consumed, also across
  blocks for escapes). One thread per (block, entry), entry index fastest. Counters stored as uint32
  (4 bytes, for the atomics), reduced lazily mod m.
- **Result, n=21 row 9 (258 M states, nearly all nonzero), mod 4093:** exact match with the CPU (0
  mismatches in value and deferred arrays) at p=6 and p=9.

  | position | CPU, 6 cores, 12-bit AVX2 | GPU kernels |
  |---|---:|---:|
  | p=6 | 52.1 ms | 20.6 ms (2.5x) |
  | p=9 | 48.8 ms | 17.4 ms (2.8x) |

  - Copy bandwidth on the card measured 222-237 GB/s. At ~2-3 GB of traffic per position the kernels
    are within about 2x of that bound; 16-bit storage (CAS-based atomics) would cut the traffic.
  - Upload of the 1.4 GB state takes ~0.13 s (~10.7 GB/s from pageable memory).
- **Memory limits the reach.** 2.4 GB of the 6 GB card is taken by the desktop; free ~3.6 GB. At 12 bits
  n=21 is 0.49 GB, n=22 1.38 GB, n=23 3.90 GB, n=24 11.9 GB. So n <= 22 fits on the card today, n=23 only
  with the display moved to the iGPU (packed 12-bit kernels), n=24 only out of core over PCIe 3 x16.
- **Not done.** Left, straddle and edge (p=1) updates; a whole sweep on the card with a residue check;
  any out-of-core scheme. The right-update positions are block-local per group, so one round trip per
  row could serve all of them; the left positions need their own locality.


## GPU sweep (2026-12-23, `GpuSweep.cs`, `SAP_GPU=1`, experimental)

- **What runs where.** With `SAP_GPU=1` (12-bit store only) every vertex update runs on the GPU through
  ILGPU; the CPU uploads the start vector, gets the arrays back after the sweep (and at row n/2 for odd-n
  mitm), and does the join and the answer. Counters are 16-bit mod m on the card (n=22: ~2 GB of the
  ~3.6 GB free), converted from and to the packed 12-bit store in chunks on the card. Checkpoints are
  not written during a GPU sweep; ladder and research hooks are refused. Codes must fit 32 bits (n <= 23).
- **Kernels, two phases per position.** Phase 1 = NN and swap states, phase 2 = emitters with 16-bit
  atomic adds (compare-and-swap on the 32-bit word); this needs no ordering beyond the invariant the CPU
  passes already rely on.
  - Right half (p < RightWidth, incl. the row edge p = 1): the CPU engine's transition tables
    (`GpuRightTables` flattens `_rt`/`_rk`), one thread per (block, entry).
  - Left half (p > RightWidth): the kind is fixed per block, so per (p, height) the host lists the blocks
    with NN/swap work and those with emitters; one thread per (state, listed block). Targets come from a
    port of `UpdateBlockGeneric` (decode, paren scan, rank tables), with a shortcut when the right-half
    digits are unchanged (code = left lookup + own index).
  - Straddle (p = RightWidth): the generic port over all states.
  - `SAP_GPU_GENERIC=1` / `SAP_GPU_NOLISTS=1` fall back to the generic kernel; `SAP_GPU_PTIME=1` times each position.
- **Verified:** plain runs n = 4..19 mod 4093, mitm n = 18, 19 (odd), adjacent n = 16 (equal to the CPU),
  mod 4096, mod 3, full sweep n = 14, and exact CRT answers n = 18 and n = 20 (all moduli) match OEIS.
- **Timing, dev box (i5-9600K 6 cores vs GTX 1660 SUPER), one residue mod 4093, `--mitm`:**

  | n | CPU total | GPU total | GPU sweep (+ setup/upload, download) | join (CPU) |
  |---|---:|---:|---:|---:|
  | 20 | 4.09 s | 3.04 s | 1.44 s (+0.72, 0.06) | 0.7 s |
  | 21 | 12.79 s | 8.62 s | 4.52 s (+0.80, 0.10) | 3.0 s |
  | 22 | 30.83 s | 20.03 s | 14.46 s (+1.03, 0.23) | 4.0 s |

  - Sweep alone about 1.7x the CPU's. Per position at n=21 (summed over the 10 rows): left 0.19-0.20 s
    (CPU 0.31-0.35), straddle 0.37 s (CPU 0.45), right 0.18-0.25 s (CPU 0.44-0.63).
  - Exact n=20 campaign (27 moduli): 56.1 s against 82.4 s. Each run rebuilds the GPU context and
    kernels (~0.7 s); n=18 is slower on the GPU (14.0 vs 8.6 s) for that reason.
  - Development path: the all-generic kernel was slower than the CPU (n=21 sweep 11.7 s); right tables
    brought it to 6.1 s, block lists for the left half to 4.5 s.
- **Limits and next steps.** n=23 (3.9 GB at 12 bits, more at 16) does not fit next to the desktop's
  2.4 GB; n=24 needs an out-of-core scheme. Open: keep the context across a campaign, a table form for
  the straddle and left positions, 12-bit packed storage on the card.
- **Persistent device state (2026-12-23):** one `GpuSweep` per counter (`DenseCounter._gpu`) serves all runs of a
  campaign; only the modulus and the start vector change per run. Exact campaigns: n=18 14.0 -> 5.8 s (CPU 8.6 s),
  n=20 56.1 -> 55.1 s (CPU 82.4 s). At n=20 the campaign is sweep-bound: 45.6 s of sweeps (1.4-1.7 s per run),
  6.9 s of joins, 1.6 s of transfers, so the saved setup (~0.4 s per run) only shows at small n.
- **Packed 12-bit storage on the card (2026-12-23, `SAP_GPU_PACK=1`): correct, 4x slower, kept off.** Five 12-bit
  fields per 64-bit word (12.8 bits per counter; the CPU's 3-bytes-per-pair layout lets fields straddle words,
  which concurrent writers cannot handle). Every store becomes a 64-bit compare-and-swap, and neighbouring
  threads write neighbouring fields of the same word, so they retry against each other. Verified n = 5..19,
  m = 4096, generic fallback, exact n=18 and n=20. Times: n=21 sweep 19.5 s (16-bit 4.6 s), n=22 58.8 s (14.9 s),
  exact n=20 186.5 s (56.9 s); per position at n=21 every kind got 3.5-5x slower. Memory n=22: 1.58 GB instead
  of 1.97 GB; n=23 would still need ~4.5 GB, more than the ~3.6 GB free, so the saving buys no new size.
  The 16-bit path is unchanged by the refactor (n=21 sweep 4.63 s, exact n=20 56.9 s, within noise).
