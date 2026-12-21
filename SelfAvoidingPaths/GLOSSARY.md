# Glossary

Terms used in this project (counting self-avoiding corner-to-corner rook paths,
OEIS A007764). Each entry points to where the term is explained in depth.
Sources: [README.md](README.md), [ALGORITHM-pseudocode.md](ALGORITHM-pseudocode.md)
(`Pseudo §`), [RESEARCH-BRIEF.md](RESEARCH-BRIEF.md) (`Brief`),
[research/cft_corner/README.md](research/cft_corner/README.md) (`CFT`).

## 1. The problem

| Term | Meaning |
|---|---|
| **A007764** | OEIS sequence: number of self-avoiding rook paths between opposite corners of an n×n grid of vertices (equivalently, paths on the n×n grid graph from corner s to corner t). a(n) is even for n ≥ 2. Known to n = 27; this project computed exactly to n = 24. |
| **Grid graph** | n×n vertices, edges between horizontal/vertical neighbours. Not to be confused with n×n *cells*. |
| **Rook path** | A path that moves one step at a time along grid edges (the "rook" here steps to adjacent vertices only). |
| **Self-avoiding / simple path** | Visits each vertex at most once. A transition that would close a cycle is rejected (Pseudo §3.3 `[()]`). |
| **s, t** | The start and end corners. s = top-left, t = bottom-right (opposite corners). |
| **Opposite vs. adjacent corners** | A007764 joins opposite corners. `--mitm --adjacent` counts adjacent-corner paths instead: OEIS **A271507**. |
| **Known values (`known`)** | OEIS terms for n ≤ 27 built into `Program.cs`, so any run with n ≤ 27 auto-verifies. |
| **λ (lambda)** | Growth constant: a(n) ~ λ^(n²), λ ≈ 1.7445 (ln a(n) ~ n² ln λ). |

## 2. Frontier method (transfer matrix)

| Term | Meaning |
|---|---|
| **Frontier** | The set of grid positions on the boundary between the processed and unprocessed parts of the grid. Width ≈ n. |
| **Frontier-based search / transfer-matrix sweep** | Walk across the grid in a fixed order and keep, for each frontier state, the number of partial paths that reach it. |
| **Frontier state** | How the partial path fragments cross the frontier. Different histories with the same state are merged into one count. |
| **Mate / mate string** | Encoding of a frontier state: for each frontier position, whether a fragment end is there and where its partner is. |
| **Layer** | All states (with counts) after a given number of vertex updates. |
| **Sweep** | One full pass over the grid: n(n−1) vertex updates (n−1 per row). A CRT campaign is many sweeps. |
| **Row boundary** | Point between two rows, where the *deferred* array is empty. Checkpoints, ladder rungs and the mitm cut live here. |
| **SIMPATH** | Knuth's frontier algorithm for simple paths (TAOCP 4A §7.1.4 ex. 225). Basis of the original hash engine. |
| **Hash engine / frontier engine** | The original engine (`FrontierCounter.cs`, `StateStore.cs`): keyed states in sharded hash tables. Default with no flag; supports `--ooc`. |
| **GGCount** | Reference implementation (Iwashita et al., 2013) of the dense method. Our `DenseCounter*.cs` is a C# port. |
| **Iwashita–Kawahara–Minato "direct" form** | Memory-lean variant of SIMPATH used by the hash engine (TCS-TR-A-12-60). |
| **ANCHOR / INTERIOR** | Hash-engine mate markers: an open end whose fragment reaches a terminal; a vertex of degree 2. |
| **LeaveOk** | Hash-engine test that a vertex may leave the frontier (it is interior, or untouched and not a terminal). |
| **Lookahead (`--lookahead W`)** | Hash-engine speed knob skipping pass-through states (zero-suppression rule). |
| **OOC (`--ooc`)** | Out-of-core mode of the hash engine: hash-partitioned spill files on disk. |

## 3. Dense engine

| Term | Meaning |
|---|---|
| **Dense engine** (`--dense`, `--mod`, `--crt`) | Primary engine (`DenseCounter*.cs`). Counts live in a plain array indexed by state rank. No hashing. |
| **Mate string, parenthesis form** | Per position: `.` (no edge crosses), `(` (arc opens, partner to the right), `)` (arc closes, partner to the left). 2 bits each, packed in one `ulong` (hence **n ≤ 32**). |
| **Motzkin path / Motzkin number** | A balanced parenthesis string with dots. Valid states are Motzkin paths with one exception: one unmatched `)`. The Motzkin counts drive the ranking tables. |
| **Free end** | The single unmatched `)`: the open end of the fragment that started at s. The path is complete when it sits at position 0 at the end of the sweep. |
| **Noncrossing** | Arcs never cross, because the grid is planar. This is why states are parenthesis strings. |
| **Root / accept state** | Root: `)` at the leftmost position, all else `.`. Accept: `)` at position 0, all else `.`. |
| **Edge-row states** | The 2^(n−1) states reachable after row 0, each with count 1. Rows 0 and n−1 are handled in closed form (shortcut), unless `SAP_FULL_SWEEP=1`. |
| **Minimal perfect hash / rank / code** | Numbering of all valid states 0…StateCount−1 with no gaps. `Encode(mate) = codeLR[left] + codeR[right]`. |
| **StateCount / dense states** | Size of the main array (about 2.84× larger per n; 5.85 G at n=24). `--dense-info <n>` prints it. Includes some unreachable states (accepted slack). |
| **Left half / right half** | A mate string split at the codec's midpoint: left width wL = n − ⌈n/2⌉, right width wR = ⌈n/2⌉. |
| **Split height** | Parenthesis height at the split point. It selects which right-half block (`RightBlock[h]`) pairs with a left half. |
| **Code block / block** | All states sharing one left half. They are contiguous in the array, with a fixed `Base` and `Size`. |
| **Codec** (`mc`, `wc`) | The ranking/unranking tables. `mc` has width n (main), `wc` width n−1 (deferred). |
| **Deferred array** | Side array of width n−1 holding values in flight between consecutive vertex updates. It makes the update in place (peak RAM ≈ one layer + deferred). |
| **In-place update** | The layer array is transformed one vertex at a time, with no second copy. |
| **Update(p)** | One grid-vertex step on the symbol pair at frontier positions (p, p−1), applied to all states. |
| **Pair cases** | `[..]` unused / new arc; `[.(] [.)]` pass-through strand; `[((]`, `[))]` merge arcs; `[)(]` join two fragments; `[()]` would close a cycle (state dies). |
| **Emit** | Adds a count to the result state of a join/merge, either directly (p == 1) or via the deferred array. |
| **Straddle** | Update position p == wR, where the pair crosses the left/right split. It has dedicated tables and an AVX2 kernel (12-bit). |
| **UpdateBlockRight / Left / Generic** | The per-block kernels for p in the right half, the left half, and the straddling position. |
| **Hoisting (hoisted encodes)** | Moving block-invariant lookups out of the inner loop. Gave about 1.5× (2026-07-25). |
| **NN-before-emitter ordering** | Invariant: the state that consumes a deferred slot must run before the states that emit into it. Breaking it gives silently wrong results from n=8 (Brief, Invariants). |
| **Even-aligned bases** | Block bases rounded up to even, so two 12-bit counters sharing a byte belong to the same block and worker. |
| **Group (lock-free parallelism)** | Left halves grouped by which positions are paren vs `.`. One update never crosses groups, so groups run on separate cores with no locks. Work is handed out from a shared counter, densest first. |
| **Ungrouped positions** | The two positions next to p, free to be any symbol inside a group. |
| **Stress-test race** | The class of bug where a parallel-path change breaks lock-freedom. Guard: repeat the 12-bit CRT selftest about 40× plus a `--cores 1` run. |
| **Instruction-bound** | The 12-bit sweep is limited by instruction count (VTune: Retiring 71%, DRAM 4.9%), not memory bandwidth. The old hash engine was bandwidth-bound. |

## 4. Counters and modular arithmetic

| Term | Meaning |
|---|---|
| **Exact / limb mode** | Counts held as fixed-width multi-limb integers. Only practical for small n. |
| **Modular mode (`--mod m`)** | Counts held mod m. One run gives one **residue**. `m = 2^64`, `2^32` or `max` means free wraparound. |
| **Storage width (`--bits 12/16/32/64`)** | Bits per counter. Narrower means less RAM per run but more CRT runs. |
| **12-bit packed** | 1.5 bytes per state, odd moduli near 4096, chunked past the 2.1 G array-element limit. Fits n=24 in 16 GB (11.1 GB). |
| **Chunked store** | The 12-bit array split into chunks to get past the .NET array length limit. |
| **Residue** | A count mod one modulus. |
| **Modulus list** | Pairwise-coprime moduli: first 2^bits, then odd candidates descending from 2^bits − 1, skipping any not coprime to the earlier ones. |
| **CRT (Chinese Remainder Theorem)** | Combines residues of coprime moduli into one value mod their product. Implemented incrementally, Garner-style. |
| **Garner / mixed-radix digits** | Form in which the CRT result is built. Also used in place per state when building a ladder rung. |
| **CRT campaign (`--crt`)** | A set of sweeps over different moduli whose product exceeds the answer, plus verification runs. |
| **`need` (size estimate)** | Estimated answer size, 2^⌈0.223·n²·log₂10⌉. It only starts the campaign. |
| **Held-out / check moduli** | Extra moduli not used to build the answer. The reconstructed value must reproduce them (≥ ~24 bits' worth). |
| **Self-healing** | If a check fails while the product is still ≤ `healLimit`, the estimate was too small. The failed residue is folded in and the campaign continues. |
| **Single-fault self-repair** | If a check fails past the size bound, a stored residue is corrupt (e.g. RAM bit-flip). The engine reproduces the fault, isolates the bad residue by leave-one-out CRT, and re-runs just that modulus. |
| **Parity check** | Final assertion that the result is even (n ≥ 2). |
| **`--crt-known`** | Checks each residue against the published value and stops once the product exceeds it. Re-derivation, not independent verification. |
| **`--crt-part K/N`, `--crt-merge`, `--crt-plan`, `--crt-runs`** | Splitting a campaign over N machines using one deterministic modulus list, then merging. `--crt-plan <n>` prints the list. Not yet combined with `--mitm`. |
| **State file (`sapcrt_<n>_b<bits>.state`)** | Append-only file of finished `(modulus, residue)` pairs. A campaign resumes from it. |
| **Checkpoint (`sapckpt_*.bin`)** | Within-sweep dump of value + deferred at a row boundary (atomic temp-then-rename, at most once per 10 min, `SAP_CKPT_EVERY_SEC`). |
| **Selftest** (`--selftest`) | Built-in validation against OEIS across modes. |

## 5. Speed-up techniques

| Term | Meaning |
|---|---|
| **Meet in the middle (`--mitm`)** | Sweep only the top half of the rows, then join the middle vector with itself (180° rotation symmetry). Even n: 1.80× at n=22. Odd n = 2m+1 uses a straight cut with two vectors. |
| **Middle vector** | The row-boundary vector at n/2 that the join uses. |
| **Join (J)** | J(s, u) = 1 iff the top arcs and bottom arcs form a single path from free end to free end, with no loop. |
| **Rotation `rot`** | Reverse the positions and swap `(`/`)`. The free end stays the free end. |
| **Occupancy class / mask** | The set of k frontier positions crossed by edges. J depends only on the k-symbol paren pattern within a class. |
| **Open meander** | A pair of noncrossing arc systems that join into one open path. The nonzero entries of J, counted by **A005316**. |
| **A005316** | OEIS open-meander counts. `--meanders <k>` reproduces them (678,390,116 at k=23). |
| **Pair list / partner list** | Precomputed (top pattern, bottom pattern) pairs of open meanders, shared by all occupancy patterns. |
| **Adjacent corners (`--adjacent`)** | Joins the middle vector with itself by vertical flip. Counts NW→SW paths (A271507). |
| **Residue ladder (`--ladder [dir]`)** | Later CRT runs start mid-grid from an exact row vector rebuilt from earlier runs' on-disk dumps. |
| **Rung** | A row k at which residues are dumped and then reconstructed into an exact vector. Up to 3 rungs. |
| **Join order** | Order of the middle rung's files with `--exact-join`: by class, then occupancy pattern, then paren pattern, so the join reads them front to back. |
| **req(k)** | Number of moduli whose product exceeds 2^(0.78·n·(k−1)+2), plus one check. Residues needed to rebuild rung k. |
| **Planner** | Chooses rung rows by a time model of CPU and disk (`--ladder-disk R,W`, `--ladder-gb`). |
| **Prefetch (ladder)** | A background thread prepares the next run's start vector while the current run sweeps. |
| **Horner** | Rebuilds a state's residue from its mixed-radix digits. |
| **Zero-block skipping** | Skipping all-zero blocks. Measured and rejected: ≤ 4% ceiling, no gain. |
| **Fused passes, SIMD gather/scatter, software prefetch, planar 12-bit layout** | Ideas tried and rejected (Brief, *Tried and rejected*). |

## 6. Theory and research notes

| Term | Meaning |
|---|---|
| **Join / connection matrix G** | For k crossing edges, G[a,b] = 1 if gluing patterns a and b gives one path and no loop. It is Catalan((k+1)/2) square. Its rank lower-bounds the state count of any cut-based method. |
| **Temperley–Lieb (TL) algebra, Gram matrix, loop weight δ** | G is the Gram matrix of the TL standard module W(k,1) at δ = 0 (q = i). |
| **Rank rule** | rank of G mod p = number of ±1 walks of length k from height 0 to 1 within [0, 2p−2]. Proved 2026-10-18. CRT moduli near 4096 give full rank, so no quotient saves anything. |
| **Verlinde category Ver_p, tilting module** | Representation-theory tools used in the rank-rule proof. |
| **Smith form** | Diagonal form of G over ℤ, used to see p-adic valuations. |
| **P-recursive / holonomic** | Satisfying a linear recurrence with polynomial coefficients. a(n) provably is not. |
| **CFT corner exponents** | Physics argument (conformal field theory, c = −2) predicting the polynomial prefactor L^g. See below. |
| **c = −2, O(n→0)** | Central charge and loop model of self-avoiding walks in the dense phase. |
| **Cardy–Peschel** | Formula for the corner weight 2h − c/16 of a boundary operator of weight h at a 90° corner. |
| **g (exponent)** | Power in count ~ λ^(L²+bL+c) · L^g. g = 0 for A007764. |
| **`stpaths`** | Counter for arbitrary s–t pairs (`research/cft_corner/stpaths`). Validated against OEIS and brute force. |

## 7. Infrastructure and operations

| Term | Meaning |
|---|---|
| **`sapaths`** | The tool's name (`SelfAvoidingPaths` project). |
| **Dev box** | Main machine: i5-9600K, 6 cores, 16 GB. |
| **Test box / N100** | Remote Windows machine (`ssh testbox`): Intel N100, 4 cores, 16 GB. It ran the n=24 campaign (13.27 h). |
| **WMI launch** | Starting long runs on the test box via `Win32_Process.Create`. `Start-Process` children die with the SSH session. |
| **Fossil** | The VCS used for this project (`CSharp-BDD.fossil`). |
| **VTune** | Intel profiler. Version 2024.2 crashed the dev box twice, so profile on the test box. |
| **`SAP_*` environment variables** | Debug and tuning switches, e.g. `SAP_FULL_SWEEP`, `SAP_ROWBITS`, `SAP_PTIME`, `SAP_MITM_TIMING`, `SAP_MITM_FLY`, `SAP_MITM_BATCH_KB`, `SAP_DEFERRED_CENSUS`, `SAP_CKPT_EVERY_SEC`. |
| **`--maxram <GB>`** | Hash-engine cap: aborts cleanly after a layer if the working set exceeds it. |
| **`--cores <N>`** | Limits parallelism. |

## 8. Abbreviations

| | |
|---|---|
| **CRT** | Chinese Remainder Theorem |
| **OEIS** | On-Line Encyclopedia of Integer Sequences |
| **mitm** | meet in the middle |
| **TL** | Temperley–Lieb |
| **CFT** | conformal field theory |
| **MAC** | multiply-accumulate |
| **OOC** | out of core |
| **SAP** | self-avoiding path (also the prefix of file names and environment variables) |
| **NN / LL / RR / RL** | Case labels in the update code: neither end, left-left, right-right, right-left pairs |
