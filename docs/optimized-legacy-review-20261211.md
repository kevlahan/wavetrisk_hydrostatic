# Optimized legacy review, 11 December 2026

Review of the `codex/optimized-legacy` project at `f4cedca28`. The legacy reference is current main (`3dac99199`). Main's solver, Makefile and climate tests are identical to the earlier comparison baseline `5ca6de1d8`; the four intervening commits change only `post/paraview`.

## Recomputed performance on bbserv

The campaign directory is `/home/kevlahan/wavetrisk-legacy-reference/runs/claude-review.XujYDf/`. Build 57496 compiled both solvers with the qualified toolchain: GCC 13.2.0, MVAPICH 4.0, netlib LAPACK 3.11.0 and NetCDF-Fortran 4.6.1. Flags were `-O2 -g -march=native -ffp-contract=off`. Simple Physics object and linked-library hashes matched the qualification manifest.

| Build | Executable SHA-256 |
|---|---|
| Legacy | `6e447e0eba524f77b34cd777f66c5e1aa4520bd1290b996d5f9c8674aa4889a6` |
| Optimized | `189ebbfde4782b920d1bdd9a2783477746e540dd59c46ee237af1dcb9034ce44` |

Both builds used the 40-step qualification driver from Codex's strong-scaling campaign (`strong-j5-20261210.r60ptV`). The tolerance assertion was widened to accept 0.05 and 0.025, and the driver echoes the effective tolerance. The optimized driver selects `WT_BOUNDARY_CACHE=cached`, `WT_FLUX_969=candidate` and `WT_VELOCITY_SWEEP=single`. The test case was the adaptive `param_J5` J5–J7 climate case from restart 0003, with 30 layers, Simple Physics, fixed dt 103.56320214342861 s and eight remaps.

Each allocation ran legacy, optimized, optimized, legacy. Each rank had one thread on a verified singleton physical core. The 160-task runs used 32 ranks per node on even CPUs 0–62 across bb01–05. The 20-task run used bb06 with interleaved sockets. Times are means over steps of the maximum elapsed step time across ranks, averaged over the two starts per build. The 20-task job 57500 partly overlapped 57498 on separate nodes.

### Mean whole step (ms), steps 21–30 / 31–40

| Tolerance | Tasks | Job | Legacy | Optimized | Time saved | Speedup |
|---|---:|---:|---:|---:|---:|---:|
| 0.05 | 160 | 57497 | 417.22 / 444.61 | 258.07 / 286.60 | 38.1% / 35.5% | 1.62× / 1.55× |
| 0.025 | 160 | 57498 | 645.80 / 657.54 | 422.35 / 430.13 | 34.6% / 34.6% | 1.53× / 1.53× |
| 0.025 | 20 | 57500 | 3027.84 / 3392.69 | 1976.84 / 2166.27 | 34.7% / 36.1% | 1.53× / 1.57× |

| Tolerance 0.025 | Legacy | Optimized |
|---|---:|---:|
| 20→160 strong-scaling efficiency, T20 / (8 × T160) | 58.6% / 64.5% | 58.5% / 63.0% |

At 160 tasks the two starts of each build differed by at most 5 ms. The legacy repeats at 20 differed by 45 / 97 ms. Ordinary and remap means are in each attempt's `summary.json`.

### Numerical checks

Within each job, all four starts produced identical canonical Domain work, rank-state stream, threshold file and compressed checkpoint, for both builds.

- **0.05 at 160:** threshold and checkpoint matched the sealed reference (`018bf58e…`, `9d29cb9c…`).
- **0.025 at 160:** checkpoint matched archived job 57434 (`8cb42948…`).
- **0.025 at 20 vs 160:** the Domain work trajectory was identical. Thresholds and checkpoints differ between rank counts, as previously documented for reduction order.

### Reading

The optimized solver is about 35% faster than main on the 0.025 working case, at both 20 and 160 tasks. Strong-scaling efficiency is unchanged by the optimizations. The 0.025 speedups agree with Codex's latest controls: job 57493 measured 417.69 / 425.44 ms on the same nodes.

Compared with the 57351 control (`c45e71152`, 0.05, 160 tasks: 267.42 / 300.13 ms), the restriction cache contributes about 9 / 14 ms at 0.05. At 0.025 it contributes about 35 ms (Codex job 57468).

## Where the 160-task step goes at tolerance 0.025

This table is from Codex job 57493, whose phase boundaries account for the observer step to within 0.06 ms.

| Phase | ms per step, 21–30 / 31–40 | Share |
|---|---:|---:|
| Four RHS evaluations | 243.38 / 246.26 | 57% |
| Four atmospheric RK transforms | 76.45 / 79.34 | 18% |
| Grid adaptation | 37.07 / 36.45 | 9% |
| Simple Physics | 35.07 / 35.74 | 8% |
| Post-adaptation inverse | 17.72 / 17.67 | 4% |
| RK state and scratch | 7.90 / 9.02 | 2% |
| Soil transform | 5.70 / 5.81 | 1% |
| Step entry/tail | 3.23 / 3.38 | 1% |

At 160 tasks, 21–34% of ranks have no J7 work at this tolerance. Peak/mean local compute is about 2.0. The step therefore follows the heaviest Domain's local work plus the waits it causes.

## Review findings

### Strong scaling

Keep the legacy strong-scaling project closed. Its losses come from giving each rank one indivisible Domain under concentrated refinement. Codex priced the available remedies with replay models and measured data-transfer costs:

- whole-Domain reassignment
- node-local helper ranks
- persistent J7 patch ownership
- column and patch work sharing

Each fell short of its pilot threshold or slowed the step once transfers were charged. The tolerance sweep shows efficiency follows the workload: 72% / 80% at 0.0125 with no repair. `param_J5` cannot use more than 160 ranks. Scaling beyond that requires more Domains (`param_J6` is a different problem, with coarsest level 6 from the PATCH_LEVEL constraint) or the paused blocks architecture. No new evidence meets the reopening conditions recorded for those branches.

### Production integration of the optimized solver

These issues must be resolved before a merge proposal.

1. **The optimized paths are off by default.** `WT_BOUNDARY_CACHE` defaults to `original`. The production climate driver `test/climate/climate.f90` calls neither `configure_flux_exchange` nor `configure_velocity_sweep`. Only the qualification driver selects the optimized paths. A production run on this branch gets the restriction cache, plus the boundary cache if the environment variable is set.
2. **`configure_velocity_sweep` aborts when `WT_VELOCITY_SWEEP` is unset.** Its `single` mode also refuses anything except J5–J7 with `Laplace_divu == 2`. A production default needs a general guard, or a documented restriction with a fallback to the original sweep.
3. **Timing counters are in the production solver.** `rhs_seconds`, `scalar_seconds` and `rhs_calls` sit in `trend_ml` and `cal_scalar_trend`, contrary to the handoff's rule that profiling code stays separate.
4. **The restriction cache (`f4cedca28`) is sound.**
   - It builds per-Domain, per-level index plans on first use in each RHS evaluation and releases them after the last layer.
   - This relies on topology and restriction masks staying fixed within one RHS evaluation, as noted in the source.
   - It preserves traversal and the RT, DG, UP write order.
   - Its lifecycle cost is about 0.06–0.26 ms per step (job 57470).
   - Keeping plans across RHS evaluations until the next adaptation would save at most that amount, so it is not worth pursuing now.

#### Integration changes on `claude/optimized-lto`, qualified in jobs 57508–57510

Not yet committed at the time of writing.

1. **Production climate driver.** `test/climate/climate.f90` now calls `configure_boundary_cache`, `configure_flux_exchange` and `configure_velocity_sweep` before `initialize`. Each is given a preference that is true only in the qualified configuration (`Laplace_divu == 2`, `min_level == 5`, `max_level == 7`). Other configurations keep the original paths. `WT_BOUNDARY_CACHE`, `WT_FLUX_969` and `WT_VELOCITY_SWEEP` still override. Other test drivers are unchanged.
2. **Velocity sweep.** `configure_velocity_sweep` no longer aborts when `WT_VELOCITY_SWEEP` is unset; it selects the original sweep. Its scope check now uses `min_level` and `max_level` instead of the current `level_start` and `level_end`. An explicit `single` request outside the qualified configuration still stops with an error.
3. **Startup messages.** When called with a preference, the boundary and flux configuration print the selected mode on rank 0, as the velocity sweep already did.
4. **Timing counters kept.** `rhs_calls`, `rhs_seconds` and `scalar_seconds` stay in the solver. The sealed verifier (`timing.trajectory`) requires four fields per step record, starting with the RK4 call count, and the cost is about 370 clock reads per step.

**Qualification (campaign `runs/claude-integration.X3BKAN/`).**

- **Build 57508:** compiled the production driver and a 40-step qualification driver. The qualification driver makes the same configuration calls in the same position.
- **Runs 57509 and 57510:** 160 tasks with no `WT_*` variables in the environment. Both run logs reported `boundary exchange mode: cached`, `flux 969 mode: candidate` and `velocity sweep mode: single`.

| Tolerance | Job | ms per step, 21–30 / 31–40 | Numerical result |
|---|---:|---:|---|
| 0.025 | 57509 | 390.98 / 398.34 | Byte-identical to the LTO pilot, checkpoint `8cb42948…` |
| 0.05 | 57510 | 236.02 / 266.09 | Byte-identical to 57497 and to the sealed threshold and checkpoint (`018bf58e…`, `9d29cb9c…`) |

This is also the first LTO run at tolerance 0.05. Against legacy in 57497 (417.22 / 444.61 ms), each is a single start, about 43% / 40% faster.

### Why "no further targets" is premature for 160-task compute

Codex judged each kernel separately against a 5% bar, using replay sensitivity. That method was well calibrated: it gave 9–10 ms for a 25% cut of the restriction routine, about 37 ms when extrapolated to full removal, and the cache measured 35–37 ms. But judging one kernel at a time misses improvements whose single mechanism acts on many kernels at once.

## Proposed optimizations, in priority order

### 1. Link-time optimization build

- **Status:** never tested on the native solver. Compiler options do not appear in the handoff, the source audit or the blocks closeout evidence. Production builds with `-O2 -g -march=native`.
- **Why it might help:** the index helpers `idx`, `idx2`, `ed_idx` and `id_edge` live in `src/domain.f90`. They are called per point from `ops.f90`, `multi_level.f90`, `wavelet.f90` and the climate test module. `Qperp` alone calls `idx` nine times and `get_weights` twice per evaluation. Without LTO, gfortran cannot inline across these files.
- **Coverage:** LTO also covers the transforms and adaptation, without source changes.
- **Upper bound:** Codex's free-removal ceilings for addressing and fixed stencil data were 20.5–21.4 ms in velocity source, gradient and diffusion, and 22.5–23.3 ms including primitive setup. LTO also reaches call overhead outside those scopes.
- **Pilot:**
  - Build `f4cedca28` with `-flto` added to compile and link flags, keeping the prebuilt Simple Physics objects unchanged.
  - Optionally build a second variant with `-O3`.
  - Run one 160-task, 0.025 allocation in counterbalanced order against the `f4cedca28` `-O2` control.
- **Acceptance:** byte-identical results are a project requirement. The candidate must reproduce checkpoint `8cb42948…` and identical Domain, rank-state and threshold records. Floating-point contraction stays off and no fast-math flags are used, so bit identity is expected but must be shown.
- **Stopping point:** adopt the flags if the results are byte-identical and the saving is repeated in both windows and exceeds the observed control spread of about 5 ms. A build that is not byte-identical fails; record the first differing step and field.
- **Note:** this changes the production Makefile and needs approval to merge.

#### Pilot result, jobs 57501 and 57502

The campaign directory is `/home/kevlahan/wavetrisk-legacy-reference/runs/claude-lto.8TIVtM/`.

- **Build 57501:** `f4cedca28` with `-ffp-contract=off -flto=auto` on every solver compile and `-flto=auto -O2 -march=native -ffp-contract=off` at link. The release Makefile's `-O2 -g -march=native` was unchanged. Simple Physics objects and linked libraries matched the qualification manifest. Executable SHA-256 `5c5a35cf2c1f870e2cf40d7c01cfcaba49b729c34d628640b766260abde0e514`.
- **Control:** the `-O2` optimized executable from 57496 (`189ebbfd…`).
- **Timing 57502:** 160 tasks at tolerance 0.025 on bb01–05, with the same pinning as 57498. Order was control, LTO, LTO, control, then LTO, control, control, LTO.

**Numerics:** all eight starts had identical canonical Domain records, rank state, thresholds and compressed checkpoint (`8cb42948…`). The LTO build is byte-identical to the control.

| Mean ms per step, steps 21–30 / 31–40 | Control | LTO | Saved | Reduction |
|---|---:|---:|---:|---:|
| All steps | 420.39 / 428.71 | 394.26 / 401.36 | 26.13 / 27.35 | 6.2% / 6.4% |
| Ordinary | 417.02 / 425.87 | 391.39 / 399.12 | 25.63 / 26.74 | 6.1% / 6.3% |
| Remap | 433.88 / 440.07 | 405.74 / 410.28 | 28.14 / 29.79 | 6.5% / 6.8% |

The two counterbalanced blocks saved 26.52 / 27.53 ms and 25.74 / 27.17 ms. Every LTO start was faster than every control start in both windows. The slowest LTO start took 397.18 / 404.39 ms; the fastest control took 417.42 / 427.31 ms.

The result passes the stopping rule: byte-identical, repeated in both windows, and well above the roughly 5 ms control spread. It also exceeds Codex's 5% bar. Against main at the same count and tolerance (57498), the combined optimized + LTO step is about 39% faster than legacy. That figure comes from separate allocations on the same nodes.

Item 2 should now be re-priced on the LTO build, since LTO may already have captured part of the addressing cost.

#### Branch qualification, jobs 57503 and 57504

The LTO flags are committed as `634d8f75c` on `claude/optimized-lto`, on top of `f4cedca28`. They sit in the release block of `Makefile`: `FFLAGS += -flto=auto` and `LDFLAGS += -flto=auto -O2 -march=native`. Qualification builds also add `FFLAGS += -ffp-contract=off` and `LDFLAGS += -ffp-contract=off` through `flags.mk`.

Build 57503 used the branch `Makefile` directly. Executable SHA-256 `435d6b311b872f7abb26305d3dec2647d4d1ee07d83de017e3302a99cf2c2d1a`. Run 57504 was one 160-task start at tolerance 0.025 on the pilot's placement. All four hashes were identical to the pilot (Domain `24f6866c…`, rank state `91e1caa1…`, thresholds `f5d7d554…`, checkpoint `8cb42948…`). The step took 391.68 / 400.88 ms. The campaign directory is `runs/claude-lto-qual.f3Tkmu/`.

### 2. Index plans across the RHS and transform kernels

- **What:** apply the restriction-cache mechanism to the remaining per-layer index recomputation.
  - `Qperp` neighbor indices and fixed weights.
  - The climate diffusion callback's edge addressing. It calls `id_edge` twice for the same RT/DG/UP triple.
  - The final velocity gradient.
  - The Laplacian loops.
  - The inverse-transform reconstruction stencils.
- **Size:** Codex's replay put free removal of addressing plus fixed stencil data at about 20–23 ms per step, or 5% of the cached control. Item 1 will show how much of this LTO already captures.
- **When:** price this after item 1, using the instruction sampling from Codex's `velocity-stencil` and `primitive` campaigns on the LTO build.
- **Decision needed:** whether the 5% bar applies to each change separately or to one mechanism applied across kernels.

#### Re-pricing on the LTO build, jobs 57505–57507

The campaign directory is `runs/claude-lto-stencil.l8s68j/`.

- **Observer:** Codex's velocity-stencil observer source (`split.tar.gz` from `velocity-stencil.9GZeGu`), unchanged, built with the LTO flags in 57505. The C sampler stayed a non-LTO object, and `sample_tag` survived linking. The LTO binary keeps full line tables. Some `idx` and `get_weights` calls remain out of line (`idx.isra.0`, `get_weights.constprop.0.isra.0`); others are inlined.
- **Timing 57506:** bare, observer, observer, bare at 160 tasks and tolerance 0.025 on bb01–05. The bare runs used the LTO pilot executable.
- **Scoring 57507:** Codex's replay scorer and scenarios, unchanged.

All four starts matched the LTO pilot on Domain records, rank state, thresholds and checkpoint `8cb42948…`. Bare runs took 392.12 / 399.97 and 394.82 / 401.92 ms. The observers took 405.61 / 411.62 and 402.79 / 410.48 ms, about 3% overhead.

| Scenario, whole-step ms saved, 21–30 / 31–40 | `-O2` (57485) | LTO (57506) |
|---|---:|---:|
| Joint addresses, free removal | 14.67 / 14.96 | 8.39 / 8.46 |
| Joint stencil (addresses, fixed `Qperp` weights, pure metric loads), 25% | 5.95 / 6.06 | 3.94 / 3.97 |
| Joint stencil, 50% | 11.25 / 11.64 | 7.06 / 7.21 |
| Joint stencil, free removal | 20.53 / 21.38 | 11.93 / 12.06 |
| Joint stencil plus primitive non-diffusion addresses, free removal | 22.48 / 23.27 | 12.31 / 12.43 |
| `Qperp` addresses and weights, 25% | 1.75 / 1.78 | 2.06 / 2.07 |
| Diffusion-loop addresses, 25% | 1.38 / 1.37 | 1.21 / 1.25 |
| Primitive diffusion addresses, 25% | 0.94 / 0.98 | 0.03 / 0.02 |

Samples in the scored scopes fell by about 15% (385,551 → 326,559 per observer in steps 21–30), consistent with the faster bare step. As a share of scored samples:

- **Primitive diffusion addresses:** 3.7% → 0.1%.
- **Pure edge metric loads:** 3.7% → 0.3%.
- **`Qperp` addresses and weights:** rose from 5.8% to 7.8%, because the code around them got faster.
- **Diffusion-loop addresses:** unchanged at 6.2%.

So LTO removed the duplicate `id_edge` addressing in the step1 diffusion callback that Codex had flagged. It did not remove the `Qperp` or Laplacian indexing.

**Verdict.** On the LTO build, the ceiling for index plans across these kernels is 11.9–12.4 ms, or 3.0–3.1% of the 394 / 401 ms step, even with free removal. A plan that removes half the work would save about 7 ms (1.8%). That is below the 5% bar and only a little above the roughly 5 ms control spread. The restriction cache removed nearly all of its target, so the free-removal ceiling is a fair guide here.

- **What remains:** `Qperp` neighbor indices and weights, and the Laplacian loops' `idx` calls, which mostly go through the out-of-line `idx.isra.0`.
- **Decision:** park item 2 as a standalone pilot. Reopen it only if the 5% bar changes or a cheaper mechanism appears, such as an inlinable interior fast path in `idx`.
- **Caveats:** the attribution rules are Codex's and classify by source line. With inlining, some addressing can land on lines that mix it with arithmetic, which the rules leave unbooked, so the LTO figures may slightly understate what remains. The scenarios are conditional replay estimates.

### 3. Simple Physics column computation, at lower priority

Physics is 35 ms per step. Longwave radiation is 41% of column samples, and 27% fall at unresolved addresses that may be math-library calls. A fivefold package speedup would be needed to reach 5% by itself. The prebuilt, hash-pinned objects and possible changes to math-library results make this costlier to qualify than items 1 and 2.

### 4. Halo-exchange audit (`update_bdry`), desk review on 11 December 2026

Source: `claude/optimized-lto` at `d9decd284`. Evidence: Codex's diffusion campaign `runs/diffuse.iNwW8z/` (tolerance 0.05, 160 tasks), transform campaign `runs/transform.GW6OAn/` and the observer campaigns. No new runs.

**Exchange rounds per step.** With `Laplace_sclr = Laplace_divu = Laplace_rotu = 2` and levels 5–7, each layer of each RHS evaluation issues these rounds:

| Part of the RHS | Sites per level | Rounds per layer |
|---|---|---:|
| Laplacian pre-pass | 977, 971, 972, 974, 975 | 15 |
| Main level loop | 968, 973 | 6 |
| Main level loop, interlevel `dq` pipeline | start and finish, overlapped | 2 |

Over 30 layers and 4 RK stages that gives 2,760 rounds per step, plus four whole-`q` exchanges (967). The transform and adaptation exchanges (901, 904, 802 and the mask collectives) already carry all layers in one round.

**Already no-ops or removed.**

- 970 and 976 return immediately: `q` is marked current after 967, and nothing in `trend_ml` invalidates it.
- 969 was removed by Codex (`WT_FLUX_969=candidate`).
- 803 issues no posts.

**Transport is not the lever.** The exposed wait after the last required send is under 1 ms per step at each of sites 968, 973, 904 and 901. At least 77–82% of wait time at 968 precedes the required send, so the waits come from late producers. The mask preparation and collectives total about 0.1 ms per step at 160 tasks. 802 elision would save 2.5 / 1.9 ms and needs a freshness guard. All of these stay parked.

**What does cost time is the number of rounds.** Codex's paired timing of three-field rounds against two-plus-one rounds, replayed to the whole-step endpoint, priced removing 720 rounds per step (fusing 971/974 and 972/975) at 7.56 / 11.15 ms centrally and 4.77 / 7.14 ms with the higher-cost assumptions. That is about 10–15 µs per removed round on the critical path (7–10 µs with the higher-cost assumptions). The table extrapolates that rate to two candidates Codex did not price:

| Candidate | Rounds removed per step | Central, ms | Higher-cost assumptions, ms |
|---|---:|---:|---:|
| Fuse 968 with 973 | 360 | 3.8 / 5.6 | 2.4 / 3.6 |
| Batch the Laplacian pre-pass over all 30 layers (includes Codex's fusion) | 1,740 | 18.3 / 26.9 | 11.5 / 17.3 |
| Both | 2,100 | 22.1 / 32.5 | 13.9 / 20.8 |

- **Fuse 968 with 973.** Compute rot(vorticity) before publishing the level's fluxes, then exchange both in one round. Each needs only local inputs, so this only reorders independent arithmetic.
- **Batch the Laplacian pre-pass.** The divergence and the two Laplacians depend only on `q`, which is current after 967. Computing them for all layers in each level's pass needs layer-indexed copies of `Laplacian_scalar`, `Laplacian_vector(S_DIVU)`, `divu` and the flux scratch: about 1,000 nodes per Domain at J7 for each of the 30 layers, which is small. The 977 → 974 → 975 chain keeps three dependent rounds per level, so this is the minimum.
- **Batching the main level loop as well** would remove another 960 rounds. It would require layer-indexed `bernoulli`, `exner`, `ke`, `qe` and `vort` scratch and would move the interlevel `dq` pipeline. It is a larger restructuring and is not proposed now.

**Caveats.**

- These numbers are sensitivity estimates. The per-round rate comes from fusing fields at 0.05 and is extrapolated to fusing layers at 0.025.
- Messages become 30 times larger and could change MPI protocol. The changed cache behaviour of the restructured loops is not priced.
- Byte-identity is expected because each element keeps the same arithmetic and inputs, but it must be confirmed.

**Proposed pilot.**

- Implement both changes on `claude/optimized-lto`.
- Require byte-identical results at 0.025 and 0.05.
- Time against `d9decd284` at 160 tasks and 0.025, in counterbalanced blocks as in the LTO pilot.
- Set the gate before timing: keep the change if it saves at least 10 ms per step (about 2.5%) in both windows; otherwise park it with the measured value.

#### Pilot result: kept (campaign `runs/claude-rhs-batch.FCdTjl/`)

**Implementation (uncommitted).** The change is on `claude/optimized-lto`, in `src/multi_level.f90` and `test/climate/climate.f90`.

- `laplacian_prepass` runs the three Laplacian chains (divergence, scalar Laplacians, divergence Laplacian) for all layers at each level, using per-layer scratch. It keeps each chain's native order of operations and storage, so per-RHS exchange rounds fall from 450 to 15.
- `swap_layer` moves each layer's results into the shared fields before that layer's trend evaluation. It uses `move_alloc` and copies nothing.
- `publish_flux_and_rotu` publishes the scalar fluxes and rot(vorticity) in one round (site 968).
- **Default.** The climate driver selects `configure_rhs_batch` only in the qualified configuration. `WT_RHS_BATCH` (`original` or `batched`) overrides it.
- The first build (57511, in `claude-rhs-batch.bOKf8P/`) failed to compile. I cancelled its dependent jobs, fixed the code and resubmitted as 57515.

**Numerical identity.** Each check reported all four records (canonical Domain records, rank-state stream, thresholds file, compressed checkpoint), and each had to match its reference exactly.

- **0.025 (57516):** identical to the LTO pilot.
- **0.05 (57517):** identical to 57497 and the sealed threshold and checkpoint.
- **Timing starts (57518):** all eight identical, controls included.

**Timing (57518).** 160 tasks, tolerance 0.025, bb01–05. Control is the `d9decd284` qualification build from 57508. Order: control, batched, batched, control, then batched, control, control, batched.

| Build | ms per step, 21–30 / 31–40 |
|---|---:|
| Control, mean of 4 | 394.52 / 401.93 |
| Batched, mean of 4 | 345.12 / 352.19 |
| Saved | **49.40 / 49.74 (12.5% / 12.4%)** |

- Block 1 saved 49.22 / 49.68 ms and block 2 saved 49.57 / 49.81 ms.
- The slowest batched start (347.32 / 353.95 ms) was faster than the fastest control (392.27 / 400.68 ms).
- The pre-set gate (at least 10 ms in both windows) is passed.
- **Against the estimate.** The measured saving is larger than the 13.9–32.5 ms range estimated from Codex's per-round cost: the removed rounds cost about 24 µs each on the critical path. The extrapolation therefore underestimated the cost of separate small exchanges in this solver.
- **Cumulative.** Against legacy in 57498 (645.80 / 657.54 ms), the batched build is 46.6% / 46.4% faster. This compares different allocations.
- **Next lead.** Batching the main level loop too (another 960 rounds per step) is now worth reconsidering, given the measured cost per round.

#### Main-loop layer batching: kept (campaign `runs/claude-rhs-layers.pnBz8T/`)

**Implementation (uncommitted).** In `src/multi_level.f90` on `claude/optimized-lto`, `layered_trend` runs the level loop of `trend_ml` for all layers at each level.

- **Per-layer scratch.** Each layer keeps its own `bernoulli`, `ke`, `vort`, `qe`, rot(vorticity), fluxes and Laplacians. `swap_context` swaps them in around each use with `move_alloc`.
- **Shared accumulators.** The pressure and geopotential accumulators stay shared. At each level, each node still sees layers 1 to 30 in order.
- **Rounds per level.** Fluxes and rot(vorticity) for all layers go in one round (site 968). The scalar trends `dq` of all layers go in one start/finish pair.
- **End state.** After the loop the shared fields hold the top layer's values, as before.
- **Effect.** About 580 rounds per step removed.
- **Modes.** `WT_RHS_BATCH=layers` is the preferred default. `batched` selects the previous commit's behaviour.

**Numerical identity.**

- **Tolerance 0.025 (57520):** identical to the LTO pilot.
- **Tolerance 0.05 (57521):** identical to 57497 and the sealed hashes.
- **Timing (57522):** all eight starts identical.

**Timing (57522).** 160 tasks, tolerance 0.025, bb01–05. Control is the `07534b64b` qualification build from 57515. Order: control, layers, layers, control, then layers, control, control, layers.

| Build | ms per step, 21–30 / 31–40 |
|---|---:|
| Control, mean of 4 | 345.36 / 352.05 |
| Layers, mean of 4 | 332.82 / 339.79 |
| Saved | **12.54 / 12.26 (3.6% / 3.5%)** |

- **By block.** The first block saved 11.15 / 11.59 ms and the second 13.94 / 12.94 ms. The slowest layers start (334.25 / 341.54 ms) was faster than the fastest control (341.64 / 349.63 ms).
- **Gate.** The pre-set gate (at least 10 ms in both windows) is passed. The saving is about 21 µs per removed round, consistent with the pre-pass result.
- **Cumulative.** Against legacy in 57498 (645.80 / 657.54 ms), the optimized build is now 48.5% / 48.3% faster. Those were different allocations.
- **What remains.** Every RHS exchange now carries all layers. The transform and adaptation exchanges already did. No round-count lead of this kind remains.

## Merge comparison against current main (campaign `runs/claude-merge.6se4Yc/`)

**Sources.**

- **Legacy:** `main` at `3dac99199`. Since the branch point `7ccbc9089`, `main` changed only post-processing scripts and the production driver's `adapt_dt` default. The solver source and Makefile are unchanged.
- **Optimized:** `claude/optimized-lto` at `f431ffdd2` merged with `main`. The merge is clean, built as a temporary tree `7450c64aa` without changing any branch.
- **Drivers:** both use the 40-step qualification drivers with fixed dt. The optimized driver selects the production defaults and runs with no `WT_*` variables.

**Build 57523.** Legacy `465d2f56…`, without LTO. Optimized `37154686…`, with LTO. The merged production `climate.f90` also compiled.

**Numerical identity.** At each tolerance, every start (legacy and optimized) matched the reference on all four checks: canonical Domain records, rank-state stream, thresholds file and compressed checkpoint.

- **0.025:** checkpoint `8cb42948…`.
- **0.05:** threshold `018bf58e…`, checkpoint `9d29cb9c…`.

**Timing.** 160 tasks on bb01–05; ms per step for steps 21–30 / 31–40.

| Tolerance | Job | Starts | Legacy (main) | Optimized (merged) | Saved |
|---|---:|---|---:|---:|---:|
| 0.025 | 57524 | 4 + 4, two counterbalanced blocks | 643.23 / 655.78 | 332.70 / 339.88 | **48.3% / 48.2%** |
| 0.05 | 57525 | 2 + 2, legacy-optimized-optimized-legacy | 413.67 / 443.60 | 191.29 / 206.01 | **53.8% / 53.6%** |

At 0.025, each block gave 48.3% / 48.2% and 48.3% / 48.1%. The optimized build ran 1.93× as fast as legacy.

The merge needs the user's explicit approval.

### Adaptive timestep (campaign `runs/claude-adapt-dt.DqURII/`)

`main`'s production driver now sets `adapt_dt = .true.`, which the fixed-dt comparison above did not exercise.

**Setup.**

- **Builds (57526):** the same two sources as the merge comparison. In both drivers `adapt_dt = .true.` and the fixed-dt assertion was removed.
- **Acceptance:** there is no sealed reference for adaptive dt, so every start had to match the first legacy start on all four records.
- **Adaptivity confirmed:** dt varied during the runs, from 92.5 to 95.3 s at 0.025 and from 94.7 to 103.6 s at 0.05.

| Tolerance | Job | Starts | Records (all starts identical) | Legacy (main), ms | Optimized (merged), ms | Saved |
|---|---:|---|---|---:|---:|---:|
| 0.025 | 57527 | legacy, optimized, optimized, legacy | checkpoint `003d9706…`, threshold `9125d104…` | 636.25 / 647.17 | 328.76 / 335.84 | 48.3% / 48.1% |
| 0.05 | 57528 | legacy, optimized, optimized, legacy | checkpoint `0cd99870…`, threshold `a74f8561…` | 415.24 / 442.10 | 189.18 / 205.50 | 54.4% / 53.5% |

**Result.** With adaptive timestep, the merged optimized build is byte-identical to legacy from `main` at both tolerances, with the same speedup as with fixed dt. Nothing found here blocks the merge.

## Pre-merge checks: other test cases, production flags and Simple Physics (11 December 2026)

All runs used bbserv, GCC 13.2, MVAPICH 4.0, `param_J5`, 160 tasks on five nodes with single-core pins. Sources were `all/main` (legacy) and the merge tree `7450c64aa` (optimized). Campaign `runs/claude-other-cases.EL6RB5/` (builds 57539 and 57556, runs 57540–57541 and 57557–57559) and `runs/claude-phys-opt.7DpIZF/` (build 57552, runs 57553–57555). The first build attempts (57529, 57534, 57544, 57548) failed on harness errors: parallel `make`, a source archive without `test/drake`, a missing build argument and the kit's pin on the Simple Physics object hashes. Their dependent jobs were cancelled.

### Production compiler flags: results are not byte-identical

Every earlier identity result used `-ffp-contract=off`. The repository Makefile does not set it, and GCC then defaults to `-ffp-contract=fast`, which fuses multiplies and adds. Built with the plain Makefile:

- **Climate J5–J7, 0.025 (job 57540):** legacy and optimized agree on all canonical Domain records (`24f6866c…`) and the rank-state stream (`feb7f81e…`). They differ in thresholds (`7255cafa…` against `f34b5ac4…`) and checkpoint (`bc07a0b1…` against `e67ad5f9…`). Legacy itself differs from its contraction-off checkpoint `8cb42948…`. Step times were 633.1 / 645.6 ms against 323.7 / 327.6 ms.
- **Drake d1 (job 57541):** the initial checkpoint and the step log agree. Later checkpoints differ, although drake does not select any optimized path.

With contraction off the same sources are identical (below), so the code is equivalent. The difference comes from which operations the compiler fuses, which LTO inlining and the restructured loops change. No optimized build can be expected to reproduce legacy's contracted arithmetic bit for bit.

**Decision needed before merging.** Byte identity holds only if production builds disable contraction, in both `main` and the optimized branch. That changes `main`'s production results relative to its current builds. The rough cost of disabling contraction, across different allocations, is a few percent of step time.

**Decision (user, 11 December 2026): add `-ffp-contract=off` to the release flags.** `claude/optimized-lto` now passes it in the `DEBUG=false` block at compile and link, alongside LTO; the Simple Physics package already had it. `main` is not edited; the flag reaches it through the merge.

**Verification, campaign `runs/claude-release-flags.N5zUNt/`.** Build 57560 used the plain Makefile with an empty `flags.mk`; its log shows `-march=native -ffp-contract=off -flto=auto` on compiles and `-ffp-contract=off` at link.

- **Climate 0.025 (job 57561):** matched the sealed reference, checkpoint `8cb42948…`. One start ran at 329.49 / 330.60 ms.
- **Climate 0.05 (job 57562):** matched threshold `018bf58e…` and checkpoint `9d29cb9c…`.
- **Drake d1 (job 57563), production driver:** all seven outputs matched the contraction-off legacy start of job 57557. It ran at 300.8 ms per step on drake's single-rank timer.

Release builds of the optimized branch therefore reproduce the contraction-off legacy results with no extra flags.

### Drake and spherical_harmonics with contraction off

Drake ran three builds: legacy, optimized with its driver unchanged (original paths), and optimized with the drake driver calling the four `configure_*` routines with `prefer=.true.` (cached boundaries, flux 969 skip, single velocity sweep, layer-batched RHS). Every start was compared with the first on all decompressed checkpoints, the step log without its timing column, and the uncompressed VTK archives. Times are drake's per-step `cpu` column, a single rank's elapsed time rather than the maximum across ranks, so they are indicative.

| Case | Job | Starts | Records | Legacy, ms | Optimized, ms | Optimized with paths on, ms |
|---|---:|---|---|---:|---:|---:|
| d1: J7, 6 layers, `tol 1e-2`, 111 steps | 57557 | L, O, On, On, O, L | all 7 outputs identical, checkpoint 0002 `3fabe9d9…` | 327.7 / 323.1 | 303.0 / 303.4 | 273.0 / 271.4 |
| d2: J7, 30 layers, `tol 0`, 28 steps | 57558 | L, O, On, L | all 7 outputs identical | 6018 / 6100 | 5958 | 5839 |

The optimized paths are byte-identical in drake's incompressible, elliptic-solver configuration. In the adaptive case they save about 16% against legacy. In the uniform 30-layer case the saving is 3–4%. The drake driver currently does not select them; enabling them there is a one-line-per-routine change.

spherical_harmonics (job 57559) processed the 0.025 and 0.05 climate checkpoints (`max_level 7`, 30 layers, `level_fill 7`, `N 512`). The spectrum archive `test_spec.tgz` and the filtered stdout were identical between legacy and optimized.

### Remaining targets: load balancing reviewed, Simple Physics build kept

**Load balancing.** Codex's campaigns already priced static and dynamic options at 160 tasks:

- **Whole-Domain reassignment:** with one Domain per rank there is nothing to reassign. At 80 tasks a trained minimax regrouping reduced peak compute but projected a 140–172 ms slower step.
- **Cost-based placement across nodes:** modelled at 46–50 ms slower.
- **Node-local work sharing of step1, the scalar sweep and physics:** at most 1.2 ms.
- **Persistent J7 ownership across RK stages:** saves at most about 15 ms even with free transfers, and several hundred ms are lost once transfers are charged.

Rebalancing after remap needs a decomposition finer than one Domain per rank, which is the blocks architecture. It is not pursued for this merge.

**Simple Physics build.** The physics package Makefile compiled with only `-std=f2003`, that is without optimization, in both legacy and optimized. Item 3 above had assumed the hash-pinned objects. `claude/optimized-lto` now passes `-std=f2003 -O2 -g -march=native -ffp-contract=off` to it (no `-O3`). Gate, set before timing: byte-identical at both tolerances and at least 5 ms saved in both windows.

- **Identity:** 0.025 (job 57553) matched checkpoint `8cb42948…`. 0.05 (job 57554) matched threshold `018bf58e…` and checkpoint `9d29cb9c…`. All eight timing starts were identical.
- **Timing (job 57555), control `f431ffdd2`:** control, phys, phys, control, phys, control, control, phys. Control mean 333.91 / 339.05 ms, physics build 327.00 / 332.97 ms, saving 6.91 / 6.07 ms (about 2%). The first and second blocks of four gave 6.1 / 5.2 and 7.7 / 6.9 ms.

The change passes its gate and is kept. With it, the optimized step is about 327 / 333 ms against legacy's 643 / 656 ms from the merge comparison.

### Single-pass threshold norm: parked (campaign `runs/claude-lnorm.NjWeVV/`)

**Lead.** Every step, `set_thresholds_case` calls `cal_lnorm("2")`, which calls `integrate_tri` 90 times (3 variables × 30 layers). Each call rebuilds the same triangle mask (`pre_levelout`: three field allocations and two interscale sweeps over all levels), traverses all levels for one integrand, does a scalar `MPI_Allreduce`, and frees the mask. Codex measured threshold setting at 11.3 / 11.5 ms per step at 0.05.

**Candidate.** A new `integrate_tri3` builds the mask once and evaluates mass, temperature and velocity in one traversal per layer. Each integral keeps its own accumulator, its accumulation order and its scalar Allreduce, issued in the same sequence, so the result is byte-identical by construction. Drake uses the same path.

**Gate, set before timing:** byte-identical at both tolerances and on drake, and at least 5 ms saved in both windows. After the first timing job, a replicate rule was set before its results: keep only if the replicate alone saves at least 5 ms in both windows.

- **Identity:** build 57564. 0.025 (job 57565) matched checkpoint `8cb42948…`. 0.05 (job 57566) matched threshold `018bf58e…` and checkpoint `9d29cb9c…`. Drake d1 (job 57567) matched all seven outputs of job 57557. All 16 timing starts were identical.
- **Timing against the committed release build (`69b6b64a8`, build 57560), control, candidate, candidate, control, candidate, control, control, candidate:**

| Job | Control, ms | Candidate, ms | Saving, ms | First / second block of four, ms |
|---:|---:|---:|---:|---|
| 57568 | 326.69 / 324.61 | 319.36 / 323.06 | 7.33 / 1.56 | 8.18 / −3.38, 6.48 / 6.49 |
| 57569 (replicate) | 324.65 / 330.81 | 320.76 / 327.05 | 3.89 / 3.76 | 1.75 / 1.49, 6.04 / 6.03 |

In 57568 the first control ran at 307.2 ms in steps 31–40, about 22 ms below the other three controls, with remap steps faster than ordinary ones. In 57569 the first candidate was the slowest start. Across both jobs the saving is about 4–7 ms, roughly 1–2%, and the replicate failed the gate.

**Decision: parked.** The change is reverted from `claude/optimized-lto`. The patch is saved as `runs/claude-lnorm.NjWeVV/threshold-norm.patch` (SHA-256 `6fa3fa28…`). Reopen it if the bar is lowered to a few ms, or bundle it with other adaptation changes into one candidate that clears the gate.

## Phase profile at tolerance 0.025 (campaign `runs/claude-profile.TFAVmA/`)

A private observer build (57574) of the committed release source `69b6b64a8` added `MPI_Wtime` marks that partition each step on every rank into phases. Job 57575 ran bare (release build 57560), observer, observer, bare at 0.025 on 160 tasks. All four starts matched the reference (checkpoint `8cb42948…`). Observer cost was negligible: 320.88 / 328.07 and 322.98 / 330.57 ms observed against 321.54 / 326.05 and 323.90 / 330.60 ms bare. An earlier, abandoned profiling directory `runs/claude-profile.q1hcAz/` (jobs 57570–57573) is not used.

"Endpoint rank" is the rank with the longest step, whose phases sum to the step time; "mean" is the rank mean. Values are ms per step for steps 21–30 / 31–40, as the range over the two observer starts.

| Phase | Endpoint rank | Rank mean | Rank max |
|---|---:|---:|---:|
| RHS, 4 calls | 166–172 / 178–182 | 165 / 168–169 | 188–189 / 195 |
| RK transforms, 4 calls: exchange 904 | 10–13 / 13 | 10 / 11 | 31 / 26–27 |
| RK transforms: compression (exchange 901 plus zeroing) | 11–14 / 13–15 | 11 / 11 | 23 / 23 |
| RK transforms: inverse entry exchanges 802/803 | 8–9 / 8–10 | 8 / 8 | 19–20 / 20 |
| RK transforms: inverse level exchanges | 15–19 / 7–14 | 20 / 20–21 | 42 / 44 |
| RK transforms: local compute (restrict, forward, inverse) | 11–13 / 5–8 | 18 / 21 | — |
| Simple Physics | 8–9 / 4–6 | 12 / 14 | 25–26 / 26–27 |
| Soil transform (mostly exchange 904 after physics) | 24 / 29–31 | 20 / 18–19 | 37 / 37–38 |
| Adaptation: thresholds | 17–20 / 21–23 | 16 / 16 | 31 / 26–28 |
| Adaptation: refine and post-refine | 13 / 10 | 12–13 / 10 | 13 / 10 |
| Adaptation: masks, compression, update | 4–5 / 4–5 | 5–6 / 6 | — |
| Post-adaptation inverse: 802/803 | 4–5 / 4–5 | 5 / 5 | 8 / 8–9 |
| Post-adaptation inverse: local compute | 3 / 1–2 | 4 / 5 | 9 / 9 |
| Post-adaptation inverse: level exchanges | 3–5 / 2–4 | 5 / 5 | 12 / 12 |
| Minimum mass and remap | 7–10 / 13 | 6 / 5 | 19 / 18–19 |

**Transforms and post-adaptation inverse.** Together they occupy about 60–70 ms of the endpoint rank's step, but local computation is only 11–13 / 5–8 ms in the RK transforms and 1–3 ms in the post-adaptation inverse. The rest is exchange time: 904, 901, 802/803 and the level-by-level start/finish pairs. Much of it is waiting for ranks delayed by the RHS and physics imbalance (rank max several times the mean). A 50% cut of all transform computation would be worth at most 3–7 ms before any of it is absorbed by waits, and Codex's replay at 0.05 found that eliding 802 saves 2.5 / 1.9 ms because the wait moves to the next dependency. **No transform or post-inverse pilot is proposed.**

**Soil transform.** Its 18–31 ms is almost entirely its first exchange (904), the first synchronization after Simple Physics. It measures physics load imbalance (rank max 25–27 ms against a mean of 12–14 ms), not soil work: forward and inverse computation take about 0.4 and 1.2 ms.

**Threshold setting** is larger at 0.025 than Codex measured at 0.05: 17–23 ms on the endpoint rank and 16 ms on average. Beyond the 90 mask rebuilds removed by the parked patch, each of the 90 integrals evaluates its integrand four times per cell (once for each corner of the triangle pair). For velocity, that integrand (`u_mag`) gathers three edge velocities and lengths and takes a square root. This is the largest remaining lead: the parked patch combined with a single evaluation per node is a candidate that could clear 5 ms, still byte-identical by construction.

### Threshold setting with per-node evaluation: kept (campaign `runs/claude-threshold-memo.v8N7B1/`)

**Candidate.** The parked single-pass patch, plus a per-node cache in `fdA_tri3`. The L2 integrands depend only on the node, so each node's three values are computed once per layer and reused by every adjacent triangle pair, instead of about four times. Each integral keeps its accumulation order and scalar Allreduce, in the same sequence, so the result is byte-identical by construction.

**Rule, set before any result:** byte-identical at both tolerances and on drake, and a pooled saving of at least 5 ms in both windows over two timing jobs in separate allocations (8 control and 8 candidate starts). Control is the committed release build (`69b6b64a8`, build 57560).

- **Identity:** build 57576. 0.025 (job 57577) matched checkpoint `8cb42948…`. 0.05 (job 57578) matched threshold `018bf58e…` and checkpoint `9d29cb9c…`. Drake d1 (job 57579) matched all seven outputs of job 57557. All 16 timing starts were identical.
- **Timing (control, candidate, candidate, control, candidate, control, control, candidate):**

| Job | Saving, ms | First / second block of four, ms |
|---:|---:|---|
| 57580 | 6.88 / 5.70 | 4.58 / 3.52, 9.19 / 7.89 |
| 57581 | 4.47 / 5.24 | 3.94 / 5.35, 4.98 / 5.13 |
| **Pooled** | **5.67 / 5.47** (control 326.89 / 333.33, candidate 321.22 / 327.86) | |

The candidate passes, narrowly. In both jobs the seventh start, a control, was the slowest control (332–335 / 339–342 ms). In 57581 the last start, a candidate, was also slow. The paired saving is about 5–6 ms, roughly 1.7%.

## Merge comparison repeated with the current branch (campaign `runs/claude-merge2.d0AMSZ/`)

Legacy was `main` at `3dac99199`, unchanged since the first comparison. Optimized was `claude/optimized-lto` at `53e0c50fa` merged with `main` in a scratch tree, `7ecafaa75e4c…`; the merge is clean and `main` was not modified. Build 57582 produced legacy (`175a6e8a…`), optimized (`0f3cf7da…`) and the merged production driver (`133a710d…`), which compiled. Both qualification builds used `-ffp-contract=off`, which legacy receives through `flags.mk` and the optimized tree now sets in its release flags. Optimized Simple Physics objects necessarily differ from the pinned legacy objects.

| Tolerance | Job | Starts | Records (all starts identical) | Legacy, ms | Optimized, ms | Saving | Speedup |
|---|---:|---|---|---:|---:|---:|---:|
| 0.025 | 57583 | L, O, O, L, O, L, L, O | checkpoint `8cb42948…`, threshold stream `f5d7d554…` | 642.56 / 654.16 | 319.17 / 325.81 | 50.3% / 50.2% | 2.01× / 2.01× |
| 0.05 | 57584 | L, O, O, L | threshold `018bf58e…`, checkpoint `9d29cb9c…` | 414.88 / 441.84 | 180.30 / 195.40 | 56.5% / 55.8% | 2.30× / 2.26× |

Against the first comparison (57524/57525: 332.70 / 339.88 and 191.29 / 206.01 ms optimized), the optimized step is 13.5 / 14.1 ms faster at 0.025 and 11.0 / 10.6 ms faster at 0.05. This matches the optimized Simple Physics build and the single-pass threshold norm, given the variation between allocations.

## Adaptive timestep and 20 tasks with the current build (campaign `runs/claude-final.530jhz/`)

These runs close two identity gaps left by the repeated merge comparison: adaptive dt, which `main`'s production driver uses, and a rank count other than 160. They also update the 20→160 strong-scaling figure. Sources are the same as the repeated merge comparison: legacy is `main` at `3dac99199`, optimized is the merge tree `7ecafaa7`. Every start was checked against an earlier reference on Domain records, rank state, thresholds and checkpoint.

- **Build 57585:** legacy (`ff592713…`) and optimized (`d4122dbd…`) with the adaptive-dt drivers from campaign `claude-adapt-dt.DqURII`.
- **20-task run:** reused the fixed-dt binaries from build 57582, on one node with alternating sockets, as in job 57500.

| Case | Job | Starts | Reference matched by every start | Legacy, ms | Optimized, ms | Speedup |
|---|---:|---|---|---:|---:|---:|
| Adaptive dt, 0.025, 160 tasks | 57586 | L, O | 57527: checkpoint `003d9706…`, threshold `9125d104…` | 616.83 / 628.91 | 299.95 / 308.72 | 2.06× / 2.04× |
| Adaptive dt, 0.05, 160 tasks | 57587 | L, O | 57528: checkpoint `0cd99870…`, threshold `a74f8561…` | 414.30 / 433.49 | 179.21 / 194.39 | 2.31× / 2.23× |
| Fixed dt, 0.025, 20 tasks | 57588 | L, O, O, L | 57500: checkpoint `c864681c…`, threshold `205d85c1…` | 3053.39 / 3342.18 | 1886.65 / 2062.39 | 1.62× / 1.62× |

**Identity.** The current build is byte-identical to legacy with adaptive dt at both tolerances and at 20 tasks. It also reproduces the earlier references, so these results come from the same numerical trajectory checked before the Simple Physics and threshold changes. Still untested: runs longer than 40 steps, other test drivers and physics, other toolchains and machines, and production builds of `main` with contraction left on.

**Strong scaling, 20→160 at 0.025.** These are T20 / (8 × T160), with T160 from job 57583 and T20 from job 57588, which were different allocations.

| Build | Efficiency, 21–30 / 31–40 | Earlier (job 57500 at 20, job 57498 at 160) |
|---|---:|---:|
| Legacy | 59.4% / 63.9% | 58.6% / 64.5% |
| Codex `f4cedca28` | — | 58.5% / 63.0% |
| Current optimized | **73.9% / 79.1%** | — |

The speedup over legacy is 1.62× at 20 tasks against 2.01× at 160. Against Codex's version at 20 (1976.84 / 2166.27 ms in job 57500, a different allocation), the current build is only about 5% faster, against about 24% at 160. The difference fits the source of the gains. LTO saves time at any task count. The two layer-batching changes removed per-round exchange costs, which dominate as the number of ranks grows. The optimizations therefore raised strong-scaling efficiency as well as absolute speed. This is a practical figure from one allocation per task count; repeatability across allocations was not measured.

## Production cleanup of the optimized source (campaign `runs/claude-clean.8p3TbX/`)

The branch's source changes against `main` were reviewed for code that production runs do not need. Changes on `claude/optimized-lto`, not yet committed at the time of writing:

- **One switch instead of four.** `configure_solver_paths` in `multi_level.f90` replaces `configure_boundary_cache`, `configure_flux_exchange`, `configure_velocity_sweep` and `configure_rhs_batch` in the drivers. It turns the optimized paths on only for the qualified configuration: J5–J7 with `Laplace_sclr`, `Laplace_divu` and `Laplace_rotu` all equal to 2. It prints one startup line, `Optimized solver paths: on/off`. The `WT_BOUNDARY_CACHE`, `WT_FLUX_969`, `WT_VELOCITY_SWEEP` and `WT_RHS_BATCH` environment overrides are gone.
- **Diagnostics removed.** The boundary-cache and site-969 verify modes, the `flux_stats` counters, and the RHS timing counters (`rhs_seconds`, `scalar_seconds`, `rhs_calls`) with their `MPI_Wtime` calls.
- **Intermediate mode removed.** The `batched` RHS mode (pre-pass only, with a fused 968/973 exchange per layer) is gone, along with `publish_flux_and_rotu`. The optimized RHS is now always the pre-pass plus the layer-batched level loop. The 969 skip is an explicit `exchange_flux` argument of `cal_scalar_trend` rather than a mode, and `basic_operators` is back to its `main` form.
- **Simplified boundary exchange.** The three `update_bdry__start1_*` routines share one posting routine, `post_boundary_exchange`, for both the cached and original paths.
- **Other tidying.** A dead `case ("2")` branch in `cal_lnorm` is gone, and stale comments are corrected. `test/climate/control160/` (Codex's qualification kit, the only user of the removed counters) is removed; it remains in the branch history and on bbserv.

**First retest failed the timing gate.** Build 57589, then runs 57590 (0.025: old/new × 4, alternating), 57591 (0.05) and 57592 (drake d1, which takes the original paths). All three were byte-identical to their references. Before reading any timings the gates were fixed at identity on every start, and at most +3 ms new minus old in each half at 0.025. At 0.025 the cleaned build came out 3.35 / 4.32 ms slower, with the same sign in both counterbalanced blocks. The cause was in the cleanup: the cached finish routines passed `get_boundary_plan(...)` directly as an actual argument, which gfortran can deep-copy as an expression, plan and allocatable components included, on every exchange. Restoring the pointer variable fixed it.

**Corrected retest: passes.** Build 57593 (optimized `ba892f67…`, production driver `8bff9901…`), run 57594, same order and gates.

| Check | Result |
|---|---|
| 0.025, 8 starts (57594) | All identical to the sealed reference: checkpoint `8cb42948…`, threshold `f5d7d554…` |
| 0.05, 4 starts (57591) | All identical: threshold `018bf58e…`, checkpoint `9d29cb9c…` |
| Drake d1, original paths (57592) | All 7 outputs identical to legacy job 57557 |
| Timing at 0.025, old (53e0c50fa merge, build 57582) against new | 318.33 / 324.55 ms against 320.08 / 326.41 ms: +1.75 / +1.36 ms, within the gate |

The 0.05 and drake runs used build 57589. The correction changes only how the cached finish routines refer to the plan, not the arithmetic or the original path. The remaining +1.4–1.8 ms is within the gate but was not shown to be zero; it may come from code layout under LTO. The production driver compiled but was not run. A local macOS release build (gfortran with LTO) also compiled and linked without warnings in the changed files.

## Final review for remaining targets above 5 ms

The review covered every source file in the regular-timestep path against the 0.025 phase profile (job 57575, adjusted for the kept threshold change), Codex's replays and the current source. Files outside that path for the climate case were excluded: checkpoint and VTK I/O, initialization, coarse grid, topography, `lin_solve` and `barotropic_2d` (drake's elliptic solver), and `vert_diffusion`. Values are ms per step on the endpoint rank, steps 21–30 / 31–40.

| Area | Current cost | Evidence on what is recoverable | Verdict |
|---|---:|---|---|
| RHS (`multi_level`, `ops`, `diagnostics`) | 166–182 | Exchanges are batched over layers and the restriction cache is in place. `step1` already uses hand-indexed loops. Codex's replay at 0.025 gave at most 8 ms for a 25% cut of any single kernel and 13 ms for all Laplacians jointly. No repeated computation was found: `cal_surf_press` and the pressure integration change with every RHS. | No pilot without a new mechanism (see traversal below) |
| RK transforms (`wavelet`, `adapt`) | 41–55 exchange, 5–13 compute | Exchange time is mostly waiting for the RHS imbalance. Eliding 802 is worth about 2 ms (Codex). | No pilot |
| Post-adaptation inverse | 10–13 | Compute 1–3. | No pilot |
| Simple Physics (`physics_simple`) | 4–9, mean 12–14, max 25–27 | Imbalance appears as 10–15 ms of waiting in the soil transform's 904 exchange. A fivefold package speedup would be needed for 5% (Codex), and work sharing modelled negative. | No byte-identical pilot; see the numerical note below |
| Threshold setting (`lnorms`, `integrate`) | about 12–18 after the kept change | Remaining: the traversal and 90 Allreduces. | Done |
| Refinement (`refine_patch`, `mask`) | 10–13 | Halving local work saves 3.5 ms; perfect balance at zero redistribution cost saves 6.6 ms (Codex). | Parked |
| Masks, compression, update | 4–5 | Small. | No pilot |
| Minimum mass and remap (`main`, `remap`) | 7–13 | One column loop and one Allreduce per step; local remap work is at most 1.7 ms per step on average (Codex). The rest is waiting. | No pilot |
| Communication (`comm_mpi`, `comm`) | inside the above | Audited; layer batching done; mask Alltoallv preparation 0.1 ms. | No pilot |
| Index helpers (`domain`) | — | At most 12 ms even if removed for free on the LTO build (Codex attribution). | Parked |

**One open lead: per-node indirect calls in the traversal (`domain_ops`).** Every `apply_*` traversal calls its per-node routine through a procedure argument. In the optimized binary, `apply_onescale_to_patch` still makes an indirect call (`callq *%r13`) for each node, so the per-node routines are never inlined into the loops. Only `step1` avoids this with its own loop. A heavy rank makes an estimated 10–20 million such calls per step, so the overhead could be several ms or more. It has not been measured, and the attributions above do not price it. The cheapest test is a single compiler flag, `-fipa-cp-clone`, which lets GCC specialize the traversals for each constant routine. It is one of the passes `-O3` enables, so it needs the user's agreement. Without contraction or fast-math it should not change floating-point results, and the identity checks would verify that. Rewriting the hottest traversals as dedicated loops is the flag-free alternative, at much greater cost.

**Decision (user, 11 December 2026): do not test `-fipa-cp-clone`.** The lead stays parked, unmeasured. Reopen it with a measurement of per-node call overhead, or a flag-free rewrite of the hottest traversals, if further single-rank speed is needed.

**Numerical note, not an optimization: Simple Physics at fine levels.** `physics_simple_step` updates every node on every level, but nothing recomputes wavelets afterwards. The post-adaptation `inverse_wavelet_transform` then rebuilds levels above J5, except FROZEN nodes, from the J5 values plus wavelets computed before physics. Fine-level physics therefore reaches the solution only through the threshold norms, which `cal_lnorm` computes before the inverse. The Held–Suarez path differs: `Euler` calls `WT_after_step` after the physics trend. Adding a transform after Simple Physics, or skipping fine-level physics, would each change results, so this needs the model owner's judgement rather than a byte-identical change.

## Hybrid MPI–OpenMP and intra-node shared memory: not pursued

This is a saved-evidence review; no jobs were run. Sources are Codex's archived legacy OpenMP handoff (`wavetrisk-codex-archive-20261210/legacy-openmp/snapshot/docs/legacy-openmp-handoff.md`) and the persistent J7 ownership section of `optimized-legacy-handoff.md`.

**Faster intra-node transport at 160 ranks.** MVAPICH already carries same-node messages through shared memory, and 32 of the 160 ranks share each node. At 0.025 the 41–55 ms of exchange time in the RK transforms is mostly waiting for slower ranks to finish the RHS, which faster transport does not shorten. Codex measured about 10 µs per receiving visit to complete site 968 (job 57434). Deleting exclusive tail receive waits saved 0.282 ms after rank reselection (56830). A node relay (56650) and a bitwise MPI restriction offload (56633, 885 → 1293 ms) both regressed.

**Hybrid MPI + OpenMP at 320 or 640 cores.** This is a scaling project rather than an optimization of the 160-rank solver.
- The only live hybrid test, threading the restriction before site 968 (56891), was slower: 377.2 ms at one thread, 383.7 ms at two. A two-thread J7 producer build was prepared but never submitted. No 320-core acceptance run exists.
- Against Codex's 312.25 ms planning baseline, the 80% target at 320 cores is 195.16 ms. Halving every rank's inclusive RHS, waits included, gives 234.7 ms (66.5%).
- A broader package with ideal 2× on all named work (RHS ownership, diffusion and gradient producers, RK transforms, Simple Physics, adaptation) still misses by at least 37 ms in each late window, even after erasing every recorded layer wait.
- Within-node persistent J7 ownership saves about 15 ms at 160 only with free transfers. With calibrated transfer costs, the model is 60–580 ms slower.
- Codex's cross-project decision names a two-rank shared Domain layout as the only candidate worth screening. It estimates 3–5 engineer-weeks to a go/no-go screen and 10–18 weeks to a complete comparison if the screen passes.

Against the current optimized solver (319.17 / 325.81 ms at 0.025), 80% at 320 cores requires about 199.5 / 203.6 ms. Codex's budget leaves about 39 ms above perfect halving for everything that does not scale plus all new synchronization. No measured result shows that this budget can be met. Threaded reductions would also need a fixed summation order to stay byte-identical.

**Decision.** Not pursued within the legacy optimization project. Reopen only as a separate scaling project that starts from Codex's shared-layout screen, with fresh optimized 160-rank controls as the reference.

### Parked, unchanged

The following stay closed unless new evidence meets their reopening conditions:

- combined Laplacian exchanges
- skipping exchange 802
- adjacent-layer RHS scheduling
- refinement and plan-cache changes
- node-local work sharing
- persistent J7 ownership
- whole-Domain reassignment at 160

## Production drivers on the merge candidate

**Merge candidate.** Branch `claude/wavetrisk-2.6` (worktree `/Users/kevlahan/wavetrisk-2.6`): `b8874338d` (solver; `src/`, `Makefile` and `test/` equal to the tested merge tree `54b7f85a`, apart from one comment) and the docs commit. Fast-forward from `all/main` `3dac99199`.

**Gap.** Every earlier climate check used the qualification driver, which stops if a save occurs inside its 40-step window. A save during a production run (`write_checkpoint` → `dump_adapt_mpi` → `restart`, then `write_and_export`) had not run on the final tree, and the production drivers of `drake` and `spherical_harmonics` had not been run since the cleanup.

**Gate, set before the runs.** Each case runs legacy (`main`) and 2.6 from their own unmodified drivers, built with `-ffp-contract=off`. Pass: both runs finish and every output file is byte-identical; climate and drake each cross at least two in-run saves. No timing gate.

Campaign `runs/claude-prod.YAY64H/`, 160 tasks on five nodes:

| Case | Build / run | Input | Result |
|---|---|---|---|
| climate, adaptive dt | 57595 / 57596 | fixture checkpoint 3 (day 0.30086), `tol 0.05`, `dt_write 0.01`, `time_end 0.325` | 21 steps, saves at days 0.31 and 0.32, 3 restarts. Checkpoints 0004–0005, VTK 0003–0005 and the step log identical |
| drake, `PARAM=param_J6` | 57597 / 57598 | default `test_case.in` (J8, 6 layers, `tol 2e-2`), `dt_write 0.01`, `time_end 0.025` | 278 steps, checkpoints 0000–0002, VTK 0000–0002 and the step log identical |
| spherical_harmonics | 57601 / 57602 | `cp_0025`, `cp_0050` as job 57559 | Spectra archive and filtered stdout identical, and equal to job 57559 |

**Result: pass.** Climate stdout differs only by 2.6's `Optimized solver paths: on`; the harness compared raw stdout and marked job 57596 failed on that line, which was reviewed and is intended. Build 57599 failed on a harness error (the `shtools` and `fftw` modules were not loaded); its run 57600 was cancelled and the corrected build was 57601.

## `mode_split` and the elliptic solver (11 December 2026)

**Gap.** `mode_split = .true.` is the standard production setting for `drake`, but its driver default is `.false.`, so no check of 2.6 had run the barotropic–baroclinic split or its elliptic solver. Builds on fir reported `-Wtrampolines` warnings in that solver.

### Trampolines: `main` crashed in every `mode_split` run (campaign `runs/claude-modesplit.4MeDu2/`)

Four internal procedures that use host variables are passed to `apply_onescale_to_patch`: `cal_jacobi` and `cal_res` (`lin_solve.f90`), and `complete_elliptic_lo` and `cal_elliptic_lo_diag` (`barotropic_2d.f90`). gfortran builds a trampoline on the stack for each. Linux builds link with `-z noexecstack` (since `8339f14ec`), so the first call stops the run with SIGSEGV. macOS GCC uses heap trampolines and does not show the fault. With LTO the warning appears at the link step, and the Makefile passes `-Wno-trampolines`, so local builds were silent.

Drake, `PARAM=param_J6`, `mode_split = .true.`, 160 tasks, `dt_write 0.01`, `time_end 0.025` (15 steps, 3 saves, 3 restarts):

| Job | Build | Result |
|---|---|---|
| 57604 A | `main` `1ba5ab7df`, normal link | SIGSEGV on all ranks |
| 57604 B | `main`, executable stack | completes |
| 57604 C | legacy `3dac99199`, executable stack | completes; all 7 outputs identical to B |
| 57608 / 57609 D | fix, normal link (`GNU_STACK RW`) | all 7 outputs identical to C |

The fix makes the four routines module procedures that read their operands through private module pointers, set before each traversal and nullified after it; the arithmetic is unchanged. A scan of every test case with `-Wtrampolines` at compile and link (57606 on `main`, 57607 on the fix; 57605 was cancelled because the link flag was missing) also found four in the `spherical_harmonics` driver (`define_data_*`). Their shared variables moved into that test case's module; the scan of 57610 found none, and 57611 reproduced the spectra and stdout of 57559. `tke1d` did not build on `main` (a 148-character line truncated `tau_mu` to `tau`); fixed separately.

Commits on `main`: `8eab3d542` (trampolines), `c995ff25d` (`tke1d`).

### Profile of the solver (campaign `runs/claude-msprof.YHFLzW/`)

Diagnostic build only: `MPI_Wtime` timers around the solver routines and the step, written per rank. Drake J6–J8, `mode_split = .true.`, 160 tasks, 30 steps without saves; mean over steps 6–30 of the per-step maximum over ranks. The rank that set the step time showed the same solver times as the maximum over ranks.

| ms per step | 57613, `c995ff25d` | 57619, `a852cc03c` |
|---|---|---|
| Whole step | 539.7 | 495.4 |
| Elliptic solve | 167.8 | 129.8 |
| Operator application (137 calls) | 79.9 | 77.4 |
| Coarse BiCGSTAB at J6 (6 calls, about 4 iterations each) | 77.3 | 56.9 |
| Dot products (108 calls) | 30.5 | 9.1 |
| Jacobi iterations (56 calls) | 58.6 | 41.5 |
| Diagonal (56 calls, then 2) | 11.8 | 0.4 |
| Residuals (27 calls) | 20.8 | 20.1 |
| Rest of the barotropic step | 22.9 | 19.5 |

Rows overlap: the operator runs inside the Jacobi, residual and BiCGSTAB rows. Every call count is equal in the two profiles. The step totals come from separate allocations and include their variation; the solver rows are the reliable comparison. The coarse solve has about 250 nodes per rank at J6 and is latency-bound.

### Two changes, each byte-identical

Gates, set before each run: all 7 outputs of the 15-step run identical to 57604 C; runs in the order `main`, change, change, `main` in one allocation; adopt if both pairs gain.

| Commit | Change | Identity | Paired runs (ms) | Gain |
|---|---|---|---|---|
| `e84bd2e61` | Compute the Jacobi diagonal once per scale per solve: it depends on topography, the previous free surface and geometry only | 57615: identical | 530.6, 514.0, 525.1, 532.1 | 17 and 7 ms, mean 12 |
| `a852cc03c` | Drop the exchanges in `dot_product_ff`; exchange the initial BiCGSTAB residual once. A single-level exchange never marks a field current, so each repeated exchange communicated | 57617: identical | 528.0, 498.8, 509.6, 515.6 | 29 and 6 ms, mean 18 |

For `a852cc03c` a diagnostic build also exchanged a copy of each dot-product operand and stopped on any changed value: 3,400 checks per rank, none changed, outputs identical. Single allocations each: practical comparisons, not repeatability across allocations. Together the profile shows the solve 38 ms shorter.

### Parked: the operator's input exchange

`elliptic_lo` exchanges its input first. About 65–70 of its 137 calls per step receive an input that is already current: `Lu(s)` and `Lu(p)` in BiCGSTAB, the initial residual after the exchange of `u`, and the first Jacobi iteration after `lc`. At about 0.1 ms per exchange (21 ms saved for 216 exchanges in the dot products) the saving is 6–7 ms per step, about 1.3%, below the pair-to-pair spread above. It would change the operator's contract across `barotropic_2d.f90` and `lin_solve.f90`. Reopen if exchanges become relatively more expensive (for example at higher task counts) or if the solver is restructured. Further reductions of the coarse solve change its iterations and therefore its results.

## Original solver paths removed; restart crash fixed (11 December 2026, campaign `runs/claude-rmpaths.sxPZky/`)

**Decision (user).** Keep only the optimized solver in `main`. `configure_solver_paths` had enabled the layer-batched RHS and the cached boundary routes only for J5–J7 with all horizontal Laplacians of order 2 (called by the `climate` driver only); every other configuration took the original paths. The original paths, `configure_solver_paths` and the uncached boundary routes are removed. The batched RHS now branches on each Laplacian order (0, 1, 2): the order-2 assumption was the part of the gate that protected correctness. `cal_divu_ml` stays public because the `spherical_harmonics` driver calls it. The `climate` driver is again identical to legacy `3dac99199`.

**Defect found by the checks.** `fit_scratch` (`multi_level.f90`) allocated the per-Domain array of each batched-RHS scratch field once, at its first use. A restart calls `distribute_grid`, which rebalances Domains by the checkpointed load, and a rank that gained a Domain read past the array in the next RHS (SIGSEGV in `fit_scratch` under `laplacian_prepass`). The array is now reallocated when the Domain count changes. Every earlier check had one Domain per rank (160 tasks on the 160 Domains of `param_J5`), or no restart (the 20-task timing windows), so none exercised it. A `DEBUG=check` build (57634) stopped first at an older bound violation in `barotropic_correction` (`q` declared `1:zlevels`, read at `zlevels+1`, `barotropic_2d.f90:92`); it is also in legacy and was left unchanged.

Gates, set before the runs: all outputs byte-identical (stdout too where a reference digest exists); a rebalancing claim requires a diagnostic print showing ranks whose Domain count changed at a restart. All runs go through saves and restarts.

| Job | Case | Result |
|---|---|---|
| 57623 | All builds; every test case compiled (`spherical_harmonics` in 57628 with its modules) | No warnings |
| 57624 | `climate` J5–J7, 160 tasks, 21 steps, 2 saves, 3 restarts, vs legacy 57596 | Identical, outputs and stdout |
| 57624 | `climate` with `Laplace_sclr = Laplace_divu = Laplace_rotu = 1`, legacy vs new | Identical, outputs and stdout |
| 57629 | `spherical_harmonics` | Spectra `0228a5f5`, stdout `80e79c8b`, as 57559 |
| 57630 | `drake` J6–J8 vs legacy 57598; then `mode_split` | J6–J8 identical; `mode_split` SIGSEGV after the first restart |
| 57636 (fix) | `drake` J6–J8 vs 57598; `mode_split` vs 57604 C; uniform J7 legacy vs new | All identical; `mode_split` print: 155 of 160 ranks changed Domain count |
| 57638 (fix) | `climate` J5–J7, 20 tasks (8 Domains per rank), legacy / `main` `f49839e2f` / fix | Fix identical to legacy; 10 ranks changed count. `main` SIGSEGV in `fit_scratch` after the second restart |
| 57641 (fix) | `climate` uniform J7 (`param_J7`, 640 Domains), 160 tasks, fresh start, 23 steps, 3 restarts | Fix identical to legacy; 87 ranks changed count. `main` outputs identical (stdout differs only by its `Optimized solver paths: off` line; `main` used the original paths there) |

Harness corrections (no solver change): 57620 (Laplace imports missing in the order-1 edit), 57625 (saved references have no stdout digest), 57631 (`DEBUG=true` is not a Makefile option), 57640 (fixture `grids` holds only `HR95JT_WT_004`; J7 needs the full set). 57626 failed on the removed `cal_divu_ml`, restored in 57628. The 160-task `climate` and `spherical_harmonics` checks ran before the fix; the fix acts only when a rank's Domain count changes, which does not happen there.

**Exposure of earlier `main`.** From the batched RHS on `main` until `9da9afda5`, adaptive J5–J7 runs with fewer tasks than Domains could crash at a restart. Uniform J7 and 160-task J5–J7 were safe.

**Laplacians of order 0** (57642 build, 57643 run, `main` `9da9afda5` vs legacy, `Laplace_sclr = Laplace_divu = Laplace_rotu = 0` set in the `climate` driver; both logs print it): `climate` J5–J7, 22 steps, 2 saves, 3 restarts, at 160 and at 20 tasks. All 6 outputs and stdout identical at both counts.

**Not verified.** Adaptive `param_J7` with `max_level` above 7.

**Testing rule (user, recorded).** Validation includes runs with fewer tasks than Domains through at least one restart.

Commits on `main` (pushed to Bitbucket and GitHub; local `main` and fir updated): `6354a5840` (removal and fix), `9da9afda5` (manual and 2.6 notes).

## Production configuration on fir (11 December 2026)

**Question (user).** Is current `main` ready for the J5J7Z30 production run on fir (`/scratch/kevlahan/J5J7Z30_tol_5e-2`): `climate` J5–J7, Simple Physics, 30 layers, `tol 5e-2`, fresh start, 160 tasks on one node, through `climate_chain.sh`? With 160 Domains on 160 tasks every rank holds one Domain, so the restart defect fixed in `6354a5840` could not occur in this configuration.

**Gaps closed.** Fir's toolchain (GCC 12.3, Open MPI 4.1.5, `StdEnv/2023`); the user's production executable; memory of the layer-batched RHS at 30 layers under the chain's `--mem` request.

Gates, set before the run: every output and stdout byte-identical to legacy, at least 2 saves and 2 restarts; total memory within the 40G request then in the chain script.

Interactive allocation 10095513 (node fc30669; batch partitions cannot target the interactive partition and `cc-debug` is refused for the account, so `salloc` from the login node). Builds of legacy `3dac99199` and `main` `82b2dcd87` with contraction off, `make -j1`, physics dependencies prepared first. The user's `climateJ5` was built from `9da9afda5` (same code). Production `climate.in` with `dt_write 0.01`, `time_end 0.025`, `resume -1`, `--cpu-bind=cores`.

| Run | Steps / saves / restarts | Versus legacy | Total memory (sum of per-rank peaks) | Highest rank |
|---|---|---|---|---|
| Legacy | 23 / 3 / 3 | — | 27.4 GB | 1.56 GB |
| `main` | 23 / 3 / 3 | 7 outputs and stdout identical | 30.5 GB | 1.64 GB |
| Production `climateJ5` | 23 / 3 / 3 | 7 outputs and stdout identical | 30.4 GB | 1.59 GB |

The batched RHS adds about 11% memory here. The window covers 0.025 days from rest; memory later in the run, as the adaptive grid fills, was not measured. Fir bills `MAX_TRES` (1000 per core or per 4 GB), so a 160-core job may request up to 640 GB at no extra fair-share cost.

Harness failures, each within a minute of allocation: 10095374 (`make -j8`; the Makefile has no module dependencies), 10095423 (physics `Makefile.inc` not generated). Batch job 10095074 was cancelled while pending.

**Production setup changes (user approved).** `climate_chain.sh`: `--mem` 40G → 160G; the successor name `climate_fir_nibi.sh`, which did not exist, → `climate_chain.sh` (the chain would otherwise have stopped after its first 12-hour job). Chain submitted as fir job 10096583. The check folder was deleted afterwards.

## 30-day run: stale RHS scratch after in-run restarts (12–14 December 2026, campaign `runs/claude-rmpaths.sxPZky/`)

**Question.** Does `main` stay byte-identical to legacy over a long production run with many in-run restarts? The earlier checks covered at most about 25 steps and 3 restarts.

**Run.** Production J5J7Z30 `climate.in` (fir copy: J5–J7, Simple Physics, 30 layers, `tol 5e-2`), fresh start, `dt_write 3`, `time_end 30`, `CP_EVERY 1` (checkpoint, rebalance and restart within the run every 3 days). 160 tasks, 5 bb nodes per run, pinned. Legacy `3dac99199` and `main` `9da9afda5`, contraction off (build 57649; legacy 57650, `main` 57651). Comparison 57652 checked each checkpoint pair as soon as both were final. Gate, set before the run: every checkpoint identical.

**Result: FAIL.** Checkpoints 0–8 (days 0–24) were identical; checkpoint 9 (day 27) differed. The step logs agree through 23,445 steps and 8 in-run restarts, and first differ 65 steps after the restart from the identical checkpoint 8: at 24.0673 days legacy has 640,497 active degrees of freedom and `main` 640,520. Bb13 attempts 57646–57648 (128 tasks, overlapping steps) failed on pinning or were too slow and were cancelled before this run.

**Diagnosis.**

| Jobs | Test | Result |
|---|---|---|
| 57653 | Legacy and `main`, each restarted in a fresh process from checkpoint 8, 127 steps | Both identical to legacy's in-run restart; both differ from `main`'s from step 65 |
| 57657–57659 | From checkpoint 7 in a fresh process, through the in-run restart at day 24 (3,094 steps): unchanged `main`, and `main-free` (frees the per-layer scratch in `deallocate_structures`) | `main` reproduces the divergence at 24.0673 days exactly; `main-free` identical to legacy |
| 57660 / 57661 | `main-free`, full 30 days (29,342 steps, 11 saves and restarts) vs saved legacy | All 11 checkpoints and all 29,375 step, save and restart lines identical. **PASS** |

57654 failed to compile: the diagnostic patch placed the call before the routine's declarations. Corrected in 57657.

**Cause.** The batched RHS keeps per-layer scratch fields (`layer_flux`, `layer_lap`, `layer_lapdivu`, `layer_divu`, `layer_rotu`, `layer_bern`, `layer_ke`, `layer_vort`, `layer_qe`) as module arrays for the life of the process. `fit_scratch` reallocates and zeroes a field only when its size changes. After an in-run restart, a field that comes back at the same size keeps its pre-restart values, and some slots are read before being rewritten; legacy's fields are created afresh. The divergence is deterministic. A fresh-process restart starts clean, which is why the short checks and the drake and climate restart checks passed. The 6354a5840 fix (resize on Domain-count change) did not cover it.

**Fix: `5050b401a`** ("Free the batched right-hand side's per-layer scratch at a restart"). A public `free_layer_scratch` in `multi_level.f90`, called at the end of `deallocate_structures` in `main.f90`; the same change as `main-free`, plus a comment. Checks of the committed source (fix4 source, 14 December), all byte-identical to legacy, outputs and stdout:

| Jobs | Check | Result |
|---|---|---|
| 57750 / 57751 | `climate` J5–J7, default Laplacians, 160 and 20 tasks, 2 saves, 3 restarts | Identical |
| 57752 / 57753 | `climate` J5–J7, Laplacians of order 0, 160 and 20 tasks | Identical |
| 57748 / 57749 | `drake` J6–J8 vs 57598; `mode_split` vs 57604 C; uniform J7 | Identical (drake stdout compared only for uniform J7, as before) |
| 57755 / 57756 | `spherical_harmonics` | Spectra `0228a5f5`, stdout `80e79c8b` |
| 57754 | Compile every test case | All compile; `spherical_harmonics` needs SHTOOLS and is built separately (57755), as in 57623 |

Not rerun on the final tree: `climate` with Laplacians of order 1 and `climate` uniform J7. The change only frees storage at a restart, and the 30-day run covers the production configuration.

**Exposure.** All `main` builds with the batched RHS before `5050b401a`, in runs with in-run restarts. The fir production chain (job 10096583 onward, binary from `9da9afda5`, restart at every save) is affected: at day 303 on 14 December, after about 65 restarts, it is stable but not bit-reproducible against legacy. The stale values are earlier values of the same fields, read once before being rewritten, so the effect is a small transient perturbation that the flow then amplifies like round-off. Climate statistics are not expected to change materially; this was not measured. The user will rebuild `climateJ5` from `5050b401a` for the next job boundary rather than restart the run.

**Testing rule, extended.** Short restart checks in a fresh process cannot detect state that survives an in-run restart. Long runs with several in-run restarts, compared checkpoint by checkpoint, are needed.

Commits on `main` (pushed to Bitbucket and GitHub; the user's local `main` checkout not updated): `5050b401a` (fix), `fd99e16cd` (2.6 notes).
