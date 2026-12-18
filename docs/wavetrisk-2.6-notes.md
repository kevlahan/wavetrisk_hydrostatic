# WAVETRISK 2.6 release notes

WAVETRISK 2.6 speeds up the regular timestep of the native Domain solver and the elliptic solver used by `mode_split`, and fixes a crash in every `mode_split` run on Linux. Results are unchanged: every output is byte-identical to WAVETRISK 2.5 when both are built with floating-point contraction disabled, as release builds now are.

## Summary

| Mean regular timestep, 160 MPI tasks | 2.5 | 2.6 | Speedup |
|---|---:|---:|---:|
| Climate J5–J7, tolerance 0.025 | 643 / 654 ms | 319 / 326 ms | 2.0× |
| Climate J5–J7, tolerance 0.05 | 415 / 442 ms | 180 / 195 ms | 2.3× |

The test case is the adaptive `climate` case compiled with `PARAM=param_J5` (`max_level = 7`): Simple Physics, 30 layers, restarting from a checkpoint. It runs 40 steps with a vertical remap every 5 steps. Each entry averages, over steps 21–30 / 31–40, the step time of the slowest rank.

Strong-scaling efficiency from 20 to 160 tasks at tolerance 0.025 rose from 59 / 64% to 74 / 79%. The changes that remove communication rounds matter more as the number of ranks grows. At 20 tasks the speedup is 1.6×.

With `mode_split = .true.` (`drake` J6–J8, 6 layers, 160 tasks) the elliptic solve takes 130 ms per step instead of 168 ms, and the step about 495 ms instead of about 540 ms.

## Changes

### Boundary exchange and RHS

These changes apply to every test case and configuration. Earlier 2.6 builds used them only for J5–J7 with all horizontal Laplacians of order 2, selected by a `configure_solver_paths` call in the `climate` driver; that routine and the original paths have been removed.

- **Cached boundary routes** (`comm_mpi.f90`). `update_bdry` builds each level interval's send and receive lists once and reuses them until the communication structure changes after grid adaptation. They were previously recomputed on every exchange.
- **Layer-batched RHS** (`multi_level.f90`). `trend_ml` evaluates the Laplacian pre-pass (velocity divergence, Laplacian of the scalars and of the divergence) and the main fine-to-coarse level loop for all layers together. Each level then exchanges every layer in one communication round instead of one round per layer. The scalar fluxes and rot(vorticity) are exchanged together, and the second flux exchange before the scalar trend is skipped because the fluxes are already current. The arithmetic, and its order within each layer, are unchanged: each layer keeps its own scratch fields, which are swapped into the shared fields around each use. Horizontal Laplacians of order 0, 1 and 2 are supported.
- **Single velocity-source sweep** (`multi_level.f90`). The parent velocity source is computed once per parent patch rather than once for each missing child.

### Always on

- **Flux restriction plans** (`multi_level.f90`). The indices used by `cpt_or_restr_flux` are computed once per Domain and level in each RHS evaluation and reused for all layers. Grid topology and restriction masks do not change during an RHS evaluation.
- **Threshold norms in one pass** (`integrate.f90`, `lnorms.f90`). The area-integrated L2 norms used to set the adaptive thresholds are computed for all layers and variables in one traversal by the new `integrate_tri3`. It builds the triangle mask once rather than 90 times per step and evaluates each integrand once per node rather than once per adjacent triangle. Each integral keeps its own summation order and global sum, so the norms are unchanged bit for bit.

### Elliptic solver (`mode_split`)

Always on; used by `Full_Multigrid` and `Scheduled_Relaxation_Jacobi` in `lin_solve.f90`.

- **Diagonal computed once per solve.** The diagonal of the elliptic operator depends only on the topography, the previous free surface and the geometry, which do not change during a solve. `Jacobi_iteration` recomputed it and exchanged its boundaries on every iteration. It is now computed and exchanged once per scale, the first time that scale is smoothed, and kept until the solve ends.
- **No exchanges in the dot products.** `dot_product_ff` exchanged the boundaries of both operands, and an exchange of a single scale always communicates. Every operand in `bicgstab` is already current: `lc` exchanges its result, and the operator results are exchanged after each application. `bicgstab` now exchanges its initial residual once, and `dot_product_ff` no longer exchanges.

### Fixes

- **`mode_split` crashed on Linux.** Four internal procedures of the elliptic solver were passed to `apply_onescale_to_patch` and needed trampolines, which gfortran builds on the stack: `cal_jacobi`, `cal_res`, `complete_elliptic_lo` and `cal_elliptic_lo_diag`. Linux builds link with `-z noexecstack`, so every `mode_split` run stopped with SIGSEGV at the first solve. 2.5 has the same fault. They are now module procedures that read their operands through module pointers. The `spherical_harmonics` driver had four more (`define_data_*`, used by its spectrum on the sphere); their shared variables moved into its test case module. macOS builds use heap trampolines and were not affected.
- **`tke1d` did not compile.** A line over 132 characters truncated `tau_mu` to `tau`.
- **Crash at restart in earlier 2.6 builds.** The per-layer scratch fields of the layer-batched RHS kept the number of Domains they had at their first use. A restart can redistribute Domains between ranks, and when a rank gained one the next RHS evaluation read past the end of an array (SIGSEGV). It affected adaptive runs with fewer tasks than Domains, such as `climate` J5–J7 at 20 tasks, and `drake` with `mode_split`. The scratch fields are now resized when the number of Domains changes. 2.5 was not affected.
- **Results changed by a restart within a run in earlier 2.6 builds.** The per-layer scratch fields lived for the whole process and were reallocated only when their size changed. After a restart within a run, a field that came back at the same size still held values from before the restart, and some of these were read before being rewritten. Results then differed from 2.5, but not after a restart in a fresh process. In a 30-day `climate` run with a restart every 3 days they first differed 65 steps after the ninth restart. The scratch fields are now freed in `deallocate_structures` at every restart.

### Computational-root layouts

- **More tasks at the same coarsest grid.** `PARAM=param_J4_160`, `param_J5_640`, `param_J6_2560`, `param_J7_2560`, `param_J8_2560` and `param_J9_2560` have `ROOT_LEVEL = MIN_LEVEL`: four times the Domains of `param_Jn` with the same coarsest grid and `PATCH_LEVEL`, so up to four times the tasks (for example J4J7 on 160 tasks). See the manual, section 2.3.
- **Coarsest grid made at start-up** (`root_startup.f90`). Every task builds the coarsest two levels of the `param_Jn` layout with its own routines, for every Domain of `param_Jn` one at a time, and copies the coarsest level of its own Domains: node for node and bit for bit the grid of `param_Jn`. No files beyond the grid files of `param_Jn` are needed. `optimize_grid = XU_GRID` is not supported with these layouts.
- **Coarsest level kept between in-run restarts.** Every checkpoint save restarts the model in-process, and load balancing may move Domains between tasks. Each task keeps what it built at start-up (2 MB at J5 to 130 MB at J9, plus 43–736 kB per Domain) and makes again only the coarsest level of the Domains moved to it; at J6 a restart takes 0.07–0.23 s instead of 1.3–1.4 s. A launch, also one that resumes from a checkpoint, builds everything. Results are identical to a full build. Rank 0 logs `Coarsest level: <made> Domains made, <kept> kept (all ranks)` each time.
- `refine_patch2` (`refine_patch.f90`): the extension of the field arrays moved, unchanged, into `extend_patch_fields`, which the start-up skips. Results are unchanged.

### Build

- Release builds (`DEBUG=false`) add `-ffp-contract=off` and link-time optimization (`-flto=auto`) at compile and link.
- The Simple Physics package is now compiled with `-O2 -march=native -ffp-contract=off` (default `PHYS_F90FLAGS`). It was previously unoptimized. The `climate` and `spherical_harmonics` builds compile it automatically. Its library is rebuilt only if its sources change, so run `make clean` once after updating to rebuild it with the new flags.

Disabling contraction stops GCC from fusing multiplies and adds into FMA instructions. With fusion, results depend on inlining and loop structure, so equivalent code built differently is not byte-identical. Release builds of 2.6 therefore reproduce 2.5 built with `-ffp-contract=off`, not 2.5 built with the old default flags. The two differ only in rounding.

## Verification

All checks ran on bbserv (GCC 13.2, MVAPICH 4.0) at 160 MPI tasks unless stated, against WAVETRISK 2.5 built with `-ffp-contract=off`. Every comparison required byte-identical output.

Release tree, unmodified production drivers (only the run length and save interval in the input files shortened):

| Case | Compared | Result |
|---|---|---|
| `climate`, J5–J7, Simple Physics, 30 layers, adaptive time step: restart from a checkpoint, 21 steps through two in-run saves (checkpoint, restart, VTK output) | Checkpoints, VTK archives, step log, printed output | Identical |
| `drake`, default input (J6–J8, 6 layers, tolerance 2e-2): fresh start, 278 steps through two in-run saves | Checkpoints, VTK archives, step log | Identical |
| `spherical_harmonics` on the 0.025 and 0.05 climate checkpoints | Spectra archive, printed output | Identical |
| `drake` with `mode_split = .true.` (J6–J8, 6 layers, tolerance 2e-2): fresh start, 15 steps through two in-run saves | Checkpoints, VTK archives, step log | Identical, for the trampoline fix and for each solver change. 2.5 was linked with an executable stack, since it has the same trampoline fault |
| `climate`, J5–J7, as above at 20 tasks (8 Domains per rank) | Checkpoints, VTK archives, step log, printed output | Identical; ranks changed Domain count at restarts |
| `climate`, J5–J7, as above with `Laplace_sclr = Laplace_divu = Laplace_rotu = 1` | Checkpoints, VTK archives, step log, printed output | Identical |
| `climate`, J5–J7, as above with `Laplace_sclr = Laplace_divu = Laplace_rotu = 0`, at 160 and 20 tasks | Checkpoints, VTK archives, step log, printed output | Identical |
| `climate`, uniform J7 (`PARAM=param_J7`, `max_level = 7`, 640 Domains): fresh start, 23 steps through three saves | Checkpoints, VTK archives, step log, printed output | Identical; ranks changed Domain count at restarts |
| `drake`, uniform J7 (`PARAM=param_J7`, `max_level = 7`): fresh start, 139 steps through three saves | Checkpoints, VTK archives, step log, printed output | Identical |
| `climate`, J5–J7 production input (30 layers, tolerance 0.05): fresh start, 30 days (29,342 steps) with a checkpoint, rebalance and in-run restart every 3 days | All 11 checkpoints, step log | Identical |

The `drake` rows and the last five rows ran on the tree that uses the faster RHS and exchange in every configuration, with the restart fix. The final tree, which also frees the scratch fields at each restart, was rechecked on the `climate` rows at 160 and 20 tasks (Laplacians of order 2 and 0), the three `drake` rows and `spherical_harmonics`, all identical; the 30-day run used the same change. Each solver change was also timed against the tree before it in one allocation (runs in the order before, after, after, before). Mean step time fell by 12 ms (pairs of 7 and 17 ms) for the cached diagonal and by 18 ms (pairs of 6 and 29 ms) for the dot products. A diagnostic build exchanged a copy of every dot-product operand and found no value that the removed exchanges would have changed. With the trampoline fix, a build of every test case with `-Wtrampolines` at compile and link reported no trampolines; `tke1d` was not scanned because it did not compile until its fix.

Qualification driver (`climate` with the same configuration calls, fixed 40-step window, recording the domain work, per-rank state, adaptive thresholds and final checkpoint at every step):

| Case | Result |
|---|---|
| J5–J7, tolerance 0.025 and 0.05, fixed time step | Identical (0.05 on the tree before the last change, which only made the cached exchange routines reference their plan through a pointer) |
| J5–J7, tolerance 0.025 and 0.05, adaptive time step | Identical (earlier 2.6 tree) |
| J5–J7, 20 tasks, tolerance 0.025 | Identical (earlier 2.6 tree) |

`drake` d1 (J7, 6 layers, tolerance 1e-2) and d2 (J7, 30 layers, tolerance 0) were also identical on an earlier 2.6 tree. The earlier trees have the same arithmetic; later changes only removed diagnostics and restructured code. On that tree mean time per step on a single rank's timer was 328 / 323 ms for 2.5 and 273 / 271 ms for 2.6 in d1 (111 steps), and 6018 / 6100 ms against 5839 ms in d2 (28 steps).

Not verified: long runs other than the 30-day `climate` run, other test cases and physics packages, other compilers, MPI libraries and machines, and builds with contraction enabled. A macOS release build (gfortran with LTO) compiles and links but was not run.

## For developers

- Test changes with fewer tasks than Domains (several Domains per rank) through at least one checkpoint restart. A restart redistributes Domains between ranks, and state kept between time steps must follow the new number of Domains. Runs with one Domain per rank, such as `climate` J5–J7 at 160 tasks, never exercise this.
- State kept in modules between time steps must not carry over a restart within a run: free it in `deallocate_structures`. A restart in a fresh process starts clean and does not show such faults, so long runs with several in-run restarts are the test; a stale value may take many steps to change the results.
- `integrate_tri3 (fun1, fun2, fun3, zlo, zhi, vals)` integrates three functions over the adaptive triangular grid on layers `zlo` to `zhi`. The functions must depend only on the node (as the L2 norm integrands do).
- `dot_product_ff` in `lin_solve.f90` does not exchange boundaries: both operands must be current at the scale of the product.
- The Makefile passes `-Wno-trampolines`, and with LTO the warning is only issued at the link step. To check that no new trampoline has been introduced, build with `-Wtrampolines` added to both `FFLAGS` and `LDFLAGS`. A trampoline crashes on Linux, where builds link with `-z noexecstack`.
- The layer-batched RHS keeps a per-layer copy of each scratch field it uses: fluxes, Laplacians, divergence, Bernoulli function, kinetic energy, vorticity and `qe`. Its memory use therefore grows with the number of layers. In the J5–J7 production configuration (30 layers, 160 tasks, on fir) peak resident memory summed over ranks was 30.5 GB against 27.4 GB for 2.5.

## Future work

### Elliptic solver

The operator `elliptic_lo` exchanges its input at the start of every call. About half of its 137 calls per step receive an input that is already current, mostly in `bicgstab`. Removing those exchanges would save about 6–7 ms per step and would require the callers to guarantee current inputs. The rest of the coarse solve cost is communication latency on the coarsest scale; reducing it means changing the iterations, and therefore the results.
