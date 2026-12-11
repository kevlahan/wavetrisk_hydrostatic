# WAVETRISK 2.6 release notes

WAVETRISK 2.6 speeds up the regular timestep of the native Domain solver. Results are unchanged: every output is byte-identical to WAVETRISK 2.5 when both are built with floating-point contraction disabled, as release builds now are.

## Summary

| Mean regular timestep, 160 MPI tasks | 2.5 | 2.6 | Speedup |
|---|---:|---:|---:|
| Climate J5–J7, tolerance 0.025 | 643 / 654 ms | 319 / 326 ms | 2.0× |
| Climate J5–J7, tolerance 0.05 | 415 / 442 ms | 180 / 195 ms | 2.3× |

The test case is the adaptive `climate` case compiled with `PARAM=param_J5` (`max_level = 7`): Simple Physics, 30 layers, restarting from a checkpoint. It runs 40 steps with a vertical remap every 5 steps. Each entry averages, over steps 21–30 / 31–40, the step time of the slowest rank.

Strong-scaling efficiency from 20 to 160 tasks at tolerance 0.025 rose from 59 / 64% to 74 / 79%. The changes that remove communication rounds matter more as the number of ranks grows. At 20 tasks the speedup is 1.6×.

## Changes

### Optimized solver paths

`configure_solver_paths` (in `multi_level_mod`) turns these paths on only for the configuration they were qualified on: `min_level = 5`, `max_level = 7` and `Laplace_sclr = Laplace_divu = Laplace_rotu = 2`. Other configurations use the original paths. The `climate` driver calls it before `initialize`, and rank 0 prints `Optimized solver paths: on` or `off`. Other test drivers do not call it, so they use the original paths.

- **Cached boundary routes** (`comm_mpi.f90`). `update_bdry` builds each level interval's send and receive lists once and reuses them until the communication structure changes after grid adaptation. The original path recomputes them on every exchange.
- **Layer-batched RHS** (`multi_level.f90`). `trend_ml` evaluates the Laplacian pre-pass (velocity divergence, Laplacian of the scalars and of the divergence) and the main fine-to-coarse level loop for all layers together. Each level then exchanges every layer in one communication round instead of one round per layer. The scalar fluxes and rot(vorticity) are exchanged together, and the second flux exchange before the scalar trend is skipped because the fluxes are already current. The arithmetic, and its order within each layer, are unchanged: each layer keeps its own scratch fields, which are swapped into the shared fields around each use.
- **Single velocity-source sweep** (`multi_level.f90`). The parent velocity source is computed once per parent patch rather than once for each missing child.

### Always on

- **Flux restriction plans** (`multi_level.f90`). The indices used by `cpt_or_restr_flux` are computed once per Domain and level in each RHS evaluation and reused for all layers. Grid topology and restriction masks do not change during an RHS evaluation.
- **Threshold norms in one pass** (`integrate.f90`, `lnorms.f90`). The area-integrated L2 norms used to set the adaptive thresholds are computed for all layers and variables in one traversal by the new `integrate_tri3`. It builds the triangle mask once rather than 90 times per step and evaluates each integrand once per node rather than once per adjacent triangle. Each integral keeps its own summation order and global sum, so the norms are unchanged bit for bit.

### Build

- Release builds (`DEBUG=false`) add `-ffp-contract=off` and link-time optimization (`-flto=auto`) at compile and link.
- The Simple Physics package is now compiled with `-O2 -march=native -ffp-contract=off` (default `PHYS_F90FLAGS`). It was previously unoptimized. The `climate` and `spherical_harmonics` builds compile it automatically. Its library is rebuilt only if its sources change, so run `make clean` once after updating to rebuild it with the new flags.

Disabling contraction stops GCC from fusing multiplies and adds into FMA instructions. With fusion, results depend on inlining and loop structure, so equivalent code built differently is not byte-identical. Release builds of 2.6 therefore reproduce 2.5 built with `-ffp-contract=off`, not 2.5 built with the old default flags. The two differ only in rounding.

## Verification

All checks ran on bbserv (GCC 13.2, MVAPICH 4.0) at 160 MPI tasks unless stated, against WAVETRISK 2.5 built with `-ffp-contract=off`. Every comparison required byte-identical output.

Release tree, unmodified production drivers (only the run length and save interval in the input files shortened):

| Case | Compared | Result |
|---|---|---|
| `climate`, J5–J7, Simple Physics, 30 layers, adaptive time step: restart from a checkpoint, 21 steps through two in-run saves (checkpoint, restart, VTK output) | Checkpoints, VTK archives, step log, printed output | Identical; the only extra line is `Optimized solver paths: on` |
| `drake`, default input (J6–J8, 6 layers, tolerance 2e-2): fresh start, 278 steps through two in-run saves | Checkpoints, VTK archives, step log | Identical |
| `spherical_harmonics` on the 0.025 and 0.05 climate checkpoints | Spectra archive, printed output | Identical |

Qualification driver (`climate` with the same configuration calls, fixed 40-step window, recording the domain work, per-rank state, adaptive thresholds and final checkpoint at every step):

| Case | Result |
|---|---|
| J5–J7, tolerance 0.025 and 0.05, fixed time step | Identical (0.05 on the tree before the last change, which only made the cached exchange routines reference their plan through a pointer) |
| J5–J7, tolerance 0.025 and 0.05, adaptive time step | Identical (earlier 2.6 tree) |
| J5–J7, 20 tasks, tolerance 0.025 | Identical (earlier 2.6 tree) |

`drake` d1 (J7, 6 layers, tolerance 1e-2) and d2 (J7, 30 layers, tolerance 0) were also identical on an earlier 2.6 tree with the optimized paths forced on, which the release `drake` driver does not do. The earlier trees have the same arithmetic; later changes only removed diagnostics and restructured code.

Not verified: long runs, other test cases and physics packages, other compilers, MPI libraries and machines, and builds with contraction enabled. A macOS release build (gfortran with LTO) compiles and links but was not run.

## For developers

- To use the optimized paths in another driver, call `configure_solver_paths` before `initialize`. It turns them on only for the qualified configuration. Extending them to other configurations requires checking that results stay byte-identical there.
- `integrate_tri3 (fun1, fun2, fun3, zlo, zhi, vals)` integrates three functions over the adaptive triangular grid on layers `zlo` to `zhi`. The functions must depend only on the node (as the L2 norm integrands do).
- The layer-batched RHS keeps a per-layer copy of each scratch field it uses: fluxes, Laplacians, divergence, Bernoulli function, kinetic energy, vorticity and `qe`. Its memory use therefore grows with the number of layers. The increase in peak memory has not been measured.

## Future work

### Optimized solver paths for `drake`

The `drake` driver does not call `configure_solver_paths`, so it uses the original paths. It gains only from the always-on changes.

In an earlier 2.6 build the optimized paths were forced on in `drake`, and all checkpoints, logs and VTK output stayed byte-identical. Mean time per step on a single rank's timer was:

| Case | 2.5 | 2.6, original paths | 2.6, optimized paths |
|---|---:|---:|---:|
| d1: J7, 6 layers, tolerance 1e-2, 111 steps | 328 / 323 ms | 303 / 303 ms | 273 / 271 ms |
| d2: J7, 30 layers, tolerance 0, 28 steps | 6018 / 6100 ms | 5958 ms | 5839 ms |

In the adaptive d1 case the paths would save about 10% more than `drake` gets now, about 16% in total against 2.5. In the uniform d2 case they would save about 2%.

Adding the call to `drake.f90` is not enough on its own. `configure_solver_paths` requires `min_level = 5` and `max_level = 7`, and `drake`'s default input uses `max_level = 8`, so the paths would stay off. The change needs:

1. A call to `configure_solver_paths` in `drake.f90` before `initialize`.
2. A wider qualification condition that covers the `drake` configurations to be supported.
3. Byte-identity checks against the original paths for each newly covered configuration, before the condition is widened.
