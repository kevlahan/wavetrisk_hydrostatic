# WAVETRISK 2.6 release notes

WAVETRISK 2.6 speeds up the regular timestep of the native Domain solver and the elliptic solver used by `mode_split`, and fixes a crash in every `mode_split` run on Linux. Results are unchanged: every output is byte-identical to WAVETRISK 2.5 when both are built with floating-point contraction disabled, as release builds now are. The December 2026 update below changes results.

## Summary

| Mean regular timestep, 160 MPI tasks | 2.5 | 2.6 | Speedup |
|---|---:|---:|---:|
| Climate J5–J7, tolerance 0.025 | 643 / 654 ms | 319 / 326 ms | 2.0× |
| Climate J5–J7, tolerance 0.05 | 415 / 442 ms | 180 / 195 ms | 2.3× |

The test case is the adaptive `climate` case compiled with `PARAM=param_J5` (`max_level = 7`): Simple Physics, 30 layers, restarting from a checkpoint. It runs 40 steps with a vertical remap every 5 steps. Each entry averages, over steps 21–30 / 31–40, the step time of the slowest rank.

Strong-scaling efficiency from 20 to 160 tasks at tolerance 0.025 rose from 59 / 64% to 74 / 79%. The changes that remove communication rounds matter more as the number of ranks grows. At 20 tasks the speedup is 1.6×.

With `mode_split = .true.` (`drake` J6–J8, 6 layers, 160 tasks) the elliptic solve takes 130 ms per step instead of 168 ms, and the step about 495 ms instead of about 540 ms.

## December 2026 update

This update fixes faults that made results depend on the number of tasks, on saves and on output, and corrects the vertical remap, the TKE closure, mode splitting and Simple Physics (`physics_type = "Simple"`). Most `drake` and `climate` runs change from the first steps, so results are not comparable with earlier 2.6 builds or with 2.5. With the same input, a run now gives the same results whatever the number of tasks and whether or when it saves.

### Results that change

| Change | Runs affected |
|---|---|
| Saves and restarts are lossless (checkpoint version 6; version 5 before the step order P, D, R, A): the checkpoint stores the coarsest computed level, which a restart rebuilt from the root and the wavelets only to round-off. Every run is affected, since each run restarts from checkpoint 0 after its initial adaptation. | `climate`, and `drake` with the TKE closure, from the first steps (at step 60 with `max_level` 6, relative L2 differences up to 1e-4 in mass and 9e-4 in velocity); `drake` without the TKE closure from its first save during the run. |
| Results no longer depend on how the sphere is split into Domains and tasks: the elliptic solver and the threshold norms sum exactly, vertical diffusion reads current halos, and no mask marks are lost at Domain seams. | All. `drake` changes at the solver tolerance while the grid grows; `climate` is unchanged. |
| Wavelet transforms: each pole has one owner whose values the other copies receive, the pentagon corner velocity edges are zeroed before they are read, and `Prolong_scalar` again inverts `Restrict_scalar`. | `drake` and `climate`, from the first steps (thresholds change by up to 3e-2 in `drake` J6). |
| The finer levels keep the change made by vertical diffusion (`drake`) and by Simple Physics (`climate`): the wavelet transform now runs after them. | `drake` and `climate`, from step 1. Mass is conserved as before. |
| The nodes the vertical remap does not move are rebuilt from the remapped ones, and, with the TKE closure, so is `tke`. Before, the next step read them on the old vertical grid. | Every run that remaps. `climate` changes from the step after the first remap; `drake` with `relax = .true.` changes in its velocities (about 1e-3 of the maximum at step 10). |
| `remap = .false.` is honoured: such runs no longer remap. | Runs with `remap = .false.`. |
| TKE closure (`tke_closure = .true.`): `tke` follows the adaptive grid, the boundary values are part of the implicit solve, and the remap reads `tke` floored at `e_min`. | Every run with the TKE closure (`drake` J6, 200 steps: kinetic energy 1.7% lower). |
| Implicit vertical diffusion of buoyancy uses the top layer's own coupling in its top row. | `drake` (kinetic energy changes by about 3e-6 relative over 200 steps). |
| The multigrid V-cycle smooths each level against its own right-hand side. | `mode_split` runs, within the solver tolerance. |
| `drake` runs with mode splitting again (`mode_split = .true.`, the default); `drake.f90` had set it to `.false.` by mistake. | `drake`. |
| VTK output no longer changes the run. | `drake` with output. |
| Hexagon VTK files hold each pole cell once per level (written by the pole's owner), not five times; the order of the cells changes. | Files written with `vtk_grid = "hex"`. The solution and the triangle files are unchanged. |
| `drake` relaxes and `jet` nudges with the size of the step just taken, so a step with a save is the same as one without. | `drake` and `jet` runs that save. |
| `jet` keeps its zonal-mean nudging across saves and restarts, and sets its land mask's parameters before building the mask. | `jet`. |
| Simple Physics: vertical diffusion uses layer heights above the ground, not above sea level. | `climate` with topography. Unchanged without topography. |
| Simple Physics receives potential temperature referenced to the surface pressure, as it expects; it was referenced to `p_0`. | `climate` with Simple Physics, most over high ground: with mountains, the surface where `ps` < 800 hPa is 16–18 K colder after 30–60 days; flat, the global mean moves by −0.45 K and zonal means by up to 3 K. |
| Simple Physics: the surface albedo and the emissivity are each applied once to the surface radiation, so the surface energy budget closes; before, about 10% of the solar flux at the surface (A(1-A) at albedo A = 0.112) was neither absorbed nor reflected. WaveTRISK's Simple Physics no longer matches the reference package (DYNAMICO's phyparam) here. | `climate` with Simple Physics: a warmer climate, global-mean surface temperature +6.4 K (flat) to +7.1 K (mountains) after 60 days and +9.4 K after one year; kinetic energy +14–20% at 60 days. |
| Simple Physics: the top layer emits long-wave radiation downward. | `climate` with Simple Physics, top two layers: the top layer 10–11.5 K colder after 60 days, the next about 2 K warmer. |
| Simple Physics: turbulent mixing uses the shear of the wind vector between layers, not the difference of wind speeds, so a wind turning with height mixes. | `climate` with Simple Physics, boundary layer: after 60 days global-mean surface temperature −0.7 K, near-surface wind +1.1 m/s. |
| Simple Physics: the sun is placed at the time of the state it acts on (it was two steps behind), and the clock is kept in double precision. | `climate` with Simple Physics: the diurnal phase moves by two steps. |
| Simple Physics: only its increments are added to the double-precision state, instead of its single-precision output replacing the state. | `climate` with Simple Physics, at round-off level. |
| Simple Physics computes in double precision: the package is compiled with `-fdefault-real-8 -fdefault-double-8`; it computed in single precision. | `climate` with Simple Physics, at round-off level (60 days, J4: global means within the spread of a round-off change). Dense and uniform grids now differ only as much as without physics over the first steps. Step time unchanged. |
| The 30-level hybrid coefficients are double-precision constants, like the other level sets. | Runs with `zlevels = 30`, at round-off level. |
| Split steps (manual Section 7.13). Every change of the solution outside the Runge-Kutta stages (Simple Physics, vertical diffusion and TKE, the vertical remap, the `drake` relaxation, `jet` nudging, Held-Suarez forcing) is restricted as an increment from the finest level down before the wavelet transform, so each coarse value is again the restriction of the finer level. They compute the active nodes and only the `TRSK` nodes read before the inverse transform (26% fewer columns in `climate`). | `drake` and `climate`, from step 1. Mass is conserved to round-off. |
| The coarse velocity trend is the restriction of the fine one in full, including the pressure gradient (θ<sub>e</sub>∇Exner) and, with `mode_split`, the explicit free-surface gradient. Velocity now changes at round-off in the transform after each Runge-Kutta stage (it changed by up to 2e-4 relative in `climate`). | `climate` above the round-off perturbation level for the first ~100 steps (J4, step 60: relative L2 velocity difference 4e-3 against 4e-4 for a 1e-6 perturbation), at that level by step 240; `drake` at the perturbation level. |
| Step order P, D, R, A (manual Section 7.13): each step starts with the split steps, then come the dynamics, the vertical remap when due (a split step of its own, after the dynamics) and the grid adaptation. The physics never refines the grid directly, and saves, exports and regrids see the end-of-step state with nothing pending. Against the order D, A, P, R the operators run in the same sequence, except that the remap follows the dynamics and one split step moves from the run's end to its start; the sun's time in Simple Physics differs in the last bit. | `drake` and `climate`, from step 1 (the first step's split steps now act before the dynamics). Over 30 days of `climate` J5–J7 at tolerance 0.1 the order has no measurable effect: until the flow decorrelates (about day 6) the difference between the orders is 3–12% of the adaptive grid's difference from a run that keeps every wavelet, and afterwards the orders differ from each other no more than from that run. Degrees of freedom agree within 2%, and step time within 2%. |
| With `mode_split`, the velocity update of the free-surface step takes the restricted free-surface gradient (`u_update`), so the coarse velocity is the restriction of the fine one after it, as after the Runge-Kutta stages. The transform after the update changed the computed velocity by up to 1e-2 relative; it now changes it at round-off (2e-13). | `drake` (and any case with `mode_split`), at the level of a 1e-6 perturbation: the difference from the earlier build at step 300 (J4–J6) is the size of that perturbation's own spread. Degrees of freedom, errors against runs that keep every wavelet, and step time are unchanged. |
| `drake`: the dynamic potential-temperature thresholds have a floor. In a layer with almost no stratification (layer 1 below the pycnocline has zero buoyancy, layer 2 a millionth of the surface's) the L2 norm of Θ is round-off, so `tol` times it refined the grid on round-off: that drove most of the finest-level refinement. Per unit of mass, no layer's Θ threshold is now below 10<sup>-3</sup> of the column's largest (`theta_floor`); stratified layers are unchanged. | `drake` with the default dynamic thresholds. The grid follows the velocity: J6–J8 with the TKE closure has 0.27–0.30 M degrees of freedom instead of 2.1 M early and 0.34–0.43 M later (without it, 0.27–0.31 M instead of 3.4 M, as many as keeping every wavelet; J5–J7: 0.15–0.18 M instead of up to 0.84 M), and its step is 2–16% faster. Against runs that keep every wavelet, the column-mass error is 2–4 times smaller, the velocity error unchanged in production and up to 2 times larger at J5–J7, the Θ error 1.3–1.9 times larger. A 1e-6 perturbation grows 3.5 times less by step 300. |
| The flux restriction reads only computed values (manual Section 7.10). It reads the trends of 20 child nodes around each restricted coarse edge, and those trends read fluxes and Laplacians up to two cells further; these nodes were `ZERO` (interpolated, or with a zero trend) wherever the second neighbours of the adjacent zone did not reach. They are now labelled `TRSK`, by every Domain that holds them (the marks are sent to the owner), in the patches that a checkpoint save keeps, so that the labels do not depend on whether or when a run saved or regridded. The test for a collapsed layer reads only the active nodes, like the minimum layer mass beside it. | `drake` and `climate`, from the first steps. J4–J6, 40 tasks, fixed step, relative L2 difference from the earlier version at the last dump: `climate` (240 steps) velocity 7e-4, mass 7e-6, about 15 times less than a 1e-6 perturbation at step 1 gives; `drake` velocity 1e-2 (TKE off and on, 150 steps): a depth-uniform change made by the free-surface step (`mode_split`), the same with TKE off and on (2.8e-6 at step 2, 4e-4 at step 3), and as large as the adaptive error (1e-2 against a run that keeps every wavelet); a 1e-6 perturbation at step 1 grows as large only with TKE off. With `mode_split` off, 3e-4 (300 steps), as large as that perturbation gives. The error against a run that keeps every wavelet is unchanged, and so are the degrees of freedom (within 0.1%). |
| Horizontal diffusion at coarse nodes (manual Sections 7.10 and 7.12). The flux restriction needs the divergence of the finer flux as a tendency, −div F; the diffusion passed +div F (`layer_divu`, `layer_lap`, `layer_lapdivu`), as did `cal_divu_ml` and the vertical velocities of the VTK export. Mass stayed conserved, but the coarse divergence and Laplacians were not the restriction of the finer ones: a coarse wave of 12, 6, 4, 3 or 2 cells kept 0.95, 0.82, 0.64, 0.44 or 0 of its Laplacian. These values act on the coarse side of each refinement boundary (at J4–J6, 6–24% of the kept coarse edges). Each caller now states the sign. | `drake` and `climate`, from the first steps; not where the grid is complete at every level. Relative L2 velocity difference from the earlier version (in brackets, what a 1e-6 perturbation gives): `climate` J5–J7 at tolerance 0.1 after 0.36 day 1.4e-2 (1.0e-2); `drake` J6–J8, 6 layers, after 2 days 2.3e-3 (2.2e-3) without the TKE closure and 2.3e-3 (2.1e-3) with it. Degrees of freedom are within 1%, mass is conserved to round-off, and the difference is far smaller than the resolution error (3e-2 in `climate`, 1.7e-2 in `drake`, against one more level, measured with the earlier, shorter steps). |
| Free surface with `mode_split` (manual Section 7.13). The source of the elliptic equation (`flux_divergence`) uses each level's own flux, as the operator does; it used the restricted flux of the finer level, and with the sign of the row above wrong as well. The equation comes from inserting the velocity correction in the continuity equation, so the two fluxes must be the same. | Runs with `mode_split` and more than one level (`drake`). J6–J8, 6 layers, relative L2 difference from the version before this and the diffusion row, after 2 days (in brackets, what a 1e-6 perturbation gives): velocity 3.1e-3 (2.2e-3) and potential temperature 1.9e-2 (1.2e-2) without the TKE closure, 3.1e-3 (2.1e-3) and 2.6e-2 (8.9e-3) with it. 7% fewer degrees of freedom (6% with the closure), step 16% faster. Errors against one more level are 0.6–1% larger, on the smaller grid (measured with the earlier, shorter steps). J4–J6 at 100 s and at 30 s runs, where the earlier form collapsed near step 240. `climate`, and `drake` without `mode_split`, are byte-identical. |
| Coriolis term at the 12 pentagons, poles included (manual Section 7.9). One of a pentagon's five triangles is stored as two halves in the halo of each Domain that meets it there. Three errors made the potential vorticity q, or the Coriolis term computed from it, wrong. (1) The area and Coriolis term of that triangle were 0.38–0.76 of the true ones, and the mass was summed over another region: with the fluid at rest, q differed from f/μ by up to 30% at the two edges that read it. In the code since its first commit (30 March 2015). (2) At a pentagon at the upper right corner of a Domain, one side of that triangle had 0.617 of its length in the circulation: since 2a5b0dc42 (16 November 2017). (3) At the same corner a mass flux passed through the edge of zero length, which gave one edge a spurious Coriolis term up to 10<sup>-3</sup> of a normal one: since the first commit too. Now every Domain has the same q at each edge to round-off, and the Coriolis term does no work (2e-17 relative in solid-body rotation; 1e-5 before). | All runs, adaptive or not, from the first step, mainly within a few cells of the 12 pentagons. Vorticity difference there from the version before (rms, relative to its rms over the whole sphere; in brackets, what a 1e-6 perturbation gives), at the ten pentagons other than the poles: `drake` J6–J8, 6 layers, after 2 days 4.1e-2 (3.7e-3), with the TKE closure 3.7e-2 (3.5e-3); at the poles 1.7e-2 (3e-4) and 2.2e-2 (6e-5). Over the whole sphere 7.5e-3 (4.9e-3) and 6.4e-3 (2.9e-3). `climate` J5–J7: at the ten pentagons 1.8e-2 (7.8e-3) after 0.18 day and 5.4e-2 (5.3e-2), the size of a perturbation, after 1 day. Degrees of freedom are within 0.1%, the step time is unchanged within the scatter of the runs. |

### Checkpoints and restarts

- Saves are lossless (checkpoint version 6): the checkpoint also stores the coarsest computed level, and the restart starts from it, so a run that saves continues exactly as one that does not. Checkpoints grow by a fixed amount per layout. At `max_level` 6 the files are 19% larger at J5 (`drake` 17.8 → 21.1 MB, `climate` 88 → 105 MB, 20 tasks) and 5% larger at J4 before compression, and 25–37% (J5) and 6–8% (J4) larger compressed; the share is smaller at higher `max_level`. Save time grows with the bytes, and the restart is unchanged. On a dedicated node (legacy `param_J5`, 20 tasks), a save during the run took 0.77 → 0.91 s (`drake`) and 3.3 → 3.9 s (`climate`) at `max_level` 6, and 2.7 → 2.8 s and 11.2 → 11.8 s at `max_level` 7. The restart after a save took 0.1–0.9 s either way.
- A save prunes inactive patches; afterwards, values at inactive nodes next to them may differ from a run without the save. The solution is unaffected.
- Checkpoint version 6 holds the remap counter with the clock. A save holds the end-of-step state with nothing pending, so a run that saves continues exactly as one that does not. Version 5 (builds up to main 38a9ffcf4) also held a pending flag (`remap_pending`) and the size of the step taken, which the earlier order (D, A, P, R) needed, since it saved before the step's split steps and remap; with the order P, D, R, A nothing is pending, and version 6 drops both. Results are unchanged.
- This build reads checkpoints of version 1 (2.6 and earlier) and 6. Versions 2 to 5, written only by development builds of December 2026, are refused with a message naming the version; for version 5, resume with a build up to main 38a9ffcf4. A version 1 checkpoint still loads; the first exchange after the load replaces its pole copies with the owner's values.
- The adaptive thresholds of layers outside `1:zlevels` (the soil layers of `climate`, the free surface of `drake`) are now saved as 0; they were never used.
- A restart keeps the saved time counter (`itime`, in ticks of the time step's resolution) unless `time_end` has changed. Recomputing it from the time, as before, was off by up to several hundred ticks once the counter passed 2^53, so long runs then resumed with a slightly different clock. The step number in the step lines does not change.
- A checkpoint whose saved loads are all zero now restarts with the Domains split equally, as at a fresh start, instead of hanging.
- Between saves the grid is now rebuilt in memory when the stored patches have grown well beyond those the adaptation needs (the regrid, manual Section 3.2). Like a save, it prunes inactive patches and rebalances the Domains, but writes nothing; results do not change. Until now a run stored every patch the adaptation had ever added, up to the next save.
- Save, restart and regrid distribute the Domains by the size of their stored data, not by their active nodes and edges: a step's cost follows the patches a task stores.
- Saving and restarting are faster: each task writes its Domains in one piece, the load reads them straight from the file, and the compression uses `zstd -1` on 4 threads. A restart after a save takes 0.1–0.5 s instead of 0.7–12 s (`climate` J6, 20 tasks). The checkpoint files are the same bytes whatever the number of compression threads.

### Input and output

- `mode_split` defaults to `.true.`, and is set to `.false.` for compressible equations, so `climate` and the DCMIP cases need not set it.
- The step line printed at a save now shows the step just taken; before, its `dt` column showed the next step.
- A fresh start counts only the model layers when deciding whether the initial refinement can stop. Starts from rest (`drake`, `climate`) still refine to `max_level`.
- VTK export is much faster (`drake` J7 on 4 tasks: 228 s → 7.2 s).
- With Simple Physics, error and warning messages of rank 0 go to standard error again; no `fort.0` file appears in the run directory.
- New run parameters `regrid_ratio` (default 1.3; 0 turns the regrid off) and `regrid_gap` (default 10 steps) in `shared_mod`. Each regrid prints one line, `Regrid at step N: stored nodes X -> Y`.

### Speed

Steps are faster, mostly from fewer boundary exchanges and global reductions. For example, at 128 tasks fewer exchanges in the masks and wavelet transforms alone make the median `drake` step 18% faster and the `climate` step 4% faster. The exact sums cost about 1% of a `drake` step.

The regrid makes long runs between saves much faster. At 160 tasks on three 64-core Zen 3 nodes, over steps 21-300 (the last 50 steps in brackets): the `climate` benchmark (J5-J7, Simple Physics, restarted from a 2.6 checkpoint) runs 22% (32%) faster per step at tolerance 0.025 and 25% (38%) at 0.05; `drake` J6-J8 with the TKE closure 29% (50%) faster without the potential-temperature floor, and with it 64% (61%) faster than with the floor alone. Against 2.6 the benchmark is 18-20% (29-38%) faster per step, and `drake` with the floor 3.2 times faster.

Two exact fixed-cost changes take another 2-3.6% off a step, with results identical bit for bit: the grid index function `idx` handles a patch's own nodes in a short form the compiler inlines (it was a nine-way branch, never inlined, called 1 to 14 times per node), and the refinement test scans a child's box of parent nodes only for a child that does not yet exist and only when a patch the box reaches holds a mark. At 160 tasks on three Zen 3 nodes the `climate` benchmark at tolerance 0.025 is 2.0-3.0% faster per step and `drake` J6-J8 with the TKE closure 3.5-3.6% faster.

### Compatibility

- Results differ from earlier 2.6 builds and from 2.5; compare only runs made with the same build.
- Checkpoints of 2.6 and earlier (version 1) load; those of December 2026 development builds (versions 2 to 5) do not (see above).
- Earlier executables cannot read version 6 checkpoints (they stop with "unsupported version"). This build reads versions 1 and 6.
- Input files: `mode_split` may be left out; the TKE closure is selected with `tke_closure` (the manual called it `tke_diffuse`).
- Simple Physics parameters: `soil_surf`, `soil_inertia` and `soil_albedo` set in a test case now take effect (the package used its own defaults or swapped the albedos; the default values give the same results). Every column is land, so the `sea_*` parameters have no effect: a test case that changed `sea_albedo` to change the surface albedo must set `soil_albedo` instead.
- A `climate` run resumed from a checkpoint of an earlier build continues with the fixed Simple Physics.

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

### Build

- Release builds (`DEBUG=false`) add `-ffp-contract=off` and link-time optimization (`-flto=auto`) at compile and link.
- The Simple Physics package is now compiled with `-O2 -march=native -ffp-contract=off` (default `PHYS_F90FLAGS`). It was previously unoptimized. It is also always compiled in double precision (`PHYS_REAL8 = -fdefault-real-8 -fdefault-double-8`, added whatever `PHYS_F90FLAGS` is). The `climate` and `spherical_harmonics` builds compile it automatically, and rebuild it when its sources or its flags change (the flags are recorded in its `obj/.f90flags`), so an existing build needs no `make clean`.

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
