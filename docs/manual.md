# WAVETRISK 2.6
## Users manual and code description
2026-12-11

**Nicholas Kevlahan** 															 

Department of Mathematics and Statistics  
McMaster University							 												 
Hamilton, Canada  
kevlahan@mcmaster.ca	

A dynamically adaptive wavelet-based experimental climate model that provides global three-dimensional atmosphere and ocean models.  `WAVETRISK` solves multilayer shallow water equations with a Lagrangian vertical coordinates Boussinesq form using a mimetic method similar to that of `DYNAMICO`. Local horizontal grid resolution is adapted dynamically at each time step using a multilevel wavelet-based method, providing very high local grid refinement that tracks dynamically important structures.

Matthias Aechtner, Thomas Dubos, Gabrielle Ching-Johnson and Peter Lauritzen have also contributed to the development of WAVETRISK.

There are two basic sub-models:
<pre>
<code>
    WAVETRISK-ATMOSPHERE: parameter compressible = .true.    
    WAVETRISK-OCEAN:      parameter compressible = .false.   
</code>
</pre>  

#### References
* Kevlahan, N K-R & Lemarié, F 2022 WAVETRISK 2.1: An adaptive dynamical core for ocean modelling. *Geosci Model Dev* **15**(17), 6521-6539, [doi.org/10.5194/gmd-15-6521-2022](http:doi.org/10.5194/gmd-15-6521-2022).

* Kevlahan, N K-R 2021 Adaptive wavelet methods for Earth systems modelling. *Fluids* **6** [doi.org/10.3390/fluids6070236](http:doi.org/10.3390/fluids6070236).      

* Kevlahan, N K-R & Dubos, T. 2019 WAVETRISK-1.0: an adaptive wavelet hydrostatic dynamical core. *Geosc Model Dev* **12**, 4901–4921. [doi.org/10.5194/gmd-12-4901-2019](http:doi.org/10.5194/gmd-12-4901-2019).     

* Kevlahan, N K-R, Dubos, T Aechtner, M 2015 Adaptive wavelet simulation of global ocean dynamics using a new Brinkman volume penalization. *Geosci Model Dev* **8** 3891-3909.  [doi.org/10.5194/gmd-8-3891-2015](http:doi.org/10.5194/gmd-8-3891-2015).

* Aechtner, M Kevlahan, N K-R & Dubos, T 2015 A conservative adaptive wavelet method for the shallow-water equations on the sphere. *Q J R Meteorol. Soc.* **141**(690), 1712-1726 [doi:10.1002/qj.2473](http:doi.org/10.1002/qj.2473).            

* Dubos, T & Kevlahan, NK-R 2013 A conservative adaptive wavelet method for the shallow-water equations on staggered grids.  *Q J R Meteorol Soc* **139**, 1997-2020 [doi:10.1002/qj.2097](http:doi.org/10.1002/qj.2097).

### Version history
##### WAVETRISK 2.6
Faster regular timestep for the native domain solver, with byte-identical results (see `docs/wavetrisk-2.6-notes.md` and [Section 2.2](#markdown-header-22-optimization)). At 160 MPI tasks the adaptive J5–J7 `climate` case with Simple Physics and 30 layers runs 2.0× faster at tolerance 0.025 and 2.3× faster at 0.05. 2.6 also speeds up the elliptic solver used by `mode_split` and fixes `mode_split` runs, which crashed on Linux.

- Boundary exchange routes are cached between grid adaptations instead of being recomputed for every exchange.
- RHS boundary exchanges are made for all vertical layers at once, so each grid level needs one communication round rather than one per layer, and the repeated exchange of the scalar fluxes is removed.
- The parent velocity source is computed in a single sweep, and flux restriction indices are computed once per RHS evaluation.
- The L2 norms used to set the adaptive thresholds are computed in one pass over all layers and variables (new routine `integrate_tri3`).
- These changes apply in every configuration; the original code paths have been removed.
- Release builds use link-time optimization and disable floating-point contraction (`-ffp-contract=off`), so that results do not depend on how the compiler inlines code. The Simple Physics package is now compiled with optimization.

December 2026 update (see `docs/wavetrisk-2.6-notes.md`, "December 2026 update"):

- Results no longer depend on the number of tasks or on VTK output. Corrections to the wavelet transforms, the vertical remap, the TKE closure, mode splitting and Simple Physics change most `drake` and `climate` results from the first steps.
- Saves and restarts are lossless: a run that saves continues exactly as one that does not (checkpoint version 6). Checkpoints of 2.6 and earlier (version 1) still load; those of December 2026 development builds (versions 2 to 5) do not.
- `drake` runs with mode splitting again, and `mode_split = .true.` is the default (ignored for compressible equations).
- Faster steps, saves and restarts, and much faster VTK export.

Split steps ([Section 7.13](#markdown-header-713-split-steps)). Results change for every test case with physics, vertical diffusion, the vertical remap or a relaxation:

- Every change of the solution outside the Runge-Kutta stages (Simple Physics, vertical diffusion and TKE, the vertical remap, relaxation, nudging and Held-Suarez forcing) is now restricted as an increment from the finest level down before the wavelet transform. Each coarse value is again the restriction of the finer level after every split step, as after a Runge-Kutta stage.
- The coarse velocity trend is now the restriction of the fine one in full (pressure gradient and, with `mode_split`, the explicit free-surface gradient included), so this also holds for velocity after every Runge-Kutta stage.
- Each step runs in the order P, D, R, A: the split steps (P) at the start of the step, then the dynamics (D), the vertical remap (R) when due, and the grid adaptation (A). The physics never refines the grid directly; it acts on the grid only through the state the dynamics evolve. Checkpoints, exports and regrids see the end-of-step state, with nothing pending.
- Split steps compute only the active nodes and the few `TRSK` nodes read before the inverse transform; the other `TRSK` nodes are interpolated. The vertical remap is a split step of its own, after the dynamics, with its own transform.
- Checkpoint version 6 holds the end-of-step state, with nothing pending. It is version 5 without the pending flag (`remap_pending`) and the size of the step taken, which only a checkpoint of the earlier order (D, A, P, R) needed. Version 5 checkpoints are no longer read.
- Simple Physics places the sun at the time of the state it receives; this can differ from the earlier order's time in the last bit.
- With `mode_split`, the velocity update of the free-surface step takes the restricted free-surface gradient, so the coarse velocity is the restriction of the fine one after it too.

`drake`'s dynamic potential-temperature thresholds have a floor ([Section 1.4](#markdown-header-14-drake)): nearly unstratified layers no longer refine the grid on the round-off of their norm. Production `drake` (J6–J8) has 1.2–8 times fewer degrees of freedom with the TKE closure and 11–13 times fewer without, and its results change.

`drake`'s input file now sets 60 vertical layers (`zlevels`), the standard configuration with the J6 coarsest grid ([Section 1.4](#markdown-header-14-drake)).

`climate`'s dynamic velocity thresholds have a floor, `u_floor` = 1 m/s ([Section 1.1](#markdown-header-11-climate)): a start from rest no longer refines nearly the whole grid in its first steps. From rest, J5–J7 at tolerance 0.1 peaks at about 100,000 active wavelets in its first half day instead of 615,000, and its first steps no longer run on the full `max_level` grid; the first half day takes about half the step time. The circulation then has the same grid sizes and costs as before, and the state differs from before only as much as any small change of the first steps makes it differ. Runs resumed from a developed circulation are unchanged.

Flux-restriction support ([Section 7.10](#markdown-header-710-calculations-on-adapted-grid)). No computation that reaches the solution reads a `ZERO` node: the nodes whose trends the flux restriction reads, and the nodes and edges those trends read, are labelled `TRSK`. Results change from the first steps. With `mode_split`, `drake`'s depth-mean velocity changes by about the adaptive error itself (TKE on or off); elsewhere the change is smaller than a round-off perturbation grows to. The error against a run that keeps every wavelet is unchanged.

Velocity norm of the dynamic thresholds. The L1 and L2 norms read only active edges (mask ≥ `ADJZONE`). At the rim of the active zone they also read edges that lead to inactive nodes, whose values nothing keeps sound: one wrong value there would have changed the velocity threshold of the whole layer. Results of `climate` change slightly; `drake`'s did not change in the tests.

Time step and viscosity ([Section 7.14](#markdown-header-714-time-step), [Section 7.12](#markdown-header-712-horizontal-diffusion)).
Results of `climate` and `drake` change; steps are longer:

- New `dt_rule`: `"gershgorin"` (`climate`; `drake` without `mode_split`) bounds the step by each cell's Gershgorin
  factor instead of its shortest edge, 1.53-1.55 times longer. `"baroclinic"` (`drake` with `mode_split`) follows the
  first baroclinic mode, 1.84 times longer with `cfl_baroclinic = 0.4`. `"edge"` remains the default.
- `C_visc` is the diffusion number of the step taken, and is not raised with the longer step.
- New production values per type:
  - `climate`: scalars 0.05 (unchanged), `S_DIVU` 0.30 → 0.25, `S_ROTU` 0.90 → 0.6;
  - `drake`: scalars 0.3 → 0.552, `S_DIVU` 0.5 and `S_ROTU` 0.3 (unchanged).
- Effect, per simulated day:
  - `climate` costs about 1.4 times less;
  - `drake` with `mode_split` costs 1.65 times less;
  - against the one-level-finer truth, `climate` velocity errors are 25 % lower (potential temperature 15 % lower) than
    with the earlier values at the new step, and `drake` velocity errors 14 % lower.

Horizontal diffusion at coarse nodes ([Section 7.12](#markdown-header-712-horizontal-diffusion)): the coarse Laplacians and the divergence of velocity are now the restriction of the finer ones; the flux restriction received them with the wrong sign, which weakened the diffusion of the shortest waves on the coarse side of each refinement boundary. Results of adaptive runs change, by up to twice what a 1e-6 perturbation gives. A run whose grid is complete at every level is unchanged.

Free surface with `mode_split` ([Section 7.13](#markdown-header-713-split-steps)): the source of the elliptic equation uses each level's own flux, as its operator does, instead of a restricted one. `drake` J6–J8 has 7% fewer degrees of freedom and its step is 16% faster. At small time steps the earlier form was unstable; the step can now be reduced. Runs without `mode_split`, `climate` among them, are unchanged.

Coriolis term at the 12 pentagons ([Section 7.9](#markdown-header-79-domain-boundary-cells)): the potential vorticity at the edges next to a pentagon, the poles included, was wrong where a Domain computes it in its halo, by up to 30% for a fluid at rest. Three errors are corrected: the area, Coriolis term and mass of one of the pentagon's triangles, the length of one edge, and a mass flux through an edge of zero length. The first and third date from the first version of the code (March 2015), the second from 16 November 2017. Results of all runs change, adaptive or not, mainly within a few cells of the pentagons; `drake` changes there more than `climate`. Grid sizes and step times do not change. In hexagon VTK files the vorticity at some of the pentagon cells was too large.

Hexagon VTK files, `vtk_grid = "hex"` ([Section 8](#markdown-header-8-paraview-visualization)): each pole cell is now written once per level, by the Domain that owns the pole; it was written five times, once by each Domain that meets there. A complete level l has 10·4<sup>l</sup> + 2 cells. The other cells are unchanged, but their order in the file is not. Triangle files are unchanged.

Regrid ([Section 3.2](#markdown-header-32-checkpointing-and-restarting)). Results are unchanged; steps are faster:

- The grid is rebuilt in memory during a run whenever the patches it stores have grown well beyond those the adapt needs, which frees the others. Until now they were freed only when a checkpoint was saved, and a step costs what the busiest task stores.
- The Domains are distributed over the tasks by the size of their stored data, not by their number of active nodes, at each checkpoint and each regrid.

Free-surface solver ([Section 6.1](#markdown-header-61-barotropic-baroclinic-mode-splitting)). Its tolerances `fine_tol` and `coarse_tol` are run parameters (default 10<sup>-3</sup>, as before), and `drake` reads an optional input line `solver_tol`. Results are unchanged at the default.

TKE closure ([Section 6.2](#markdown-header-62-vertical-turbulent-diffusion-model-and-surface-fluxes)): N<sup>2</sup> is computed from the total buoyancy. It used the perturbation alone, so in `drake`, whose stratification is held in the mean, the closure saw an almost unstratified ocean (N<sup>2</sup> of 10<sup>-9</sup>–10<sup>-8</sup> s<sup>-2</sup> where it is 10<sup>-5</sup>–10<sup>-4</sup>) and mixed through the pycnocline. `drake` with `tke_closure = .true.` changes: the turbulent layer is about 50 m deep instead of about 650–700 m and the kinetic energy is about 7% higher after 1.2 days (J6–J8, 60 layers); the degrees of freedom first fall by up to 25% and are back to their earlier number after 1.2 days. Runs without the TKE closure, and `climate`, are unchanged.

NCAR topography and SSO ([Section 5.2](#markdown-header-52-ncar-topography), [Section 5.3](#markdown-header-53-subgrid-scale-orography)): `nsmth_Laplace` smooths each level of the files made by `make_NCAR_topo`, and the surface pressure follows the smoothed heights; runs stop when the topography file does not match the grid (files made before June 2025 must be made again); with Held-Suarez physics each layer receives its own SSO drag.

Velocity maximum and minimum norms (`"inf"`, `"min"`) read only active edges (mask ≥ `ADJZONE`), as the L1 and L2 norms do; a node without an active edge is left out of the minimum. `jet`, `upwelling`, `tke1d`, `seamount`, `DCMIP2008c5` and `DCMIP2012c4` set their velocity thresholds from the `"inf"` norm. In a 40-step `jet` test with dynamic thresholds the thresholds are unchanged.

Held-Suarez with SSO ([Section 5.3](#markdown-header-53-subgrid-scale-orography)): each layer receives its own drag; every layer received the drag summed over the column. Held-Suarez J6, 30 layers, NCAR topography, `sso = .true.` (with the C4 correction), after one physics step: the SSO velocity change is 7.9e-4 of the rms velocity in layer 1, 1.2e-4 in layer 5 and below 1e-5 above; with the column sum in every layer it was 1.7e-3 at the ground to 7.7e-4 at the top.

SSO parameters ([Section 5.3](#markdown-header-53-subgrid-scale-orography)): `cal_sso_param` reads the four values of each node of the NCAR topography data; it read them with a stride of three, so mu, theta, gamma and sigma mixed values of different nodes and quantities. Held-Suarez J6 with NCAR topography and `sso = .true.` collapsed after one step (mu and sigma up to 1.013e5, the surface pressure); it now runs stably (20 steps tested), with mu up to 5.3 km and sigma up to 0.024. Simple Physics computes the SSO parameters but applies no SSO drag, so its runs are unchanged.

`jet` nudging ([Section 1.6](#markdown-header-16-jet)): the velocity trend of the `DG` and `UP` edges is projected on each edge's own direction; each used the direction of the other. In a 40-step `jet` test the energy log differs from step 9 on.

Free-surface solver ([Section 6.1](#markdown-header-61-barotropic-baroclinic-mode-splitting)): BiCGSTAB returns the initial guess when its initial residual is exactly zero, as for a fluid at rest without forcing; it divided 0 by 0 there. Runs with a nonzero residual are unchanged. Directly tested: BiCGSTAB on a zero right-hand side from a zero initial guess returned NaN after 51 iterations and now returns zero at once. Production `drake` and `climate` are byte-identical.

VTK `OMEGA` ([Section 7.11](#markdown-header-711-diagnostic-variables)): the term B **u**·∇p<sub>s</sub> is the hexagon mean of **u**·∇p<sub>s</sub>. It was computed as a divergence of the edge products (p<sub>head</sub> − p<sub>tail</sub>) u<sub>e</sub>/4, which do not change sign with the edge direction, so half of each hexagon's edges entered with the wrong sign and the term nearly cancelled. The solution is unchanged. `climate` J4–J6 (Simple Physics) after 0.8 day: the rms of `OMEGA` in the lowest layers is 0.6–0.8 Pa/s instead of 0.08–0.1 Pa/s; the top layers (B ≈ 0) are unchanged.

VTK `Velocity_Vertical` (incompressible, [Section 7.11](#markdown-header-711-diagnostic-variables)): w is the layer's material vertical velocity, its height tendency from the mass divergence of the layers below plus **u**·∇z. It was −`OMEGA`/(ρ<sub>0</sub>g) plus the mean of the six edges' slopes times velocity: the first part measured from the top, so it lacked the free-surface tendency, and the six-edge mean is half of **u**·∇z. The solution is unchanged. `drake` J6–J7, 60 layers: the rms of w changes by 4–20%; its correlation with the earlier w is 0.56–0.85 in the bottom layer and 0.90–0.98 above.

VTK `Eta` (incompressible, [Section 7.11](#markdown-header-711-diagnostic-variables)) is the free-surface height. With `mode_split` it was the barotropic variable φη, which is η times the porosity φ in the penalized (land) region; without `mode_split` it was the mass perturbation of layer 1. The solution is unchanged. `drake` with `mode_split`: `Eta` is unchanged where the porosity is 1 (to 1e-9 m) and changes by up to 1.3 mm in the penalized region.

`spherical_harmonics` (`spec_type = "sphere"`): the vorticity spectrum file is `run_id_vort_spectrum_sphere_CCCC_KKKK`, checkpoint and layer. It was named with the layer and an unset string.

`spherical_harmonics` (`spec_type = "sphere"`): the least-squares expansion (SHTOOLS `SHExpandLSQ`) receives latitude and longitude in degrees, as SHTOOLS requires; it received radians, so all points were placed within about 1.6° of (0°N, 0°E) and the sphere spectrum was not that of the field.

`spherical_harmonics` (`spec_type = "latlon"`): the velocity magnitude whose spectrum is computed (`cal_umag`) is sqrt(2K), K the TRiSK kinetic energy; it was sqrt(4K), √2 too large, so the `u` spectra were twice their value.

`make_NCAR_topo` Laplacian smoothing (`nsmth_Laplace` > 0, [Section 5.2](#markdown-header-52-ncar-topography)): each edge's diffusion coefficient uses the mean area of its two cells, so both cells see the same flux and the area integral of the topography is conserved; it used the area of the cell being updated. No topography file changes: the smoothing of each level is overwritten by the restriction that follows it (Section 5.2), so files made with any `nsmth_Laplace` are identical (measured, J05J07, `nsmth_Laplace` 2 and 0). In a test with the smoothing applied after the restriction, the level-6 relative mass error stays at the restriction's 3.0e-6 (it was 1.2e-5 with the old coefficient), and the heights differ from the old coefficient's by up to 5 m (level 6) and 11 m (level 5).

`climate` default thresholds (`default_thresholds = .true.`, [Section 1.1](#markdown-header-11-climate)): the potential-temperature thresholds use the initial profile, the Held-Suarez equilibrium (a constant temperature with `topo_test`), which is the initial state for every physics type. For Simple Physics they used the constant-temperature profile, a different one. Only Simple Physics runs with `default_thresholds = .true.` change: their temperature thresholds are multiplied by 1.107 at the ground, decreasing upwards to 0.702 above the tropopause (30 layers). Runs with dynamic thresholds (`default_thresholds = .false.`, production `climate`) and Held-Suarez runs are unchanged. Production `climate` (dynamic thresholds) is byte-identical.

Vertical diffusion of buoyancy ([Section 6.2](#markdown-header-62-vertical-turbulent-diffusion-model-and-surface-fluxes)): the implicit diffusion acts on the total buoyancy, mean plus perturbation, as N<sup>2</sup> does. It diffused the perturbation alone, so the stratification `drake` holds in the mean was never mixed. `drake` with `vert_diffuse = .true.` changes. With the TKE closure (J6–J8, 60 layers, from the same state at day 5), after one day the top layer is 6×10<sup>-7</sup> m/s<sup>2</sup> less buoyant and the layers at 60–80 m are up to 4×10<sup>-7</sup> m/s<sup>2</sup> more buoyant, turbulence reaches 60 m (median) instead of 50 m, the velocity differs by 3.3% (relative L2; a 10<sup>-6</sup> perturbation differs by 0.02%), the kinetic energy is 0.4% lower and the degrees of freedom are 24% fewer at day 6 (6% fewer over the day). The mixed-layer depth and the pycnocline do not move. Without the TKE closure the change is smaller (velocity 7×10<sup>-5</sup> after 6 hours, 80 times a 10<sup>-6</sup> perturbation; kinetic energy and degrees of freedom unchanged). `climate` is byte-identical.

TKE closure ([Section 6.2](#markdown-header-62-vertical-turbulent-diffusion-model-and-surface-fluxes)): the shear production uses the vector shear (∂u/∂z)<sup>2</sup> + (∂v/∂z)<sup>2</sup>. It used the square of the difference of the speeds between layers, which misses a current that turns with depth. `drake` with the TKE closure mixes deeper (J6–J8, 60 layers, one day from day 5): turbulence reaches 88 m at the 90th percentile instead of 78 m, the velocity differs by 7.8% (a 10<sup>-6</sup> perturbation by 0.02%), the kinetic energy is 1.6% lower and the degrees of freedom 5% fewer at day 6. Runs without the TKE closure are unchanged.

Vertical viscosity ([Section 6.2](#markdown-header-62-vertical-turbulent-diffusion-model-and-surface-fluxes)): the eddy viscosity of an edge is the mean of the values at its two end nodes; it was the value at the node that owns the edge. With the TKE closure, the turbulent kinetic energy and the eddy viscosity are exchanged between Domains before they are read, so no Domain reads a stale halo value. `drake` with the TKE closure (J6–J8, 60 layers, one day from day 5): the velocity differs by 0.5% (a 10<sup>-6</sup> perturbation by 0.02%), the buoyancy profiles and kinetic energy are unchanged, and the degrees of freedom are 7% fewer at day 6.

Wind stress in `drake` ([Section 6.2](#markdown-header-62-vertical-turbulent-diffusion-model-and-surface-fluxes)): the stress enters as the kinematic flux φ<sub>e</sub>τ/ρ<sub>0</sub> over the top layer in both the implicit and the explicit (one or two layers) paths, as in NEMO, MOM6 and ROMS. The implicit path also divided it by the porosity of the owner node, so penalised (land) edges were forced up to 1/φ = 3.3 times harder. `drake` changes only near the land: from rest (J6–J7, 60 layers, TKE closure, 0.3 days) the top-layer velocity changes by 55% over land, where it is about 1% of the ocean's, by 1.8% within 1.5° of the coast, by 0.03% 1.5–5° from it and by 10<sup>-5</sup> in the open ocean; the degrees of freedom change by 0.3%.

Fixes that leave production `drake` (60 layers, TKE closure, Q_sr = 0) and `climate` unchanged:

- The surface solar flux Q_sr was absorbed in the top layer twice: once at the surface and again as part of the radiation profile. Each layer now absorbs what enters its top less what leaves its base, so a column absorbs Q_sr once (it absorbed 1.6 Q_sr with a 200 m absorption depth). Runs with Q_sr ≠ 0 change.
- Enhanced vertical diffusion (`enhance_diff`) acts only where the column is unstable, N<sup>2</sup> ≤ −10<sup>-12</sup> s<sup>-2</sup>, as in NEMO; it also acted on neutral or barely stable layers (N<sup>2</sup> < +10<sup>-12</sup>).
- With `mode_split`, the TKE closure's surface boundary uses the free surface η; it used the stored value, which is φη where the porosity φ is not 1.
- The TKE closure with two layers no longer writes outside its arrays.
- `drake` with one layer adapts: its potential-temperature threshold was zero, which kept the whole grid at the finest level.
- `drake` with the ETOPO coast (`etopo_coast`) penalises the velocity edges as well as the nodes; land edges were not penalised.

##### WAVETRISK 2.5
The adaptive checkpoint implementation was significantly revised to improve scalability, robustness, and storage efficiency.

- Replaced per-rank checkpoint files with a single shared MPI-IO checkpoint, written collectively using MPI_File_write_at_all.
- Added a checkpoint directory stored in the file header, containing the computational load, byte offset, and serialized size of every global domain.
- Broadcast checkpoint directory metadata after writing, allowing immediate load-based redistribution without rereading the checkpoint directory.
- On restart, read the checkpoint directory to recover domain loads, offsets, and record sizes before redistributing domains and loading their data with MPI-IO.
- Improved robustness through additional overflow checks and MPI error handling.
- Fast compression/decompression of checkpoints using `zstd`.
- Added MPI synchronization before compression, before restart, and before temporary file deletion to ensure safe operation on all ranks.

Faster .vtk data file compression by replacing serial gzip compression with parallel `pigz` for VTK archive creation.

Removed support for `Charm++/AMPI`. Supporting AMPI required PIEglobal-based global variable privatization and an additional execution model that could not be maintained reliably for the adaptive code architecture, particularly for multi-node execution.

Removed serial option (mpi only).

Modernized the MPI communication module through consistent use of explicit interfaces, intent, private/public encapsulation, and explicit module dependencies.

Consolidated common communication interfaces by reusing shared abstract interfaces instead of duplicated definitions.
##### WAVETRISK 2.4
- Separate physics module for use with WAVETRISK-ATMOSPHERE
- Simple dry physics option (Hourdin 1993).
- Redefined the Held-Suarez physics as an option in the physics module.
- Subgrid scale orography parameterization ([Lott and Miller 1997](http:doi.org/10.1002/qj.49712353704), [Japanese Meteorological Agency 2019](http://www.jma.go.jp/jma/jma-eng/jma-center/nwp/outline2019-nwp/pdf/outline2019_03.pdf)).
- Multiscale topography based on the NCAR global topography model.
- WAVETRISK now saves all vertical layers directly as .vtk (paraview) format files  on a single adaptive triangular grid (instead of one grid for each resolution level).
- Post-processing is now handled using dedicated python scripts which use the saved .vtk data files (instead of using matlab).
- Layer data can be easily assembled into a full longitude-latitude-P/Ps three-dimensional uniform grid for visualization of data analysis.
##### WAVETRISK 2.3
- Full multigrid elliptic solver on adaptive grid.
- Removal of implicit horizontal diffusion option.
##### WAVETRISK 2.2
- Dynamic load balancing and automatic checkpointing using `charm++/AMPI`. 
##### WAVETRISK 2.1
- Spherical harmonics test case and associated matlab m-file for computing power spectra.
- Ocean modelling test cases.
- Vertical diffusion for ocean modelling using a TKE closure similar to that used in `NEMO`.
- Option of implicit time step for horizontal diffusion.
- Option of semi-implicit barotropic-baroclinic time integration for `WAVETRISK-OCEAN`.
- Adaptive multigrid solver, using scheduled relaxation Jacobi (SRJ) iterations.

##### WAVETRISK 2.0
- 3D hydrostatic extension of original 2D spherical code `WAVETRISK 1.0`.

##### WAVETRISK 1.0
- 2D shallow water equations on the sphere. 
- Implemented in `fortran 2003` and parallelized using `mpi`.  
- Hybrid tree-patch data structure where the patch size can be chosen to optimize performance (`4x4` is typical).
- Includes load balancing at each checkpoint write.

##### WAVETRISK 0.1
- 2D shallow water equations on the plane. Implemented in `matlab`.

## Contents 
[1. Standard test cases](#markdown-header-1-standard-test-cases)
>[1.1 climate](#markdown-header-11-climate)   
>[1.2 DCMIP2008c5](#markdown-header-12-dcmip2008c5)  
>[1.3 DCMIP2012c4](#markdown-header-13-dcmip2012c4)  
>[1.4 drake](#markdown-header-14-drake)  
>[1.5 flat projection data](#markdown-header-15-flat-projection-data)     
>[1.6 jet](#markdown-header-16-jet)  
>[1.7 make NCAR topo](#markdown-header-17-make-ncar-topo)    
>[1.8 seamount](#markdown-header-18-seamount)     
>[1.9 spherical harmonics](#markdown-header-19-spherical-harmonics)    
>[1.10 tke1d](#markdown-header-110-tke1d)     
>[1.11 upwelling](#markdown-header-111-upwelling)
   
[2. Compiling](#markdown-header-2-compiling)      
>[2.1 Load balancing](#markdown-header-21-load-balancing)        
>[2.2 Optimization](#markdown-header-22-optimization)  
>[2.3 Coarsest grid](#markdown-header-23-coarsest-grid)   
>[2.4 Examples](#markdown-header-24-examples)    

[3. Running](#markdown-header-3-running)  
>[3.1 How to prepare working directory](#markdown-header-31-how-to-prepare-working-directory)  
>[3.2 Checkpointing and restarting](#markdown-header-32-checkpointing-and-restarting)    
>[3.3 Running a test case](#markdown-header-33-Running-a-test-case)  

[4. Post-processing](#markdown-header-4-post-processing)  
>[4.1 Viewing spherical data with paraview](#markdown-header-41-viewing-spherical-data-with-paraview)   
>[4.2 Data analysis of vtk files using python scripts](#markdown-header-42-data-analysis-of-vtk-files-using-python-scripts)   
>[4.3 Spherical harmonics global and local spectral analysis](#markdown-header-43-spherical-harmonics-global-and-local-spectral-analysis) 

[5. Atmosphere model specifics](#markdown-header-5-atmosphere-model-specifics)   
>[5.1 Physics models for the atmosphere](#markdown-header-51-physics-models-for-the-atmosphere)  
>[5.2 NCAR topography](#markdown-header-52-ncar-topography)    
>[5.3 Subgrid scale orography](#markdown-header-53-subgrid-scale-orography)  

[6. Ocean model specifics](#markdown-header-6-ocean-model-specifics)     
>[6.1 Barotropic-baroclinic mode splitting](#markdown-header-61-barotropic-baroclinic-mode-splitting)  
>[6.2 Vertical turbulent diffusion model and surface fluxes](#markdown-header-62-vertical-turbulent-diffusion-model-and-surface-fluxes)     
>[6.3 Penalization of solid boundaries](#markdown-header-63-penalization-of-solid-boundaries)  

[7. Model details](#markdown-header-7-model-details)     
>[7.1 Prognostic variables](#markdown-header-71-prognostic-variables)   
>[7.2 Parameters](#markdown-header-72-parameters)  
>[7.3 Horizontal coordinates](#markdown-header-73-horizontal-coordinates)   
>[7.4 Vertical coordinates](#markdown-header-74-vertical-coordinates)   
>[7.5 Horizontal grid structure](#markdown-header-75-horizontal-grid-structure)  
>[7.6 Basic grid data types](#markdown-header-76-basic-grid-data-types)  
>[7.7 Grid elements](#markdown-header-77-grid-elements)   
>[7.8 Indexing of grid elements and neighbours](#markdown-header-78-indexing-of-grid-elements-and-neighbours)     
>[7.9 Domain boundary cells](#markdown-header-79-domain-boundary-cells)   
>[7.10 Calculations on adapted grid](#markdown-header-710-calculations-on-adapted-grid)     
>[7.11 Diagnostic variables](#markdown-header-711-diagnostic-variables)  
>[7.12 Horizontal diffusion](#markdown-header-712-horizontal-diffusion)  
>[7.13 Split steps](#markdown-header-713-split-steps)  
>[7.14 Time step](#markdown-header-714-time-step)

[8. Paraview visualization](#markdown-header-8-paraview-visualization)     
>[ 8.1 Selecting objects to display](#markdown-header-81-selecting-objects-to-display)  
>[ 8.2 Overlaying topography](#markdown-header-82-overlaying-topography)   
>[ 8.3 Display time](#markdown-header-83-display-time)  
>[ 8.4 Display text](#markdown-header-84-display-text)  
>[ 8.5 Edit color bar](#markdown-header-85-edit-color-bar)  
>[ 8.6 Number format](#markdown-header-86-number-format)  
>[ 8.7 Surface plots](#markdown-header-87-surface-plots)  
>[ 8.8 Slices through 3D data](#markdown-header-88-slices-through-3d-data)  
>[ 8.9 Set axes (clip)](#markdown-header-89-set-axes)  
>[ 8.10 Transform data](#markdown-header-810-transform-data)  
>[ 8.11 Save current view point](#markdown-header-811-save-current-view-point)  
>[ 8.12 Python scripting](#markdown-header-812-python-scripting)  
>[ 8.13 Save figure](#markdown-header-813-save-figure)  
>[ 8.14 Save animation](#markdown-header-814-save-animation)  
>[ 8.15 Save state](#markdown-header-815-save-state)  

[9. VTK data analysis](#markdown-header-9-VTK-data-analysis) 

<a id="markdown-header-1-standard-test-cases"></a>
## 1. Standard test cases
Test cases are defined in separate subdirectories of `test/` (e.g. `test/climate`).  Each test case consists of three files:
1. The main program (e.g. `climate.f90, drake.f90`). This file specifies parameters and sub-models that are likely to be fixed for the given test case.  It also includes the time stepping loop, initializations and specifies output.
2. A file setting various case-specific properties: `test_case_module.f90` (sets initial conditions, defines the vertical grid, defines and reads/prints parameters for this test case).
3. An example input parameter file: file `test_case.in`. This file is test-case specific and defines parameters that are likely to be modified for different runs.
New test cases can be defined by including a new sub-directory in `~/wavetrisk_hydrostatic/test` and adding the three files above.
<a id="markdown-header-11-climate"></a>
### 1.1 climate  
Climate simulation for global atmosphere using Held and Suarez (1994) or Simple Physics (Hourdin 1993) subgrid scale model. Can also use multiscale NCAR topography. See [Section 5](#markdown-header-5-atmosphere-model-specifics)  for details of the sub-models. 

With dynamic thresholds (`default_thresholds = .false.`) each variable's threshold in layer k is `tol` times its L2 norm in that layer, and in `climate` only the velocity refines the grid. A run starts from rest, so the velocity norms start at zero and `tol` times them would refine nearly the whole grid until the circulation develops. `set_thresholds_case` therefore holds each layer's velocity threshold to at least `tol` times `u_floor` (set in `climate.f90`, default 1 m/s): threshold(u,k) = `tol` · max(‖u<sub>k</sub>‖, `u_floor`), with ‖u<sub>k</sub>‖ the layer's area-weighted root-mean-square velocity (each node's from its own active edges only, mask ≥ `ADJZONE`). The floor acts only while a layer's root-mean-square velocity is below `u_floor`, during the first tenth of a day or so of a start from rest; a developed circulation has at least about 2 m/s in every layer, and its thresholds are then `tol` times the norm exactly. With the floor the initial grid follows the mass and potential-temperature thresholds rather than refining to `max_level`. `u_floor = 0` switches the floor off. The mass and potential-temperature thresholds need no floor: their norms are those of the full fields, never small.

With default thresholds (`default_thresholds = .true.`) the thresholds are fixed scales of each layer, set once in `initialize_thresholds_case`: `tol` times the layer's reference mass ρΔz (from the vertical grid at the standard sea-level pressure) for the mass, `tol` times ρΔz θ<sub>0</sub>(p) for the potential temperature, and `tol` times `u_0` for the velocity. θ<sub>0</sub>(p) is the initial potential temperature at the equator, the Held-Suarez equilibrium profile (a constant temperature with `topo_test`), because every physics type starts from that state; the thresholds then measure the departures from the state the run starts in.
<a id="markdown-header-12-dcmip2008c5"></a>
### 1.2 DCMIP2008c5  
DCMIP 2008 test case 5: mountain-induced Rossby wave
<a id="markdown-header-13-dcmip2012c4"></a>
### 1.3 DCMIP2012c4  
DCMIP 2012 test case 4: baroclinic instability (Jablonowski and Williamson 2006, QJR Meteorol Soc 2006, 132, 2943–2975).
<a id="markdown-header-14-drake"></a>
### 1.4 drake 
Simplified Drake passage test case on a small planet (inspired by [Ferreira, Marshall and Rose (2011)](https://doi.org/10.1175/2010JCLI3580.1). Used to investigate western boundary current generated turbulence ([Kevlahan and Poulin 2022](http:doi.org/10.1175/JPO-D-21-0318.1)). 

The standard configuration is J6-J8 with 60 vertical layers. The input file `test/drake/test_case.in` sets `max_level = 8` and `zlevels = 60`. The coarsest grid is a compile option ([Section 2.3](#markdown-header-23-coarsest-grid)); the standard one is `param_J6`, with 640 Domains, for up to 640 tasks:

    make TEST_CASE=drake PARAM=param_J6

With dynamic thresholds (`default_thresholds = .false.`) each variable's threshold in layer k is `tol` times its L2 norm in that layer. Below the pycnocline the buoyancy is zero (or nearly so), and the norm of the potential temperature Θ is then round-off, so `tol` times it would refine the grid on round-off. `set_thresholds_case` therefore holds each layer's Θ threshold, per unit of mass, to at least `theta_floor` = 10<sup>-3</sup> times the column's largest: threshold(Θ,k) ≥ `theta_floor` · max<sub>j</sub>(threshold(Θ,j)/‖μ<sub>j</sub>‖) · ‖μ<sub>k</sub>‖. Only nearly unstratified layers reach the floor (in production `drake`, layers 1 and 2: any value between about 10<sup>-6</sup> and 0.09 floors the same layers), so the grid follows the velocity and the stratified layers. The mass thresholds need no floor, and the velocity's threshold is zero only at a start from rest, where the first step's grid is refined on purpose.
<a id="markdown-header-15-flat-projection-data"></a>
### 1.5 flat projection data   
No longer included. Use the python scripts that process the vtk data files instead (see [Section 4.2](#markdown-header-42-data-analysis-of-vtk-files-using-python-scripts)).
<a id="markdown-header-16-jet"></a>
### 1.6 jet  
Baroclinic jet test case based on the beta plane configuration in Soufflet et al (Ocean Modelling 98, 36-50, 2016). Used in [Kevlahan and Lemarié (2022)](http:doi.org/10.5194/gmd-15-6521-2022). With `tau_nudge` > 0 the zonal means of buoyancy and velocity are nudged towards their initial values; each edge's velocity trend is the projection of the zonal and meridional trend on that edge's own direction.
<a id="markdown-header-17-make-ncar-topo"></a>
### 1.7 make NCAR topo
Computes and saves NCAR topography data (see [Section 5.2](#markdown-header-52-ncar-topography)). 
<a id="markdown-header-18-seamount"></a>
### 1.8 seamount  
Seamount test case evaluates pressure gradient error (Beckmann and Haidvogel 1993). An isolated Gaussian bathymetry with flat isopycnals and hybrid sigma coordinates in z (vertical levels not aligned with isopycnals). Used in [Kevlahan and Lemarié (GMD 15 2022)](http:doi.org/10.5194/gmd-15-6521-2022).
<a id="markdown-header-19-spherical-harmonics"></a>
### 1.9 spherical harmonics 
Uses SHTOOLS package to compute global and local spherical harmonics power spectra from checkpoint data interpolated to a uniform grid and projected to a uniform latitude longitude grid ([Wieczorek  and F. J. Simons 2007](http:/doi.org/10.1007/s00041-006-6904-1)). 
<a id="markdown-header-110-tke1d"></a>
### 1.10 tke1d
Implements two 1D test cases for TKE closure scheme for vertical diffusion:
Kato and Phillips (1969) boundary layer thickening due to wind stress forcing (no bottom friction)
Willis and Deardorff (1974) free convection due to surface heat flux (no wind stress, no bottom friction)
see also Zilitinkevich, 1991; Mironov et al., 2000)
<a id="markdown-header-111-upwelling"></a>
### 1.11 upwelling 
Simple wind-driven upwelling/downwelling in a periodic zonal channel. An extension to the sphere of a test case used in ROMS and CROCO. Used in [Kevlahan and Lemarié (GMD 15 2022)](http:doi.org/10.5194/gmd-15-6521-2022).

<a id="markdown-header-2-compiling"></a>
## 2. Compiling
The compile options and their default values are given at the start of the `Makefile`. Note that WAVETRISK requires the gnu compiler collection. WAVETRISK is generally Fortran 2008 compliant. WAVETRISK requires the lapack and netcdf libraries (and shtools/fftw for the spherical harmonics post-processing test case).

The standard compiler is `gfortran`. 

`netcdf`, `lapack` and `mpi` are also required (e.g. `openmpi`, `mpich` or `mvapich`). `fftw` is required for the analysis test case `spherical_harmonics`. At run time `zstd` is required for checkpoints and GNU tar (`gtar`) for the compressed vtk archives (`pigz` is used for parallel compression if it is available).

On bbserv, load the same modules to compile and to run:
<pre>
<code>
    module --force purge; module load spack/1.2 gcc/16.2.0 mvapich/4.1 openblas netcdf-fortran
</code>
</pre>
Add `shtools` for the test case `spherical_harmonics`. The Python post-processing scripts need `spack/1.2 gcc/16.2.0 mvapich/4.1 python-sci` instead. The `Makefile` takes LAPACK from OpenBLAS if the `openblas` module is loaded, and from netlib if the older `netlib-lapack` module is loaded. Set `OPENBLAS_NUM_THREADS=1` in run scripts, since each MPI task needs only one thread.

<a id="markdown-header-21-load-balancing"></a>
### 2.1 Load balancing   
WAVETRISK automatically rebalances the computational load statically at each checkpoint and each regrid ([Section 3.2](#markdown-header-32-checkpointing-and-restarting)) using a simple next fit algorithm. A Domain's weight is the size of its stored data (its record in the checkpoint directory), which follows the patches it stores: every loop of a step runs over them, active or not. Before December 2026 the weight was the number of active nodes. The Domains cannot be split, so with few Domains per task the balance stays coarse: with as many tasks as Domains, or more, each task holds one Domain (or none).

<a id="markdown-header-22-optimization"></a>
### 2.2 Optimization  
The default, `DEBUG=false`, is an optimized release build: `-O2 -g -march=native -ffp-contract=off` with link-time optimization (`-flto=auto`) at compile and link. There are two debug options: `DEBUG=check` provides extensive debugging checks on generic machines. `DEBUG=asan` includes `-fsanitize=address`, which adds an Address Sanitizer to catch runtime memory errors like out-of-bounds array access, stack/heap overflows, and use-after-free bugs with detailed reports and line numbers.

`-ffp-contract=off` stops the compiler from fusing multiplies and adds. With fusion, results depend on inlining and loop structure, so equivalent code compiled differently would not give byte-identical results. Avoid `-O3`, which has caused incorrect results and crashes in WAVETRISK.

The Simple Physics package is compiled with `PHYS_F90FLAGS` (default `-std=f2003 -O2 -g -march=native -ffp-contract=off`). It is always compiled in double precision (`-fdefault-real-8 -fdefault-double-8`, kept apart from `PHYS_F90FLAGS`). Test cases that use it (`climate` and `spherical_harmonics`) build it automatically before the main program, and `make clean` removes it. The library is rebuilt when its sources or its flags change (the flags are recorded in its `obj/.f90flags`).

**Boundary exchange and RHS.** Since 2.6 the boundary exchange and the RHS (trend) computation are organized for speed, with results byte-identical to the earlier code, in every configuration:
- boundary exchange routes are cached and reused until the communication structure changes after grid adaptation;
- the horizontal diffusion pre-pass and the fine-to-coarse level loop of `trend_ml` are evaluated for all vertical layers together, so that each level exchanges the data of all layers in one round (the arithmetic for each layer is unchanged);
- the parent velocity source is computed in a single sweep.

<a id="markdown-header-23-coarsest-grid"></a>
### 2.3 Coarsest grid  
The coarsest grid is set by the compile option `PARAM=param_Jn`, where `n = 4, 5, 6, 7, or 8` is the number of subdivisions of the icosahedron. 

The maximum number of computational cores must be less than or equal to the number of domains, i.e. <code>Ncore <= N_GLO_DOMAIN = 10 2<sup>2 DOMAIN_LEVEL</sup></code>.

Since `DOMAIN_LEVEL = MIN_LEVEL - (PATCH_LEVEL+1)`, larger `MIN_LEVEL` or smaller `PATCH_LEVEL` allows more cores to be used.  For inhomogeneous problems (i.e. unbalanced) it is best to set `PATCH_LEVEL=2` and use a larger `MIN_LEVEL` while for homogeneous (i.e. well-balanced) problems it is more efficient to choose a larger `PATCH_LEVEL`. For example, if `MIN_LEVEL= 7` and `PATCH_LEVEL = 4` then up to 160 cores may be used, while if `PATCH_LEVEL = 2` then up to 2560 cores may be used. These options are set in the files `src/param_Jn.f90`.

**More Domains at the same coarsest grid: computational-root layouts.** In the layouts above (`param_Jn`), the root patch of each Domain is a non-computational level `ROOT_LEVEL = MIN_LEVEL - 1`, so the number of Domains, and with it the number of tasks, is limited to <code>10 2<sup>2 DOMAIN_LEVEL</sup></code>. A computational-root layout has `ROOT_LEVEL = MIN_LEVEL`: the same coarsest grid and the same `PATCH_LEVEL`, with `DOMAIN_LEVEL` one larger, so four times as many Domains. Each Domain of `param_Jn` becomes four Domains, one per child of its root patch. The layout files are

| `PARAM` | coarsest grid | Domains = maximum tasks | `PATCH_SIZE` | same grid as |
|---|---|---|---|---|
| `param_J4_160`  | J4 | 160  | 4  | `param_J4` (40 Domains) |
| `param_J5_640`  | J5 | 640  | 4  | `param_J5` (160 Domains) |
| `param_J6_2560` | J6 | 2560 | 4  | `param_J6` (640 Domains) |
| `param_J7_2560` | J7 | 2560 | 8  | `param_J7` (640 Domains) |
| `param_J8_2560` | J8 | 2560 | 16 | `param_J8` (640 Domains) |
| `param_J9_2560` | J9 | 2560 | 32 | `param_J9` (640 Domains) |

For example, J4J7 runs on up to 160 tasks with `PARAM=param_J4_160`, where `param_J4` allows 40. For `drake` the standard layout is `param_J6` (640 Domains); `param_J6_2560` is for more than 640 tasks. A layout for another `param_Jn` is made the same way: copy it, add one to `DOMAIN_LEVEL` and set `ROOT_LEVEL = MIN_LEVEL`. The number of tasks may be any number up to the number of Domains, as for the other layouts; a restart may use a different number of tasks.

The coarsest grid of a computational-root layout is the grid of the corresponding `param_Jn`, node for node and bit for bit, for every `optimize_grid` but `XU_GRID`. It is made at start-up from the same grid files (`grids/<grid_type>_WT_<MIN_LEVEL-1>` for `DATA_GRID`) and the test case's radius and rotation rate: no other files are needed, and nothing has to be prepared before a run. To do so, every task builds the coarsest two levels of every Domain of the `param_Jn` layout, one Domain at a time, keeps what its own Domains need and frees the rest. This adds to the start-up time and memory of each task. Measured with all Domains on one task, the most any task does (one Zen 3 core, production release build): 0.25 s at J5, 1.7 s at J6, 3.2 s at J7, 9.1 s at J8 and 32 s at J9. Every checkpoint save restarts the model from the checkpoint it has just written, and load balancing may then move Domains between tasks: a task keeps what it built, reuses the coarsest level of the Domains it still has and builds only that of the Domains moved to it. What it keeps for the run takes 2 MB at J5, 9 MB at J6, 21 MB at J7, 50 MB at J8 and 130 MB at J9, plus 43 kB (`PATCH_SIZE` 4) to 736 kB (`PATCH_SIZE` 32) per Domain of the task. Measured on whole Zen 3 nodes (`drake` and `climate`, medians): an in-run restart makes the coarsest level in 0.07–0.23 s at J6 (160 and 320 tasks) instead of 1.3–1.4 s, and in 1.7 s at J7 (160 tasks, with nearly every Domain moved) instead of 3.0 s. Restarts at J8 and J9 were not measured; a restart never does more than the start-up build. `XU_GRID` (an iteration over the whole grid) is not supported: the run stops with a message.

The finest allowable grid is set by the parameter max_level in the input file (e.g. `test_case.in`). The finest grid actually used changes dynamically and depends on the solution and the tolerance parameter tol.

There are three options for the coarsest grid, set by the parameter `optimize_grid`:
<pre>
<code>
    optimize_grid = NO_OPTIM    triangle edge bisection
    optimize_grid = XU_GRID     optimized for Laplacian
    optimize_grid = DATA_GRID   optimized for consistency of TRiSK operators
</code>
</pre>
`XU_GRID` (Xu, Int J Comput J, 16(1), 75-93 2006) produces a spherical triangulation that is optimal for the Laplace-Beltrami operator in the sense that the approximation of the discrete mean curvature is exact and the error of the Laplace-Beltrami operator is minimal.

`DATA_GRID` uses an optimized coarse grid with file prefix selected by `grid_type`. The default value `grid_type = HR95JT` uses spherical triangulations (Heikes and Randall 1995, Monthly Weather Rev 123, 1881-1887) that are consistent for the Laplace and flux-divergence operators on the sphere. Laplace, Jacobian and flux-divergence operators have approximately second-order accuracy. Other optimized icosahedral subdivision grids can be added by converting a complete list of vertices to WAVETRISK format using `~/data/vertices2wavetrisk.f90` (run `data/Makefile` to compile). 

The finer grids are then generated by simple edge bisection from the coarsest grid.
<a id="markdown-header-24-examples"></a>
### 2.4 Examples   
To compile the `climate` test case with `J5` (2°) as the coarsest grid resolution:
<pre>
<code>
    make TEST_CASE=climate PARAM=param_J5
</code>
</pre>
!! Always do "make clean" when compiling a new test case and when you modify the test case !!

<a id="markdown-header-3-running"></a>
## 3. Running  
<a id="markdown-header-31-how-to-prepare-working-directory"></a>
### 3.1 How to prepare working directory  
Initial steps (using test case climate as an example).  

1. cd to the working directory (`mkdir` if necessary), where working directory is where the code will be run.
2. Provide symbolic links to all files required for execution:
<pre>
<code>
    ln -s wavetrisk_hydrostatic/bin/climate
</code>
</pre>

3. Provide a symbolic link to the optimized grids (if `optimize_grid=DATA_GRID`):
<pre>
<code>
    ln -s path-to-grids
</code>
</pre>

The optimized grids are provided in compressed format in `data/grids.tar.xz`.

4. Copy input parameters file and edit as appropriate:
<pre>
<code>
    cp wavetrisk_hydrostatic/test/climate/test_case.in .
</code>
</pre>

If running with bathymetry data (e.g. incompressible tsunami test case) you need to provide a symbolic link to the ETOPO data:
<pre>
<code>
    ln -s ../extern/bathymetry/2arcminutes.smoothed bathymetry (to use 2 arcminute etopo topography data)
</code>
</pre>
See [Section 5.2](#markdown-header-52-ncar-topography) for instruction on how to use NCAR global topography data.
5. Ensure that `gtar` is installed (required for file tar-ing and compression).

<a id="markdown-header-32-checkpointing-and-restarting"></a>
### 3.2 Checkpointing and restarting  
The code checkpoints the data at an interval defined by the test case.  The checkpoint module serializes each domain and writes one compressed archive. Rank zero streams the payloads into a temporary file. Before publication, the ranks compare the decompressed archive against the in-memory directory and every payload byte. The verified archive is renamed into place.

This build writes checkpoint version 6 and reads versions 1 and 6. Any other version stops the restart with `read_checkpoint_directory: checkpoint version N is not supported: this build reads versions 1 and 6`; version 5 stops it with a message saying that version 5 is no longer read. Versions 2 to 5 were written only by development builds of December 2026 (version 5 by those up to main 38a9ffcf4, which still read it); earlier executables stop with `unsupported version` when given a version 6 checkpoint. When both compressed and uncompressed files exist, the compressed archive is authoritative.

**Version 6.** Each Domain's record holds, with the model clock, the vertical remap counter. A checkpoint holds the end-of-step state, the grid the adapt just set, with nothing pending ([Section 7.13](#markdown-header-713-split-steps)). The record also holds the values of the coarsest computed level (`MIN_LEVEL`), which lies above the root: the restart starts the inverse wavelet transform from them. In a computational-root layout (`ROOT_LEVEL = MIN_LEVEL`, [Section 2.3](#markdown-header-23-domains-and-tasks)) `MIN_LEVEL` is the root itself: its values are the record's coarsest-scale solution, nothing is added, and the restart starts the inverse transform at `MIN_LEVEL`. A run that saves, or restarts from its own checkpoint, therefore continues exactly as one that does not. Each run writes checkpoint 0 after its initial adaptation and restarts from it, and a save during a run is followed by such a restart. The restart checks that the Domains' clocks, step and output counters and remap counters agree. The size of the step taken (`dt_taken` in `main_mod`, which `print_log` reports) is not saved: a restart during a run leaves it unchanged, and a new process takes a step before it logs. A fresh Simple Physics restart uses the surface and soil temperatures restored from the checkpoint.

**Version 5** (December 2026 builds up to main 38a9ffcf4). Version 6 plus, after the remap counter, a flag for pending split steps and remap (`remap_pending`) and the size of the step taken before the save. Builds of the earlier step order (D, A, P, R) saved after the adapt, before the step's split steps and remap (`remap_pending` = 1), and the restart ran them; builds of the order P, D, R, A wrote it 0. Version 5 is no longer read: resume such a checkpoint with a build that reads it.

**Version 1** (WAVETRISK 2.6 and earlier). The record holds the clock alone. For an exact continuation of such a run, set `WAVETRISK_LEGACY_IREMAP` to its known positive remap counter at the checkpoint; if omitted, the reader reports the counter it uses. Nothing is pending at a version 1 restart, and `MIN_LEVEL` is rebuilt from the root and the wavelets, exact only to round-off.

A restart keeps the time counter `itime` saved in the checkpoint unless `time_end` has changed; recomputing it from the time was off by up to several hundred ticks once the counter passed 2<sup>53</sup>. The step number in the step lines is not affected. The adaptive thresholds of layers outside `1:zlevels` (soil layers, a free surface layer) are saved as 0; they are not used. If every Domain load saved in a checkpoint is zero, the restart splits the Domains equally between the tasks, as a fresh start does.


When a checkpoint is written during a run, the run is restarted immediately from the saved checkpoint. This allows for parallel load balancing and pruning of the adaptive data structure by deleting inactive patches. A run can be restarted from a saved checkpoint.
After a save, values at inactive nodes next to pruned patches may differ from those of a run without the save; the solution is unaffected.

Note that patches that do not include significant cells (i.e. cells in the active zone plus the adjacent zone) are deleted from the data structure only when the grid is rebuilt: at a checkpoint or at a regrid (below).  Until then these non-significant cells (labelled with mask `ZERO`) are retained.   A checkpoint+restart therefore changes the adaptive data structure.

**Regrid.** The adapt adds patches as the active region grows or moves, but never removes any, and every loop of a step runs over all stored patches. Between saves the stored grid therefore grows to several times the one the adapt needs (by the end of 300 steps the adaptive J5–J7 `climate` benchmark stores 99% of the uniform J7 grid), and a step costs what the busiest task stores. `main_mod/time_step` therefore rebuilds the grid during a run, at the point of a step where a checkpoint would be saved: `dump_adapt_mpi` serializes the Domains as for a checkpoint but keeps the records in memory, and `restart` reloads them on the new Domain distribution (`checkpoint_mod/load_from_memory`: each task receives its Domains' records from the tasks that held them, by `MPI_Alltoallv`). Nothing is written to disk except a task-local scratch file of the received records, and nothing is compressed or exported. As for a save, the run continues exactly as one that does not regrid: the solution, the grid the adapt chooses and the thresholds are bit for bit those of a run without regrids. Only the inactive patches stored and the Domain distribution differ.

`main_mod/regrid_due` regrids when, since the last regrid, the stored nodes have grown by the factor `regrid_ratio` either over all tasks (the grid grew) or on the busiest task per active node of the grid (the active grid shrank, or moved between tasks), and at the first check of a run before any regrid. It never regrids in the first `regrid_gap` steps after a load (the start of a run, a save or a regrid): this bounds the regrid frequency and avoids the first step after a resume from a version 1 checkpoint, whose restart rebuilds the coarsest computed level only to round-off. Both are run parameters in `shared_mod`, which a test case may set: `regrid_ratio = 1.3` and `regrid_gap = 10` by default; `regrid_ratio <= 0` turns the regrid off. Each regrid logs `Regrid at step N: stored nodes before -> after`. A regrid takes 0.1–0.4 s at 160 tasks (a save 10–40 s) and needs, for the time of the reload, memory for up to three copies of the task's serialized Domains.

Even though non-significant patches are deleted, the adaptive grid always ensures the at least the 4 nearest neighbours of significant cells (i.e. cells outside the adjacent zone) are included in each direction. This allows computation of operators that require at most 5 nearest  neighbours. Any such neighbours that are not significant have the mask value `ZERO`. The inverse wavelet transform onto the adaptive grid ensures these `ZERO` cells have correct data (by interpolation). The trend is computed on the `ADJZONE` mask plus the nearest two neighbouring nodes edges and the support of the flux restriction (all labelled `TRSK`, [Section 7.10](#markdown-header-710-calculations-on-adapted-grid)), but only cells in the `ADJZONE` are used for grid adaptation.

Data is written for post processing in `.vtk` format by the routine `io_vtk_mod/write_and_export` at an interval defined by the test case. Only significant cells are saved (i.e. cells in the active zone plus adjacent zone). These files can be analyzed using the python routines described in [VTK data analysis](#markdown-header-9-VTK-data-analysis) and visualized using `paraview`.

<a id="markdown-header-33-Running-a-test-case"></a>
### 3.3 Running a test case
1. To run test case climate with input file `test_case.in` on a local machine with shared memory 160 cores
<pre>
<code>
    mpirun -n 160 ./climate test_case.in
</code>
</pre>
Example slurm script for an mpi job (save in a file, such as up_job.sh):   
<pre>
<code> 
#!/bin/bash                                                                     
#SBATCH --job-name=J5J8Z30                                                      
#SBATCH --partition=nk                                                          
#SBATCH --ntasks=160                                                            
#SBATCH --time=30-00:00                                                                                                            
#SBATCH --output=climate-%j.out                                                 
module --force purge; module load spack/1.2 gcc/16.2.0 mvapich/4.1 openblas netcdf-fortran
export OPENBLAS_NUM_THREADS=1
srun ./climate test_case.in
</code>
</pre>
Submit using `sbatch up_job.sh` (where `up_job.sh` is the name of the slurm script file)   

<a id="markdown-header-4-post-processing"></a>
## 4. Post-processing  
<a id="markdown-header-41-viewing-spherical-data-with-paraview"></a>
### 4.1 Viewing spherical data with paraview  
WAVETRISK saves prognostic variables and some diagnostic variables for each vertical layer on a single triangular cell adaptive grid in *.vtk format. For each data export, vtk files for all layers are compressed into a single `*.vtk.tgz` file. Once uncompressed the vtk data for each layer can be viewed directly in `(x,y,z)` coordinates on paraview as a spherical shell. 

See [Section 8](#markdown-header-8-paraview-visualization) for tips for visualizing data and making movies using [paraview.org](https://paraview.org).
<a id="markdown-header-42-data-analysis-of-vtk-files-using-python-scripts"></a>
### 4.2 Data analysis of vtk files using python scripts 
In addition to visualization of the spherical data, vtk files are used for data analysis, either using the built-in paraview filters, or by using python code. Some python codes are included in `~/post/paraview`:  
<pre>
<code>
    xyz2lonlat.py.  : Transforms the xyz vtk data to longitude-latitude vtk data without interpolation 
                      (i.e. retaining the triangular cells transformed to lon-lat coordinates).  

                      Usage: python xyz2lonlat.py run z1 z2 t1 t2 Delaunay
                          run      = prefix name of files (without tri)
                          Jmin     = minimum level
                          Jmax     = maximum level
                          z1       = first z layer
                          z2       = last  z layer
                          t1       = first time
                          t2       = last time
                          straight = y/n (straight or jagged longitude edges)
                          Delaunay = y/n (interpolate to Delaunay grid to remove gaps)

                      Output is file_lonlat run_tri_zzz_tttt.vtk or or run_tri_zzz_tttt.vtp (Delaunay=y)
</code>
</pre>

<pre>
<code>
    lonlat_to_3D.py : Generates a 3D data files, zonal/meridional projections and vertical profiles 
                      from a series of layers in directory folder.
 
                      Use: python lonlat_to_3D.py run Jmin Jmax nz t1 t2 lon_min lon_max lat_min lat_max vert_min vert_max
    
                      Required input parameters:
                          run          = prefix name of files (run name)
                          compressible = y (compressible) or n (incompressible) simulation
                          Jmin         = minimum level
                          Jmax         = maximum level
                          nz           = number of vertical layers
                          t1           = first time
                          t2           = last time

                     Optional parameters:
                          lon_min      = minimum longitude
                          lon_max      = maximum latitude
                          lat_min      = minimum longitude
                          lat_max      = maximum latitude
                          vert_min     = minimum vertical coordinate in (0,1)
                          vert_max     = maximum vertical coordinate in (0,1)
    
                     Saves the data files:
                          run_tttt.vtk            3D unstructured  (lon,lat,P/Ps) 3D vtk data
                          run_tttt.vti            3D uniform  (lon,lat,P/Ps) 3D image data
                          run_tttt_zonal.vti      2D uniform  (lat,P/Ps)     zonally averaged image data
                          run_tttt_merid.vti      2D uniform  (lon,P/Ps)     meridionally averaged image data
                          run_tttt_zonal_mean.vti 2D uniform  (lat,P/Ps)     zonally averaged image data averaged over [t1,t2]
                          run_tttt_merid_mean.vti 2D uniform  (lon,P/Ps)     meridionally averaged image data averaged over [t1,t2]
                          run_statistics_mean.vti 2D uniform  (lat,P/Ps)     statistics (temperature variance, eddy momentum flux, 
                                                                             eddy heat flux, eddy kinetic energy)
                          run_tttt.csv            1D uniform  (P/Ps)         vertical profiles averaged over the sphere

                     3D data has dimensions N x N/2 x nz.  Vertical coordinate is P/Ps.
</code>
</pre>

<pre>
<code>
    rms.py          : Computes area-integrated rms statistics for various quantities.    

    integrate_ex.py : An example of computing integrated quantities.    

    utilities.py    : Various useful functions.    

    statistics.py   : Taking the difference of two data sets in paraview using the python shell.
</code>   
</pre>
Other scripts in `~/post/paraview`:
<pre>
<code>
    xyz2lonlat_layers.py          : xyz2lonlat for all layers of a *.vtk.tgz archive (serial or mpi).
    lonlat_to_pressure_level.py   : Time-averaged lon-lat fields interpolated to a pressure level.
    native_zonal_statistics.py    : Zonal climatologies computed directly from the spherical triangular layers.
    plot_zonal_statistics.py      : Plots pooled zonal statistics from a vti file or statistics archive.
    average_vti_vtp_vtk_data.py   : Averages all .vtk, .vti or .vtp files in a directory.
    diff_vti_vtp_vtk_data.py      : Difference of two .vtk, .vti or .vtp data sets.
    integrate_vti_vert.py         : Vertical integration of .vti data.
    vtp2vti.py                    : Converts .vtp data to .vti image data.
    count_triangles.py            : Counts the triangular cells in *.vtk.tgz archives.
</code>
</pre>
More information about the python codes, including input variables and output, is included in each script.  

The `matlab` script `post/matlab/plot_vertical_profile.m` plots vertical profiles of diagnostic variables averaged over the sphere using the `.csv` file generated by `lonlat_to_3D.py`.

<a id="markdown-header-43-spherical-harmonics-global-and-local-spectral-analysis"></a>
### 4.3 Spherical harmonics global and local spectral analysis 
The test case spherical_harmonics provides tools for computing spherical harmonics energy spectra. The energy spectra may be computed over the entire sphere, or over a local spherical cap region.  This test case uses the `SHTOOLS` package, which is available at [shtools.github.io/SHTOOLS/index.html](https://shtools.github.io/SHTOOLS/index.html).  The algorithms used in `SHTOOLS` are described in:

* Wieczorek, M. A. and F. J. Simons 2007 Minimum-variance multitaper spectral estimation on the sphere, *J Fourier Anal Appl*, **13**, [doi.org/10.1007/s00041-006-6904-1](http:/doi.org/10.1007/s00041-006-6904-1), 665-692.

* Wieczorek, M. A. and Meschede, M. 2018 SHTools: Tools for Working with Spherical Harmonics. Geochemistry, Geophysics, *Geosystems*, **19**(8), 2574-2592.

`SHTOOLS` requires the libraries `lapack, blas and fftw3`.

An example matlab m-file `spherical_harmonic_analysis.m` is also provided for visualizing the spectra produced by this test case.
 
<a id="markdown-header-5-atmosphere-model-specifics"></a>
## 5. Atmosphere model specifics
The default time integrator is `RK4` and the default safety factor is `cfl_safety = 0.9`. If `adapt_dt = .true.` the time step is the smallest over the grid allowed by the rule `dt_rule` with the local acoustic wave speed ([Section 7.14](#markdown-header-714-time-step)); `climate` uses `"gershgorin"`.
<a id="markdown-header-51-physics-models-for-the-atmosphere"></a>
### 5.1 Physics models for the atmosphere
Physics submodels for the atmosphere (e.g. turbulent vertical diffusion of temperature and momentum, seasons, orbit, radiation, convection ) are defined in the directory `~/wavetrisk_hydrostatic/src/physics`.  The atmosphere physics model is turned by including the following line in the test case (see [Section 1.1](#markdown-header-11-climate)):
<pre>
<code>
    physics_model = .true.
</code>
</pre>
which adds an implicit Euler physics time step. There are currently two atmosphere physics models included: `physics/physics_Held_Suarez.f90` (a basic relaxation model defined by Held & Suarez 1994) and `physics/physics_simple.f90` (Hourdin 1993's simple dry physics model). These models are selected using
<pre>
<code>
    physics_type = "Simple"   or
    physics_type = "Held_Suarez"
</code>
</pre>
Each sub-model of Simple Physics can be turned on or off individually using the following flags:
<pre>
<code>
    convecAdj_model  = .true.    convective adjustment module
    diurnal          = .true.    diurnal cycle 
    radiation_model  = .true.    radiation module
    turbulence_model = .true.    vertical diffusion module
</code>
</pre>
All submodels are turned on by default. The vertical diffusion module uses layer heights above the ground.
The package computes in double precision (the Makefile always compiles it with `-fdefault-real-8 -fdefault-double-8`); WaveTRISK adds only its increments to the state.
The surface albedo and the emissivity are each applied once to the surface radiation, so the surface energy budget closes (unlike the reference package, DYNAMICO's phyparam, which applies the albedo twice).
Its parameters are module variables of `init_physics_mod` set in the test case (for example `obliquity`, `diurnal` and `soil_model` in `test/climate/climate.f90`), passed to the package at start-up. Every column is land: the `soil_*` parameters (`soil_surf`, `soil_inertia`, `soil_albedo`, `soil_emmisive`) act and the `sea_*` parameters have no effect, so the surface albedo is set with `soil_albedo`.
More physics models could be added to the physics module directory. When using the Simple Physics model the code must be compiled with the flag
<pre>
<code>
    PHYSICS=true
</code>
</pre> 
This flag is automatically set for the `climate` test case.
<a id="markdown-header-52-ncar-topography"></a>
### 5.2 NCAR topography  
Generates smoothed multiscale topography data for WAVETRISK from NCAR topography NetCDF files using `cube_to_target` program that remaps topography data from cubed-sphere grid to target grid (non-adaptive WAVETRISK grid at max_level) grid using rigorous remapping ([Lauritzen, Nair and Ullrich 2015](http:/doi.org/10.5194/gmd-8-3975-2015)).  

The modules `netcdf` and `netcdf-fortran` must be loaded.

You must first generate the multiscale topography for the desired range of levels from `min_level` (as set in the `PARAM` flag) and `max_level` (the maximum resolution level for the test case you want to run). Note that the test case can use any maximum level less than or equal to the `max_level` of the topography.

The complete procedure to generate the multiscale topography is as follows:

1. Compile the code cube_to_target by running `make` in the directory `~/wavetrisk_hydrostatic/topo`. The executable is
<pre>
<code>
    ~/wavetrisk_hydrostatic/bin/cube_to_target  
</code>
</pre>
to generate the `NetCDF` file that provides the surface geopotential `phi_S = z/g` corresponding to the grid data saved in Step 1.  You will need to set the path to the `netcdff` library in `~/wavetrisk_hydrostatic/topo/makefile`, for example
<pre>
<code>
  LDFLAGS = -L/opt/homebrew/Cellar/netcdf-fortran/4.6.2/lib -lnetcdff
</code>
</pre>
The `netcdf` library in `~/wavetrisk_hydrostatic/Makefile` must also be set.

2. Pre-processing of topography data for WAVETRISK test case. Compile the test case `make_NCAR_topo` with `PARAM` set to the coarsest grid resolution (e.g. `PARAM=param_J6`). Then specify the maximum grid resolution in the input file for `make_NCAR_topo` (e.g. `max_level=8`) to generate the WAVETRISK grid coordinates for all levels from `min_level` to `max_level` by sub-sampling. An example input file is:
<pre>
<code>
   run_id          subsample                             ! data set name
   max_level       8                                     ! maximum level of resolution
   topo_data       gmted2010_bedmachine-ncube0540-220518 ! NCAR topoography file 
   smth_scl        30                                    ! smoothing scale for max_leve [km]
   restrict_type   ss                                    ! ss (sub-sampling) or fw (full weighting restriction)
   nsmth_Laplace   0                                     ! number of Laplacian smoothing steps at each level
</code>
</pre>
An example base NCAR topography file for a 3 km resolution cubed sphere is provided in 
<pre>
<code>
   ~/wavetrisk_hydrostatic/data/gmted2010_bedmachine-ncube0540-220518.nc.tar.gz
</code>
</pre>
It is helpful to add symbolic links to the required data files and executables:
<pre>
<code>
    ln -s ~/wavetrisk_hydrostatic/data/gmted2010_bedmachine-ncube0540-220518
    ln -s ~/wavetrisk_hydrostatic/bin/cube_to_target
</code>
</pre>
Run `make_NCAR_topo` on a single core (`mpirun -n 1 make_NCAR_topo test_case.in`). It

- writes the coordinates of the `max_level` nodes (`write_grid_coords`) and calls `cube_to_target`, which remaps `topo_data` to them, smoothed at `smth_scl` km;
- assigns the remapped heights h to `max_level` and sets the surface pressure there to the standard-atmosphere value p<sub>s</sub>(h);
- builds each coarser level l, from `max_level`-1 down to `min_level`: the heights and the surface pressure are restricted from level l+1 (`restrict_type`: `ss` subsamples, `fw` is the mass-conserving full-weighting restriction), and then, if `nsmth_Laplace` > 0, the heights of level l are smoothed by `nsmth_Laplace` explicit diffusion steps (`smooth_topo (l)`);
- computes the height gradients at the edges and interpolates them to the nodes, prints the relative mass error of each level against `max_level`, and saves every level (`save_topo`).

The smoothing is applied after the restriction so that it stays in the saved level l, and the coarser levels, restricted from level l, inherit it: each coarser grid sees topography no steeper than it can represent, while `max_level` keeps the remapped data. The diffusion coefficient of each edge grows with the steepness r<sub>x0</sub> = |p<sub>1</sub> − p<sub>2</sub>|/(p<sub>1</sub> + p<sub>2</sub>) of the edge (the surface pressures of its two nodes), rising smoothly from 0 to its full value around r<sub>x0</sub> = 0.075, so the smoothing acts where the slope is large, and it depends only on the edge (the mean area of its two cells), so both cells see the same flux and the smoothing conserves the area integral of the heights. Where the smoothing changes a height h, the surface pressure changes by p<sub>s</sub>(h<sub>smoothed</sub>) − p<sub>s</sub>(h): it follows the saved heights, so the initial state of a run (`climate` sets its surface pressure from the file) is in hydrostatic balance with the topography it sees. With `restrict_type = ss` the surface pressure is exactly p<sub>s</sub>(h) on every level. With `nsmth_Laplace = 0` every level is the restriction of `max_level`.

The output is one archive, named after `run_id`, the levels and `smth_scl` (example for `run_id = ss`, `min_level` 6, `max_level` 8 and 30 km smoothing):
<pre>
<code>
    ss_J06J08_030.0km.tgz    heights, height gradients and surface pressure of every node of every level from min_level to max_level
</code>
</pre>
It holds one file per level and Domain with, for each node, its position, h, ∂h/∂λ, ∂h/∂φ and p<sub>s</sub>, and a file of node counts.

3. To use the file in a run, compile the test case with `TOPO=true` (`netcdf-fortran` loaded) and with the same `PARAM` (`min_level`) as `make_NCAR_topo`, and set in its input file (`climate`):
<pre>
<code>
   NCAR_topo          T                    ! use the NCAR topography
   sso                F                    ! SSO parameterization (Section 5.3)
   topo_file          ss_J06J08_030.0km    ! the archive, without .tgz, in the run directory
   topo_min_level     6                    ! its levels
   topo_max_level     8
</code>
</pre>
The run's `max_level` must not exceed `topo_max_level`. `load_topo` reads the archive, and `assign_NCAR_topo` gives each node the height and surface pressure of the nearest node of the file at the node's level. A file belongs to one grid: the node positions depend on `min_level`, the grid optimization and the code version. The nearest node of a file made for the current grid is at the node's own position (to about 1e-8 m), so `assign_NCAR_topo` stops, with a message naming `topo_file`, when the nearest node is more than `topo_dist_max` = 1 m away or the file has no node at that level and Domain: a file made for another grid would otherwise give each node the topography of some other place. Files made before the grid change of June 2025 do not match the current grid; make them again with `make_NCAR_topo`.

The file holds complete levels. A uniform run (e.g. J6 or J7) uses one level of it; an adaptive run gives each node the topography of the node's own level, so the topography the run sees changes where the grid adapts.
<a id="markdown-header-53-subgrid-scale-orography"></a>
### 5.3 Subgrid scale orography model (SSO)
SSO parameterization based on ([Lott and Miller 1997](http:doi.org/10.1002/qj.49712353704), [Japanese Meteorological Agency 2019](http://www.jma.go.jp/jma/jma-eng/jma-center/nwp/outline2019-nwp/pdf/outline2019_03.pdf)). Applicable in the case where there is a large scale separation between the underlying topography data (e.g. NCAR global model) and the finest horizontal grid resolution. This allows the blocking and wave drag effect of unresolved topography to be approximated using the mean and variance of the subgrid scale topography data over a computational grid cell. The `sso` model is activated using the flag
<pre>
<code> 
    sso = .true.
</code>
</pre>
which also requires `NCAR_topo=.true.` and the multiscale NCAR global topography data (See [Section 5.2](#markdown-header-52-ncar-topography)).

A test case using the SSO  must initialize and update at each time step the four statistical quantities mu, theta, gamma and sigma required for the SSO model:
<pre>
<code> 
    sso_param(S_MU)%data(d)%elts
    sso_param(S_THETA)%data(d)%elts
    sso_param(S_GAMMA)%data(d)%elts
    sso_param(S_SIGMA)%data(d)%elts
</code>
</pre>
by calling the subroutine `cal_sso_param` included in the `sso_mod` module. This is done in the routines `/test_case_module/apply_initial_conditions_case` and `/test_case_module/update_case` of the test case (see [Section 1.1](#markdown-header-11-climate) for an example), for the new patches after each adaptation.

`cal_sso_param` gathers the nodes of the file at `topo_max_level` (four values each: height, its two gradients and the surface pressure) that lie within a disk of the cell's radius around the node, and computes from them the subgrid statistics of Lott and Miller (1997): mu, the standard deviation of the subgrid heights about the node's height; theta, gamma and sigma, the orientation, anisotropy and mean slope of the subgrid orography, from the covariances of the height gradients. The statistics are those of the finest data under the cell, so a coarse cell carries the orography that its own grid does not resolve. A disk with no node of the file would give 0/0 for all four, so `cal_sso_param` stops with a message naming `topo_file` when the disk of a node holds no topography node (a file made for another grid, Section 5.2).

The drag (`sso_drag`, the Japan Meteorological Agency 2019 form of Lott and Miller) is computed once per column at each node, for the velocity of every layer at the node's three edges. The blocking height Z<sub>block</sub> is where the integral of N/|**u**| downward from the subgrid peak height 3 mu reaches `H_crit` = 0.5. Each layer below Z<sub>block</sub> receives the blocking drag of its own height z, proportional to sigma/(2 mu) · sqrt((Z<sub>block</sub> − z)/(z + mu)) · |**u**| · **u** (`blocking_drag`, on by default); the gravity-wave drag, from the stratification and density averaged between mu and 2 mu, acts in layer 1 only (`wave_drag`, off by default). Each layer receives its own drag because the drag is a force on the flow at that height: the blocked flow below Z<sub>block</sub> is decelerated, the flow above it is not. With Held-Suarez physics the drag is added to the velocity trend of the physics split step (`trend_velo_sso`), one column at a time. Simple Physics computes the parameters but applies no SSO drag.
<a id="markdown-header-6-ocean-model-specifics"></a>
## 6. Ocean model specifics
<a id="markdown-header-61-barotropic-baroclinic-mode-splitting"></a>
### 6.1 Barotropic-baroclinic mode splitting 
Incompressible (i.e. ocean) simulations can be run with 2D barotropic - 3D baroclinic mode splitting to avoid the stability constraint of the fast external mode with speed c = sqrt(g H). Setting <code>mode_split = .true.</code> (the default) chooses mode splitting, which integrates the barotropic component implicitly in time on the slow geostrophic time scale. The computation is stable with CFL_barotropic = sqrt(g H) dt/dx < = 30, and often at larger values. With `mode_split` the time step follows the first baroclinic mode and advection (`dt_rule = "baroclinic"`, Section 7.14). The method is similar to the "implicit free surface" option in MITgcm. Mode splitting applies only to incompressible equations: with <code>compressible = .true.</code>, `mode_split` is ignored.  

The splitting uses a semi-implicit theta-method for the barotropic mode, with parameters theta1 (for the external pressure gradient) and theta2 for the barotropic flow divergence.  Theta1 = theta2 = 1 gives a backwards Euler (fully implicit scheme), and theta1 > 0.5, theta2 > 0.5 to avoid the free surface standing wave instability.  The defaults are the NEMO values theta1 = theta2 = 0.55, which ensure stability while avoiding over-damping.

The elliptic equation for the free surface is solved using an adaptive multigrid solver.  Two adaptive multigrid solvers are  provided: Full Multigrid (FMG) using V-cycles and Scheduled Relaxation Jacobi (SRJ) iterations (Adsuara et al J Comput Phys 332, 2017).  In both cases, the  coarsest scales are solved using BiCGSTAB; when its initial residual is exactly zero (for example a fluid at rest without forcing) BiCGSTAB returns the initial guess, which is then the solution. The default method is FMG,  but SRJ can be selected by setting <code>linear_solver = "SRJ"</code>.

The solver stops at each scale when the residual's L2 norm is at most a tolerance times that of the right-hand side: `coarse_tol` for BiCGSTAB on `level_start`, `fine_tol` for the V-cycles (or SRJ iterations) on the finer scales. Both are run parameters in `shared_mod` with default 10<sup>-3</sup>, which a test case may set. `drake` also reads an optional line `solver_tol <value>` after the last standard line of its input file, which sets both, and prints the values with its parameters. The iterations are capped at 3 V-cycles per scale (`max_vcycle`) and 50 BiCGSTAB iterations (`coarse_iter`, both in `lin_solve_mod`), so a small enough tolerance is not reached; set `log_iter = .true.` to print the residuals and iterations of every solve. The tolerance does not affect mass conservation, and has no effect without `mode_split` (e.g. `climate`). On adaptive grids, small differences in the adapted grid also separate runs with different tolerances, and usually hide the solver's error. In `drake` (J6 to J8, 6 layers, TKE on or off) in the developed flow, the free surface after one day differs from that of a run at 10<sup>-6</sup> by 0.1 to 0.2 percent on level 6 and 0.7 to 1 percent on level 8 (rms, relative to its anomaly), whether the tolerance is 10<sup>-3</sup>, 10<sup>-4</sup> or 10<sup>-7</sup>. During the first day from rest the solver's error at the default is visible: 0.7 to 0.8 percent on level 6, against 0.3 percent at 10<sup>-4</sup>, with 6 layers (TKE on or off) and with 60 (TKE on). On 160 tasks a tolerance of 10<sup>-4</sup> adds 6 to 7 percent to the time of a step with 6 layers; with 60 layers the extra solver time is 2 percent of a step. It is useful where the grid does not hide the solver's error: starts from rest, uniform grids, or comparisons over a few steps.

The associated elliptic equation is solved using a simple multigrid scheme on the adaptive grid. The baroclinic and barotropic modes are coupled at each time step. The barotropic part computes an implicit free surface. The barotropic estimate of the location of the free surface is reconciled with the baroclinic estimate using layer dilation (Bleck and Smith 1990, J Geophys Res 95, 3273-3285). Layer dilation means that mass is not exactly conserved in each vertical layer, although it is conserved over all vertical layers. The free surface is not diffused: the source of its equation is the divergence of the advective layer fluxes only (Kevlahan and Lemarié 2022, GMD 15, eq. 15), and the dilation (eq. 12) absorbs any change of the layer masses from horizontal diffusion, so that total mass is conserved but layer mass is not. Within a step, each Runge-Kutta stage of the baroclinic velocity carries only the explicit part (1 - theta1) of the external pressure gradient, at eta<sup>n</sup>: the substeps neglect its implicit part (Algorithm 2 of the paper), which enters once per step, theta1 g grad eta<sup>n+1</sup>, in the backward Euler velocity correction (eq. 17) after the free surface is updated. General theta1, theta2 follow MITgcm (Adcroft et al.). Mode splitting is suitable when the user is not interested in the evolution of the free surface, since it diffuses free surface motion. When the option remap = .false. it is assumed that the density remains constant in each vertical layer, equal to the initial density distribution.  Otherwise, horizontal density gradients are included with Ripa dynamics (e.g. Ripa 1993, Geophys Astrophys Fluid, 70). The drake test case also includes an option that relaxes the layer densities to their initial values. This model is also called IL0 (Beron-Vera 2021, Rev Mex Fis 67), or a "thermal rotating  shallow-water model".

The parameter `level_fill` can be set `> min_level` to make active all `levels <= level_fill`. This sometimes improves the efficiency of the multigrid solver by reducing the size of of the coarsest grid where the elliptic equation is solved exactly.
 
<a id="markdown-header-62-vertical-turbulent-diffusion-model-and-surface-fluxes"></a>
### 6.2 Vertical turbulent diffusion model and surface fluxes    
Eddy diffusion of buoyancy and eddy viscosity for velocity is implemented using a flux-based implicit time integration scheme in the module vert_diffusion_mod (option <code>vert_diffuse = .true.</code>).  Wind stress, bottom friction and buoyancy fluxes are included  via flux (Neumann) boundary conditions. The wind stress τ enters as the kinematic surface flux φ<sub>e</sub>τ/ρ<sub>0</sub>, applied over the top layer (∂u<sub>top</sub>/∂t = φ<sub>e</sub>τ/(ρ<sub>0</sub>Δz<sub>top</sub>)), as in NEMO, MOM6 and ROMS; the edge porosity φ<sub>e</sub> acts as the velocity mask, as it does for bottom friction. Without vertical diffusion (one or two layers) `drake` applies the same forcing explicitly. A solar radiation model (as in NEMO) is activated by setting a non-zero value for the solar radiation flux Q_sr. Each layer absorbs the radiation that enters its top less what leaves its base, so a column absorbs Q_sr once. Two options are available: <code>tke_closure = .true.</code> uses a turbulent kinetic energy (TKE) closure scheme, similar to that in NEMO ([NEMO book 2015](http:epic.awi.de/id/eprint/39698/1/NEMO_book_v6039.pdf)), <code>tke_closure = .false.</code> (the default) uses a simple depth-based eddy-viscosity. With the TKE closure, the turbulent kinetic energy moves with the adaptive grid and is remapped with the vertical layers.
With <code>enhance_diff = .true.</code> the eddy diffusivity is `Kt_enh` where the column is unstable, N<sup>2</sup> ≤ `Nsq_min` = −10<sup>-12</sup> s<sup>-2</sup>, as in NEMO (`zdfevd`). The squared buoyancy frequency N<sup>2</sup> of the TKE closure and the implicit diffusion of buoyancy both act on the total buoyancy, the mean `sol_mean` plus the perturbation `sol`; `drake` holds its initial stratification in `sol_mean`. The mean does not change in time, so the diffusion of the total buoyancy is added to the perturbation. The shear production of the TKE closure uses the vector shear (∂u/∂z)<sup>2</sup> + (∂v/∂z)<sup>2</sup> of the velocity reconstructed at the nodes. The eddy viscosity of an edge is the mean of the values at its two end nodes.

<a id="markdown-header-63-penalization-of-solid-boundaries"></a>
### 6.3 Penalization of solid boundaries  
In ocean test cases solid lateral boundaries are modelled using Brinkman volume penalization (see [doi.org/10.5194/gmd-8-3891-2015](http:doi.org/10.5194/gmd-8-3891-2015)).  The permeability parameter eta is set equal to dt (Rasmussen, Cottet & Walther J Comput Phys 230, 2011) and the porosity parameter alpha is set by the user (default value alpha = 0.01). The penalization term is added to the velocity source term in physics_velo_source_case for the test case.

<a id="markdown-header-7-model-details"></a>
## 7. Model details
The numerical approximations are similar to those used in mimetic hydrostatic climate model DYNAMICO [doi.org/10.5194/gmd-8-3131-2015](http:/doi.org/10.5194/gmd-8-3131-2015). The computational grid is based on a hierarchy of bisections of the icosahedron and dual grids of hexagons.
<a id="markdown-header-71-prognostic-variables"></a>
### 7.1 Prognostic variables
The variables are stored in a `Type(Float_Array)` variable `sol` (see below), with components `S_MASS, S_TEMP and S_VELO`.  The code solves the hydrostatic Boussinesq equations in compressible (i.e. atmosphere) or incompressible (i.e. ocean) form.
<pre>
<code>
    S_MASS contains the kinematic/inert pseudo density mu = ref_density dz.

    S_TEMP contains the mass-weighted thermodynamic variable theta, Phi = mu theta.
         Compressible case:           theta = potential temperature.
         Incompressible (ocean) case: theta = buoyancy/g 
         Where buoyancy = - g (density - ref_density)/ref_density = -g drho/g. 
         Total density is therefore ref_density (sol(S_MASS) - sol(S_TEMP)) / sol(S_MASS).

    S_VELO contains the three velocity components U, V, W at edges RT, DG and UP respectively (see below).
</code>
</pre> 
<a id="markdown-header-72-parameters"></a>
### 7.2 Parameters  
The full list of parameters is given in <code>shared.f90</code>, together with their default values.
<a id="markdown-header-73-horizontal-coordinates"></a>
### 7.3 Horizontal coordinates
Cartesian `(x,y,z)` coordinates are used with spherical geometry for lengths and areas on the sphere.  Since the equations are written in vector invariant form, there are no explicit metric terms.   
<a id="markdown-header-74-vertical-coordinates"></a>
### 7.4 Vertical coordinates 
The zero level of the vertical coordinate is at mean sea level and vertical layers are indexed starting at the lowest level in both the atmosphere and ocean models.  The coordinate of the local topography is given by <code>dom%topo%elts(id_i)</code> (or by the test case function surf_geopot in the case of analytical topography), which is positive for orography and negative for bathymetry.  For incompressible (i.e. ocean) simulations the mean depth is defined to be negative, <code>H0 = dom%topo%elts(id_i) < 0</code>, and positive perturbations to the free surface are positive.  The local total depth is <code> H = sum_zlev ( sol(S_MASS,zlev)%data(d)%elts(id_i) ) / ref_density</code> and the free surface perturbation is therefore H + H0.

The vertical coordinates are Lagrangian (i.e. they move as material surfaces) with periodic conservative remapping onto a target (e.g. initial grid).  A collection of different conservative piecewise remapping routines are available in <code>src/remap.f90</code>.
<a id="markdown-header-75-horizontal-grid-structure"></a>
### 7.5 Horizontal grid structure  
The icosahedron is divided into a network of ten regular lozenge grids (with the exception of the two `POLE`). Each lozenge is then divided into <code>N_SUB_DOM = 2<sup>2 DOMAIN_LEVEL</sup> </code> regular sub-domains with the number of subdomains on each processor given by `n_domain(rank+1)`. The lozenges are in turn composed of patches of sub-lozenges, each composed of two triangular (primal) cells.  The lozenge cells each include one hexagon centre `NODE` (for scalars), three `EDGES` (for velocities/fluxes) and 
two triangle centre `NODE`s (for circulation). (See Sections [7.7](#markdown-header-77-grid-elements) and [7.8](#markdown-header-78-indexing-of-grid-elements-and-neighbours).)

There are two special nodes called <code>POLE</code>s. One connects the five lozenge vertices at the top of the network and the other connects the five lozenge grid vertices at the bottom of the network. The network is oriented so the `POLE` nodes are at the geographic north and south poles. The north pole and south poles are stored in the <code>NORTHWEST</code> and <code>SOUTHEAST</code> corner boundaries of two domains. The domains containing poles have <code>grid(d)%pole_master(c/2-2) = .true.</code>, where `c = NORTHWEST</code> or <code>SOUTHEAST`. Applying a routine to the boundaries with options `st = 0, en = 1` applies it to the poles. The boundary choice `(0,1)` should NOT be used for routines that modify variables defined at edges since the poles do not have associated edges (see [Section 7.10](#markdown-header-710-calculations-on-adapted-grid)). The routine apply_to_pole can be used when you do not want to apply a routine only to the poles.

The coarsest level <code>MIN_LEVEL = DOMAIN_LEVEL + PATCH_LEVEL + 1</code> with <code>PATCH_LEVEL>=2</code>. The geometry of this coarsest level may be optimized by reading in a Heikes & Randall (1995) (`optimize_grid = DATA_GRID`) grid of resolution `MIN_LEVEL-1` or using the Xu (2006) smoothing algorithm (<code>optimize_grid = XU_GRID</code>). The total number of domains is 
<pre>
<code>
N_GLO_DOMAIN = N_ICOSAH_LOZENGE N_SUB_DOM = 10 2<sup>2 DOMAIN_LEVEL</sup>
</code>
</pre>
The data structure on each domain `d` is selected as `grid(d)` or `dom=grid(d)`, for example
<pre>
<code>
    grid(d)%ke%elts               selects kinetic energy on domain d
    sol(S_VELO,zlev)%data(d)%elts selects velocity on domain d and vertical layer zlev
</code>
</pre>

The domains are the basic unit of parallelization, and domains are distributed over cores for load balancing. See [Section 2.3](#markdown-header-23-coarsest-grid) for details of how the mpi parallelization uses the domain and patch hybrid data structure. 

If <code>optimize_grid = NO_OPTIM</code> the coarsest grid is just the grid produced by bisecting the icosahedron the `MIN_LEVEL` times. The size of patches is PATCH_LEVEL (e.g. if <code>PATCH_LEVEL = 2</code> then the patches are `4x4`).  The larger <code>PATCH_LEVEL</code> is the fewer levels of tree structure must be 
traversed before reaching a uniform grid (which will in general contain inactive nodes).  Each computation patch element is made up of one node for scalars and three edges for vectors
<code>U, V, W</code> (see also [Section 7.7](#markdown-header-77-grid-elements)).
<a id="markdown-header-76-basic-grid-data-types"></a>
### 7.6 Basic grid data types 
<code>Type(Coord_Array)</code> has components <code>elts(:)%length</code> (where <code>elts</code> is <code>Type(Coord)</code> array of <code>x%y%z</code> coordinates on the sphere for each grid element and length is an integer giving the size of `elts`).

<code>Type(Float_Array)</code> has components <code>elts(:)%length</code> (where <code>elts</code> is a real array of variable values on each grid element on each sub-domain and and length is an integer giving the size of elts). It is used for physical variables such as <code>coriolis, divu, vort</code> etc.

<code>Type(Int_Array)</code> has components <code>elts(:)%length</code> (where <code>elts</code> is an integer array of element indices on each sub-domain and and length is an integer giving the size of <code>elts</code>). It is used for masks, levels and parallel communication variables.

<code>Type(Topo_Array)</code> has components <code>data(:)%bdry_uptodate%pos</code> (where <code>data</code> is a <code>Float_Array, bdry_uptodate</code> is a <code>logical</code> and <code>pos</code> is an
<code>integer</code>) and is used for NCAR topography data.

<code>Type(Float_Field)</code> has components <code>data(:)%bdry_uptodate%pos</code> (where <code>data</code> is a <code>Float_Array, bdry_uptodate</code> is a <code>logical</code> and <code>pos</code> is an
<code>integer</code>) and is used for equation variables such as <code>sol, trend, wav_coeff, sca_coeff</code>.

<code>Type(Domain)</code> has many components defining the grid and is the size of the total number of sub-domains on each processor <code>n_domain(rank+1)</code>.  It is used for the variable <code>grid(:)</code>.

Various other dynamical data types and subroutines for allocating them are defined in <code>dyn_array.f90</code>.   
<a id="markdown-header-77-grid-elements"></a>
### 7.7 Grid elements    
The fundamental data structure element is a lozenge composed of 1 hexagon centre node `H` (stores scalars), 3  edges `RT, DG, UP` (store velocities and fluxes) and 2 triangular nodes `UPLT, LORT` (store circulations):
<pre>
<code>
              ------------ 
             \           / \ 
              \  UPLT   /   \ 
               \       /     \
               UP     DG      \   
                 \   /   LORT  \
                  \ /           \
                   H ------RT---- 
</code>
</pre>

Patch neighbour directions (based on regular coordinates <code>i,j</code>) are labelled as `EAST, NORTHEAST, NORTH, NORTHWEST, WEST, SOUTHWEST, SOUTH, SOUTHEAST`.
Note that within a patch similar notation is used for shifts in the regular grid indices <code>i and j</code> (e.g. shift `i-1, j+1` is denoted `idNW`).
<pre>
<code>
------------- ------------- ------------- 
\              \             \            \
 \              \             \            \
  \              \             \            \
   \  NORTHWEST   \    NORTH    \ NORTHEAST  \  
    \              \             \            \
     \              \             \            \
       -------------  ------------- ------------- 
       \              \             \            \
        \              \             \            \
         \              \             \            \  
          \     WEST     \      0      \    EAST    \ 
           \              \             \            \
            \              \             \            \
              -------------  ------------- ------------- 
              \              \             \            \
               \              \             \            \ 
                \              \             \            \
                 \   SOUTHWEST  \  SOUTH      \  SOUTHEAST \
                  \              \             \            \
                   \              \             \            \
                     -------------   ------------ ------------ 
</code>
</pre>
<a id="markdown-header-78-indexing-of-grid-elements-and-neighbours"></a>
### 7.8 Indexing of grid elements and neighbours  
Quantities (e.g. mass, velocities) are all stored in a single array, whose elements are organized in patches.  Each patch has regular array coordinates <code>(i,j)</code>.

Patch offset array <code>offs(N_BDRY+1)</code> contains the starting index in the single array for the current patch as <code>offs(0)</code>. The starting indices for neighbouring patches are given by <code>offs(NORTH)</code> etc.

Patch dimension array `dims(2, N_BDRY+1)` gives the dimensions of the current patch as `dims(2,0)` and neighbouring patches as `dims(2, NORTH)` etc.

Function `id = idx(i,j,offs,dims)` returns the element index for the hexagon node with coordinates '(i,j)' on the patch selected by 'offs' with dimensions 'dim'.

The components of the grid elements are then found as:
<pre>
<code>
    elts(id+1)        - one hexagon node grid element (scalars such mass, temperature)    
    elts(EDGEid+e+1)  - three edge elements e = RT, DG, UP, (stores vectors such as velocities and fluxes)  
    elts(TRIAGid+t+1) - two triangle grid elements t = LORT, UPLT (quantities defined on triangular grid cells, e.g. circulation)
</code>
</pre>
Wavelet coefficients are stored at the SAME nodes/edges as the `nodes/edges` they characterize. Neighbouring nodes are indexed as follows:
<pre>
<code>
    idE  = idx(i+1,j,  offs,dims) - node to the EAST
    idNE = idx(i+1,j+1,offs,dims) - node to the NORTHEAST
    idN  = idx(i,  j+1,offs,dims) - node to the NORTH

    idW  = idx(i-1,j,  offs,dims) - node to the WEST
    idSW = idx(i-1,j-1,offs,dims) - node to the SOUTHWEST
    idS  = idx(i,  j-1,offs,dims) - node to the SOUTH
</code>
</pre>
Additional variables provide local grid geometry information. For example:
<pre>
<code>
     elts(id+1)%hex_inv.      - inverse of area of hexagon id
     elts(TRIAG*id+t+1)       - areas of triangles t = UPLT, LORT for cell id
     len%elts(EDGE*id+e+1)    - length of triangle edge e = RT, DG, UP of hexagon id
     pedlen%elts(EDGE*id+e+1) - length of hexagon  edge e = RT, DG, UP of hexagon id

     Triangle areas making up hexagon cell id:
     areas%elts(id+1  )%part(1)
     areas%elts(id+1  )%part(2)
     areas%elts(idE+1 )%part(3)
     areas%elts(idNE+1)%part(4)
     areas%elts(idNE+1)%part(5)
     areas%elts(idN+1 )%part(6)
</code>
</pre>
These and other geometric quantities are defined in the module `init_mod`.

Note that scales (different grid resolutions) are referred to as "levels". For adjacent levels, "parents" refers to the coarse level `l` (coarser grid) and "child" (or "children") refers to the fine level `l+1` (finer grid). Adjacent levels always differ by a factor of two in grid resolution.

The subroutine
<pre>
<code>
    call apply_onescale (routine, l, z_null, 0, 1)
</code>
</pre>
applies the subroutine `routine` to a single scale `l`, while the subroutine 
<pre>
<code>
    call apply_interscale (routine, l, z_null, 0, 0)
</code>
</pre>
applies a subroutine `routine` which involves the coarser scale `l` and the finer scale `l-1`.  
<a id="markdown-header-79-domain-boundary-cells"></a>
### 7.9 Domain boundary cells 
To support domain-based parallelization, each domain is extended by `BDRY_THICKNESS` rows and columns of cells associated to the 8 neighbouring domains ("halos" or "ghost cells").

A routine is applied to nodes (scalars) using commands like:
<pre>
<code>
    call apply_bdry (routine, zlev, 0, 1)  (st = 0, en = 1)

</code>
</pre>
where `(0,1)` indicates the routine is applied to the `EAST` and `NORTH` ghost cells in addition to the the actual domain cells. Setting `(0,1)` instead of `(0,0)` automatically applies the routine to the poles since the two poles are included as special nodes in the `en = 1` ghost cells of two domains.

A routine is applied to edges (velocity) using commands like:
<pre>
<code>
    call apply_bdry (routine, zlev, 0, 0)  (st = 0, en = 0)
</code>
</pre>
since all edges are included in the actual domain. Routines modifying edge values should NOT be applied to `(0,1)` since `(0,1)` includes the two poles which do not have associated edges (edge values would therefore be incorrect). Instead, to include poles in routines that modify both nodes and edges (like remap and physics models), the routine apply_no_bdry should be used:
<pre>
<code>
    call apply_no_bdry (routine, zlev)
</code>
</pre>
This routine supplies an integer to the routine that is 1 if it being applied to edges, thus allowing the routine to exclude edge updates.

After applying these routines, the ghost nodes/edges are NOT correct for ghost cells outside `(0,1)` (for scalars) and `(0,0)` (for velocity) for any variables modified by the routine.  The routine should indicate this by setting
<pre>
<code>
    variable%bdry_uptodate = .false.
</code>
</pre>
where variable is the name of the modified variable (e.g. sol). The ghost cells are then corrected by the update routine:
<pre>
<code>
    call update_bdry (variable, l)    to update at level l only
    call update_bdry (variable, NONE) to update at all levels
</code>
</pre>
The update command should be called by all routines requiring correct node values outside (0,1) and correct edge values outside `(0,0)`.

!! The update routine corrects ghost cell values only on `(-(BDRY_THICKNESS-1), BDRY_THICKNESS)`, not `(-BDRY_THICKNESS, BDRY_THICKNESS)`. Therefore, the default value
<pre>
<code>
    BDRY_THICKNESS = 3
</code>
</pre>   
ensures that 2 nearest neighbours are correct for nodes evaluated on `(0,1)` (i.e. ghost cells `-2, 3`), which is sufficient provided no routine requires more than two nearest neighbour nodes/edges in each direction at the same level.

**Pentagons.** The 12 pentagons (the two poles among them) lie at corners of Domains, where the regular `(i,j)` index has one cell too many. Each Domain that meets such a corner stores one of the pentagon's five triangles in its halo as two halves: two triangle slots with the same circumcentre, and between them an edge whose dual edge length `pedlen` is zero. The two halves are treated as the one triangle that they are:

- `triarea`, `coriolis` and vorticity hold the values of the whole triangle in both halves (`init_mod/merged_triangle`, `post_step1`), so a sum over halo triangles must count only one of them.
- The potential vorticity used by the Coriolis term, q = (f + ζ)/μ, takes the circulation, the area and the mass over the same triangle. For a fluid at rest q = f/μ at the pentagons as elsewhere, and every Domain that holds an edge has the same q there.
- No mass flux passes through the edge of zero dual length (`multi_level_mod/zero_degenerate_fluxes`). The Coriolis term therefore does no work, to round-off.
<a id="markdown-header-710-calculations-on-adapted-grid"></a>
### 7.10 Calculations on adapted grid

By default fields are calculated and operators are applied on the `ENTIRE` grid (including at nodes where the result can be obtained by restriction indicated by `mask=12` and adjacent zone nodes indicated by `mask=8` and the results are then over-written by correct values.  (Note that the solution in the adjacent zone at fine scale j+1 are found from values at coarse scale `j` so the values calculated at scale `j+1` are not actually used.)

This means that some operations on the entire grid could produce intermediate overflows, `inf/NaN`, or invalid indices due to incorrect values at these nodes or their neighbours, even though default values have been set to "reasonable" default values when the grid is extended during adaptivity. Functions and subroutines should take this into account.  Similarly, circulation, vorticity and qe (potential vorticity are first computed incorrectly at pentagon points in `step1` (or `cal_vort`) and then corrected in `post_step1` (or `post_vort`).

**Masks** (`shared_mod`; set by `adapt_mod/adapt` through `mask_mod`). Each node and edge of every level carries one, and larger values include the smaller ones' role:

| Mask | Value | Meaning |
|---|---|---|
| `ZERO` | 0 | not needed: the value is interpolated from the coarser level by the inverse transform (its wavelet is zero) |
| `TRSK` | 2 | computed: read by the TRiSK operators of the dynamics or by the flux restriction (below) |
| `ADJZONE` | 8 | adjacent zone (in position or scale): kept by the adaptive grid |
| `RESTRCT` | 12 | coarse node or edge whose flux is obtained by restriction from the finer level |
| `ADJSPACE` | 14 | adjacent in position only |
| `TOLRNZ` | 16 | active (wavelet above the threshold) |
| `FROZEN` | 32 | not to be modified |

No computation that reaches the solution reads a `ZERO` node. `mask_second_neighbours` labels `TRSK` the second neighbours of the adjacent zone, which the TRiSK stencils of the trend read, and then the support of the flux restriction (`mask_restriction_support`):

- The flux restriction (`multi_level_mod/cpt_or_restr_flux`, `apply_restriction_plan`) gives each coarse edge with mask ≥ `RESTRCT` the flux R<sub>F</sub>F that conserves mass with the finer level: at a coarse node whose edges are all restricted, div(R<sub>F</sub>F) = R<sub>p</sub>(div F), the scalar restriction of the finer divergence. It needs the finer flux F and its divergence. A tendency is −div F (`scalar_trend`), a divergence or a Laplacian is +div F (`cal_div`), so each caller states the sign of the field it passes. With the wrong sign the total is still conserved, but the coarse divergence is not the restriction of the finer one. At the finer level it reads the fluxes of a 16-edge stencil and the scalar trends (divergences) of 20 child nodes (`mask_mod` `SUPP`: the child base, the far endpoints of the three child edges and the stencil nodes of each, `multi_level_mod/coarse_indices`), all within hex distance 4 of the child base of the parent node. These nodes are flagged. The hex distance is the number of grid steps between two nodes, max(|Δi|, |Δj|, |Δi−Δj|); unlike an index box, it is the same in every Domain's frame.
- A flagged node's divergence reads the fluxes of its six edges; with bi-Laplacian scalar diffusion (`Laplace_sclr = 2`) each flux reads the Laplacian at both endpoints, and the velocity trend reads the divergence of the neighbours. So around each flagged node the nodes within hex distance 2, and the edges with an endpoint within it, are labelled `TRSK`. Every label then lies within hex distance 6 child cells (3 parent cells) of a restricted edge.
- Each Domain makes these marks in its own view, halo slots included, and sends the marks of its halo slots to their owners (`comm_mpi_mod/merge_halo_marks`, HALO RULES 10): the owner of a node does not always see in its own halo the restricted coarse edge that marks it (near a pentagon it does not), but some Domain that holds the node does.
- Only the patches that a checkpoint save keeps take part (`refine_patch_mod/kept_storage`, the save's own rule: every patch up to `min_level`, then each child that `check_child_required` asks for, plus the pole rule). A Domain's other patches, which only the run's history made (a restart or a regrid does not rebuild them), flag nothing and are not labelled. Otherwise the `TRSK` set, and with it the `mode_split` free-surface solve, would depend on whether and when the run saved or regridded.
- So that no label is lost, every patch that the marks reach is kept. A child is required not only where the box of parent nodes around its quadrant holds a mark (`check_child_required`, three parent rows), but also where the support of a restricted edge reaches its quadrant, whichever Domain holds the edge (`supp_flags_compute`, `supp_quadrant`). The box cannot see every such edge: across a rotated Domain side the support reaches one parent cell further in the owner's frame (ring 4, beyond its halo), and near a Domain corner only a third Domain holds both the edge (in its halo) and the quadrant. Each Domain therefore flags, at parent level, the nodes whose quadrant children the restricted edges it stores reach (`supp_reach`: the `SUPP` nodes and their hex-distance-2 rings, mapped to both endpoint parents of a midpoint child, since another Domain's frame may assign that child to either), halo slots included, and `merge_halo_marks` sends the flags to their owners. `refine` uses flags from every stored restricted parent node, so the patch exists in every history; `kept_storage` uses only the sources that the labelling uses (not those in patches a save does not keep) and iterates the rule to its fixed point (the kept set only grows; in practice two passes), and the save recomputes it before writing (`supp_refresh`). Without this, climate runs with the ZERO-node poison build aborted near step 110 (a level-5 flux restriction read unlabelled level-6 trends); results change slightly (drake kinetic energy by up to 4e-5 relative after 300 steps, climate rows unchanged), the cost does not.

These labels are `TRSK`, not `RESTRCT`: the values are computed at the finer level itself, whereas `RESTRCT` marks a coarse value obtained from a finer level. The flux restriction is used by the trend, the Laplacian prepass, `cal_divu_ml` and the VTK export, but not by the `mode_split` free surface ([Section 7.13](#markdown-header-713-split-steps)).

Nodes with mask `TRSK` to below `ADJZONE` (the TRSK-only nodes) are computed so that other values can read them. Some quantities that the dynamics computes at every node with mask ≥ `TRSK` (the Laplacian prepass, the fluxes and trends, the Runge-Kutta update) are therefore also computed at TRSK-only nodes whose own stencil reaches `ZERO` nodes. These values are never read by a node with mask ≥ `ADJZONE`, and the next inverse transform replaces the TRSK-only values by interpolation. The minimum layer mass (`main_mod/cpt_min_mass`) and its test for a collapsed layer use the active nodes only: they run after the dynamics, whose last transform is forward only, when the TRSK-only nodes still hold values computed from `ZERO` nodes.
<a id="markdown-header-711-diagnostic-variables"></a>
### 7.11 Diagnostic variables
Diagnostic variables are derived from the prognostic variables defined in [Section 7.1](#markdown-header-71-prognostic-variables). Diagnostic variables (or quantities) include temperature, zonal velocity, meridional velocity, `OMEGA` (vertical velocity `D_t P = OMEGA [Pa/s]`), vorticity, eddy kinetic energy, eddy momentum flux. Many of these diagnostics are computed in provided routines (e.g. in the data saving routines `write_tri`, or dedicated routines such as `omega_velocity`). In the VTK files, `OMEGA` of layer k (compressible runs) is B<sub>k</sub> **u**<sub>k</sub>·∇p<sub>s</sub> − g Σ<sub>j above k</sub> ∇·(μ<sub>j</sub>**u**<sub>j</sub>), the sum taken as the mean of its values at the layer's two interfaces; **u**·∇p<sub>s</sub> is computed as ∇·(p<sub>s,e</sub>**u**) − p<sub>s</sub>∇·**u**, with p<sub>s,e</sub> the mean of the two nodes of each edge, so both terms are flux divergences restricted from finer levels. In incompressible runs `Velocity_Vertical` is w<sub>k</sub> = dz<sub>k</sub>/dt + **u**<sub>k</sub>·∇z<sub>k</sub> [m/s] at the layer's mid height z<sub>k</sub>: the layers are material between remaps, so dz<sub>k</sub>/dt = −Σ<sub>j below k</sub> ∇·(μ<sub>j</sub>**u**<sub>j</sub>)/ρ<sub>j</sub> (mean of the layer's two interfaces, ρ the porous density), which includes the free-surface tendency; **u**·∇z is the hexagon mean (1/2A) Σ (z<sub>head</sub> − z<sub>tail</sub>) u<sub>e</sub> l<sub>e</sub>, l<sub>e</sub> the dual edge length. `Eta` (incompressible) is the free-surface height η [m] above mean sea level: with `mode_split` the barotropic variable φη divided by the porosity φ, otherwise the total thickness of the layers plus the topography. Routines for test case specific diagnostic variables are usually provided in the file `test_case_module.f90` for that test case. You can also compute diagnostic quantities from vtk files during post-processing in paraview, python, or matlab (see [Section 4](#markdown-header-4-post-processing)).

For computing quantities integrated over the entire adapted grid, you should use `integrate_tri` (`fun, zlev`), which integrates the function defined by the routine fun over the entire adaptive triangular grid at vertical level `zlev`. `integrate_tri3` (`fun1, fun2, fun3, zlo, zhi, vals`) integrates three functions on all layers `zlo` to `zhi` in one pass, with the same result as calling `integrate_tri` for each; the functions must depend only on the node value (as for the L2 norms used to set the adaptive thresholds).  The routine integrate_hex (`fun, zlev, level`) integrates fun on the grid defined at scale level and vertical level `zlev`.  Note that the triangular cells are not overlapping, but the hexagonal cells overlap between levels.  To compute over a portion of the grid, modify fun by including the appropriate mask.
<a id="markdown-header-712-horizontal-diffusion"></a>
### 7.12 Horizontal diffusion
Although WAVETRISK is stable without horizontal diffusion when run non-adaptively, horizontal diffusion of the prognostic variables is required for adaptive runs for both atmosphere and ocean modes.  It is also recommended for non-adaptive runs to remove grid scale vorticity noise.  

The type of diffusion is specified by the parameters `Laplace_sclr` (scalars), `Laplace_divu` (divergent part of velocity) and `Laplace_rotu` (rotational part of velocity) to `0`, `1`, or `2`:
<pre>
<code>
Laplace order
      0          no horizontal diffusion
      1          Laplacian diffusion
      2          bi-Laplacian hyperdiffusion (default for all variables)
</code>
</pre>
**Viscosity.** The viscosity of each type is set by a diffusion number per step, `C_visc` (`nu_scale` in `utils_mod`):

  nu = `C_visc` r<sub>dif</sub> / dt · (dx<sup>2</sup> / (8 ρ))<sup>L</sup> for scalars (`S_MASS`, `S_TEMP`) and for
  the divergent part of velocity (`S_DIVU`),

  nu = `C_visc` r<sub>dif</sub> / dt · (dx<sup>2</sup> / (24 ρ))<sup>L</sup> for the rotational part (`S_ROTU`),

- L is the Laplace order.
- dt is the step taken, so `C_visc` is the diffusion number of one step whatever the step rule (Section 7.14).
- r<sub>dif</sub> is the real-axis stability limit of the Runge-Kutta scheme (2.77 for RK4, 2.51 for RK3).
- dx = `dx_avg(max_level)` is the mean spacing of the finest level.
- 8/dx<sup>2</sup> and 24/dx<sup>2</sup> are the regular-hexagon Gershgorin bounds of the node Laplacian (scalars;
  grad div has the same nonzero spectrum) and of the edge rot-rot operator.
- ρ is a fixed factor for the irregular grid: 1.10 for scalars and `S_DIVU`, 1.65 for `S_ROTU`.
- nu is the same everywhere in a run. It depends on the finest level, the step and `C_visc`, not on the local cell.

The scalars are the layer mass μ (`S_MASS`) and the mass-weighted potential temperature Θ = μθ (`S_TEMP`). Both are
diffused with the same operator, and the production test cases give them the same `C_visc`. So D(μθ<sub>0</sub>) =
θ<sub>0</sub> D(μ), and a uniform θ stays uniform. Different values for the two would generate spurious θ anomalies
wherever μ varies.

The factors are conservative. On the bisected grids, the Gershgorin bound of each cell's actual stencil (pentagons
included) is at most 0.96 (node) and 0.99 (edge) of the bound nu assumes. The true largest eigenvalue is 0.71-0.76
(node) and 0.64-0.68 (edge) of it. It rises slowly with the number of bisections above the coarsest level (from 0.71 at
`min_level` to 0.76 four levels finer) and is uniform over the sphere: it is not larger near the pentagons or the edges
of the icosahedron.

**Stability.** For L = 2 the diffusion is stable while `C_visc` ≲ (r<sub>max</sub>/r<sub>dif</sub>) / ρ<sub>true</sub><sup>2</sup>,
where ρ<sub>true</sub> is that ratio. This gives about 1.75-2.0 for scalars and `S_DIVU`, and 2.2-2.5 for `S_ROTU`. The
limit is set on the finest level, the same everywhere on it. Instabilities above it appear first near the pentagons in
`climate` and at the coast in `drake`.

**Choice of `C_visc`.** The production values are the optimum between accuracy and robust stability:
- the best accuracy against a run one level finer (the "truth", scored on `level_start`) at acceptable cost;
- with a margin below the stability ceiling measured for each type, raising one type at a time.

| test case (step) | type | `C_visc` | ceiling: largest stable / first unstable | margin |
|---|---|---|---|---|
| `climate` J5-J7 (RK4, `"gershgorin"`, 133 s) | scalars (μ and Θ) | 0.05 | 1.5 / 2.0 | 30 |
| | `S_DIVU` | 0.25 | 1.75 / 2.0 | 7 |
| | `S_ROTU` | 0.6 | 2.2 / 2.6 | 3.7 |
| `drake` J6-J8 (RK3 `mode_split`, `"baroclinic"`, 267 s) | scalars (μ and Θ) | 0.552 | 1.6 / none found | > 2.9 |
| | `S_DIVU` | 0.5 | 0.92 / 1.2 | 1.8 |
| | `S_ROTU` | 0.3 | 1.3 / 1.6 | 4.3 |

- The margin is the largest stable value over `C_visc`.
- The `climate` ceilings are the same at J4-J6. From the eigenvalue growth with depth, they are about 10 % lower for
  grids two levels deeper than J5-J7.
- `drake`'s `S_DIVU` ceiling is below the eigenvalue estimate: the blow-up starts at the coast and takes about a day
  at 1.2.
- `drake` without `mode_split` uses the same values. Its ceilings have not been measured.

How each value was chosen:
- *`S_ROTU`* controls the grid-scale noise. On these grids the finest-level velocity wavelets are mostly rotational.
  Lowering it improves accuracy against the truth until the finest-level energy starts to pile up. The value keeps a
  margin near 4. In `climate`, 0.3 is 5 % more accurate in velocity at 5 % more dof and 2 % more cost.
- *`S_DIVU`*: in `climate`, larger values make every field worse against the truth, and 0.1 lets the divergent
  grid-scale wavelets grow and degrades surface pressure. `drake`'s value stays well below its slowly growing divu
  instability.
- *Scalars*: in `climate` the scalar value has no measurable effect on accuracy between 0.02 and 0.08. In `drake`,
  lower values add grid-scale noise in potential temperature.

With these values:
- `climate` J5-J7: velocity error against the J5-J8 truth 2.4 × 10<sup>-2</sup>, potential temperature
  1.8 × 10<sup>-2</sup> (8.7 h from day 30).
- `drake` J6-J8: velocity 1.25 × 10<sup>-2</sup> against J6-J9 (day 32).

Cost on one node of 64 tasks (legacy layout):
- `climate` J5-J7 (160 Domains, 30 layers): about 1.2 s per step at 340 k degrees of freedom. Near that dof the cost per
  step is 0.64 s + 1.65 × 10<sup>-6</sup> s × dof when a lower viscosity adds dof (finest level), and
  0.96 s + 0.66 × 10<sup>-6</sup> s × dof when a lower tolerance does.
- `drake` J6-J8 (640 Domains, 6 layers): about 0.44 s per step at 365 k dof; 0.134 s + 0.82 × 10<sup>-6</sup> s × dof for
  tolerance-driven dof up to 630 k.
- These are local linearisations for this layout. They do not hold for other level ranges, task counts or layer counts.

`climate`'s pentagon reduction of `S_DIVU` (`C_visc(S_DIVU)` 0.05 within 1.5 `dx_avg(min_level)` of a pentagon) applies
only with `Laplace_divu = 1`.

On the adaptive grid each Laplacian, and the divergence of velocity, is computed from the finest level down (`multi_level_mod`, Laplacian prepass). Where a coarse edge has a finer level the flux is the restricted one ([Section 7.10](#markdown-header-710-calculations-on-adapted-grid)), so the coarse divergence and Laplacians of the scalars are the scalar restriction of the finer ones, as the trends are.

<a id="markdown-header-713-split-steps"></a>
### 7.13 Split steps
**The principle: coarse = restricted fine.** Each prognostic field q (mass μ, mass-weighted potential temperature Θ, velocity u, and the soil fields and `tke` where present) is held on every level of the adaptive grid. The value at a coarse node or edge is the *restriction* of the next finer level: R<sub>p</sub> for node fields, R<sub>u</sub> for velocity (both defined below). The finer levels are the inverse wavelet transform of the coarse values and the kept wavelets. So the coarse values are authoritative: they carry the mass, and a save (coarse values and wavelets) reproduces the state exactly. Every change of the solution must leave this property true. The dynamics and the split steps reach it in different ways:

| | Dynamics: each Runge-Kutta stage | Split steps |
|---|---|---|
| Which | the trend of the hydrostatic equations | Simple Physics with its soil; vertical diffusion and TKE; the vertical remap; Euler steps with a pointwise trend (drake relaxation, jet nudging, Held-Suarez forcing) |
| Computed | at every level, finest first | column by column, each level on its own |
| Restriction | built into the trend: each coarse trend is replaced by the restriction of the finer one | applied afterwards to the increment δ = q\* − q<sup>n</sup> |
| Then | `WT_after_step` | `WT_after_step` |

Here q<sup>n</sup> is the field before the step and q\* after it.

**Dynamics.** In each Runge-Kutta stage the trends are computed from the finest level down. At every coarser level the computed trend is replaced by the restriction of the finer level's trend (Dubos & Kevlahan 2013, DK13, Algorithm 2):
- for μ and Θ, the flux divergence is restricted conservatively (R<sub>F</sub>);
- for u, the whole velocity trend is restricted (R<sub>u</sub>), including the pressure-gradient term θ∇Exner and, with `mode_split`, the explicit free-surface gradient of the stage.

Restriction is linear. Each stage value is a linear combination of states that satisfy coarse = restricted fine and of trends that are restricted. So the stage update keeps the property, stage after stage, without any further correction.

After every stage `WT_after_step` (`adapt_mod`) does three things: it computes the wavelets, sets those outside the adjacent zone (mask < `ADJZONE`) to zero, and rebuilds the finer levels by the inverse transform on the adapted grid. Because the coarse values are already the restriction, this changes a computed value only at a transition between resolutions, where the interpolation stencil of a kept node includes a node that is not computed. That correction is part of the method (Aechtner, Kevlahan & Dubos 2015, AKD15; Aechtner 2014, pp. 58-59).

The last stage's transform is forward only: it computes the wavelets and skips the inverse. The adapt (or the remap, below) follows at once and rebuilds the finer levels itself from the same coarse values and wavelets.

**Split steps.** A split step updates each column at each level on its own, so restriction is not built in: a coarse column computes its own physics, not the restriction of its children's. Each split step therefore runs between `split_step_start` and `split_step_end` (`adapt_mod`; `split_scalar_start` and `split_scalar_end` for `tke`):

1. `split_step_start` keeps q<sup>n</sup>.
2. The step changes q in the columns it computes (see "Which columns" below).
3. `split_step_end` forms δ = q\* − q<sup>n</sup> in those columns, and zero elsewhere (`split_increment`). It restricts δ from the finest level down (`restrict_increment`), replacing each coarse increment by the restriction of the finer ones, and adds the result to q. Then it calls `WT_after_step`, as after a Runge-Kutta stage.

The two restrictions are those of the dynamics:
- *R<sub>p</sub>, subsample and lift* (`Restrict_scalar`): the parent takes its even child's value, lifted by the wavelets of the child's 12 odd neighbours. Only the wavelets of kept odd children (mask ≥ `ADJZONE`) are used, the ones `compress_wavelets` keeps. R<sub>p</sub> is the operator the inverse transform inverts, so restriction followed by the inverse transform returns the kept fine values exactly. It is conservative: a split step that conserves a column integral at the finest level conserves it on the coarse levels too.
- *R<sub>u</sub>, half-edge mean* (`Restrict_velo_inc`): a coarse edge takes the mean of its two half-edges, where both are kept and computed. It conserves circulation, and therefore vorticity (DK13).

**Why the increment.**
- *Linearity.* R(q<sup>n</sup> + δ) = R(q<sup>n</sup>) + R(δ), and R(q<sup>n</sup>) is already the coarse value of q<sup>n</sup>. So only R(δ) is new, and it is all that is computed.
- *Precision.* A split step usually changes a field by a small fraction of its size. Restricting the small δ, rather than the large q\*, avoids rounding the large field again; a column the step leaves unchanged contributes exactly zero.
- *The dynamics' wavelets are preserved.* Where δ = 0 the fine values, and so the dynamics' wavelets, are untouched.
- *Uncomputed children cannot corrupt their parents.* A child the step does not compute (a `TRSK`-only node outside the set below, or a `ZERO` node) has δ = 0 and is skipped by the restriction. A stale or interpolated value there never reaches the coarse level.

**Consecutive split steps.** Each split step ends with coarse = restricted fine, so the next starts from a consistent state. No adapt runs between them, so the masks, and with them R<sub>p</sub> and R<sub>u</sub>, are the same linear operators throughout. The coarse change after several split steps is therefore Σ<sub>i</sub> R(δ<sub>i</sub>) = R(Σ<sub>i</sub> δ<sub>i</sub>): the restriction of the total fine increment. Each split step still closes with its own restriction and transform, because the next one reads values that only the transform makes consistent: the nodes at transitions, and the `TRSK`-only nodes it interpolates. In a time step these are:

- at the step's start (`split_steps`): the column split step, which is vertical diffusion and TKE (ocean) or Simple Physics with its soil, or Held-Suarez forcing (atmosphere); then the test case's own split step (`split_step_case`: drake relaxation, jet nudging);
- after the dynamics: the vertical remap when due (`remap_step`), a split step of its own. Its inverse transform runs first, because the dynamics' last transform was forward only and the remap reads every level. Its own transform is forward only, because the adapt follows.

**Which columns a split step computes.** The computed nodes have mask ≥ `TRSK`. Nodes with mask from `TRSK` to below `ADJZONE` (the `TRSK`-only nodes) exist so that the dynamics' TRSK operators have complete stencils; their values are normally interpolated. A split step computes every node with mask ≥ `ADJZONE`, and of the `TRSK`-only nodes only those whose value is read before the inverse transform rebuilds them (`set_col` in `wavelet_mod`):
- an even node with a kept odd node among its 12 odd neighbours (an interpolation stencil of a kept wavelet, and the lift stencil of R<sub>p</sub>);
- a node that owns a kept edge (mask ≥ `ADJZONE`): the edge's value comes from its owner's column.

The other `TRSK`-only nodes keep δ = 0 and are interpolated by the inverse transform. On the J4-J6 climate case this computes 26% fewer columns than all nodes ≥ `TRSK`; on drake 7% fewer. The edges a node owns (RT, DG, UP) are computed where the node is, as `du_source` does in the dynamics (the one-sided edge rule).

**Order in a time step** (`main_mod`'s `time_step`), with P the split steps, D the dynamics, R the remap and A the adapt:

1. `dt` is the size set at the end of the previous step; `dt_taken` = `dt`.
2. P: `split_steps (dt)` on the state at the step's start.
3. D: `dt_step` or `dt_step_split`, last transform forward only.
4. R: `remap_step`, when due: the minimum relative mass, read after D at the active nodes, is below `min_mass_remap`, or `iremap_max` steps have passed.
5. A: `adapt_grid`. The grid adapts on the state after D and R. The physics never refines the grid directly; it acts on the grid only through the state the dynamics evolve.
6. The clock advances and the next step's size is computed. Then, at a save, the checkpoint and the export; otherwise a regrid when due. They all see the end-of-step state, and nothing is pending.

The first step's P acts on the initial state (after the initial adapt) before any dynamics; the last step ends with D, R and A. Compared with the earlier order (D, A, P, R), the operators run in the same sequence except that the remap now follows the dynamics, and one P moves from the run's end to its start.

Simple Physics places the sun at `time`, the time of the state it receives. The earlier order computed the same instant as `time + h` after the dynamics. The two can differ in the last bit, because `time` is `itime / time_mult` on the integer clock.

The TKE closure's `tke` is restricted and transformed like `sol`. Its inverse transform waits for the next reader of `tke` or the next adapt, whichever comes first (`tke_inv_pending`); both rebuild `tke` from the same coarse values and wavelets.

**Saves.** A checkpoint holds the end-of-step state, the grid the adapt just set, and nothing pending: version 6 ([Section 3.2](#markdown-header-32-checkpointing-and-restarting)). Version 5 also held a pending flag and the step size, for checkpoints of the earlier order, whose restart ran the pending split steps and remap; it is no longer read.

**The free surface.** With `mode_split` the free surface and the layer correction of `free_surface_update` are computed at each level in the dynamics' earlier form: each level computes its own values and `WT_after_step` keeps the coarse ones. This conserves mass to round-off, because the coarse values stay authoritative. The increment form was tried here and drifted mass by about 3×10<sup>-8</sup> over 300 drake steps, so it is not used. The velocity update (`u_update`) takes the restricted free-surface gradient: `restrict_edge_field` replaces it at each kept parent edge by R<sub>u</sub> of the finer level's, as the Runge-Kutta stages do for the explicit gradient. A free surface consistent across levels needs a composite elliptic solve, planned as a separate change.

The free-surface equation at a level (Kevlahan & Lemarié 2022, *Geosci. Model Dev.* 15, 6521–6539, eq. 18) follows from inserting the velocity correction (eq. 17) in the continuity equation, so the source and the operator must use the same coarse flux. Both use each level's own: the source (`cal_rhs_elliptic`, through `flux_divergence`) and the operator (`elliptic_lo`) compute the flux at every level from that level's values, without the flux restriction of [Section 7.10](#markdown-header-710-calculations-on-adapted-grid). A restricted flux in the source alone does not match the operator. The free-surface step is then unstable where the barotropic step number θ<sub>1</sub>θ<sub>2</sub> g H dt<sup>2</sup>/dx<sup>2</sup> of the finest level is small, and more so the more levels there are.

**Tests.** A test harness outside the source (a patch on top of it) checks the method:
- test A counts the mask classes behind the column rule above;
- test B applies a synthetic split step (add a constant, or scale by 1 + ε) and checks that it is kept exactly. It is kept to round-off at every node with mask above `ZERO`. At `ZERO` nodes (outside the grid) the values can differ from the exact ones by up to a quarter of the change; no computation reads them.
- test C measures how much `WT_after_step` changes computed values after each Runge-Kutta stage and each split step.

After a split step test C is at round-off. After a Runge-Kutta stage or the free-surface update it is at round-off for velocity. μ and Θ change only at transitions, by design. A transition here includes a coarse node whose finer children are all kept but which has at least one edge with mask below `RESTRCT`: the flux through that edge is the coarse level's own, so the coarse tendency is not exactly the restriction of the finer one. Where all the edges of a coarse node are restricted, μ and Θ are at round-off, at the 12 pentagons as elsewhere.

References: Dubos & Kevlahan 2013 (DK13), Aechtner, Kevlahan & Dubos 2015 (AKD15), Kevlahan & Dubos 2019 (KD19), and M. Aechtner, *Adaptive wavelet modelling of geophysical flows on the sphere*, PhD thesis, McMaster University, 2014.

<a id="markdown-header-714-time-step"></a>
### 7.14 Time step
With `adapt_dt = .true.` the step is recomputed after every step and after every grid adaptation (`cal_min_dt` in
`main_mod`, through `cpt_dt`): it is the smallest step allowed by any active node (mask ≥ `ADJZONE`) in any layer. A cell
the adapt has just added counts from the next step on. With `adapt_dt = .false.` the step is `dt_init`.

The rule is chosen by `dt_rule`. Notation: c is the wave speed of the layer (acoustic, sqrt(γ R<sub>d</sub> T), for
compressible runs; `wave_speed` otherwise), |u<sub>e</sub>| the speed on the node's own three edges (RT, DG, UP; each
edge is checked in the cell of the node that holds it), d<sub>e</sub> = `len` and l<sub>e</sub> = `pedlen` the edge
length and the dual edge length, and A<sub>i</sub> the hexagon (pentagon) area:

| `dt_rule` | step at node i | cap | used by |
|---|---|---|---|
| `"edge"` (default) | `cfl_safety` min<sub>e</sub> r<sub>adv</sub> d<sub>e</sub>/4 / (\|u<sub>e</sub>\| + c) | `dt_init` | |
| `"gershgorin"` | `cfl_safety` r<sub>adv</sub> / ((max<sub>e</sub> \|u<sub>e</sub>\| + c) sqrt(G<sub>i</sub>)) | sqrt(2) `dt_init` | `climate`; `drake` without `mode_split` |
| `"baroclinic"` | `cfl_baroclinic` r<sub>adv</sub> / ((max<sub>e</sub> \|u<sub>e</sub>\| + `c_baroclinic`) sqrt(G<sub>i</sub>)) | none | `drake` with `mode_split` |

r<sub>adv</sub> is the real-axis stability limit of the Runge-Kutta scheme for advection.

**The Gershgorin factor.** G<sub>i</sub> = (2/A<sub>i</sub>) Σ<sub>e</sub> l<sub>e</sub>/d<sub>e</sub>, summed over the
cell's six edges (five at a pentagon), is the Gershgorin bound of the node Laplacian of that cell. It uses the cell's
actual geometry, so it holds on pentagons and on the distorted cells of the bisected grid:
- On a regular hexagon G = 8/d<sup>2</sup>, against the true largest eigenvalue 6/d<sup>2</sup>. The rule's step is
  then sqrt(2) times the edge rule's.
- On the adapted grids it is 1.53 times the edge rule's step in `climate` (J5-J7) and 1.55 times in `drake` (J6-J8).

G<sub>i</sub> depends only on the grid, so it changes only where the adapt adds or removes cells. It is evaluated with
the step, after every step and every adapt.

**The baroclinic rule.** With `mode_split` the external mode is implicit (Section 6.1). The step is then limited by the
first baroclinic mode and advection. `c_baroclinic` is the first baroclinic gravity-wave speed of the initial layers. The
test case computes it in `initialize_dt_viscosity`; `drake` uses the eigenvalues of the hydrostatic Boussinesq layer
matrix at a reference column (`layer_mode_speed`). Until it is set (the initial grid), the edge rule is used. The rule
requires incompressible equations with `mode_split`. `drake` sets `cfl_baroclinic = 0.4`, which gives 1.84 times the
edge rule's step at J6-J8 with or without the TKE closure.

The step does not include the coupling between levels. In every configuration measured, the ratio of the rule's step to
the edge rule's step is constant in time to 0.1-1 %.

<a id="markdown-header-8-paraview-visualization"></a>
## 8. Paraview visualization
WAVETRISK saves prognostic variables and some diagnostic variables for each vertical layer in a set of `*.vtk` https://vtk.org format paraview binary files (one for each layer) on initialization and at time intervals specified by `dt_write` (in days). The type of grid is specified by `vtk_grid` which takes the values `"tri"` (triangular grid, default) or `"hex"` (hexagonal grid).  The `tri` format saves a single adaptive grid of triangular cells from all active levels. The cells do not overlap and cover the sphere once. The `hex` format saves the hexagonal cells (pentagonal at the 12 pentagons) of all active nodes, once per node and level, the poles included. Hexagons of different levels overlap: where a level is active, the coarser cells below it are in the file too. A sum over the whole `hex` file is therefore not a global integral, even if weighted by area; use the `tri` file, with cell areas as weights, for integrals and statistics. The field `Level` selects the hexagons of one level. For each data export, vtk files for all layers are compressed into a single `*.vtk.tgz` file. Once uncompressed the vtk data for each layer can be viewed directly in `(x,y,z)` coordinates on paraview as a spherical shell. 
<a id="markdown-header-81-selecting-objects-to-display"></a>
### 8.1 Selecting objects to display
Load `vtk` data files. Click on the window and then in the pipeline browser: toggle `eye` icon to left of object to activate or de-activate its display in window. May need to open "Properties" window.

<a id="markdown-header-82-overlaying-topography"></a>
### 8.2 Overlaying topography
Load `vtk` data files again, click the `eye` icon and select `Mass` variable.  Open color map editor, check "Enable opacity mapping 
for surface", set `Number of table values` to 2 with values 0 and 1. Click the `Gear` icon in `Mapping data` and verify that the opacity for value 0 is 0 and opacity for value 1 is 1.

The `Color transfer function value` for 1 can be set to, e.g., (0.2, 0.2, 0.4) for land areas.

<a id="markdown-header-83-display-time"></a>
### 8.3 Display time
    Filters -> Annotation -> Annotate Time Filter
Need to click on `Apply` to be able to format font and location.
Uses `printf` format (e.g. `%4.2f`). Use shift and scale to convert filenumber to correct units.

<a id="markdown-header-84-display-text"></a>
### 8.4 Display text
    Sources -> Text
Need to click on `Apply` in `Properties` to be able to format font and location.  Font size 22 points is a good choice for text in axes and labels.

<a id="markdown-header-85-edit-color-bar"></a>
### 8.5 Edit color bar
    View -> Color Map Editor
Click on `rainbow` with black e (upper right) to edit color bar legend. Click on `Gear` to get all properties. 
Usually want to unclick `Add Range Labels`. Click on `heart` to change the colour palette: `Rainbow Desaturated` is a good choice in general.

<a id="markdown-header-86-number-format"></a>
### 8.6 Number format
Paraview uses printf formats: e.g. `%1.1f` (standard) or `%1.0e` (scientific notation).
`%#f` always prints decimal point (usually don't want that!).

Use `Interpret values as categories` for simple display of grid resolution levels.

<a id="markdown-header-87-surface-plots"></a>
### 8.7 Surface plots
Ensure you click "apply" in `Properties` to be able to use filters (like contour or smoothing).

    View -> Equalize views to ensure equal window sizes 

    Set axis labels to 20 points, colorbar thickness to 8 and length to 0.6 (in general)

    surface (not slice) 

    View -> Light inspector

In `Key` set `Int` to 1 to avoid dim colors.  Could also adjust `Ele` (elevation) and `Azi` (azimuth) to ensure direct light (e.g. 0, 0 for z view).

<a id="markdown-header-88-slices-through-3d-data"></a>
### 8.8 Slices through 3D data
To view a slice through a 3D dataset (e.g., a horizontal or vertical plane at a specified location):

Load dataset (e.g., `*.vti`), click `Apply` in `Properties`

<pre>
<code>
    Filter -> Common -> Slice
</code>
</pre>
and click open `Eye` in `pipeline`.

In `Properties` panel select `Slice type -> Plane`

In `Plane` parameters panel unclick `Show plane` and select appropriate direction (`X Normal` for zonal slice, `Y Normal` for meridional slice, `Z Normal` for horizontal slice)

Click appropriate `View` direction (`-X` for zonal slice, `-Y` for meridional slice, `-Z` for horizontal slice)
  
Select `depth` in `Origin` boxes (e.g., `[0,0,1` for `P/Ps = 1` for a horizontal slice)

Don't forget to rescale vertical data as appropriate (e.g. by factor 100 in z direction for `P/Ps` data)

Select variable (e.g., `Vorticity`)

In Properties panel check Data Axes Grid, then click Edit and click Gear to get all options. Set font sizes (e.g., 20 for `Title font`, 18 for Axis Labels)
    
Set `Axes` To Label (e.g., `Min-Y`, `Min-Z`)

In `Background` unclick Use `Color Palette` for `Backgroun`d and set background colour to `white` 

Click `Apply`

<a id="markdown-header-89-set-axes"></a>
### 8.9 Set axes
To set bounding axes for a figure you use the `Clip` filter
<pre>
<code>
    Filter -> Common -> Clip
</code>
</pre>
and click on click open `Eye` in `pipeline` to show the `Clip` (unclick other objects in pipeline).  

In `Properties` set `Clip type` to `Box`. 

In `Box parameters` unclick `Show box` and set `Position` (origin) and `Length` appropriately for each direction.  Click `Apply` and select field (e.g. `Vorticity`). 

If the image is blank for a longitude-latitude projection you may need to change the z-direction `Position` and `Length` to ensure the z coordinates of the longitude-latitude projection are included.

<a id="markdown-header-810-transform-data"></a>
### 8.10 Transform data
<pre>
<code>
    Filter -> Alphabetical -> Cell Data to Point Data
</code>
</pre>
To convert `Cell` data (e.g. hexagons) to `Point` data (that can be used by filters like contour).

<a id="markdown-header-811-save-current-view-point"></a>
### 8.11 Save current view point
Click on `camera+` icon to save current view point for future use.

<a id="markdown-header-812-python-scripting"></a>
### 8.12 Python scripting
<pre>
<code>
    View -> Python Shell (opens a python shell to run *.py python scripts)

    Tools -> Start Trace
</code>
</pre>
Can record your modifications as a python script to reuse commands later or in a script.

<a id="markdown-header-813-save-figure"></a>
### 8.13 Save figure
To save the current figure as a `.png` file (i.e. all render views) it is best to work full screen.
<pre>
<code>
    File -> Save Screenshot

    Click Gear to see all options

    Click Save All Views

    Set Image Resolution to actual screen resolution (e.g., 4480 x 2520)

    Set Font Scaling to Scale Fonts Proportionally

    Click Transparent Background

    Set Compression Level to 0 (no compression)

    Save settings and click OK
</code>
</pre>
You may need to adjust font sizes and colour bar positions after checking the `.png` file. Crop the `.png` file to remove extra blanks space using a utility like `Preview`.

<a id="markdown-header-814-save-animation"></a>
### 8.14 Save animation
<pre>
<code>
    File -> Save Animation
</code>
</pre>
Click on `Save All Views` and then save as `.jpeg` (don't click `transparent view`).

Then convert `.jpeg` to `.mov` format usable in keynote (for example):
<pre>
<code>
    ffmpeg -r fps -i base%4d.jpeg -vcodec mpeg4 -q:v 10 base.mov
</code>
</pre>
For example
<pre>
<code>
    ffmpeg -r 12 -i test.%4d.jpeg -vcodec mpeg4 -q:v 10 test.mov
</code>
</pre>
where: `fps` is the number of frames per second, `base` is the base name of `.jpg` files and `%4d` is the frame numbering (e.g. `test.0001.jpeg`, `test.0002.jpeg` etc). 
NB: need to include `-start_number` option if first file does not start at zero 0. 

For example:
<pre>
<code>
    ffmpeg -r 12 -start_number 10 -i test.%4d.jpeg -vcodec mpeg4 --q:v 10 test.mov
</code>
</pre>

<a id="markdown-header-815-save-state"></a>
### 8.15 Save state
To save the complete state of a session (including window layout, dataset names, pipeline, fonts colour bars, etc.) : 
<pre>
<code>
    File -> Save State...
</code>
</pre>
To load a saved state: 
<pre>
<code>
    File -> Load State...
</code>
</pre>

<a id="markdown-header-9-VTK-data-analysis"></a>
## 9. VTK data analysis
An extensive set of python codes are provided in `~/post/paraview` for performing various conversions (e.g., from `vtk` to `vti` or `vtp` format), for constructing a 3D data set from the layer data and performing statistical analysis using the `vtk` data files. For example, `xyz2lonlat.py` computes the longitude-latitude projection from the spherical data, while `xyz2lonlat_layers.py` is a parallel version to do the conversion for all layers. The scripts are listed in [Section 4.2](#markdown-header-42-data-analysis-of-vtk-files-using-python-scripts).