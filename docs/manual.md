# WAVETRISK 3.1
## Users manual and code description
2027-01-01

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
##### WAVETRISK 3.1 (in preparation)
Results of `drake` and `climate` differ from those of 3.0.1.

- Every coarse value that a kept wavelet reads is the restriction of the finer level, so the trend of a wavelet is that of the finer level and mass is conserved to round-off, also at the pentagons ([Section 7.10](#markdown-header-710-calculations-on-adapted-grid)).
- Adaptive grid: the thresholds of the wavelets follow the cell area of their level, so that `tol` controls the same L2 error on every level; the adjacent zone is chosen by the size of the wavelets around each point; an edge is kept together with its two nodes ([Section 7.10](#markdown-header-710-calculations-on-adapted-grid)).
- Energy: the diffusion of the rotational velocity, and the velocity of the wavelets that the adapt drops, are projected on the kept wavelets in the energy norm ([Section 7.12](#markdown-header-712-horizontal-diffusion), [Section 7.10](#markdown-header-710-calculations-on-adapted-grid)).
- Horizontal diffusion is a split step by default (`diffusion_scheme = "split_step"`): one evaluation per time step instead of one per Runge-Kutta stage. `C_visc` is now relative to the stability limit of the split step, and `climate` has about half the previous rotational viscosity ([Section 7.12](#markdown-header-712-horizontal-diffusion)).
- Speed: with diffusion as a split step, at 160 tasks and the same viscosities, a step takes 14 % less time in `climate` (J5-J7, 30 layers, Simple Physics) and 6.5 % less in `drake` (J6-J8, 60 layers). The lower rotational viscosity adds about 11 % active points at `tol` 0.1.
- Speed: the kernels of the trends and of the wavelet transforms visit a node once for a block of layers. With identical results a step takes 5 % less time in `climate` (J5-J7, 30 layers) and 4 % less in `drake` (J6-J8, 60 layers, TKE closure), both at 160 tasks ([Section 1.2](#markdown-header-12-optimization)).
- `climate` remaps the vertical coordinate at least every 2 steps ([Section 7.4](#markdown-header-74-vertical-coordinates)).
- Checkpoints also hold the masks of the kept wavelets (version 7). Those of 3.0 (version 6) and legacy checkpoints still load ([Section 2.2](#markdown-header-22-checkpointing-and-restarting)).
- Each save prints the number of computed nodes, the measure of the cost of a step ([Section 1.1](#markdown-header-11-load-balancing)).
- The archived test cases use the routines of 3.1, and run and restart again; their physical results are not validated ([Section 4.5](#markdown-header-45-archived-test-cases)).
- `DEBUG=check` builds again, for every test case.
- An error while a checkpoint is written or read, for example a full disk, ends the run on every task with a message, and a run stops if the checkpoint was made with another number of layers or another physics model ([Section 2.2](#markdown-header-22-checkpointing-and-restarting)).
- Post-processing: means over the sphere and over latitudes are weighted by the area (`lonlat_to_3D.py`; the global mean of the `.csv` file was unweighted, too cold by about 10 K for a typical temperature), exports are dated in years of 365 days, and averages and differences of exports stop if the grids differ. `EnergyDiagnostics` of `statistics.py` includes the pressure of the sea-surface height (it was left out by default: earlier pressure fluxes and their convergence are not valid). `native_zonal_statistics.py` interpolates linearly between the layers (before, each level had the value of the layer that contains it, with errors of 1-2 K at mid-levels for 30 layers); `--vertical-interpolation layer` gives the earlier values. It no longer smooths the profiles in the vertical by default (`--vertical-smoothing 1` gives the earlier filter, which changed the temperature of the top level by 20 K and lowered the eddy kinetic energy by 4.5 % for 30 layers). `native_zonal_statistics.py` takes about half the time per export, with identical results ([Section 3.2](#markdown-header-32-data-analysis-of-vtk-files-using-python-scripts)).
- The drag of the unresolved mountains (`sso`) follows the scheme of the Japan Meteorological Agency throughout and works with both physics packages. `make_NCAR_topo` computes the statistics it needs: make the topography file again to use it ([Section 5.3](#markdown-header-53-subgrid-scale-orography)).
- Spherical harmonics: the kinetic energy spectrum `u` is that of the velocity, no longer that of the speed; the spectral fluxes weight the vorticity term correctly (earlier fluxes are not valid), use vector spherical harmonics, so that each degree is one scale, and use the layers' thickness in every layer; the longitude-latitude grid of the projection has the right spacing; the local window of `spec_type = sphere` is at the given longitude, and its spectrum has the units of the other option ([Section 3.3](#markdown-header-33-spherical-harmonics-global-and-local-spectral-analysis)). The option `sphere` solves for fewer degrees (its spectra were wrong by orders of magnitude), local spectra have their averages with the error of the estimate, and the program stops for input that it cannot use.

##### WAVETRISK 3.0.1
Less time per step than 3.0, with identical results: 3.5-6.7 % less at 160 tasks and 4.3-5.6 % less at 640 tasks on Trillium ([Section 1.3](#markdown-header-13-coarsest-grid)). The trend kernels no longer build small temporary arrays, the potential vorticity is computed once per triangle, and the inverse wavelet transform works by blocks of layers and variables.

##### WAVETRISK 3.0
The main changes since 2.6 (the detailed record of the work is `docs/wavetrisk-2.6-notes.md`). Results of `drake` and `climate` differ from those of 2.6.

- Computational-root layouts for any coarse grid (`param_J4_160`, `param_J5_640`, `param_J6_2560` to `param_J9_2560`), with four times as many Domains, and so tasks, as `param_Jn` on the same coarsest grid; the coarsest grid is made at start-up from the grid files, with nothing to prepare. `drake` uses `param_J6` (640 Domains) at every task count up to 640; `climate` uses `param_J5` up to 160 tasks and `param_J5_640` at 640 tasks ([Section 1.3](#markdown-header-13-coarsest-grid)).
- Results do not depend on the number of tasks, on VTK output, or on saves and restarts: a run that saves continues exactly as one that does not ([Section 2.2](#markdown-header-22-checkpointing-and-restarting)). Legacy checkpoints (WAVETRISK 2.6, `.bin` and `.bin.zst` files) still load; the older `.tgz` checkpoints do not.
- Split steps: every change of the solution outside the Runge-Kutta stages (physics, vertical diffusion and TKE (turbulent kinetic energy), the vertical remap, relaxation, nudging, Held-Suarez forcing) is restricted from the finest level down, so coarse values stay the restriction of the finer ones ([Section 7.13](#markdown-header-713-split-steps)).
- Time step and viscosity: one step rule, `dt_rule`, for the whole run, and `C_visc`, the diffusion number of the step taken, set per type ([Section 7.14](#markdown-header-714-time-step), [Section 7.12](#markdown-header-712-horizontal-diffusion)).
- Free surface with `mode_split` (the default for incompressible equations): the source of the elliptic equation uses each level's own flux, as its operator does; the solver tolerances are run parameters ([Section 6.1](#markdown-header-61-barotropic-baroclinic-mode-splitting)).
- Vertical diffusion and the TKE closure consistent with NEMO ([Section 6.2](#markdown-header-62-vertical-turbulent-diffusion-model-and-surface-fluxes)).
- Simple Physics: double precision, a closed surface energy budget and a turbulent diffusivity continuous in the shear and the stratification ([Section 5.1](#markdown-header-51-physics-models-for-the-atmosphere)); it is built as part of the main build, and the build system recompiles only what an edit affects, in one build directory per configuration ([Section 1.2](#markdown-header-12-optimization), [Section 1.4](#markdown-header-14-examples)).
- Vertical remap by the PPR (piecewise parabolic) library ([Section 7.4](#markdown-header-74-vertical-coordinates)).
- VTK export: one compressed XML file per export, with the grid once and every layer's fields ([Section 3.1](#markdown-header-31-viewing-spherical-data-with-paraview)).
- Regrid: the grid is rebuilt in memory between saves when the stored patches have grown well beyond those the adapt needs, and Domains are distributed over the tasks by the size of their stored data ([Section 2.2](#markdown-header-22-checkpointing-and-restarting), [Section 1.1](#markdown-header-11-load-balancing)).
- Also: dynamic thresholds have floors (`theta_floor` in `drake`, [Section 4.2](#markdown-header-42-drake); `u_floor` in `climate`, [Section 4.1](#markdown-header-41-climate)); `nsmth_Laplace` smooths each level of the NCAR topography files, and a run stops when the file does not match the grid (files made before June 2025 must be made again, [Section 5.2](#markdown-header-52-ncar-topography)).
- Standard test suite (`test/suite`): short `drake` and `climate` runs on a few tasks that print PASS or FAIL for task-count independence, saves and restarts, VTK export, regrid, layouts, ZERO-node and halo poison builds, mass conservation, stored references (with tolerances for a new installation) and Valgrind Memcheck ([Section 4.6](#markdown-header-46-standard-test-suite)).
- Speed: `climate` with Simple Physics (J5-J7, 30 layers) at 160 tasks runs about 4-5 times as many simulated days per hour as 2.5. With the same layout and task count a step takes 0.68-0.70 of the time of the December 2026 version of 2.6 for `drake` (60 layers) and 0.69-0.73 for `climate`. Scaling to 640 tasks is in [Section 1.3](#markdown-header-13-coarsest-grid).

<details>
<summary>Earlier versions (2.6 to 0.1)</summary>

##### WAVETRISK 2.6
Faster regular time step for the native domain solver (see `docs/wavetrisk-2.6-notes.md` and [Section 1.2](#markdown-header-12-optimization)). At 160 MPI tasks the adaptive J5–J7 `climate` case with Simple Physics and 30 layers runs 2.0× faster at tolerance 0.025 and 2.3× faster at 0.05. The elliptic solver used by `mode_split` is faster too.

- Boundary exchange routes are cached between grid adaptations.
- RHS boundary exchanges are made for all vertical layers at once, so each grid level needs one communication round.
- The parent velocity source is computed in a single sweep, and flux restriction indices are computed once per RHS evaluation.
- The L2 norms used to set the adaptive thresholds are computed in one pass over all layers and variables (`integrate_tri3`).
- Release builds use link-time optimization and disable floating-point contraction (`-ffp-contract=off`), so that results do not depend on how the compiler inlines code. The Simple Physics package is compiled with optimization, in double precision.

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
- Subgrid scale orography parameterization ([Japan Meteorological Agency 2026](https://www.jma.go.jp/jma/jma-eng/jma-center/nwp/outline2026-nwp/pdf/outline2026_03.pdf), Section 3.2.8, after [Lott and Miller 1997](https://doi.org/10.1002/qj.49712353704)).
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

</details>

## Contents 
[1. Compiling](#markdown-header-1-compiling)  
>[1.1 Load balancing](#markdown-header-11-load-balancing)  
>[1.2 Optimization](#markdown-header-12-optimization)  
>[1.3 Coarsest grid](#markdown-header-13-coarsest-grid)  
>[1.4 Examples](#markdown-header-14-examples)  

[2. Running](#markdown-header-2-running)  
>[2.1 How to prepare working directory](#markdown-header-21-how-to-prepare-working-directory)  
>[2.2 Checkpointing and restarting](#markdown-header-22-checkpointing-and-restarting)  
>[2.3 Running a test case](#markdown-header-23-running-a-test-case)  

[3. Post-processing](#markdown-header-3-post-processing)  
>[3.1 Viewing spherical data with paraview](#markdown-header-31-viewing-spherical-data-with-paraview)  
>[3.2 Data analysis of vtk files using python scripts](#markdown-header-32-data-analysis-of-vtk-files-using-python-scripts)  
>[3.3 Spherical harmonics global and local spectral analysis](#markdown-header-33-spherical-harmonics-global-and-local-spectral-analysis)  

[4. Test cases](#markdown-header-4-test-cases)  
>[4.1 climate](#markdown-header-41-climate)  
>[4.2 drake](#markdown-header-42-drake)  
>[4.3 make NCAR topo](#markdown-header-43-make-ncar-topo)  
>[4.4 spherical harmonics](#markdown-header-44-spherical-harmonics)  
>[4.5 Archived test cases](#markdown-header-45-archived-test-cases)  
>[4.6 Standard test suite](#markdown-header-46-standard-test-suite)  

[5. Atmosphere model specifics](#markdown-header-5-atmosphere-model-specifics)  
>[5.1 Physics models for the atmosphere](#markdown-header-51-physics-models-for-the-atmosphere)  
>[5.2 NCAR topography](#markdown-header-52-ncar-topography)  
>[5.3 Subgrid scale orography model (SSO)](#markdown-header-53-subgrid-scale-orography)  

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
>[8.1 Selecting objects to display](#markdown-header-81-selecting-objects-to-display)  
>[8.2 Overlaying topography](#markdown-header-82-overlaying-topography)  
>[8.3 Display time](#markdown-header-83-display-time)  
>[8.4 Display text](#markdown-header-84-display-text)  
>[8.5 Edit color bar](#markdown-header-85-edit-color-bar)  
>[8.6 Number format](#markdown-header-86-number-format)  
>[8.7 Surface plots](#markdown-header-87-surface-plots)  
>[8.8 Slices through 3D data](#markdown-header-88-slices-through-3d-data)  
>[8.9 Set axes](#markdown-header-89-set-axes)  
>[8.10 Transform data](#markdown-header-810-transform-data)  
>[8.11 Save current view point](#markdown-header-811-save-current-view-point)  
>[8.12 Python scripting](#markdown-header-812-python-scripting)  
>[8.13 Save figure](#markdown-header-813-save-figure)  
>[8.14 Save animation](#markdown-header-814-save-animation)  
>[8.15 Save state](#markdown-header-815-save-state)  

<a id="markdown-header-1-compiling"></a>
## 1. Compiling
The compile options and their default values are given at the start of the `Makefile`. Note that WAVETRISK requires the gnu compiler collection. WAVETRISK is generally Fortran 2008 compliant. WAVETRISK requires the lapack and netcdf libraries (and shtools/fftw for the spherical harmonics post-processing test case).

The standard compiler is `gfortran`. 

`netcdf`, `lapack` and `mpi` are also required (e.g. `openmpi`, `mpich` or `mvapich`). `fftw` is required for the analysis test case `spherical_harmonics`. `zlib` (`-lz`, part of every Linux and macOS system) compresses the VTK export. At run time `zstd` is required for checkpoints.

On bbserv, load the same modules to compile and to run:
<pre>
<code>
    module --force purge; module load spack/1.2 gcc/16.2.0 mvapich/4.1 openblas netcdf-fortran
</code>
</pre>
Add `shtools` for the test case `spherical_harmonics`. The Python post-processing scripts need `spack/1.2 gcc/16.2.0 mvapich/4.1 python-sci` instead. The `Makefile` takes LAPACK from OpenBLAS if the `openblas` module is loaded, and from netlib if the older `netlib-lapack` module is loaded. Set `OPENBLAS_NUM_THREADS=1` in run scripts, since each MPI task needs only one thread.

<a id="markdown-header-11-load-balancing"></a>
### 1.1 Load balancing
WAVETRISK automatically rebalances the computational load statically at each checkpoint and each regrid ([Section 2.2](#markdown-header-22-checkpointing-and-restarting)) using a simple next fit algorithm. A Domain's weight is the size of its stored data (its record in the checkpoint directory), which follows the patches it stores: every loop of a step runs over them, active or not. The number of active nodes would underweight a Domain whose stored grid has grown beyond its active one. The Domains cannot be split, so with few Domains per task the balance stays coarse: with as many tasks as Domains each task holds one Domain. A run with more tasks than Domains stops at the start.

The cost of a step follows the number of *computed* nodes (mask ≥ `TRSK`, [Section 7.10](#markdown-header-710-calculations-on-adapted-grid)) over all levels. Compare the cost of runs with different tolerances or grids by this number, not by the number of active points. Every save prints it in the log, with its mean per task, its largest value on a task with and without the halo, and the efficiency of the distribution: the mean per task divided by the largest value with the halo, which is the parallel efficiency that the distribution of the Domains allows.

<a id="markdown-header-12-optimization"></a>
### 1.2 Optimization
The default, `DEBUG=false`, is an optimized release build: `-O2 -g -march=native -ffp-contract=off` with link-time optimization (`-flto=auto`) at compile and link. There are two debug options: `DEBUG=check` provides extensive debugging checks on generic machines. `DEBUG=asan` includes `-fsanitize=address`, which adds an Address Sanitizer to catch runtime memory errors like out-of-bounds array access, stack/heap overflows, and use-after-free bugs with detailed reports and line numbers.

`-ffp-contract=off` stops the compiler from fusing multiplies and adds. With fusion, results depend on inlining and loop structure, so equivalent code compiled differently would not give byte-identical results. Avoid `-O3`, which has caused incorrect results and crashes in WAVETRISK.

The Simple Physics package is compiled with the same optimization, checking and trapping flags as the main code in every build mode (`FOPT` in the Makefile), without the warnings and without link-time optimization (`PHYS_F90FLAGS`, default `-std=f2003` and `FOPT` less `-flto=auto`): with link-time optimization its results are not byte-identical to those of the package compiled on its own. It is always compiled in double precision (`-fdefault-real-8 -fdefault-double-8`, kept apart from `PHYS_F90FLAGS`). Its sources are in `src/physics/simple_physics` and its build rules in `src/physics/Makefile.inc`. Test cases that use it (`climate` and `spherical_harmonics`) build it as part of the main build, into the subdirectory `simple_physics` of the build directory ([Section 1.4](#markdown-header-14-examples)).

**Boundary exchange and RHS.** Since 2.6 the boundary exchange and the RHS (trend) computation are organized for speed, in every configuration, without changing the arithmetic:
- boundary exchange routes are cached and reused until the communication structure changes after grid adaptation;
- the horizontal diffusion pre-pass and the fine-to-coarse level loop of `trend_ml` are evaluated for all vertical layers together, so that each level exchanges the data of all layers in one round (the arithmetic for each layer is unchanged);
- the kernels of the trends and of the wavelet transforms visit a node once for a block of up to 16 fields (layers and variables): they find the neighbours, the masks and the weights, which are the same for every layer, and then do the arithmetic of the fields one after the other. No field reads another, so the results do not depend on the size of the block. `step1` in the dynamics works layer by layer, because it integrates the pressure up the column.

<a id="markdown-header-13-coarsest-grid"></a>
### 1.3 Coarsest grid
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

For example, J4J7 runs on up to 160 tasks with `PARAM=param_J4_160`, where `param_J4` allows 40. For `drake` the standard layout is `param_J6` (640 Domains), recommended at every task count from 160 to 640; `param_J6_2560` is only for more than 640 tasks. More Domains per task do not balance the load better: at 320 tasks (drake, 60 layers, TKE closure on, day 7.5, Trillium, 22 December 2026) a step took 1008 ms with `param_J6` (2 Domains per task) and 1278–1322 ms with `param_J6_2560` (8 per task), with identical results. For `climate` (J5 coarsest grid) use `param_J5` up to 160 tasks and `param_J5_640` at 640 tasks. With several Domains per task `param_J5_640` is slower than `param_J5` at the same number of tasks, and at 320 tasks (2 Domains per task) it is only about 1.1 times faster than `param_J5` at 160; with one Domain per task it is fast. Per step (version 3.0, J5-J7, 30 layers, day 5, Trillium, 25 December 2026, identical results in every layout):

| Physics, dof | `param_J5`, 160 tasks | `param_J5_640`, 160 tasks | `param_J5_640`, 320 tasks | `param_J5_640`, 640 tasks |
|---|---|---|---|---|
| Simple Physics, 543 k | 198 ms | 331 ms | 173 ms | 65 ms |
| Held-Suarez, 315 k | 154 ms | 261 ms | 142 ms | 55 ms |

Scaling of version 3.0 on Trillium (192 cores per node, at most 160 tasks per node, 25 December 2026): ms per step, with the parallel efficiency relative to the smallest number of tasks of the row in parentheses.

| Case | Layout | 40 tasks | 80 tasks | 160 tasks | 320 tasks | 640 tasks |
|---|---|---|---|---|---|---|
| `drake` J6-J8, 60 layers, TKE closure | `param_J6` | - | - | 1070 | 626 (0.85) | 385 (0.70) |
| `climate` J5-J7, Simple Physics | `param_J5` | 625 | 358 (0.87) | 198 (0.79) | - | - |
| `climate` J5-J7, Simple Physics | `param_J5_640` | - | - | 331 | 173 (0.95) | 65 (1.27) |
| `climate` J5-J7, Held-Suarez | `param_J5` | 494 | 309 (0.80) | 154 (0.80) | - | - |
| `climate` J5-J7, Held-Suarez | `param_J5_640` | - | - | 261 | 142 (0.92) | 55 (1.20) |
| uniform J7, Held-Suarez | `param_J7` | - | - | 116 | 54 (1.08) | 26 (1.10) |

For `drake` the busiest task has 1.8, 2.2 and 4.3 times the average load at 160, 320 and 640 tasks. The efficiencies above 1 of `param_J5_640` are relative to its slow run with 4 Domains per task; against `param_J5` at 160 tasks, its step at 640 tasks is 3.0 (Simple Physics) and 2.8 (Held-Suarez) times faster, an efficiency of 0.76 and 0.71.

Version 3.0.1 gives identical results and takes less time per step: 3.5-6.7 % less at 160 tasks and 4.3-5.6 % less at 640 tasks (Trillium, 26 December 2026). The parallel efficiency at 640 tasks relative to 160 changes by at most 2 percentage points.

A layout for another `param_Jn` is made the same way: copy it, add one to `DOMAIN_LEVEL` and set `ROOT_LEVEL = MIN_LEVEL`. The number of tasks may be any number up to the number of Domains, as for the other layouts; a restart may use a different number of tasks.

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
<a id="markdown-header-14-examples"></a>
### 1.4 Examples
To compile the `climate` test case with `J5` (2°) as the coarsest grid resolution:
<pre>
<code>
    make -j8 TEST_CASE=climate PARAM=param_J5
</code>
</pre>
The executable is `bin/climate`. One `make` builds everything, including the Simple Physics package when the test case uses it (`climate`, `spherical_harmonics`); no other script or step is needed.

**Parallel and incremental builds.** `make -j8` compiles up to eight files at a time and gives the same executable as a serial `make`. The order of compilation comes from the sources themselves: `tools/fdeps.awk` reads the `module`, `use` and `include` lines of every source (including the physics package, the two files of the test case and the files `remap.f90` includes from `src/ppr`) and writes `deps.mk` in the build directory, which lists for each object the objects of the modules it uses and the files it includes. `make` writes this file again whenever a source changes, so after an edit it recompiles the edited file and every file that uses its modules, directly or through other modules, and nothing else. A new source file is added to the list `SRC` in the `Makefile` (or `PHYS_NAMES` in `src/physics/Makefile.inc`); its dependencies need not be written anywhere.

**One build directory per configuration.** Objects and module files are in `build/<TEST_CASE>-<PARAM>-<DEBUG>` (for example `build/climate-param_J5-false`; `-poison` is added with `ZERO_POISON=true` and `-halo` with `HALO_POISON=true`). Changing the test case, the coarsest grid or the build mode therefore never mixes objects compiled for different configurations, and returning to an earlier configuration costs only the copy of its executable to `bin`. `bin/<TEST_CASE>` is always the executable of the configuration built last. The test case's two sources are compiled directly from `test/<TEST_CASE>`.

**Configuration stamp.** Everything else that decides the generated code is recorded in the file `.config` of the build directory: the compiler's path and version, the preprocessor, compiler and linker flags, the flags of the physics package and the libraries. Every object depends on this file, and `make` rewrites it only when its text changes. Loading another compiler or library module, or changing a flag on the command line (for example `FOPT`), therefore recompiles that build directory completely, and a `make` with nothing changed does nothing.

`make clean` is therefore never needed to obtain a correct executable. It removes the build directories of all configurations, which is useful only to free disk space.

**Names.** Fortran does not distinguish upper and lower case, but file systems, `make` and the preprocessor do (and a macOS file system by default does not: two files whose names differ only in case cannot both exist there). WAVETRISK therefore gives case no meaning in the build:
- every source file has the extension `.f90` and is preprocessed (`-cpp`); the form `.F90` is not used;
- file names are in lower case, except the names the user selects on the command line (`PARAM`, `TEST_CASE`) and the established `NCAR_topo.f90`; the file `x.f90` contains the module `x_mod` (or `x`), with the fixed exceptions `param_mod` (in the `PARAM` file), `test_case_mod` (in `test_case_module.f90`) and `dyn_arrays` (in `dyn_array.f90`);
- preprocessor macros are in upper case (`PHYSICS`, `ZERO_POISON`, `HALO_POISON`, the logging macros of `src/physics/simple_physics/use_logging.h`) and no Fortran name may be spelled like one of them in upper case;
- no two `make` variables, targets or files differ only by case.

<a id="markdown-header-2-running"></a>
## 2. Running
<a id="markdown-header-21-how-to-prepare-working-directory"></a>
### 2.1 How to prepare working directory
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

<a id="markdown-header-22-checkpointing-and-restarting"></a>
### 2.2 Checkpointing and restarting
The code checkpoints the data at an interval defined by the test case.  The checkpoint module serializes each domain and writes one compressed archive. Rank zero streams the payloads into a temporary file. Before publication, the ranks compare the decompressed archive against the in-memory directory and every payload byte. The verified archive is renamed into place.

This build writes checkpoints and reads checkpoints and legacy checkpoints (those of WAVETRISK 2.6). It writes version 7 and reads versions 7 and 6, and legacy checkpoints (version 1); the version is in the file header. Any other version stops the restart with `read_checkpoint_directory: checkpoint version N is not supported: this build reads checkpoints (versions 7 and 6) and legacy checkpoints (version 1)`. Earlier executables stop when given a checkpoint of version 7. When both compressed and uncompressed files exist, the compressed archive is authoritative.

**Checkpoints.** Each Domain's record holds, with the model clock, the vertical remap counter. A checkpoint holds the end-of-step state, the grid the adapt just set, with nothing pending ([Section 7.13](#markdown-header-713-split-steps)). The record also holds the values of the coarsest computed level (`MIN_LEVEL`), which lies above the root: the restart starts the inverse wavelet transform from them. In a computational-root layout (`ROOT_LEVEL = MIN_LEVEL`, [Section 1.3](#markdown-header-13-coarsest-grid)) `MIN_LEVEL` is the root itself: its values are the record's coarsest-scale solution, nothing is added, and the restart starts the inverse transform at `MIN_LEVEL`. The record also holds the masks of the kept wavelets, because the wavelets do not give them back: the adapt chooses the masks before it drops the other wavelets, and the drop changes the kept ones ([Section 7.10](#markdown-header-710-calculations-on-adapted-grid)). A restart from version 6 or from a legacy checkpoint, which have no masks, sets them from the saved wavelets. A run that saves, or restarts from its own checkpoint, therefore continues exactly as one that does not. Each run writes checkpoint 0 after its initial adaptation and restarts from it, and a save during a run is followed by such a restart. The restart checks that the Domains' clocks, step and output counters and remap counters agree. The size of the step taken (`dt_taken` in `main_mod`, which `print_log` reports) is not saved: a restart during a run leaves it unchanged, and a new process takes a step before it logs. A fresh Simple Physics restart uses the surface and soil temperatures restored from the checkpoint.

**Legacy checkpoints** (WAVETRISK 2.6: one `.bin` or `.bin.zst` file per checkpoint). The archives `run_checkpoint_nnnn.tgz` written before 7 August 2026 (WAVETRISK 2.5 and earlier), which hold one `_grid` and one `_coef` file per Domain, cannot be read: such a run can be continued only with the version that wrote it. The record holds the clock alone. For an exact continuation of such a run, set `WAVETRISK_LEGACY_IREMAP` to its known positive remap counter at the checkpoint; if omitted, the reader reports the counter it uses. Nothing is pending at a legacy restart, and `MIN_LEVEL` is rebuilt from the root and the wavelets, exact only to round-off.

A restart keeps the time counter `itime` saved in the checkpoint unless `time_end` has changed: recomputing it from the time in double precision would be off by up to several hundred ticks once the counter passes 2<sup>53</sup>. The step number in the step lines is not affected. The adaptive thresholds of layers outside `1:zlevels` (soil layers, a free surface layer) are saved as 0; they are not used. If every Domain load saved in a checkpoint is zero, the restart splits the Domains equally between the tasks, as a fresh start does.


When a checkpoint is written during a run, the run is restarted immediately from the saved checkpoint. This allows for parallel load balancing and pruning of the adaptive data structure by deleting inactive patches. A run can be restarted from a saved checkpoint.
After a save, values at inactive nodes next to pruned patches may differ from those of a run without the save; the solution is unaffected.

Note that patches that do not include significant cells (i.e. cells in the active zone plus the adjacent zone) are deleted from the data structure only when the grid is rebuilt: at a checkpoint or at a regrid (below).  Until then these non-significant cells (labelled with mask `ZERO`) are retained.   A checkpoint+restart therefore changes the adaptive data structure.

**Regrid.** The adapt adds patches as the active region grows or moves, but never removes any, and every loop of a step runs over all stored patches. Between saves the stored grid therefore grows to several times the one the adapt needs (by the end of 300 steps the adaptive J5–J7 `climate` benchmark stores 99% of the uniform J7 grid), and a step costs what the busiest task stores. `main_mod/time_step` therefore rebuilds the grid during a run, at the point of a step where a checkpoint would be saved: `dump_adapt_mpi` serializes the Domains as for a checkpoint but keeps the records in memory, and `restart` reloads them on the new Domain distribution (`checkpoint_mod/load_from_memory`: each task receives its Domains' records from the tasks that held them, by `MPI_Alltoallv`). Nothing is written to disk except a task-local scratch file of the received records, and nothing is compressed or exported. As for a save, the run continues exactly as one that does not regrid: the solution, the grid the adapt chooses and the thresholds are bit for bit those of a run without regrids. Only the inactive patches stored and the Domain distribution differ.

`main_mod/regrid_due` regrids when, since the last regrid, the stored nodes have grown by the factor `regrid_ratio` either over all tasks (the grid grew) or on the busiest task per active node of the grid (the active grid shrank, or moved between tasks), and at the first check of a run before any regrid. It never regrids in the first `regrid_gap` steps after a load (the start of a run, a save or a regrid): this bounds the regrid frequency and avoids the first step after a resume from a legacy checkpoint, whose restart rebuilds the coarsest computed level only to round-off. Both are run parameters in `shared_mod`, which a test case may set: `regrid_ratio = 1.3` and `regrid_gap = 10` by default; `regrid_ratio <= 0` turns the regrid off. Each regrid logs `Regrid at step N: stored nodes before -> after`. A regrid takes 0.1–0.4 s at 160 tasks (a save 10–40 s) and needs, for the time of the reload, memory for up to three copies of the task's serialized Domains.

Even though non-significant patches are deleted, the adaptive grid always ensures that at least the 4 nearest neighbours of significant cells (i.e. cells outside the adjacent zone) are included in each direction. This allows the computation of operators that require at most 5 nearest neighbours. Any such neighbours that are not significant and not computed have the mask value `ZERO` or `CARRIER`. The inverse wavelet transform onto the adaptive grid gives them their data by interpolation. The trend is computed on the `ADJZONE` mask plus the nearest two neighbouring nodes edges and the support of the flux restriction (all labelled `TRSK`, [Section 7.10](#markdown-header-710-calculations-on-adapted-grid)), but only cells in the `ADJZONE` are used for grid adaptation.

**Index of the saves.** Checkpoints (`run_checkpoint_nnnn.bin.zst`) and exports (`run_tttt_tri.vtp`) are numbered separately, with `CP_EVERY` exports per checkpoint, and a restart may change the save interval, so a number alone does not give the model time. At every save the run updates two small files beside them (`src/save_index.f90`):

- `run_saves.txt` lists every checkpoint and export with its number, time in days, cumulative step and file name;
- `run.pvd` lists the exports against time: open this one file in `paraview` to animate the run in model time, without the files left by an earlier run (below).

<pre>
<code>
# Saves of run demo. To rebuild this file and the .pvd file: python save_index.py demo
# type      number           time [d]         step  file
checkpoint       0        0.000000000            0  demo_checkpoint_0000.bin.zst
export           0        0.000000000            0  demo_0000_tri.vtp
export           1        5.000000000         4170  demo_0001_tri.vtp
checkpoint       1       10.000000000         8340  demo_checkpoint_0001.bin.zst
export           2       10.000000000         8340  demo_0002_tri.vtp
export           3       11.000000000         9174  demo_0003_tri.vtp
# Files left by an earlier run, not yet overwritten (not in the .pvd file):
checkpoint       2       20.000000000        16680  demo_checkpoint_0002.bin.zst
export           4       20.000000000        16680  demo_0004_tri.vtp
</code>
</pre>

In this example the run saved every 5 days up to day 20 and was then restarted from checkpoint 1 with a save every day. A restart from an earlier checkpoint leaves the later files of the previous run until it reaches their numbers. Until then the text file lists them last, under the comment line, and the `.pvd` file leaves them out; each entry is replaced when its file is overwritten. The `.pvd` file also leaves out exports that are no longer in the directory, and exports on the other type of grid if `vtk_grid` was changed; the text file keeps their entries.

The file names in both files are relative, so a run's directory can be moved or copied as a whole. The model never reads these files. If one of them cannot be read or written, the run prints a warning and goes on. A run continued from a checkpoint made without an index starts the index at that checkpoint; `post/paraview/save_index.py` adds the earlier saves, or builds both files for a finished run ([Section 3.2](#markdown-header-32-data-analysis-of-vtk-files-using-python-scripts)).

Data is written for post processing in VTK XML format, one file per export ([Section 3.1](#markdown-header-31-viewing-spherical-data-with-paraview)), by the routine `io_vtk_mod/write_and_export` at an interval defined by the test case. Only significant cells are saved (i.e. cells in the active zone plus adjacent zone). These files can be analyzed using the python routines described in [Section 3.2](#markdown-header-32-data-analysis-of-vtk-files-using-python-scripts) and visualized using `paraview`.

<a id="markdown-header-23-running-a-test-case"></a>
### 2.3 Running a test case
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
srun --kill-on-bad-exit=1 ./climate test_case.in
</code>
</pre>
Submit using `sbatch up_job.sh` (where `up_job.sh` is the name of the slurm script file)   

<a id="markdown-header-3-post-processing"></a>
## 3. Post-processing
<a id="markdown-header-31-viewing-spherical-data-with-paraview"></a>
### 3.1 Viewing spherical data with paraview
WAVETRISK saves prognostic variables and some diagnostic variables of every vertical layer on a single adaptive grid of triangular cells, in one VTK XML file per export: `run_tttt_tri.vtp` (`vtkPolyData`; `tttt` is the export number). With `vtk_grid = "hex"` the file is `run_tttt_hex.vtu` (`vtkUnstructuredGrid` of hexagons, see [Section 8](#markdown-header-8-paraview-visualization)).

The grid is the same in every layer, so the file holds it once: the points (vertices on the sphere, `(x,y,z)` coordinates) and the triangles. The cell arrays are:

| array | layers | content |
|---|---|---|
| `Level` (integer) | all | finest active level of the cell |
| `Topography` | all | topography height [m] |
| `Penalization` or `Penalization_kkk` | all, or each layer `kkk` | penalization (land) mask: once if it is the same in every layer, else per layer (drake's mask is the same in every layer). The `hex` file holds the adaptive-grid `Mask` instead |
| `Ps` (compressible) or `Eta` (incompressible) | all | surface pressure [Pa], or free-surface height η [m] |
| `Temperature_kkk` or `Density_kkk`, `Velocity_Zonal_kkk`, `Velocity_Meridional_kkk`, `OMEGA_kkk` or `Velocity_Vertical_kkk`, `Vorticity_kkk`, `Geopot_Height_kkk`, `P/Ps_kkk`, `dz_kkk` | layer `kkk` = `001` ... | the layer's fields ([Section 7.11](#markdown-header-711-diagnostic-variables)) |
| `Temperature_000` | surface | surface temperature (Simple physics only) |

The field data holds `Layers` (the layer numbers in the file) and `TimeValue` (time in days). Every array is compressed with zlib in VTK's block format, so `paraview` opens the file directly (choose the layer's array to colour by), and a reader loads only the arrays it selects: one layer of a 60-layer drake export is read without reading the other 59. The file is written by rank 0 as the layers are computed; the grid and the layer-independent fields are found and gathered once, not once per layer. The compression uses the zlib library, linked with `-lz` (in the `Makefile`; zlib is part of Linux, macOS and the cluster software stacks).

Why this form: in a file per layer the grid and the layer-independent fields were repeated in every file (55 % of the bytes), and writing and archiving the repeated data cost about as many seconds as 15 drake time steps. One file with the grid once, compressed per array, is a little over half the size of the archive of per-layer files and is written four to seven times faster, since there is no archive step (drake J6 60 layers on 64 tasks: 0.40–0.59 GB in 24–35 s per export, instead of 0.72–1.07 GB in 98–236 s; climate Held-Suarez J5J7 30 layers: 25–27 MB in 1.3–1.4 s instead of 38–40 MB in 5–35 s), and VTK and ParaView still read it without any conversion.

In python, `post/paraview/wt_vtk.py` reads an export and returns any layer as a dataset with the plain field names (`Velocity_Zonal`, ..., `Penalization` of that layer), so a script reads one layer at a time:
<pre>
<code>
    from wt_vtk import Export
    e    = Export("SimpleJ5Z30", 12)            # SimpleJ5Z30_0012_tri.vtp
    data = e.layer(5)                            # vtkPolyData of layer 5
    u, pps = e.arrays(5, ["Velocity_Zonal", "P/Ps"])  # numpy arrays of layer 5
</code>
</pre>
`wt_vtk.py` also reads exports of earlier versions (one legacy `run_tri_kkk_tttt.vtk` file per layer, archived in `run_tri_tttt.vtk.tgz`), and `post/paraview/wt_vtk_expand.py run t [--layers 1,60]` writes layers of an export as such separate legacy `.vtk` files, for tools that need one file per layer.

To see the exports as an animation in model time, open the collection `run.pvd`, which the run updates at every export. The file `run_saves.txt` gives the time of each export number ([Section 2.2](#markdown-header-22-checkpointing-and-restarting)).

See [Section 8](#markdown-header-8-paraview-visualization) for tips for visualizing data and making movies using [paraview.org](https://paraview.org).
<a id="markdown-header-32-data-analysis-of-vtk-files-using-python-scripts"></a>
### 3.2 Data analysis of vtk files using python scripts
In addition to visualization of the spherical data, vtk files are used for data analysis, either using the built-in paraview filters, or by using python code. Some python codes are included in `~/post/paraview`, described below.

**Which files each script reads.** `xyz2lonlat.py`, `native_zonal_statistics.py`, `average_vti_vtp_vtk_data.py`, `diff_vti_vtp_vtk_data.py` and `integrate_ex.py` read the exports themselves (`run_tttt_tri.vtp`, [Section 3.1](#markdown-header-31-viewing-spherical-data-with-paraview)) through `wt_vtk.py`, one layer at a time and with the plain field names. `xyz2lonlat_layers.py`, `lonlat_to_3D.py` and `lonlat_to_pressure_level.py` also start from the exports, which they convert with `xyz2lonlat.py`; `vtk2netcdf.py` converts the exports to NetCDF, also through `wt_vtk.py`; `count_triangles.py` and `save_index.py` read only the file headers. The other scripts read the longitude-latitude files `run_tri_lonlat_zzz_tttt.vtp` written by `xyz2lonlat.py`, or the `.vti` images made from them. The arrays of these files have the plain field names (`Penalization` is that layer's mask), as in earlier versions, so ParaView state files and scripts written for them still work.

The scripts that read the exports also read the per-layer archives of earlier versions. In those archives `Penalization` is layer 1's mask in every layer. With longitude-latitude files made from them, `--penalization-max` in `statistics.py` and `rms_velocity_vtp.py` therefore leaves out land correctly at depth only in flat-bottom runs.

The basic scripts read and convert the exports:

<details>
<summary>Reading and converting exports: wt_vtk.py, wt_vtk_expand.py, xyz2lonlat.py, xyz2lonlat_layers.py</summary>

<pre>
<code>
    wt_vtk.py       : Reads an export (run_tttt_tri.vtp, or the per-layer archives of earlier versions): layers with
                      the plain field names, or numpy arrays of chosen fields (Section 3.1).

    wt_vtk_expand.py: Writes layers of an export as separate legacy .vtk files (run_tri_zzz_tttt.vtk).

    xyz2lonlat.py   : Transforms the xyz data of chosen layers and exports to longitude-latitude data without
                      interpolation (the triangular cells in lon-lat coordinates, split at the date line and the poles).

                      Usage: python xyz2lonlat.py run Jmin Jmax z1 z2 t1 t2 y
                          run      = run name (exports run_tttt_tri.vtp)
                          Jmin     = minimum level
                          Jmax     = maximum level
                          z1       = first layer
                          z2       = last  layer
                          t1       = first export
                          t2       = last  export
                          y        = y or n (accepted for old scripts; both give the same output)

                      Output: run_tri_lonlat_zzz_tttt.vtp, one file per layer and export, with the plain field
                      names (Temperature, Velocity_Zonal, ..., Penalization of that layer).

    xyz2lonlat_layers.py: xyz2lonlat for all layers of exports t1 ... t2, serial or with mpi (tasks <= layers):
                      python xyz2lonlat_layers.py run Jmin Jmax nz t1 t2
                      srun -n nz python -m mpi4py xyz2lonlat_layers.py run Jmin Jmax nz t1 t2
</code>
</pre>

</details>

<details>
<summary>Model time of each checkpoint and export: save_index.py</summary>

<pre>
<code>
    save_index.py   : Builds run_saves.txt and run.pvd (Section 2.2) from the saves of a run made without them, or
                      completes an index that starts at a restart. It may be used while the run goes on.

                      Usage: python save_index.py run [--input-dir DIR]

                      The times are read from the files: TimeValue in the exports, the clock in the checkpoints
                      (this version's and legacy checkpoints; needs the zstd program). An export does not hold its
                      step: it is known if a checkpoint was saved with it or if the index already gives it, else "-".
                      The per-layer archives of earlier versions hold no time: it is known only for an export saved
                      with a checkpoint. The script prints the files whose time is not known and leaves them out.

                      Files left by an earlier run are recognized from the existing index, or because their time does
                      not increase with their number. Without an index, those of a run with a longer save interval
                      than the restarted one are not recognized: check the times if a run was restarted that way.
</code>
</pre>

</details>

**NetCDF.** `vtk2netcdf.py` converts the exports to NetCDF files that follow the CF conventions (version 1.11), the common standard for atmosphere and ocean model output, for use with `xarray`, MATLAB, ParaView, CDO, NCO, `ncview` and similar tools:

<details>
<summary>Conversion to NetCDF: vtk2netcdf.py</summary>

<pre>
<code>
    vtk2netcdf.py   : Converts exports to NetCDF, on a uniform longitude-latitude grid or on the adaptive grid itself.

                      Usage: python vtk2netcdf.py run t1 [t2] [options]
                          run, t1, t2      run name, first and last export (one export if t2 is left out)
                          --grid lonlat    (default) uniform longitude-latitude grid: all exports in one file,
                                           run_lonlat.nc
                          --grid native    the adaptive grid: one file per export (the grid changes), run_tttt_native.nc
                          --resolution DEG longitude-latitude spacing in degrees. Default 64/2^J, J the finest level in
                                           the exports: 2 (J=5), 1 (J=6), 0.5 (J=7), 0.25 (J=8)
                          --fields A,B     only these fields (and the vertical position of the layers)
                          --layers 1,5-10  only these layers
                          --hex            read the hexagon exports; --level J: only the hexagons of level J
                          --min-sea-fraction F, --keep-land    treatment of land, see below
                          --start-date YYYY-MM-DD              date of time 0
                          --step-days D    for the exports of earlier versions, which hold no time: time = number x D
                          --input-dir DIR, --output FILE, --library netCDF4|scipy, --compression 0-9

                      Examples:
                          python vtk2netcdf.py SimpleJ5J7Z30 1 73
                          python vtk2netcdf.py SimpleJ5J7Z30 1 73 --resolution 1 --fields Temperature,Velocity_Zonal
                          python vtk2netcdf.py drakeJ6J8Z60 6 --grid native --layers 60

                      In python:
                          import xarray as xr
                          ds = xr.open_dataset("SimpleJ5J7Z30_lonlat.nc")
                          ds.Temperature.sel(layer=1).isel(time=0).plot()
                          T = ds.Temperature.weighted(ds.cell_area).mean(("lat", "lon"))    # climate
                          u = ds.Velocity_Zonal.weighted(ds.cell_area * ds.sea_fraction).mean(("lat", "lon"))   # drake
</code>
</pre>

*Longitude-latitude grid: what is conserved.* The value of an output cell is the mean of the export's cells over it, weighted by the areas of overlap. These areas are exact: the sides of the export's cells are great circles, those of the output cells are meridians and parallels. Poles and date line need no special treatment by the user. Therefore

- for each field, layer and time, the integral over the sphere (sum of `cell_area` × value) is that of the triangles of the export, to the single precision of the values (relative differences of about 10<sup>-9</sup>), at any resolution;
- a constant field stays constant, and no value is outside the range of the export's values;
- the mean over each output cell is that of the export's cells taken as constant over their area (first-order accuracy). An output grid finer than the triangles shows the triangles; it adds no information.

Fields are averaged one by one on model layers, so integrals of products (for example `dz` × `Temperature`, or kinetic energy) are not conserved: compute them on the native grid. `Velocity_Zonal` and `Velocity_Meridional` are averaged as two scalars, not as a vector. Within about one cell of the poles, where the zonal direction turns through a large angle across a cell, they have little meaning (this is also true of the triangles of the export). `Level` is the finest level in the output cell.

*Native grid.* The file holds the export's cell values unchanged, the centres of the cells (`lon`, `lat`), their vertices (`lon_bnds`, `lat_bnds`) and their areas. The dimension `cell` replaces `lat` and `lon`. The centre is the normalized mean of the vertices.

*Land.* Incompressible runs mark land by `Penalization`, 0 in the sea and 1 on land with values between at the coast. The file holds `sea_fraction` = 1 − `Penalization` (per layer if the mask differs between layers). Cells whose sea fraction is below `--min-sea-fraction` (default 0.01) are missing. On the longitude-latitude grid the means are over the sea only (weights area × sea fraction), so weight sums by `cell_area` × `sea_fraction`: the integral over the sea is then that of the export, except for the sea in the missing cells (about 2·10<sup>-5</sup> of the total for drake J6J7; with a very small `--min-sea-fraction` the difference is again about 10<sup>-9</sup>). Fields without layers use the mask of the top layer. `--keep-land` ignores the mask. In compressible runs there is no land mask, and no value is missing over topography.

*Variables.* The names are those of the export ([Section 3.1](#markdown-header-31-viewing-spherical-data-with-paraview)) without the layer number, with the dimensions (`time`, `layer`, `lat`, `lon`), and with units and, where the CF table has one, `standard_name`. Differences and additions:

| variable | content |
|---|---|
| `layer` | model layer, 1 is the lowest |
| `Pressure` (compressible) | pressure at the middle of the layer [Pa], `P/Ps` × `Ps`: the vertical position of the layers |
| `Geopot_Height` (incompressible) | height of the middle of the layer [m], negative below mean sea level: the vertical position of the layers |
| `P_over_Ps` | `P/Ps` of the export |
| `dz` | as in the export: compressible, mass of the layer per unit area divided by `ref_density`; incompressible, thickness × porosity, which is the thickness where there is no land |
| `Surface_Temperature` | layer 0 of the export (Simple physics) |
| `sea_fraction` | sea fraction of the cell (incompressible) |
| `cell_area` | area of the cell [m<sup>2</sup>], for the radius of the run |
| `export` | number of the export |

`time` is the time stored in the export, in days since `--start-date`, with years of 365 days (`calendar = "365_day"`; `xarray` needs the package `cftime` to decode it). The default date of time 0 is 0001-03-22 for compressible runs, the day used in the log of the climate test case, and 0001-01-01 for incompressible runs. For exports of earlier versions the time is taken from `run_saves.txt` (see `save_index.py`) or from `--step-days`.

*Hexagon exports.* They do not hold the land mask, so land is not marked. In an adaptive run hexagons of different levels overlap: the longitude-latitude grid then needs `--level J` with a complete level, usually the coarsest. Use the triangle exports to keep the full resolution.

*Size and time.* A drake J6J8 export with 60 layers (523 000 triangles, 590 MB) takes 30 s and 1.5 GB of memory for a 0.25° grid (702 MB) and 21 s and 0.9 GB for the native grid (496 MB) on a laptop. The exports are read one layer at a time, so memory does not grow with the number of exports. With `scipy` the files are not compressed and the whole output file is held in memory until it is written.

*Reading the files.* ParaView reads both grids with its NetCDF reader (choose the dimensions `(layer, lat, lon)`, or `(layer, cell)` for the native grid); switch on `Replace Fill Value With Nan` to blank the land. CDO uses `cell_area` as the area of the cells, in both grids (e.g. `cdo -L fldmean`), and prints the harmless warning `Inconsistent variable definition for cell_area`. `ncview` draws maps of the longitude-latitude files only.

*Installing netCDF4.* The script uses the python package `netCDF4` (compressed NetCDF-4) if it is there, otherwise `scipy` (NetCDF-3). On a personal computer, in a virtual environment:
<pre>
<code>
    python3 -m venv ~/venvs/wavetrisk
    . ~/venvs/wavetrisk/bin/activate
    pip install numpy scipy vtk netCDF4 xarray matplotlib
</code>
</pre>
On bbserv, a virtual environment that also sees the packages of `python-sci` (see `module help python-sci`), made once:
<pre>
<code>
    module --force purge
    module load spack/1.2 gcc/16.2.0 mvapich/4.1 python-sci
    python -m venv ~/venvs/wavetrisk
    echo /2/sw/spack-1.2/views/python-sci-gcc-16.2.0-mvapich-4.1/lib/python3.13/site-packages > ~/venvs/wavetrisk/lib/python3.13/site-packages/python-sci.pth
    . ~/venvs/wavetrisk/bin/activate
    pip install netCDF4 xarray
</code>
</pre>
Afterwards load the same modules and activate the environment in each session or job script.

</details>

**Climatologies.** The standard tool for zonal climatologies of the atmosphere is `native_zonal_statistics.py`. It reads the exports themselves and takes the mean of each field along latitude circles (the centres of the output's latitude bands), each triangle of the adaptive grid weighted by the length of circle inside it, layer by layer, without interpolating to a uniform grid first, so an adaptive run and a uniform run are averaged in the same way:

<details>
<summary>Zonal climatologies: native_zonal_statistics.py, plot_zonal_statistics.py, integrate_vti_vert.py, compare_zonal_climates_uncertainty.py</summary>

<pre>
<code>
    native_zonal_statistics.py: Zonal climatology (time means, time standard deviations, 95% confidence intervals,
                      eddy kinetic energy, eddy heat and momentum fluxes, temperature variance) from the exports.

                      Usage: python native_zonal_statistics.py run nz season t1 t2 [options]
                             srun -n N python -m mpi4py native_zonal_statistics.py run nz season t1 t2 --mpi
                          run       = run name (exports run_tttt_tri.vtp)
                          nz        = number of layers (and of output P/Ps levels)
                          season    = all, spring, summer, fall or winter
                          t1, t2    = first and last export (t1 >= 1)
                          --step-days D     days between exports (default 5)
                          --latitudes N     number of latitude bands (default 286)
                          --vertical-interpolation linear|layer   value at a P/Ps level: linear in P/Ps between the layer
                                            centres (default), or that of the layer that contains it (before version 3.1)
                          --vertical-smoothing S   Gaussian filter of S levels in the vertical (default 0: none; 1 before version 3.1). It
                                            distorts steep profiles, most of all at the top (30 levels, S = 1: +20 K there)
                          --start-date, --first-model-year, --input-dir, --output-dir

                      Output: run_statistics_zonal_season.vti (pooled over all years) and the archive
                      run_statistics_zonal_season_native.tar.gz holding the pooled image and one image per model year.
                      season = all needs complete years of exports (365 must be a multiple of D).
                      "layer" gives a profile with steps where the layers are thicker than the distance between two levels.
                      Compare only climatologies made with the same two vertical options: the tool below refuses others.

    plot_zonal_statistics.py      : Figures (mean, standard deviation, confidence interval half width) and the
                                    convergence table of a pooled .vti or of the archive.
    integrate_vti_vert.py         : Vertical integral of every field of a pooled zonal .vti (or archive) against
                                    latitude, written as a .csv file.
    compare_zonal_climates_uncertainty.py: Compares a low resolution and a high resolution adaptive climatology
                                    with a high resolution uniform reference (three archives, in this order):
                                    area- and mass-weighted rms errors, the gain of the adaptive run and its
                                    bootstrap 95% interval over model years (at least four years).
                      python compare_zonal_climates_uncertainty.py low.tar.gz adaptive.tar.gz reference.tar.gz

                      native_zonal_statistics.py and lonlat_to_3D.py use it to write the convergence table
                      run_climatology_season_convergence.txt of the climatology.
</code>
</pre>

</details>

<details>
<summary>3D data, means and profiles: lonlat_to_3D.py</summary>

<pre>
<code>
    lonlat_to_3D.py : 3D data, zonal and meridional means and vertical profiles on a uniform (lon, lat, P/Ps) grid,
                      from the exports (it calls xyz2lonlat_layers.py itself).

                      Usage: python lonlat_to_3D.py run compressible Jmin Jmax nz seasons [season] t1 t2 [options]
                          run          = run name
                          compressible = y (compressible) or n (incompressible) simulation
                          Jmin         = minimum level
                          Jmax         = maximum level
                          nz           = number of vertical layers
                          seasons      = y (one season, named by season; needs --step-days) or n (all exports)
                          t1, t2       = first and last export
                          --output-grid-level J   level of the uniform output grid (default Jmax)

                      Saves (season = all, or the season's name):
                          run_season.vti                  3D uniform (lon,lat,P/Ps) image data averaged over [t1,t2]
                          run_zonal_season.vti            2D uniform (lat,P/Ps) zonal mean
                          run_merid_season.vti            2D uniform (lon,P/Ps) meridional mean
                          run_statistics_zonal_season.vti 2D uniform (lat,P/Ps) statistics (temperature variance, eddy
                                                          momentum flux, eddy heat flux, eddy kinetic energy)
                          run_season.csv                  vertical profiles averaged over the sphere
                          run_tttt.vtk                    3D unstructured (lon,lat,P/Ps) data, when t1 = t2

                      Data has dimensions N x N/2 x nz. Use native_zonal_statistics.py for zonal climatologies.
</code>
</pre>

</details>

<details>
<summary>Statistics by layer and region: statistics.py, rms_velocity_vtp.py, integrate_ex.py, utilities.py</summary>

<pre>
<code>
    statistics.py   : Area-weighted means (avg) or rms of a field over a latitude band, layer by layer, with their
                      time mean and standard deviation over a range of lon-lat files: Scalar fields, Rossby number,
                      KE, DeltaSM, DeltaI, VertFluxKE, and EnergyDiagnostics (ocean energy profiles).
                      EnergyDiagnostics uses the hydrostatic pressure of the layers and of the sea-surface height (Eta).
                      python statistics.py avg|rms run k1 k2 t1 t2 dt lat1 lat2 scl_Omega scl_radius field_type [field]

    rms_velocity_vtp.py: Area-weighted rms velocity (zonal, meridional, horizontal; vertical and 3D with
                      --include-vertical) of one lon-lat file, over the whole sphere or a latitude-longitude region
                      (--lat-min, --lat-max, --lon-min, --lon-max; the longitude range may cross the date line),
                      optionally only cells with Penalization <= --penalization-max.
                      python rms_velocity_vtp.py run_tri_lonlat_zzz_tttt.vtp [options]

    integrate_ex.py : Area integrals and area-weighted means of all cell fields (areas on the sphere) of an export
                      layer (--layer K), a lon-lat file or a legacy file.

    utilities.py    : Functions used by the scripts (spherical cell areas, latitude bands, archives).
</code>
</pre>

</details>

Other scripts in `~/post/paraview`:

<details>
<summary>Pressure levels, averages, differences and other tools</summary>

<pre>
<code>
    lonlat_to_pressure_level.py   : Time mean of the fields interpolated to a pressure level (--pressure-hpa,
                                    default 500), as a uniform lon-lat .vti image, from the exports (serial or mpi):
                                    python lonlat_to_pressure_level.py run Jmin Jmax nz t1 t2 [--pressure-hpa P]
    average_vti_vtp_vtk_data.py   : Averages all .vtk, .vti or .vtp files in a directory, or all exports (every layer,
                                    or one layer with --layer K, written as average.vtk).
    diff_vti_vtp_vtk_data.py      : Difference of two .vtk, .vti or .vtp data sets, or of two exports (every layer,
                                    or one layer with --layer K), with area-weighted relative errors.
    vtp2vti.py                    : Converts a lon-lat .vtp file to .vti image data.
    count_triangles.py            : Counts the triangular cells of the exports (from the file headers).
    extract_compression.py        : Time and grid compression ratio of each export, from a run's log file
                                    (written to log_compression, one export per line).
    Jet_matlab.xml                : The matlab jet colour map for paraview (Color Map Editor, Choose Preset, Import).
</code>
</pre>

</details>

The scripts need python with `numpy`, `scipy`, `matplotlib`, `vtk` and `mpi4py` (on bbserv: `module load spack/1.2 gcc/16.2.0 mvapich/4.1 python-sci`; ParaView's `pvpython` also has them, but it changes a negative number argument such as `-90` to `--90`, so use `python` for `statistics.py` and `rms_velocity_vtp.py`); `save_index.py` needs only python itself, and `vtk2netcdf.py` needs `numpy`, `scipy` and `vtk`, with `netCDF4` recommended. More information about the python codes, including input variables and output, is included in each script.  

The `matlab` script `post/matlab/plot_vertical_profile.m` plots the temperature profile averaged over the sphere from the `.csv` file written by `lonlat_to_3D.py` (set `csv_file` at its top). Scripts no longer maintained are kept in `post/archive`.

<a id="markdown-header-33-spherical-harmonics-global-and-local-spectral-analysis"></a>
### 3.3 Spherical harmonics global and local spectral analysis
The test case spherical_harmonics provides tools for computing spherical harmonics energy spectra. The energy spectra may be computed over the entire sphere, or over a local spherical cap region.  This test case uses the `SHTOOLS` package, which is available at [shtools.github.io/SHTOOLS/index.html](https://shtools.github.io/SHTOOLS/index.html).  The algorithms used in `SHTOOLS` are described in:

* Wieczorek, M. A. and F. J. Simons 2007 Minimum-variance multitaper spectral estimation on the sphere, *J Fourier Anal Appl*, **13**, [doi.org/10.1007/s00041-006-6904-1](http:/doi.org/10.1007/s00041-006-6904-1), 665-692.

* Wieczorek, M. A. and Meschede, M. 2018 SHTools: Tools for Working with Spherical Harmonics. Geochemistry, Geophysics, *Geosystems*, **19**(8), 2574-2592.

`SHTOOLS` requires the libraries `lapack, blas and fftw3`.

**Method** (`spec_type = latlon`). The solution is filled up to the uniform level `level_fill`, and the fields of each layer are projected onto a longitude-latitude grid and expanded in spherical harmonics, $f=\sum_{l,m} f_{lm}Y_{lm}$, normalized so that the mean of $f^2$ over the sphere is $\sum_{l,m}|f_{lm}|^2$. Degree $l$ corresponds to the wavelength (Jeans' rule), with $a$ the radius of the planet,

```math
\lambda_l = \frac{2\pi a}{\sqrt{l(l+1)}} .
```

**Kinetic energy spectrum.** The spectrum is that of the velocity vector, from its vorticity $\zeta$ and divergence $\delta$:

```math
E_l = \frac{a^2}{2\,l(l+1)} \sum_{m} \left( |\zeta_{lm}|^2 + |\delta_{lm}|^2 \right), \qquad
\sum_{l} E_l = \left\langle \tfrac{1}{2} |\mathbf{u}|^2 \right\rangle ,
```

where $\langle\cdot\rangle$ is the mean over the sphere. The sum is the mean kinetic energy per unit mass of the layer (m<sup>2</sup>/s<sup>2</sup>). The term in $\zeta$ is the energy of the rotational part of the flow and the term in $\delta$ that of the divergent part. Vorticity and divergence are used because the three edge velocities $U$, $V$, $W$ are components of one vector: they depend on each other and have no separate spectra. The circulation around a triangle and the flux out of a hexagon have one value each, and together they determine the velocity. The zonal and meridional velocities are not expanded as two scalars either: the result would depend on the position of the poles, and the energy of a zonal jet would spread over many degrees. The spectrum of the speed $|\mathbf{u}|$ is not a kinetic energy spectrum: it has the same sum, but the modulus moves energy to other degrees.

**Spectral transfer and flux** (incompressible cases). The horizontal nonlinear terms of the velocity equation of a layer are, without the rotation of the planet,

```math
\mathbf{N} = -\zeta\,\mathbf{k}\times\mathbf{u} - \nabla K , \qquad K = \tfrac{1}{2}|\mathbf{u}|^2 ,
```

computed with the operators of the model. The transfer is the rate at which these terms change $E_l$, and the flux is the energy that they move from the degrees up to $l$ to the larger degrees:

```math
T_l = \sum_{m} \mathrm{Re}\left( \mathbf{u}_{lm}^{*}\cdot\mathbf{N}_{lm} \right), \qquad
\Pi_l = - \sum_{n=1}^{l} T_n ,
```

where $\mathbf{u}_{lm}$ and $\mathbf{N}_{lm}$ are the coefficients, rotational and divergent, of the vector fields in vector spherical harmonics, the normalized $\mathbf{k}\times\nabla Y_{lm}$ and $\nabla Y_{lm}$. In these, $E_l=\frac{1}{2}\sum_m|\mathbf{u}_{lm}|^2$ is the spectrum above.

Both are in m<sup>2</sup>/s<sup>3</sup> = W/kg, as are the vertical terms of the kinetic energy budget, with which they can be compared. $\Pi_l>0$ is a transfer to smaller scales (downscale) and $\Pi_l<0$ a transfer to larger scales (upscale).

The flux does not vanish at the largest degree where the horizontal flow is divergent. Its last value is

```math
\Pi_{l_{max}} = \left\langle \mathbf{u}\cdot\nabla K \right\rangle = - \left\langle K\,\delta \right\rangle ,
```

the kinetic energy that the layer exchanges with the vertical motion, since $\delta=-\partial w/\partial z$ in an incompressible flow. Where this value is not small compared with the largest $|\Pi_l|$, a positive flux is not by itself a cascade to small scales.

**Files.** For one checkpoint `cccc` the archive `run_spec.tgz` holds the files `run_cccc_kkkk_type_spec` of each layer `kkkk`, one line per degree with the degree first. For several checkpoints it holds instead their averages `run_kkkk_type_spec`: the time mean (second column) and the standard deviation in time (third column) of the second column below. The averages of local spectra have a fourth column, the error of the estimate at one checkpoint (root mean square over the checkpoints).

| `type` | Second column | Third column |
|---|---|---|
| `curlu`, `divu` | power of vorticity, divergence times the area of the sphere, $4\pi a^2\sum_m\vert\zeta_{lm}\vert^2$ | square root of (second column divided by $2l+1$) |
| `u` | $E_l$ | its rotational part |
| `transfer` | $T_l$ | |
| `flux` | $\Pi_l$ | |
| `topo` (only with `NCAR_topo = T`; no layer number, first checkpoint only) | power of the topography times the area of the sphere | as `curlu` |

With `local_spec = T` the files `curlu_local`, `divu_local` and `u_local` hold the spectra over the spherical cap (multitaper estimate) and their errors; `u_local` is formed from the local spectra of vorticity and divergence with the same factor $a^2/(2l(l+1))$.

For `spec_type = sphere` the vorticity on the triangles is expanded directly, by least squares, without a longitude-latitude grid (type `vort_lsq`, in the units of `curlu`). The number of coefficients is a quarter of the number of triangles $n = 20\cdot 4^{\,level\_fill}$, so the largest degree is $\sqrt{n}/2-1$ (70 at level 5). The size of the system grows as $16^{\,level\_fill}$ (about 1 GB at level 5, 13 GB at level 6): it is a check of the projection at coarse levels, and `latlon` is the option for production. Since it uses neither the average over the hexagons nor the interpolation, it is the more accurate of the two near the grid scale: at level 5 (`climate`) its power at degrees 26-34 is 0.98 of that of a level 7 analysis, against 0.67 for `latlon` at level 5.

**Accuracy and choice of the grid.** Use `spec_type = latlon` with `level_fill = max_level` and `N` a multiple of 4, at most $\sqrt{20\cdot 4^{\,level\_fill}}$ (1440 at level 8). `level_fill` must lie between the coarsest level of the build (`PARAM`) and `max_level`; the program stops otherwise. For smooth flows with a known spectrum the energies are right to 0.003 % and the fluxes to 0.02 % of their largest values at level 8, and the errors decrease by a factor of 4 per level. Near the grid scale the spectra are damped, because vorticity is averaged to the hexagons and all fields are interpolated linearly to the longitude-latitude grid. At level 8 and `N = 1440` the fraction of $E_l$ that remains was measured with single degrees:

| Rotational flow: wavelength / mean distance of the nodes | 36 | 20 | 12 | 8.3 | 5.5 |
|---|---|---|---|---|---|
| fraction of $E_l$ | 0.99 | 0.97 | 0.92 | 0.83 | 0.66 |

| Divergent flow: wavelength / mean distance of the nodes | 28 | 16 | 10 | 6.7 | 4.4 |
|---|---|---|---|---|---|
| fraction of $E_l$ | 0.99 | 0.97 | 0.93 | 0.85 | 0.68 |

A power law fitted between 36 and 12 node distances is therefore too steep by about 0.07.

For `spec_type = latlon` the layers are shared among the tasks: every task takes part in the projection of each layer's fields onto the longitude-latitude grid, and the serial expansion in spherical harmonics (`SHExpandDH`) of layer `k` is done by task `mod(k-1,n)` of `n`. Rank 0 writes all files. The spectra do not depend on the number of tasks.

The matlab script `post/matlab/spherical_harmonic_analysis.m` plots the spectra produced by this test case (the archive `run_spec.tgz`): energy spectra of chosen layers against wavelength, with power-law fits over set wavelength ranges, the normalized energy flux, and the power-law exponent against depth. The run, the spectrum type (`u`, `curlu`, `divu`, `flux` or `topo`), the layers and the fit ranges are set at its top.
 

<a id="markdown-header-4-test-cases"></a>
## 4. Test cases
Test cases are defined in separate subdirectories of `test/` (e.g. `test/climate`).  Each test case consists of three files:
1. The main program (e.g. `climate.f90, drake.f90`). This file specifies parameters and sub-models that are likely to be fixed for the given test case.  It also includes the time stepping loop, initializations and specifies output.
2. A file setting various case-specific properties: `test_case_module.f90` (sets initial conditions, defines the vertical grid, defines and reads/prints parameters for this test case).
3. An example input parameter file: file `test_case.in`. This file is test-case specific and defines parameters that are likely to be modified for different runs.
New test cases can be defined by including a new sub-directory in `~/wavetrisk_hydrostatic/test` and adding the three files above.

The maintained test cases are `climate`, `drake`, `make_NCAR_topo` and `spherical_harmonics`. `drake` is the standard model for an ocean (incompressible, `compressible = .false.`) case and `climate` the standard model for an atmosphere (compressible, `compressible = .true.`) case: a new case should start from a copy of the one of its kind, whose settings are those validated in production. The other test cases are archived ([Section 4.5](#markdown-header-45-archived-test-cases)).
<a id="markdown-header-41-climate"></a>
### 4.1 climate
The standard atmosphere (compressible) test case, and the template for a new atmosphere case. Climate simulation for global atmosphere using Held and Suarez (1994) or Simple Physics (Hourdin 1993) subgrid scale model. Can also use multiscale NCAR topography. See [Section 5](#markdown-header-5-atmosphere-model-specifics)  for details of the sub-models. 

With dynamic thresholds (`default_thresholds = .false.`) each variable's threshold in layer k, on the finest level, is `tol` times its L2 norm in that layer (coarser levels: [Section 7.10](#markdown-header-710-calculations-on-adapted-grid)), and in `climate` only the velocity refines the grid. A run starts from rest, so the velocity norms start at zero and `tol` times them would refine nearly the whole grid until the circulation develops. `set_thresholds` (`adapt.f90`) therefore holds each layer's velocity threshold to at least `tol` times `u_floor` (set in `climate.f90`, default 1 m/s): threshold(u,k) = `tol` · max(‖u<sub>k</sub>‖, `u_floor`), with ‖u<sub>k</sub>‖ the layer's area-weighted root-mean-square velocity (each node's from its own active edges only, mask ≥ `ADJZONE`). The floor acts only while a layer's root-mean-square velocity is below `u_floor`, during the first tenth of a day or so of a start from rest; a developed circulation has at least about 2 m/s in every layer, and its thresholds are then `tol` times the norm exactly. With the floor the initial grid follows the mass and potential-temperature thresholds rather than refining to `max_level`. `u_floor = 0` switches the floor off. The mass and potential-temperature thresholds need no floor: their norms are those of the full fields, never small.

With default thresholds (`default_thresholds = .true.`) the thresholds are fixed scales of each layer, set once in `initialize_thresholds_case`: `tol` times the layer's reference mass ρΔz (from the vertical grid at the standard sea-level pressure) for the mass, `tol` times ρΔz θ<sub>0</sub>(p) for the potential temperature, and `tol` times `u_0` for the velocity. θ<sub>0</sub>(p) is the initial potential temperature at the equator, the Held-Suarez equilibrium profile (a constant temperature with `topo_test`), because every physics type starts from that state; the thresholds then measure the departures from the state the run starts in.
<a id="markdown-header-42-drake"></a>
### 4.2 drake
The standard ocean (incompressible) test case, and the template for a new ocean case. Simplified Drake passage test case on a small planet (inspired by [Ferreira, Marshall and Rose (2011)](https://doi.org/10.1175/2010JCLI3580.1). Used to investigate western boundary current generated turbulence ([Kevlahan and Poulin 2022](http:doi.org/10.1175/JPO-D-21-0318.1)). 

The standard configuration is J6-J8 with 60 vertical layers. The input file `test/drake/test_case.in` sets `max_level = 8` and `zlevels = 60`. The coarsest grid is a compile option ([Section 1.3](#markdown-header-13-coarsest-grid)); the standard one is `param_J6`, with 640 Domains, for up to 640 tasks:

    make TEST_CASE=drake PARAM=param_J6

With dynamic thresholds (`default_thresholds = .false.`) each variable's threshold in layer k, on the finest level, is `tol` times its L2 norm in that layer (coarser levels: [Section 7.10](#markdown-header-710-calculations-on-adapted-grid)). Below the pycnocline the buoyancy is zero (or nearly so), and the norm of the potential temperature Θ is then round-off, so `tol` times it would refine the grid on round-off. `set_thresholds` (`adapt.f90`) therefore holds each layer's Θ threshold, per unit of mass, to at least `theta_floor` = 10<sup>-3</sup> times the column's largest: threshold(Θ,k) ≥ `theta_floor` · max<sub>j</sub>(threshold(Θ,j)/‖μ<sub>j</sub>‖) · ‖μ<sub>k</sub>‖. Only nearly unstratified layers reach the floor (in production `drake`, layers 1 and 2: any value between about 10<sup>-6</sup> and 0.09 floors the same layers), so the grid follows the velocity and the stratified layers. The mass thresholds need no floor, and the velocity's threshold is zero only at a start from rest, where the first step's grid is refined on purpose. With one layer there is no buoyancy: Θ is zero in every layer and its thresholds are the default ones (`threshold_def`), so the grid adapts to the mass and the velocity.
<a id="markdown-header-43-make-ncar-topo"></a>
### 4.3 make NCAR topo
Computes and saves NCAR topography data (see [Section 5.2](#markdown-header-52-ncar-topography)). 
<a id="markdown-header-44-spherical-harmonics"></a>
### 4.4 spherical harmonics
Uses SHTOOLS package to compute global and local spherical harmonics power spectra from checkpoint data interpolated to a uniform grid and projected to a uniform latitude longitude grid ([Wieczorek  and F. J. Simons 2007](http:/doi.org/10.1007/s00041-006-6904-1)). 
<a id="markdown-header-45-archived-test-cases"></a>
### 4.5 Archived test cases
The test cases in `test/archive` are kept for reference. They use the routines of the current version (thresholds, horizontal diffusion, remap interval, halo updates), and the `Makefile` builds them like the others, taking the sources from `test/archive/<TEST_CASE>`:

    make TEST_CASE=jet PARAM=param_J5

They run and restart: each case was checked over at least 20 time steps at low resolution (J4-J5, `tke1d` J4), and a restart half way, on one and on four tasks, gives the same checkpoint bit for bit as the run without a restart. Their physical results are not validated, and the standard test suite ([Section 4.6](#markdown-header-46-standard-test-suite)) does not run them. They may not reproduce the papers that used them, because the thresholds and the horizontal diffusion differ from the papers' versions: `test/archive/README.md` lists the differences. A new case should start from `climate` or `drake`, not from an archived case.

- `DCMIP2008c5`: DCMIP 2008 test case 5, mountain-induced Rossby wave.
- `DCMIP2012c4`: DCMIP 2012 test case 4, baroclinic instability (Jablonowski and Williamson 2006, QJR Meteorol Soc 132, 2943–2975).
- `jet`: baroclinic jet on the beta plane configuration of Soufflet et al (Ocean Modelling 98, 36-50, 2016), used in [Kevlahan and Lemarié (2022)](http:doi.org/10.5194/gmd-15-6521-2022).
- `seamount`: pressure gradient error over an isolated Gaussian seamount (Beckmann and Haidvogel 1993), used in [Kevlahan and Lemarié (2022)](http:doi.org/10.5194/gmd-15-6521-2022).
- `tke1d`: one-dimensional tests of the TKE closure: Kato and Phillips (1969) wind-driven boundary layer thickening and Willis and Deardorff (1974) free convection.
- `upwelling`: wind-driven upwelling and downwelling in a periodic zonal channel (an extension to the sphere of a ROMS and CROCO test case), used in [Kevlahan and Lemarié (2022)](http:doi.org/10.5194/gmd-15-6521-2022).

<a id="markdown-header-46-standard-test-suite"></a>
### 4.6 Standard test suite
`test/suite` checks the code after a change or on a new installation: short `drake` and `climate` runs, on a few tasks, compared with each other and with stored results. Each test prints one line, `PASS` or `FAIL` followed by what was compared and, on a failure, the first difference found (quantity, step, layer, variable, Domain), and the suite ends with `SUITE PASS` or `SUITE FAIL: <tests>`; the exit status is 0 only if every test passed. On bbserv (two nodes, from the top of the tree):
<pre>
<code>
    sbatch -J SU-suite -N2 --exclusive -x bb13 -t 1:00:00 -o suite-%j.out test/suite/suite.sbatch /mnt/beeond/$USER/suite
</code>
</pre>
`suite.sbatch` loads the modules of [Section 1](#markdown-header-1-compiling), builds (`build.sh`) and runs the tests (`suite.py`) inside the allocation, several runs at a time. Elsewhere, with the compiler and MPI loaded:
<pre>
<code>
    test/suite/build.sh WORK 16
    test/suite/suite.py --work WORK [--groups climate,drake] [--cores 128] [--launch "mpirun -n {n}"]
</code>
</pre>
`build.sh` copies `src`, `test`, `tools` and the `Makefile` as they are on disk (uncommitted changes included) to `WORK/tree`, applies the suite's harness to that copy and builds eight executables in `WORK/bin`: `drake-J6` (`param_J6`), `climate-J5` (`param_J5`), `climate-J5_640` (`param_J5_640`), the ZERO-node poison builds `drake-J6-poison` and `climate-J5-poison` (`ZERO_POISON=true`) and the halo poison builds `drake-J6-halo` and `climate-J5-halo` (`HALO_POISON=true`), and `spherical_harmonics-J6`, which needs SHTOOLS (without it the build prints `SKIPPED` and the group `spectra` cannot pass), all with the default optimized flags; `WORK/bin/BUILDINFO` records the tree, the compiler and the executables' checksums. The repository itself is never modified. Every run keeps its directory `WORK/runs/<run>` (`run.log`, `thr.txt`, `energy.txt`, checkpoints, `command.txt`); `suite.py --analyse-only` reads them again without running.

**Harness.** `test/suite/harness.py` adds, to the copy only, switches read from environment variables; unset, each leaves the stock behaviour: `WT_NSTEPS` (number of steps), `WT_SAVES` (stop after that many checkpoints), the thresholds of every layer after each step in hex (`thr.txt`, rank 0), for `climate` the minimum relative layer mass after each step (`mass.txt`), `WT_TKE=1` (`drake` with the TKE closure), `WT_ENERGY=1` (`log_total_mass`, and for `drake` the total kinetic energy in joules (`total_ke`) and the TKE range in `energy.txt`), `WT_REGRID=0` (no regrid between saves), `WT_EXPORT=K` (no VTK export) and `WT_FLOW=1` (`spherical_harmonics`: the velocity of every layer is replaced by a flow whose spectra are known exactly). Run lengths are set by step counts, never by `time_end`: a restart keeps the saved step counter only if `time_end` is unchanged ([Section 2.2](#markdown-header-22-checkpointing-and-restarting)), so all runs of a family share one `time_end`. A harness anchor that no longer matches the drivers stops `build.sh` with the anchor's text.

**Self-consistency tests** compare runs of the same build bitwise: rows of the log (the CPU time masked), the thresholds of every layer at every step and, where written, the checkpoints (decompressed; when the task counts differ, Domain by Domain, since the placement of the Domain records in the file follows the ranks). They hold on any machine and compiler. Every run must make all its steps, reach its end and write its thresholds, and two runs compared by their checkpoints must have written the same set of them.

| Group | Runs | Tests |
|---|---|---|
| `climate` | Held-Suarez J5-J7, 30 layers, `tol` 0.05: a day-1 state made by the suite (`cH0`, 64 tasks), then 60 steps. Simple Physics the same (`cS0`, 40 steps) | 24 tasks == 64 tasks (checkpoints included); saves every 0.02 day == no saves; restart from the first save on 16 tasks == the uninterrupted run (Domains rebalanced: fewer tasks than Domains); VTK export on == off; no regrid == regrid (the test fails if the run did not regrid); mass conservation (relative error of the coarsest-level mass at most 10<sup>-12</sup> at every step, and logging it does not change the run) |
| `minimal` | Held-Suarez from a fresh start: uniform J5 (40 steps), dense J5-J7 (`tol` 0, 30 steps) with `param_J5` and with `param_J5_640` | each restarts from its first save on another task count byte-identically (J5-J7 adaptive: the `climate` group's restart test) |
| `layout` | Held-Suarez J5-J7 fresh start, 300 steps (level 6 appears), and dense J5-J7, on `param_J5` and `param_J5_640` | thresholds, dof and minimum relative layer mass (which depends on the solution also in the dense run, whose thresholds are 0) identical at every step (a printed `Jmax` that differs while dof agree is reported as INFO: `param_J5_640` may hold an allocated empty level) |
| `drake` | J6-J7 (`max_level` 7), 60 layers, `mode_split`, fresh start, 24 steps, TKE closure off and on | 40 tasks == 64 tasks; saves every 0.06 day == no saves; restart on 24 tasks; with TKE: VTK on == off, no regrid == regrid, mass conservation |
| `poison` | the poison builds on the Held-Suarez day-1 state, dense J5-J7 and `drake` with TKE | no NaN reaches a computed node (no `ZXNAN` line) and the log rows and thresholds, and the checkpoints of the dense run, equal those of the plain build |
| `halo` | the halo poison builds: Held-Suarez and Simple Physics from their day-1 states, Held-Suarez uniform J5 and `drake` with TKE, with saves, exports and a restart. Every exchange writes an invalid value at the halo slots of the variable that it leaves out ([Section 7.9](#markdown-header-79-domain-boundary-cells)): NaN, 10<sup>30</sup> and -10<sup>30</sup> in turn (`WT_HALO_POISON`), since a comparison can hide a NaN | log rows, thresholds and checkpoints equal those of the plain build, so nothing reads a slot that was not sent; two control runs, which send one row too few on purpose (`WT_HALO_ROWS`), must stop on a collapsed layer or NaN, or differ |
| `spectra` | `spherical_harmonics` (`spec_type = latlon`) on the first checkpoint of a `drake` J6-J7 run, its velocity replaced by a flow with a rotational and a divergent part of degrees 1 to 5, given by polynomials: `level_fill` 6 and 7 on 16 tasks, `level_fill` 6 on 7 tasks | the energy spectrum `u` and the spectral flux `flux` of all 60 layers, at every degree, against their exact values ([Section 3.3](#markdown-header-33-spherical-harmonics-global-and-local-spectral-analysis)): largest error at most 4 10<sup>-3</sup> (level 6) and 10<sup>-3</sup> (level 7) of the largest value, and decreasing with at least order 1.5; 7 tasks == 16 tasks |
| `reference` | fresh starts only: `drake` TKE off (24 steps) and on (with the kinetic energy), Held-Suarez J5 (40 steps) and J5-J7 (300 steps), Simple Physics J5-J7 (30 steps) | against `test/suite/ref` (below) |
| `valgrind` | Memcheck, 4-8 tasks: Held-Suarez J5-J7 from the day-1 state and `drake` (12 layers, TKE), a few steps with a save, then a restart from it on 4 tasks | errors whose innermost frame is in WAVETRISK (invalid reads and writes, uses of uninitialised values) fail; errors inside MPI and its transports (UCX, InfiniBand, xpmem: their internals, `MPI_Init` and `MPI_Finalize` included) are counted only; errors in other libraries called from WAVETRISK are listed as WARN; `valgrind.supp` holds reviewed suppressions only |

**Cost.** The default groups make 54 runs of 7 to 64 tasks. On two bbserv Zen 3 nodes (128 cores) the build takes under a minute and the runs about 50 minutes, 20 of them for the group `halo` (the day-1 states 3 and 6 minutes, a 24-step `drake` run 1.5 to 3 minutes on 64 tasks); on one node about twice as long. `--groups` selects fewer: `minimal,layout` takes 9 minutes on one node.

The suite's runs are short and use `max_level` 7 for `drake`: they check the code, not the production configurations (J6-J8 for `drake`, [Section 4.2](#markdown-header-42-drake)). The `drake` runs start from rest, where the first step refines the whole grid to `max_level` and the next ones coarsen it; the `climate` adaptive tests need a developed circulation, so the suite first makes the day-1 states itself (a few minutes) rather than storing them.

**Reference tests** compare the runs started from rest (which depend on nothing generated by the suite) with the results stored in `test/suite/ref` (gzipped rows, thresholds and energy; `ref/BUILDINFO` says which build and machine stored them). Identical results give `PASS` (bitwise). Otherwise the test passes if, at every step, the thresholds of every layer agree to a relative 10<sup>-8</sup> (the mass thresholds of `drake` to 10<sup>-5</sup>), the dof to 1%, the time step to 10<sup>-6</sup>, the kinetic energy to 10<sup>-8</sup> and the range of the TKE to 10<sup>-6</sup>, and prints the largest difference of each variable: a different compiler, library or machine changes round-off, and the test then gives `PASS` within tolerances rather than a false failure. Only the same build on the same machine is expected to be bitwise identical. The tolerances come from the reference runs built with gcc 13.2 and netlib LAPACK, compared with references from gcc 16.2 and OpenBLAS (bbserv): all thresholds agreed to 10<sup>-15</sup>, except the mass thresholds of `drake`, norms of the small layer-mass perturbation that the free-surface solve sets only to its tolerance (to 3.2 10<sup>-7</sup>), and the kinetic energy to 1.2 10<sup>-10</sup>. After a change that is meant to change the results, store new references with `suite.py --store-ref` (on the `suite.sbatch` line, after WORK and the groups: `... suite.sbatch WORK "" --store-ref`) and commit `test/suite/ref`.

**Valgrind** is slow (about 35 minutes on one bbserv node, the four runs at 30-50 times their normal cost) and not in the default groups; run it as its own job on a node without AVX-512 (on bbserv a Zen 3 node, not bb13), after a job that made `cH0` in the same `WORK`:
<pre>
<code>
    sbatch -J SU-valgrind -N1 --exclusive -x bb06,bb13 -t 1:00:00 -o valgrind-%j.out test/suite/suite.sbatch /mnt/beeond/$USER/suite valgrind
</code>
</pre>

<a id="markdown-header-5-atmosphere-model-specifics"></a>
## 5. Atmosphere model specifics
The default time integrator is `RK4` and the default safety factor is `cfl_safety = 0.9`. If `adapt_dt = .true.` the time step is the smallest over the grid allowed by the rule `dt_rule` with the local acoustic wave speed ([Section 7.14](#markdown-header-714-time-step)); `climate` uses `"gershgorin"`.
<a id="markdown-header-51-physics-models-for-the-atmosphere"></a>
### 5.1 Physics models for the atmosphere
Physics submodels for the atmosphere (e.g. turbulent vertical diffusion of temperature and momentum, seasons, orbit, radiation, convection ) are defined in the directory `~/wavetrisk_hydrostatic/src/physics`.  The atmosphere physics model is turned by including the following line in the test case (see [Section 4.1](#markdown-header-41-climate)):
<pre>
<code>
    physics_model = .true.
</code>
</pre>
which adds an implicit Euler physics time step. There are currently two atmosphere physics models included: `physics/physics_held_suarez.f90` (a basic relaxation model defined by Held & Suarez 1994) and `physics/physics_simple.f90` (Hourdin 1993's simple dry physics model). These models are selected using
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
The package takes the gas constant and the specific heat at constant pressure from the model (`R_d` and `c_p`), so both convert between temperature and potential temperature with the same exponent `kappa`; a run stops at start-up if the package's day length, radius or gravity differ from the model's.
The surface albedo and the emissivity are each applied once to the surface radiation, so the surface energy budget closes (unlike the reference package, DYNAMICO's phyparam, which applies the albedo twice).
Its parameters are module variables of `init_physics_mod` set in the test case (for example `obliquity`, `diurnal` and `soil_model` in `test/climate/climate.f90`), passed to the package at start-up. Every column is land: the `soil_*` parameters (`soil_surf`, `soil_inertia`, `soil_albedo`, `soil_emissive`) act and the `sea_*` parameters have no effect, so the surface albedo is set with `soil_albedo`.
**Turbulent diffusivity.** The vertical diffusion module mixes velocity and potential temperature with the same diffusivity K (m<sup>2</sup>/s), computed at each layer interface from a first-order closure (Hourdin 1992, eq. 3.15):
<pre>
<code>
    K = l sqrt(e),   e = max (l^2 (S^2 - N^2/Ri_c), e_min)
</code>
</pre>
where S<sup>2</sup> = |Δ**u**|<sup>2</sup>/Δz<sup>2</sup> is the squared shear of the wind vector across the interface, N<sup>2</sup> = (g/θ) ∂θ/∂z, Ri<sub>c</sub> = 0.4 is the critical Richardson number, e<sub>min</sub> = 10<sup>-16</sup> m<sup>2</sup>/s<sup>2</sup> (`Emin_turb`) and l = κ(z + z<sub>0</sub>)/(1 + κ(z + z<sub>0</sub>)/λ) is the mixing length, with κ = 0.4 and λ = 100 m (`min_turbmix`). e is the turbulent kinetic energy of the closure: shear production less buoyancy destruction. Where the shear dominates, K = l<sup>2</sup> S (1 - Ri/Ri<sub>c</sub>)<sup>1/2</sup> with Ri = N<sup>2</sup>/S<sup>2</sup>; where the stratification is stable and Ri ≥ Ri<sub>c</sub>, K is at its floor l e<sub>min</sub><sup>1/2</sup> (10<sup>-6</sup> m<sup>2</sup>/s at l = 100 m), which is negligible. In a calm, statically unstable layer (N<sup>2</sup> < 0, S → 0) the closure gives K = l<sup>2</sup> (-N<sup>2</sup>/Ri<sub>c</sub>)<sup>1/2</sup>: the buoyancy production alone drives mixing, in addition to the convective adjustment, which removes the instability at the end of the physics step.

K is written in this form, and not through the Richardson number, because it is then a continuous function of the shear and of the stratification and is defined when the shear vanishes. This matters on an adaptive grid. The reference package (DYNAMICO's phyparam) computes Ri first and therefore turns the closure off below a threshold shear of 10<sup>-3</sup> s<sup>-1</sup>; in a neutral layer K then jumps at the threshold from 10<sup>-6</sup> to as much as 10 m<sup>2</sup>/s, so a round-off difference in the shear changes K by seven orders of magnitude, and anything that changes round-off (the grid, the number of tasks) changes the boundary layer. A run refined everywhere to the finest level and a uniform run on the same grid differ only in round-off: after 200 steps their velocities differ by 4.6×10<sup>-7</sup> (relative L<sup>2</sup>) in every layer with the continuous form, and by about ten times more in the two lowest layers with the threshold. Over 30 days of the `climate` case (J5 to J7, 30 layers) the zonal-mean winds of the two forms differ by as much as those of two runs of the same form that differ in round-off (about 3 m/s in the mean of days 20 to 30), so the form has no detectable effect on the climate at that length.

K has no upper bound. The mixing length bounds it by λ<sup>2</sup> S (1 - Ri/Ri<sub>c</sub>)<sup>1/2</sup>, and in the `climate` case at J7 its largest values are 160 to 220 m<sup>2</sup>/s, in strongly sheared, weakly stable layers about 1 km above the ground in the storm tracks; fewer than 0.1% of the interfaces exceed 100 m<sup>2</sup>/s and a fifth exceed 1 m<sup>2</sup>/s. A calm unstable layer has K of 5 to 10 m<sup>2</sup>/s, at most 60. These values are physical for a boundary layer, and well below the 1000 m<sup>2</sup>/s at which operational schemes of this type bound K (the MRF scheme of WRF, the hybrid EDMF scheme of the NCEP GFS), so a bound would either never act or remove mixing the closure intends.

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
to generate the `NetCDF` file that provides the surface geopotential `phi_S = g z` corresponding to the grid data saved in Step 1.  You will need to set the path to the `netcdff` library in `~/wavetrisk_hydrostatic/topo/makefile`, for example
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
- computes the height gradients at the edges and interpolates them to the nodes, computes from them the statistics of the unresolved mountains for the SSO drag (Section 5.3), prints the relative mass error of each level against `max_level`, and saves every level (`save_topo`).

The smoothing is applied after the restriction so that it stays in the saved level l, and the coarser levels, restricted from level l, inherit it: each coarser grid sees topography no steeper than it can represent, while `max_level` keeps the remapped data. The diffusion coefficient of each edge grows with the steepness r<sub>x0</sub> = |p<sub>1</sub> − p<sub>2</sub>|/(p<sub>1</sub> + p<sub>2</sub>) of the edge (the surface pressures of its two nodes), rising smoothly from 0 to its full value around r<sub>x0</sub> = 0.075, so the smoothing acts where the slope is large, and it depends only on the edge (the mean area of its two cells), so both cells see the same flux and the smoothing conserves the area integral of the heights. Where the smoothing changes a height h, the surface pressure changes by p<sub>s</sub>(h<sub>smoothed</sub>) − p<sub>s</sub>(h): it follows the saved heights, so the initial state of a run (`climate` sets its surface pressure from the file) is in hydrostatic balance with the topography it sees. With `restrict_type = ss` the surface pressure is exactly p<sub>s</sub>(h) on every level. With `nsmth_Laplace = 0` every level is the restriction of `max_level`.

The output is one archive, named after `run_id`, the levels and `smth_scl` (example for `run_id = ss`, `min_level` 6, `max_level` 8 and 30 km smoothing):
<pre>
<code>
    ss_J06J08_030.0km.tgz    heights, height gradients, surface pressure and SSO statistics of every node of every level from min_level to max_level
</code>
</pre>
It holds, per level and Domain, one file with the position, h, its slopes to the east and north and p<sub>s</sub> of each node and one (`.sso.`) with the statistics of the unresolved mountains ([Section 5.3](#markdown-header-53-subgrid-scale-orography)), and a file of node counts.

3. To use the file in a run, compile the test case (every build needs `netcdf-fortran`) with the same `PARAM` (`min_level`) as `make_NCAR_topo`, and set in its input file (`climate`):
<pre>
<code>
   NCAR_topo          T                    ! use the NCAR topography
   sso                F                    ! SSO parameterization (Section 5.3)
   topo_file          ss_J06J08_030.0km    ! the archive, without .tgz, in the run directory
   topo_min_level     6                    ! its levels
   topo_max_level     8
</code>
</pre>
The run's `min_level` must not be below `topo_min_level`, nor its `max_level` above `topo_max_level` (`load_topo` stops the run otherwise). `load_topo` reads the archive, and `assign_NCAR_topo` gives each node the height and surface pressure of the nearest node of the file at the node's level. A file belongs to one grid: the node positions depend on `min_level`, the grid optimization and the code version. The nearest node of a file made for the current grid is at the node's own position (to about 1e-8 m), so `assign_NCAR_topo` stops, with a message naming `topo_file`, when the nearest node is more than `topo_dist_max` = 1 m away or the file has no node at that level and Domain: a file made for another grid would otherwise give each node the topography of some other place. Files made before the grid change of June 2025 do not match the current grid; make them again with `make_NCAR_topo`.

The file holds complete levels. A uniform run (e.g. J6 or J7) uses one level of it; an adaptive run gives each node the topography of the node's own level, so the topography the run sees changes where the grid adapts.
<a id="markdown-header-53-subgrid-scale-orography"></a>
### 5.3 Subgrid scale orography model (SSO)
Drag of the mountains that the grid does not resolve, for the compressible model: the scheme of the Japan Meteorological Agency ([Japan Meteorological Agency 2026](https://www.jma.go.jp/jma/jma-eng/jma-center/nwp/outline2026-nwp/pdf/outline2026_03.pdf), Section 3.2.8, after [Lott and Miller 1997](https://doi.org/10.1002/qj.49712353704)). It is meant for a large scale separation between the topography data and the grid of the run. It is activated in the input file by
<pre>
<code>
    sso          T
    NCAR_topo    T
</code>
</pre>
and needs a topography file made by `make_NCAR_topo` ([Section 5.2](#markdown-header-52-ncar-topography)). The run stops if `NCAR_topo` is not set, or if the file has no SSO statistics (files made before version 3.1).

**Statistics.** Each node has four (`sso_param`): mu, the standard deviation of the height of the unresolved mountains; theta, the direction of their short axis, from east; gamma, the ratio of the short to the long axis; sigma, the rms slope along the short axis. `make_NCAR_topo` computes them (`sso_statistics_mod/cal_sso_statistics`) from the heights h and slopes at `max_level` in the disc about the node with the radius of its cell, d/√3, where d is the distance to the next node. With ⟨ ⟩ the area-weighted mean over the disc, and h<sub>x</sub>, h<sub>y</sub> the slopes along the east and north axes of the node itself:

- mu<sup>2</sup> = ⟨(h − ⟨h⟩)<sup>2</sup>⟩;
- K = ⟨h<sub>x</sub><sup>2</sup> + h<sub>y</sub><sup>2</sup>⟩/2, L = ⟨h<sub>x</sub><sup>2</sup> − h<sub>y</sub><sup>2</sup>⟩/2, M = ⟨h<sub>x</sub>h<sub>y</sub>⟩, D = (L<sup>2</sup> + M<sup>2</sup>)<sup>1/2</sup>;
- theta = atan2(M, L)/2, gamma<sup>2</sup> = (K − D)/(K + D), sigma<sup>2</sup> = K + D.

They do not depend on the number of Domains (to round-off). At the `max_level` of the file nothing is below the grid scale, so all four are zero and there is no drag: a run whose `max_level` is that of the file has drag only where its grid is coarser. Make the file with a `max_level` above that of the run for drag everywhere. In the run `assign_NCAR_topo` gives each node the statistics of its own node and level.

**Drag** (`sso_mod/sso_column`), for a mountain of height H = 3 mu above the mean topography of the cell, and the low-level flow: the means of the wind, N and the density between mu and 2 mu, each layer weighted with its part in that range.

- *Blocked flow* (`blocking_drag`). Below the height z<sub>blk</sub> the air flows around the mountain: the integral of N/u<sub>p</sub> from H down to z<sub>blk</sub> is `H_crit` = 0.5, with u<sub>p</sub> the wind along the low-level flow. There du/dt = −C<sub>d</sub> max(5 − 1/r<sup>3</sup>, 0) sigma/(2 mu) ((z<sub>blk</sub> − z)/(z + mu))<sup>1/2</sup> (B cos<sup>2</sup>ψ + C sin<sup>2</sup>ψ) |u|u/2, with C<sub>d</sub> = 2, ψ the angle from the wind to theta, r the aspect ratio of the mountain as seen by the wind, B = 1 − 0.18 gamma − 0.04 gamma<sup>2</sup> and C = 0.48 gamma + 0.30 gamma<sup>2</sup>. The square root is averaged over each layer, so z<sub>blk</sub> may lie inside a layer.
- *Gravity wave* (`wave_drag`). The air above z<sub>blk</sub> flows over the mountain and launches a wave with the stress rho |u| N ((H − z<sub>blk</sub>)/3)<sup>2</sup> sigma/mu G (B cos<sup>2</sup>ψ + C sin<sup>2</sup>ψ, (B − C) sinψ cosψ), along and across the low-level flow, G = 0.6. The stress is constant up to max(2 mu, z<sub>blk</sub>). Above, it cannot exceed the stress of a wave that brings the Richardson number down to 1/4, and it is zero above a critical level, where the wind along the stress changes sign. What is lost at a layer decelerates the flow over a depth of one vertical wavelength 2πu/N. The reference does not say where this depth lies; here it is centred on the layer. What is left at the top of the model leaves the column.

Both are on by default. There is no drag where mu < 1 m.

**In the time step.** The drag is a split step of its own (`sso_mod/sso_step`) after the physics, for both Held-Suarez and Simple Physics. The blocked flow drag is implicit in u (|u| at the start of the step), with the wave drag as a forcing. The three edges of a node take the drag of the node's column. The kinetic energy lost is not returned as heat.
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
**Options.** <code>vert_diffuse = .true.</code> turns on the vertical diffusion of buoyancy and the vertical viscosity of the velocity, with the surface and bottom fluxes (module `vert_diffusion_mod`). <code>tke_closure = .true.</code> computes the eddy viscosity K<sub>v</sub> and the eddy diffusivity K<sub>t</sub> from a turbulent kinetic energy (TKE) equation, as NEMO does (`zdftke`; [NEMO book 2015](http:epic.awi.de/id/eprint/39698/1/NEMO_book_v6039.pdf)). With <code>tke_closure = .false.</code> (the default) they are analytic functions of depth: K = K<sub>min</sub> + K<sub>max</sub> exp(−20 (z − η)/`z_mixed`), with `z_mixed` = −200 m (`Kt_analytic`, `Kv_analytic`). <code>enhance_diff = .true.</code> adds enhanced diffusion in unstable columns, and a nonzero `Q_sr` (W/m<sup>2</sup>) adds solar heating. The constants of the closure (`C_k`, `C_eps`, `C_e`, `C_srf`, `Kv_min`, `Kt_min`, `Kv_max`, `Kt_max`, `Kt_enh`, ...) are variables of `vert_diffusion_mod` that a test case may set; most defaults are NEMO's values.

**Time integration.** Vertical diffusion is a split step ([Section 7.13](#markdown-header-713-split-steps)). Once per step, each column is advanced by backward Euler: one tridiagonal solve per column (LAPACK `dgtsv`) for the TKE, then for buoyancy and for the velocity of each edge. The surface and bottom fluxes enter as flux (Neumann) conditions of these solves. The implicit scheme is stable for any K<sub>v</sub>Δt/Δz<sup>2</sup>, which thin surface layers make large; NEMO, MOM6 and ROMS also treat vertical mixing implicitly.

**Buoyancy.** The implicit diffusion acts on the total buoyancy b = (Θ<sub>mean</sub> + Θ)/(μ<sub>mean</sub> + μ), and the squared buoyancy frequency of the closure, N<sup>2</sup> = g ∂b/∂z, is computed from the same b. The mixing then acts on the actual stratification, as in NEMO, MOM6 and ROMS, which diffuse the full tracer. `drake` holds its initial stratification in the time-independent mean `sol_mean`; the solve is written for the increment Δb, so that the large mean never enters a difference with the much smaller perturbation, and the increment is added to the perturbation. Mass is not diffused.

**Velocity and surface stress.** Each edge velocity diffuses with the eddy viscosity of the edge, the mean of K<sub>v</sub> at its two end nodes. This is the value at the edge, where the velocity is, as the edge's layer thickness is the mean of its two nodes'. NEMO (`dynzdf`), MOM6, ROMS and MPAS-Ocean also average the viscosity of the two columns to the velocity point. Where the far end is not a computed node, the owner node's value is used. The wind stress τ enters as the kinematic surface flux φ<sub>e</sub>τ/ρ<sub>0</sub> over the top layer, ∂u<sub>top</sub>/∂t = φ<sub>e</sub>τ/(ρ<sub>0</sub>Δz<sub>top</sub>), as in NEMO, MOM6 and ROMS. The edge porosity φ<sub>e</sub> ([Section 6.3](#markdown-header-63-penalization-of-solid-boundaries)) acts as the velocity mask, as it does for bottom friction. Without vertical diffusion (one or two layers) `drake` applies the same forcing explicitly.

**TKE closure.** The TKE e is defined at the layer interfaces and solves

∂e/∂t = P − K<sub>t</sub>N<sup>2</sup> − C<sub>ε</sub> e<sup>3/2</sup>/l<sub>ε</sub> + ∂/∂z (C<sub>e</sub> K<sub>v</sub> ∂e/∂z),

with Dirichlet values e = max(C<sub>srf</sub>|τ|/ρ<sub>0</sub>, `e_min_srf`) at the surface and `e_0` at the bottom, as NEMO (`rn_ebb` = 67.83). With `patankar = .true.` the buoyancy sink is made implicit where the explicit source is negative, which keeps e positive; otherwise e is held at or above `e_min`.

- *Shear production.* The production is in NEMO's form (`zdf_sh2`) on the TRiSK C-grid: P = Σ<sub>e</sub> w<sub>e</sub> K<sub>v,e</sub> (∂u<sub>e</sub>/∂z)<sup>2</sup> over the six edges of the cell. Here w<sub>e</sub> = ℓ<sub>e</sub>d<sub>e</sub>/(2A) are the weights of the TRiSK kinetic energy (Σ<sub>e</sub> ℓ<sub>e</sub>d<sub>e</sub>u<sub>e</sub><sup>2</sup>/(4A) = |**u**|<sup>2</sup>/2; ℓ<sub>e</sub> edge length, d<sub>e</sub> dual edge length, A cell area), and K<sub>v,e</sub> is the edge viscosity of the velocity solve. The production is therefore the kinetic energy that the vertical viscosity takes from the resolved flow, with the velocity and the viscosity where the velocity solve has them. The same sum without K<sub>v,e</sub> is the squared vector shear |∂**u**<sub>h</sub>/∂z|<sup>2</sup> of the Richardson number Ri = N<sup>2</sup>/|∂**u**<sub>h</sub>/∂z|<sup>2</sup>. It includes a current that turns with depth, which the shear of the speed would miss.
  - On NEMO's quadrilateral grid the sum is a mean over the four faces of the cell.
  - NEMO multiplies the shear before and after the velocity step, which makes the energy exchange exact for its time stepping. Here the shear after the step is squared, since the velocity of the previous step is not kept.
- *Mixing lengths.* l = (2e/N<sup>2</sup>)<sup>1/2</sup> is limited so that it changes by at most the layer thickness from one interface to the next. The limit is applied upwards from the bottom (l<sub>dwn</sub>) and downwards from the surface (l<sub>up</sub>, with the surface value max(`l_0`, κC<sub>l</sub>|τ|/(ρ<sub>0</sub>g)), Charnock's relation). K<sub>v</sub> uses l<sub>k</sub> = min(l<sub>up</sub>, l<sub>dwn</sub>) and the dissipation uses l<sub>ε</sub> = (l<sub>up</sub>l<sub>dwn</sub>)<sup>1/2</sup>, as NEMO with `nn_mxl` = 3.
- *Eddy viscosity and diffusivity.* K<sub>v</sub> = min(`Kv_max`, max(C<sub>k</sub>l<sub>k</sub>e<sup>1/2</sup>, `Kv_min`)) and K<sub>t</sub> = min(`Kt_max`, max(max(C<sub>k</sub>l<sub>k</sub>e<sup>1/2</sup>, `Kt_min`)/Pr, `Kt_min`)).
  - As NEMO (`tke_avn`), the diffusivity's floor applies to C<sub>k</sub>l<sub>k</sub>e<sup>1/2</sup>, not to the floored viscosity. `Kv_min` = 1.2×10<sup>-4</sup> m<sup>2</sup>/s is ten times `Kt_min` = 1.2×10<sup>-5</sup> m<sup>2</sup>/s, and dividing the floored K<sub>v</sub> would set the background diffusivity to `Kv_min` wherever Pr = 1.
  - The Prandtl number is Pr = 1 for Ri < 0.2, 5Ri for 0.2 ≤ Ri ≤ 2 and 10 above, the form of the NEMO book. The NEMO code (`nn_pdl` = 1) uses Pr = min(10, max(1, Ri/Ri<sub>c</sub>)) with Ri<sub>c</sub> = 2/(2 + C<sub>ε</sub>/C<sub>k</sub>) = 0.22, that is 4.5Ri; the two differ by at most 11 %.
- *Enhanced diffusion.* With `enhance_diff`, K<sub>t</sub> = `Kt_enh` (1 m<sup>2</sup>/s) where the column is unstable, N<sup>2</sup> ≤ `Nsq_min` = −10<sup>-12</sup> s<sup>-2</sup>. As in NEMO (`zdfevd`, with `nn_evdm` = 0), the enhancement is applied after the closure and to the diffusion of buoyancy only: the buoyancy sink of the TKE equation uses the closure's K<sub>t</sub>. NEMO tests the smaller of the current and the previous N<sup>2</sup>; here the current one is tested.
- *Order within the split step.*
  1. K<sub>v</sub> is computed from the current e at every node and exchanged between Domains, since the production of a column reads the K<sub>v</sub> of its neighbours.
  2. Each column's TKE equation is solved, and K<sub>t</sub> is computed from the new e.
  3. K<sub>v</sub> is computed from the new e.
  4. The buoyancy and velocity solves follow.

  Only e is carried from step to step (K<sub>v</sub> and K<sub>t</sub> are recomputed every step), so a checkpoint holds the whole state of the closure and a restart continues exactly. The TKE moves with the adaptive grid and is remapped with the vertical layers.

**Solar radiation.** With `Q_sr` ≠ 0 the irradiance at depth z is NEMO's two-band profile I(z) = Q<sub>sr</sub>(R e<sup>−z/ξ<sub>1</sub></sup> + (1 − R) e<sup>−z/ξ<sub>2</sub></sup>), with R = 0.58, ξ<sub>1</sub> = 0.35 m and ξ<sub>2</sub> = 23 m. Each layer absorbs the radiation that enters its top less what leaves its base, and the bottom layer absorbs all that reaches it, so a column absorbs Q<sub>sr</sub> exactly, as in NEMO (`traqsr`) and ROMS. The heating enters the buoyancy as α Q/(ρ<sub>0</sub>c<sub>p</sub>). The buoyancy fluxes at the surface and the bottom are given by the test case (`top_buoy_flux`, `bottom_buoy_flux`).

<a id="markdown-header-63-penalization-of-solid-boundaries"></a>
### 6.3 Penalization of solid boundaries
In ocean test cases solid lateral boundaries are modelled using Brinkman volume penalization (see [doi.org/10.5194/gmd-8-3891-2015](http:doi.org/10.5194/gmd-8-3891-2015)).  The permeability parameter eta is set equal to dt (Rasmussen, Cottet & Walther J Comput Phys 230, 2011) and the porosity parameter alpha is set by the user (default value alpha = 0.01). The penalization term is added to the velocity source term in physics_velo_source_case for the test case.

<a id="markdown-header-7-model-details"></a>
## 7. Model details
The numerical approximations are similar to those used in mimetic hydrostatic climate model DYNAMICO [doi.org/10.5194/gmd-8-3131-2015](http:/doi.org/10.5194/gmd-8-3131-2015). The computational grid is based on a hierarchy of bisections of the icosahedron and dual grids of hexagons.

In the source files, two blank lines separate subroutines and functions (except in the external library `src/ppr`).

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

The vertical coordinates are Lagrangian (i.e. they move as material surfaces) with periodic conservative remapping onto a target (e.g. initial grid).

**Vertical remap** (`src/remap.f90`, run by `remap_step` when due, [Section 7.13](#markdown-header-713-split-steps)). In each column the old layer interfaces are found from the layer masses (pressure from the top down in the compressible case, height from the bottom up in the incompressible case) and the new ones from the target coordinate with the same column ends (`a_vert`, `b_vert`, or `z_coords` for sigma-z grids). The new layer masses follow from the new interfaces. The potential temperature (compressible) or buoyancy (incompressible) of each layer is remapped as a layer mean and multiplied by the new mass; each velocity component is remapped as a layer mean on the interfaces of its edge, the mean of those of the edge's two nodes. The TKE of the closure, which lives on the interfaces, is interpolated linearly in height.

The remap is due every `iremap_max` steps, and earlier if a layer of an active column has less than `min_mass_remap` times its reference mass. The defaults are 5 steps and 0.9. `climate` sets 2 steps and 0.5: the interval is then fixed in practice, and the limit is only a safeguard against a collapsing layer. A fixed interval does not let a single extreme column set the remap rate of the whole sphere. The interval is short because in `climate` the eddy kinetic energy decreases as it grows, by about 0.15 m<sup>2</sup> s<sup>-2</sup> per day for each step added, on the uniform and on the adaptive grid alike; remapping every 2 steps instead of 5 adds about 2 % to the time of a step.

`remap_type` selects the remap of the layer means. The default, used by all current test cases, is `PPR`: the piecewise parabolic method of the PPR library (Engwirda and Kelley 2016, [arXiv:1606.08188](https://arxiv.org/abs/1606.08188); `src/ppr`).

- Interface values: the value at each interface of the cubic that has the means of the four adjacent layers (`p3e`), for layers of any thickness; the two interfaces at each end of the column take their values from the parabola through the three end layers.
- Layer profile: the parabola with the layer's mean and its two interface values (`ppm`), made monotone by the limiter of Colella and Woodward (1984): a layer that is a local extremum is constant, an interface value outside the range of the two adjacent means is replaced by that of the limited linear profile, and a parabola with an interior extremum is flattened until the extremum is at an interface.
- End layers: the first and last layer of the column have one neighbour only, and the limiter makes their profile constant. Nothing bounds the value at the outer interface, so any extrapolated profile there could create a new extremum or change the sign of a positive field; with a constant profile the remap creates no new extrema anywhere in the column. MPAS-Ocean (the same library and options, its default) and MOM6 as run in OM4 (PPM with constant boundary cells) make the same choice.
- New means: the profiles are integrated exactly over the part of each old layer that a new layer covers, and the difference between the old and new column integrals (round-off) is added to the layer holding the column's minimum or maximum, so the column integral is conserved to round-off.

The method is third-order accurate where the profile is smooth, creates no new extrema, and needs no restriction on how far the interfaces move in a remap. A layer of zero thickness, old or new, is allowed: the interface values near it fall back to the mean of the two adjacent layers and a new layer of zero thickness takes the value of the old profile at its position.

The older routines of Shchepetkin remain selectable (`remap_type` = `0`, `1`, `2PPM`, `2S`, `2W`, `4`).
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

The domains are the basic unit of parallelization, and domains are distributed over cores for load balancing. See [Section 1.3](#markdown-header-13-coarsest-grid) for details of how the mpi parallelization uses the domain and patch hybrid data structure. 

If <code>optimize_grid = NO_OPTIM</code> the coarsest grid is just the grid produced by bisecting the icosahedron the `MIN_LEVEL` times. The size of patches is PATCH_LEVEL (e.g. if <code>PATCH_LEVEL = 2</code> then the patches are `4x4`).  The larger <code>PATCH_LEVEL</code> is the fewer levels of tree structure must be 
traversed before reaching a uniform grid (which will in general contain inactive nodes).  Each computation patch element is made up of one node for scalars and three edges for vectors
<code>U, V, W</code> (see also [Section 7.7](#markdown-header-77-grid-elements)).
<a id="markdown-header-76-basic-grid-data-types"></a>
### 7.6 Basic grid data types
<code>Type(Coord_Array)</code> has components <code>elts(:)%length</code> (where <code>elts</code> is <code>Type(Coord)</code> array of <code>x%y%z</code> coordinates on the sphere for each grid element and length is an integer giving the size of `elts`).

<code>Type(Float_Array)</code> has components <code>elts(:)%length</code> (where <code>elts</code> is a real array of variable values on each grid element on each sub-domain and and length is an integer giving the size of elts). It is used for physical variables such as <code>coriolis, divu, vort</code> etc.

<code>Type(Int_Array)</code> has components <code>elts(:)%length</code> (where <code>elts</code> is an integer array of element indices on each sub-domain and and length is an integer giving the size of <code>elts</code>). It is used for masks, levels and parallel communication variables.

<code>Type(Topo_Array)</code> has components <code>elts(:)</code> (real values) and <code>node(:)</code> (<code>Type(Coord)</code>, their coordinates) and is used for NCAR topography data.

<code>Type(Float_Field)</code> has components <code>data(:)</code> (a <code>Float_Array</code> for each sub-domain), <code>pos</code> (an <code>integer</code>: values at nodes or at edges) and <code>bdry_uptodate</code> (a <code>logical</code>: whether the halos are up to date, [Section 7.9](#markdown-header-79-domain-boundary-cells)), and is used for equation variables such as <code>sol, trend, wav_coeff, sca_coeff</code>.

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

Subroutine `get_offs_Domain (dom, p, offs, dims)` returns both arrays for patch `p`. They are stored per patch once the patches are connected (`store_offs_Domain`, called by `post_refine`). A routine that adds a patch or a boundary patch, or changes a neighbour of a patch or the side of a boundary patch, must first set `dom%offs_stored = .false.`; `get_offs_Domain` then computes them at each call until they are stored again.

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
since all edges are included in the actual domain. Routines modifying edge values should NOT be applied to `(0,1)` since `(0,1)` includes the two poles which do not have associated edges (edge values would therefore be incorrect). Instead, to include the poles in a routine that modifies both nodes and edges, use:
<pre>
<code>
    call apply_no_bdry2 (routine, zlev)
</code>
</pre>
which passes `routine` an integer argument that is 1 at a pole and 0 elsewhere, so that it can leave out the edges at a pole. To visit every node exactly once over all Domains (counts, sums, minima), each pole only in the Domain that owns it, use:
<pre>
<code>
    call apply_no_bdry (routine, zlev)
</code>
</pre>

These routines visit every stored node of all levels. The `compute_*` routines of `domain_ops_mod` (e.g. `compute_onescale (routine, l, zlev, st, en)`) take the same ranges but visit only the computed nodes of a level: use them for the dynamics and the split steps ([Section 7.10](#markdown-header-710-calculations-on-adapted-grid)).

**Updating the halos.** After such a call the ghost values of the modified variable are not correct outside `(0,1)` for nodes and `(0,0)` for edges. They are corrected by an exchange with the neighbouring Domains, on the same task or on another (`comm_mpi_mod`):
<pre>
<code>
    call update_bdry  (variable, NONE)     exchange all levels
    call update_bdry  (variable, l)        exchange level l only
    call update_bdry1 (variable, l1, l2)   exchange levels l1 to l2
</code>
</pre>
`variable` is a `Float_Field`, or a rank 1 or 2 array of them (e.g. `sol(:,1:zlevels)`), whose out-of-date members are exchanged in one message per pair of tasks. An optional last integer argument is a label that identifies the call if an exchange deadlocks.

Two rules keep the halos correct:

- *A routine that modifies a variable* marks its halos as out of date when it has finished writing:
<pre>
<code>
    variable%bdry_uptodate = .false.
</code>
</pre>
- *A routine that reads the halos of a variable* calls `update_bdry` first. The call returns at once if the halos are up to date, so it costs almost nothing and should never be left out.

Only `comm_mpi_mod` sets the mark to `.true.`, after an exchange of all levels. An exchange sends only what is out of date: of an array of variables, those that were modified, and after an inverse wavelet transform, which exchanges the coarser levels as it rebuilds them, the finest level alone (HALO RULES 13). On a grid of one level the transform rebuilds nothing and leaves the marks unchanged, so the state is exchanged once per stage. An exchange of some levels leaves the mark unchanged, so inside a loop over levels exchange level by level, and after the loop call `update_bdry (variable, NONE)` before reading the halos of other levels. A change of the grid also makes all halos out of date, without any mark. To let other work run during an exchange, call `update_bdry__start` and then `update_bdry__finish` with the same arguments; only one such exchange may be open at a time, and `variable` must not be modified in between. The transpose of an exchange, `add_halo`, adds the values of the halo to those of their owners; the velocity projection uses it, and exchanges only the edges it lists (HALO RULES 15 and 16). The complete rules, with those for the poles, the masks and the Runge-Kutta updates, are given under HALO RULES at the start of `src/comm_mpi.f90`.

The halo has `BDRY_THICKNESS = 3` rows on each side of a patch, from row `-3` to row `3` (counted outwards from the patch). An exchange of model variables fills rows `-2` to `3` along the sides of a Domain, which are all the model reads: two nearest neighbours of the nodes evaluated on `(0,1)`. Row `-3` receives only masks and geometry (HALO RULES 12 in `src/comm_mpi.f90`). A routine that reads fewer rows says so, and only these are sent:
<pre>
<code>
    call update_bdry (variable, l, rows=Halo_Rows (1, 1))     rows -1 and +1 only
    call update_bdry (sol, NONE, rows=[TREND_ROWS])           an array of rank 2: the same rows for every variable,
    call update_bdry (sol, NONE, rows=state_rows (Halo_Rows (1, 2), Halo_Rows (1, 1)))     or others for scalars and velocity
</code>
</pre>
`Halo_Rows (m, p)` stands for rows `-m` to `-1` across the south and west sides and `1` to `p` across the north and east sides. The mark records which rows of each level are up to date, so a routine that asks for more rows than an earlier one did gets them, at the cost of a second exchange.

**Every new `apply` call that reads halos needs an exchange before it that asks for exactly the rows it reads: no more, no less.** The `apply` routines ([Section 7.8](#markdown-header-78-indexing-of-grid-elements-and-neighbours)) do not exchange anything themselves, and they cannot check what the applied routine reads. So, for a new `apply` call, or a changed stencil or range of an existing one:
- *Count the rows.* Add the reach of the stencil to the range of the call. A routine applied on `(0,1)` that reads the neighbours `i-1` and `i+1` reads from row `0-1` to row `1+1`, and needs `Halo_Rows (1, 2)`; the same routine applied on `(0,0)` needs `Halo_Rows (1, 1)`. A routine applied between levels `l` and `l+1` needs the rows of each level counted separately. If several routines read the variable before it changes again, take the largest number on each side; scalars and velocity may differ.
- *No less:* a row that is read but was not sent holds an old value, and the results are wrong without any message.
- *No more:* each extra row is sent at every call. Without `rows` every row is sent: the results are right, but this is only for variables that are exchanged once (static fields, the initial state), not for a call made in a time step.
- *Record and test.* Add the call and the routine that sets its rows to the list in HALO RULES 14, and run suite group `halo`, which finds a row that is read but not sent. It does not find rows sent for nothing: these must be found by the count.

HALO RULES 14 lists the rows of every exchange made in a time step and the routine that sets them. The halo poison build (`make HALO_POISON=true`, run by the standard test suite, [Section 4.6](#markdown-header-46-standard-test-suite)) writes an invalid value at every slot that an exchange leaves out, so a routine that reads one changes the results. A new routine should require no more than two nearest neighbour nodes/edges in each direction at the same level.

A few halo cells are not filled, because they have no counterpart in the neighbouring Domain: near a pentagon, and, for patches of `4 x 4` nodes, the outermost cells at some corners of a Domain (e.g. `(-2,3)`, `(-3,2)` and `(-3,3)`). They must not be read.

**Pentagons.** The 12 pentagons (the two poles among them) lie at corners of Domains, where the regular `(i,j)` index has one cell too many. Each Domain that meets such a corner stores one of the pentagon's five triangles in its halo as two halves: two triangle slots with the same circumcentre, and between them an edge whose dual edge length `pedlen` is zero. The two halves are treated as the one triangle that they are:

- `triarea`, `coriolis` and vorticity hold the values of the whole triangle in both halves (`init_mod/merged_triangle`, `post_step1`), so a sum over halo triangles must count only one of them.
- The potential vorticity used by the Coriolis term, q = (f + ζ)/μ, takes the circulation, the area and the mass over the same triangle. For a fluid at rest q = f/μ at the pentagons as elsewhere, and every Domain that holds an edge has the same q there.
- No mass flux passes through the edge of zero dual length (`multi_level_mod/zero_degenerate_fluxes`). The Coriolis term therefore does no work, to round-off.
<a id="markdown-header-710-calculations-on-adapted-grid"></a>
### 7.10 Calculations on adapted grid

The dynamics and the split steps compute values only at the nodes and edges with mask ≥ `TRSK` (the *computed* nodes; the masks are defined below). The `compute_*` routines of `domain_ops_mod` visit only these nodes, so the kernels they call need no mask test of their own, except those of the velocity trend (*Kept edges*, below). The `apply_*` routines visit every stored node: they serve the mask computations, the wavelet transforms, initialization, regridding, input/output and diagnostics. Trends that the restriction from the finer level would overwrite are skipped (end of this section).

At a computed node that is not in the adjacent zone, fluxes, Laplacians and trends are computed because active nodes or the flux restriction read them, but the solution itself is interpolated: the inverse wavelet transform replaces its value after each Runge-Kutta stage (after the last stage, at the adapt or the remap that follows).

A node with mask below `TRSK` holds an interpolated value or a default value set when the grid is extended, so a routine that visits every stored node must not rely on the values there. Circulation, vorticity and qe (potential vorticity) are first computed incorrectly at the pentagon points in `step1` (or `cal_vort`) and then corrected in `post_step1` (or `post_vort`).

**Masks** (`shared_mod`; set by `adapt_mod/adapt` through `mask_mod`). Each node and edge of every level carries one, and larger values include the smaller ones' role:

| Mask | Value | Meaning |
|---|---|---|
| `ZERO` | 0 | not needed: the value is interpolated from the coarser level by the inverse transform (its wavelet is zero), and no node with a larger mask reads it |
| `CARRIER` | 1 | not computed: an interpolated value that the inverse transform reads to compute a node with mask ≥ `CARRIER` at the same or the next finer level; nothing else reads it |
| `TRSK` | 2 | computed: read by the TRiSK operators of the dynamics or by the flux restriction (below) |
| `ADJZONE` | 8 | adjacent zone (in position or scale): kept by the adaptive grid |
| `RESTRCT` | 12 | a bound only, no point has this label: ≥ `RESTRCT` means active or `ADJSPACE`. Which coarse values are restricted is decided separately (below) |
| `ADJSPACE` | 14 | adjacent zone, a node with a kept finer node at its place or at the middle of one of its edges |
| `TOLRNZ` | 16 | active (wavelet above the threshold, or parent of an active wavelet) |
| `FROZEN` | 32 | not to be modified |

A wavelet is *kept* if its mask is ≥ `ADJZONE`. The others are zero: the adapt drops them (*Dropped wavelets*, below), and every inverse transform until the next adapt takes them as zero. On the coarsest level everything is kept.

**Thresholds of the levels** (`adapt_mod/set_thresholds`). The thresholds of a variable and layer (`tol` times its L2 norm, with the floors of [Section 4.1](#markdown-header-41-climate) and [Section 4.2](#markdown-header-42-drake)) are those of the finest level `max_level`. At level l they are multiplied by `threshold_scale`(l) = (A<sub>max</sub>/A<sub>l</sub>)<sup>1/2</sup>, where A<sub>l</sub> is the mean cell area of level l and A<sub>max</sub> that of `max_level`. This factor is about 2<sup>l − max_level</sup>: each coarser level has half the threshold of the next finer one. A wavelet of a coarser level covers a larger area, so for the same amplitude it contributes more to the L2 norm. With this factor `tol` limits the L2 norm of what is dropped in the same measure on every level.

The *size* of a wavelet is its magnitude divided by the threshold of its level, the largest over the layers (at a node also over mass and temperature). A wavelet of size 1 or more is active, and so are its parents.

**Adjacent zone** (`mask_mod/mask_adjacent`). It holds the wavelets below the threshold that may become active before the next adapt, one step later:

1. *Finer level.* The children of a wavelet of size ≥ 4, which is twice the threshold of the children: energy passes to the finer level.
2. *Nodes of an active edge.* The nodes at its two ends.
3. *Four rings.* The wavelets with one of size ≥ 0.6 within one neighbour (the wavelet itself included), ≥ 0.7 within two, ≥ 0.8 within three, or ≥ 0.9 within four neighbours. The neighbours of a node are the six nodes around it, and those of an edge the other edges of its two triangles.

A structure moves by less than one cell in a step, and a wavelet far below the threshold does not reach it in one step. So the zone follows the sizes of the wavelets around a point, and also surrounds wavelets that are close to the threshold but not yet active.

**Consistency of the kept set** (`mask_mod/complete_masks`). Some kept wavelets need others:

- the two nodes at the ends of a kept edge are kept, so that a velocity is kept with the mass that it carries, and an edge between two kept nodes is kept;
- the two halves of a coarse edge are kept together;
- the coarse edges and nodes from which a kept wavelet is interpolated are kept.

These rules feed each other across levels and Domains, so they are applied, from the finest level down, until a whole pass keeps nothing more. The adapt repeats the zone and these rules until no patch has to be added. The result does not depend on the order or on the Domains.

**Dropped wavelets** (`velo_projection_mod/project_drop`). The adapt sets the wavelets that are no longer kept to zero. The velocity wavelets are not orthogonal in energy, so dropping some of them alone would also change the energy of the kept part. Therefore the velocity of the dropped wavelets is first projected, in the energy norm, on the velocities that the kept wavelets can represent. This projection is added to the kept wavelets, and only the energy of the part that they cannot represent is lost. The norm and the solver are those of the diffusion of rot u ([Section 7.12](#markdown-header-712-horizontal-diffusion)). Scalar wavelets are simply set to zero; this conserves mass, which the coarse values carry.

**Which coarse values are restricted** (`mask_mod/set_restriction`). A kept wavelet of level l+1 is the difference between a value at level l+1 and its interpolation from level l. Its trend is the trend of the finer level only if the coarse values it reads evolve as the restriction of the finer ones. This gives three rules:

1. *Active wavelets have active parents, and kept wavelets have kept parents.* The coarse values that an active wavelet reads are then kept too, and the pressure gradient at an active edge uses kept mass and temperature.
2. *Mass and temperature: restricted at every coarse node that a kept wavelet reads.* The wavelet at the middle of a coarse edge reads four coarse nodes: the two ends of the edge and the two nodes opposite to it. At each such node the flux restriction covers every edge that the relation R<sub>p</sub>(div F) = div(R<sub>F</sub>F) needs, so the relation holds to round-off, including at pentagons, poles and Domain boundaries. The flux of an edge with neither end at such a node is not restricted. The decision is made once per coarse edge, on its flux, so mass is conserved to round-off whatever the grid.
3. *Velocity: restricted at every coarse edge whose two finer halves are kept.* The two halves hold the same wavelet with opposite signs, so both are kept or neither. The Bernoulli and Exner functions (or the free surface) are copied from the finer level at both ends of such an edge, so R<sub>u</sub>(grad B) = grad(R<sub>B</sub>B) and the restricted gradient creates no vorticity.

The rules use all kept wavelets, not only the active ones: a wavelet of the adjacent zone can become active in the next step, and its trend must be right before it does. No velocity trend is restricted from interpolated finer velocities.

A restricted flux also reads finer nodes that are not kept. These nodes are computed (`TRSK`, below) but do not become kept: their wavelets stay zero. `set_restriction` runs at the end of the mask computation, after the last change of the kept set. If a finer patch that the surroundings of a restricted edge need is not stored, it is added and the marks are computed again. The functions `restricted_edge` and `restricted_node` give the result to every routine that restricts.

No computation that reaches the solution reads a `ZERO` node, and only the inverse transform reads a `CARRIER` node (`mask_mod/mask_carriers` sets this label last). `mask_second_neighbours` labels `TRSK` the second neighbours of the adjacent zone, which the TRiSK stencils of the trend read, and then (`mask_restriction_support`) the surroundings of every kept node and of both ends of every kept edge, and the support of the flux restriction:

- The flux restriction (`flux_restriction_mod/cpt_or_restr_flux`, `apply_restriction_plan`) gives each restricted coarse edge the flux R<sub>F</sub>F that conserves mass with the finer level: at a coarse node whose edges are all restricted, div(R<sub>F</sub>F) = R<sub>p</sub>(div F), the scalar restriction of the finer divergence. It needs the finer flux F and its divergence. A tendency is −div F (`scalar_trend`), a divergence or a Laplacian is +div F (`flux_div`, `cal_div`), so each caller states the sign of the field it passes. With the wrong sign the total is still conserved, but the coarse divergence is not the restriction of the finer one. At the finer level it reads, for each restricted edge, 16 fluxes and the scalar trends (divergences) of 11 child nodes (`mask_mod` `SUPP`: the middle of the edge, its six neighbours and four second neighbours, `flux_restriction_mod/coarse_factors`), all within hex distance 4 of the child base of the parent node. Each of the 16 fluxes has both ends within hex distance 1 of one of these nodes. These nodes are flagged, for the restricted edges only. The hex distance is the number of grid steps between two nodes, max(|Δi|, |Δj|, |Δi−Δj|); unlike an index box, it is the same in every Domain's frame. The indices and the geometric factors of the restriction are computed once per trend evaluation (`build_restriction_plan`) and used for every layer and variable.
- A flagged node's divergence reads the fluxes of its six edges; with bi-Laplacian scalar diffusion (`Laplace_sclr = 2`) each flux reads the Laplacian at both endpoints, and the velocity trend reads the divergence of the neighbours. So around each flagged node the nodes within hex distance 2, and the edges with an endpoint within it, are labelled `TRSK`. Every label then lies within hex distance 2 of a kept node or of an end of a kept edge, or within 6 child cells (3 parent cells) of a restricted edge.
- Each Domain makes these marks in its own view, halo slots included, and sends the marks of its halo slots to their owners (`comm_mpi_mod/merge_halo_marks`, HALO RULES 10): the owner of a node does not always see in its own halo the restricted coarse edge that marks it (near a pentagon it does not), but some Domain that holds the node does.
- Only the patches that a checkpoint save keeps take part (`refine_patch_mod/kept_storage`, the save's own rule: every patch up to `min_level`, then each child that `check_child_required` asks for, plus the pole rule). A Domain's other patches, which only the run's history made (a restart or a regrid does not rebuild them), flag nothing and are not labelled. Otherwise the `TRSK` set, and with it the `mode_split` free-surface solve, would depend on whether and when the run saved or regridded.
- So that no label is lost, every patch that the marks reach is kept. A child is required not only where the box of parent nodes around its quadrant holds a mark (`check_child_required`, three parent rows), but also where the support of a restricted edge reaches its quadrant, whichever Domain holds the edge (`supp_flags_compute`, `supp_quadrant`). The box cannot see every such edge: across a rotated Domain side the support reaches one parent cell further in the owner's frame (ring 4, beyond its halo), and near a Domain corner only a third Domain holds both the edge (in its halo) and the quadrant. Each Domain therefore flags, at parent level, the nodes whose quadrant children the restricted edges it stores reach (`supp_reach`: the `SUPP` nodes and their hex-distance-2 rings, mapped to both endpoint parents of a midpoint child, since another Domain's frame may assign that child to either), halo slots included, and `merge_halo_marks` sends the flags to their owners. `refine` uses flags from every stored restricted parent node, so the patch exists in every history; `kept_storage` uses only the sources that the labelling uses (not those in patches a save does not keep) and iterates the rule to its fixed point (the kept set only grows; in practice two passes), and the save recomputes it before writing (`supp_refresh`). Without this rule a flux restriction could read the trend of a finer node that no Domain computes; the rule adds no measurable cost.

The flux restriction is used by the trend, the Laplacian prepass, `cal_divu_ml` and the VTK export, but not by the `mode_split` free surface ([Section 7.13](#markdown-header-713-split-steps)).

Nodes with mask `TRSK` to below `ADJZONE` (the TRSK-only nodes) are computed so that other values can read them. Some quantities that the dynamics computes at every node with mask ≥ `TRSK` (the Laplacian prepass, the fluxes, the scalar trends and their Runge-Kutta update) are therefore also computed at TRSK-only nodes whose own stencil reaches `ZERO` nodes. These values are never read by a node with mask ≥ `ADJZONE`, and the next inverse transform replaces the TRSK-only values by interpolation. The minimum layer mass (`main_mod/cpt_min_mass`) and its test for a collapsed layer use the active nodes only: they run after the dynamics, whose last transform is forward only, when the TRSK-only nodes still hold values computed from `ZERO` nodes.

**Kept edges.** Nothing reads the velocity trend at an edge with mask below `ADJZONE`: the inverse transform interpolates the velocity there. So the trend is computed only at the nodes that own a *kept* edge (mask ≥ `ADJZONE`, `domain_ops_mod/kept_owner`), and its Runge-Kutta update is applied only to the kept edges.

At a level below `level_end`, the trend is obtained by restriction where restriction is possible (Dubos and Kevlahan 2013). The flux restriction sets the fluxes of the restricted edges. The scalar restriction (`multi_level_mod/restrict_bernoulli_exner`) sets Bernoulli and Exner at the restricted nodes. `restrict_velocity_trend` sets the velocity trend of each parent edge whose child half-edges are kept. These restrictions overwrite the coarse TRiSK values before anything reads them, so the trend skips the coarse nodes whose results would all be overwritten or left unread (`ops_mod`, RESTRICTION-COVERED COARSE WORK). `flux_restriction_mod/build_rskip` marks each such node by repeating the gate of each restriction through its own traversal:

- `step1` (fluxes, qe, kinetic energy, Bernoulli, Exner) is skipped at a node whose three owned edges are flux-restricted and whose Bernoulli and Exner are restricted, provided no coarse velocity trend (`du_trend`) within one node (the `Qperp` stencil) reads its qe. In a split step of the diffusion the vorticity is still computed there, since the rot Laplacian reads it. In the trend only the triangles at the pentagons need it, so the trend computes it only on the Domains that have a pentagon.
- The Laplacian prepass skips the fluxes of a node whose three owned edges are flux-restricted.
- The velocity trend (`ops_mod/du_physics`, `du_trend`) is skipped at a node whose three owned edges are restricted parent edges of the velocity trend.

The marks, and the indices and factors of the flux restriction, depend only on the grid and its masks. They are computed at the first evaluation on a grid and kept until the patches or the masks change (`comm_mpi_mod/halo_epoch`, `mask_mod/mask_epoch`).

A node whose `comp_SW` writes across a south or west Domain boundary is never skipped. The results are identical to computing every node. In the ZERO-node poison build the skipped outputs are written as NaN instead, so a reader would show.
<a id="markdown-header-711-diagnostic-variables"></a>
### 7.11 Diagnostic variables
Diagnostic variables are derived from the prognostic variables defined in [Section 7.1](#markdown-header-71-prognostic-variables). Diagnostic variables (or quantities) include temperature, zonal velocity, meridional velocity, `OMEGA` (vertical velocity `D_t P = OMEGA [Pa/s]`), vorticity, eddy kinetic energy, eddy momentum flux. Many of these diagnostics are computed in provided routines (e.g. in the data saving routines `write_tri`, or dedicated routines such as `omega_velocity`). In the VTK files, `OMEGA` of layer k (compressible runs) is dp<sub>k</sub>/dt + **u**<sub>k</sub>·∇p<sub>k</sub> at the pressure p<sub>k</sub> of the middle of the layer, given by the masses above it: the layers are material between remaps, so dp<sub>k</sub>/dt = −g Σ<sub>j above k</sub> ∇·(μ<sub>j</sub>**u**<sub>j</sub>) (mean of the layer's two interfaces). Between remaps p<sub>k</sub> moves away from the target coordinate A<sub>k</sub> + B<sub>k</sub> p<sub>s</sub>, so its own gradient is taken, not B<sub>k</sub>∇p<sub>s</sub>. The divergences are taken through the wavelet transform of the layer masses, the numerical diffusion of the masses is left out, and **u**·∇p is a hexagon mean, all as for `Velocity_Vertical` below. In incompressible runs `Velocity_Vertical` is w<sub>k</sub> = dz<sub>k</sub>/dt + **u**<sub>k</sub>·∇z<sub>k</sub> [m/s] at the layer's mid height z<sub>k</sub>: the layers are material between remaps, so dz<sub>k</sub>/dt = −Σ<sub>j below k</sub> ∇·(μ<sub>j</sub>**u**<sub>j</sub>)/ρ<sub>j</sub> (mean of the layer's two interfaces, ρ the porous density). The divergences are taken through the wavelet transform that the layer masses take after each step, so that w is the motion of the layers also in the adjacent zone of refined regions, where that transform rebuilds the fine layers from the coarse ones. The numerical diffusion of the layer masses also moves the interfaces, mostly at a penalized coast, but it is not a velocity and is left out of w. Without `mode_split` w includes the free-surface tendency. With `mode_split` the free surface is solved separately and the layers are dilated to it, so the sum of the divergences over the whole column is removed with the same dilation, in proportion to the height above the bottom, and w omits the free-surface tendency; **u**·∇z is the hexagon mean (1/2A) Σ (z<sub>head</sub> − z<sub>tail</sub>) u<sub>e</sub> l<sub>e</sub>, l<sub>e</sub> the dual edge length. `Eta` (incompressible) is the free-surface height η [m] above mean sea level: with `mode_split` the barotropic variable φη divided by the porosity φ, otherwise the total thickness of the layers plus the topography. The other layer fields of the VTK files are values of the layer, not of an interface: `Temperature` [K] (compressible) or `Density` [kg/m<sup>3</sup>] (incompressible) and `P/Ps` are at the layer's mid pressure, the mean of the pressures at its two interfaces (`P/Ps` is that pressure divided by the surface pressure, or by the bottom pressure in incompressible runs); `Geopot_Height` [m] is the layer's geopotential divided by g, the mean of its two interfaces as in the dynamics (in incompressible runs the height z of the layer's centre, negative below mean sea level); `dz` [m] is the layer's mass per unit area divided by `ref_density`: in incompressible runs the fluid thickness of the layer (the thickness times the porosity), in compressible runs the thickness the layer would have at the reference density, not its geometric thickness; `Vorticity` [1/s] is the mean over the cell of the vorticity at the triangles, and `Velocity_Zonal` and `Velocity_Meridional` [m/s] are the velocity at the node. Routines for test case specific diagnostic variables are usually provided in the file `test_case_module.f90` for that test case. You can also compute diagnostic quantities from vtk files during post-processing in paraview, python, or matlab (see [Section 3](#markdown-header-3-post-processing)).

For computing quantities integrated over the entire adapted grid, you should use `integrate_tri` (`fun, zlev`), which integrates the function defined by the routine fun over the entire adaptive triangular grid at vertical level `zlev`. `integrate_tri3` (`fun1, fun2, fun3, zlo, zhi, vals`) integrates three functions on all layers `zlo` to `zhi` in one pass, with the same result as calling `integrate_tri` for each; the functions must depend only on the node value (as for the L2 norms used to set the adaptive thresholds).  The routine integrate_hex (`fun, zlev, level`) integrates fun on the grid defined at scale level and vertical level `zlev`.  Note that the triangular cells are not overlapping, but the hexagonal cells overlap between levels.  To compute over a portion of the grid, modify fun by including the appropriate mask.
<a id="markdown-header-712-horizontal-diffusion"></a>
### 7.12 Horizontal diffusion
Although WAVETRISK is stable without horizontal diffusion when run non-adaptively, horizontal diffusion of the prognostic variables is required for adaptive runs for both atmosphere and ocean modes.  It is also recommended for non-adaptive runs to remove grid scale vorticity noise.  

Horizontal diffusion is in the module `horiz_diffusion_mod` (`src/horiz_diffusion.f90`). It is explicit. A test case includes it by pointing `physics_scalar_flux` to `scalar_diffusion_flux` and `physics_velo_source` to `velo_diffusion`, as `climate` and `drake` do.

`diffusion_scheme` selects where it is applied:

- `"split_step"` (default): once per time step, as the last of the split steps ([Section 7.13](#markdown-header-713-split-steps)), by one forward Euler step (`time_integr_mod/horiz_diffusion_step`). The dynamics then has no diffusion.
- `"dynamics"`: in the trend of every Runge-Kutta stage (`trend_ml`).

Both have the same operators and restrictions between levels: at the same viscosities `trend_diffusion` equals, to round-off, the part of the trend of `trend_ml` that is due to diffusion. This includes the Coriolis term `Qperp` of the diffusive mass flux, by which the diffusion of mass also carries potential vorticity.

The split step computes diffusion once per time step instead of three (RK3) or four (RK4) times. At the same viscosities a step takes 14 % less time in `climate` (J5-J7, 30 layers) and 6.5 % less in `drake` (J6-J8, 60 layers), both at 160 tasks, and the results agree closely: in `drake` the kinetic energy stays within 0.04 % over 6 days from rest.

`C_visc` is relative to the stability limit r<sub>dif</sub> of the scheme that applies diffusion (below), so the same `C_visc` is a larger viscosity with `"dynamics"`. To keep the viscosity of `"split_step"` when changing to `"dynamics"`, multiply `C_visc` by 2/r<sub>dif</sub> (0.72 for RK4, 0.80 for RK3).

The type of diffusion is specified by the parameters `Laplace_sclr` (scalars), `Laplace_divu` (divergent part of velocity) and `Laplace_rotu` (rotational part of velocity) to `0`, `1`, or `2`:
<pre>
<code>
Laplace order
      0          no horizontal diffusion
      1          Laplacian diffusion
      2          bi-Laplacian hyperdiffusion (default for all variables)
</code>
</pre>
**Rotational part on the adaptive grid** (`horiz_diffusion_mod/rotational_diffusion`, `velo_projection_mod`). On a uniform grid the diffusion of rot u only removes energy. On an adaptive grid this holds only if the operator and the set of kept wavelets fit together, so the operator is built from the energy that it removes:

- *Each triangle counts once.* The level of a triangle is the finest at which it is resolved. These triangles cover the sphere once. With `Laplace_rotu = 1` the energy loss is nu times the sum, over them, of area times vorticity squared. With `Laplace_rotu = 2` it is nu times the sum of |curl ω|<sup>2</sup> over the edges of these triangles, each with half the area d<sub>e</sub> l<sub>e</sub> of the edge per triangle.
- *Projection.* The trend f of this operator is not in general a velocity that the kept wavelets can represent. It is replaced by the closest one, Pf, in the energy norm on the same triangles. For the velocity u of the kept wavelets ⟨u, Pf⟩ = ⟨u, f⟩: the energy that u loses is exactly that of the viscous operator, and diffusion never adds energy, whatever the grid.
- *Solver.* P is a linear problem only along the edges of the refined regions, where kept and interpolated velocities meet; elsewhere Pf = f. It is solved by conjugate gradients to a relative residual of 10<sup>-2</sup>, usually in 5-7 iterations, for all layers together. The iterations keep the identity ⟨u, Pf⟩ = ⟨u, f⟩ exact whatever this tolerance. On a uniform grid nothing is solved and the operator is the usual one.
- *Reproducibility.* The sums of the solver are exact, so its result does not depend on the number of tasks or on restarts.

**Viscosity.** The viscosity of each type is set by a diffusion number per step, `C_visc` (`nu_scale` in `horiz_diffusion_mod`):

  nu = `C_visc` r<sub>dif</sub> / dt · (dx<sup>2</sup> / (8 ρ))<sup>L</sup> for scalars (`S_MASS`, `S_TEMP`) and for
  the divergent part of velocity (`S_DIVU`),

  nu = `C_visc` r<sub>dif</sub> / dt · (dx<sup>2</sup> / (24 ρ))<sup>L</sup> for the rotational part (`S_ROTU`),

- L is the Laplace order.
- dt is the step taken, so `C_visc` is the diffusion number of one step whatever the step rule (Section 7.14).
- r<sub>dif</sub> is the real-axis stability limit of the scheme that applies diffusion: 2 for `"split_step"` (forward Euler); for `"dynamics"` that of the Runge-Kutta scheme (2.77 for RK4, 2.51 for RK3).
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

**Stability.** For L = 2 the diffusion is stable while `C_visc` ≲ 1 / ρ<sub>true</sub><sup>2</sup>, where
ρ<sub>true</sub> is that ratio. This gives about 1.75-2.0 for scalars and `S_DIVU`, and 2.2-2.5 for `S_ROTU`, with either
scheme. The limit is set on the finest level, the same everywhere on it. With `"dynamics"`, instabilities above it appear
first near the pentagons in `climate` and at the coast in `drake`.

**Choice of `C_visc`.** The production values are the optimum between accuracy and robust stability, with a margin below the
stability ceiling. The ceilings are measured by raising one type at a time. Each is relative to its own scheme's
r<sub>dif</sub>:

| test case (step) | type | `C_visc` | ceiling, `"split_step"`: largest stable / first unstable | ceiling, `"dynamics"`: largest stable / first unstable |
|---|---|---|---|---|
| `climate` J5-J7 (RK4, `"gershgorin"`, 133 s) | scalars (μ and Θ) | 0.07 | not measured | 1.5 / 2.0 |
| | `S_DIVU` | 0.35 | not measured | 1.75 / 2.0 |
| | `S_ROTU` | 0.40 | not measured | 2.2 / 2.6 |
| `drake` (RK3 `mode_split`, `"baroclinic"`) | scalars (μ and Θ) | 0.69 | 1.38 / not reached | 1.6 / none found |
| | `S_DIVU` | 0.63 | 1.5 / 2.0 | 0.92 / 1.2 |
| | `S_ROTU` | 0.38 | not measured | 1.3 / 1.6 |

- The `"split_step"` ceilings of `drake` are for J6-J7, 60 layers, 10 days from rest; those of `"dynamics"` for J6-J8.
- `drake`'s `S_DIVU` ceiling with `"split_step"` agrees with the eigenvalue estimate. With `"dynamics"` it is well below it:
  the blow-up starts at the coast and takes about a day at 1.2.
- The `climate` ceilings with `"dynamics"` are the same at J4-J6. From the eigenvalue growth with depth, they are about 10 %
  lower for grids two levels deeper than J5-J7.
- `drake` without `mode_split` uses the same values. Its ceilings have not been measured.

How each value was chosen (`climate`: Simple Physics, `tol` 0.1):
- *`S_ROTU`* controls the grid-scale noise. On these grids the finest-level velocity wavelets are mostly rotational. The value
  is the smallest that controls the noise without refining the grid on it, judged against a run one level finer (J5-J8, 6 and
  12 h). Lowering it from 0.83 to 0.42 adds 11 % active points, and at least half of the finest-level edges it adds are also
  active in the finer run. Below 0.42 less than half are, and the velocity error at the finest level rises. The noise
  does not grow in time at any value from 0.83 to 0.28.
- *`S_DIVU`*: in `climate`, 0.25 and 0.17 increase the divergent grid-scale noise by 27 % and 67 %, and that of surface
  pressure by 16 % and 50 %, with more vertical remaps and no gain in the number of active points. `drake`'s value keeps a
  margin of 2.4 below its ceiling.
- *Scalars*: in `climate`, 0.03 adds 5 % active points without improving the error against the finer run. In `drake`, lower
  values add grid-scale noise in potential temperature.

The values are rounded: the `climate` runs used 0.42, 0.35 and 0.07, the `drake` runs 0.69, 0.63 and 0.38, each within 4 % of the
value above.

On the adaptive grid each Laplacian of the scalars and of the divergence, and the divergence itself, is computed from the finest level down (`horiz_diffusion_mod/laplacian_prepass`). Where a coarse edge has a finer level the flux is the restricted one ([Section 7.10](#markdown-header-710-calculations-on-adapted-grid)), so the coarse divergence and Laplacians of the scalars are the scalar restriction of the finer ones, as the trends are.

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

Horizontal diffusion with `diffusion_scheme = "split_step"` has the form of the dynamics' column although it is applied with the split steps: its trend is computed from the finest level down and restricted with R<sub>F</sub> and R<sub>u</sub>, so it needs no restriction of the increments. `WT_after_step` follows it. With `mode_split`, the layer correction (`barotropic_correction`) follows too, because diffusion changes the layer masses.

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

- at the step's start (`split_steps`): the column split step, which is vertical diffusion and TKE (ocean) or Simple Physics with its soil, or Held-Suarez forcing (atmosphere); then the drag of the unresolved mountains (atmosphere, with `sso`, [Section 5.3](#markdown-header-53-subgrid-scale-orography)); then the test case's own split step (`split_step_case`: drake relaxation, jet nudging); then horizontal diffusion, if `diffusion_scheme` is `"split_step"`;
- after the dynamics: the vertical remap when due (`remap_step`), a split step of its own. Its inverse transform runs first, because the dynamics' last transform was forward only and the remap reads every level. Its own transform is forward only, because the adapt follows.

**Which columns a split step computes.** The computed nodes have mask ≥ `TRSK`. Nodes with mask from `TRSK` to below `ADJZONE` (the `TRSK`-only nodes) exist so that the dynamics' TRSK operators have complete stencils; their values are normally interpolated. A split step computes every node with mask ≥ `ADJZONE`, and of the `TRSK`-only nodes only those whose value is read before the inverse transform rebuilds them (`set_col` in `wavelet_mod`):
- an even node with a kept odd node among its 12 odd neighbours (an interpolation stencil of a kept wavelet, and the lift stencil of R<sub>p</sub>);
- a node that owns a kept edge (mask ≥ `ADJZONE`): the edge's value comes from its owner's column.

The other `TRSK`-only nodes keep δ = 0 and are interpolated by the inverse transform. On the J4-J6 climate case this computes 26% fewer columns than all nodes ≥ `TRSK`; on drake 7% fewer. The edges a node owns (RT, DG, UP) are computed where the node is, as in the velocity trend of the dynamics (the one-sided edge rule).

**Order in a time step** (`main_mod`'s `time_step`), with P the split steps, D the dynamics, R the remap and A the adapt:

1. `dt` is the size set at the end of the previous step; `dt_taken` = `dt`.
2. P: `split_steps (dt)` on the state at the step's start.
3. D: `dt_step` or `dt_step_split`, last transform forward only.
4. R: `remap_step`, when due: the minimum relative mass, read after D at the active nodes, is below `min_mass_remap`, or `iremap_max` steps have passed.
5. A: `adapt_grid`. The grid adapts on the state after D and R, and the velocity of the wavelets it drops is projected on the kept ones ([Section 7.10](#markdown-header-710-calculations-on-adapted-grid)). The physics never refines the grid directly; it acts on the grid only through the state the dynamics evolve.
6. The clock advances and the next step's size is computed. Then, at a save, the checkpoint and the export; otherwise a regrid when due. They all see the end-of-step state, and nothing is pending.

The first step's P acts on the initial state (after the initial adapt) before any dynamics; the last step ends with D, R and A. With this order a step ends with nothing pending, so a save, an export or a regrid between steps sees a complete state, and the grid adapts on the state the dynamics and the remap leave.

Simple Physics places the sun at `time`, the time of the state it receives.

The TKE closure's `tke` is restricted and transformed like `sol`. Its inverse transform waits for the next reader of `tke` or the next adapt, whichever comes first (`tke_inv_pending`); both rebuild `tke` from the same coarse values and wavelets.

**Saves.** A checkpoint holds the end-of-step state, the grid the adapt just set, and nothing pending ([Section 2.2](#markdown-header-22-checkpointing-and-restarting)).

**The free surface.** With `mode_split` the free surface and the layer correction of `free_surface_update` are computed at each level from that level's own values, and `WT_after_step` keeps the coarse ones. This conserves mass to round-off, because the coarse values stay authoritative. The increment form is not used here, because it does not conserve mass to round-off. The velocity update (`u_update`) takes the restricted free-surface gradient: `restrict_edge_field` replaces it at each kept parent edge by R<sub>u</sub> of the finer level's, as the Runge-Kutta stages do for the explicit gradient. A free surface consistent across levels needs a composite elliptic solve, planned as a separate change.

The free-surface equation at a level (Kevlahan & Lemarié 2022, *Geosci. Model Dev.* 15, 6521–6539, eq. 18) follows from inserting the velocity correction (eq. 17) in the continuity equation, so the source and the operator must use the same coarse flux. Both use each level's own: the source (`cal_rhs_elliptic`, through `flux_divergence`) and the operator (`elliptic_lo`) compute the flux at every level from that level's values, without the flux restriction of [Section 7.10](#markdown-header-710-calculations-on-adapted-grid). A restricted flux in the source alone does not match the operator. The free-surface step is then unstable where the barotropic step number θ<sub>1</sub>θ<sub>2</sub> g H dt<sup>2</sup>/dx<sup>2</sup> of the finest level is small, and more so the more levels there are.

**What the transform changes.** A split step is kept to round-off at every computed node (mask ≥ `TRSK`). After a Runge-Kutta stage or the free-surface update, `WT_after_step` leaves the computed velocity unchanged to round-off, and changes μ and Θ only at transitions between resolutions, by design. At a coarse node that no kept wavelet reads, the fluxes can be the coarse level's own, so its tendency need not be the restriction of the finer one ([Section 7.10](#markdown-header-710-calculations-on-adapted-grid)).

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
WAVETRISK saves prognostic variables and some diagnostic variables of all vertical layers in one VTK XML file (https://vtk.org) per export ([Section 3.1](#markdown-header-31-viewing-spherical-data-with-paraview)) on initialization and at time intervals specified by `dt_write` (in days). The type of grid is specified by `vtk_grid` which takes the values `"tri"` (triangular grid, default) or `"hex"` (hexagonal grid).  The `tri` format saves a single adaptive grid of triangular cells from all active levels. The cells do not overlap and cover the sphere once. The `hex` format saves the hexagonal cells (pentagonal at the 12 pentagons) of all active nodes, once per node and level; each pole cell is written once per level, by the Domain that owns the pole, so a complete level l has 10·4<sup>l</sup> + 2 cells. Hexagons of different levels overlap: where a level is active, the coarser cells below it are in the file too. A sum over the whole `hex` file is therefore not a global integral, even if weighted by area; use the `tri` file, with cell areas as weights, for integrals and statistics. The field `Level` selects the hexagons of one level. The data of each layer can be viewed directly in `(x,y,z)` coordinates on paraview as a spherical shell, by colouring with that layer's array. 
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
Uses `printf` format (e.g. `%4.2f`). With the collection `run.pvd` ([Section 2.2](#markdown-header-22-checkpointing-and-restarting)) or with the exports opened directly as a series of files, the time is the model time in days (`TimeValue` in the exports; checked with ParaView 6.2). For files without a time it is the file number: use shift and scale to convert it.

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
