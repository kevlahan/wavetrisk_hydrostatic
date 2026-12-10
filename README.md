WAVETRISK Atmosphere and Ocean Adaptive Global Climate Model

Development on this branch focuses on performance of the native Domain solver. Start with the [optimized legacy handoff](docs/optimized-legacy-handoff.md) for the qualified control, benchmark and build instructions.

A dynamically adaptive wavelet-based experimental climate model that provides global three-dimensional atmosphere or ocean models.  
`WAVETRISK` solves the multilayer shallow water equations with Lagrangian vertical coordinates in Boussinesq form using a mimetic 
method similar to that of `DYNAMICO`. Local horizontal grid resolution is adapted dynamically at each time 
step using a multilevel wavelet-based method, providing very high local grid refinement that tracks dynamically important structures.
The code is parallelized using mpi and scales well to at least <code>O(10<sup>3</sup>)</code> cores.

See [WAVETRISK manual](docs/manual.md)  for a full description of the `WAVETRISK` global circulation model, including compilation/running and available test cases.
