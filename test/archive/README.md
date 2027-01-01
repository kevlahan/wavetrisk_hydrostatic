# Archived test cases

These test cases are kept for reference. They use the routines and the practice of WAVETRISK 3.1, but their results are
not validated: they may not reproduce the papers that used them. The maintained test cases are in `test/`: `climate`,
`drake`, `make_NCAR_topo` and `spherical_harmonics`.

**What was checked (version 3.1).** Each case ran at least 20 steps (coarsest level 4, refinement allowed to level 5; `tke1d` level 4
only) and restarted from a checkpoint saved half way. The restarted runs, on one and on four tasks, end with the same
checkpoint as the run without a restart, bit for bit, and with the same values in every triangle of the exports.

**What differs from the papers' versions**

- Thresholds: `set_thresholds` (`src/adapt.f90`) sets them from the l2 norms, as in all test cases. The cases' own rules
  (other norms, averaging in time) are removed, so adaptive runs refine differently.
- Horizontal diffusion: `src/horiz_diffusion.f90`, one step per time step. `C_visc` is converted from the old constants,
  so the diffusion per time step is about the same. `seamount` keeps its constant viscosity of 50 m^2/s (`set_viscosity`).
- Time step: `dt_init` is the largest time step, `adapt_dt` reduces it. Remapping is at least every `iremap_max` steps.
- Land mask: the value at an edge is the mean of its two end nodes (`jet`, `upwelling`).
- Corrected: the depth of `seamount`, which had lost `max_depth`, and the smoothing of the bathymetry of `upwelling`, which
  had no effect; the friction of the land is again in the velocity trend of `jet` and `upwelling`.
- `tke1d` is a single column: `time_step` applies vertical diffusion only (`no_dynamics`).

The Makefile finds them, e.g. `make TEST_CASE=jet PARAM=param_J5`: it takes the sources from `test/<TEST_CASE>`, or from
`test/archive/<TEST_CASE>` when there is no such directory.
