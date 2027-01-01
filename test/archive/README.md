# Archived test cases (unmaintained)

These test cases are kept for reference only: they are not maintained, not validated with the current version, and may not
run or give the results of the papers that used them. The maintained test cases are in `test/`: `climate`, `drake`,
`make_NCAR_topo` and `spherical_harmonics`.

They compile with WAVETRISK 3.1. Their thresholds are now those of all test cases, set by `set_thresholds` in
`src/adapt.f90` from the l2 norms; their own rules (other norms, averaging in time) are removed, so adaptive runs refine
differently from those of the papers.

Compiling is all that is checked. Started as they are (J4-J5, one task), DCMIP2012c4, jet and seamount stop because a layer
collapses and tke1d crashes, all before the first step; the viscosities they set (visc_divu, visc_rotu) are no longer read.

The Makefile still finds them, e.g. `make TEST_CASE=jet PARAM=param_J5`: it takes the sources from `test/<TEST_CASE>`,
or from `test/archive/<TEST_CASE>` when there is no such directory.
