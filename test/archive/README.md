# Archived test cases (unmaintained)

These test cases are kept for reference only: they are not maintained, not validated with WAVETRISK 3.0, and may not run
or give the results of the papers that used them. The maintained test cases are in `test/`: `climate`, `drake`,
`make_NCAR_topo` and `spherical_harmonics`.

They need edits to compile with the present source: for example, the thresholds are now set by `set_thresholds` in
`src/adapt.f90`, so the pointer `set_thresholds` and each case's `set_thresholds_case` must be removed.

The Makefile still finds them, e.g. `make TEST_CASE=jet PARAM=param_J5`: it takes the sources from `test/<TEST_CASE>`,
or from `test/archive/<TEST_CASE>` when there is no such directory.
