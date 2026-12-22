# Simple Physics package

Dry physics of Hourdin (1992, thesis, Universite Paris 7): grey radiation, Louis (1979) surface drag, mixing-length
vertical diffusion, dry convective adjustment and a multi-layer soil. The sources come from DYNAMICO's `phyparam`
(https://gitlab.in2p3.fr/ipsl/projets/dynamico/simple_physics), reduced to the modules WAVETRISK calls and with a
single-column interface (`single_column_mod.f90`).

The package is written in default real and is compiled in double precision into the subdirectory `simple_physics` of the build directory
by `src/physics/Makefile.inc`. WAVETRISK calls it from `src/physics/physics_simple.f90` and sets its parameters in
`src/physics/init_physics.f90`. See the manual, Section 5.1.
