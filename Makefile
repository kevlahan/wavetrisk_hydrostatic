# ===========================================================================
# User-configurable options
#
# Build modes:
#   DEBUG=false  → optimized
#   DEBUG=asan   → ASan/UBSan (Linux/HPC only)
#   DEBUG=check  → Fortran runtime checks and floating-point traps
# ===========================================================================
DEBUG         ?= false
TEST_CASE     ?= climate
PARAM         ?= param_J5
MPIF90        ?= mpif90
PREFIX        ?= .
SRC_DIR       ?= src
BIN_DIR       ?= bin
ZERO_POISON   ?= false
HALO_POISON   ?= false

# One build directory per configuration: switching the test case, the coarse grid or the build mode never mixes objects,
# and each configuration keeps its own. Everything else that decides the generated code (compiler, flags, libraries)
# is recorded in a stamp file there, and a change rebuilds that directory. So "make clean" is never needed.
BUILD_ROOT    ?= build
BUILD_DIR     ?= $(BUILD_ROOT)/$(TEST_CASE)-$(PARAM)-$(DEBUG)$(if $(filter true,$(ZERO_POISON)),-poison)$(if $(filter true,$(HALO_POISON)),-halo)
MODDIR        ?= $(BUILD_DIR)/mod
STAMP         := $(BUILD_DIR)/.config

# Default LAPACK implementation
LAPACK        ?= -llapack

# =========================
# Derived toggles
# =========================
PHYSICS := false

ifeq ($(TEST_CASE),$(filter $(TEST_CASE),climate spherical_harmonics))
PHYSICS := true
endif

# =========================
# Toolchain selection
# =========================
FC   := $(MPIF90)
PROC := mpi

LD := $(FC)

# =========================
# Require GNU Fortran
# =========================
ifeq ($(shell command -v gfortran >/dev/null 2>&1 || echo no),no)
$(error GNU Fortran compiler gfortran not found)
endif

$(info Using GNU Fortran compiler: $(shell gfortran --version | head -n 1))

# Operating system
UNAME_S := $(shell uname -s)

# =========================
# Preprocessor flags
# =========================
CPPFLAGS += -cpp

ifeq ($(PHYSICS),true)
CPPFLAGS += -DPHYSICS
endif

# ZERO-node poison build (src/zero_poison.f90): NaN at the nodes and edges of mask ZERO after every wavelet transform,
# NaN checks at the computed nodes at the end of each step. A check only: make ZERO_POISON=true
ifeq ($(ZERO_POISON),true)
CPPFLAGS += -DZERO_POISON
endif

# Halo poison build (src/comm_mpi.f90, HALO RULES 12): each exchange writes an invalid value at the halo slots that it leaves
# out. A check only: make HALO_POISON=true
ifeq ($(HALO_POISON),true)
CPPFLAGS += -DHALO_POISON
endif

# =========================
# Build flags
# =========================
# FOPT holds the flags that decide the generated code (optimization, checks, traps). The Simple Physics package is
# compiled with the same FOPT (src/physics/Makefile.inc), so the two never differ; FFLAGS adds the warnings.
ifeq ($(DEBUG),asan)

ifeq ($(UNAME_S),Darwin)
$(error DEBUG=asan is not supported on macOS; use DEBUG=check)
endif

# For MPI runs with more than one task:
# export ASAN_OPTIONS=abort_on_error=1:detect_leaks=0
SANFLAGS := -fsanitize=address,undefined -fno-omit-frame-pointer

FOPT := -O0 -g2 \
        -fcheck=all \
        $(SANFLAGS)

FFLAGS += $(FOPT) \
          -Wall \
          -Wextra \
          -Wno-unused-dummy-argument \
          -Wline-truncation \
          -Wtrampolines

LDFLAGS += $(SANFLAGS) -Wl,-undefined,error

else ifeq ($(DEBUG),check)

FOPT := -O0 -g \
        -fcheck=all \
        -finit-real=snan \
        -finit-integer=-999999 \
        -finit-logical=true \
        -ffpe-trap=invalid,zero,overflow \
        -ftrapping-math \
        -fbacktrace

FFLAGS += $(FOPT) \
          -Wall \
          -Wextra \
          -Wno-unused-dummy-argument \
          -Wline-truncation \
          -Wimplicit-interface \
          -Wtrampolines \
          -Werror \
          -fmax-errors=10

else ifeq ($(DEBUG),false)

FOPT := -O2 -g \
        -fbacktrace \
        -march=native \
        -ffp-contract=off \
        -flto=auto

FFLAGS += $(FOPT) \
          -Wall \
          -Wextra \
          -Wline-truncation \
          -Wno-unused-dummy-argument \
          -Wtrampolines

# -ffp-contract=off stops the compiler from fusing multiplies and adds.
# Without it, results depend on inlining and loop structure, so builds of
# equivalent source are not byte-identical.

# Link-time optimization lets the compiler inline the index helpers in
# domain.f90 into callers in other files. The link step repeats the
# optimization flags because code generation happens there.
LDFLAGS += -flto=auto -O2 -march=native -ffp-contract=off

else

$(error Unknown DEBUG='$(DEBUG)'; use false, asan, or check)

endif

# Force a non-executable stack on Linux. gfortran (13) passes an internal procedure through a trampoline on the stack
# at -O0, which then faults: pass module procedures instead. Every build warns about trampolines (check: error)
ifeq ($(UNAME_S),Linux)
LDFLAGS += -Wl,-z,noexecstack
endif

# Fortran module output and search directory
FFLAGS += -J$(MODDIR) -I$(MODDIR)

# =========================
# NetCDF
# =========================
NF_CONFIG ?= nf-config
NC_CONFIG ?= nc-config

ifeq ($(shell command -v $(NF_CONFIG) >/dev/null 2>&1 || echo no),no)
$(error nf-config not found; load or install NetCDF-Fortran)
endif

ifeq ($(shell command -v $(NC_CONFIG) >/dev/null 2>&1 || echo no),no)
$(error nc-config not found; load or install NetCDF-C)
endif

# Compilation and module include flags
FFLAGS += $(shell $(NF_CONFIG) --fflags)

# nf-config --flibs supplies the libraries in the correct order:
#     -lnetcdff -lnetcdf
#
# On Homebrew, it may omit the separate NetCDF-C -L directory.
NETCDF_LIBS     := $(shell $(NF_CONFIG) --flibs)
NETCDF_C_LIBDIR := $(shell $(NC_CONFIG) --libdir)

# Extract any -L directories supplied by nf-config
NETCDF_F_LIBDIRS := \
	$(sort $(patsubst -L%,%,$(filter -L%,$(NETCDF_LIBS))))

# Add the NetCDF-C search directory without adding -lnetcdf again
LDFLAGS += -L$(NETCDF_C_LIBDIR)

# Runtime search paths
LDFLAGS += $(foreach d,$(NETCDF_F_LIBDIRS),-Wl,-rpath,$(d))
LDFLAGS += -Wl,-rpath,$(NETCDF_C_LIBDIR)

# =========================
# Machine/platform tweaks
# =========================
ifeq ($(UNAME_S),Darwin)

MACHINE := mac

# Homebrew LAPACK
LDFLAGS += -L/opt/homebrew/opt/lapack/lib

else

MACHINE := $(shell scontrol show config 2>/dev/null | \
	awk -F= '/^ClusterName/ { \
		sub(/^[[:space:]]+/,"",$$2); \
		sub(/[[:space:]]+$$/,"",$$2); \
		print tolower($$2); \
		exit \
	}')

$(info Machine: $(MACHINE))

# Alliance Canada systems
ifeq ($(MACHINE),$(filter $(MACHINE),fir nibi trillium narval))
LAPACK := -lflexiblas
endif

# bbcluster2
ifeq ($(MACHINE),bbcluster2)

# spack 1.2 modules: OpenBLAS (contains BLAS and LAPACK). spack 0.23 modules: netlib-lapack
ifdef OPENBLAS_ROOT
LAPACK   := -lopenblas
LDFLAGS  += -L$(OPENBLAS_ROOT)/lib -Wl,-rpath,$(OPENBLAS_ROOT)/lib
else ifdef NETLIB_LAPACK_ROOT
CPPFLAGS += -I$(NETLIB_LAPACK_ROOT)/include
LDFLAGS  += -L$(NETLIB_LAPACK_ROOT)/lib64
endif

endif
endif

# Libraries added exactly once
LDLIBS += $(LAPACK)
LDLIBS += $(NETCDF_LIBS)
LDLIBS += -lz             # zlib: compression of the VTK export (io_vtk_mod)

# ==================================================
# Optional SHTOOLS/FFTW for spherical_harmonics
# ==================================================
ifeq ($(TEST_CASE),spherical_harmonics)

ifeq ($(MACHINE),mac)

CPPFLAGS += -I/opt/homebrew/include
LDFLAGS  += -L/opt/homebrew/lib

else ifeq ($(MACHINE),bbcluster2)

CPPFLAGS += -I$(SHTOOLS_ROOT)/include

LDFLAGS += -L$(SHTOOLS_ROOT)/lib \
           -Wl,-rpath,$(SHTOOLS_ROOT)/lib \
           -L$(FFTW_ROOT)/lib \
           -Wl,-rpath,$(FFTW_ROOT)/lib

else

CPPFLAGS += -I/usr/local/include
LDFLAGS  += -L/usr/local/lib

endif

LDLIBS += -lSHTOOLS -lfftw3 -lm
FOPT   += -fPIC

endif

# =========================
# Sources and objects
# =========================
# File names are lower case with the extension .f90, except the names the user chooses (PARAM, TEST_CASE); a file x.f90
# holds the module x_mod or x. Every source is preprocessed (-cpp); preprocessor macros are upper case.
SRC = kind.f90 \
      $(PARAM).f90 \
      shared.f90 \
      coord_arithmetic.f90 \
      calendar.f90 \
      geom.f90 \
      patch.f90 \
      dyn_array.f90 \
      arch.f90 \
      spline.f90 \
      domain.f90 \
      domain_ops.f90 \
      init.f90 \
      comm.f90 \
      comm_mpi.f90 \
      computed_runs.f90 \
      zero_poison.f90 \
      utils.f90 \
      integrate.f90 \
      diagnostics.f90 \
      projection.f90 \
      equation_of_state.f90 \
      wavelet.f90 \
      lnorms.f90 \
      mask.f90 \
      velo_projection.f90 \
      refine_patch.f90 \
      coarse_grid.f90 \
      root_startup.f90 \
      ops.f90 \
      flux_restriction.f90 \
      horiz_diffusion.f90 \
      multi_level.f90 \
      adapt.f90 \
      lin_solve.f90 \
      barotropic_2d.f90 \
      time_integr.f90 \
      save_index.f90 \
      checkpoint.f90 \
      NCAR_topo.f90 \
      vert_diffusion.f90 \
      io_vtk.f90 \
      remap.f90 \
      std_atm_profile.f90 \
      sso.f90 \
      sso_statistics.f90 \
      topo_grid_descriptor.f90

# =========================
# Optional physics package
# =========================
ifeq ($(PHYSICS),true)

include $(SRC_DIR)/physics/Makefile.inc

endif

CORE_OBJ    := $(addprefix $(BUILD_DIR)/,$(SRC:.f90=.o))
PHYS_IF_OBJ := $(addprefix $(BUILD_DIR)/,$(PHYS_IF_SRC:.f90=.o))
MAIN_OBJ    := $(BUILD_DIR)/main.o
TESTMOD_OBJ := $(BUILD_DIR)/test_case_module.o
TEST_OBJ    := $(BUILD_DIR)/test.o

# The test case's two sources are compiled from its directory: test/<TEST_CASE> for a maintained case, otherwise
# test/archive/<TEST_CASE> (unmaintained cases)
TEST_DIR    := $(if $(wildcard test/$(TEST_CASE)/$(TEST_CASE).f90),test/$(TEST_CASE),test/archive/$(TEST_CASE))
TESTMOD_SRC := $(TEST_DIR)/test_case_module.f90
TEST_SRC    := $(TEST_DIR)/$(TEST_CASE).f90

# Link order
OBJ := $(CORE_OBJ) $(PHYS_IF_OBJ) $(MAIN_OBJ) $(TESTMOD_OBJ) $(TEST_OBJ)

# =========================
# Main target
# =========================
# The executable is linked in the build directory and copied to bin when it differs from the one there (bin holds the
# executable of the configuration built last).
EXE       := $(PREFIX)/$(BIN_DIR)/$(TEST_CASE)
BUILD_EXE := $(BUILD_DIR)/$(TEST_CASE)

.DEFAULT_GOAL := all

.PHONY: all clean phys_package topography dirs FORCE

all: $(BUILD_EXE) | dirs
	@cmp -s $(BUILD_EXE) $(EXE) || cp -p $(BUILD_EXE) $(EXE)

FORCE:

# =========================
# Directory targets
# =========================
dirs: $(BUILD_DIR) $(PREFIX)/$(BIN_DIR) $(MODDIR)

$(BUILD_DIR):
	mkdir -p $@

$(PREFIX)/$(BIN_DIR):
	mkdir -p $@

$(MODDIR): | $(BUILD_DIR)
	mkdir -p $@

# =========================
# Configuration stamp
# =========================
# Rewritten only when its text changes; every object and the executable depend on it.
CONFIG := $(shell command -v $(FC)) | $(shell $(FC) --version | head -n 1) | TEST_CASE=$(TEST_CASE) PARAM=$(PARAM) | \
          $(CPPFLAGS) | $(FFLAGS) | $(PHYS_FC) | $(LDFLAGS) | $(LDLIBS)

$(STAMP): FORCE | $(BUILD_DIR)
	@if [ "$$(cat $@ 2>/dev/null)" != '$(CONFIG)' ]; then echo '$(CONFIG)' > $@; fi

# =========================
# Link
# =========================
$(BUILD_EXE): $(OBJ) $(PHYS_OBJ) $(STAMP) | dirs
	$(LD) $(LDFLAGS) -o $@ $(OBJ) $(LDLIBS)

# =========================
# Compile
# =========================
COMPILE = $(FC) $(CPPFLAGS) $(FFLAGS) -c $< -o $@

$(CORE_OBJ) $(MAIN_OBJ): $(BUILD_DIR)/%.o: $(SRC_DIR)/%.f90 $(STAMP) | dirs
	$(COMPILE)

$(PHYS_IF_OBJ): $(BUILD_DIR)/%.o: $(SRC_DIR)/physics/%.f90 $(STAMP) | dirs
	$(COMPILE)

$(TESTMOD_OBJ): $(TESTMOD_SRC) $(STAMP) | dirs
	$(COMPILE)

$(TEST_OBJ): $(TEST_SRC) $(STAMP) | dirs
	$(COMPILE)

# =========================
# Module dependencies
# =========================
# tools/fdeps.awk reads the module, use and include lines of every source and writes, for each object, the objects of
# the modules it uses and the files it includes. The file is made again when a source or an included file changes, so
# an edit recompiles exactly what depends on it and "make -j" compiles in a correct order. It is also made again when
# the Makefile changes (a source added to or removed from the lists).
DEPS  := $(BUILD_DIR)/deps.mk
PAIRS := $(foreach o,$(CORE_OBJ) $(MAIN_OBJ),"$(o) $(patsubst $(BUILD_DIR)/%.o,$(SRC_DIR)/%.f90,$(o))") \
         $(foreach o,$(PHYS_IF_OBJ),"$(o) $(patsubst $(BUILD_DIR)/%.o,$(SRC_DIR)/physics/%.f90,$(o))") \
         $(foreach o,$(PHYS_OBJ),"$(o) $(patsubst $(PHYS_BUILD)/%.o,$(PHYS_SRC_DIR)/%.f90,$(o))") \
         "$(TESTMOD_OBJ) $(TESTMOD_SRC)" "$(TEST_OBJ) $(TEST_SRC)"
ALL_SRC := $(patsubst $(BUILD_DIR)/%.o,$(SRC_DIR)/%.f90,$(CORE_OBJ) $(MAIN_OBJ)) \
           $(patsubst $(BUILD_DIR)/%.o,$(SRC_DIR)/physics/%.f90,$(PHYS_IF_OBJ)) \
           $(patsubst $(PHYS_BUILD)/%.o,$(PHYS_SRC_DIR)/%.f90,$(PHYS_OBJ)) $(TESTMOD_SRC) $(TEST_SRC)

$(DEPS): $(ALL_SRC) tools/fdeps.awk Makefile $(SRC_DIR)/physics/Makefile.inc $(STAMP) | dirs
	@printf '%s\n' $(PAIRS) | awk -f tools/fdeps.awk > $@.tmp && mv $@.tmp $@

ifeq ($(filter clean,$(MAKECMDGOALS)),)
include $(DEPS)
$(DEPS): $(DEPS_INCLUDES)
endif

# =========================
# Optional helper targets
# =========================
# Removes the build directories of every configuration (never needed for a correct build: it frees the space)
clean:
	$(RM) -r $(BUILD_ROOT)
