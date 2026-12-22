# Physics for the atmosphere: included by the top Makefile when PHYSICS = true.
#
# Two sets of sources:
#   src/physics/*.f90                 the interface to WAVETRISK and the Held-Suarez model, compiled with the model's flags
#   src/physics/simple_physics/*.f90  the Simple Physics package (dry physics of Hourdin 1992, from DYNAMICO's phyparam),
#                                     compiled apart (objects $(PHYS_OBJ)) because it is written in default real
# The modules each source uses are found by tools/fdeps.awk (top Makefile).

PHYS_IF_SRC := init_physics.f90 physics_simple.f90 physics_held_suarez.f90

# ---------------------------------------------------------------------------
# Simple Physics package
# ---------------------------------------------------------------------------
PHYS_SRC_DIR := $(SRC_DIR)/physics/simple_physics
PHYS_BUILD   := $(BUILD_DIR)/simple_physics

# The code-generation flags of the model (FOPT in the top Makefile: optimization, and the checks and traps of the debug
# builds), without its warnings and without link-time optimization: with -flto=auto the results of Simple Physics are
# not byte-identical to those of the package compiled on its own.
PHYS_F90FLAGS ?= -std=f2003 $(filter-out -flto=auto,$(FOPT))

# The package is written in default real: compile it in double precision, the precision of the model
# (physics_simple.f90 passes real(dp)). Kept apart from PHYS_F90FLAGS so that it is always set.
PHYS_REAL8 := -fdefault-real-8 -fdefault-double-8

PHYS_FC := $(MPIF90) -cpp $(PHYS_F90FLAGS) $(PHYS_REAL8)

# Modules of the package, in link order
PHYS_NAMES := phys_const callkeys comgeomfi planet logging read_param_mod astronomy solar soil_mod turbulence \
              convection radiative_sw radiative_lw radiative_mod phyparam_mod iniphyparam_mod single_column_mod

PHYS_OBJ := $(addprefix $(PHYS_BUILD)/,$(addsuffix .o,$(PHYS_NAMES)))

CPPFLAGS += -I$(PHYS_BUILD)

# Linked as objects: no library is needed
LDLIBS   += $(PHYS_OBJ)

phys_package: $(PHYS_OBJ)

$(PHYS_BUILD): | $(BUILD_DIR)
	mkdir -p $@

# made with the other build directories, before any compilation (it is on the module search path of every source)
dirs: $(PHYS_BUILD)

$(PHYS_OBJ): $(PHYS_BUILD)/%.o: $(PHYS_SRC_DIR)/%.f90 $(STAMP) | dirs
	$(PHYS_FC) -J$(PHYS_BUILD) -c $< -o $@
