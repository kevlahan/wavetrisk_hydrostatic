# Physics for the atmosphere: included by the top Makefile when PHYSICS = true.
#
# Two sets of sources:
#   src/physics/*.f90                 the interface to WAVETRISK and the Held-Suarez model, compiled with the model's flags
#   src/physics/simple_physics/*.F90  the Simple Physics package (dry physics of Hourdin 1992, from DYNAMICO's phyparam),
#                                     compiled apart (objects $(PHYS_OBJ)) because it is written in default real

SRC += init_physics_module.f90 physics_simple.f90 physics_Held_Suarez.f90
vpath %.f90 $(SRC_DIR)/physics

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

PHYS_FC := $(MPIF90) $(PHYS_F90FLAGS) $(PHYS_REAL8)

# Modules in an order that compiles (each after the modules it uses)
PHYS_NAMES := phys_const callkeys comgeomfi planet logging read_param_mod astronomy solar soil_mod turbulence \
              convection radiative_sw radiative_lw radiative_mod phyparam_mod iniphyparam_mod single_column_mod

PHYS_OBJ := $(addprefix $(PHYS_BUILD)/,$(addsuffix .o,$(PHYS_NAMES)))

CPPFLAGS += -I$(PHYS_BUILD)

# Linked as objects: no library is needed
LDLIBS   += $(PHYS_OBJ)
$(PREFIX)/$(BIN_DIR)/$(TEST_CASE): $(PHYS_OBJ)

phys_package: $(PHYS_OBJ)

$(PHYS_BUILD): | $(BUILD_DIR)
	mkdir -p $@

# made with the other build directories, before any compilation (it is on the module search path of every source)
dirs: $(PHYS_BUILD)

# The package is rebuilt when its compiler or flags change: the stamp file is rewritten only then.
PHYS_STAMP := $(PHYS_BUILD)/.f90flags

$(PHYS_STAMP): FORCE | $(PHYS_BUILD)
	@if [ "$$(cat $@ 2>/dev/null)" != "$(PHYS_FC)" ]; then echo "$(PHYS_FC)" > $@; fi

FORCE:

$(PHYS_BUILD)/%.o: $(PHYS_SRC_DIR)/%.F90 $(PHYS_STAMP)
	$(PHYS_FC) -J$(PHYS_BUILD) -c $< -o $@

# Modules used by each module of the package (use statements and use_logging.h)
P := $(PHYS_BUILD)
$(P)/read_param_mod.o:    $(P)/logging.o $(PHYS_SRC_DIR)/use_logging.h
$(P)/solar.o:             $(P)/phys_const.o
$(P)/turbulence.o:        $(P)/phys_const.o
$(P)/radiative_sw.o:      $(P)/phys_const.o
$(P)/radiative_lw.o:      $(P)/phys_const.o
$(P)/radiative_mod.o:     $(P)/comgeomfi.o $(P)/callkeys.o $(P)/phys_const.o $(P)/planet.o $(P)/astronomy.o $(P)/solar.o \
                          $(P)/soil_mod.o $(P)/radiative_sw.o $(P)/radiative_lw.o
$(P)/phyparam_mod.o:      $(P)/callkeys.o $(P)/comgeomfi.o $(P)/phys_const.o $(P)/soil_mod.o $(P)/turbulence.o \
                          $(P)/convection.o $(P)/radiative_mod.o $(P)/astronomy.o
$(P)/iniphyparam_mod.o:   $(P)/logging.o $(PHYS_SRC_DIR)/use_logging.h $(P)/read_param_mod.o $(P)/phys_const.o \
                          $(P)/astronomy.o $(P)/planet.o $(P)/turbulence.o $(P)/soil_mod.o $(P)/callkeys.o $(P)/comgeomfi.o
$(P)/single_column_mod.o: $(P)/comgeomfi.o $(P)/callkeys.o $(P)/phyparam_mod.o $(P)/soil_mod.o

# The model's sources that use modules of the package
$(BUILD_DIR)/init_physics_module.o $(BUILD_DIR)/physics_simple.o $(BUILD_DIR)/main.o: $(PHYS_OBJ)
