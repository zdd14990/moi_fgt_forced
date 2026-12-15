# Cross-platform GNU Makefile for moi_fgt_forced (macOS, Windows, Linux)

ifeq ($(OS),Windows_NT)
  EXE := .exe
  LDFLAGS_PLATFORM := -Wl,--stack,67108864
  MOI_TOOLCHAIN ?= C:/msys64/ucrt64/bin
  ifneq ($(findstring ;,$(PATH)),)
    SHELL := cmd.exe
    ifneq ($(wildcard $(MOI_TOOLCHAIN)/gfortran.exe),)
      export PATH := $(subst /,\,$(MOI_TOOLCHAIN));$(PATH)
    endif
    MKDIR_P = if not exist "$(subst /,\,$(1))" mkdir "$(subst /,\,$(1))"
    RM_RF   = if exist "$(subst /,\,$(1))" rmdir /s /q "$(subst /,\,$(1))"
    RM_F    = if exist "$(subst /,\,$(1))" del /f /q "$(subst /,\,$(1))"
    RUN_EXE = "$(subst /,\,$(1))"
  else
    ifneq ($(wildcard $(MOI_TOOLCHAIN)/gfortran.exe),)
      export PATH := $(MOI_TOOLCHAIN):$(PATH)
    endif
    MKDIR_P = mkdir -p "$(1)"
    RM_RF   = rm -rf "$(1)"
    RM_F    = rm -f "$(1)"
    RUN_EXE = ./$(1)
  endif
else
  UNAME_S := $(shell uname -s)
  EXE :=
  MKDIR_P = mkdir -p "$(1)"
  RM_RF   = rm -rf "$(1)"
  RM_F    = rm -f "$(1)"
  RUN_EXE = ./$(1)
  ifeq ($(UNAME_S),Darwin)
    LDFLAGS_PLATFORM := -Wl,-stack_size,0x2000000
    ifeq ($(shell command -v gfortran 2>/dev/null),)
      ifneq ($(wildcard /opt/homebrew/bin/gfortran),)
        export PATH := /opt/homebrew/bin:$(PATH)
      else
        ifneq ($(wildcard /usr/local/bin/gfortran),)
          export PATH := /usr/local/bin:$(PATH)
        endif
      endif
    endif
  else
    LDFLAGS_PLATFORM :=
  endif
endif

ifeq ($(origin FC),default)
  FC := gfortran
endif
ifeq ($(FC),f77)
  FC := gfortran
endif
ifeq ($(origin AR),default)
  AR := ar
endif

BUILD_DIR := build
OBJ_DIR   := $(BUILD_DIR)/obj
CHK_DIR   := $(BUILD_DIR)/obj_check

WARN_FLAGS   := -std=f2018 -Wall -Wextra -Wno-unused-dummy-argument
FFLAGS_F77   := -O2 -std=legacy -fallow-argument-mismatch -w -ffixed-line-length-none
FFLAGS_PLAT  := -O2
FFLAGS_OP    := -O2 $(WARN_FLAGS) -fcheck=bounds -fbacktrace
FFLAGS_OPT   := -O2 $(WARN_FLAGS)
FFLAGS_CHECK := -O0 -g $(WARN_FLAGS) -fcheck=all -fbacktrace
LDFLAGS      := $(LDFLAGS_PLATFORM)

FGT_BFGT_SRCS := \
	vendor/fgt/src/bfgt/bfgt_local.f \
	vendor/fgt/src/bfgt/bfgt_pwrouts.f \
	vendor/fgt/src/bfgt/bfgt_volrouts.f \
	vendor/fgt/src/bfgt/boxfgt.f \
	vendor/fgt/src/bfgt/boxfgt_target.f

FGT_COMMON_SRCS := \
	vendor/fgt/src/common/besseljs3d.f \
	vendor/fgt/src/common/chebexps.f \
	vendor/fgt/src/common/cumsum.f \
	vendor/fgt/src/common/fgtterms.f \
	vendor/fgt/src/common/fmmcommon2d.f \
	vendor/fgt/src/common/lapack_f77.f \
	vendor/fgt/src/common/legeexps.f \
	vendor/fgt/src/common/polytens.f \
	vendor/fgt/src/common/prini_new.f \
	vendor/fgt/src/common/pts_tree_nd.f \
	vendor/fgt/src/common/tensor_prod_routs_nd.f \
	vendor/fgt/src/common/tree_data_routs_nd.f \
	vendor/fgt/src/common/tree_routs_nd.f \
	vendor/fgt/src/common/tree_vol_coeffs_nd.f \
	vendor/fgt/src/common/voltab2d.f \
	vendor/fgt/src/common/voltab3d.f

PLAT_SRCS := \
	vendor/platform/blas_bridge.f90 \
	vendor/platform/moi_trace.f90

VENDOR_OBJS := \
	$(patsubst vendor/fgt/src/bfgt/%.f,$(OBJ_DIR)/%.o,$(FGT_BFGT_SRCS)) \
	$(patsubst vendor/fgt/src/common/%.f,$(OBJ_DIR)/%.o,$(FGT_COMMON_SRCS)) \
	$(patsubst vendor/platform/%.f90,$(OBJ_DIR)/%.o,$(PLAT_SRCS))

OP_OBJS := \
	$(OBJ_DIR)/moi_cheb.o \
	$(OBJ_DIR)/moi_tree.o \
	$(OBJ_DIR)/moi_map.o \
	$(OBJ_DIR)/moi_heat.o \
	$(OBJ_DIR)/moi_adaptive.o \
	$(OBJ_DIR)/moi_native.o

FORCED_OBJS := \
	$(OBJ_DIR)/forced_tree_ops.o \
	$(OBJ_DIR)/forced_wall_bl.o \
	$(OBJ_DIR)/forced_heat_solver.o

OP_CHK_OBJS     := $(patsubst $(OBJ_DIR)/%.o,$(CHK_DIR)/%.o,$(OP_OBJS))
FORCED_CHK_OBJS := $(patsubst $(OBJ_DIR)/%.o,$(CHK_DIR)/%.o,$(FORCED_OBJS))

LIB_HEAT   := $(BUILD_DIR)/libmoi_heat.a
LIB_FORCED := $(BUILD_DIR)/libmoi_forced.a
EXE_OPT    := $(BUILD_DIR)/forced_driver$(EXE)
EXE_CHK    := $(BUILD_DIR)/forced_check$(EXE)
EXE_GUARD  := $(BUILD_DIR)/forced_ops_guards$(EXE)

.PHONY: all libs test check clean help

all: $(LIB_HEAT) $(LIB_FORCED) $(EXE_OPT)

libs: $(LIB_HEAT) $(LIB_FORCED)

$(BUILD_DIR):
	@$(call MKDIR_P,$@)

$(OBJ_DIR): | $(BUILD_DIR)
	@$(call MKDIR_P,$@)

$(CHK_DIR): | $(BUILD_DIR)
	@$(call MKDIR_P,$@)

# Vendor FGT & self-contained reference BLAS/LAPACK objects
$(OBJ_DIR)/%.o: vendor/fgt/src/bfgt/%.f | $(OBJ_DIR)
	$(FC) $(FFLAGS_F77) -c $< -o $@

$(OBJ_DIR)/%.o: vendor/fgt/src/common/%.f | $(OBJ_DIR)
	$(FC) $(FFLAGS_F77) -c $< -o $@

$(OBJ_DIR)/%.o: vendor/platform/%.f90 | $(OBJ_DIR)
	$(FC) $(FFLAGS_PLAT) -J$(OBJ_DIR) -c $< -o $@

# Vendored MOI-FGT operator modules (explicit DAG for parallel make -j)
$(OBJ_DIR)/%.o: vendor/moi_fgt/%.f90 | $(OBJ_DIR)
	$(FC) $(FFLAGS_OP) -I$(OBJ_DIR) -J$(OBJ_DIR) -c $< -o $@

$(OBJ_DIR)/moi_tree.o:     $(OBJ_DIR)/moi_cheb.o
$(OBJ_DIR)/moi_map.o:      $(OBJ_DIR)/moi_cheb.o $(OBJ_DIR)/moi_tree.o
$(OBJ_DIR)/moi_heat.o:     $(OBJ_DIR)/moi_cheb.o $(OBJ_DIR)/moi_tree.o $(OBJ_DIR)/moi_map.o
$(OBJ_DIR)/moi_adaptive.o: $(OBJ_DIR)/moi_tree.o $(OBJ_DIR)/moi_map.o $(OBJ_DIR)/moi_heat.o
$(OBJ_DIR)/moi_native.o:   $(OBJ_DIR)/moi_heat.o $(OBJ_DIR)/moi_adaptive.o

# Forced heat solver modules (explicit DAG for parallel make -j)
$(OBJ_DIR)/%.o: src/%.f90 | $(OBJ_DIR)
	$(FC) $(FFLAGS_OPT) -I$(OBJ_DIR) -J$(OBJ_DIR) -c $< -o $@

$(OBJ_DIR)/forced_tree_ops.o:    $(OBJ_DIR)/moi_cheb.o $(OBJ_DIR)/moi_tree.o
$(OBJ_DIR)/forced_wall_bl.o:     $(OBJ_DIR)/moi_cheb.o $(OBJ_DIR)/moi_tree.o $(OBJ_DIR)/forced_tree_ops.o
$(OBJ_DIR)/forced_heat_solver.o: $(OBJ_DIR)/moi_cheb.o $(OBJ_DIR)/moi_tree.o $(OBJ_DIR)/moi_adaptive.o $(OBJ_DIR)/forced_tree_ops.o $(OBJ_DIR)/forced_wall_bl.o

# Static libraries & optimized driver
$(LIB_HEAT): $(OP_OBJS) $(VENDOR_OBJS) | $(BUILD_DIR)
	@$(call RM_F,$@)
	$(AR) rcs $@ $(OP_OBJS) $(VENDOR_OBJS)

$(LIB_FORCED): $(FORCED_OBJS) | $(BUILD_DIR)
	@$(call RM_F,$@)
	$(AR) rcs $@ $(FORCED_OBJS)

$(EXE_OPT): tests/forced_driver.f90 $(LIB_FORCED) $(LIB_HEAT)
	$(FC) $(FFLAGS_OPT) -I$(OBJ_DIR) $< $(LIB_FORCED) $(LIB_HEAT) $(LDFLAGS) -o $@

# Strict runtime-checked (-O0 -g -fcheck=all) build
$(CHK_DIR)/%.o: vendor/moi_fgt/%.f90 | $(CHK_DIR)
	$(FC) $(FFLAGS_CHECK) -I$(CHK_DIR) -J$(CHK_DIR) -c $< -o $@

$(CHK_DIR)/moi_tree.o:     $(CHK_DIR)/moi_cheb.o
$(CHK_DIR)/moi_map.o:      $(CHK_DIR)/moi_cheb.o $(CHK_DIR)/moi_tree.o
$(CHK_DIR)/moi_heat.o:     $(CHK_DIR)/moi_cheb.o $(CHK_DIR)/moi_tree.o $(CHK_DIR)/moi_map.o
$(CHK_DIR)/moi_adaptive.o: $(CHK_DIR)/moi_tree.o $(CHK_DIR)/moi_map.o $(CHK_DIR)/moi_heat.o
$(CHK_DIR)/moi_native.o:   $(CHK_DIR)/moi_heat.o $(CHK_DIR)/moi_adaptive.o

$(CHK_DIR)/%.o: src/%.f90 | $(CHK_DIR)
	$(FC) $(FFLAGS_CHECK) -I$(CHK_DIR) -J$(CHK_DIR) -c $< -o $@

$(CHK_DIR)/forced_tree_ops.o:    $(CHK_DIR)/moi_cheb.o $(CHK_DIR)/moi_tree.o
$(CHK_DIR)/forced_wall_bl.o:     $(CHK_DIR)/moi_cheb.o $(CHK_DIR)/moi_tree.o $(CHK_DIR)/forced_tree_ops.o
$(CHK_DIR)/forced_heat_solver.o: $(CHK_DIR)/moi_cheb.o $(CHK_DIR)/moi_tree.o $(CHK_DIR)/moi_adaptive.o $(CHK_DIR)/forced_tree_ops.o $(CHK_DIR)/forced_wall_bl.o

$(EXE_CHK): tests/forced_driver.f90 $(FORCED_CHK_OBJS) $(OP_CHK_OBJS) $(VENDOR_OBJS)
	$(FC) $(FFLAGS_CHECK) -I$(CHK_DIR) $< $(FORCED_CHK_OBJS) $(OP_CHK_OBJS) $(VENDOR_OBJS) $(LDFLAGS) -o $@

test: all
	$(call RUN_EXE,$(EXE_OPT)) selftest

$(EXE_GUARD): tests/forced_ops_guards.f90 $(FORCED_CHK_OBJS) $(OP_CHK_OBJS) $(VENDOR_OBJS)
	$(FC) $(FFLAGS_CHECK) -I$(CHK_DIR) $< $(FORCED_CHK_OBJS) $(OP_CHK_OBJS) $(VENDOR_OBJS) $(LDFLAGS) -o $@

check: $(EXE_CHK) $(EXE_GUARD)
	$(call RUN_EXE,$(EXE_GUARD))
	$(call RUN_EXE,$(EXE_CHK)) selftest

clean:
	@$(call RM_RF,$(BUILD_DIR))

help:
	@echo Targets:
	@echo   make          - Build static libraries (libmoi_heat.a, libmoi_forced.a) and forced_driver
	@echo   make test     - Run quad-precision math, L=18 conditioning, audit, and exactness self-tests
	@echo   make check    - Build and run strict -O0 -g -fcheck=all self-test verification
	@echo   make clean    - Remove build/ directory
	@echo Variables: FC=gfortran AR=ar MOI_TOOLCHAIN=C:/msys64/ucrt64/bin
