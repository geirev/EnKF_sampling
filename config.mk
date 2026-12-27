# Shared build options for EnKF_sampling and its example/test programs.
.DEFAULT_GOAL := all
COMPILER ?= gnu
PRECISION ?= double
DEBUG ?= 0
SHOW_OPTIONS ?= 1

# Optional LBM-style compiler switch. Default: GNU Fortran.
ifdef GFORTRAN
ifeq ($(GFORTRAN),1)
  COMPILER := gnu
else ifeq ($(GFORTRAN),0)
  COMPILER := nvhpc
else
  $(error GFORTRAN must be 0 or 1)
endif
endif

ifeq ($(COMPILER),gnu)
  ifeq ($(origin FC),default)
    FC := gfortran
  endif
  OPT_FLAGS := -O2 -g
  DEBUG_FLAGS := -O0 -g -Wall -Wextra -fcheck=all -ffpe-trap=invalid,zero,overflow
  ifeq ($(PRECISION),double)
    REALFLAGS := -fdefault-real-8 -fdefault-double-8
  endif
else ifeq ($(COMPILER),nvhpc)
  ifeq ($(origin FC),default)
    FC := nvfortran
  endif
  OPT_FLAGS := -O2 -g -Mpreprocess -Mcache_align -Mlarge_arrays
  DEBUG_FLAGS := -O0 -g -Mpreprocess -Mlarge_arrays -Mbounds -traceback -Ktrap=divz,inv,ovf
  ifeq ($(PRECISION),double)
    REALFLAGS := -r8
  endif
else
  $(error COMPILER must be gnu or nvhpc)
endif
CF90 ?= $(FC)
AR ?= ar

ifeq ($(DEBUG),0)
  FFLAGS ?= $(OPT_FLAGS)
else ifeq ($(DEBUG),1)
  FFLAGS ?= $(DEBUG_FLAGS)
else
  $(error DEBUG must be 0 or 1)
endif

ifeq ($(PRECISION),double)
  BUILD ?= ../build
  FFTW_LIBS ?= -lfftw3
else ifeq ($(PRECISION),single)
  BUILD ?= ../build/single
  PRECISION_CPPFLAGS := -DSINGLE_PRECISION
  FFTW_LIBS ?= -lfftw3f
else
  $(error PRECISION must be double or single)
endif
# Match the historical convention: relative BUILD paths refer to lib/test,
# even when make is run from the repository root.
build_base := $(if $(filter root,$(BUILD_KIND)),lib,.)
builddir := $(abspath $(if $(filter /%,$(BUILD)),$(BUILD),$(build_base)/$(BUILD)))
BINDIR ?= $(HOME)/bin

# Both compilers preprocess uppercase .F90 sources directly.
DEFINES = $(CPPFLAGS) $(CPPARCH) $(CPPMODEL) $(PRECISION_CPPFLAGS)
COMPILE_FLAGS = $(FFLAGS) $(REALFLAGS) $(DEFINES) $(F90FLG)
LINK_FLAGS = $(FFLAGS) $(REALFLAGS) $(F90FLG) $(LDFLAGS)

.PHONY: help options FORCE
help:
	@printf '%s\n' '' 'EnKF_sampling compilation options ($(BUILD_KIND))' \
	    '==================================================' \
	    'Usage: make -j8 [OPTION=value ...]' '' \
	    '  COMPILER=gnu       GNU Fortran (default)' \
	    '  COMPILER=nvhpc     NVIDIA HPC Fortran' \
	    '  GFORTRAN=1 or 0    Select GNU or NVIDIA, as in LBM' \
	    '  PRECISION=double   Double precision (default, FFTW3)' \
	    '  PRECISION=single   Single precision (FFTW3f)' \
	    '  DEBUG=0            Optimized build (default)' \
	    '  DEBUG=1            Bounds and floating-point checks' \
	    '  BUILD=PATH         Build directory (default: ../build or ../build/single)' \
	    '  FC=PATH or CF90=PATH   Override the compiler executable' \
	    '  FFLAGS="..."       Override compiler flags (precision flags added separately)' \
	    '  CPPFLAGS="-DNAME"  Preprocessor definitions' \
	    '  F90FLG="..."       Additional Fortran flags' \
	    '  FFTW_LIBS="..."    Override FFTW link libraries' \
	    '  LDFLAGS="..."      Additional linker flags' \
	    '  BINDIR=PATH        Installation directory (default: HOME/bin)' \
	    '  SHOW_OPTIONS=0     Suppress this menu on ordinary builds' \
	    '  make help         Show this menu without building' \
	    '  make check        Run the regression tests' \
	    '  make clean        Remove compiled files for this component' \
	    '  make new          Regenerate source.files and depends.file' ''
	@if [ "$(BUILD_KIND)" = root ] || [ "$(BUILD_KIND)" = test ]; then \
	    printf '%s\n' '  make install      Install the sampling example' \
	        '  make benchmark    Run the 2D sampling benchmark' ''; \
	fi
	@printf '%s\n' 'Selected compilation settings:' \
	    '  COMPILER  = $(COMPILER)' '  CF90      = $(CF90)' \
	    '  PRECISION = $(PRECISION)' '  DEBUG     = $(DEBUG)' \
	    '  BUILD     = $(builddir)' '  FFLAGS    = $(FFLAGS)' \
	    '  REALFLAGS = $(REALFLAGS)' '  CPPFLAGS  = $(strip $(DEFINES))' \
	    '  F90FLG    = $(F90FLG)' '  FFTW_LIBS = $(FFTW_LIBS)' ''

ifeq ($(SHOW_OPTIONS),1)
options: help
endif

$(builddir):
	@mkdir -p "$@"

# Shared parameters for recursive builds. Absolute BUILD and one options menu.
SUBMAKE_FLAGS = BUILD="$(builddir)" COMPILER="$(COMPILER)" PRECISION="$(PRECISION)" \
    CF90="$(CF90)" DEBUG="$(DEBUG)" FFLAGS="$(FFLAGS)" CPPFLAGS="$(CPPFLAGS)" \
    CPPARCH="$(CPPARCH)" CPPMODEL="$(CPPMODEL)" F90FLG="$(F90FLG)" \
    FFTW_LIBS="$(FFTW_LIBS)" LDFLAGS="$(LDFLAGS)" BINDIR="$(BINDIR)" SHOW_OPTIONS=0
