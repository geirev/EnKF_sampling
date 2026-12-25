# Shared compiler and precision settings for the library and both tests.
# The default public REAL interface is double precision, as in the old build.
COMPILER ?= gnu
PRECISION ?= double

ifeq ($(COMPILER),gnu)
  ifeq ($(origin FC),default)
    FC := gfortran
  endif
  FFLAGS ?= -O2 -g -Wall -Wextra -fcheck=all -ffpe-trap=invalid,zero,overflow
  ifeq ($(PRECISION),double)
    REALFLAGS := -fdefault-real-8 -fdefault-double-8
  endif
else ifeq ($(COMPILER),nvhpc)
  ifeq ($(origin FC),default)
    FC := nvfortran
  endif
  FFLAGS ?= -O2 -g -Mpreprocess -Mcache_align -Mlarge_arrays
  ifeq ($(PRECISION),double)
    REALFLAGS := -r8
  endif
else
  $(error COMPILER must be gnu or nvhpc)
endif
# Accept the historical CF90 command-line override too.
ifdef CF90
  FC := $(CF90)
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

BUILDDIR := $(abspath $(BUILD))
BINDIR ?= $(HOME)/bin

# Both compilers preprocess uppercase .F90 files automatically.
# Compile in BUILDDIR so .mod and .o files are kept together.
