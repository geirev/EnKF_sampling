.DEFAULT_GOAL := all
include ../lib/config.mk
include source.files
include target.mk

LIB := $(BUILDDIR)/libsampling.a
OBJECTS := $(addprefix $(BUILDDIR)/,$(F90SOURCE:.F90=.o))
PROGRAM := $(BUILDDIR)/$(TARGET)

.PHONY: all check clean FORCE
all: $(PROGRAM)

$(LIB): FORCE
	$(MAKE) -C ../lib BUILD="$(BUILDDIR)" COMPILER=$(COMPILER) PRECISION=$(PRECISION) FC="$(FC)"

$(BUILDDIR)/%.o: %.F90 makefile ../lib/config.mk $(LIB)
	cd "$(BUILDDIR)" && $(FC) $(CPPFLAGS) $(PRECISION_CPPFLAGS) $(REALFLAGS) $(FFLAGS) -c "$(abspath $<)" -o "$@"

$(PROGRAM): $(OBJECTS) $(LIB)
	$(FC) $(REALFLAGS) $(FFLAGS) $(LDFLAGS) -o "$@" $^ $(FFTW_LIBS)

check: $(PROGRAM)
	mkdir -p "$(BUILDDIR)/fft-test"
	cd "$(BUILDDIR)/fft-test" && "$(PROGRAM)"

clean:
	rm -f $(OBJECTS) $(PROGRAM)
