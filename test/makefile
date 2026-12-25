.DEFAULT_GOAL := all
include ../lib/config.mk
include source.files
include target.mk

LIB := $(BUILDDIR)/libsampling.a
OBJECTS := $(addprefix $(BUILDDIR)/,$(F90SOURCE:.F90=.o))
PROGRAM := $(BUILDDIR)/$(TARGET)
REGRESSION := $(BUILDDIR)/test_sampling

.PHONY: all check clean install FORCE
all: $(PROGRAM) $(REGRESSION)

# Re-evaluate library dependencies on every invocation.
$(LIB): FORCE
	$(MAKE) -C ../lib BUILD="$(BUILDDIR)" COMPILER=$(COMPILER) PRECISION=$(PRECISION) FC="$(FC)"

$(BUILDDIR)/%.o: %.F90 makefile ../lib/config.mk $(LIB)
	cd "$(BUILDDIR)" && $(FC) $(CPPFLAGS) $(PRECISION_CPPFLAGS) $(REALFLAGS) $(FFLAGS) -c "$(abspath $<)" -o "$@"

$(PROGRAM): $(BUILDDIR)/sample.o $(BUILDDIR)/m_tecfld.o $(LIB)
	$(FC) $(REALFLAGS) $(FFLAGS) $(LDFLAGS) -o "$@" $^ $(FFTW_LIBS)

$(REGRESSION): $(BUILDDIR)/test_sampling.o $(LIB)
	$(FC) $(REALFLAGS) $(FFLAGS) $(LDFLAGS) -o "$@" $^ $(FFTW_LIBS)

include depends.file

check: $(REGRESSION)
	"$(REGRESSION)"
	sh ./test_invalid.sh "$(REGRESSION)"

install: $(PROGRAM)
	install -d "$(BINDIR)"
	install -m 755 "$(PROGRAM)" "$(BINDIR)/$(TARGET)"

clean:
	rm -f $(OBJECTS) $(BUILDDIR)/m_tecfld.mod $(PROGRAM) $(REGRESSION) $(BUILDDIR)/benchmark_pseudo2D

.PHONY: benchmark
benchmark: $(BUILDDIR)/benchmark_pseudo2D
	"$<"

$(BUILDDIR)/benchmark_pseudo2D: $(BUILDDIR)/benchmark_pseudo2D.o $(LIB)
	$(FC) $(REALFLAGS) $(FFLAGS) $(LDFLAGS) -o "$@" $^ $(FFTW_LIBS)
