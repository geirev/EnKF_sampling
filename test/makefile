# Sampling example, regression tests and benchmark.
BUILD_KIND := test
include ../config.mk
include source.files
include target.mk

LIB := $(builddir)/libsampling.a
OBJECTS := $(addprefix $(builddir)/,$(F90SOURCE:.F90=.o))
PROGRAM := $(builddir)/$(TARGET)
REGRESSION := $(builddir)/test_sampling
BENCHMARK := $(builddir)/benchmark_pseudo2D
stamp := $(builddir)/.enkf_sampling_test.flags

.PHONY: all check clean install benchmark $(TARGET)
all: options $(PROGRAM) $(REGRESSION)
$(TARGET): $(PROGRAM)

$(stamp): FORCE | $(builddir)
	@printf '%s\n' '$(COMPILER)' '$(CF90)' '$(PRECISION)' '$(COMPILE_FLAGS)' '$(LINK_FLAGS)' '$(FFTW_LIBS)' > "$@.tmp"
	@if ! cmp -s "$@.tmp" "$@"; then mv -f "$@.tmp" "$@"; else rm -f "$@.tmp"; fi

# Reevaluate library dependencies each time, without repeating the menu.
$(LIB): FORCE | $(builddir) options
	$(MAKE) -C ../lib $(SUBMAKE_FLAGS)

$(builddir)/%.o: %.F90 makefile ../config.mk $(stamp) $(LIB) | $(builddir) options
	cd "$(builddir)" && $(CF90) $(COMPILE_FLAGS) -c "$(abspath $<)" -o "$@"

$(PROGRAM): $(builddir)/sample.o $(builddir)/m_tecfld.o $(LIB)
	$(CF90) $(LINK_FLAGS) -o "$@" $^ $(FFTW_LIBS)

$(REGRESSION): $(builddir)/test_sampling.o $(LIB)
	$(CF90) $(LINK_FLAGS) -o "$@" $^ $(FFTW_LIBS)

$(BENCHMARK): $(builddir)/benchmark_pseudo2D.o $(LIB)
	$(CF90) $(LINK_FLAGS) -o "$@" $^ $(FFTW_LIBS)

include depends.file

check: $(REGRESSION)
	"$(REGRESSION)"
	sh ./test_invalid.sh "$(REGRESSION)"

install: $(PROGRAM)
	install -d "$(BINDIR)"
	install -m 755 "$(PROGRAM)" "$(BINDIR)/$(TARGET)"

benchmark: $(BENCHMARK)
	"$(BENCHMARK)"

clean:
	rm -f $(OBJECTS) $(OBJECTS:.o=.f90) "$(builddir)/m_tecfld.mod" "$(PROGRAM)" "$(REGRESSION)" "$(BENCHMARK)" "$(stamp)"

include ../bin/dependencies.mk
