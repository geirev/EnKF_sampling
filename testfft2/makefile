# Analytic FFT and round-trip test.
BUILD_KIND := testfft2
include ../config.mk
include source.files
include target.mk

LIB := $(builddir)/libsampling.a
OBJECTS := $(addprefix $(builddir)/,$(F90SOURCE:.F90=.o))
PROGRAM := $(builddir)/$(TARGET)
stamp := $(builddir)/.enkf_sampling_fft.flags

.PHONY: all check clean $(TARGET)
all: options $(PROGRAM)
$(TARGET): $(PROGRAM)

$(stamp): FORCE | $(builddir)
	@printf '%s\n' '$(COMPILER)' '$(CF90)' '$(PRECISION)' '$(COMPILE_FLAGS)' '$(LINK_FLAGS)' '$(FFTW_LIBS)' > "$@.tmp"
	@if ! cmp -s "$@.tmp" "$@"; then mv -f "$@.tmp" "$@"; else rm -f "$@.tmp"; fi

$(LIB): FORCE | $(builddir) options
	$(MAKE) -C ../lib $(SUBMAKE_FLAGS)

$(builddir)/%.o: %.F90 makefile ../config.mk $(stamp) $(LIB) | $(builddir) options
	cd "$(builddir)" && $(CF90) $(COMPILE_FLAGS) -c "$(abspath $<)" -o "$@"

$(PROGRAM): $(OBJECTS) $(LIB)
	$(CF90) $(LINK_FLAGS) -o "$@" $^ $(FFTW_LIBS)

include depends.file

check: $(PROGRAM)
	mkdir -p "$(builddir)/fft-test"
	cd "$(builddir)/fft-test" && "$(PROGRAM)"

clean:
	rm -f $(OBJECTS) $(OBJECTS:.o=.f90) "$(PROGRAM)" "$(stamp)"

include ../bin/dependencies.mk
