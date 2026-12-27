# EnKF_sampling static library.
BUILD_KIND := lib
include ../config.mk
include source.files
include target.mk

OBJECTS := $(addprefix $(builddir)/,$(F90SOURCE:.F90=.o))
archive := $(builddir)/$(TARGET)
stamp := $(builddir)/.enkf_sampling.flags

.PHONY: all check clean $(TARGET)
all: options $(archive)
$(TARGET): $(archive)

# Rebuild when compiler, precision or flags change. Leave the stamp alone
# when the effective settings are unchanged.
$(stamp): FORCE | $(builddir)
	@printf '%s\n' '$(COMPILER)' '$(CF90)' '$(PRECISION)' '$(COMPILE_FLAGS)' > "$@.tmp"
	@if ! cmp -s "$@.tmp" "$@"; then mv -f "$@.tmp" "$@"; else rm -f "$@.tmp"; fi

# Compile original sources directly, keeping module files in BUILD.
$(builddir)/%.o: %.F90 makefile ../config.mk $(stamp) | $(builddir) options
	cd "$(builddir)" && $(CF90) $(COMPILE_FLAGS) -c "$(abspath $<)" -o "$@"

include depends.file

# Recreate the archive so that removed sources cannot leave stale members.
$(archive): $(OBJECTS) source.files makefile ../config.mk | options
	rm -f "$@.tmp"
	$(AR) rcs "$@.tmp" $(OBJECTS)
	mv -f "$@.tmp" "$@"

check: $(archive)
	$(MAKE) -C ../test check $(SUBMAKE_FLAGS)
	$(MAKE) -C ../testfft2 check $(SUBMAKE_FLAGS)

clean:
	rm -f $(OBJECTS) $(OBJECTS:.o=.f90) $(addprefix $(builddir)/,m_fixsample1d.mod m_fixsample2d.mod m_pseudo1d.mod m_pseudo2d.mod m_random.mod m_set_random_seed2.mod mod_fftw3.mod) "$(archive)" "$(stamp)"

include ../bin/dependencies.mk
