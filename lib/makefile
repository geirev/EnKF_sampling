.DEFAULT_GOAL := all
include config.mk
include source.files
include target.mk

OBJECTS := $(addprefix $(BUILDDIR)/,$(F90SOURCE:.F90=.o))

.PHONY: all clean
all: $(BUILDDIR)/$(TARGET)

$(BUILDDIR):
	mkdir -p "$@"

$(BUILDDIR)/%.o: %.F90 makefile config.mk | $(BUILDDIR)
	cd "$(BUILDDIR)" && $(FC) $(CPPFLAGS) $(PRECISION_CPPFLAGS) $(REALFLAGS) $(FFLAGS) -c "$(abspath $<)" -o "$@"

$(BUILDDIR)/$(TARGET): $(OBJECTS)
	rm -f "$@"
	$(AR) rcs "$@" $(OBJECTS)

include depends.file

clean:
	rm -f $(OBJECTS) $(BUILDDIR)/$(TARGET) $(BUILDDIR)/m_fixsample1d.mod $(BUILDDIR)/m_fixsample2d.mod $(BUILDDIR)/m_pseudo1d.mod $(BUILDDIR)/m_pseudo2d.mod $(BUILDDIR)/m_random.mod $(BUILDDIR)/m_set_random_seed2.mod $(BUILDDIR)/mod_fftw3.mod
