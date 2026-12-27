# Convenience targets; build paths are shared with subdirectory invocations.
BUILD_KIND := root
include config.mk

.PHONY: all lib tests check clean new install benchmark
all: tests
lib: options
	$(MAKE) -C lib $(SUBMAKE_FLAGS)
tests: lib
	$(MAKE) -C test $(SUBMAKE_FLAGS)
	$(MAKE) -C testfft2 $(SUBMAKE_FLAGS)
check: lib
	$(MAKE) -C test check $(SUBMAKE_FLAGS)
	$(MAKE) -C testfft2 check $(SUBMAKE_FLAGS)
install: lib
	$(MAKE) -C test install $(SUBMAKE_FLAGS)
benchmark: lib
	$(MAKE) -C test benchmark $(SUBMAKE_FLAGS)
clean:
	$(MAKE) -C test clean $(SUBMAKE_FLAGS)
	$(MAKE) -C testfft2 clean $(SUBMAKE_FLAGS)
	$(MAKE) -C lib clean $(SUBMAKE_FLAGS)
new:
	$(MAKE) -C lib new
	$(MAKE) -C test new
	$(MAKE) -C testfft2 new
