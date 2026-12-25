.DEFAULT_GOAL := all
.PHONY: all lib tests check clean
all: tests
lib:
	$(MAKE) -C lib
tests: lib
	$(MAKE) -C test
	$(MAKE) -C testfft2
check: lib
	$(MAKE) -C test check
	$(MAKE) -C testfft2 check
clean:
	$(MAKE) -C test clean
	$(MAKE) -C testfft2 clean
	$(MAKE) -C lib clean
