# Explicit source and dependency regeneration (not run during normal builds).
.PHONY: new source depend tags
new: source
	$(MAKE) depend
source:
	sh ../bin/mksource.sh > source.files.tmp
	@if ! cmp -s source.files.tmp source.files; then mv -f source.files.tmp source.files; else rm -f source.files.tmp; fi
depend:
	perl ../bin/mkdepend_linux.pl $(F90SOURCE) > depends.file.tmp
	@if ! cmp -s depends.file.tmp depends.file; then mv -f depends.file.tmp depends.file; else rm -f depends.file.tmp; fi
tags:
	ctags *.F90
