# EnKF_sampling

Spectral generation of one- and two-dimensional pseudorandom fields using
the method described in Evensen (1994, 2003, 2004, 2009). The Gaussian spectral
width is computed analytically, so a Newton iteration is not needed.

The current implementation uses FFTW3 on the CPU. It caches FFTW plans and
workspaces, evaluates the spectral amplitudes once per invocation, and builds
the complex half-spectrum directly from uniformly distributed phases.

## Build and test

On Ubuntu/Debian:

```sh
sudo apt install gfortran make libfftw3-dev
make -j
make check
```

The default build uses double-precision default `REAL` and `COMPLEX`, as
in the earlier version of the repository. It generates:

- `build/libsampling.a` and the matching Fortran module files
- `build/testsampling`: original ensemble/plotting example
- `build/test_sampling`: automated sampling regression tests
- `build/testfft`: analytic FFT and round-trip test

To build and test in single precision (`libfftw3f`):

```sh
make -j PRECISION=single
make check PRECISION=single
```

The single-precision build is stored separately in `build/single`.
Use the same precision and compiler flags in all consuming applications.
In GNU Fortran, use `-fdefault-real-8 -fdefault-double-8` with the default
library, or ordinary default real (4 bytes) with the single-precision library.
Link the archive before FFTW, e.g. `-L/path/to/build -lsampling -lfftw3`.

NVHPC build configuration (CPU FFTW, not cuFFT):

```sh
make -j COMPILER=nvhpc BUILD=../build/nvhpc
make check COMPILER=nvhpc BUILD=../build/nvhpc
```

The historical `make -C lib -f makefile.cuda` entry point is still supported.
Its default output directory is now local to this repository rather than
the LBM build tree. The NVHPC configuration has not been executed in the
review environment; verify with your installed version of nvfortran.

The existing subdirectory workflow also works:

```sh
make -C lib -j
make -C test -j
make -C lib check      # both regression suites
make -C test check
make -C testfft2 check
```

Test targets automatically build the library. `make -C test install` optionally
installs the plotting example to `$HOME/bin` (override with `BINDIR=...`).
No automatic installation occurs during normal builds.

### Compilation options

The root `config.mk` shares compiler settings between the library, sampling
example and FFT test. The same options work at the repository root or in the
individual subdirectories. A normal `make` prints the available options and
the selected settings once, then builds as usual. `make help` shows the menu
without compiling; `SHOW_OPTIONS=0` suppresses it on normal builds.

| Option | Default | Purpose |
| --- | --- | --- |
| `COMPILER=gnu\|nvhpc` | `gnu` | Select the Fortran compiler |
| `GFORTRAN=1\|0` | unset | Optional LBM-style GNU/NVIDIA selector |
| `PRECISION=double\|single` | `double` | Real kind and matching FFTW library |
| `DEBUG=0\|1` | `0` | Optimized or runtime-checked compilation |
| `BUILD=PATH` | `../build` (double), `../build/single` (single) | Object, module, library and executable directory |
| `FC=PATH` or `CF90=PATH` | selected compiler | Override the compiler executable |
| `FFLAGS="..."` | compiler/debug defaults | Override compilation flags |
| `CPPFLAGS="..."` | empty | Add preprocessor definitions |
| `F90FLG="..."` | empty | Additional Fortran compilation/link flags |
| `FFTW_LIBS="..."` | precision-specific FFTW | Override FFTW link libraries |
| `LDFLAGS="..."` | empty | Additional linker flags |
| `BINDIR=PATH` | `$HOME/bin` | Installation directory |
| `SHOW_OPTIONS=0\|1` | `1` | Display the build menu |

Examples:

```sh
make -j8
make check DEBUG=1
make -j8 PRECISION=single
make check PRECISION=single DEBUG=1
make -C lib -j8 GFORTRAN=1 SHOW_OPTIONS=0
make -C test install
```

Real-kind flags are added separately to `FFLAGS`; do not supply contradictory
precision flags. The uppercase `.F90` files are compiled directly: there is no
`MODEL.CPP`, standalone C preprocessor or intermediate `.f90` file. Compiler,
precision and flag changes trigger recompilation automatically. All relative
`BUILD` paths are interpreted from the lib/test subdirectories, including
when make is invoked from the root. External consumers may pass an absolute
`BUILD` path, including `make -C lib libsampling.a BUILD=/path/to/build`.
Use separate build directories for concurrent builds with different settings.

Module dependencies are stored in `depends.file`. Run `make new` after adding
or removing Fortran source files or changing local module dependencies.
The dependency generator scans the original sources, with no preprocessing.
Normal builds need neither the source-generation nor dependency-generation
script; `make new` uses a POSIX shell and Perl.

Run the plotting example in a dedicated working directory:

```sh
mkdir -p run
cd run
../build/testsampling
```

It writes `seed.dat` and Tecplot-compatible `tec_*.dat` files. The FFT
round-trip test writes its diagnostic files under `build/fft-test`.
The optional benchmark is available with `make -C test benchmark`.

## Sampling API

The existing positional calls are unchanged:

```fortran
use m_pseudo1D, only: pseudo1D, pseudo1D_finalize
use m_pseudo2D, only: pseudo2D, pseudo2D_finalize
! real A(nx,ny,nrens), B(nx,nrens)
! integer n1,n2
call pseudo1D(B,nx,nrens,rx,dx,n1)
call pseudo2D(A,nx,ny,nrens,rx,ry,dx,dy,n1,n2,theta,.false.)
! ... use the samples ...
call pseudo1D_finalize()
call pseudo2D_finalize()
```

Here `rx` and `ry` are Gaussian length parameters, `dx` and `dy` grid
spacings, and `theta` is the principal direction counterclockwise from
the positive x direction, in degrees. The intended continuum correlation is

```
C(s1,s2) = exp(-(s1/rx)**2 - (s2/ry)**2)
```

where `s1` and `s2` are the displacements resolved along the rotated principal
axes. The analytic spectral parameter is `r = sqrt(8)/rx` (and similarly for
y); `rx` is the e-folding correlation length. The example's
`cor1/sqrt(3)` and `cor2/sqrt(3)` conversions retain the convention in the
original plotting test.

The FFT grid (`n1,n2`) must cover the requested output (`nx,ny`).
In 2D, odd FFT dimensions are rounded up to even dimensions, as before
(the routine updates the input/output arguments). The 1D FFT supports odd
and even dimensions. FFT realizations are periodic on the FFT grid, not
necessarily on the returned crop. Use adequate padding relative to the
correlation lengths when wrap-around correlations are unwanted. Extremely
long correlation lengths or coarse spatial sampling give a discrete
periodic approximation rather than the continuum covariance.

By default `lmean=.true.` includes the random zero-frequency mode;
`lmean=.false.` removes it. For the latter case, each complete FFT
realization has zero spatial mean. A crop need not have zero mean.
The discrete spectrum is normalized after removing the mode, so the
correlation changes slightly when there is appreciable zero-mode power.

The squared amplitudes, including their conjugate partners, are normalized
to one. Therefore the spatial second moment of each full FFT realization
is one (up to rounding); with `lmean=.false.` this is also its spatial
variance. With the random mean enabled, the variance around an individual
field's spatial mean is smaller by its zero-mode power. Random phases
provide a Gaussian-like field when many modes contribute; a few dominant
modes need not yield Gaussian marginal distributions.

## Workspace reuse and OpenMP

Default 1D and 2D workspace slots are serial. Their allocations and plans
are reused across calls with unchanged FFT dimensions and recreated when
the dimensions change. Finalization is optional during sampling but is
recommended when the workspaces are no longer needed; it is safe to call
twice.

The LBM-style interface for three separate 2D workspace slots (1, 2, 3)
is also available:

- `pseudo2D_prepare_fast(n1,n2,slot)`: prepare a plan and reusable arrays.
- `pseudo2D_prepare_phases(n1,n2,nrens,slot)`: additionally generate exactly
  one block of phases before parallel execution, in caller-defined order.
- `pseudo2D(...,workspace=slot)`: use the pre-prepared workspace.
- `pseudo2D_finalize()`: destroy all cached plans and release memory.

Pass the padded FFT dimensions to preparation, not the output crop dimensions.
Plan creation and destruction and phase preparation must be serial; use
distinct slots and separate `n1,n2` variables for concurrent calls. Prepared
phase blocks are consumed once per generation call and released afterward;
for repeated deterministic component sampling, prepare a fresh block.
With on-demand RNG in parallel calls, the OpenMP critical region protects
random-number generation, but ordering is not deterministic; use phase
preparation for reproducible component ordering. Workspaces do not perform
parallel FFTs internally. Explicit phase preparation requires memory
proportional to the number of realizations; prefer the default serial path
or fast mode for large ensembles.

## Ensemble correction

`fixsample1D(E,n,nrens)` and `fixsample2D(E,nx,ny,nrens)` remove the
pointwise ensemble mean and scale each location to unit **population**
variance (denominator `nrens`), retaining the original convention. If a
covariance estimator uses `nrens-1`, its diagonal is consequently
`nrens/(nrens-1)`. A one-member or zero-variance ensemble cannot be
normalized and now produces an explicit error instead of division by zero.

Both routines accept optional `verbose=.true.` to print the mean pointwise
variance before normalization. The old unconditional `sampvar.dat` append
and console output from `fixsample2D` have been removed so the sampling
library does not create unsolicited files.

`set_random_seed2` still loads an existing `seed.dat` or generates and saves
a new one. Its format is compiler-dependent; regenerate the file if the
RNG seed layout differs.

## Compatibility note

The optimized sampling code incorporates the workspace and direct-spectrum
construction from the LBM implementation, but is not a bit-for-bit copy.
The earlier 2D normalization used the unrotated spectrum even when
the sampled spectrum was rotated. The old 1D/2D code also did not assign
the full correct power to self-conjugate modes, and the 2D boundary
columns did not explicitly satisfy Hermitian symmetry. These are now
corrected. On Nyquist axes, coincident aliased powers are averaged;
fully self-conjugate coefficients are real with randomly selected signs.

With an identical RNG seed, fields therefore differ from the old
implementation. The API, Gaussian correlation-length convention, and
ensemble correction convention are retained. This is a scientific
change, not just a performance refactor. The same spectral corrections
could be ported back to the LBM repository separately if desired.
