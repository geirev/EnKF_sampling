# EnKF_sampling code review — 2026-12-25

## Source versions

- EnKF_sampling master: `43c2f5d2ffe2192d5e38990a9b3e2ed6a312f1b9`
- LBM reference: `dc82c10437b79cca924a1b953b6387912c415e58`,
  `src/m_pseudo2D.F90`

No changes have been pushed to either remote.

## Review findings and updates

| Component | Finding and resolution |
| --- | --- |
| `m_pseudo2D` | Reused the LBM cached plan/workspace approach and precomputed spectral amplitudes; removed LBM timing/infile dependencies. Eliminated the real/imaginary intermediate array. Normalized the actual rotated discrete spectrum and enforced Hermitian symmetry. Reused optional component slots and one-shot phase preparation. |
| `m_pseudo1D` | Applied the same plan reuse and direct complex spectrum; normalized the correct discrete spectrum for odd and even FFT grids and enforced real DC/Nyquist coefficients. |
| `mod_fftw3` | Added typed, interoperable C bindings and C pointer plans. Correctly reversed the 2D dimension order for the FFTW C interface. Matched FFTW single/double libraries to build precision. |
| `m_fixsample1D/2D` | Shared the normalization code, retained denominator N, rejected nonfinite and degenerate samples, replaced unsolicited file/console output with an optional diagnostic. |
| `m_random` | Guarded the Box–Muller logarithm from zero and used the machine-precision pi constant. |
| `m_set_random_seed2` | Preserved stored-seed behavior, used newunit and checked I/O status. |
| Builds | Explicit module dependencies, parallel make, automatic library build when invoking test makefiles, separate precision builds, explicit installation. Removed duplicate FFTW module under testfft2. |
| Tests | Kept original example and FFT example; added checks for covariance, normalization, workspace reuse, RNG order, odd grids, crop, DC, invalid input, Gaussian RNG and concurrent prepared slots. Fixed plotting-file formatting and sample covariance denominator. |

## Verification

GNU Fortran 14.2.0, FFTW3, Linux x86-64. Checks used `-O2 -g -Wall -Wextra
-fcheck=all -ffpe-trap=invalid,zero,overflow`.

| Configuration | Automated suite | FFTW round-trip maximum absolute error |
| --- | --- | ---: |
| Double precision | PASS — 42 reported checks | 1.3878e-17 |
| Single precision | PASS — 42 reported checks | 7.4506e-09 |
| Double precision, `-fopenmp` | PASS — 42 reported checks | 1.3878e-17 |

The anisotropic Gaussian test used 64 x 48 grid points, dx=1, dy=2,
rx=8, ry=3, theta=45 degrees, and removed the DC mode. Correlation at
physical displacement (4,4) was 0.60165, compared with 0.60164 from
the normalized Gaussian with DC removed. Correlation at (4,-4) was
0.01649, compared with 0.01650 from that same model. The full-grid
unit-energy checks passed for every tested realization.

The original plotting example (1,000 members, 100 x 100 returned fields,
1,144 x 342 FFT grid) ran successfully. Its observed pointwise ensemble
variance before rescaling was 1.003804. It wrote the three expected
Tecplot files. This example used a system-clock seed and is illustrative,
not a deterministic test.

### Benchmark

The included `test/benchmark_pseudo2D.F90` is compatible with both the old
and updated routine. Built both with GNU Fortran 14.2.0, `-O2`, double
precision, FFTW3, and identical inputs/RNG seed. Each timed invocation
generated 100 fields on a 256 x 128 FFT grid, repeated five times after
one warm-up. Three separate runs were taken on the review machine.

| Version | Run 1 (s) | Run 2 (s) | Run 3 (s) | Median (s) |
| --- | ---: | ---: | ---: | ---: |
| Original | 0.3338 | 0.3346 | 0.3620 | 0.3346 |
| Updated | 0.3480 | 0.3144 | 0.3052 | 0.3144 |

Median elapsed time decreased by approximately 6.0% (1.06x speedup).
Run-to-run variability is substantial, so this is only a small benchmark
result, not a general performance guarantee. The numerical checksums
differ intentionally due to the corrected mode amplitudes.

## Limits and compatibility

- The NVHPC build configuration is provided but could not be compiled here.
- The corrected random fields are not identical to historical seeded
  realizations, although their Gaussian length conventions are retained.
- Default cached workspaces are not thread-safe for concurrent calls.
  Prepare distinct workspace slots for such calls; create and destroy
  plans outside parallel regions. Precomputed blocks are consumed once.
- FFTW sampling remains CPU based, including when compiled with nvfortran.
- In 2D `n1,n2` still round upward to even values. A returned crop generally
  does not have the same spatial mean or second moment as the full FFT grid.
- The older routines under `lib/old` remain untouched and are not built.
- Remove `testfft2/mod_fftw3.F90` and `testfft2/depends.file` when
  applying a zip as an overlay; the supplied Git patch removes them
  automatically.

For the existing Git checkout, apply the supplied patch with
`git apply --check EnKF_sampling_update.patch` followed by
`git apply EnKF_sampling_update.patch` (provided the checkout matches
the reviewed version). Alternatively extract the complete source archive
to a fresh directory. Rebuild from a clean build directory.
