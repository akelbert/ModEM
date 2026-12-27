# Adjoint symmetry (`-A`) and gradient (`-g`) tests: the full matrix

Date: 2026-12-27. Branch `spherical-sff`, at the SFF Step 7 code (`2bbb7ade`) plus the fixes listed
below. Driver: `testing/SFF/unit/run_adjoint_matrix.sh`; parser: `testing/SFF/unit/adj_parse.py`.

## 1. What was run

| | |
|---|---|
| Forward formulations | MF (classic matrix-free), SP, SP2 |
| Coordinates | Cartesian (`cart_cart`); spherical with the default SFF (`sph_on`); spherical with `SFF = .false.` (`sph_off`) |
| Parallelism | serial, and MPI on 3 ranks (one master, two workers) |
| Toolchains | gfortran + OpenMPI (WSL); ifx + Intel MPI (Windows) |
| Model, data | the cylinder model; reduced data with 2 periods and 11 sites; synthetic data with 2 % errors and noise, made by the SP2 serial forward |
| Solver tolerance | the default `1e-7`, except where noted |

That is 7 configurations per toolchain, each run serial and under MPI. MF in spherical
coordinates is refused at startup (commit `1e5646d1`; see §4), so it has no tests. In
its place the matrix checks that the serial and MPI builds both stop with the refusal message.

The tests, and the tolerances they are gated on:

| Test | Identity | Tolerance |
|---|---|---|
| `-A J` | d^T J m = m^T J^T d | 1e-3 (two solves at 1e-7) |
| `-A Q` | d^T Q m = m^T Q^T d; zero for these data | 1e-8 |
| `-A L` | d^T L e = e^T L^T d, real parts, per frequency | 1e-8 (no solve) |
| `-A P` | e^T P m = m^T P^T e, per frequency | 1e-8 (no solve) |
| `-A S` | b^T S^-1 b = b^T S^-T b, per frequency | 1e-6 |
| `-g` | f(m0+dm) − f(m0) = df/dm · dm on the halfspace, dm = 0.01, solver tolerance 1e-10 | 1e-3 |
| `-g` (default) | the same at the default 1e-7 | informational |
| MPI vs serial | the same numbers | 1e-8 (`-g`: 1e-6) |

The random field e (`-A e`) and the random forcing b (`-b`, then `-A b`) are made once per
configuration and shared by its serial and MPI runs.

## 2. Results

Both toolchains: **126 PASS, 14 INFO, 2 KNOWN, 0 FAIL.** MPI and serial gave the same numbers
to every printed digit (relative difference 0) in every configuration, for every test,
on both toolchains. Both MF spherical builds, serial and MPI, stop at startup with the refusal message.

The relative difference |v1 − v2| / |v2| of each test, serial runs (the MPI runs are identical):

**gfortran + OpenMPI**

| form | config | J | Q | L | P | S | g (1e-10) | g (1e-7) |
|---|---|---|---|---|---|---|---|---|
| SP2 | cart_cart | 4.58e-05 | 0 | 4.23e-15 | 1.97e-14 | 0 | 1.63e-04 | 5.11e-02 |
| SP2 | sph_on | 1.96e-05 | 0 | 5.30e-15 | 8.62e-15 | 0 | 2.73e-04 | 5.38e-02 |
| SP2 | sph_off | 3.76e-05 | 0 | 7.22e-15 | 5.76e-15 | 0 | 1.60e-04 | 5.10e-02 |
| SP | cart_cart | 1.29e-06 | 0 | 2.09e-14 | 2.00e-14 | 0 | 1.63e-04 | 5.36e-03 |
| SP | sph_on | 4.44e-06 | 0 | 1.71e-15 | 1.24e-14 | 0 | 2.60e-04 | 8.81e-05 |
| SP | sph_off | 4.39e-06 | 0 | 7.66e-15 | 8.58e-15 | 0 | 1.53e-04 | 2.37e-03 |
| MF | cart_cart | **2.98e-03 KNOWN** | 0 | 4.04e-15 | 8.62e-15 | 0 | 1.68e-04 | 3.09e-03 |

**ifx + Intel MPI**

| form | config | J | Q | L | P | S | g (1e-10) | g (1e-7) |
|---|---|---|---|---|---|---|---|---|
| SP2 | cart_cart | 4.58e-05 | 0 | 8.07e-15 | 5.41e-15 | 0 | 1.50e-04 | 4.80e-02 |
| SP2 | sph_on | 2.02e-05 | 0 | 2.15e-14 | 1.09e-14 | 0 | 2.74e-04 | 4.96e-02 |
| SP2 | sph_off | 3.76e-05 | 0 | 2.15e-14 | 1.09e-14 | 0 | 1.53e-04 | 4.53e-02 |
| SP | cart_cart | 1.00e-06 | 0 | 6.63e-15 | 3.23e-15 | 0 | 1.59e-04 | 5.79e-03 |
| SP | sph_on | 3.17e-06 | 0 | 2.54e-14 | 1.35e-14 | 0 | 2.60e-04 | 7.33e-04 |
| SP | sph_off | 2.69e-06 | 0 | 2.54e-14 | 1.35e-14 | 0 | 1.50e-04 | 2.58e-03 |
| MF | cart_cart | **2.97e-03 KNOWN** | 0 | 0 | 2.48e-15 | 0 | 1.68e-04 | 3.65e-03 |

**ifx vs gfortran.** The two toolchains give the same J values to 9e-6 or better, and the same
`-g` values at 1e-10 to 3e-6 or better. Each toolchain makes its own random e and b, so the L,
P and S values can't be compared between toolchains; each passes its own symmetry check.

**How to read the table:**
- **L, P:** symmetric to round-off. They involve no solve.
- **S:** exactly symmetric: the dot products agree to every printed digit.
- **Q:** zero on both sides, because these data have no direct model dependence.
- **J:** limited by the two solves at 1e-7: SP 1e-6 to 4e-6, SP2 2e-5 to 5e-5.
- **`-g` at 1e-10:** 1.5e-4 to 2.7e-4, the finite-difference error of dm = 0.01.
- **`-g` at the default 1e-7:** biased, by 5 % for SP2, 0.01 % to 0.6 % for SP and 0.3 % to 0.4 % for MF. This
  is the known effect of a loose forward tolerance on f(m0+dm) − f(m0), which is a small difference of
  two large numbers. Use a tight tolerance for gradient tests.

Raw tables: `build-step3/adjmat/results.tsv` (gnu) and
`build-step3/adjmat-intel/results.merged.tsv` (Intel; see §5).

## 3. Bugs found and fixed

The first full run, before the fixes, passed J, Q, L, P, S and `-g` serially everywhere.
Under MPI, L, P and S differed from serial by 2e-3 to 16 %. The causes, each fixed in its own commit:

| # | Commit | Bug | Effect |
|---|---|---|---|
| upstream #10 | `6c5f3fcf` | MPI `Master_job_Jmult` linearized L and Q about the wrong field | MPI `-M` and `-A J`: J m ~ 0 |
| — | `02bf4249` | MPI `-A` was refused outright | `Master_job_Stest` and the workers' `STEST` branch added; the refusal removed |
| upstream #11 | `481aec7f` | `UnPack_boundary_para_vec`: the last unpack went into `xZMax` instead of `yZMax` | MPI runs with boundary values from a file: a wrong yZMax boundary |
| upstream #12 | `481aec7f` | MPI `fwdSetup`, BCs from a file: the start guess was not zeroed | mode 2 started from the previous task's solution; with the ill-conditioned random-BC background, the results differed from serial |
| — | `8bd83ab6` | MPI `-A S`: the workers had the boundary values of the RHS file but not its interior forcing | `-A S` under MPI solved another problem |

After these fixes, MPI equals serial to every digit, and the serial results are unchanged.
Upstream items #10 to #12 are in `docs/upstream_bug_fixes.md`.

## 4. Known issues and findings (not fixed)

1. **MF `-A J` on the Cartesian cylinder: 0.3 % asymmetry. It comes from upstream.**
   - d^T J m = 1.29200e7, m^T J^T d = 1.28815e7.
   - At solver tolerance 1e-10 the asymmetry stays (1.29225e7 vs 1.28815e7, 3.2e-3).
   - A build of `main` (`1c584aef`) gives the same numbers to every digit, at both tolerances.
   - The J^T side agrees with SP and SP2 (1.28815e7). The J m side (Jmult) is the outlier, so
     the defect is in MF's linearized forward problem, probably in how its divergence
     correction handles the interior source of Jmult.
   - The matrix records it as KNOWN, not FAIL. Every other MF J outcome is still gated.
   - To investigate separately.
2. **MF in spherical coordinates does not work.** Since `1e5646d1`, CMake warns at configure time
   and the program stops at startup with a message. To be fixed later.
3. **`-A L` and `-A P` take their boundary conditions from the field file they are given.**
   Their background solve therefore uses the legacy boundary values of e, not the SFF. Likewise,
   `-A S` and `-b` run without the SFF default.
4. **`-A L` and `-A P` write bAll** as their RHS output, the forcing they tested with.
5. **The `-A` option `O` is not implemented.**
6. **The `-g` bias at the default tolerance**, described at the end of §2.

## 5. Test-environment notes

- **Intel MPI on Windows:** with many MPI jobs at once, `MPI_Init` sometimes fails with "unable to allocate
  shared memory".
  - The matrix starts the J, Q, L, P, S and `-g` jobs of a configuration together, each on 3 ranks.
  - The job runner now retries a run that failed this way (the run had not started), up to 3 more times.
  - The final Intel SP2 run needed 5 retries.
  - The first Intel run, without retries and alongside another Intel MPI suite, lost 20 tests this
    way; its results are kept in `build-step3/adjmat-intel.contended/`.
- **The Intel table** merges the full run (`results.full1.tsv`, for SP and MF) with the SP2 rerun
  that used the retry (`results.sp2.tsv`). The KNOWN rule is applied to both.
- **To rerun:**
  - gnu: `wsl bash testing/SFF/unit/run_adjoint_matrix.sh <buildroot>`
  - Intel: `TC=intel bash testing/SFF/unit/run_adjoint_matrix.sh <buildroot>`
  - Builds: `testing/SFF/build_gnu.sh` and `build_intel.bat` with `FORM=MF|SP|SP2`.
