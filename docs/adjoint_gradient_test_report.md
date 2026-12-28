# Adjoint symmetry (`-A`) and gradient (`-g`) tests: the full matrix

Date: 2026-12-27. Branch `spherical-sff`, at the SFF Step 7 code (`2bbb7ade`) plus the fixes listed
below. Driver: `testing/SFF/unit/run_adjoint_matrix.sh`; parser: `testing/SFF/unit/adj_parse.py`.

## Update, 2026-12-28: MF after the fixes, now with spherical coordinates

The sections below are the record of 2026-12-27. Since then:
- MF runs in spherical coordinates, with the generic operator in grid elements
  (`f90/3D_MT/FWD_CtC/modelOperator3D.f90`, `sg_diff_oper_generic.f90`); the refusal is gone.
- Two pre-existing MF bugs were fixed (`docs/upstream_bug_fixes.md` #14, #15):
  - `051a0510` (#14): the MF system kept an interior source on the boundary edges. **This was
    the 0.3 % MF `-A J` asymmetry of §4**: the `Jmult` source −iωμ dσ E is nonzero on the
    boundary edges, since dm covers the whole model. d^T J m was 1.29200e7 against
    m^T J^T d = 1.28815e7; it is now 1.28815e7, and J^T d is unchanged. The KNOWN rule is
    removed from the driver.
  - `ec6bb908` (#15): `BICG` returned x = 0 when no iteration improved on its start.

MF rerun with `FORMS=MF` (both toolchains, serial and MPI np 3, the same inputs as below):
**54 PASS, 6 INFO, 0 FAIL on each toolchain.** MPI and serial gave the same numbers.
Relative errors (serial):

| Toolchain | Config | `-A J` | `-A Q` | `-A L` | `-A P` | `-A S` | `-g` (1e-10) | `-g` (1e-7, INFO) |
|---|---|---|---|---|---|---|---|---|
| gnu | cart_cart | 4.49e-06 | 0 | 1.16e-15 | 2.91e-14 | 0 | 1.68e-04 | 3.09e-03 |
| gnu | sph_on | 4.27e-06 | 0 | 1.31e-14 | 7.15e-15 | 0 | 2.60e-04 | 5.85e-04 |
| gnu | sph_off | 6.76e-07 | 0 | 5.39e-16 | 2.71e-14 | 0 | 1.50e-04 | 1.59e-03 |
| ifx | cart_cart | 3.82e-06 | 0 | 0 | 2.48e-15 | 0 | 1.68e-04 | 3.65e-03 |
| ifx | sph_on | 2.46e-09 | 0 | 8.47e-15 | 7.41e-15 | 0 | 2.60e-04 | 1.03e-04 |
| ifx | sph_off | 7.28e-08 | 0 | 8.47e-15 | 7.41e-15 | 0 | 1.52e-04 | 6.78e-05 |

The forward validation of spherical MF against SP and SP2 (`testing/MF/run_sph_validation.sh`)
and the operator tests (`testing/MF/t_mfop.f90`) are in `docs/MF_spherical_report_and_plan.md` §8.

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
`build-step3/adjmat-intel/results.merged.tsv` (Intel; see §5). The output of every test is quoted
in the appendix.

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

## Appendix: the output of every test

The output of each run, grouped by toolchain, then by forward formulation and configuration.
Each test is shown serial, then under MPI, followed by the matrix's verdict on it.

What is quoted, verbatim and in log order:
- the job and its command line, and which version ran (serial or parallel);
- the whole forward-configuration block that the run reports: what was chosen, why, and every
  resolved key;
- the test's header, and every line it prints with its result: the dot products of `-A`, and
  f(m0), |df/dm|, f(m0+dm) and the two sides of the Taylor test of `-g`;
- for the MF spherical builds, which only refuse, the whole log.

Left out, to keep the appendix readable:
- the solver progress (`Solving the FWD problem ...`, the BICG/QMR residuals, iteration counts,
  timings);
- the setup messages (the copyright banner, the solver settings, the air layers, the data and BC
  file reads, the MPI ranks' control echo);
- the closing messages (file writes, the timers);
- the `-A L` and `-A P` debug lines with the frequency, period and mode of each solution.

How to read it:
- The MPI ranks share one output stream. In two runs a rank's line landed inside the command line
  (`MF/cart_cart/mpi/J.log` on gnu; `SP/sph_on/mpi/P.log` on gnu); they are quoted as they are.
- ifx wraps its output at 80 columns, so on Intel the `[e^T L^T d]` label of `-A L` is on a line of
  its own.
- `-A L` and `-A P` report "legacy quasi-1D boundary conditions" even in `sph_on`: they take their
  boundary values from the field file (§4, item 3).
- The verdict of the gnu MF `-A J` runs reads KNOWN: the gnu table was written before the KNOWN rule, and
  records them as FAIL (§4, item 1).
- The Intel SP2 output is from the rerun that the merged table uses (§5).

The complete logs are in `build-step3/adjmat/` (gnu) and `build-step3/adjmat-intel/` (Intel), as
`<form>/<config>/<ser|mpi>/<test>.log`; `gdef.log` is the `-g` run at the default tolerance.
This appendix is generated from them by
`python testing/SFF/unit/adj_quote.py build-step3/adjmat build-step3/adjmat-intel <out.md>`.

### A.1 gfortran + OpenMPI (WSL)

#### gfortran + OpenMPI · MF · Cartesian

**-A J: J and J^T**

serial (`MF/cart_cart/ser/J.log`):

```text
 Running job -A with command line options:
 J cyl_cart.rho dm_cyl_cart.rho syn_cart.dat jtd.rho jm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12920018.462883033      [d^T J m]
 dot product #2:    12881472.762437465      [m^T J^T d]
```

MPI, 3 ranks (`MF/cart_cart/mpi/J.log`):

```text
 Running job -A with command line options:
 J Worker : ctrl%wFile_Sens n
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12920018.462883033      [d^T J m]
 dot product #2:    12881472.762437465      [m^T J^T d]
```

Verdict: ser KNOWN (rel 2.98e-03); mpi KNOWN (rel 2.98e-03); mpi vs ser PASS (rel 0.00e+00).

**-A Q: Q and Q^T**

serial (`MF/cart_cart/ser/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_cart.rho dm_cyl_cart.rho syn_cart.dat qtd.rho qm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   1 dot product #2:    0.0000000000000000      [m^T Q^T d]
... frequency #   2 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   2 dot product #2:    0.0000000000000000      [m^T Q^T d]
```

MPI, 3 ranks (`MF/cart_cart/mpi/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_cart.rho dm_cyl_cart.rho syn_cart.dat qtd.rho qm.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   1 dot product #2:    0.0000000000000000      [m^T Q^T d]
... frequency #   2 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   2 dot product #2:    0.0000000000000000      [m^T Q^T d]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-A L: L and L^T**

serial (`MF/cart_cart/ser/L.log`):

```text
 Running job -A with command line options:
 L cyl_cart.rho er.esoln syn_cart.dat ltd.rhs le.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:   -785983490897.00464      [d^T L e]
... frequency #   1 dot product #2:               (-785983490897.00781,5962979688704.6387) [e^T L^T d]
... frequency #   2 dot product #1:   -1859294678776.0437      [d^T L e]
... frequency #   2 dot product #2:              (-1859294678776.0464,-2317593922391.2339) [e^T L^T d]
```

MPI, 3 ranks (`MF/cart_cart/mpi/L.log`):

```text
 Running job -A with command line options:
 L cyl_cart.rho er.esoln syn_cart.dat ltd.rhs le.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:   -785983490897.00464      [d^T L e]
... frequency #   1 dot product #2:               (-785983490897.00781,5962979688704.6387) [e^T L^T d]
... frequency #   2 dot product #1:   -1859294678776.0437      [d^T L e]
... frequency #   2 dot product #2:              (-1859294678776.0464,-2317593922391.2339) [e^T L^T d]
```

Verdict: ser PASS (rel 4.04e-15); mpi PASS (rel 4.04e-15); mpi vs ser PASS (rel 0.00e+00).

**-A P: P and P^T**

serial (`MF/cart_cart/ser/P.log`):

```text
 Running job -A with command line options:
 P cyl_cart.rho dm_cyl_cart.rho er.esoln syn_cart.dat pte.rho pm.rhs fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:    2.3947071383312971E-009 [e^T P m]
... frequency #   1 dot product #2:    2.3947071383313153E-009 [m^T P^T e]
... frequency #   2 dot product #1:    1.7102831149091535E-010 [e^T P m]
... frequency #   2 dot product #2:    1.7102831149091387E-010 [m^T P^T e]
```

MPI, 3 ranks (`MF/cart_cart/mpi/P.log`):

```text
 Running job -A with command line options:
 P cyl_cart.rho dm_cyl_cart.rho er.esoln syn_cart.dat pte.rho pm.rhs fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:    2.3947071383312971E-009 [e^T P m]
... frequency #   1 dot product #2:    2.3947071383313153E-009 [m^T P^T e]
... frequency #   2 dot product #1:    1.7102831149091535E-010 [e^T P m]
... frequency #   2 dot product #2:    1.7102831149091387E-010 [m^T P^T e]
```

Verdict: ser PASS (rel 8.62e-15); mpi PASS (rel 8.62e-15); mpi vs ser PASS (rel 0.00e+00).

**-A S: S^-1 and S^-T**

serial (`MF/cart_cart/ser/S.log`):

```text
 Running job -A with command line options:
 S cyl_cart.rho br.rhs syn_cart.dat se.esoln fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:  -0.23679072306232138      [b^T S^{-1} b]
... frequency #   1 dot product #2:  -0.23679072306232138      [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:   0.22882504811142815      [b^T S^{-1} b]
... frequency #   2 dot product #2:   0.22882504811142815      [b^T (S^{-1})^T b]
```

MPI, 3 ranks (`MF/cart_cart/mpi/S.log`):

```text
 Running job -A with command line options:
 S cyl_cart.rho br.rhs syn_cart.dat se.esoln fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:  -0.23679072306232138      [b^T S^{-1} b]
... frequency #   1 dot product #2:  -0.23679072306232138      [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:   0.22882504811142815      [b^T S^{-1} b]
... frequency #   2 dot product #2:   0.22882504811142815      [b^T (S^{-1})^T b]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-g at solver tolerance 1e-10**

serial (`MF/cart_cart/ser/g.log`):

```text
 Running job -g with command line options:
 hs_cart.rho syn_cart.dat dm001_cart.rho fwd_tight.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.653986E+03 m2= 0.000000E+00 rms=  93.026803
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    104402.3
   Compute f(m0+dm)
 f(m0+dm): f= 8.666543E+03 m2= 2.573440E-06 rms=  93.094271
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.55711
  df/dm|_{m0} x dm:    12.55922
```

MPI, 3 ranks (`MF/cart_cart/mpi/g.log`):

```text
 Running job -g with command line options:
 hs_cart.rho syn_cart.dat dm001_cart.rho fwd_tight.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.653986E+03 m2= 0.000000E+00 rms=  93.026803
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    104402.3
   Compute f(m0+dm)
 f(m0+dm): f= 8.666543E+03 m2= 2.573440E-06 rms=  93.094271
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.55711
  df/dm|_{m0} x dm:    12.55922
```

Verdict: ser PASS (rel 1.68e-04); mpi PASS (rel 1.68e-04); mpi vs ser PASS (rel 0.00e+00).

**-g at the default tolerance 1e-7**

serial (`MF/cart_cart/ser/gdef.log`):

```text
 Running job -g with command line options:
 hs_cart.rho syn_cart.dat dm001_cart.rho fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.653926E+03 m2= 0.000000E+00 rms=  93.026480
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    104403.6
   Compute f(m0+dm)
 f(m0+dm): f= 8.666534E+03 m2= 2.573440E-06 rms=  93.094219
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.60775
  df/dm|_{m0} x dm:    12.56889
```

MPI, 3 ranks (`MF/cart_cart/mpi/gdef.log`):

```text
 Running job -g with command line options:
 hs_cart.rho syn_cart.dat dm001_cart.rho fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.653926E+03 m2= 0.000000E+00 rms=  93.026480
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    104403.6
   Compute f(m0+dm)
 f(m0+dm):node[001]:    MPI TASK [                          STOP] received from     0
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.60775
  df/dm|_{m0} x dm:    12.56889
```

Verdict: ser INFO (rel 3.09e-03); mpi INFO (rel 3.09e-03).

#### gfortran + OpenMPI · MF · spherical, SFF on (default)

serial, `-F` (the refusal), the whole log, `MF/sph_on/ser/F.log`:

```text
STOP 1
  Error:  This executable was built with the matrix-free forward formulation (MF) in spherical coordinates (BUILD_SPHERICAL), which does not work yet. Rebuild with -DFORWARD_FORMULATION=SP2 (the default) or SP for spherical coordinates, or without -DBUILD_SPHERICAL for MF in Cartesian coordinates.
 Copyright (c) 2004-2014 Oregon State University
 AUTHORS  Gary Egbert, Anna Kelbert & Naser Meqbel
 College of Earth, Ocean and Atmospheric Sciences

 Output information to files, and progress report to screen (default).
 Running job -F with command line options:
 cyl_sph.rho red_sph.dat pred.dat e.esoln fwd.ctrl

 I am a SERIAL version
```

MPI, 3 ranks, `-F` (the refusal), the whole log, `MF/sph_on/mpi/F.log`:

```text
 Copyright (c) 2004-2014 Oregon State University
 AUTHORS  Gary Egbert, Anna Kelbert & Naser Meqbel
 College of Earth, Ocean and Atmospheric Sciences

 Output information to files, and progress report to screen (default).
 Running job -F with command line options:
 cyl_sph.rho red_sph.dat pred.dat e.esoln fwd.ctrl

 I am a PARALLEL version
 Master : ctrl%wFile_Sens n
 Master : ctrl%lambda    10.000000000000000
 Master : ctrl%eps    1.0000000116860974E-007
 Master : ctrl%rFile_Cov n
 Master : ctrl%search NLCG
 Master : ctrl%output_level            3
 Master : ctrl%rFile_Model cyl_sph.rho
 Master : ctrl%rFile_Data red_sph.dat
 Master : ctrl%rFile_EMsoln n
 Master : ctrl%rFile_fwdCtrl fwd.ctrl
 Master : ctrl%rFile_invCtrl n
 Master : ctrl%rFile_Config n
 Master : ctrl%rFile_Prior n
 Master : ctrl%prefix n
 Master : ctrl%storeSolnsInfile  F
 Worker : ctrl%wFile_Sens n
 Worker : ctrl%lambda    10.000000000000000
 Worker : ctrl%eps    1.0000000116860974E-007
 Worker : ctrl%rFile_Cov n
 Worker : ctrl%search NLCG
 Worker : ctrl%output_level            3
 Worker : ctrl%rFile_Model cyl_sph.rho
 Worker : ctrl%rFile_Data red_sph.dat
 Worker : ctrl%rFile_EMsoln n
 Worker : ctrl%rFile_fwdCtrl fwd.ctrl
 Worker : ctrl%rFile_invCtrl n
 Worker : ctrl%rFile_Config n
 Worker : ctrl%rFile_Prior n
 Worker : ctrl%prefix n
 Worker : ctrl%storeSolnsInfile  F
  Error:   Error: --------------------------------------------------------------------------
MPI_ABORT was invoked on rank 2 in communicator MPI_COMM_WORLD
with errorcode 288.

NOTE: invoking MPI_ABORT causes Open MPI to kill all MPI processes.
You may or may not see output from other processes, depending on
exactly when Open MPI kills them.
--------------------------------------------------------------------------
  Error:  This executable was built with the matrix-free forward formulation (MF) in spherical coordinates (BUILD_SPHERICAL), which does not work yet. Rebuild with -DFORWARD_FORMULATION=SP2 (the default) or SP for spherical coordinates, or without -DBUILD_SPHERICAL for MF in Cartesian coordinates.
 This executable was built with the matrix-free forward formulation (MF) in spherical coordinates (BUILD_SPHERICAL), which does not work yet. Rebuild with -DFORWARD_FORMULATION=SP2 (the default) or SP for spherical coordinates, or without -DBUILD_SPHERICAL for MF in Cartesian coordinates.
 This executable was built with the matrix-free forward formulation (MF) in spherical coordinates (BUILD_SPHERICAL), which does not work yet. Rebuild with -DFORWARD_FORMULATION=SP2 (the default) or SP for spherical coordinates, or without -DBUILD_SPHERICAL for MF in Cartesian coordinates.
[SCIX-EARTH:130497] 2 more processes have sent help message help-mpi-api.txt / mpi-abort
[SCIX-EARTH:130497] Set MCA parameter "orte_base_help_aggregate" to 0 to see all help / error messages
```

Verdict (ser refusal): PASS, stops at startup: MF does not work in spherical coordinates yet.

Verdict (mpi refusal): PASS, stops at startup: MF does not work in spherical coordinates yet.

#### gfortran + OpenMPI · SP · Cartesian

**-A J: J and J^T**

serial (`SP/cart_cart/ser/J.log`):

```text
 Running job -A with command line options:
 J cyl_cart.rho dm_cyl_cart.rho syn_cart.dat jtd.rho jm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12881524.053893073      [d^T J m]
 dot product #2:    12881540.677835360      [m^T J^T d]
```

MPI, 3 ranks (`SP/cart_cart/mpi/J.log`):

```text
 Running job -A with command line options:
 J cyl_cart.rho dm_cyl_cart.rho syn_cart.dat jtd.rho jm.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12881524.053893073      [d^T J m]
 dot product #2:    12881540.677835360      [m^T J^T d]
```

Verdict: ser PASS (rel 1.29e-06); mpi PASS (rel 1.29e-06); mpi vs ser PASS (rel 0.00e+00).

**-A Q: Q and Q^T**

serial (`SP/cart_cart/ser/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_cart.rho dm_cyl_cart.rho syn_cart.dat qtd.rho qm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   1 dot product #2:    0.0000000000000000      [m^T Q^T d]
... frequency #   2 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   2 dot product #2:    0.0000000000000000      [m^T Q^T d]
```

MPI, 3 ranks (`SP/cart_cart/mpi/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_cart.rho dm_cyl_cart.rho syn_cart.dat qtd.rho qm.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   1 dot product #2:    0.0000000000000000      [m^T Q^T d]
... frequency #   2 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   2 dot product #2:    0.0000000000000000      [m^T Q^T d]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-A L: L and L^T**

serial (`SP/cart_cart/ser/L.log`):

```text
 Running job -A with command line options:
 L cyl_cart.rho er.esoln syn_cart.dat ltd.rhs le.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:    1251985998137.0027      [d^T L e]
... frequency #   1 dot product #2:                (1251985998136.9766,18550814548251.984) [e^T L^T d]
... frequency #   2 dot product #1:   -354889356742.26697      [d^T L e]
... frequency #   2 dot product #2:              (-354889356742.26703,-306521123192.01746) [e^T L^T d]
```

MPI, 3 ranks (`SP/cart_cart/mpi/L.log`):

```text
 Running job -A with command line options:
 L cyl_cart.rho er.esoln syn_cart.dat ltd.rhs le.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:    1251985998137.0027      [d^T L e]
... frequency #   1 dot product #2:                (1251985998136.9766,18550814548251.984) [e^T L^T d]
... frequency #   2 dot product #1:   -354889356742.26697      [d^T L e]
... frequency #   2 dot product #2:              (-354889356742.26703,-306521123192.01746) [e^T L^T d]
```

Verdict: ser PASS (rel 2.09e-14); mpi PASS (rel 2.09e-14); mpi vs ser PASS (rel 0.00e+00).

**-A P: P and P^T**

serial (`SP/cart_cart/ser/P.log`):

```text
 Running job -A with command line options:
 P cyl_cart.rho dm_cyl_cart.rho er.esoln syn_cart.dat pte.rho pm.rhs fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:    2.4002300240231358E-009 [e^T P m]
... frequency #   1 dot product #2:    2.4002300240231838E-009 [m^T P^T e]
... frequency #   2 dot product #1:    1.7407514342856246E-010 [e^T P m]
... frequency #   2 dot product #2:    1.7407514342856331E-010 [m^T P^T e]
```

MPI, 3 ranks (`SP/cart_cart/mpi/P.log`):

```text
 Running job -A with command line options:
 P cyl_cart.rho dm_cyl_cart.rho er.esoln syn_cart.dat pte.rho pm.rhs fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:    2.4002300240231358E-009 [e^T P m]
... frequency #   1 dot product #2:    2.4002300240231838E-009 [m^T P^T e]
... frequency #   2 dot product #1:    1.7407514342856246E-010 [e^T P m]
... frequency #   2 dot product #2:    1.7407514342856331E-010 [m^T P^T e]
```

Verdict: ser PASS (rel 2.00e-14); mpi PASS (rel 2.00e-14); mpi vs ser PASS (rel 0.00e+00).

**-A S: S^-1 and S^-T**

serial (`SP/cart_cart/ser/S.log`):

```text
 Running job -A with command line options:
 S cyl_cart.rho br.rhs syn_cart.dat se.esoln fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:  -0.29469457251332637      [b^T S^{-1} b]
... frequency #   1 dot product #2:  -0.29469457251332637      [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:   0.10950618347785157      [b^T S^{-1} b]
... frequency #   2 dot product #2:   0.10950618347785157      [b^T (S^{-1})^T b]
```

MPI, 3 ranks (`SP/cart_cart/mpi/S.log`):

```text
 Running job -A with command line options:
 S cyl_cart.rho br.rhs syn_cart.dat se.esoln fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:  -0.29469457251332637      [b^T S^{-1} b]
... frequency #   1 dot product #2:  -0.29469457251332637      [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:   0.10950618347785157      [b^T S^{-1} b]
... frequency #   2 dot product #2:   0.10950618347785157      [b^T (S^{-1})^T b]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-g at solver tolerance 1e-10**

serial (`SP/cart_cart/ser/g.log`):

```text
 Running job -g with command line options:
 hs_cart.rho syn_cart.dat dm001_cart.rho fwd_tight.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.653986E+03 m2= 0.000000E+00 rms=  93.026803
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    104402.3
   Compute f(m0+dm)
 f(m0+dm): f= 8.666543E+03 m2= 2.573440E-06 rms=  93.094271
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.55716
  df/dm|_{m0} x dm:    12.55921
```

MPI, 3 ranks (`SP/cart_cart/mpi/g.log`):

```text
 Running job -g with command line options:
 hs_cart.rho syn_cart.dat dm001_cart.rho fwd_tight.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.653986E+03 m2= 0.000000E+00 rms=  93.026803
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    104402.3
   Compute f(m0+dm)
 f(m0+dm): f= 8.666543E+03 m2= 2.573440E-06 rms=  93.094271
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.55716
  df/dm|_{m0} x dm:    12.55921
```

Verdict: ser PASS (rel 1.63e-04); mpi PASS (rel 1.63e-04); mpi vs ser PASS (rel 0.00e+00).

**-g at the default tolerance 1e-7**

serial (`SP/cart_cart/ser/gdef.log`):

```text
 Running job -g with command line options:
 hs_cart.rho syn_cart.dat dm001_cart.rho fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.653927E+03 m2= 0.000000E+00 rms=  93.026486
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    104402.2
   Compute f(m0+dm)
 f(m0+dm): f= 8.666555E+03 m2= 2.573440E-06 rms=  93.094334
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.62806
  df/dm|_{m0} x dm:    12.56075
```

MPI, 3 ranks (`SP/cart_cart/mpi/gdef.log`):

```text
 Running job -g with command line options:
 hs_cart.rho syn_cart.dat dm001_cart.rho fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.653927E+03 m2= 0.000000E+00 rms=  93.026486
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    104402.2
   Compute f(m0+dm)
 f(m0+dm): f= 8.666555E+03 m2= 2.573440E-06 rms=  93.094334
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.62806
  df/dm|_{m0} x dm:    12.56075
```

Verdict: ser INFO (rel 5.36e-03); mpi INFO (rel 5.36e-03).

#### gfortran + OpenMPI · SP · spherical, SFF on (default)

**-A J: J and J^T**

serial (`SP/sph_on/ser/J.log`):

```text
 Running job -A with command line options:
 J cyl_sph.rho dm_cyl_sph.rho syn_sph.dat jtd.rho jm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -A job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -A job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -A job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -A job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -A job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12891754.170341168      [d^T J m]
 dot product #2:    12891811.399083100      [m^T J^T d]
```

MPI, 3 ranks (`SP/sph_on/mpi/J.log`):

```text
 Running job -A with command line options:
 J cyl_sph.rho dm_cyl_sph.rho syn_sph.dat jtd.rho jm.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -A job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -A job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -A job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -A job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -A job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12891754.170341168      [d^T J m]
 dot product #2:    12891811.399083100      [m^T J^T d]
```

Verdict: ser PASS (rel 4.44e-06); mpi PASS (rel 4.44e-06); mpi vs ser PASS (rel 0.00e+00).

**-A Q: Q and Q^T**

serial (`SP/sph_on/ser/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_sph.rho dm_cyl_sph.rho syn_sph.dat qtd.rho qm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -A job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -A job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -A job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -A job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -A job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   1 dot product #2:    0.0000000000000000      [m^T Q^T d]
... frequency #   2 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   2 dot product #2:    0.0000000000000000      [m^T Q^T d]
```

MPI, 3 ranks (`SP/sph_on/mpi/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_sph.rho dm_cyl_sph.rho syn_sph.dat qtd.rho qm.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -A job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -A job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -A job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -A job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -A job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   1 dot product #2:    0.0000000000000000      [m^T Q^T d]
... frequency #   2 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   2 dot product #2:    0.0000000000000000      [m^T Q^T d]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-A L: L and L^T**

serial (`SP/sph_on/ser/L.log`):

```text
 Running job -A with command line options:
 L cyl_sph.rho er.esoln syn_sph.dat ltd.rhs le.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: boundary conditions from a file (nested or RHS); the spherical_mt default does not apply
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:    41175172632087.664      [d^T L e]
... frequency #   1 dot product #2:               (41175172632087.734,-5134797121408.0645) [e^T L^T d]
... frequency #   2 dot product #1:    90157745356.282700      [d^T L e]
... frequency #   2 dot product #2:               (90157745356.282562,-7877972029.9140244) [e^T L^T d]
```

MPI, 3 ranks (`SP/sph_on/mpi/L.log`):

```text
 Running job -A with command line options:
 L cyl_sph.rho er.esoln syn_sph.dat ltd.rhs le.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: boundary conditions from a file (nested or RHS); the spherical_mt default does not apply
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:    41175172632087.664      [d^T L e]
... frequency #   1 dot product #2:               (41175172632087.734,-5134797121408.0645) [e^T L^T d]
... frequency #   2 dot product #1:    90157745356.282700      [d^T L e]
... frequency #   2 dot product #2:               (90157745356.282562,-7877972029.9140244) [e^T L^T d]
```

Verdict: ser PASS (rel 1.71e-15); mpi PASS (rel 1.71e-15); mpi vs ser PASS (rel 0.00e+00).

**-A P: P and P^T**

serial (`SP/sph_on/ser/P.log`):

```text
 Running job -A with command line options:
 P cyl_sph.rho dm_cyl_sph.rho er.esoln syn_sph.dat pte.rho pm.rhs fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: boundary conditions from a file (nested or RHS); the spherical_mt default does not apply
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:    2.4595836361161661E-009 [e^T P m]
... frequency #   1 dot product #2:    2.4595836361161587E-009 [m^T P^T e]
... frequency #   2 dot product #1:    1.8516230863140286E-010 [e^T P m]
... frequency #   2 dot product #2:    1.8516230863140516E-010 [m^T P^T e]
```

MPI, 3 ranks (`SP/sph_on/mpi/P.log`):

```text
 Running job -A with command line options:
 P cyl_sph.rho dm_cyl_sph.rho er.esoln Worker : ctrl%wFile_Sens n
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: boundary conditions from a file (nested or RHS); the spherical_mt default does not apply
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:    2.4595836361161661E-009 [e^T P m]
... frequency #   1 dot product #2:    2.4595836361161587E-009 [m^T P^T e]
... frequency #   2 dot product #1:    1.8516230863140286E-010 [e^T P m]
... frequency #   2 dot product #2:    1.8516230863140516E-010 [m^T P^T e]
```

Verdict: ser PASS (rel 1.24e-14); mpi PASS (rel 1.24e-14); mpi vs ser PASS (rel 0.00e+00).

**-A S: S^-1 and S^-T**

serial (`SP/sph_on/ser/S.log`):

```text
 Running job -A with command line options:
 S cyl_sph.rho br.rhs syn_sph.dat se.esoln fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: boundary conditions from a file (nested or RHS); the spherical_mt default does not apply
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:  -0.45849017906892026      [b^T S^{-1} b]
... frequency #   1 dot product #2:  -0.45849017906892026      [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:    8.2952804289208829E-002 [b^T S^{-1} b]
... frequency #   2 dot product #2:    8.2952804289208829E-002 [b^T (S^{-1})^T b]
```

MPI, 3 ranks (`SP/sph_on/mpi/S.log`):

```text
 Running job -A with command line options:
 S cyl_sph.rho br.rhs syn_sph.dat se.esoln fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: boundary conditions from a file (nested or RHS); the spherical_mt default does not apply
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:  -0.45849017906892026      [b^T S^{-1} b]
... frequency #   1 dot product #2:  -0.45849017906892026      [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:    8.2952804289208829E-002 [b^T S^{-1} b]
... frequency #   2 dot product #2:    8.2952804289208829E-002 [b^T (S^{-1})^T b]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-g at solver tolerance 1e-10**

serial (`SP/sph_on/ser/g.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd_tight.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -g job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -g job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -g job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -g job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -g job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.588489E+03 m2= 0.000000E+00 rms=  92.674103
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    102610.5
   Compute f(m0+dm)
 f(m0+dm): f= 8.600969E+03 m2= 2.573440E-06 rms=  92.741411
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.48007
  df/dm|_{m0} x dm:    12.48332
```

MPI, 3 ranks (`SP/sph_on/mpi/g.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd_tight.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -g job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -g job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -g job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -g job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -g job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.588489E+03 m2= 0.000000E+00 rms=  92.674103
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    102610.5
   Compute f(m0+dm)
 f(m0+dm): f= 8.600969E+03 m2= 2.573440E-06 rms=  92.741411
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.48007
  df/dm|_{m0} x dm:    12.48332
```

Verdict: ser PASS (rel 2.60e-04); mpi PASS (rel 2.60e-04); mpi vs ser PASS (rel 0.00e+00).

**-g at the default tolerance 1e-7**

serial (`SP/sph_on/ser/gdef.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -g job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -g job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -g job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -g job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -g job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.588489E+03 m2= 0.000000E+00 rms=  92.674103
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    102610.3
   Compute f(m0+dm)
 f(m0+dm): f= 8.600969E+03 m2= 2.573440E-06 rms=  92.741411
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.48007
  df/dm|_{m0} x dm:    12.47897
```

MPI, 3 ranks (`SP/sph_on/mpi/gdef.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -g job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -g job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -g job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -g job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -g job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.588489E+03 m2= 0.000000E+00 rms=  92.674103
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    102610.3
   Compute f(m0+dm)
 f(m0+dm): Exiting...
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.48007
  df/dm|_{m0} x dm:    12.47897
```

Verdict: ser INFO (rel 8.81e-05); mpi INFO (rel 8.81e-05).

#### gfortran + OpenMPI · SP · spherical, SFF = .false.

**-A J: J and J^T**

serial (`SP/sph_off/ser/J.log`):

```text
 Running job -A with command line options:
 J cyl_sph.rho dm_cyl_sph.rho syn_sph.dat jtd.rho jm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12851572.647805033      [d^T J m]
 dot product #2:    12851629.074891739      [m^T J^T d]
```

MPI, 3 ranks (`SP/sph_off/mpi/J.log`):

```text
 Running job -A with command line options:
 J cyl_sph.rho dm_cyl_sph.rho syn_sph.dat jtd.rho jm.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12851572.647805033      [d^T J m]
 dot product #2:    12851629.074891739      [m^T J^T d]
```

Verdict: ser PASS (rel 4.39e-06); mpi PASS (rel 4.39e-06); mpi vs ser PASS (rel 0.00e+00).

**-A Q: Q and Q^T**

serial (`SP/sph_off/ser/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_sph.rho dm_cyl_sph.rho syn_sph.dat qtd.rho qm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   1 dot product #2:    0.0000000000000000      [m^T Q^T d]
... frequency #   2 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   2 dot product #2:    0.0000000000000000      [m^T Q^T d]
```

MPI, 3 ranks (`SP/sph_off/mpi/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_sph.rho dm_cyl_sph.rho syn_sph.dat qtd.rho Optional ModEM namelist: 'namelist.modem.nl' was found! Reading...
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   1 dot product #2:    0.0000000000000000      [m^T Q^T d]
... frequency #   2 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   2 dot product #2:    0.0000000000000000      [m^T Q^T d]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-A L: L and L^T**

serial (`SP/sph_off/ser/L.log`):

```text
 Running job -A with command line options:
 L cyl_sph.rho er.esoln syn_sph.dat ltd.rhs le.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:    19794707345182.543      [d^T L e]
... frequency #   1 dot product #2:               (19794707345182.531,-8111638953936.8057) [e^T L^T d]
... frequency #   2 dot product #1:   -58767182008.119118      [d^T L e]
... frequency #   2 dot product #2:               (-58767182008.119568,503827032100.18933) [e^T L^T d]
```

MPI, 3 ranks (`SP/sph_off/mpi/L.log`):

```text
 Running job -A with command line options:
 L cyl_sph.rho er.esoln syn_sph.dat ltd.rhs le.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:    19794707345182.543      [d^T L e]
... frequency #   1 dot product #2:               (19794707345182.531,-8111638953936.8057) [e^T L^T d]
... frequency #   2 dot product #1:   -58767182008.119118      [d^T L e]
... frequency #   2 dot product #2:               (-58767182008.119568,503827032100.18933) [e^T L^T d]
```

Verdict: ser PASS (rel 7.66e-15); mpi PASS (rel 7.66e-15); mpi vs ser PASS (rel 0.00e+00).

**-A P: P and P^T**

serial (`SP/sph_off/ser/P.log`):

```text
 Running job -A with command line options:
 P cyl_sph.rho dm_cyl_sph.rho er.esoln syn_sph.dat pte.rho pm.rhs fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:    2.4190492453100658E-009 [e^T P m]
... frequency #   1 dot product #2:    2.4190492453100820E-009 [m^T P^T e]
... frequency #   2 dot product #1:    1.8083837243324607E-010 [e^T P m]
... frequency #   2 dot product #2:    1.8083837243324762E-010 [m^T P^T e]
```

MPI, 3 ranks (`SP/sph_off/mpi/P.log`):

```text
 Running job -A with command line options:
 P cyl_sph.rho dm_cyl_sph.rho er.esoln syn_sph.dat pte.rho pm.rhs fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:    2.4190492453100658E-009 [e^T P m]
... frequency #   1 dot product #2:    2.4190492453100820E-009 [m^T P^T e]
... frequency #   2 dot product #1:    1.8083837243324607E-010 [e^T P m]
... frequency #   2 dot product #2:    1.8083837243324762E-010 [m^T P^T e]
```

Verdict: ser PASS (rel 8.58e-15); mpi PASS (rel 8.58e-15); mpi vs ser PASS (rel 0.00e+00).

**-A S: S^-1 and S^-T**

serial (`SP/sph_off/ser/S.log`):

```text
 Running job -A with command line options:
 S cyl_sph.rho br.rhs syn_sph.dat se.esoln fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:    5.0824403756544345E-002 [b^T S^{-1} b]
... frequency #   1 dot product #2:    5.0824403756544345E-002 [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:   0.43171457210060860      [b^T S^{-1} b]
... frequency #   2 dot product #2:   0.43171457210060860      [b^T (S^{-1})^T b]
```

MPI, 3 ranks (`SP/sph_off/mpi/S.log`):

```text
 Running job -A with command line options:
 S cyl_sph.rho br.rhs Optional ModEM namelist: 'namelist.modem.nl' was found! Reading...
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:    5.0824403756544345E-002 [b^T S^{-1} b]
... frequency #   1 dot product #2:    5.0824403756544345E-002 [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:   0.43171457210060860      [b^T S^{-1} b]
... frequency #   2 dot product #2:   0.43171457210060860      [b^T (S^{-1})^T b]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-g at solver tolerance 1e-10**

serial (`SP/sph_off/ser/g.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd_tight.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.531720E+03 m2= 0.000000E+00 rms=  92.367313
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    101103.7
   Compute f(m0+dm)
 f(m0+dm): f= 8.544101E+03 m2= 2.573440E-06 rms=  92.434309
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.38098
  df/dm|_{m0} x dm:    12.38288
```

MPI, 3 ranks (`SP/sph_off/mpi/g.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd_tight.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.531720E+03 m2= 0.000000E+00 rms=  92.367313
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    101103.7
   Compute f(m0+dm)
 f(m0+dm): f= 8.544101E+03 m2= 2.573440E-06 rms=  92.434309
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.38098
  df/dm|_{m0} x dm:    12.38288
```

Verdict: ser PASS (rel 1.53e-04); mpi PASS (rel 1.53e-04); mpi vs ser PASS (rel 0.00e+00).

**-g at the default tolerance 1e-7**

serial (`SP/sph_off/ser/gdef.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.531735E+03 m2= 0.000000E+00 rms=  92.367391
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    101107.4
   Compute f(m0+dm)
 f(m0+dm): f= 8.544147E+03 m2= 2.573440E-06 rms=  92.434555
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.41211
  df/dm|_{m0} x dm:    12.38271
```

MPI, 3 ranks (`SP/sph_off/mpi/gdef.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.531735E+03 m2= 0.000000E+00 rms=  92.367391
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    101107.4
   Compute f(m0+dm)
 f(m0+dm): f= 8.544147E+03 m2= 2.573440E-06 rms=  92.434555
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.41211
  df/dm|_{m0} x dm:    12.38271
```

Verdict: ser INFO (rel 2.37e-03); mpi INFO (rel 2.37e-03).

#### gfortran + OpenMPI · SP2 · Cartesian

**-A J: J and J^T**

serial (`SP2/cart_cart/ser/J.log`):

```text
 Running job -A with command line options:
 J cyl_cart.rho dm_cyl_cart.rho syn_cart.dat jtd.rho jm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12881526.432225743      [d^T J m]
 dot product #2:    12880936.273784470      [m^T J^T d]
```

MPI, 3 ranks (`SP2/cart_cart/mpi/J.log`):

```text
 Running job -A with command line options:
 J cyl_cart.rho dm_cyl_cart.rho syn_cart.dat jtd.rho jm.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12881526.432225743      [d^T J m]
 dot product #2:    12880936.273784470      [m^T J^T d]
```

Verdict: ser PASS (rel 4.58e-05); mpi PASS (rel 4.58e-05); mpi vs ser PASS (rel 0.00e+00).

**-A Q: Q and Q^T**

serial (`SP2/cart_cart/ser/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_cart.rho dm_cyl_cart.rho syn_cart.dat qtd.rho qm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   1 dot product #2:    0.0000000000000000      [m^T Q^T d]
... frequency #   2 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   2 dot product #2:    0.0000000000000000      [m^T Q^T d]
```

MPI, 3 ranks (`SP2/cart_cart/mpi/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_cart.rho dm_cyl_cart.rho syn_cart.dat qtd.rho qm.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   1 dot product #2:    0.0000000000000000      [m^T Q^T d]
... frequency #   2 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   2 dot product #2:    0.0000000000000000      [m^T Q^T d]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-A L: L and L^T**

serial (`SP2/cart_cart/ser/L.log`):

```text
 Running job -A with command line options:
 L cyl_cart.rho er.esoln syn_cart.dat ltd.rhs le.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:   -2194722346224.3296      [d^T L e]
... frequency #   1 dot product #2:              (-2194722346224.3203,-16740220874517.578) [e^T L^T d]
... frequency #   2 dot product #1:    50948630008.179161      [d^T L e]
... frequency #   2 dot product #2:                (50948630008.179367,180026986550.68134) [e^T L^T d]
```

MPI, 3 ranks (`SP2/cart_cart/mpi/L.log`):

```text
 Running job -A with command line options:
 L cyl_cart.rho er.esoln syn_cart.dat ltd.rhs le.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:   -2194722346224.3296      [d^T L e]
... frequency #   1 dot product #2:              (-2194722346224.3203,-16740220874517.578) [e^T L^T d]
... frequency #   2 dot product #1:    50948630008.179161      [d^T L e]
... frequency #   2 dot product #2:                (50948630008.179367,180026986550.68134) [e^T L^T d]
```

Verdict: ser PASS (rel 4.23e-15); mpi PASS (rel 4.23e-15); mpi vs ser PASS (rel 0.00e+00).

**-A P: P and P^T**

serial (`SP2/cart_cart/ser/P.log`):

```text
 Running job -A with command line options:
 P cyl_cart.rho dm_cyl_cart.rho er.esoln syn_cart.dat pte.rho pm.rhs fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:    2.4047703457375667E-009 [e^T P m]
... frequency #   1 dot product #2:    2.4047703457375737E-009 [m^T P^T e]
... frequency #   2 dot product #1:    1.7072607093388296E-010 [e^T P m]
... frequency #   2 dot product #2:    1.7072607093388632E-010 [m^T P^T e]
```

MPI, 3 ranks (`SP2/cart_cart/mpi/P.log`):

```text
 Running job -A with command line options:
 P cyl_cart.rho dm_cyl_cart.rho er.esoln syn_cart.dat pte.rho pm.rhs fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:    2.4047703457375667E-009 [e^T P m]
... frequency #   1 dot product #2:    2.4047703457375737E-009 [m^T P^T e]
... frequency #   2 dot product #1:    1.7072607093388296E-010 [e^T P m]
... frequency #   2 dot product #2:    1.7072607093388632E-010 [m^T P^T e]
```

Verdict: ser PASS (rel 1.97e-14); mpi PASS (rel 1.97e-14); mpi vs ser PASS (rel 0.00e+00).

**-A S: S^-1 and S^-T**

serial (`SP2/cart_cart/ser/S.log`):

```text
 Running job -A with command line options:
 S cyl_cart.rho br.rhs syn_cart.dat se.esoln fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:    3.3741052448463718E-002 [b^T S^{-1} b]
... frequency #   1 dot product #2:    3.3741052448463718E-002 [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:  -0.25602238479758865      [b^T S^{-1} b]
... frequency #   2 dot product #2:  -0.25602238479758865      [b^T (S^{-1})^T b]
```

MPI, 3 ranks (`SP2/cart_cart/mpi/S.log`):

```text
 Running job -A with command line options:
 S cyl_cart.rho br.rhs syn_cart.dat se.esoln fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:    3.3741052448463718E-002 [b^T S^{-1} b]
... frequency #   1 dot product #2:    3.3741052448463718E-002 [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:  -0.25602238479758865      [b^T S^{-1} b]
... frequency #   2 dot product #2:  -0.25602238479758865      [b^T (S^{-1})^T b]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-g at solver tolerance 1e-10**

serial (`SP2/cart_cart/ser/g.log`):

```text
 Running job -g with command line options:
 hs_cart.rho syn_cart.dat dm001_cart.rho fwd_tight.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.653986E+03 m2= 0.000000E+00 rms=  93.026804
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    104402.5
   Compute f(m0+dm)
 f(m0+dm): f= 8.666543E+03 m2= 2.573440E-06 rms=  93.094271
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.55711
  df/dm|_{m0} x dm:    12.55916
```

MPI, 3 ranks (`SP2/cart_cart/mpi/g.log`):

```text
 Running job -g with command line options:
 hs_cart.rho syn_cart.dat dm001_cart.rho fwd_tight.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.653986E+03 m2= 0.000000E+00 rms=  93.026804
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    104402.5
   Compute f(m0+dm)
 f(m0+dm): f= 8.666543E+03 m2= 2.573440E-06 rms=  93.094271
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.55711
  df/dm|_{m0} x dm:    12.55916
```

Verdict: ser PASS (rel 1.63e-04); mpi PASS (rel 1.63e-04); mpi vs ser PASS (rel 0.00e+00).

**-g at the default tolerance 1e-7**

serial (`SP2/cart_cart/ser/gdef.log`):

```text
 Running job -g with command line options:
 hs_cart.rho syn_cart.dat dm001_cart.rho fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.653949E+03 m2= 0.000000E+00 rms=  93.026605
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    104345.0
   Compute f(m0+dm)
 f(m0+dm): f= 8.666533E+03 m2= 2.573440E-06 rms=  93.094214
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.58355
  df/dm|_{m0} x dm:    11.97235
```

MPI, 3 ranks (`SP2/cart_cart/mpi/gdef.log`):

```text
 Running job -g with command line options:
 hs_cart.rho syn_cart.dat dm001_cart.rho fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.653949E+03 m2= 0.000000E+00 rms=  93.026605
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    104345.0
   Compute f(m0+dm)
 f(m0+dm): f= 8.666533E+03 m2= 2.573440E-06 rms=  93.094214
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.58355
  df/dm|_{m0} x dm:    11.97235
```

Verdict: ser INFO (rel 5.11e-02); mpi INFO (rel 5.11e-02).

#### gfortran + OpenMPI · SP2 · spherical, SFF on (default)

**-A J: J and J^T**

serial (`SP2/sph_on/ser/J.log`):

```text
 Running job -A with command line options:
 J cyl_sph.rho dm_cyl_sph.rho syn_sph.dat jtd.rho jm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -A job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -A job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -A job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -A job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -A job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12891754.006105466      [d^T J m]
 dot product #2:    12891501.779160738      [m^T J^T d]
```

MPI, 3 ranks (`SP2/sph_on/mpi/J.log`):

```text
 Running job -A with command line options:
 J cyl_sph.rho dm_cyl_sph.rho syn_sph.dat jtd.rho jm.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -A job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -A job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -A job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -A job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -A job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12891754.006105466      [d^T J m]
 dot product #2:    12891501.779160738      [m^T J^T d]
```

Verdict: ser PASS (rel 1.96e-05); mpi PASS (rel 1.96e-05); mpi vs ser PASS (rel 0.00e+00).

**-A Q: Q and Q^T**

serial (`SP2/sph_on/ser/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_sph.rho dm_cyl_sph.rho syn_sph.dat qtd.rho qm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -A job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -A job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -A job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -A job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -A job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   1 dot product #2:    0.0000000000000000      [m^T Q^T d]
... frequency #   2 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   2 dot product #2:    0.0000000000000000      [m^T Q^T d]
```

MPI, 3 ranks (`SP2/sph_on/mpi/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_sph.rho dm_cyl_sph.rho syn_sph.dat qtd.rho qm.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -A job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -A job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -A job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -A job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -A job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   1 dot product #2:    0.0000000000000000      [m^T Q^T d]
... frequency #   2 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   2 dot product #2:    0.0000000000000000      [m^T Q^T d]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-A L: L and L^T**

serial (`SP2/sph_on/ser/L.log`):

```text
 Running job -A with command line options:
 L cyl_sph.rho er.esoln syn_sph.dat ltd.rhs le.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: boundary conditions from a file (nested or RHS); the spherical_mt default does not apply
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:    9977859608162.1602      [d^T L e]
... frequency #   1 dot product #2:               (9977859608162.1934,-8769435618119.4492) [e^T L^T d]
... frequency #   2 dot product #1:    12600997029.622675      [d^T L e]
... frequency #   2 dot product #2:                (12600997029.622742,75322769851.832428) [e^T L^T d]
```

MPI, 3 ranks (`SP2/sph_on/mpi/L.log`):

```text
 Running job -A with command line options:
 L cyl_sph.rho er.esoln syn_sph.dat ltd.rhs le.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: boundary conditions from a file (nested or RHS); the spherical_mt default does not apply
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:    9977859608162.1602      [d^T L e]
... frequency #   1 dot product #2:               (9977859608162.1934,-8769435618119.4492) [e^T L^T d]
... frequency #   2 dot product #1:    12600997029.622675      [d^T L e]
... frequency #   2 dot product #2:                (12600997029.622742,75322769851.832428) [e^T L^T d]
```

Verdict: ser PASS (rel 5.30e-15); mpi PASS (rel 5.30e-15); mpi vs ser PASS (rel 0.00e+00).

**-A P: P and P^T**

serial (`SP2/sph_on/ser/P.log`):

```text
 Running job -A with command line options:
 P cyl_sph.rho dm_cyl_sph.rho er.esoln syn_sph.dat pte.rho pm.rhs fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: boundary conditions from a file (nested or RHS); the spherical_mt default does not apply
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:    2.4521671226334608E-009 [e^T P m]
... frequency #   1 dot product #2:    2.4521671226334480E-009 [m^T P^T e]
... frequency #   2 dot product #1:    1.8599342656505410E-010 [e^T P m]
... frequency #   2 dot product #2:    1.8599342656505571E-010 [m^T P^T e]
```

MPI, 3 ranks (`SP2/sph_on/mpi/P.log`):

```text
 Running job -A with command line options:
 P cyl_sph.rho dm_cyl_sph.rho er.esoln syn_sph.dat pte.rho pm.rhs fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: boundary conditions from a file (nested or RHS); the spherical_mt default does not apply
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:    2.4521671226334608E-009 [e^T P m]
... frequency #   1 dot product #2:    2.4521671226334480E-009 [m^T P^T e]
... frequency #   2 dot product #1:    1.8599342656505410E-010 [e^T P m]
... frequency #   2 dot product #2:    1.8599342656505571E-010 [m^T P^T e]
```

Verdict: ser PASS (rel 8.62e-15); mpi PASS (rel 8.62e-15); mpi vs ser PASS (rel 0.00e+00).

**-A S: S^-1 and S^-T**

serial (`SP2/sph_on/ser/S.log`):

```text
 Running job -A with command line options:
 S cyl_sph.rho br.rhs syn_sph.dat se.esoln fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: boundary conditions from a file (nested or RHS); the spherical_mt default does not apply
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:   0.20401864572637457      [b^T S^{-1} b]
... frequency #   1 dot product #2:   0.20401864572637457      [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:   -8.2793735001771007E-002 [b^T S^{-1} b]
... frequency #   2 dot product #2:   -8.2793735001771007E-002 [b^T (S^{-1})^T b]
```

MPI, 3 ranks (`SP2/sph_on/mpi/S.log`):

```text
 Running job -A with command line options:
 S cyl_sph.rho br.rhs syn_sph.dat se.esoln fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: boundary conditions from a file (nested or RHS); the spherical_mt default does not apply
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:   0.20401864572637457      [b^T S^{-1} b]
... frequency #   1 dot product #2:   0.20401864572637457      [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:   -8.2793735001771007E-002 [b^T S^{-1} b]
... frequency #   2 dot product #2:   -8.2793735001771007E-002 [b^T (S^{-1})^T b]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-g at solver tolerance 1e-10**

serial (`SP2/sph_on/ser/g.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd_tight.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -g job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -g job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -g job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -g job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -g job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.588489E+03 m2= 0.000000E+00 rms=  92.674103
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    102610.6
   Compute f(m0+dm)
 f(m0+dm): f= 8.600969E+03 m2= 2.573440E-06 rms=  92.741411
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.48007
  df/dm|_{m0} x dm:    12.48348
```

MPI, 3 ranks (`SP2/sph_on/mpi/g.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd_tight.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -g job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -g job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -g job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -g job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -g job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.588489E+03 m2= 0.000000E+00 rms=  92.674103
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    102610.6
   Compute f(m0+dm)
 f(m0+dm): f= 8.600969E+03 m2= 2.573440E-06 rms=  92.741411
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.48007
  df/dm|_{m0} x dm:    12.48348
```

Verdict: ser PASS (rel 2.73e-04); mpi PASS (rel 2.73e-04); mpi vs ser PASS (rel 0.00e+00).

**-g at the default tolerance 1e-7**

serial (`SP2/sph_on/ser/gdef.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -g job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -g job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -g job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -g job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -g job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.588489E+03 m2= 0.000000E+00 rms=  92.674103
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    102414.6
   Compute f(m0+dm)
 f(m0+dm): f= 8.600969E+03 m2= 2.573440E-06 rms=  92.741411
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.48007
  df/dm|_{m0} x dm:    11.84313
```

MPI, 3 ranks (`SP2/sph_on/mpi/gdef.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -g job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -g job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -g job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -g job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -g job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.588489E+03 m2= 0.000000E+00 rms=  92.674103
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    102414.6
   Compute f(m0+dm)
 f(m0+dm): f= 8.600969E+03 m2= 2.573440E-06 rms=  92.741411
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.48007
  df/dm|_{m0} x dm:    11.84313
```

Verdict: ser INFO (rel 5.38e-02); mpi INFO (rel 5.38e-02).

#### gfortran + OpenMPI · SP2 · spherical, SFF = .false.

**-A J: J and J^T**

serial (`SP2/sph_off/ser/J.log`):

```text
 Running job -A with command line options:
 J cyl_sph.rho dm_cyl_sph.rho syn_sph.dat jtd.rho jm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12851571.687281309      [d^T J m]
 dot product #2:    12851088.233817592      [m^T J^T d]
```

MPI, 3 ranks (`SP2/sph_off/mpi/J.log`):

```text
 Running job -A with command line options:
 J cyl_sph.rho dm_cyl_sph.rho syn_sph.dat jtd.rho jm.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12851571.687281309      [d^T J m]
 dot product #2:    12851088.233817592      [m^T J^T d]
```

Verdict: ser PASS (rel 3.76e-05); mpi PASS (rel 3.76e-05); mpi vs ser PASS (rel 0.00e+00).

**-A Q: Q and Q^T**

serial (`SP2/sph_off/ser/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_sph.rho dm_cyl_sph.rho syn_sph.dat qtd.rho qm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   1 dot product #2:    0.0000000000000000      [m^T Q^T d]
... frequency #   2 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   2 dot product #2:    0.0000000000000000      [m^T Q^T d]
```

MPI, 3 ranks (`SP2/sph_off/mpi/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_sph.rho dm_cyl_sph.rho syn_sph.dat qtd.rho qm.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   1 dot product #2:    0.0000000000000000      [m^T Q^T d]
... frequency #   2 dot product #1:    0.0000000000000000      [d^T Q m]
... frequency #   2 dot product #2:    0.0000000000000000      [m^T Q^T d]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-A L: L and L^T**

serial (`SP2/sph_off/ser/L.log`):

```text
 Running job -A with command line options:
 L cyl_sph.rho er.esoln syn_sph.dat ltd.rhs le.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:   -4058603991806.6387      [d^T L e]
... frequency #   1 dot product #2:               (-4058603991806.6680,9328950512644.0742) [e^T L^T d]
... frequency #   2 dot product #1:    18946746422.184078      [d^T L e]
... frequency #   2 dot product #2:               (18946746422.183990,-134875091626.09116) [e^T L^T d]
```

MPI, 3 ranks (`SP2/sph_off/mpi/L.log`):

```text
 Running job -A with command line options:
 L cyl_sph.rho er.esoln syn_sph.dat ltd.rhs le.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:   -4058603991806.6387      [d^T L e]
... frequency #   1 dot product #2:               (-4058603991806.6680,9328950512644.0742) [e^T L^T d]
... frequency #   2 dot product #1:    18946746422.184078      [d^T L e]
... frequency #   2 dot product #2:               (18946746422.183990,-134875091626.09116) [e^T L^T d]
```

Verdict: ser PASS (rel 7.22e-15); mpi PASS (rel 7.22e-15); mpi vs ser PASS (rel 0.00e+00).

**-A P: P and P^T**

serial (`SP2/sph_off/ser/P.log`):

```text
 Running job -A with command line options:
 P cyl_sph.rho dm_cyl_sph.rho er.esoln syn_sph.dat pte.rho pm.rhs fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:    2.3910239569263173E-009 [e^T P m]
... frequency #   1 dot product #2:    2.3910239569263306E-009 [m^T P^T e]
... frequency #   2 dot product #1:    1.7944113765555437E-010 [e^T P m]
... frequency #   2 dot product #2:    1.7944113765555333E-010 [m^T P^T e]
```

MPI, 3 ranks (`SP2/sph_off/mpi/P.log`):

```text
 Running job -A with command line options:
 P cyl_sph.rho dm_cyl_sph.rho er.esoln syn_sph.dat pte.rho pm.rhs fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:    2.3910239569263173E-009 [e^T P m]
... frequency #   1 dot product #2:    2.3910239569263306E-009 [m^T P^T e]
... frequency #   2 dot product #1:    1.7944113765555437E-010 [e^T P m]
... frequency #   2 dot product #2:    1.7944113765555333E-010 [m^T P^T e]
```

Verdict: ser PASS (rel 5.76e-15); mpi PASS (rel 5.76e-15); mpi vs ser PASS (rel 0.00e+00).

**-A S: S^-1 and S^-T**

serial (`SP2/sph_off/ser/S.log`):

```text
 Running job -A with command line options:
 S cyl_sph.rho br.rhs syn_sph.dat se.esoln fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:  -0.10394350161771754      [b^T S^{-1} b]
... frequency #   1 dot product #2:  -0.10394350161771754      [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:  -0.34967893108154469      [b^T S^{-1} b]
... frequency #   2 dot product #2:  -0.34967893108154469      [b^T (S^{-1})^T b]
```

MPI, 3 ranks (`SP2/sph_off/mpi/S.log`):

```text
 Running job -A with command line options:
 S cyl_sph.rho br.rhs syn_sph.dat se.esoln fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:  -0.10394350161771754      [b^T S^{-1} b]
... frequency #   1 dot product #2:  -0.10394350161771754      [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:  -0.34967893108154469      [b^T S^{-1} b]
... frequency #   2 dot product #2:  -0.34967893108154469      [b^T (S^{-1})^T b]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-g at solver tolerance 1e-10**

serial (`SP2/sph_off/ser/g.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd_tight.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.531720E+03 m2= 0.000000E+00 rms=  92.367313
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    101103.6
   Compute f(m0+dm)
 f(m0+dm): f= 8.544102E+03 m2= 2.573440E-06 rms=  92.434309
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.38103
  df/dm|_{m0} x dm:    12.38301
```

MPI, 3 ranks (`SP2/sph_off/mpi/g.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd_tight.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.531720E+03 m2= 0.000000E+00 rms=  92.367313
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    101103.6
   Compute f(m0+dm)
 f(m0+dm): f= 8.544102E+03 m2= 2.573440E-06 rms=  92.434309
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.38103
  df/dm|_{m0} x dm:    12.38301
```

Verdict: ser PASS (rel 1.60e-04); mpi PASS (rel 1.60e-04); mpi vs ser PASS (rel 0.00e+00).

**-g at the default tolerance 1e-7**

serial (`SP2/sph_off/ser/gdef.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.531764E+03 m2= 0.000000E+00 rms=  92.367547
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    100963.1
   Compute f(m0+dm)
 f(m0+dm): f= 8.544127E+03 m2= 2.573440E-06 rms=  92.434446
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.36307
  df/dm|_{m0} x dm:    11.76266
```

MPI, 3 ranks (`SP2/sph_off/mpi/gdef.log`):

```text
 Running job -g with command line options:
 Optional ModEM namelist: 'namelist.modem.nl' was found! Reading...
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.531764E+03 m2= 0.000000E+00 rms=  92.367547
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    100963.1
   Compute f(m0+dm)
 f(m0+dm): f= 8.544127E+03 m2= 2.573440E-06 rms=  92.434446
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.36307
  df/dm|_{m0} x dm:    11.76266
```

Verdict: ser INFO (rel 5.10e-02); mpi INFO (rel 5.10e-02).

### A.2 ifx + Intel MPI (Windows)

#### ifx + Intel MPI · MF · Cartesian

**-A J: J and J^T**

serial (`MF/cart_cart/ser/J.log`):

```text
 Running job -A with command line options:
 J cyl_cart.rho dm_cyl_cart.rho syn_cart.dat jtd.rho jm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12919906.9511222      [d^T J m]
 dot product #2:    12881472.8861978      [m^T J^T d]
```

MPI, 3 ranks (`MF/cart_cart/mpi/J.log`):

```text
 Running job -A with command line options:
 J cyl_cart.rho dm_cyl_cart.rho syn_cart.dat jtd.rho jm.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12919906.9511222      [d^T J m]
 dot product #2:    12881472.8861978      [m^T J^T d]
```

Verdict: ser KNOWN (rel 2.97e-03); mpi KNOWN (rel 2.97e-03); mpi vs ser PASS (rel 0.00e+00).

**-A Q: Q and Q^T**

serial (`MF/cart_cart/ser/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_cart.rho dm_cyl_cart.rho syn_cart.dat qtd.rho qm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   1 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
... frequency #   2 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   2 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
```

MPI, 3 ranks (`MF/cart_cart/mpi/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_cart.rho dm_cyl_cart.rho syn_cart.dat qtd.rho qm.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   1 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
... frequency #   2 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   2 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-A L: L and L^T**

serial (`MF/cart_cart/ser/L.log`):

```text
 Running job -A with command line options:
 L cyl_cart.rho er.esoln syn_cart.dat ltd.rhs le.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:    12349821927083.3      [d^T L e]
... frequency #   1 dot product #2:  (12349821927083.3,24227310671945.4)
 [e^T L^T d]
... frequency #   2 dot product #1:    1512447101104.82      [d^T L e]
... frequency #   2 dot product #2:  (1512447101104.82,-3974783707763.46)
 [e^T L^T d]
```

MPI, 3 ranks (`MF/cart_cart/mpi/L.log`):

```text
 Running job -A with command line options:
 L cyl_cart.rho er.esoln syn_cart.dat ltd.rhs le.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:    12349821927083.3      [d^T L e]
... frequency #   1 dot product #2:  (12349821927083.3,24227310671945.4)
 [e^T L^T d]
... frequency #   2 dot product #1:    1512447101104.82      [d^T L e]
... frequency #   2 dot product #2:  (1512447101104.82,-3974783707763.46)
 [e^T L^T d]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-A P: P and P^T**

serial (`MF/cart_cart/ser/P.log`):

```text
 Running job -A with command line options:
 P cyl_cart.rho dm_cyl_cart.rho er.esoln syn_cart.dat pte.rho pm.rhs fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:   2.431063429313182E-009 [e^T P m]
... frequency #   1 dot product #2:   2.431063429313176E-009 [m^T P^T e]
... frequency #   2 dot product #1:   1.670777244080227E-010 [e^T P m]
... frequency #   2 dot product #2:   1.670777244080231E-010 [m^T P^T e]
```

MPI, 3 ranks (`MF/cart_cart/mpi/P.log`):

```text
 Running job -A with command line options:
 P cyl_cart.rho dm_cyl_cart.rho er.esoln syn_cart.dat pte.rho pm.rhs fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:   2.431063429313182E-009 [e^T P m]
... frequency #   1 dot product #2:   2.431063429313176E-009 [m^T P^T e]
... frequency #   2 dot product #1:   1.670777244080227E-010 [e^T P m]
... frequency #   2 dot product #2:   1.670777244080231E-010 [m^T P^T e]
```

Verdict: ser PASS (rel 2.48e-15); mpi PASS (rel 2.48e-15); mpi vs ser PASS (rel 0.00e+00).

**-A S: S^-1 and S^-T**

serial (`MF/cart_cart/ser/S.log`):

```text
 Running job -A with command line options:
 S cyl_cart.rho br.rhs syn_cart.dat se.esoln fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:   7.581613538460247E-002 [b^T S^{-1} b]
... frequency #   1 dot product #2:   7.581613538460247E-002 [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:   7.879199523846796E-002 [b^T S^{-1} b]
... frequency #   2 dot product #2:   7.879199523846796E-002 [b^T (S^{-1})^T b]
```

MPI, 3 ranks (`MF/cart_cart/mpi/S.log`):

```text
 Running job -A with command line options:
 S cyl_cart.rho br.rhs syn_cart.dat se.esoln fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:   7.581613538460247E-002 [b^T S^{-1} b]
... frequency #   1 dot product #2:   7.581613538460247E-002 [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:   7.879199523846796E-002 [b^T S^{-1} b]
... frequency #   2 dot product #2:   7.879199523846796E-002 [b^T (S^{-1})^T b]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-g at solver tolerance 1e-10**

serial (`MF/cart_cart/ser/g.log`):

```text
 Running job -g with command line options:
 hs_cart.rho syn_cart.dat dm001_cart.rho fwd_tight.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.653980E+03 m2= 0.000000E+00 rms=  93.026769
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    104402.1
   Compute f(m0+dm)
 f(m0+dm): f= 8.666537E+03 m2= 2.573440E-06 rms=  93.094236
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.55708
  df/dm|_{m0} x dm:    12.55919
```

MPI, 3 ranks (`MF/cart_cart/mpi/g.log`):

```text
 Running job -g with command line options:
 hs_cart.rho syn_cart.dat dm001_cart.rho fwd_tight.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.653980E+03 m2= 0.000000E+00 rms=  93.026769
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    104402.1
   Compute f(m0+dm)
 f(m0+dm): f= 8.666537E+03 m2= 2.573440E-06 rms=  93.094236
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.55708
  df/dm|_{m0} x dm:    12.55919
```

Verdict: ser PASS (rel 1.68e-04); mpi PASS (rel 1.68e-04); mpi vs ser PASS (rel 0.00e+00).

**-g at the default tolerance 1e-7**

serial (`MF/cart_cart/ser/gdef.log`):

```text
 Running job -g with command line options:
 hs_cart.rho syn_cart.dat dm001_cart.rho fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.653920E+03 m2= 0.000000E+00 rms=  93.026445
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    104405.0
   Compute f(m0+dm)
 f(m0+dm): f= 8.666527E+03 m2= 2.573440E-06 rms=  93.094185
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.60778
  df/dm|_{m0} x dm:    12.56196
```

MPI, 3 ranks (`MF/cart_cart/mpi/gdef.log`):

```text
 Running job -g with command line options:
 hs_cart.rho syn_cart.dat dm001_cart.rho fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.653920E+03 m2= 0.000000E+00 rms=  93.026445
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    104405.0
   Compute f(m0+dm)
 f(m0+dm): f= 8.666527E+03 m2= 2.573440E-06 rms=  93.094185
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.60778
  df/dm|_{m0} x dm:    12.56196
```

Verdict: ser INFO (rel 3.65e-03); mpi INFO (rel 3.65e-03).

#### ifx + Intel MPI · MF · spherical, SFF on (default)

serial, `-F` (the refusal), the whole log, `MF/sph_on/ser/F.log`:

```text
 Copyright (c) 2004-2014 Oregon State University
 AUTHORS  Gary Egbert, Anna Kelbert & Naser Meqbel
 College of Earth, Ocean and Atmospheric Sciences

 Output information to files, and progress report to screen (default).
 Running job -F with command line options:
 cyl_sph.rho red_sph.dat pred.dat e.esoln fwd.ctrl

 I am a SERIAL version
  Error:
 This executable was built with the matrix-free forward formulation (MF) in sphe
 rical coordinates (BUILD_SPHERICAL), which does not work yet. Rebuild with -DFO
 RWARD_FORMULATION=SP2 (the default) or SP for spherical coordinates, or without
  -DBUILD_SPHERICAL for MF in Cartesian coordinates.
1
```

MPI, 3 ranks, `-F` (the refusal), the whole log, `MF/sph_on/mpi/F.log`:

```text
 Copyright (c) 2004-2014 Oregon State University
 AUTHORS  Gary Egbert, Anna Kelbert & Naser Meqbel
 College of Earth, Ocean and Atmospheric Sciences

 Output information to files, and progress report to screen (default).
 Running job -F with command line options:
 cyl_sph.rho red_sph.dat pred.dat e.esoln fwd.ctrl

 I am a PARALLEL version
 Master : ctrl%wFile_Sens n
 Master : ctrl%lambda    10.0000000000000
 Master : ctrl%eps   1.000000011686097E-007
 Master : ctrl%rFile_Cov n
 Master : ctrl%search NLCG
 Master : ctrl%output_level            3
 Master : ctrl%rFile_Model cyl_sph.rho
 Master : ctrl%rFile_Data red_sph.dat
 Master : ctrl%rFile_EMsoln n
 Master : ctrl%rFile_fwdCtrl fwd.ctrl
 Master : ctrl%rFile_invCtrl n
 Master : ctrl%rFile_Config n
 Master : ctrl%rFile_Prior n
 Master : ctrl%prefix n
 Master : ctrl%storeSolnsInfile  F
 Worker : ctrl%wFile_Sens n
  Error:
 This executable was built with the matrix-free forward formulation (MF) in sphe
 rical coordinates (BUILD_SPHERICAL), which does not work yet. Rebuild with -DFO
 RWARD_FORMULATION=SP2 (the default) or SP for spherical coordinates, or without
  -DBUILD_SPHERICAL for MF in Cartesian coordinates.
Abort(0) on node 2 (rank 2 in comm 0): application called MPI_Abort(MPI_COMM_WORLD, 0) - process 2
 Worker : ctrl%lambda    10.0000000000000
 Worker : ctrl%eps   1.000000011686097E-007
 Worker : ctrl%rFile_Cov n
 Worker : ctrl%search NLCG
 Worker : ctrl%output_level            3
 Worker : ctrl%rFile_Model cyl_sph.rho
 Worker : ctrl%rFile_Data red_sph.dat
 Worker : ctrl%rFile_EMsoln n
 Worker : ctrl%rFile_fwdCtrl fwd.ctrl
 Worker : ctrl%rFile_invCtrl n
 Worker : ctrl%rFile_Config n
 Worker : ctrl%rFile_Prior n
 Worker : ctrl%prefix n
 Worker : ctrl%storeSolnsInfile  F
  Error:
 This executable was built with the matrix-free forward formulation (MF) in sphe
 rical coordinates (BUILD_SPHERICAL), which does not work yet. Rebuild with -DFO
 RWARD_FORMULATION=SP2 (the default) or SP for spherical coordinates, or without
  -DBUILD_SPHERICAL for MF in Cartesian coordinates.
Abort(32758) on node 1 (rank 1 in comm 0): application called MPI_Abort(MPI_COMM_WORLD, 32758) - process 1
```

Verdict (ser refusal): PASS, stops at startup: MF does not work in spherical coordinates yet.

Verdict (mpi refusal): PASS, stops at startup: MF does not work in spherical coordinates yet.

#### ifx + Intel MPI · SP · Cartesian

**-A J: J and J^T**

serial (`SP/cart_cart/ser/J.log`):

```text
 Running job -A with command line options:
 J cyl_cart.rho dm_cyl_cart.rho syn_cart.dat jtd.rho jm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12881520.4033419      [d^T J m]
 dot product #2:    12881533.3082608      [m^T J^T d]
```

MPI, 3 ranks (`SP/cart_cart/mpi/J.log`):

```text
 Running job -A with command line options:
 J cyl_cart.rho dm_cyl_cart.rho syn_cart.dat jtd.rho jm.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12881520.4033419      [d^T J m]
 dot product #2:    12881533.3082608      [m^T J^T d]
```

Verdict: ser PASS (rel 1.00e-06); mpi PASS (rel 1.00e-06); mpi vs ser PASS (rel 0.00e+00).

**-A Q: Q and Q^T**

serial (`SP/cart_cart/ser/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_cart.rho dm_cyl_cart.rho syn_cart.dat qtd.rho qm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   1 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
... frequency #   2 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   2 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
```

MPI, 3 ranks (`SP/cart_cart/mpi/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_cart.rho dm_cyl_cart.rho syn_cart.dat qtd.rho qm.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   1 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
... frequency #   2 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   2 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-A L: L and L^T**

serial (`SP/cart_cart/ser/L.log`):

```text
 Running job -A with command line options:
 L cyl_cart.rho er.esoln syn_cart.dat ltd.rhs le.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:    12350679714843.2      [d^T L e]
... frequency #   1 dot product #2:  (12350679714843.2,24229395091267.6)
 [e^T L^T d]
... frequency #   2 dot product #1:    1509015552175.25      [d^T L e]
... frequency #   2 dot product #2:  (1509015552175.26,-3965766381582.20)
 [e^T L^T d]
```

MPI, 3 ranks (`SP/cart_cart/mpi/L.log`):

```text
 Running job -A with command line options:
 L cyl_cart.rho er.esoln syn_cart.dat ltd.rhs le.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:    12350679714843.2      [d^T L e]
... frequency #   1 dot product #2:  (12350679714843.2,24229395091267.6)
 [e^T L^T d]
... frequency #   2 dot product #1:    1509015552175.25      [d^T L e]
... frequency #   2 dot product #2:  (1509015552175.26,-3965766381582.20)
 [e^T L^T d]
```

Verdict: ser PASS (rel 6.63e-15); mpi PASS (rel 6.63e-15); mpi vs ser PASS (rel 0.00e+00).

**-A P: P and P^T**

serial (`SP/cart_cart/ser/P.log`):

```text
 Running job -A with command line options:
 P cyl_cart.rho dm_cyl_cart.rho er.esoln syn_cart.dat pte.rho pm.rhs fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:   2.431050735086044E-009 [e^T P m]
... frequency #   1 dot product #2:   2.431050735086036E-009 [m^T P^T e]
... frequency #   2 dot product #1:   1.670761449338337E-010 [e^T P m]
... frequency #   2 dot product #2:   1.670761449338334E-010 [m^T P^T e]
```

MPI, 3 ranks (`SP/cart_cart/mpi/P.log`):

```text
 Running job -A with command line options:
 P cyl_cart.rho dm_cyl_cart.rho er.esoln syn_cart.dat pte.rho pm.rhs fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:   2.431050735086044E-009 [e^T P m]
... frequency #   1 dot product #2:   2.431050735086036E-009 [m^T P^T e]
... frequency #   2 dot product #1:   1.670761449338337E-010 [e^T P m]
... frequency #   2 dot product #2:   1.670761449338334E-010 [m^T P^T e]
```

Verdict: ser PASS (rel 3.23e-15); mpi PASS (rel 3.23e-15); mpi vs ser PASS (rel 0.00e+00).

**-A S: S^-1 and S^-T**

serial (`SP/cart_cart/ser/S.log`):

```text
 Running job -A with command line options:
 S cyl_cart.rho br.rhs syn_cart.dat se.esoln fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:   7.581613538460247E-002 [b^T S^{-1} b]
... frequency #   1 dot product #2:   7.581613538460247E-002 [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:   7.879199523846796E-002 [b^T S^{-1} b]
... frequency #   2 dot product #2:   7.879199523846796E-002 [b^T (S^{-1})^T b]
```

MPI, 3 ranks (`SP/cart_cart/mpi/S.log`):

```text
 Running job -A with command line options:
 S cyl_cart.rho br.rhs syn_cart.dat se.esoln fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:   7.581613538460247E-002 [b^T S^{-1} b]
... frequency #   1 dot product #2:   7.581613538460247E-002 [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:   7.879199523846796E-002 [b^T S^{-1} b]
... frequency #   2 dot product #2:   7.879199523846796E-002 [b^T (S^{-1})^T b]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-g at solver tolerance 1e-10**

serial (`SP/cart_cart/ser/g.log`):

```text
 Running job -g with command line options:
 hs_cart.rho syn_cart.dat dm001_cart.rho fwd_tight.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.653980E+03 m2= 0.000000E+00 rms=  93.026769
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    104402.1
   Compute f(m0+dm)
 f(m0+dm): f= 8.666537E+03 m2= 2.573440E-06 rms=  93.094236
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.55718
  df/dm|_{m0} x dm:    12.55918
```

MPI, 3 ranks (`SP/cart_cart/mpi/g.log`):

```text
 Running job -g with command line options:
 hs_cart.rho syn_cart.dat dm001_cart.rho fwd_tight.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.653980E+03 m2= 0.000000E+00 rms=  93.026769
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    104402.1
   Compute f(m0+dm)
 f(m0+dm): f= 8.666537E+03 m2= 2.573440E-06 rms=  93.094236
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.55718
  df/dm|_{m0} x dm:    12.55918
```

Verdict: ser PASS (rel 1.59e-04); mpi PASS (rel 1.59e-04); mpi vs ser PASS (rel 0.00e+00).

**-g at the default tolerance 1e-7**

serial (`SP/cart_cart/ser/gdef.log`):

```text
 Running job -g with command line options:
 hs_cart.rho syn_cart.dat dm001_cart.rho fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.653921E+03 m2= 0.000000E+00 rms=  93.026451
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    104398.5
   Compute f(m0+dm)
 f(m0+dm): f= 8.666552E+03 m2= 2.573440E-06 rms=  93.094316
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.63115
  df/dm|_{m0} x dm:    12.55841
```

MPI, 3 ranks (`SP/cart_cart/mpi/gdef.log`):

```text
 Running job -g with command line options:
 hs_cart.rho syn_cart.dat dm001_cart.rho fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.653921E+03 m2= 0.000000E+00 rms=  93.026451
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    104398.5
   Compute f(m0+dm)
 f(m0+dm): f= 8.666552E+03 m2= 2.573440E-06 rms=  93.094316
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.63115
  df/dm|_{m0} x dm:    12.55841
```

Verdict: ser INFO (rel 5.79e-03); mpi INFO (rel 5.79e-03).

#### ifx + Intel MPI · SP · spherical, SFF on (default)

**-A J: J and J^T**

serial (`SP/sph_on/ser/J.log`):

```text
 Running job -A with command line options:
 J cyl_sph.rho dm_cyl_sph.rho syn_sph.dat jtd.rho jm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -A job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -A job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -A job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -A job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -A job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12891754.0839736      [d^T J m]
 dot product #2:    12891794.9247555      [m^T J^T d]
```

MPI, 3 ranks (`SP/sph_on/mpi/J.log`):

```text
 Running job -A with command line options:
 J cyl_sph.rho dm_cyl_sph.rho syn_sph.dat jtd.rho jm.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -A job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -A job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -A job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -A job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -A job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12891754.0839736      [d^T J m]
 dot product #2:    12891794.9247555      [m^T J^T d]
```

Verdict: ser PASS (rel 3.17e-06); mpi PASS (rel 3.17e-06); mpi vs ser PASS (rel 0.00e+00).

**-A Q: Q and Q^T**

serial (`SP/sph_on/ser/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_sph.rho dm_cyl_sph.rho syn_sph.dat qtd.rho qm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -A job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -A job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -A job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -A job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -A job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   1 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
... frequency #   2 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   2 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
```

MPI, 3 ranks (`SP/sph_on/mpi/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_sph.rho dm_cyl_sph.rho syn_sph.dat qtd.rho qm.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -A job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -A job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -A job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -A job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -A job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   1 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
... frequency #   2 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   2 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-A L: L and L^T**

serial (`SP/sph_on/ser/L.log`):

```text
 Running job -A with command line options:
 L cyl_sph.rho er.esoln syn_sph.dat ltd.rhs le.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: boundary conditions from a file (nested or RHS); the spherical_mt default does not apply
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:    2364661234527.85      [d^T L e]
... frequency #   1 dot product #2:  (2364661234527.79,33980272229683.9)
 [e^T L^T d]
... frequency #   2 dot product #1:    2095166703481.12      [d^T L e]
... frequency #   2 dot product #2:  (2095166703481.13,-9587015927831.17)
 [e^T L^T d]
```

MPI, 3 ranks (`SP/sph_on/mpi/L.log`):

```text
 Running job -A with command line options:
 L cyl_sph.rho er.esoln syn_sph.dat ltd.rhs le.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: boundary conditions from a file (nested or RHS); the spherical_mt default does not apply
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:    2364661234527.85      [d^T L e]
... frequency #   1 dot product #2:  (2364661234527.79,33980272229683.9)
 [e^T L^T d]
... frequency #   2 dot product #1:    2095166703481.12      [d^T L e]
... frequency #   2 dot product #2:  (2095166703481.13,-9587015927831.17)
 [e^T L^T d]
```

Verdict: ser PASS (rel 2.54e-14); mpi PASS (rel 2.54e-14); mpi vs ser PASS (rel 0.00e+00).

**-A P: P and P^T**

serial (`SP/sph_on/ser/P.log`):

```text
 Running job -A with command line options:
 P cyl_sph.rho dm_cyl_sph.rho er.esoln syn_sph.dat pte.rho pm.rhs fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: boundary conditions from a file (nested or RHS); the spherical_mt default does not apply
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:   2.469661652065699E-009 [e^T P m]
... frequency #   1 dot product #2:   2.469661652065702E-009 [m^T P^T e]
... frequency #   2 dot product #1:   1.778616531061460E-010 [e^T P m]
... frequency #   2 dot product #2:   1.778616531061484E-010 [m^T P^T e]
```

MPI, 3 ranks (`SP/sph_on/mpi/P.log`):

```text
 Running job -A with command line options:
 P cyl_sph.rho dm_cyl_sph.rho er.esoln syn_sph.dat pte.rho pm.rhs fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: boundary conditions from a file (nested or RHS); the spherical_mt default does not apply
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:   2.469661652065699E-009 [e^T P m]
... frequency #   1 dot product #2:   2.469661652065702E-009 [m^T P^T e]
... frequency #   2 dot product #1:   1.778616531061460E-010 [e^T P m]
... frequency #   2 dot product #2:   1.778616531061484E-010 [m^T P^T e]
```

Verdict: ser PASS (rel 1.35e-14); mpi PASS (rel 1.35e-14); mpi vs ser PASS (rel 0.00e+00).

**-A S: S^-1 and S^-T**

serial (`SP/sph_on/ser/S.log`):

```text
 Running job -A with command line options:
 S cyl_sph.rho br.rhs syn_sph.dat se.esoln fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: boundary conditions from a file (nested or RHS); the spherical_mt default does not apply
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:   7.581613538460247E-002 [b^T S^{-1} b]
... frequency #   1 dot product #2:   7.581613538460247E-002 [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:   7.879199523846796E-002 [b^T S^{-1} b]
... frequency #   2 dot product #2:   7.879199523846796E-002 [b^T (S^{-1})^T b]
```

MPI, 3 ranks (`SP/sph_on/mpi/S.log`):

```text
 Running job -A with command line options:
 S cyl_sph.rho br.rhs syn_sph.dat se.esoln fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: boundary conditions from a file (nested or RHS); the spherical_mt default does not apply
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:   7.581613538460247E-002 [b^T S^{-1} b]
... frequency #   1 dot product #2:   7.581613538460247E-002 [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:   7.879199523846796E-002 [b^T S^{-1} b]
... frequency #   2 dot product #2:   7.879199523846796E-002 [b^T (S^{-1})^T b]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-g at solver tolerance 1e-10**

serial (`SP/sph_on/ser/g.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd_tight.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -g job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -g job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -g job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -g job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -g job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.588489E+03 m2= 0.000000E+00 rms=  92.674102
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    102610.5
   Compute f(m0+dm)
 f(m0+dm): f= 8.600969E+03 m2= 2.573440E-06 rms=  92.741410
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.48007
  df/dm|_{m0} x dm:    12.48332
```

MPI, 3 ranks (`SP/sph_on/mpi/g.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd_tight.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -g job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -g job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -g job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -g job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -g job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.588489E+03 m2= 0.000000E+00 rms=  92.674102
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    102610.5
   Compute f(m0+dm)
 f(m0+dm): f= 8.600969E+03 m2= 2.573440E-06 rms=  92.741410
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.48007
  df/dm|_{m0} x dm:    12.48332
```

Verdict: ser PASS (rel 2.60e-04); mpi PASS (rel 2.60e-04); mpi vs ser PASS (rel 0.00e+00).

**-g at the default tolerance 1e-7**

serial (`SP/sph_on/ser/gdef.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -g job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -g job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -g job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -g job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -g job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.588489E+03 m2= 0.000000E+00 rms=  92.674102
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    102622.9
   Compute f(m0+dm)
 f(m0+dm): f= 8.600969E+03 m2= 2.573440E-06 rms=  92.741410
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.48007
  df/dm|_{m0} x dm:    12.48922
```

MPI, 3 ranks (`SP/sph_on/mpi/gdef.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -g job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -g job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -g job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -g job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -g job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.588489E+03 m2= 0.000000E+00 rms=  92.674102
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    102622.9
   Compute f(m0+dm)
 f(m0+dm): f= 8.600969E+03 m2= 2.573440E-06 rms=  92.741410
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.48007
  df/dm|_{m0} x dm:    12.48922
```

Verdict: ser INFO (rel 7.33e-04); mpi INFO (rel 7.33e-04).

#### ifx + Intel MPI · SP · spherical, SFF = .false.

**-A J: J and J^T**

serial (`SP/sph_off/ser/J.log`):

```text
 Running job -A with command line options:
 J cyl_sph.rho dm_cyl_sph.rho syn_sph.dat jtd.rho jm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12851574.3789092      [d^T J m]
 dot product #2:    12851608.9350917      [m^T J^T d]
```

MPI, 3 ranks (`SP/sph_off/mpi/J.log`):

```text
 Running job -A with command line options:
 J cyl_sph.rho dm_cyl_sph.rho syn_sph.dat jtd.rho jm.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12851574.3789092      [d^T J m]
 dot product #2:    12851608.9350917      [m^T J^T d]
```

Verdict: ser PASS (rel 2.69e-06); mpi PASS (rel 2.69e-06); mpi vs ser PASS (rel 0.00e+00).

**-A Q: Q and Q^T**

serial (`SP/sph_off/ser/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_sph.rho dm_cyl_sph.rho syn_sph.dat qtd.rho qm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   1 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
... frequency #   2 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   2 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
```

MPI, 3 ranks (`SP/sph_off/mpi/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_sph.rho dm_cyl_sph.rho syn_sph.dat qtd.rho qm.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   1 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
... frequency #   2 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   2 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-A L: L and L^T**

serial (`SP/sph_off/ser/L.log`):

```text
 Running job -A with command line options:
 L cyl_sph.rho er.esoln syn_sph.dat ltd.rhs le.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:    2364661234527.85      [d^T L e]
... frequency #   1 dot product #2:  (2364661234527.79,33980272229683.9)
 [e^T L^T d]
... frequency #   2 dot product #1:    2095166703481.12      [d^T L e]
... frequency #   2 dot product #2:  (2095166703481.13,-9587015927831.17)
 [e^T L^T d]
```

MPI, 3 ranks (`SP/sph_off/mpi/L.log`):

```text
 Running job -A with command line options:
 L cyl_sph.rho er.esoln syn_sph.dat ltd.rhs le.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:    2364661234527.85      [d^T L e]
... frequency #   1 dot product #2:  (2364661234527.79,33980272229683.9)
 [e^T L^T d]
... frequency #   2 dot product #1:    2095166703481.12      [d^T L e]
... frequency #   2 dot product #2:  (2095166703481.13,-9587015927831.17)
 [e^T L^T d]
```

Verdict: ser PASS (rel 2.54e-14); mpi PASS (rel 2.54e-14); mpi vs ser PASS (rel 0.00e+00).

**-A P: P and P^T**

serial (`SP/sph_off/ser/P.log`):

```text
 Running job -A with command line options:
 P cyl_sph.rho dm_cyl_sph.rho er.esoln syn_sph.dat pte.rho pm.rhs fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:   2.469661652065699E-009 [e^T P m]
... frequency #   1 dot product #2:   2.469661652065702E-009 [m^T P^T e]
... frequency #   2 dot product #1:   1.778616531061460E-010 [e^T P m]
... frequency #   2 dot product #2:   1.778616531061484E-010 [m^T P^T e]
```

MPI, 3 ranks (`SP/sph_off/mpi/P.log`):

```text
 Running job -A with command line options:
 P cyl_sph.rho dm_cyl_sph.rho er.esoln syn_sph.dat pte.rho pm.rhs fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:   2.469661652065699E-009 [e^T P m]
... frequency #   1 dot product #2:   2.469661652065702E-009 [m^T P^T e]
... frequency #   2 dot product #1:   1.778616531061460E-010 [e^T P m]
... frequency #   2 dot product #2:   1.778616531061484E-010 [m^T P^T e]
```

Verdict: ser PASS (rel 1.35e-14); mpi PASS (rel 1.35e-14); mpi vs ser PASS (rel 0.00e+00).

**-A S: S^-1 and S^-T**

serial (`SP/sph_off/ser/S.log`):

```text
 Running job -A with command line options:
 S cyl_sph.rho br.rhs syn_sph.dat se.esoln fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:   7.581613538460247E-002 [b^T S^{-1} b]
... frequency #   1 dot product #2:   7.581613538460247E-002 [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:   7.879199523846796E-002 [b^T S^{-1} b]
... frequency #   2 dot product #2:   7.879199523846796E-002 [b^T (S^{-1})^T b]
```

MPI, 3 ranks (`SP/sph_off/mpi/S.log`):

```text
 Running job -A with command line options:
 S cyl_sph.rho br.rhs syn_sph.dat se.esoln fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:   7.581613538460247E-002 [b^T S^{-1} b]
... frequency #   1 dot product #2:   7.581613538460247E-002 [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:   7.879199523846796E-002 [b^T S^{-1} b]
... frequency #   2 dot product #2:   7.879199523846796E-002 [b^T (S^{-1})^T b]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-g at solver tolerance 1e-10**

serial (`SP/sph_off/ser/g.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd_tight.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.531720E+03 m2= 0.000000E+00 rms=  92.367312
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    101103.7
   Compute f(m0+dm)
 f(m0+dm): f= 8.544101E+03 m2= 2.573440E-06 rms=  92.434308
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.38102
  df/dm|_{m0} x dm:    12.38288
```

MPI, 3 ranks (`SP/sph_off/mpi/g.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd_tight.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.531720E+03 m2= 0.000000E+00 rms=  92.367312
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    101103.7
   Compute f(m0+dm)
 f(m0+dm): f= 8.544101E+03 m2= 2.573440E-06 rms=  92.434308
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.38102
  df/dm|_{m0} x dm:    12.38288
```

Verdict: ser PASS (rel 1.50e-04); mpi PASS (rel 1.50e-04); mpi vs ser PASS (rel 0.00e+00).

**-g at the default tolerance 1e-7**

serial (`SP/sph_off/ser/gdef.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.531723E+03 m2= 0.000000E+00 rms=  92.367327
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    101106.7
   Compute f(m0+dm)
 f(m0+dm): f= 8.544140E+03 m2= 2.573440E-06 rms=  92.434517
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.41693
  df/dm|_{m0} x dm:    12.38501
```

MPI, 3 ranks (`SP/sph_off/mpi/gdef.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.531723E+03 m2= 0.000000E+00 rms=  92.367327
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    101106.7
   Compute f(m0+dm)
 f(m0+dm): f= 8.544140E+03 m2= 2.573440E-06 rms=  92.434517
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.41693
  df/dm|_{m0} x dm:    12.38501
```

Verdict: ser INFO (rel 2.58e-03); mpi INFO (rel 2.58e-03).

#### ifx + Intel MPI · SP2 · Cartesian

**-A J: J and J^T**

serial (`SP2/cart_cart/ser/J.log`):

```text
 Running job -A with command line options:
 J cyl_cart.rho dm_cyl_cart.rho syn_cart.dat jtd.rho jm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12881528.8148838      [d^T J m]
 dot product #2:    12880938.5062075      [m^T J^T d]
```

MPI, 3 ranks (`SP2/cart_cart/mpi/J.log`):

```text
 Running job -A with command line options:
 J cyl_cart.rho dm_cyl_cart.rho syn_cart.dat jtd.rho jm.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12881528.8148838      [d^T J m]
 dot product #2:    12880938.5062075      [m^T J^T d]
```

Verdict: ser PASS (rel 4.58e-05); mpi PASS (rel 4.58e-05); mpi vs ser PASS (rel 0.00e+00).

**-A Q: Q and Q^T**

serial (`SP2/cart_cart/ser/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_cart.rho dm_cyl_cart.rho syn_cart.dat qtd.rho qm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   1 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
... frequency #   2 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   2 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
```

MPI, 3 ranks (`SP2/cart_cart/mpi/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_cart.rho dm_cyl_cart.rho syn_cart.dat qtd.rho qm.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   1 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
... frequency #   2 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   2 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-A L: L and L^T**

serial (`SP2/cart_cart/ser/L.log`):

```text
 Running job -A with command line options:
 L cyl_cart.rho er.esoln syn_cart.dat ltd.rhs le.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:    12346576685857.1      [d^T L e]
... frequency #   1 dot product #2:  (12346576685857.2,24214898300008.4)
 [e^T L^T d]
... frequency #   2 dot product #1:    1504468456750.66      [d^T L e]
... frequency #   2 dot product #2:  (1504468456750.66,-3971780694359.94)
 [e^T L^T d]
```

MPI, 3 ranks (`SP2/cart_cart/mpi/L.log`):

```text
 Running job -A with command line options:
 L cyl_cart.rho er.esoln syn_cart.dat ltd.rhs le.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:    12346576685857.1      [d^T L e]
... frequency #   1 dot product #2:  (12346576685857.2,24214898300008.4)
 [e^T L^T d]
... frequency #   2 dot product #1:    1504468456750.66      [d^T L e]
... frequency #   2 dot product #2:  (1504468456750.66,-3971780694359.94)
 [e^T L^T d]
```

Verdict: ser PASS (rel 8.07e-15); mpi PASS (rel 8.07e-15); mpi vs ser PASS (rel 0.00e+00).

**-A P: P and P^T**

serial (`SP2/cart_cart/ser/P.log`):

```text
 Running job -A with command line options:
 P cyl_cart.rho dm_cyl_cart.rho er.esoln syn_cart.dat pte.rho pm.rhs fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:   2.431047421593601E-009 [e^T P m]
... frequency #   1 dot product #2:   2.431047421593594E-009 [m^T P^T e]
... frequency #   2 dot product #1:   1.670783515269506E-010 [e^T P m]
... frequency #   2 dot product #2:   1.670783515269515E-010 [m^T P^T e]
```

MPI, 3 ranks (`SP2/cart_cart/mpi/P.log`):

```text
 Running job -A with command line options:
 P cyl_cart.rho dm_cyl_cart.rho er.esoln syn_cart.dat pte.rho pm.rhs fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:   2.431047421593601E-009 [e^T P m]
... frequency #   1 dot product #2:   2.431047421593594E-009 [m^T P^T e]
... frequency #   2 dot product #1:   1.670783515269506E-010 [e^T P m]
... frequency #   2 dot product #2:   1.670783515269515E-010 [m^T P^T e]
```

Verdict: ser PASS (rel 5.41e-15); mpi PASS (rel 5.41e-15); mpi vs ser PASS (rel 0.00e+00).

**-A S: S^-1 and S^-T**

serial (`SP2/cart_cart/ser/S.log`):

```text
 Running job -A with command line options:
 S cyl_cart.rho br.rhs syn_cart.dat se.esoln fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:   7.581613538460247E-002 [b^T S^{-1} b]
... frequency #   1 dot product #2:   7.581613538460247E-002 [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:   7.879199523846796E-002 [b^T S^{-1} b]
... frequency #   2 dot product #2:   7.879199523846796E-002 [b^T (S^{-1})^T b]
```

MPI, 3 ranks (`SP2/cart_cart/mpi/S.log`):

```text
 Running job -A with command line options:
 S cyl_cart.rho br.rhs syn_cart.dat se.esoln fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:   7.581613538460247E-002 [b^T S^{-1} b]
... frequency #   1 dot product #2:   7.581613538460247E-002 [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:   7.879199523846796E-002 [b^T S^{-1} b]
... frequency #   2 dot product #2:   7.879199523846796E-002 [b^T (S^{-1})^T b]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-g at solver tolerance 1e-10**

serial (`SP2/cart_cart/ser/g.log`):

```text
 Running job -g with command line options:
 hs_cart.rho syn_cart.dat dm001_cart.rho fwd_tight.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.653980E+03 m2= 0.000000E+00 rms=  93.026769
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    104401.6
   Compute f(m0+dm)
 f(m0+dm): f= 8.666537E+03 m2= 2.573440E-06 rms=  93.094236
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.55709
  df/dm|_{m0} x dm:    12.55897
```

MPI, 3 ranks (`SP2/cart_cart/mpi/g.log`):

```text
 Running job -g with command line options:
 hs_cart.rho syn_cart.dat dm001_cart.rho fwd_tight.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.653980E+03 m2= 0.000000E+00 rms=  93.026769
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    104401.6
   Compute f(m0+dm)
 f(m0+dm): f= 8.666537E+03 m2= 2.573440E-06 rms=  93.094236
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.55709
  df/dm|_{m0} x dm:    12.55897
```

Verdict: ser PASS (rel 1.50e-04); mpi PASS (rel 1.50e-04); mpi vs ser PASS (rel 0.00e+00).

**-g at the default tolerance 1e-7**

serial (`SP2/cart_cart/ser/gdef.log`):

```text
 Running job -g with command line options:
 hs_cart.rho syn_cart.dat dm001_cart.rho fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.653943E+03 m2= 0.000000E+00 rms=  93.026570
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    104386.7
   Compute f(m0+dm)
 f(m0+dm): f= 8.666526E+03 m2= 2.573440E-06 rms=  93.094181
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.58367
  df/dm|_{m0} x dm:    12.00772
```

MPI, 3 ranks (`SP2/cart_cart/mpi/gdef.log`):

```text
 Running job -g with command line options:
 hs_cart.rho syn_cart.dat dm001_cart.rho fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: default of the Cartesian build (no namelist group sets the forward configuration)
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.653943E+03 m2= 0.000000E+00 rms=  93.026570
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    104386.7
   Compute f(m0+dm)
 f(m0+dm): f= 8.666526E+03 m2= 2.573440E-06 rms=  93.094181
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.58367
  df/dm|_{m0} x dm:    12.00772
```

Verdict: ser INFO (rel 4.80e-02); mpi INFO (rel 4.80e-02).

#### ifx + Intel MPI · SP2 · spherical, SFF on (default)

**-A J: J and J^T**

serial (`SP2/sph_on/ser/J.log`):

```text
 Running job -A with command line options:
 J cyl_sph.rho dm_cyl_sph.rho syn_sph.dat jtd.rho jm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -A job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -A job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -A job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -A job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -A job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12891753.9567011      [d^T J m]
 dot product #2:    12891493.9082127      [m^T J^T d]
```

MPI, 3 ranks (`SP2/sph_on/mpi/J.log`):

```text
 Running job -A with command line options:
 J cyl_sph.rho dm_cyl_sph.rho syn_sph.dat jtd.rho jm.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -A job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -A job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -A job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -A job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -A job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12891753.9567011      [d^T J m]
 dot product #2:    12891493.9082127      [m^T J^T d]
```

Verdict: ser PASS (rel 2.02e-05); mpi PASS (rel 2.02e-05); mpi vs ser PASS (rel 0.00e+00).

**-A Q: Q and Q^T**

serial (`SP2/sph_on/ser/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_sph.rho dm_cyl_sph.rho syn_sph.dat qtd.rho qm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -A job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -A job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -A job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -A job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -A job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   1 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
... frequency #   2 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   2 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
```

MPI, 3 ranks (`SP2/sph_on/mpi/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_sph.rho dm_cyl_sph.rho syn_sph.dat qtd.rho qm.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -A job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -A job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -A job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -A job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -A job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -A job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   1 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
... frequency #   2 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   2 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-A L: L and L^T**

serial (`SP2/sph_on/ser/L.log`):

```text
 Running job -A with command line options:
 L cyl_sph.rho er.esoln syn_sph.dat ltd.rhs le.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: boundary conditions from a file (nested or RHS); the spherical_mt default does not apply
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:    2338088976261.07      [d^T L e]
... frequency #   1 dot product #2:  (2338088976261.12,33968464543132.6)
 [e^T L^T d]
... frequency #   2 dot product #1:    2176961795254.33      [d^T L e]
... frequency #   2 dot product #2:  (2176961795254.33,-9631135297387.13)
 [e^T L^T d]
```

MPI, 3 ranks (`SP2/sph_on/mpi/L.log`):

```text
 Running job -A with command line options:
 L cyl_sph.rho er.esoln syn_sph.dat ltd.rhs le.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: boundary conditions from a file (nested or RHS); the spherical_mt default does not apply
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:    2338088976261.07      [d^T L e]
... frequency #   1 dot product #2:  (2338088976261.12,33968464543132.6)
 [e^T L^T d]
... frequency #   2 dot product #1:    2176961795254.33      [d^T L e]
... frequency #   2 dot product #2:  (2176961795254.33,-9631135297387.13)
 [e^T L^T d]
```

Verdict: ser PASS (rel 2.15e-14); mpi PASS (rel 2.15e-14); mpi vs ser PASS (rel 0.00e+00).

**-A P: P and P^T**

serial (`SP2/sph_on/ser/P.log`):

```text
 Running job -A with command line options:
 P cyl_sph.rho dm_cyl_sph.rho er.esoln syn_sph.dat pte.rho pm.rhs fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: boundary conditions from a file (nested or RHS); the spherical_mt default does not apply
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:   2.469658261417791E-009 [e^T P m]
... frequency #   1 dot product #2:   2.469658261417818E-009 [m^T P^T e]
... frequency #   2 dot product #1:   1.778616861164665E-010 [e^T P m]
... frequency #   2 dot product #2:   1.778616861164666E-010 [m^T P^T e]
```

MPI, 3 ranks (`SP2/sph_on/mpi/P.log`):

```text
 Running job -A with command line options:
 P cyl_sph.rho dm_cyl_sph.rho er.esoln syn_sph.dat pte.rho pm.rhs fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: boundary conditions from a file (nested or RHS); the spherical_mt default does not apply
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:   2.469658261417791E-009 [e^T P m]
... frequency #   1 dot product #2:   2.469658261417818E-009 [m^T P^T e]
... frequency #   2 dot product #1:   1.778616861164665E-010 [e^T P m]
... frequency #   2 dot product #2:   1.778616861164666E-010 [m^T P^T e]
```

Verdict: ser PASS (rel 1.09e-14); mpi PASS (rel 1.09e-14); mpi vs ser PASS (rel 0.00e+00).

**-A S: S^-1 and S^-T**

serial (`SP2/sph_on/ser/S.log`):

```text
 Running job -A with command line options:
 S cyl_sph.rho br.rhs syn_sph.dat se.esoln fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: boundary conditions from a file (nested or RHS); the spherical_mt default does not apply
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:   7.581613538460247E-002 [b^T S^{-1} b]
... frequency #   1 dot product #2:   7.581613538460247E-002 [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:   7.879199523846796E-002 [b^T S^{-1} b]
... frequency #   2 dot product #2:   7.879199523846796E-002 [b^T (S^{-1})^T b]
```

MPI, 3 ranks (`SP2/sph_on/mpi/S.log`):

```text
 Running job -A with command line options:
 S cyl_sph.rho br.rhs syn_sph.dat se.esoln fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: boundary conditions from a file (nested or RHS); the spherical_mt default does not apply
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:   7.581613538460247E-002 [b^T S^{-1} b]
... frequency #   1 dot product #2:   7.581613538460247E-002 [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:   7.879199523846796E-002 [b^T S^{-1} b]
... frequency #   2 dot product #2:   7.879199523846796E-002 [b^T (S^{-1})^T b]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-g at solver tolerance 1e-10**

serial (`SP2/sph_on/ser/g.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd_tight.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -g job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -g job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -g job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -g job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -g job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.588489E+03 m2= 0.000000E+00 rms=  92.674102
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    102610.3
   Compute f(m0+dm)
 f(m0+dm): f= 8.600969E+03 m2= 2.573440E-06 rms=  92.741410
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.48007
  df/dm|_{m0} x dm:    12.48349
```

MPI, 3 ranks (`SP2/sph_on/mpi/g.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd_tight.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -g job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -g job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -g job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -g job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -g job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.588489E+03 m2= 0.000000E+00 rms=  92.674102
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    102610.3
   Compute f(m0+dm)
 f(m0+dm): f= 8.600969E+03 m2= 2.573440E-06 rms=  92.741410
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.48007
  df/dm|_{m0} x dm:    12.48349
```

Verdict: ser PASS (rel 2.74e-04); mpi PASS (rel 2.74e-04); mpi vs ser PASS (rel 0.00e+00).

**-g at the default tolerance 1e-7**

serial (`SP2/sph_on/ser/gdef.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -g job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -g job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -g job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -g job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -g job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.588489E+03 m2= 0.000000E+00 rms=  92.674102
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    102510.3
   Compute f(m0+dm)
 f(m0+dm): f= 8.600969E+03 m2= 2.573440E-06 rms=  92.741410
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.48007
  df/dm|_{m0} x dm:    11.89037
```

MPI, 3 ranks (`SP2/sph_on/mpi/gdef.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> secondary field formulation (SFF)
       why: default for MT data in spherical coordinates in a -g job: the spherical_mt preset (no namelist group sets the forward configuration)
       preset                  = 'spherical_mt'          default: MT data, spherical coordinates (this build), -g job
       primary_model           = 'average'               default: MT data, spherical coordinates (this build), -g job
       primary_model_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_field           = 'compute'               default: MT data, spherical coordinates (this build), -g job
       primary_field_file      = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_source_file     = 'none'                  default: MT data, spherical coordinates (this build), -g job
       primary_normalization   = 'auto' (-> 'modem')     default: MT data, spherical coordinates (this build), -g job
       &primary1d (every computed primary): primary_solver = 'S1' (default)
         source_convention = 'auto' (-> EGBERTKELBERT2012_MODEM) (default)
         average_rule = 'boundary' (default)
       source: the MT plane-wave preset (use a), rotated to the model centre
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.588489E+03 m2= 0.000000E+00 rms=  92.674102
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    102510.3
   Compute f(m0+dm)
 f(m0+dm): f= 8.600969E+03 m2= 2.573440E-06 rms=  92.741410
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.48007
  df/dm|_{m0} x dm:    11.89037
```

Verdict: ser INFO (rel 4.96e-02); mpi INFO (rel 4.96e-02).

#### ifx + Intel MPI · SP2 · spherical, SFF = .false.

**-A J: J and J^T**

serial (`SP2/sph_off/ser/J.log`):

```text
 Running job -A with command line options:
 J cyl_sph.rho dm_cyl_sph.rho syn_sph.dat jtd.rho jm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12851571.2044455      [d^T J m]
 dot product #2:    12851087.7334849      [m^T J^T d]
```

MPI, 3 ranks (`SP2/sph_off/mpi/J.log`):

```text
 Running job -A with command line options:
 J cyl_sph.rho dm_cyl_sph.rho syn_sph.dat jtd.rho jm.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators J and J^T
 dot product #1:    12851571.2044455      [d^T J m]
 dot product #2:    12851087.7334849      [m^T J^T d]
```

Verdict: ser PASS (rel 3.76e-05); mpi PASS (rel 3.76e-05); mpi vs ser PASS (rel 0.00e+00).

**-A Q: Q and Q^T**

serial (`SP2/sph_off/ser/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_sph.rho dm_cyl_sph.rho syn_sph.dat qtd.rho qm.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   1 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
... frequency #   2 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   2 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
```

MPI, 3 ranks (`SP2/sph_off/mpi/Q.log`):

```text
 Running job -A with command line options:
 Q cyl_sph.rho dm_cyl_sph.rho syn_sph.dat qtd.rho qm.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators Q and Q^T
... frequency #   1 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   1 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
... frequency #   2 dot product #1:   0.000000000000000E+000 [d^T Q m]
... frequency #   2 dot product #2:   0.000000000000000E+000 [m^T Q^T d]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-A L: L and L^T**

serial (`SP2/sph_off/ser/L.log`):

```text
 Running job -A with command line options:
 L cyl_sph.rho er.esoln syn_sph.dat ltd.rhs le.dat fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:    2338088976261.07      [d^T L e]
... frequency #   1 dot product #2:  (2338088976261.12,33968464543132.6)
 [e^T L^T d]
... frequency #   2 dot product #1:    2176961795254.33      [d^T L e]
... frequency #   2 dot product #2:  (2176961795254.33,-9631135297387.13)
 [e^T L^T d]
```

MPI, 3 ranks (`SP2/sph_off/mpi/L.log`):

```text
 Running job -A with command line options:
 L cyl_sph.rho er.esoln syn_sph.dat ltd.rhs le.dat fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators L and L^T
... frequency #   1 dot product #1:    2338088976261.07      [d^T L e]
... frequency #   1 dot product #2:  (2338088976261.12,33968464543132.6)
 [e^T L^T d]
... frequency #   2 dot product #1:    2176961795254.33      [d^T L e]
... frequency #   2 dot product #2:  (2176961795254.33,-9631135297387.13)
 [e^T L^T d]
```

Verdict: ser PASS (rel 2.15e-14); mpi PASS (rel 2.15e-14); mpi vs ser PASS (rel 0.00e+00).

**-A P: P and P^T**

serial (`SP2/sph_off/ser/P.log`):

```text
 Running job -A with command line options:
 P cyl_sph.rho dm_cyl_sph.rho er.esoln syn_sph.dat pte.rho pm.rhs fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:   2.469658261417791E-009 [e^T P m]
... frequency #   1 dot product #2:   2.469658261417818E-009 [m^T P^T e]
... frequency #   2 dot product #1:   1.778616861164665E-010 [e^T P m]
... frequency #   2 dot product #2:   1.778616861164666E-010 [m^T P^T e]
```

MPI, 3 ranks (`SP2/sph_off/mpi/P.log`):

```text
 Running job -A with command line options:
 Optional ModEM namelist: 'namelist.modem.nl' was found! Reading...
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   1.57826467523269                1           2 Ex
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators P and P^T
... frequency #   1 dot product #1:   2.469658261417791E-009 [e^T P m]
... frequency #   1 dot product #2:   2.469658261417818E-009 [m^T P^T e]
... frequency #   2 dot product #1:   1.778616861164665E-010 [e^T P m]
... frequency #   2 dot product #2:   1.778616861164666E-010 [m^T P^T e]
```

Verdict: ser PASS (rel 1.09e-14); mpi PASS (rel 1.09e-14); mpi vs ser PASS (rel 0.00e+00).

**-A S: S^-1 and S^-T**

serial (`SP2/sph_off/ser/S.log`):

```text
 Running job -A with command line options:
 S cyl_sph.rho br.rhs syn_sph.dat se.esoln fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:   7.581613538460247E-002 [b^T S^{-1} b]
... frequency #   1 dot product #2:   7.581613538460247E-002 [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:   7.879199523846796E-002 [b^T S^{-1} b]
... frequency #   2 dot product #2:   7.879199523846796E-002 [b^T (S^{-1})^T b]
```

MPI, 3 ranks (`SP2/sph_off/mpi/S.log`):

```text
 Running job -A with command line options:
 S cyl_sph.rho br.rhs syn_sph.dat se.esoln fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
 Symmetry test for operators S^{-1} and (S^{-1})^T
... frequency #   1 dot product #1:   7.581613538460247E-002 [b^T S^{-1} b]
... frequency #   1 dot product #2:   7.581613538460247E-002 [b^T (S^{-1})^T b]
... frequency #   2 dot product #1:   7.879199523846796E-002 [b^T S^{-1} b]
... frequency #   2 dot product #2:   7.879199523846796E-002 [b^T (S^{-1})^T b]
```

Verdict: ser PASS (rel 0.00e+00); mpi PASS (rel 0.00e+00); mpi vs ser PASS (rel 0.00e+00).

**-g at solver tolerance 1e-10**

serial (`SP2/sph_off/ser/g.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd_tight.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.531720E+03 m2= 0.000000E+00 rms=  92.367312
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    101103.7
   Compute f(m0+dm)
 f(m0+dm): f= 8.544101E+03 m2= 2.573440E-06 rms=  92.434308
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.38106
  df/dm|_{m0} x dm:    12.38295
```

MPI, 3 ranks (`SP2/sph_off/mpi/g.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd_tight.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.531720E+03 m2= 0.000000E+00 rms=  92.367312
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    101103.7
   Compute f(m0+dm)
 f(m0+dm): f= 8.544101E+03 m2= 2.573440E-06 rms=  92.434308
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.38106
  df/dm|_{m0} x dm:    12.38295
```

Verdict: ser PASS (rel 1.53e-04); mpi PASS (rel 1.53e-04); mpi vs ser PASS (rel 0.00e+00).

**-g at the default tolerance 1e-7**

serial (`SP2/sph_off/ser/gdef.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd.ctrl
 I am a SERIAL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.531773E+03 m2= 0.000000E+00 rms=  92.367595
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    100993.6
   Compute f(m0+dm)
 f(m0+dm): f= 8.544092E+03 m2= 2.573440E-06 rms=  92.434255
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.31884
  df/dm|_{m0} x dm:    11.78477
```

MPI, 3 ranks (`SP2/sph_off/mpi/gdef.log`):

```text
 Running job -g with command line options:
 hs_sph.rho syn_sph.dat dm001_sph.rho fwd.ctrl
 I am a PARALLEL version
 Forward configuration, per transmitter type in the data (namelist &forward, &forward_<type>):
   MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)
       why: &forward: SFF = .false.
   The resolved configuration is written to namelist.resolved.nl; used as namelist.modem.nl, it gives the same.
   Compute f(m0)
    f(m0): f= 8.531773E+03 m2= 0.000000E+00 rms=  92.367595
   Compute df/dm|_{m0}
   | df/dm|_{m0} |:    100993.6
   Compute f(m0+dm)
 f(m0+dm): f= 8.544092E+03 m2= 2.573440E-06 rms=  92.434255
Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]
  f(m0+dm) - f(m0):    12.31884
  df/dm|_{m0} x dm:    11.78477
```

Verdict: ser INFO (rel 4.53e-02); mpi INFO (rel 4.53e-02).
