# Bug fixes to propagate upstream

This lists the fixes to pre-existing bugs made on the `spherical-sff` branch while working on
the internally computed 1D primary. They are independent of the SFF changes, so they can go to
upstream (`magnetotellurics/ModEM`, `main` and `develop`) before the rest of the branch does.

Each entry says:
- what was wrong, and who is affected;
- the commit, and whether it holds only the fix ("pure") or the fix mixed with other work
  ("mixed", with the exact files or hunks to take);
- how it was checked.

"Upstream" below was checked against `upstream/main` and `upstream/develop` on 2026-12-26.
A bug marked "present upstream" still has its pristine code there.

To carry a fix over:
- a pure commit: `git cherry-pick <commit>` (drop the `docs/` and `testing/` parts if they
  are not wanted upstream);
- a mixed commit: `git diff <commit>^ <commit> -- <files> | git apply`, then commit.

## ModEM (`magnetotellurics/ModEM`)

| # | Bug | Commit | Kind | Upstream |
|---|---|---|---|---|
| 1 | The grid as read from a model file has no origin | `c0af2ec6` | pure | present |
| 2 | The nested-BC path crashes: `bAll` is never allocated | `c0af2ec6` | pure | present |
| 3 | ifx rejects `modelParam_IO_Binary.f90` (error #6645) | `6bfb0b8e` | mixed | present |
| 4 | LOG10 conversions use a single-precision `log(10.)` | `41a680a7` | pure | present |
| 6 | The `-N` namelist template does not run: `&settings` gets `CovType`, which the reader rejects | `5e96df46` | pure | `develop` only |
| 7 | The `&io` reader reports "section '&forward' was read" | `5e96df46` | pure | `develop` only |
| 8 | With mixed transmitter types, a transmitter reuses the previous one's RHS (`b0`) | `ee55c24a` | pure | present |
| 9 | With ifx, the `-N` namelist template does not run: long lines wrap | `9c08c336` | pure | present |
| 10 | MPI `-M` (and MPI `-A J`): J m is linearized about the wrong field, so it is ~0 | `6c5f3fcf` | pure | `develop` only |
| 11 | MPI, boundary values from a file: the workers unpack yZMax into xZMax | `481aec7f` | pure | present |
| 12 | MPI, boundary values from a file: a worker's solve starts from its previous task's solution | `481aec7f` | pure | present |
| 13 | `deall_sensMatrix` loops over `dm` with unset bounds: ifx crashes in the cleanup of `-S` | `48422788` | pure | present |
| 14 | MF: an interior source on the boundary edges is kept in the reduced system: `Jmult` is wrong (the 0.3 % MF `-A J` asymmetry), and an SFF solve stalls | `051a0510` | pure | present |
| 15 | MF `BICG`: a solve that never improves on its start returns x = 0, and reads `rerr(0)` | `ec6bb908` | pure | present |
| 16 | Real data (`Off_Diagonal_Rho_Phase`, `Phase_Tensor`) are written with a wrong format and azimuth order: ModEM reads its own files with Hx = Hy, and `-T` gives NaN | `6e0aa26e` | pure | present |

### 1. The grid as read from a model file has no origin

- **Files:** `f90/3D_MT/modelParam/modelParamIO/modelParam_IO_WS.f90`,
  `modelParam_IO_Mackie.f90`.
- **Bug:** `read_modelParam_ws` calls `update_airlayers`, which runs `setup_grid`, *before* it
  reads the origin line. `grid%ox` and `grid%oy` end up set, but `xEdge`, `yEdge`, `xCenter`,
  `yCenter` are computed without them: `xEdge(1) = 0`. `read_modelParam_mackie` never calls
  `setup_grid` at all.
- **Who is affected:** anything that uses the grid as read rather than a `copy_grid` copy,
  because `copy_grid` reruns `setup_grid`. The solver, metric elements and data functionals
  work on copies and are not affected (serial and MPI). Nested BCs are affected:
  `interpolate_BC_from_E_soln` takes its sample points from the main grid, so the boundary
  values are sampled at points shifted by (−ox, −oy). On the cylinder test model the nested
  solution differs from the original by up to 1.8e-2 (Cartesian) and 2.2e-2 (spherical);
  with the fix, by up to 8e-5. A model with lateral structure near its edges would be hit
  harder.
- **Fix:** `read_modelParam_ws` reruns `setup_grid` after it reads the origin and `rotdeg`;
  `read_modelParam_mackie` calls `setup_grid`.
- **Checks:** all non-nested forward responses byte-identical to the pristine code (gfortran
  and ifx); the nest gates below. The Mackie change is compiled but untested, for lack of a
  test model in that format.

### 2. The nested-BC path crashes: `bAll` is never allocated

- **Files:** `f90/3D_MT/ForwardSolver.f90` (`unpack_BC_from_file`), `f90/Mod3DMT.f90`.
- **Bug:** `unpack_BC_from_file(bAll)` needs `bAll` allocated, and nothing allocates it on the
  nested-BC path (serial and MPI), nor on the MPI workers for the RHS-file and E0-file BC
  paths. The run segfaults in `initSolver` (`bAll%combs(iTx)`).
- **Fix:** `unpack_BC_from_file(grid, bAll)` creates `bAll` itself; the callers in
  `Mod3DMT.f90` pass the grid.
- **Checks:** a model nested in its own E solution (`testing/SFF/check_nest.sh`, cases
  `nest_cart_cyl` and `nest_sph_cyl_U`) reproduces the original run to ≤ 8.3e-5 (gfortran),
  ≤ 2.1e-5 (gfortran MPI np=4), ≤ 9.5e-5 (ifx). Before the fix it crashed.
- **Note:** fixes 1 and 2 are in the same commit; the nest test needs both.

### 3. ifx rejects `modelParam_IO_Binary.f90` (error #6645)

- **File:** `f90/3D_MT/modelParam/modelParamIO/modelParam_IO_Binary.f90`.
- **Bug:** `writeVec_modelParam_binary` and `readVec_modelParam_binary` are separate module
  procedures declared as plain `subroutine`. gfortran accepts this; ifx stops with error #6645.
- **Fix:** declare them `module subroutine` (2 lines).
- **Commit:** `6bfb0b8e` is mixed (Step 0). Take only this file:
  `git diff 6bfb0b8e^ 6bfb0b8e -- f90/3D_MT/modelParam/modelParamIO/modelParam_IO_Binary.f90`.
- **Checks:** builds with gfortran and ifx.

### 4. LOG10 conversions use a single-precision `log(10.)`

- **File:** `f90/3D_MT/modelParam/ModelSpace.f90` (`setType_modelParam`).
- **Bug:** conversions between LOG10 and LOGE or LINEAR multiply or divide by `log(10.)`, a
  default-real (single-precision) constant with a relative error of 1.4e-8. A LOG10 model is
  off by about 1.4e-8·|log10 σ| in log conductivity after each conversion.
- **Who is affected:** every model read or written as LOG10. LOGE and LINEAR models are not.
- **Fix:** `log(10.0d0)` in all six places.
- **Effect:** results for LOG10 models change by about 1e-8 relative. That is far below
  any data error, but it means LOG10 runs are not byte-identical to before.
- **Checks:** the per-layer averages of a LOG10 copy of the cylinder model match an
  independent double-precision reference to 1.2e-14 (ifx 9.6e-15), the same as the LOGE and
  LINEAR copies; before the fix, 2.2e-8. All regression cases (LOGE models) are
  byte-identical, on gfortran and ifx.

### 6. The `-N` namelist template does not run

- **File:** `f90/UserCtrl.f90` (`gen_nml_section_settings`, `process_nml_section_settings`).
- **Bug:** the reader's `&settings` namelist has `output_level, covariance_type`; the writer
  (`-N`) still writes `CovType = 1`. Reading the generated `namelist.modem.nl` stops with
  "Cannot match namelist object name covtype", so the template cannot be used as written.
  The reader also tests `covariance_type` without initializing it when the key is absent.
- **Who is affected:** anyone who runs with the file that `-N` writes (on `develop`; `main`
  reads `CovType` and is consistent).
- **Fix:** the writer writes `covariance_type = 'AR'`; the reader initializes
  `covariance_type = 'AR'` before the read.
- **Checks:** the spherical `-N` template, run unchanged on the cylinder, reads every section
  and gives data identical to a run without a namelist; regression cases
  unchanged.

### 7. The `&io` reader reports the wrong section

- **File:** `f90/UserCtrl.f90` (`process_nml_section_io`).
- **Bug:** after reading `&io` it prints "Optional namelist section '&forward' was read!".
- **Fix:** the message says `&io`.
- **Checks:** none needed beyond the log text.

### 8. With mixed transmitter types, a transmitter reuses the previous one's RHS

- **File:** `f90/3D_MT/ForwardSolver.f90` (`fwdSetup`).
- **Bug:** `b0` is a saved module variable (`SensComp.f90`, `Main_MPI.f90`), and `fwdSetup`
  builds it only `if (.not. b0%allocated)`, i.e. once, for the first transmitter. Every later
  transmitter keeps the first one's layout (whether a source and a BC are carried, the number
  of polarizations) and whatever values the previous transmitter left. MT, CSEM and SFF
  overwrite what they use, but a TIDE transmitter without a `<id>.source` file sets neither
  its source nor its BC, so it solves with the previous transmitter's BC or source.
- **Who is affected:** data files with more than one transmitter type (e.g. MT and TIDE).
  Single-type runs are not.
- **Fix:** rebuild `b0` when the transmitter changes (`b0%tx /= iTx`). Within one
  transmitter (the MPI workers' modes) nothing changes.
- **Effect:** a TIDE transmitter without a source file now has a zero source and zero BC
  (zero field), whatever comes before it. Results for single-type data are unchanged.
- **Checks:** on MT + TIDE data (the cylinder, legacy BCs), the TIDE field was nonzero and
  depended on the preceding transmitter (130 % between two runs that differ only in the MT
  mechanism); with the fix it is zero in both, and the MT data equal an MT-only run. B1, B2
  and the nested cases are byte-identical; gfortran and ifx.

### 9. With ifx, the `-N` namelist template does not run

- **File:** `f90/UserCtrl.f90` (the `gen_nml_section_*` writers).
- **Bug:** the template lines are written list-directed, `write(nl_fid, *)`. ifx wraps
  list-directed records at 80 columns, so a longer line (on `main` and `develop`, the 147-column
  `CovType` comment in `&settings`) continues on the next line outside the comment. Reading
  the file then stops with "too many values for NAMELIST variable". gfortran does not wrap.
- **Who is affected:** anyone who runs with the template an ifx build writes.
- **Fix:** write each line with the `'(a)'` format. The lines lose list-directed output's
  leading blank, which the namelist reader does not need.
- **Checks:** the `-N` templates of the ifx spherical and Cartesian builds run unchanged and give
  data identical to the runs without a namelist (spherical) and to the B1 baseline
  (Cartesian); the gfortran templates do too.

### 10. MPI `Jmult` is linearized about the wrong field

- **File:** `f90/MPI/Main_MPI.f90` (`Master_job_Jmult`).
- **Bug:** after the workers return the perturbation fields `eAll_out` (S⁻¹ P m), the master
  calls `Lmult(eAll_out%solns(iper), m, eAll_out%solns(iper), d1)` and
  `Qmult(eAll_out%solns(iper), m, mHat, d2)`. The first argument of both is the background
  field e0 (the serial `Jmult_TX`: `Lmult(e0, sigma0, e, d1)`, `Qmult(e0, ...)`); here it is
  the perturbation field, so the impedances are linearized about a field of size ~|δe|, and
  J m comes out ~1e-14 instead of ~1e-4 (relative difference 1 at every datum).
- **History:** `main` has `eAll%solns(iper)`, the right field when the caller passes `eAll`
  (an optional argument, absent in `-M`). `develop`'s `34e7fdbf` ("Fix -M by correctly
  initalizing eAll_temp") made the background `eAll_temp` (from `eAll` or a forward solve)
  but then passed `eAll_out` in its place.
- **Who is affected:** `-M` under MPI on `develop`, and anything that calls
  `Master_job_Jmult`: MPI `-A J`, `-S` (its Jmult half) and the DCG inversion (NLCG and LBFGS
  use only Jᵀd). Serial runs are not affected.
- **Fix:** `eAll_temp%solns(iper)` in both calls.
- **Checks:** MPI `-M` now equals serial (Step 7, `run_step7.sh`, np = 2, 3, 5); MPI `-A J`
  equals serial (`run_adjoint_matrix.sh`).

### 11. MPI workers unpack the yZMax boundary face into xZMax

- **File:** `f90/3D_MT/Sub_MPI.f90` (`UnPack_boundary_para_vec`).
- **Bug:** the master packs the 12 boundary faces of each (transmitter, mode) in order, ending
  with xZMax, yZMax. The workers unpack the last one into `cb%xZMax` again. So on every worker,
  xZMax holds the yZMax values and yZMax keeps its initial values (zero).
- **Who is affected:** MPI runs whose boundary values come from a file, which the master sends
  to the workers through `BC_from_file`: nested BCs (`read_E0_from_File`), an RHS file
  (`BC_FROM_RHS_FILE`), and an E-field file with a job other than `-E` (`BC_FROM_E0_FILE`,
  for example `-A L`, `-A P`). Serial runs and runs with BCs computed internally are not
  affected.
- **Fix:** unpack into `cb%yZMax`.
- **Checks:** together with #12, MPI `-A L` and `-A P` with a random field file (the `-A e`
  output) give the same numbers as serial to every printed digit, where they differed by 2e-3
  and 16 % (`run_adjoint_matrix.sh`).

### 12. MPI, boundary values from a file: the solve starts from the previous task's solution

- **File:** `f90/3D_MT/ForwardSolver.f90` (`fwdSetup`, MT case).
- **Bug:** `FWDSolve3D` starts from the field it is given. With BCs computed internally,
  `ComputeBC` puts the 1D starting field there, in serial and in MPI alike. With BCs from a
  file, nothing does: serial starts each transmitter from zero, but an MPI worker starts from
  its previous task's solution. The results agree only to the solver tolerance (1e-7), so MPI
  does not reproduce serial and depends on the task order.
- **Who is affected:** the same runs as #11. The difference is at the solver tolerance, but an
  ill-conditioned background (random boundary values in `-A L`, `-A P`) magnifies it to 2e-3
  and 16 %.
- **Fix:** with BCs from a file, set the starting field to zero (`call zero(e0%pol(j))`), as
  serial already has it; serial results do not change.
- **Checks:** serial `-A L`, `-A P`, `-A S` give the same numbers before and after; MPI equals
  serial (see #11).

### 13. `deall_sensMatrix` loops over `dm` with unset bounds

- **File:** `f90/SENS/SensMatrix.f90` (`deall_sensMatrix`).
- **Bug:** the loop that frees `sens%v(i)%dm(j,k)` runs to the locals `nComp` and `nSite`,
  which are never set (the constructor stores the sizes in `sens%v(i)%nComp`, `%nSite`).
  With ifx their values are garbage. With `/check:all`, "Subscript #2 of the array DM has value 12
  which is greater than the upper bound of 11". In a release build, `deall_modelParam`
  works on memory past the array and the run ends with an access violation.
- **Who is affected:** every job that builds the full Jacobian (`-S`, the `calcJ` jobs), with
  ifx, at the cleanup after all the output is written. gfortran's garbage happens to be
  harmless here; the code is wrong with any compiler.
- **Fix:** take the bounds from `sens%v(i)%nComp` and `sens%v(i)%nSite`.
- **Checks:** the ifx `/check:all` build runs `-S` to the end, and the release `-S` no longer
  crashes. The `-S` outputs are unchanged.

### 14. MF: an interior source on the boundary edges is kept in the reduced system

- **File:** `f90/3D_MT/FWD/EMsolve3D.f90` (`FWDSolve3D`).
- **Bug:** the MF system is reduced to the interior edges (the boundary values are the
  boundary conditions), but its right-hand side took the interior source `bRHS%s` on all the
  edges, boundary edges included. `MultA_N` never produces anything on the boundary edges, so
  the solver cannot reduce the residual below |b_B| / |b|. The divergence correction, from
  `Div` of the same source, is inconsistent with the system as well. SP and SP2 use the
  interior edges only (`s(EDGEi)`).
- **Who is affected:** every MF solve whose source is nonzero on the boundary edges:
  - `Jmult` (the linearized forward problem, source -i omega mu dsigma E) whenever the model
    perturbation reaches the model boundary, as it does in an inversion: `-M`, `-A J`, the
    Gauss-Newton (DCG) inversion. This is the 0.3 % MF `-A J` asymmetry on the Cartesian
    cylinder, recorded as KNOWN (inherited from `main`) in
    `docs/adjoint_gradient_test_report.md`: d^T J m was 1.29200e7 against m^T J^T d =
    1.28815e7; with the fix J m gives 1.28815e7 (4.5e-6, J^T d unchanged).
  - the secondary field formulation when the conductivity anomaly reaches the model boundary:
    on this branch, spherical MF on the cylinder + quarter-space model stalled (BICG at
    |b_B| / |b| = 0.129, 4560 iterations, data wrong by up to 100 %); upstream, SFF/CSEM with
    such a model.
  - Sources at data sites only (the adjoint solves of J^T) are interior and not affected.
- **Fix:** zero the source on the boundary edges (`setBC` with the zero `tempBC`), in the
  forward and the adjoint branch.
- **Checks:** spherical MF with the SFF on the cylinder: 932 iterations, and MF vs SP2 6e-6 (SP
  vs SP2 5e-6). Cartesian MF `-F` on the cylinder: data and `.esoln` byte-identical, same
  iterations and memory (no interior source). MF `-A J` on the Cartesian cylinder: from 2.98e-3
  (FAIL) to 4.5e-6, serial and MPI.

### 15. MF `BICG` returns x = 0 when no iteration improves on the start

- **File:** `f90/3D_MT/FWD/solver.f90` (`BICG`).
- **Bug:** BICG returns its best iterate `xmin` when it does not converge, but `xmin` was only
  set when an iteration reduced the residual below the starting one. If none did (a stalled
  restart, or a breakdown exit in the first iteration), it returned `xmin` as created, a zero
  vector, which threw away the starting guess, and it reported `rerr(imin)` with `imin = 0`,
  out of bounds (garbage such as 1.7e-321 in the log). SP's and SP2's solvers set `xmin = x`
  before the loop.
- **Who is affected:** MF BICG solves that stall or break down at once. Found with #14, where
  every second BICG call returned zero and the solve cycled.
- **Fix:** `xmin = x` before the loop; report the smallest residual as `rnormin/bnorm`.
- **Checks:** whenever an iteration improves (`imin` >= 1), `rnormin/bnorm` equals `rerr(imin)`
  exactly: Cartesian MF `-F` on the cylinder is byte-identical, same iterations and memory.

### 16. Real data are written with a wrong format and azimuth order

- **File:** `f90/3D_MT/DataIO_ASCII.f90` (the writer of `Off_Diagonal_Rho_Phase` and
  `Phase_Tensor`).
- **Bug:** the format `'(a8,3es15.6,4f9.3)'` has three `es` fields for two values (value,
  error), so the Hx azimuth was written into the third. The azimuths were also written as Hx,
  Ex, Hy, Ey, while the header and the reader have Hx, Hy, Ex, Ey. With the default azimuths
  (0, 90, 0, 90) a predicted file reads back as Hx = Hy = 0 and Ex = Ey = 90, so the horizontal
  B matrix at every site is singular (`dataResp`, `BB(1,1) = BB(2,2)/det`).
- **Who is affected:** anyone who reads real data that ModEM wrote: `-T` on a `-F` result, or an
  inversion of synthetic data of these types. The adjoint source is NaN ("b in BICG contains
  NaNs") and `-T` exits with no output. Files written by other tools are read correctly. In
  files written before the fix, the HyAzi and ExAzi columns hold Ex and Hy.
- **Fix:** `'(a8,2es15.6,4f9.3)'`, and the azimuths in the order Hx, Hy, Ex, Ey.
- **Checks:** found with a `-ffpe-trap=invalid` build. On `develop-fixes` (gfortran, SP2): `-F`
  on the cylinder writes `0 90 0 90`, and `-T` on its output runs for all five MT data types,
  with every adjoint solve converged and a finite, nonzero Jᵀd in every cell (before: NaN for
  the two real types).

## ModEM-global1d (`upstream/global1d`) and ModEM-global

| # | Bug | Where | Upstream |
|---|---|---|---|
| 5 | `deall_modelParam` frees an undefined pointer | `48a42112` (ModEM's `f90/GLOBAL` copy); ModEM-global1d `ba049732` | present |

### 5. `deall_modelParam` frees an undefined pointer

- **File:** `EARTH/modelParam/modeldef.f90` in ModEM-global1d (ModEM's copy:
  `f90/GLOBAL/modelParam/modeldef.f90`). ModEM-global's `modeldef` differs from global1d's
  only by `nModes`, so it most likely has the same bug.
- **Bug:** `deall_modelParam` runs `deallocate(P%crust%cond, STAT=status)` whenever
  `P%allocated` is set. `modelShell_t%cond` has no `=> null()`, and nothing allocates it when
  a `.prm` is read. `STAT=` does not protect against an undefined pointer.
- **Who is affected:** any `modelParam_t` that is not a static. FWD1D is not affected,
  because its variables are main-program statics, which start zeroed. A stack-local one
  (ModEM's Primary1D) crashed in `free()` in about half of the release runs.
- **Fix:** default-initialize the pointers and flags of `modelShell_t` and `modelParam_t`
  (`cond => null()`, `variable = .false.`, `allocated = .false.`; `F`, `L`, `c`, `rho0`,
  `grid` `=> null()`).
- **Status:** in ModEM as part of the mixed commit `48a42112` (take
  `f90/GLOBAL/modelParam/modeldef.f90` only, then copy the edit to global1d's
  `EARTH/modelParam/modeldef.f90`). In ModEM-global1d: `ba049732` on `global1d` (pushed
  2026-12-27).
- **Checks:** with the patched global1d, FWD1D's parity tests (ModEM Step 2 suite, 102/102)
  pass; ModEM's Primary1D no longer crashes (Step 3 and 4 suites, gfortran and ifx).

## Found, not fixed

Known pre-existing problems that were left alone. They are here so that they are not
rediscovered.

- **`PI` is wrong in the 11th decimal** (`f90/UTILS/math_constants.f90`):
  `PI = 3.14159265357898` (true value …358979, digits transposed), an error of 1.1e-11.
  global1d has the same constant, so the two codes agree. Fixing it would change every
  spherical result slightly.
- **Debug builds stop before a case runs.** `-ffpe-trap=zero` traps a `1/dz` in
  `update_airlayers` → `copy_grid` → `setup_grid`, before the air `dz` are set;
  `-fcheck=pointer` traps `size(txDict)` on an unassociated pointer in `update_txDict`. Both
  are harmless in release builds.
- **File-name arguments are `character(80)`**, so long paths are cut off without a warning.

## Not upstream bugs

- `USER_CTRL_N_STRINGS` one too high (38 for 37) was fixed in `b129b78d`. It came from the
  namelist work merged into this branch; `upstream/develop` already has 37.
