# Implementation plan: internally computed 1D primary for SFF (spherical ModEM)

**Companion to:** [SFF_internal_primary_design.md](SFF_internal_primary_design.md) (design; §0 is
authoritative). This file is the step-by-step build and test plan, plus a results log.
**Branch:** `spherical-sff` (from `802ba091`).
**global1d source of truth:** `ModEM-global1d` at `bb4af1b0`.
**Status:** revised 2026-12-25 (second review). The Step 0 design is decided (§2.3). Only the
default for arbitrary sources (Q-b) and the `stop` cleanup (D-F) are still open. No code has
changed yet.
**Running notes** (decisions, findings, conventions, for people and for Claude):
[SFF_internal_primary_notes.md](SFF_internal_primary_notes.md).

**Decisions so far (2026-12-25):**
- Depth averaging is a volume-weighted mean of log σ.
- The primary solver defaults to S1, with S2 as a cross-check.
- Do **not** copy-and-rename global1d's support modules. Reconcile them with ModEM's shared
  modules, which they intentionally reuse. `field1d.f90`, `field1d_s2.f90` and
  `output_convention.f90` keep their names.
- global1d's model-parameter stack goes into a new `f90/GLOBAL/`, with the same file layout and
  file names. The modules get a `global_` prefix, and `ModelSpace` becomes `GlobalModelSpace`
  (§2.3 D-A).
- `GridDef` is merged into ModEM's as a superset (D-B).
- `coordFlip` and `GridCalcS` are driven by the conventions, with a `field`/`metric` argument
  (D-C).
- Use global1d's copies of `ModelSpace` and `GridDef` for now. A diff against `ModEM-global` comes
  later.
- The regional and global ModEM codes must stay convention-compatible.
- `Primary1D` is based on `FWD1D.f90` and keeps all of its options.
- Relax the `FORCE_SPHERICAL` guard, and explain to the user what each spherical mode does.
- Spherical coordinates have two uses:
  - (a) **MT with preset sources**
  - (b) **arbitrary external sources**, which are used unmodified
- Build and test with both toolchains.

Each step ends with three things:
1. Both builds (Cartesian `Mod3DMT_SP2`, spherical `Mod3DMT_SP2_SPH`) compile with **both
   toolchains** (§1).
2. The regression checks pass against the baselines from the pristine commit (Step 1).
3. The step's own accuracy tests pass on both toolchains.

Commit only after all three. Record the results in §11.

---

## 1. Toolchains and test conventions

**Two independent toolchains.** Every build and test runs on both.

| | WSL (Ubuntu 24.04) | Windows (native) |
|---|---|---|
| Compiler | gfortran 13.3 | Intel `ifx` (oneAPI) |
| MPI | OpenMPI (`mpif90`, `mpirun`) | Intel MPI (`mpiexec`) |
| Build | cmake + make, `build-test/gnu-<cfg>/` | VS 2022 CMake via `CMakePresets.json` (`windows-base`), `build-test/intel-<cfg>/` |
| Shell | `wsl bash testing/SFF/run_stepN.sh` | `testing/SFF/run_stepN.ps1`, run after `setvars.bat` |

- Configurations, `<cfg>`:
  - `cart`: SP2, Release
  - `sph`: plus `BUILD_SPHERICAL`/`FORCE_SPHERICAL`
  - `sph-dbg`: Debug, with gfortran `-fcheck=all -ffpe-trap=invalid,zero,overflow` and
    ifx `/check:all /fpe:0`
  - `*-mpi` from Step 7 on
- The existing `build*/` and `debug*/` directories are not touched.
- **Cross-compiler gate:** for any output, gfortran and ifx agree within rel ≤ 1e-10 for primary
  fields and within the solver tolerance for 3D solves. This is reported at every step. A
  disagreement is treated as a bug (uninitialized memory, a precision issue, or undefined
  behaviour) until shown otherwise.

**Harness** (`testing/SFF/`, committed):
- the `run_stepN.{sh,ps1}` drivers
- `compare_dat.py`: Z, tipper and ρa/φ per site and period, giving max and median relative
  difference, sign agreement and the worst sites, with an optional plot of profiles
- `compare_esoln.py`: per component and per (period, mode), max and RMS relative difference;
  it reuses global1d's `testing/read_esoln.py`
- generators for the reduced templates, 1D `.rho` files, rotated `.prm` files, and a copy of a
  spherical model with its origin moved
- Large models (`Halfspace*.rho`, `CylinderModel*.rho`) are referenced through `$TESTDATA`,
  which points at `debug-serial/CylinderModel/`.
- The Python scripts use the WSL `python3` with numpy.

**Reduced templates:** 3 periods and about 50 sites: a north-south and an east-west profile through
the cylinder, plus near-1D sites far from it. The full 6-period templates run at the end of
Steps 5 and 6.

**Origin variants** for every Cartesian-vs-spherical test:
- **(E):** the spherical region moved to the equator. The grids are nearly equivalent there, so
  this is the tight comparison.
- **(U):** the file's own USA origin, the realistic case.

**Tolerances.** A run that misses a tolerance stops the step until it's explained.

| Comparison | Expected | Why |
|---|---|---|
| Regression (path should not change) | identical (`.dat` text; `.esoln` rel 0) per toolchain | same operations |
| ModEM-built `field1d` vs standalone global1d `FWD1D` | rel ≤ 1e-12 (same compiler) | same code |
| In-memory `eAllPrimary` vs FWD1D `.esoln` (same grid and coefficients) | rel ≤ 1e-12 | tests the grid view, remap and normalization |
| SFF with σ = σ₁ᴅ (null test) | `dE` = 0 exactly | `b0 = 0` |
| Spherical SFF halfspace vs analytic plane-wave Z | ≤ 0.1% (T ≤ 1000 s) | only curvature, O(δ/R) |
| Cartesian halfspace vs analytic Z | ~1–2% | known Cartesian discretization |
| Spherical SFF vs Cartesian, near-1D sites, (E) | ≤ 2% \|Z\|, ≤ 1° phase | grid differences and curvature |
| Spherical SFF vs Cartesian, anomaly sites | ≤ 5% \|Z\|, a few degrees of phase (refined in Step 5) | 0.09° vs 10 km cells |
| gfortran vs ifx | ≤ 1e-10 primary; solver tolerance for 3D | different compilers |
| MPI vs serial | rel ≤ 1e-12 | same arithmetic |

---

## 2. Step 0: reconcile the shared modules and add `f90/GLOBAL/`

### 2.1 What the new code needs

| global1d file | `use`s | Status in ModEM |
|---|---|---|
| `EARTH/FWD/field1d.f90` *(new)* | `utilities`, `polpak`, `griddef`, `sg_vector` | — |
| `EARTH/FWD/field1d_s2.f90` *(new)* | `field1d`, `griddef`, `sg_vector`, `math_constants`, `utilities` | — |
| `EARTH/FWD/output_convention.f90` *(new)* | `math_constants`, `sg_vector` | — |
| `FWD1D.f90` → becomes `Primary1D.f90` | the above plus `ModelSpace` (global1d's) | becomes `GlobalModelSpace` (D-A, D-D) |
| global1d `EARTH/ModelSpace.f90` and `EARTH/modelParam/*` | `griddef` (`nzAir`, `nzCrust`, `nzEarth`, `z`, `ph`, `th`, `r`, `dr`, `dt`), `sg_scalar` (`rscalar` operations), `file_units`, `utilities`, `MPI_declaration` (under `#ifdef MPI`) | becomes `f90/GLOBAL/` (D-A) |

What the three new files use from the shared modules:
- **from `grid_t`:** `nx`, `ny`, `nz`, `ph`, `th`, `r`, `dp`, `dt`, `dr`
- **from `cvector`:** `x`, `y`, `z`, `gridType`, plus `create_cvector` and `zero_cvector`
- **from `utilities`:** `errStop`, `find_index`, `timer_t`, `reset_time`, `elapsed_time`

### 2.2 Module-by-module comparison (ModEM `f90/` vs global1d)

| Module | Result |
|---|---|
| `math_constants` | **identical**: `EARTH_R = 6371`, `KM2M`, `MU_0`, `PI` |
| `polpak` | **identical** |
| `utilities` | ModEM is a **superset**. The used routines have identical signatures, and `timer_t` is identical. ModEM's `errStop` calls `ModEM_abort` (MPI-safe) instead of `stop`, which is better. No edits. |
| `sg_vector` | ModEM is a **superset**: it adds the optional `place_holder` argument to `create_cvector` and error-checked I/O. No edits. |
| `sg_scalar`, `sg_spherical`, `elements` | Not used by the new files. `sg_spherical` differs only in `stop` vs `errStop`. No edits. |
| `file_units` | global1d adds `ioQRESP = 26` (Q/C-response output); unit 26 is unused in ModEM. **Add it.** The other units FWD1D uses (`ioPrm`, `ioGrd`, `ioE`, `ioMdl`, …) have the same numbers. |
| `sg_scalar` | Used by the global model stack (`create`, `deall`, `zero`, `add`, `subtract`, `linComb`, `scMult`, `scMultAdd` of `rscalar`). The files differ by 172 lines; the signatures are checked in Step 0 (T0.6). |
| `griddef` (`3D_MT/GridDef.f90`) | **Two different `grid_t` layouts:** global1d's is global notation (`nx` = φ, `ny` = θ colatitude N→S, `ph`/`th` in radians, `r` in km, Mackie `x`/`y`/`z`, `nzCrust`); ModEM's is MT notation (`nx` = latitude S→N, `dx`/`xEdge` in degrees, depth in m). `create_grid`/`deall_grid`/`copy_grid` have the same names with different signatures. Resolved by D-B. |
| `coordFlip` (`sg_spherical`), `GridCalcS` | Come from the global branch (`KELBERT2006` conventions). They only transpose x↔y (the reversals are commented out), while global1d's validated remap also reverses θ and r and negates components. Resolved by D-C. |
| global1d `ModelSpace` stack (`modeldef`, `modelmap`, `paramfunc`, `model_operators`) | Not in ModEM. `ModelSpace` and `modelParam_t`/`read_modelParam` clash by name with ModEM's 3D model. Resolved by D-A. |
| `ModEM-global` vs global1d | `modelmap`, `model_operators`, `paramfunc`, `GridCalc`, `sg_spherical`, `sg_vector` and `utilities` are identical. `modeldef` differs only by global1d's `nModes`; `ModelSpace` (103 lines) and `GridDef` (28 lines) need the later diff. |

### 2.3 Resolved design (decided 2026-12-25)

Guiding principle: the regional spherical code (this branch) and the **global branch**
(`ModEM-global`, grid conventions `KELBERT2006`, to be revived later) must share modules and convert
grids and fields between their conventions correctly. global1d's copies are the reference for now.
A three-way diff against `ModEM-global` comes later (§10).

**D-A. New directory `f90/GLOBAL/`, mirroring global1d's and global's `EARTH/` layout.** File names
are unchanged. Only module names change, and only inside the model-parameter stack:

| File (path under `f90/GLOBAL/`) | From global1d | Module name in ModEM |
|---|---|---|
| `ModelSpace.f90` | `EARTH/ModelSpace.f90` | `GlobalModelSpace` |
| `modelParam/modeldef.f90` | `EARTH/modelParam/modeldef.f90` | `global_modeldef` |
| `modelParam/modelmap.f90` | `EARTH/modelParam/modelmap.f90` | `global_modelmap` |
| `modelParam/model_operators.f90` | `EARTH/modelParam/model_operators.f90` | `global_model_operators` |
| `modelParam/paramfunc.f90` | `EARTH/modelParam/paramfunc.f90` | `global_paramfunc` (no clash; renamed for consistency) |
| `modelParam/model_operators_MPI.inc` | same | include file, copied unchanged (note ¹) |
| `FWD/field1d.f90` | `EARTH/FWD/field1d.f90` | `field1d` (unchanged) |
| `FWD/field1d_s2.f90` | `EARTH/FWD/field1d_s2.f90` | `field1d_s2` (unchanged) |
| `FWD/output_convention.f90` | `EARTH/FWD/output_convention.f90` | `output_convention` (unchanged) |

- **Only `module` and `use` lines change.** Type and procedure names inside stay as in global1d and
  the global branch (`modelParam_t`, `read_modelParam`, …), so the files remain diffable.
- Fortran links types and procedures under their module's name, so only the module names have to
  differ. A scope that needs both model types renames on `use` (standard Fortran 90; works in
  gfortran and ifx):
  `use GlobalModelSpace, only: globalModelParam_t => modelParam_t, read_globalModelParam => read_modelParam`.
- **Reviving the global branch:** its INV and SENS code says `use ModelSpace`. A three-line wrapper,
  `module ModelSpace; use GlobalModelSpace; end module`, compiled only in a global build, re-exports
  everything with no changes to that code.
- ¹ `model_operators_MPI.inc` defines `create_model_param_place_holder`, `Pack_model_para_values`
  and `Unpack_model_para_values`. ModEM's 3D `ModelParam_MPI.inc` has the same names, but they are
  module-scoped, so they don't clash. **Decided: the file is copied unchanged** (same file name
  and routine names).
- **MPI module name mismatch:** global `model_operators.f90` has `use MPI_declaration` under
  `#ifdef MPI`, but ModEM's module is `Declaration_MPI`. It becomes `use Declaration_MPI`, and every
  variable used in the `.inc` is checked against ModEM's `Declaration_MPI`. That check matters
  only in Step 7 builds, but must compile in Step 0's `-mpi` smoke builds.

**D-B. `GridDef`: one `griddef` module, a superset of global1d's (a necessary exception to the
mirrored file layout).**
- `field1d`, `field1d_s2` and `global_modeldef` all do `use griddef`, and module names must be
  unique. So global1d's `GridDef.f90` can't be added as a second file. Its contents are **merged
  into `3D_MT/GridDef.f90`**.
- The merged `grid_t` gets global1d's fields:
  - `ph`, `th`, `r`, `dp`, `dt`, `dr`
  - the Mackie-format `x`, `y`, `z`
  - `nzCrust`, default 0
  - These are pointers, unassociated by default.

  ModEM's existing fields (`dx`, `xEdge`, `ox`, …) are unchanged, and `geometry` is common to both.
  The global model stack uses `nzAir`, `nzCrust`, `nzEarth`, `z`, `ph`, `th`, `r`, `dr`, `dt` and
  `allocated`; the new FWD files use `ph`, `th`, `r`, `dp`, `dt`, `dr`, `nx`, `ny` and `nz`.
- Routines:
  - `deall_grid` and `copy_grid` are extended to cover all fields.
  - `create_grid` becomes a **generic**: `create_grid_regional(Nx,Ny,NzAir,NzEarth,grid)` (today's)
    and `create_grid_global(nx,ny,nz,grid)` (global1d's). They differ in argument count, so callers
    stay unchanged.
  - global1d's `read_grid` (`.grd`) is added unchanged. No `read_grid` exists in 3D ModEM. In this
    branch it is only for the global branch and for tests (T0.3); `Primary1D` takes its grid from
    the ModEM model.
- A `grid_t` is in **one** convention at a time, recorded in a new `grid%coords_convention` field.
  `field1d` and the global model stack run on a **global-convention view** of the ModEM grid,
  built by `setup_global_grid` (D-C). Existing regional grids are untouched.

**D-C. Convention-driven `coordFlip` and `GridCalcS` (replaces transpose-only).**
- A small set of *geometric* conventions is defined from global1d's `output_convention_t` (axis
  order, θ direction, r direction), and both grid families are labelled with it:
  - global branch: `KELBERT2006`'s geometry (x=φ, y=θ colatitude N→S, z=r)
  - regional ModEM: `EGBERTKELBERT2012_MODEM`'s geometry (x=latitude S→N, y=φ, z=depth)
- The time-convention and normalization parts of a preset play no role in grid geometry.
- `coordFlip_rvector`, `coordFlip_rscalar` and a new `coordFlip_cvector` take
  `(E, E1, from_conv, to_conv, kind)`, where **`kind` is `'field'` or `'metric'`**. They apply
  exactly the steps that differ between the two conventions:
  - **axis swap:** a transpose, as today
  - **θ reversal:** reverse index 2, as in `reverse_theta_index`
  - **r reversal:** reverse index 3
  - For `kind='field'`, each reversal also negates the matching component (θ̂ or r̂ flips), the
    same matched pair as `apply_output_convention`.
  - For `kind='metric'` (lengths, areas, volumes) nothing is negated.
- **One implementation of the index steps:** `output_convention.f90`'s `reverse_theta_index` and
  `reverse_r_index` (and FWD1D's `transpose_12_reverse_3`) become thin calls into the same
  routines, so the field remap and the grid remap can't drift apart.
- **`GridCalcS`:** every `coordFlip` call (all ~20 are on metric elements) passes its conventions
  and `kind='metric'`. The local `x/y/z` arrays (`y = (90 − xEdge)·π/180`, …) come from
  `setup_global_grid`, not hand-built. If GridCalcS's element routines need the global code's
  N→S colatitude order, the same convention steps provide it.
  - Its header warns about the −½-shift dual-grid convention. Changing the index direction can
    move a boundary element, so this change is gated by T0.4 (bitwise or 1e-14 identical
    elements).
- **`setup_global_grid(grid, ggrid)`** (in `GridCalcS`) builds the global-convention view (`nx`↔`ny`
  swapped, `th` N→S in radians, `r` in km) from the regional grid using the same steps. It is
  exactly what `read_grid` would give for the same mesh (T0.3).
- `Primary1D` brings the field back to the regional grid with `coordFlip_cvector(...,
  from=<native solver convention>, to=EGBERTKELBERT2012_MODEM geometry, kind='field')`, followed
  by `apply_output_convention`'s non-geometric steps (time convention, normalization).
  T3.2 checks this against FWD1D's validated `.esoln` writer.

**D-D. `.prm` input via `GlobalModelSpace`.** `Primary1D` reads the layered `.prm` and the source
`.prm` with the global `read_modelParam` and `getParamValues_modelParam`, exactly as FWD1D does.
The earlier idea of separate readers is dropped.

**D-E. FWD1D's default convention.** The committed `FWD1D.f90` has `OUTPUT_CONVENTION = 'LWS'`,
while its comments say `EGBERTKELBERT2012_MODEM`. ModEM's defaults are explicit for each use:

| Use | Convention | Value rescale |
|---|---|---|
| (a) MT, preset source | `EGBERTKELBERT2012_MODEM` | `'modem'` (D3) |
| (b) arbitrary external source | `source_convention`, default **`'LWS'`** (Q-b) | `'none'`: unmodified |

**D-F. Small items.**
- `file_units` gets `ioQRESP = 26`.
- `Primary1D` uses `EARTH_R*KM2M` instead of the literal 6371e3.
- The 5 bare `stop 1` calls in `output_convention.f90` become `errStop`, here and upstream in
  global1d (**approved**).

**Q-b (decided): arbitrary sources, use (b).**
- No rotation, no fake pole, no √2 change, no `1/(iωμ₀G)`.
- Only the convention bookkeeping, so the fields land on ModEM's edges in `e^{−iωt}`.
- Any number of modes; never on by default.
- Default `source_convention = 'LWS'`. To be revisited when work on arbitrary sources starts.

### 2.4 Step 0 edits and tests

**Edits:**
1. `f90/GLOBAL/` as in D-A: copied from global1d `bb4af1b0`, with module renames and the
   `Declaration_MPI` fix, and a `README.md` (provenance, rename recipe, the three-line
   global-branch wrapper).
2. `3D_MT/GridDef.f90` superset (D-B).
3. Convention-driven `coordFlip` with `kind`, and the GridCalcS rewiring plus `setup_global_grid`
   (D-C). The shared index-step routines live in `output_convention.f90` or in `sg_spherical`,
   whichever has no circular dependency.
4. `file_units` (D-F).
5. CMake: compile `GLOBAL/` (the model stack and FWD) **only in the spherical build**, and add
   `f90/GLOBAL/modelParam` to the include path for the `.inc`. Makefiles if still used.
   Nothing calls into `GLOBAL/` yet.

**Tests (both toolchains):**
- T0.1 Cartesian, spherical, spherical-dbg and `-mpi` builds all compile.
- T0.2 Regression against the Step 1 baselines B1–B3: identical.
- T0.3 Grid-view test: `setup_global_grid` on the USA 0.25° ModEM grid equals `read_grid` on
  `MTsource/USA.0.25x0.25.grd`, for every field (rel ≤ 1e-14). Edge centres computed both ways
  name the same physical points.
- T0.4 Metric invariance: dump `V_E`, `l_E`, `S_E`, `V_F`, `l_F`, `S_F`, `V_N`, `V_C` from the
  pristine and the new `GridCalcS`: identical, or at most 1e-14.
- T0.5 `coordFlip` unit tests:
  - a round trip from either convention through the other is the identity
  - `kind='field'` negates exactly the reversed components; `kind='metric'` negates none
  - `coordFlip_cvector` to the regional geometry plus `apply_output_convention`'s non-geometric
    steps reproduces global1d's `.esoln` writer remap bitwise on a small random field
- T0.6 `GlobalModelSpace` reads `layered.prm`, `halfspace.prm`, `MTsource.3per.prm` and
  `MTsource.3per3mode.prm` into the same values as standalone global1d.
- T0.7 Coexistence: a test program uses ModEM's `ModelSpace` and `GlobalModelSpace` together
  (with renaming), builds and runs under gfortran and ifx. This confirms there are no `.mod` or
  link clashes.

---

## 3. Step 1: baselines (pristine code) and harness

- Build the baseline binaries from **`802ba091`**, using a `git worktree` at
  `../ModEM-baseline`, with both toolchains. This keeps the baselines valid whatever the order
  of the edits.
- Write the harness (§1). Find out the units of `grid%ox`/`oy` and whether they mark the corner
  or the centre (needed for the rotation centre).
- Baselines, per toolchain, stored in `testing/SFF/baseline/<toolchain>/`:
  - B1 Cartesian `-F` on Halfspace and Cylinder (reduced template)
  - B2 Spherical `-F` on Halfspace+Spherical and Cylinder+Spherical, (E) and (U), SFF off
  - B3 The existing file-primary `-E` test (`debug/run_E_tests.sh`, 2-mode case)
  - B4 The analytic plane-wave halfspace Z
- **Test:** log B1 vs B4, B2 vs B1, and gfortran vs ifx for B1 and B2. These set the reference
  accuracy before anything changes.

---

## 4. Step 2: the `Primary1D` stub (from FWD1D)

### 4.1 Implement
- `field1d.f90`, `field1d_s2.f90` and `output_convention.f90` are already in `f90/GLOBAL/FWD/`
  (Step 0).
- Add `f90/3D_MT/Primary1D.f90`, derived from `FWD1D.f90` and compiled in both builds. It uses
  `GlobalModelSpace` with renamed imports (D-A), and `setup_global_grid` plus the convention-driven
  `coordFlip_cvector` (D-C) in place of FWD1D's grid reading and `.esoln` remap.
  `primary1D_available()` is `gridCoords == SPHERICAL`. The physics calls sit inside
  `#ifdef BUILD_SPHERICAL`.

### 4.2 FWD1D options kept in `Primary1D`
In FWD1D these are compile-time parameters and command-line arguments. In ModEM they become
`&primary1d` namelist keys, plus the `&forward` keys from the design:

| FWD1D option | `Primary1D` key | Default for (a) MT preset | Default for (b) arbitrary |
|---|---|---|---|
| `SOLVER` S1/S2 | `primary_solver` | S1 | S1 |
| `OUTPUT_CONVENTION` presets | `source_convention` and `primary_normalization` (design §0.3) | `EGBERTKELBERT2012_MODEM` + `'modem'` | per Q-b + `'none'` |
| radial normalization (via the preset) | follows the preset | — | — |
| `OUTPUT_FORMAT` MODEM/GLOBAL/OFF | `primary_output` (dump the computed primary) | off | off |
| `ESOLN_OUTPUT` ALL/PER_PERIOD/PER_PERIOD_MODE | reuses ModEM's `esoln_output` | as set | as set |
| `OUTPUT_SURFACE` | `primary_surface_output` | off | off |
| `OUTPUT_QRESPONSE` (`ioQRESP`) | `primary_qresponse_output` | off | off |
| layered model file (argument 1) | `primary_model_file`, or `'average'` | `'average'` | `'average'` |
| source file (argument 2) | `primary_source_file` (`&forward` or `&forward_<type>`; `external_source_file` until after Step 5); empty, `n` or `none` means the preset MT source | preset | **required** |
| grid file (argument 3) | not a `Primary1D` input: the grid is always the ModEM model's, via `setup_global_grid`. `read_grid` stays available in `griddef` for the global branch and tests (D-B). | — | — |
| fake-pole centre (arguments 5 and 6) | none: no namelist key. `primary1d_cfg_t%fake_center` is set only by the unit tests, for FWD1D parity (T2.3). The grid and the data are never moved (design §0.5) | off | off |

### 4.3 Spherical modes and the relaxed guard (decision 4)
- CMake: `BUILD_SPHERICAL` no longer requires `FORCE_SPHERICAL`. It prints a `STATUS` explanation
  instead:
  - MT runs default to SFF with an exact 1D primary and preset l=1 sources.
  - Arbitrary sources need `primary_source_file` and are used unmodified.
  - `SFF=.false.` restores the legacy quasi-1D boundary conditions, which are approximate.

  `-DFORCE_SPHERICAL` is accepted for backward compatibility but has no effect.
- At run time, the spherical build prints a short banner. It names the mode in use ((a), (b), or
  legacy BC) and says where the source came from (preset, rotated to a centre; or file, unmodified),
  and which normalization was applied.

### 4.4 Tests
- T2.1 Both builds × both toolchains compile. Regression against B1–B3 is identical.
- T2.2 The ModEM-built `field1d` and `field1d_s2`, called through `Primary1D` with the FWD1D
  defaults, match standalone `FWD1D` (same compiler) within rel ≤ 1e-12, for H and E, for S1 and
  S2. FWD1D runs with an explicit convention, not the `LWS` default (D-E). Both read the same
  `.grd` (`testing/SFF/unit/usa_coarse.grd`): `ggrid` from T0.3 differs from the `.grd` by the
  file's 1e-6° rounding, so that route is tested in Step 3 (T3.2). The measure is normwise per
  `.esoln` record, or per ASCII file: max|a−b| / max|b|.
- T2.3 Every FWD1D option in §4.2 is reachable from the namelist. Each one is exercised once
  against the matching FWD1D run. `primary_normalization` has no FWD1D equivalent: it is checked
  as `EGBERTKELBERT2012` + `'modem'` = FWD1D `EGBERTKELBERT2012_MODEM`, and the reverse with
  `'none'`.
- T2.4 gfortran vs ifx on T2.2: within rel ≤ 1e-10.
- T2.5 `primary1d_native_to_modem` equals FWD1D's `.esoln` path (`apply_output_convention`, then
  `transpose_12_reverse_3`), bitwise, on random EDGE and FACE data; with conjugation when the
  time conventions differ.
- Scripts: `testing/SFF/unit/run_step2_gnu.sh` (T2.2, T2.3, T2.5; it builds each FWD1D variant
  from global1d with its parameters set by `sed`) and `run_step2_intel.sh` (T2.5, T2.4; it
  replays the gnu variants).

---

## 5. Step 3: the `Primary1D` core, with a file 1D model and a computed field

### Implement
1. **Model:** read the layered `.prm` (via `GlobalModelSpace`), or a laterally uniform ModEM `.rho`, into `conf1d_t`
   (`r0 = EARTH_R·KM2M`, `tau = 0`). If a `.rho` is not laterally uniform, stop with an error
   (that case is Step 4).
2. **Source, branching by use:**
   - **(a) MT preset (no source file):** two modes, rotated exactly to (θ₀, φ₀) per design §0.5.
     Mode 1 is uniform H toward local north, mode 2 toward local west, with equal amplitude:
     `c₀ = n_z`, `c₊₁ = (−n_x + i n_y)/√2`, `c₋₁ = (n_x + i n_y)/√2`. `nPol` must be 2.
   - **(b) Arbitrary (source file given):** the coefficients exactly as read, with no rotation
     or rescale, in `source_convention`. Periods and modes are checked against txDict and `nPol`
     (design §8 #2, #4). For SFF transmitters the file's mode count is adopted into `nPol`, as
     for a primary field file (the data reader always sets 2).
3. **Evaluate:** `sourceField1d` or `_s2` for each (iTx, iMode), on `ggrid`.
4. **Conventions:** apply the mandatory bookkeeping (`LAT_S2N`, `R_DOWN`, `MINUS_IWT`, and the D-C
   remap) in both uses. Apply the `1/(iωμ₀G)` value rescale only when `primary_normalization`
   resolves to `'modem'` (default for (a); `'none'` for (b) and for file primaries).
5. **Fill** `eAllPrimary%solns(iTx)%pol(iMode)`, zeroing the pole edges that are not unknowns
   (design §0.5 item 3).
6. **Wiring:** `configure_SFF_from_namelist` case (2) (`file`/`compute`) becomes active, and so
   does the `Mod3DMT.f90` stub (serial). In the Cartesian build, an internal primary request stops
   early (design §6.11).
7. A `primary_output` dump through `write_solnVectorMTX`.

### Tests
- T3.1 Rotation unit tests:
  - centre (90°, 90°) gives c₀ = 1 for mode 1, and c₊ = −1/√2, c₋ = +1/√2 for mode 2
  - the real-field condition holds
  - |n̂| = 1 for random centres
- T3.2 **Equivalence anchor:** FWD1D (explicit `EGBERTKELBERT2012_MODEM`, no fake pole, given
  the rotated coefficients as a `.prm`) vs the `Primary1D` dump, (E) and (U), rel ≤ 1e-12.
- T3.3 **Use (b) is unmodified:** with `MTsource.3per3mode.prm` and a non-equatorial region,
  `Primary1D` matches FWD1D on the same `.prm` in the matching convention exactly (rel ≤ 1e-12).
  The log confirms that no rotation and no rescale were applied. This is checked for 3 modes,
  which (a) would refuse.
- T3.4 Equatorial identity: in (E) at φ₀ = 90°, the coefficients equal `MTsource.3per.prm`'s
  (mode 2 at ∓1/√2). The two modes have equal surface |E|.
- T3.5 **Null test:** σ = σ₁ᴅ (halfspace) gives `dE` = 0, E equal to the primary, and Z within
  ≤ 0.1% of analytic B4. (Result: `dE` = 0 exactly; Z within 0.11 % at 3.98 s and 0.04 % at
  1000 s. The excess is the 3D operator's surface stencil, not the primary: see the notes.)
- T3.6 Discrete-residual diagnostic (design §0.5). Informational: reports r_h for (E), (U), and
  near the pole.
- T3.7 Cylinder+Spherical: file primary (from T3.2) vs computed primary agree within rel ≤ 1e-10.
- T3.8 Cartesian build: an internal request gives a clean error; a file primary works.
- T3.9 Regression against B1–B3, and gfortran vs ifx, for T3.2, T3.3 and T3.5.

---

## 6. Step 4: depth-averaged σ₁ᴅ (`primary_model='average'`)

**Implement:** the volume-weighted mean of log σ per earth layer, weighted by `V_C`, with air
excluded. The result is a laterally uniform `sigmaPrimary` that also feeds `conf1d_t`. Computed
once, from the starting model.

**Amended 2026-12-26 (notes):** the default rule is the median of log σ over the side cells of
each layer (`&primary1d average_rule = 'boundary'`); the volume mean is `average_rule =
'volume'`. Every internal-primary run prints a report on the layered model: the expected error
at the sides per period, and the options. Added tests:
- T4.5 The boundary rule on the cylinder gives the halfspace primary (rel 0).
- T4.6 The report is in every run, with the expected numbers.
- T4.7 The report's side estimates vs the measured secondary field next to the sides.

**Tests:**
- T4.1 A uniform or layered input is reproduced within ≤ 1e-14.
- T4.2 Cylinder per-layer means vs a Python reference: ≤ 1e-12.
- T4.3 `'average'` vs `'file'` with the same profile: identical data.
- T4.4 Regression, and gfortran vs ifx.

---

## 7. Step 5: the forward configuration per transmitter type, and SFF by default for spherical MT

(Rewritten 2026-12-26 after the user's per-type decision; notes, Step 5. Code:
`3D_MT/SFFConfig.f90`.)

**Implement:**
- Namelist groups: `&forward` (every type) and `&forward_mt`, `&forward_csem`,
  `&forward_tide`, `&forward_global`, `&forward_sff` (one type each), with the keys `SFF`,
  `preset`, `primary_model[_file]`, `primary_field[_file]`, `primary_source_file` and
  `primary_normalization`. Keys in `&forward` and in a type group together are an error.
- `preset = 'spherical_mt'` (in `&forward_mt`, or `&forward` with MT-only data; an error in
  the Cartesian build): SFF on, `'average'`, `'compute'`, no source, normalization `'auto'`.
  Keys set next to it override it.
- Without a preset, `SFF` must be set, and `SFF = .true.` needs `primary_model` and
  `primary_field`. A non-MT type that computes its primary needs a `primary_source_file`.
- Defaults when a type has no group: MT in a spherical `-F` run without file BCs gets the
  preset; otherwise MT, CSEM, TIDE and GLOBAL keep their current mechanism. The SFF type
  with no group is an error. `-E` keeps its command-line primary, and namelist SFF keys are
  an error there.
- Per type in `ForwardSolver`: `SFF_ON`, `sigmaPrimary`, and `sff_type_of(iTx)`. The primary
  is loaded or computed per type in `Mod3DMT.f90`.
- The report (every key, its value and its origin) and `namelist.resolved.nl`, rank 0. The
  `-N` template writes the build's configuration.
- MPI pack/unpack of every group.

**Tests** (`testing/SFF/unit/run_step5.sh`, gnu and `TC=intel`):
- T5.1 Halfspace, default (no namelist), for (U), (E) and (EK), and with the preset set in
  `&forward_mt` and in `&forward`: vs the analytic Z, within 0.15 %.
- T5.2 Cylinder, default, vs Cartesian: (EK) within 5 % / 1° at all sites, 2 % / 1° at the
  near-1D sites. (U), and legacy BCs, informational.
- T5.3 The field vs Cartesian (`surface_e.py cart`): after dividing out the constant halfspace
  geometry factor, the per-cell transfer at the east corners within 3 % / 2°, the same sign.
  `'none'` vs `'modem'` is exactly `iωμ₀G` on every edge.
- T5.4 (E) vs (U), halfspace: the same data.
- T5.5 Per type: mixed MT + TIDE data, default and with TIDE on SFF (use b). Each type's data
  equal its single-type run. Every refusal stops with its message. Report checks. The resolved
  namelist reruns the same data. The `-N` templates run as they are.
- T5.6 Regression: `SFF = .false.` and the Cartesian runs equal B1/B2; ifx vs gnu.

---

## 8. Step 6: sensitivities and inversion with the default SFF

**Implemented (2026-12-27):**
- The `spherical_mt` default covers every job with forward solves (`-F -I -J -M -T -x -g -A
  -S`, `DEFAULT_JOBS` in `SFFConfig.f90`); `sff_resolve` takes the job letter.
- The review of `initSolverWithOutE0`, `initMSolverWithOutE0`, `sensSolve` and the
  `Pmult`/`PmultT` path found nothing to change: the sensitivity RHS is built with `comb` and a
  zero boundary condition, never the SFF `b0`; `fwdSolve` stores the total field;
  `condAnomaly` follows the current σ.
- The assert: `SFF_PRIMARY_LOCKED` (`ForwardSolver.f90`), set once by `sff_lock_primary` in
  `Mod3DMT`; a second load, or an SFF solve before the load, stops the run.

**Tests** (`testing/SFF/unit/run_step6.sh`; the cylinder grid, 2 periods × 11 sites; each
test with the default SFF and with `&forward_mt SFF = .false.`):
- T6.1 `-A J` (adjoint test, ⟨d, Jm⟩ vs ⟨m, Jᵀd⟩) and `-S` (|Jm| from `calcJ` vs `Jmult`),
  around the cylinder, dm = a 0.1 Gaussian blob in ln ρ: within 1e-4 (`-A J`) and 1e-3
  (`-S`). This replaces the planned `-M`/`-T` pair at 1e-10, which no pair of separate solves
  at a 1e-7 tolerance reaches.
- T6.2 `-g` from the halfspace, two step sizes (dm amplitude 0.01 and 0.001), solver
  tolerance 1e-10: ratio within 1 ± 1e-3. At the default tolerance (1e-7) the ratio is off by
  5 %, with SFF on or off and in the Cartesian build (notes, findings).
- T6.3 `-M` (J dm) against F(m0 + dm) − F(m0) from two `-F` runs, from the halfspace,
  tolerance 1e-10: the off-diagonals within 1 % of max |dF|. SFF on vs off is reported.
- T6.4 (spherical vs Cartesian `-J` patterns): not run.
- T6.5 `-I` NLCG, 5 iterations, synthetic data from the SFF cylinder, 2 % error and 2 % Gaussian
  noise (seeded), from the halfspace: the penalty never increases at a fixed λ, the rms falls,
  the primary is computed once, and the report names the `-I` job. SFF vs `SFF = .false.` is
  informational. Cartesian-generated
  data on the (E) grid: not run.
- T6.6 gnu MPI np = 4 vs serial (NLCG rms sequence, 1e-6); ifx vs gnu: one NLCG iteration at
  solver tolerance 1e-10 (rms 1e-4) and J dm (1e-4), the 5 iterations at 1e-7 informational
  (notes, findings: the first line search amplifies the solver error);
  the Step 3–5 suites and the MPI forward checks on both toolchains.

---

## 9. Steps 7 and 8

**Step 7: MPI.** Each rank computes only its own (iTx, iMode).

**Implemented (2026-12-27):**
- The master hands out (transmitter, mode) tasks to whichever worker is free, so a worker does
  not know its tasks in advance: it computes the primary of a task the first time it solves
  it, once per rank (`sff_ensure_primary` in `fwdSetup` and `fwdSolve`, then
  `primary1d_ensure`).
- `primary1d_compute(..., slot, fill)` does the setup on every rank (the layered model, the
  source, every check that can stop the run; rank 0 the report and the diagnostics) and keeps
  what the solves need in `pstate(slot)`. Serial runs, and the master when it writes the
  primary out (`primary_output = 'modem'`), fill every field at once. Both ways go through the
  same per-mode routine (`fill_one`).
- The master computes no primary unless it writes it out. An error in the primary on any rank
  stops every rank (`errStop` → `MPI_Abort`); the environment variable
  `MODEM_SFF_TEST_FAIL = '<iTx> <imode>'` (test only) stops the run in one fill.
- Found and fixed on the way (upstream bugs, `docs/upstream_bug_fixes.md`): MPI `-M` gave
  J m ≈ 0, linearized about the wrong field (#10).

**Tests** (`testing/SFF/unit/run_step7.sh`; the cylinder (U), 3 periods, unless noted):
- T7.1 MPI at `-np 2, 3, 5` vs serial: `-F` with the default SFF, `.esoln` and `.dat`
  byte-identical (the (EK) cylinder at np 3 too); `-M` and `-T` (T6.1's operators) identical
  at np 2, 3, 5. (`-A J` was serial-only upstream, so `-M` and `-T` stand in for it.)
- T7.2 From the run logs, each worker computed the primaries of the tasks it solved, once each,
  and the master none (all of them with `primary_output = 'modem'`, whose file is identical to
  serial). The time, informational: about 0.03 s per (transmitter, mode), the setup 0.05 s.
- T7.3 `SFF = .false.` at np 3: identical to serial and to the B2 baseline; no primary computed.
- T7.4 An error in one worker's fill (the test hook) stops every rank (18 s); a bad preset stops
  every rank at the setup (1 s); no process is left behind.
- ifx vs gnu: `-F` at np 3 within 1e-4 (7.5e-6).

**Step 8: output and the `-E` source path.** `-E` accepts a source `.prm`, which is use (b). Output
is per (period, mode) via `esoln_output`, with the source and normalization recorded in the header.

**Implemented (2026-12-27; the decisions are in the notes):**
- `-E <model> <1D model> <third>`: if the third argument's first line is a global1d source
  header (`Format: harmonic periods P modes M ...`), the run computes its primary from it
  (use b; `sff_config` `from_command_line`, `is_source_prm`). Otherwise the third argument is a
  primary field file, as before.
- The 1D model with a source is a `.rho` on the grid, a global1d layered `.prm`, or
  `'average'`. With a field file it must be a ModEM model file: a global1d `.prm` now stops with
  a message (it used to stop with "End of file").
- With `-E` and a source, `&primary1d source_convention` and `primary_normalization = 'auto'`
  apply: `'auto'` takes the convention's own normalization (`primary1d_normalization_name`),
  and the run report shows what it resolves to.
- The `.esoln` header's version field records where the field came from (`sff_esoln_tag`):
  `'SFF preset <norm>'`, `'SFF source <norm>'` or `'SFF field file'`. It stays blank without
  the SFF. Each split file gets its own transmitter's tag; the single file gets the common tag,
  or `'mixed'`. The tag is written to both the total field and the primary dump (both writers,
  ASCII and HDF5).
- The `-E` usage texts and the "not found" message mention the source `.prm` and `'average'`.

**Tests** (`testing/SFF/unit/run_step8.sh`, with `esoln_blocks.py` and `source_prm_edit.py`;
the cylinder (U), 3 periods, unless noted):
- **T8.1** `-E average Primary1D.source.prm` with `source_convention = 'EGBERTKELBERT2012_MODEM'`
  vs the default `-F`.
  - gnu: data, total field and primary byte-identical (the tags aside). The halfspace with
    `.rho` + source is byte-identical too; with the layered `.prm` it agrees to 1.5e-15; with
    the field file it is byte-identical.
  - MPI np 3 = serial.
  - The header tags of the six kinds of run are as specified.
  - ifx: the primary agrees to 1.4e-15 and the total field and data to the solver tolerance.
    The written source round-trips exactly; the preset and read paths round differently
    (notes).
- **T8.2** Mismatched inputs stop the run with a message that names the problem. Seven
  cases: a period missing from the source, fewer modes than polarizations, `'average'` with
  a field file, a `.prm` model with a field file, a layered `.prm` whose interface lies
  inside a grid layer, a forward key with `-E`, and the Cartesian build.
- **T8.3** `PER_PERIOD_MODE` and `PER_PERIOD` files concatenate to the single file, byte for
  byte, for the total field and the primary dump, in serial, under MPI np 3 and with `-E`.
  Each split file carries its tag, and the data equal the default's.
- **T8.4** Full regression on both toolchains (`build-step8/reg8.sh`):
  - B1, B2 and the nest cases (`SFF = .false.`) and B3 (`-E` with a field file) against the
    baselines;
  - the Step 3 to 7 suites.
  - The Step 3 `.esoln` comparison (`compare_fwd1d.py`) now ignores the tag.

---

## 10. Open decisions

Resolved: depth averaging, solver, vendoring and `f90/GLOBAL/` layout, `GridDef` superset,
convention-driven `coordFlip` with `kind`, `.prm` input via `GlobalModelSpace`, the guard, and
MPI/toolchains, the `.inc` file (unchanged), `errStop` (approved), and the `'LWS'` default for
arbitrary sources (see the top of this file and §2.3). **Still open:**
- **Later:** a three-way diff of `ModelSpace` and `GridDef` between `ModEM-global` and global1d.

**Workflow:** one commit per step. Push to `origin/spherical-sff` only after validation **and**
the user's approval.

---

## 11. Results log

| Step | Date | Commit | Toolchain | Tests | Notes |
|---|---|---|---|---|---|
| 0 (analysis) | 2026-12-25 | — | — | — | comparison in §2.2; design decided in §2.3; D-F, ¹ and Q-b open |
| 1 (baselines) | 2026-12-25 | (this commit) | gnu, intel | B1, B2 all 6 cases ok on both; B3 (`sph_E2mode`, `sph_E2mode_raw`) ok on both | Cartesian halfspace vs analytic: max 0.418 %, median 0.197 %. Spherical halfspace (U): 1.06 %; (E): 0.78–1.04 %. Cylinder spherical vs Cartesian: U gives ZXY 4.7 %, ZYX 2.0 %; E gives ZXY 34 %, ZYX 11 % (1000 s, anomaly sites). gnu vs intel ≤ 3e-5 (cart_hs identical). Baseline `.dat` files are in `testing/SFF/baseline/`. The worktree baseline needed the ifx `module subroutine` fix |
| 0 (modules) | 2026-12-25 | (this commit) | gnu, intel | T0.1: 10/10 configurations build (cart, sph, sph-dbg, cart-mpi, sph-mpi on both toolchains). T0.2: B1, B2 `.dat` **and** `.esoln` byte-identical to baseline on both toolchains. T0.3: pass. T0.4: all 8 element sets bitwise identical. T0.5: 26/26 pass. T0.6: 4/4 `.prm` identical to standalone global1d. T0.7: pass. Unit tests also pass on the bounds-checked build | T0.3 tolerances are those of the `.grd` file (1e-6° angles; radii rounded to the metre by `read_grid`). Observed: 1.7e-9 rad and 0.46 m. Finding: the grid as read has a stale `xEdge` (no origin) and the solver's copy is correct (notes). B3: `.dat` and `.esoln` byte-identical to baseline, both cases on both toolchains. Unit tests run on gnu only |
| 2 (`Primary1D` stub) | 2026-12-25 | (this commit) | gnu, intel | T2.1: 8/8 configurations build (cart, sph, cart-mpi, sph-mpi on both toolchains; sph without `-DFORCE_SPHERICAL`). B1, B2 `.dat` **and** `.esoln` byte-identical to baseline on both toolchains; nest cases byte-identical to the fix commit, gates pass (gnu ≤ 8.3e-5, Intel ≤ 9.5e-5). gnu MPI np=4: cart_cyl and sph_cyl_U byte-identical to serial, nest cases byte-identical to the fix commit's MPI runs, and sph_cyl_U with every new namelist key non-default byte-identical to serial. B3: `.dat` and `.esoln` byte-identical to baseline, both cases on both toolchains. T2.2: S1 and S2 vs FWD1D, worst 2.1e-14. T2.3: 8 option variants plus the normalization overrides, 102/102 pass, worst 1.7e-13. T2.4: ifx `Primary1D` vs gfortran FWD1D, 89/89 pass, worst 1.7e-13. T2.5: remap bitwise on both toolchains | Not bitwise vs FWD1D only because of `-O3` vs `-O2`. Surface and Q-response files identical. The worst values are the 6-digit ASCII `.hfield` files; the `.esoln` worst is 2.1e-14. The use-(b) source key is the existing `external_source_file` (notes, to confirm). Banner checked in serial and MPI logs, and its `-E` (file-primary SFF) branch in the B3 logs. Follow-up commit: the banner marks the internal-primary options "(not used in this run)" unless the run uses the internal primary; B2 `sph_cyl_U` re-run byte-identical on both toolchains |
| 3 (`Primary1D` core, computed primary) | 2026-12-26 | (this commit) | gnu, intel | `run_step3_gnu.sh`, `run_step3_intel.sh`: all gates pass on both. T3.1: pass, worst 4.4e-16 (10000 random centres). T3.2 anchor vs FWD1D on the dump's grid: (U) S1 2.0e-14, (U) S2 2.0e-14, (E) 2.5e-14 (ifx: 1.1e-14, 1.1e-14, 2.5e-14). T3.3 use (b), 3 modes, LWS: 2.0e-14 (ifx 1.1e-14); the log shows no rotation, no rescale, normalization 'none'. T3.4: coefficients 1.2e-16; surface \|E\| ratio of the modes 1.000000 at all periods. T3.5: total field = primary exactly (0.0) for the (U) and (E) halfspaces and the layered model; Z vs analytic 0.11 % max (3.98 s), 0.037 % median; layered model vs its analytic Z 0.105 %. T3.6 (info): total field with the primary's exact boundary values differs from the primary by 1.3e-3 in E, 0.99 % in Z. T3.7: file primary vs computed, `.dat` and `.esoln` identical. T3.8: the Cartesian build refuses `'compute'` with the §6.11 message; a file primary runs. `.prm` vs `.rho` routes: 1.5e-15. S1 vs S2: 1.6e-8. ifx vs gnu primaries ≤ 1.0e-14. T3.9: B1, B2 and nest cases identical to Step 2 on both toolchains (`.esoln` byte-identical; `.dat` identical but for the date stamp); gnu MPI np=4: the regression cases identical to Step 2 MPI, and the computed cylinder, 3-mode use (b) and layered cases byte-identical to serial (dump included). Step 0 unit tests 45 pass; Step 2 102/102 (gnu) and 89/89 (ifx). B3 (`sph_E2mode`, `sph_E2mode_raw`): `.esoln` byte-identical to Step 2 and `.dat` identical but for the date stamp, both cases on both toolchains | Fixed on the way: global1d's `deall_modelParam` freed an undefined pointer for stack-local parameters (intermittent crash in release builds; default initialization in `f90/GLOBAL/modelParam/modeldef.f90`, notes). Use (b) adopts the source file's mode count for SFF transmitters. T3.5 misses the 0.1 % gate by 0.01 % at the shortest period only; the cause is the surface stencil (notes), and legacy BCs give 1.06 %. Cylinder (U), informational for Step 5: SFF vs Cartesian ZXY 4.6 %, ZYX 2.1 % (legacy BCs: 4.7 %, 2.0 %) |
| 4 (depth-averaged σ₁ᴅ) | 2026-12-26 | `2dfd329c` | gnu, intel | `run_step4.sh` (gnu, `TC=intel`): all gates pass on both. T4.1: `'average'` of the layered and halfspace models gives the file route's primary exactly (rel 0), and dE = 0. T4.2: cylinder per-layer averages vs the Python reference (true shell volumes): (U) 1.2e-14, (E) 1.3e-14, LINEAR copy 1.2e-14 (ifx: 9.6e-15, 8.9e-15, 9.6e-15); LOG10 copy 2.2e-8 with ModEM's single-precision `log(10.)`; after the `log(10.0d0)` fix (separate commit) 1.2e-14 (ifx 9.6e-15), gated like the others. T4.3: `'average'` vs `'file'` with the same profile, `.dat` identical (layered, halfspace). T4.4: ifx vs gnu primaries ≤ 1.0e-14; Step 3 suites still pass on both; B1, B2 and nest cases identical to Step 2 on both (date stamps masked); gnu MPI np=4 `'average'` cylinder byte-identical to serial (primary, `.dat`, `Primary1D.model.prm`). `'average'` with `primary_field = 'file'` stops with a message | Fixed on the way: an `.and.` that ifx did not short-circuit (`is_global_prm('')`). B3 not rerun: Step 4 touches only the internal-primary branch. Informational for Step 5: cylinder (U) with the averaged primary vs Cartesian, ZXY 6.6 % max, 0.42 % median (halfspace primary: 4.6 %, 0.27 %); the edge sites move by up to 6.5 % (notes) |
| 4 amendment (boundary rule, report) | 2026-12-26 | (this commit) | gnu, intel | `run_step4.sh` (gnu, `TC=intel`): all gates pass on both. Default `average_rule = 'boundary'` (side median); `'volume'` kept. T4.1 with both rules. T4.2: volume rule vs the Python reference 9.8e-15 (cylinder; LOG10, LINEAR copies the same), perturbed cylinder 1.0e-14; boundary rule 0 (cylinder, (E)) and 2.2e-16 (perturbed, every side cell distinct). T4.5: boundary rule on the cylinder = halfspace primary, primary and `out.esoln` rel 0. T4.6: the report in all 13 runs; expected side error 68.4 % (boundary) and 70.4 % (volume), below 1 % for the uniform models. T4.7: report vs measured side field, 24/24 within [0.4, 1.3] (or < 5 % where < 1 % is expected). T4.4: ifx vs gnu primaries ≤ 1.0e-14. Step 3 suites pass on both; B1, B2 and nest cases identical to Step 2 on both; gnu MPI np=4 identical to serial for both rules. An unknown `average_rule` stops with a message | Cylinder vs Cartesian, ZXY: boundary rule 4.6 % max, 0.27 % median; volume rule 6.6 %, 0.42 %. The volume mean's last digit moved (1.5e-15; summation order), data ≤ 8e-6 at 1000 s (notes) |
| 5 (per-type configuration, `spherical_mt` default) | 2026-12-26 | `3d922a0c` | gnu, intel | `run_step5.sh` (gnu, `TC=intel`): all gates pass on both. T5.1: halfspace default vs analytic, (U), (E), (EK) and the preset in `&forward_mt` or `&forward`: 0.110 %, 0.045° (identical data for the preset ways). T5.2: (EK) cylinder vs Cartesian 1.9 % / 0.76° at all sites (1000 s, edge sites), 1.9 % at the near-1D sites. T5.3: halfspace geometry factor 1.1510 (spread 7.8e-4); per-cell transfer at the east corners within 0.9 % / 0.54°, the same sign; `'none'`/`'modem'` = iωμ₀G to 1.7e-12. T5.4: (E) = (U), rel 0. T5.5: mixed MT + TIDE, each type equals its single-type run (rel 0); TIDE on SFF (use b) next to the MT default; 10 refusals with their messages; report checks; `namelist.resolved.nl` reruns give identical data; the `-N` templates (spherical, Cartesian) run as written. T5.6: `SFF = .false.` and Cartesian runs equal B1/B2. ifx vs gnu, off-diagonal ≤ 7.5e-6. Step 3 and Step 4 suites pass on both. B1, B2 and nest cases (`&forward SFF = .false.`) byte-identical to Step 2 (gnu). gnu MPI np=4: the default cylinder and mixed MT + TIDE (use b) byte-identical to serial, resolved namelist included | Fixed on the way: ifx wraps the `-N` template (fix 9, `9c08c336`); an undefined index in a `Primary1D` message (Step 3 code, `44b816a5`); TIDE transmitters reused the previous transmitter's RHS (fix 8, `ee55c24a`). The ifx-vs-gnu data gate is the solver tolerance (1e-4), as in Steps 1–2. Informational: (EK) legacy BCs 0.86 %; (U) default 4.6 %, legacy 4.7 %. B3 not rerun: `-E` only resolves the command-line primary, checked by a T5.5 refusal and the report |
| 5 follow-ups (rename, `'surface'`) | 2026-12-27 | `3257b294`, `c398cd5e` | gnu, intel | Rename `external_source_file` → `primary_source_file` (`3257b294`, validated alone in a worktree: Step 5 and Step 3 suites pass, gnu). `primary_normalization = 'surface'` (not the default): on the halfspace, the dominant surface E at the centre cell = 1 within 1.4e-16 for 1000 km and 500 km of air, the field in the earth the same for both (1.6e-13), while `'modem'` doubles when the air is halved (ratio 2.000); data equal `'modem'` (halfspace rel 0; cylinder 6.4e-6, the solver tolerance). Step 5 and Step 3 suites pass on both; Step 4 on both | The 1.151 factor explained (README, `Primary1D.f90`): the analytic shell value is 1.1487–1.1474 (4–1000 s) with C = rψ/(rψ)′; the spherical primary matches it to 4 digits, and the Cartesian surface field is 0.3 % below its analytic C/(C + d_air) |
| 6 (sensitivities and inversion, the default SFF) | 2026-12-27 | `e864c009` | gnu, intel | `run_step6.sh` (gnu, `TC=intel`): all gates pass on both. T6.1 `-A J`: SFF 2.0e-5, off 3.8e-5; `-S`: SFF 1.1e-4, off 7.4e-5. T6.2 `-g` at 1e-10, ratio − 1: SFF −2.7e-4 (dm 0.01), −4.0e-5 (0.001); off −1.6e-4, 5.5e-5 (gnu) / 1.2e-4 (ifx). T6.3 J dm vs F(m0 + dm) − F(m0): off-diagonals 1.8e-3 of max \|dF\|, SFF and off. T6.5 NLCG 5 iterations: rms 92.67 → 5.656 (SFF) and 92.37 → 5.675 (off), the penalty monotone, the primary computed once, the report names each job. T6.6 MPI np=4 = serial (rel 0); ifx vs gnu: one iteration at 1e-10 6.4e-5 (SFF), 2.3e-5 (off), J dm ≤ 1.4e-7. Step 3, 4, 5 suites pass on both; gnu MPI forward byte-identical to serial | No change to the sensitivity code was needed (reviewed). Found: at the default tolerance 1e-7 `-g` is biased by 5 % (SFF or not, Cartesian too), and the NLCG paths of gnu and ifx separate by up to 4.7 % after the first line search (the gradients differ by 5e-4, the line search amplifies it); at 1e-10 both go away. Not run: T6.4 (spherical vs Cartesian J patterns) and the T6.5 inversion of Cartesian-generated data |
| 7 (MPI: the primary on demand) | 2026-12-27 | `b715336c` | gnu, intel | `run_step7.sh` (gnu, `TC=intel`): all gates pass on both (OpenMPI, Intel MPI). T7.1 MPI np = 2, 3, 5 vs serial: `-F` `.esoln` and `.dat` byte-identical (U; (EK) at np 3); `-M`, `-T` identical. T7.2 each worker computed the primaries of its own tasks, once each (np 5: 2, 2, 1, 1 of 6); the master none, or all with `primary_output = 'modem'` (file identical to serial); 0.03 s per (transmitter, mode). T7.3 `SFF = .false.` np 3 = serial = B2. T7.4 a fill error on one worker stops every rank (18 s), a bad preset at the setup (1 s), nothing left behind (ifx: 23 s, 0 s). ifx vs gnu, `-F` at np 3: 7.5e-6 | Found and fixed the upstream MPI `Jmult` bug (#10, `6c5f3fcf`): MPI `-M` gave J m ≈ 1e-14 |
| 8 (the `-E` source path, the header tag) | 2026-12-27 | `11b9cfdd` | gnu, intel | `run_step8.sh` (gnu, `TC=intel`): all gates pass on both. T8.1 `-E average Primary1D.source.prm` (`source_convention = 'EGBERTKELBERT2012_MODEM'`) vs the default: gnu data, total field and primary byte-identical; halfspace `.rho` + source byte-identical, layered `.prm` + source 1.5e-15, field file byte-identical; MPI np 3 = serial; the tags of six kinds of run as specified. ifx: primary 1.4e-15, total field 1.0e-5, data 2.7e-6 (solver tolerance). T8.2: 7 refusals with their messages. T8.3: `PER_PERIOD_MODE` and `PER_PERIOD` files concatenate to the single file byte for byte (total field, primary dump; serial, MPI np 3, `-E`). ifx vs gnu, `-E` at the cylinder: 7.5e-6. T8.4 (`reg8.sh`): B1, B2, nest cases and B3 identical to the baselines on both; Step 3 to 7 suites pass on both, except one Intel Step 7 MPI run that crashed at exit (see Notes; reruns pass) | ifx rounds the preset and the read source differently by a few ulp; `es24.16` round-trips exactly on both compilers (10^6 values), so the gate on ifx is a tolerance (notes). The Step 3 `.esoln` comparison now ignores the header tag. Found, not from Step 8: on ifx, serial `-S` crashed in the cleanup after writing its output (Step 6 runs too). Fixed as upstream #13 (`48422788`, `deall_sensMatrix` looped with unset bounds). It went unnoticed because jobs started in the background (`gate job ... &`) were not counted; Steps 6 to 8 now count them, and all pass on both toolchains. An MPI run crashes at exit now and then under heavy load (twice; not reproduced in 14 runs): open (notes) |
