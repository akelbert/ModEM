# Working notes: SFF internal 1D primary (spherical ModEM ↔ global1d ↔ global ModEM)

Running notes kept by A. Kelbert with Claude across sessions. They record decisions with their
dates, findings that aren't obvious from the code, and the conventions that the design and plan
rely on. They are committed so that people and Claude read the same notes.

- Design: [SFF_internal_primary_design.md](SFF_internal_primary_design.md) (§0 is authoritative).
- Step-by-step plan and results log:
  [SFF_internal_primary_implementation.md](SFF_internal_primary_implementation.md).
- Repositories:
  - `ModEM`: this repository, branch `spherical-sff`; regional spherical and Cartesian.
  - `ModEM-global1d`: the 1D analytic solver; reference commit `bb4af1b0`.
  - `ModEM-global`: the global branch, `KELBERT2006` grid conventions, to be revived later.

---

## Decisions (newest first)

### 2026-12-27 (Step 8: the -E source path, the output, the header; confirmed by the user 2026-12-28)
- **`-E` tells a source `.prm` from a primary field by the file itself**, not by a namelist
  switch (the design's option B). Step 5 made `-E` take its primary from the command line and
  refuse the forward keys in the namelist, so a switch there no longer fits. A third argument
  whose first non-blank line is `Format: harmonic periods P modes M ...` (a global1d source
  file) is a source: the primary is computed from it (use b, `primary_field = 'compute'`,
  `primary_source_file`). Anything else is a primary field file, as before. (A layered-model
  `.prm` also starts with `Format: harmonic`, but says `layers`, not `periods`.)
- **The second argument may be `'average'`**, the depth average of the 3D model
  (`primary_model = 'average'`), with a source only: a field file comes with its own 1D model.
  Otherwise it is the 1D model file: a ModEM `.rho` on the grid or a global1d layered `.prm`.
- **Convention and normalization with `-E` and a source:** `&primary1d source_convention`
  (default `'auto'`, which is LWS for a source file) and `primary_normalization = 'auto'`,
  which takes the convention's own normalization: `'modem'` for `EGBERTKELBERT2012_MODEM`,
  `'none'` for LWS. The forward keys stay refused with `-E`. So the `Primary1D.source.prm` that
  the default run writes (the rotated MT preset, in the EGBERTKELBERT2012 basis) reproduces the
  default exactly with `source_convention = 'EGBERTKELBERT2012_MODEM'` (T8.1). The report now
  shows what `'auto'` resolves to from the convention (it said `'none'` for every source file).
- **The `.esoln` header records the source and the normalization** in its 20-character version
  field, which no reader uses (ModEM writes it blank): `'SFF preset <norm>'` (use a),
  `'SFF source <norm>'` (use b), `'SFF field file'`, with `<norm>` = `modem`, `none` or
  `surface`; blank without the SFF, so the legacy outputs (B1, B2) do not change. A split file
  (`esoln_output`) has its transmitter's tag; the single file the common tag, or `'mixed'`.
  The primary dump (`primary_output = 'modem'`) is tagged the same way. The full configuration
  stays in the run report and `namelist.resolved.nl`.
- **With a primary field file, the 1D model must be a ModEM model file**: it is read with
  `read_modelParam`. A global1d `.prm` there used to stop with a raw "End of file"; now the
  run stops with a message. (A computed primary reads either.)
- **Per (period, mode) output** was already there (`esoln_output`, Step 2); Step 8 tests that
  the split files concatenate to the single file, for the total field and the primary dump,
  in serial, under MPI and with `-E` (T8.3).

### 2026-12-27 (Step 7: MPI, the primary on demand)
- **"Each rank computes only its own (iTx, iMode)" means on demand.** The master hands out
  (transmitter, mode) tasks to whichever worker is free (`Master_job_Distribute_Taskes`),
  so no worker knows its tasks in advance. Each worker computes the primary of a task the
  first time it solves it (`sff_ensure_primary` in `fwdSetup` and `fwdSolve`, then
  `primary1d_ensure`), once per rank; a later task of the same (transmitter, mode), in the
  same job or the next, reuses it.
- **The split:** `primary1d_compute(..., slot, fill)` does the setup on every rank: the
  layered model (σ₁ᴅ, `sigmaPrimary`), the source, the conventions, every check that can stop
  the run, and (rank 0) the report and the diagnostic files. With `fill = .false.` it keeps
  what the solves need in `pstate(slot)`, one slot per transmitter type. Serial runs, and the
  master when it writes the primary out (`primary_output = 'modem'`), fill everything at once
  (`fill = .true.`). Both ways go through the same per-mode routine (`fill_one`), so the
  fields are the same to the bit; the MPI tests check byte-identical output.
- **The master solves nothing and computes no primary** unless it writes it out.
- **Memory is unchanged:** every rank still holds `eAllPrimary` for all transmitters (zero
  until filled). Not storing the others' entries would need the per-rank task bookkeeping
  that the dynamic scheduler does not have; left as is.
- **Cost:** about 0.03 s per (transmitter, mode) on the cylinder grid, against tens of seconds
  per solve; the setup about 0.03 s. Step 7 saves the redundant work on many ranks, not
  run time at this size.
- **A test-only hook:** the environment variable `MODEM_SFF_TEST_FAIL = '<iTx> <imode>'`
  stops the run in that fill (T7.4: an error on one worker stops every rank, through
  `errStop` → `MPI_Abort`).
- **Intel MPI on Windows:** `build_intel.bat ... sph-mpi` builds with Intel MPI;
  `mpiexec -n N -localonly` runs it from Git Bash with the MPI `bin` and
  `opt/mpi/libfabric/bin` on `PATH`.

### 2026-12-27 (Step 6: sensitivities and inversion with the default SFF)
- **The `spherical_mt` default now covers every job that runs forward solves:** `-F`, `-I`,
  `-J`, `-M`, `-T`, `-x`, `-g`, `-A`, `-S` (`DEFAULT_JOBS` in `SFFConfig.f90`), in the
  spherical build, for MT data, without boundary conditions from a file. `-b` and `-d` read
  their field from a file, `-C` and `-R` have no data, and `-E` only resolves the primary
  named on the command line; for those the report says that the default does not apply.
  `sff_resolve` takes the job letter instead of two logicals.
- **No change was needed in the sensitivity code.** Reviewed: `sensSolve` builds its RHS with
  `comb` and a zero boundary condition and never uses the SFF `b0`; `fwdSolve` stores the
  total field (secondary + primary), so the data functionals and `Pmult`/`PmultT` see the
  total field; `condAnomaly` is rebuilt from the current σ at each forward solve. The SFF RHS
  term enters only the forward solve.
- **The primary is fixed for the run** (the plan's assert): `SFF_PRIMARY_LOCKED`, set by
  `sff_lock_primary` in `Mod3DMT` after the primaries are computed or read, on every rank.
  Loading them twice is an error, and so is an SFF solve before they are loaded or without a
  primary for its transmitter. In an inversion σ₁ᴅ is the average of the prior (or the
  `primary_model` file), computed once; the total field does not depend on it.
- **The Step 6 tests use reduced data** (2 periods × 11 sites of the cylinder template), so
  that a 5-iteration NLCG takes about 6 minutes per run on one core.

### 2026-12-26 (after Step 5: primary_normalization = 'surface')
- **`primary_normalization = 'surface'`** (user decision; not the default): each mode of each
  transmitter is divided by its dominant horizontal E at the surface of the centre cell
  (`((nx+1)/2, (ny+1)/2)`, the mean of the cell's two surface edges), which is then 1 for any
  air layers. The default stays `'auto'` ('modem' for the MT preset). Data do not depend on
  it.
- **Why the spherical surface field is not the Cartesian one, and the 1.151 factor:** written
  out in `testing/SFF/README.md` and in the `Primary1D.f90` comment "The scale of the
  primary". In short:
  - Cartesian E = 1 at the top gives E_s = C/(C + d_air) at the surface;
  - in the spherical shell the l = 1 field is ψ = αr + β/r², with α from the source part
    and β from the induced part of the magnetic potential;
  - the Earth fixes their ratio through C = rψ/(rψ)′ at r = R. Note the r: C = ψ/ψ′ is
    wrong by C/R, 1 % in the ratio at 1000 s;
  - the analytic ratio is 1.1487 (4 s) to 1.1474 (1000 s). The spherical primary matches it
    to 4 digits, and the Cartesian surface field is 0.3 % below its analytic value, hence
    the measured 1.1510.
- **'modem' depends on the air thickness by construction** (G ∝ d_air): the field below the
  air scales with 1/d_air. 'none' and 'surface' do not depend on it.

### 2026-12-26 (after Step 5: the source key's name, the B3 baselines)
- **`external_source_file` is now `primary_source_file`** (user decision), the name of the
  other primary keys. A straight rename: `upstream/develop` declares the old key but does not
  use it, so no namelist depends on it.
- **The B3 baselines are in git** (user decision): `testing/SFF/baseline/<toolchain>/`
  `sph_E2mode.dat` (31 MB) and `sph_E2mode_raw.dat`.

### 2026-12-26 (Step 5: the forward configuration per transmitter type)
- **Namelist groups per type** (user decision): `&forward` applies to every transmitter type
  in the run; `&forward_mt`, `&forward_csem`, `&forward_tide`, `&forward_global` and
  `&forward_sff` apply to one type each. They can hold more than the SFF keys later. The SFF
  keys in each group: `SFF`, `preset`, `primary_model[_file]`, `primary_field[_file]`,
  `primary_source_file`, `primary_normalization`. `&forward` keeps `esoln_output`. Setting
  SFF keys in `&forward` and in a `&forward_<type>` group in the same file is an error.
- **`preset = 'spherical_mt'`** (user decision) turns the SFF on, so `SFF` need not be set,
  and sets `primary_model = 'average'`, `primary_field = 'compute'`, no source file, and
  `primary_normalization = 'auto'`. Any key set next to it overrides it, and the report says
  so. It is allowed only in `&forward_mt`, or in `&forward` when every transmitter in the data
  is MT. It is an error in the Cartesian build, and so are `SFF = .false.` or a source file
  with it.
- **Nothing is assumed from a missing group** (user requirement). Without a preset, a group
  that sets any key must set `SFF`. `SFF = .true.` must also give `primary_model` and
  `primary_field`. A non-MT type with `'compute'` and no `primary_source_file` is an error.
  With no group for a type:
  - MT gets `spherical_mt` only in a spherical-build `-F` run with no file boundary
    conditions (nested, RHS, E0); otherwise the legacy boundary conditions, with the reason
    in the report;
  - CSEM, TIDE and GLOBAL keep their own source;
  - the SFF type is an error (it has no source of its own).
  Step 6 extends the default to `-I` and the sensitivity jobs.
- **`-E` runs** keep their command-line primary for every type; any SFF key in the namelist is
  an error there.
- **Every run prints the resolved configuration** (rank 0): per type, the mechanism and each
  key with where its value came from (set, preset, default, command line), the `&primary1d`
  options, the source and the notes. It also writes `namelist.resolved.nl`, which reruns the
  same configuration (T5.5: identical data). Code: `3D_MT/SFFConfig.f90`. `sigmaPrimary` and
  the on/off flags are per type in `ForwardSolver`. A computed primary's output files carry a
  `.<TYPE>` tag only when more than one type computes one.
- **Why (E) is not the spherical twin of the Cartesian cylinder:** `shift_origin.py` keeps the
  widths in degrees, so at the equator the east-west cells are 1/cos 46° = 1.4 times wider
  than the Cartesian ones, and so is the cylinder. The (E)-vs-Cartesian difference is mostly a
  different model. (EK) (`make_equator_km.py`) converts the Cartesian widths at 111.195 km per
  degree. T5.2 gates (EK): 1.9 % / 0.76° worst at all sites (1000 s, edge sites). (U) is
  informational (ZXY 4.6 %), because its cells converge and its frame turns by up to ±3°.
- **The halfspace factor 1.151 (T5.3) is air geometry, not a field error.** The ratio
  (surface E / top-of-air E), spherical over Cartesian, is 1.1510 with a spread of 7.8e-4 over
  cells, periods and modes. In a thin air shell the degree-1 field goes as αr + β/r², not
  linearly. This gives 3b²/(a² + ab + b²) = 1.149 for a = 6371 km, b = a + 1000 km (1.147–1.149
  with the finite C of the earth). Z is not affected: the halfspace Z is within 0.11 % of the
  analytic value in (U), (E) and (EK). T5.3 divides out this constant and compares the
  transfer per cell, with the same component in both codes.

### 2026-12-26 (Step 4 amendment: the boundary rule and the report)
- **`primary_model = 'average'` takes the side median by default** (user decision): per earth
  layer, the median of ln σ over the side cells (the outermost ring, unweighted). The volume
  mean stays as `&primary1d average_rule = 'volume'`. This replaces the design's
  volume-weighted default (design §0, §6.3).
- **Why:** the SFF sets the secondary field to zero on the sides, which is exact only where the
  model next to the sides is the layered model. The median makes the mismatch zero on as much
  of the sides as possible, and the interior (usually the target) does not pull it. On the
  cylinder model it is the halfspace (100 Ω·m), and the run is identical to the halfspace
  primary (T4.5). On the cylinder alone in 100 Ω·m it is the background exactly, where the
  volume mean is 0.115 decades too conductive at 6–16 km and puts a 5 % secondary field on
  every side at 4 s (0.1 % with the median).
- **Every internal-primary run prints a report** (rank 0, `primary1d_boundary_report`): what
  the layered model is; the expected error at each side per period, |Z(column)/Z(layered) − 1|
  from plane-wave 1D impedances of the side columns; the share of side cells above 1 %; the
  penetration depth |C|; a warning above 5 %; and the user's options. On the cylinder (T4.7)
  the estimate matches the measured side field to within 20 % at 4 and 63 s. At 1000 s, where
  |C| (70–110 km) is comparable to the domain, the measured value is down to half the
  estimate. The report says so. It does not include the field of interior structure that
  reaches the sides (up to 3 % at 1000 s on the cylinder alone).
- **The volume rule's mean changed in the last digit** (1.5e-15 relative), because the sum now
  sits in a branch and the compiler orders it differently. Data move by ≤ 8e-6 at 1000 s
  (solver tolerance). The Python reference still agrees to 1.0e-14.

### 2026-12-26 (Step 4 implementation)
- **`primary_model = 'average'` with `primary_field = 'compute'` is active.** The averaged model
  is built by `primary1d_average_model` and then takes exactly the `.rho` route
  (`uniform_model_to_1d`): one 1D layer per earth layer, the core at the grid bottom, and
  `sigmaPrimary` in the 3D model's `paramType` with its air value. `'average'` with
  `primary_field = 'file'` still stops.
- **What is averaged:** `sigma0`, the model read in `initGlobalData`. That is the `-F` model, and
  for `-I` the prior (`rFile_Model`), which is the starting model unless a `dModel` file is
  given. It is computed once.
- **Weights:** within a layer all cells have the same radial extent, so the volume weights are
  the cell areas, (Δλ)(sin φ_n − sin φ_s). That gives the same normalized weights as `V_C`
  without depending on it; `CellVolume` also prints on every rank. The Python reference
  (`average_ref.py`) uses true shell volumes and agrees to 1.2e-14.
- **A laterally uniform layer keeps its value exactly**, in the model's own `paramType`. So
  `'average'` of a layered model reproduces it bit for bit (T4.1, T4.3).
- **`Primary1D.model.prm`** (the derived 1D model, as a global1d `.prm`) is now written whenever
  diagnostics are on (`primary_output /= 'off'` or the surface/Q-response outputs), for the
  `.rho` and `'average'` routes.

### 2026-12-26 (Step 3 implementation)
- **`primary_field = 'compute'` is active (serial and MPI).** `primary1d_compute` runs on every
  MPI rank (it is cheap, and each rank needs `eAllPrimary`); only rank 0 prints and writes the
  diagnostics. The Cartesian build refuses `'compute'` early, in `configure_SFF_from_namelist`,
  with the design §6.11 message.
- **Two routes to the layered model**, chosen by the file's first non-blank line (`Format:` means
  a global1d `.prm`):
  - `.prm`: `conf1d_t` exactly as FWD1D builds it, core included. The core must not lie above
    the grid bottom (1 m tolerance), and no interface may fall inside a grid layer. `sigmaPrimary`
    takes each grid layer's value at its mid depth (LOGE).
  - `.rho`: read with `read_modelParam` (into a deep copy of the air layers, since the reader
    resets `Dz`). It must be on the run's grid and laterally uniform (1e-12). One 1D layer per earth
    layer; **the core (1e5 S/m) is put at the grid bottom**. `sigmaPrimary` keeps the file's
    `paramType`.
- **The model's z origin must be 0** (the surface at the Earth radius), or `primary1d_build_model`
  stops.
- **Use (a), the MT preset, needs the EK12 conventions** (`EGBERTKELBERT2012` or
  `EGBERTKELBERT2012_MODEM`) and `nPol = 2`. Other conventions are use (b), with a source file.
- **Use (b) adopts the source file's mode count for SFF transmitters.** The data reader sets
  `nPol = 2` for every transmitter; as `read_solnVectorMTX` does for a primary field file, the
  source file is authoritative when `tx_type == 'SFF'`. For other transmitter types a mismatch
  stops the run. Periods are matched to 1e-6 relative, and the file's period is the one solved.
- **Output names:** the dump is `Primary1D.<s1|s2>.<convention>.esoln`; the diagnostics (rank 0,
  `primary_output /= 'off'`) are `Primary1D.source.prm` (use a: the rotated preset, es24.16),
  `Primary1D.model.prm` (`.rho` route) and FWD1D's own surface, Q-response and global files with
  the prefix `Primary1D`.
- **`f90/GLOBAL/modelParam/modeldef.f90` now default-initializes its pointers and flags**
  (`modelShell_t%cond`, `%variable`, `%allocated`; `modelParam_t%F`, `L`, `c`, `rho0`, `grid`).
  global1d's copy has the same change in its working tree (2026-12-26, not committed there yet).
  See the finding below.

### 2026-12-25 (Step 2 implementation)
- **The use-(b) source file is `&forward`'s existing `external_source_file`** (renamed `primary_source_file` after Step 5), not a new
  `primary_source_file`. The key already existed, unused by any code, with the comment "set up an
  external source in spherical harmonics". Its old default `'n'` and `'none'` mean no file. To be
  confirmed by the user; renaming is one line in `UserCtrl.f90`.
- **`primary_normalization` overrides the preset's `modem_normalize`:** `'auto'` keeps the
  preset's value, `'modem'` and `'none'` force it. As in FWD1D, the radial target becomes `SURFACE`
  whenever the ModEM rescale is on.
- **`source_convention = 'auto'`** resolves to `'LWS'` when a source file is given (use b) and to
  `'EGBERTKELBERT2012_MODEM'` otherwise (use a). `'NATIVE'` is accepted, as in FWD1D.
- **`esoln_output`** (`&forward`) also sets how `primary_output = 'modem'` splits its files, as
  FWD1D's `ESOLN_OUTPUT` does. `'NONE'` writes no solution file of the run; the primary's own
  file is then written whole (`'ALL'`).
- **`surface_output`** (`&forward`, spherical build) writes the solution's E and H at the surface
  cell centres, one file per period and mode, in the 14-column format of `primary_surface_output`
  (`3D_MT/SurfaceOutput.f90`). It uses the interpolation of the field data, so a site at a cell
  centre predicts the same values; in a halfspace it matches the primary's surface file to 6e-7 in
  E and Hr, and to 1.1e-3 in Hth, Hph (ModEM's B is averaged over the faces half a cell above and
  below the surface; FWD1D's is exact at r = R_earth).
- **`Primary1D` (Step 2)** has:
  - `primary1d_configure`: validates every key in both builds (`errStop` on a bad value); called
    in `initGlobalData`
  - `primary1d_banner`: rank 0, from `Mod3DMT.f90`; prints nothing in the Cartesian build
  - `primary1d_run_fwd1d(cfg, layered, source, grid, prefix)`: FWD1D itself, with the grid as an
    argument (`read_grid` in the tests; `setup_global_grid` from Step 3)
  - `primary1d_native_to_modem`: negates the r component, conjugates if the time conventions
    differ, then `coordFlip(KELBERT2006 → MODEM_MT, 'field')`. It does not normalize. The result
    keeps a pointer to the global grid; Step 3 re-points it.
- **T2.2 runs on `read_grid` of a coarse `.grd`, not on `setup_global_grid`.** The `.grd` file
  rounds angles to 1e-6°, which puts about 1e-8 between the two grids, so a 1e-12 gate needs the
  same grid on both sides. The `setup_global_grid` route is tested in Step 3 (T3.2).
  `testing/SFF/unit/usa_coarse.grd` is the USA 0.25° grid with 8×8 lateral cells merged
  (36×17×59). Its `.esoln` for 3 periods × 2 modes is small, against 668 MB on the full grid.

### 2026-12-25 (Step 0 implementation)
- **`coordFlip`** (`sg_spherical`): the generic `coordFlip(E, E1, from, to [, kind])` covers
  `rvector`, `cvector` and `rscalar`. Conventions are `grid_convention_t` values with three
  geometric fields, axes / theta / r, whose strings are those of `output_convention_t`:
  - `GC_MODEM_MT`: θφ, `LAT_S2N`, `R_DOWN`
  - `GC_KELBERT2006`: φθ, `COLAT_N2S`, `R_DOWN`
  - `GC_GRIDCALCS`: φθ, `LAT_S2N`, `R_DOWN`. This is the legacy frame GridCalcS computes its
    elements in: transposed, latitude not reversed.

  The names carry a `GC_` prefix so they don't clash with `output_convention`'s public
  `THETA_COLAT` etc. GridCalcS calls `MODEM_MT → GRIDCALCS → MODEM_MT` with `'metric'`, which is
  the old transpose exactly (T0.4: bitwise).
- **Deviation from plan D-C:** `output_convention`'s `reverse_theta_index` and `reverse_r_index`
  are **not** rewritten as calls into `sg_spherical`; the validated global1d file stays untouched.
  The duplication is guarded by test T0.5, which checks bitwise equality with
  `apply_output_convention`.
- **GridCalcS's local `x/y/z` arrays** stay hand-built (`y = (90 − xEdge)·π/180`, …). They are in
  the GRIDCALCS frame, not KELBERT2006, so building them from `setup_global_grid` would change
  index order. That is not needed now; revisit only if GridCalcS has to move to KELBERT2006.
- **`setup_global_grid`** keeps ModEM's exact geometry. It does **not** round radii to the metre,
  unlike `read_grid` (`nearest_meter`): the primary must sit on the grid the solver uses.
- `paramfunc.f90` (GLOBAL) gets `use file_units` and `use utilities`. global1d's `griddef`
  re-exports both; ModEM's imports only what it needs. Harmless upstream, so it can be applied
  there too to keep the two files identical.

### 2026-12-25
- **Shared modules:** reconcile, don't copy-and-rename. global1d's support modules (`griddef`,
  `sg_vector`, `utilities`, `math_constants`, `polpak`, `file_units`) are intentionally the same
  as ModEM's. ModEM's copies are extended with whatever global1d needs.
- **`f90/GLOBAL/`** mirrors global1d's and global's `EARTH/` layout, with the same **file**
  names:
  - `ModelSpace.f90` (module `GlobalModelSpace`)
  - `modelParam/{modeldef,modelmap,model_operators,paramfunc}.f90`: modules prefixed `global_`
    (`paramfunc` too, for consistency)
  - `modelParam/model_operators_MPI.inc`: unchanged
  - `FWD/{field1d,field1d_s2,output_convention}.f90`: unrenamed
- **Name clashes:** Fortran mangles symbols with the module name, so only module names must differ.
  A scope that uses both model types renames on `use` (`=>`, standard Fortran 90). The revived
  global branch gets a wrapper, `module ModelSpace; use GlobalModelSpace; end module`.
- **`GridDef`:** there is a single `griddef` module, because `field1d` and the global model stack
  `use griddef`. ModEM's `3D_MT/GridDef.f90` becomes a superset of global1d's:
  - added fields `ph`, `th`, `r`, `dp`, `dt`, `dr`, Mackie `x`/`y`/`z`, `nzCrust`
  - a generic `create_grid` (regional and global signatures)
  - `read_grid`
  - a `coords_convention` tag
- **Source copies:** use global1d's `ModelSpace` and `GridDef` for now. Diff against
  `ModEM-global` later.
- **`coordFlip` and `GridCalcS`** come from the global branch. Keep them, but make them
  convention-driven, using the geometric part of global1d's `output_convention_t`, with a
  **`kind = 'field' | 'metric'`** argument:
  - fields: reversing an index also negates that component
  - metric elements: never negated
  - Goal: grid and field conversions are correct between regional ModEM (`EGBERTKELBERT2012_MODEM`
    geometry) and global ModEM (`KELBERT2006`).
- **`Primary1D`** is derived from `FWD1D.f90` and keeps all of its options, as namelist keys. It
  takes its grid from the ModEM model (`setup_global_grid`), not from a `.grd` file.
- **Spherical coordinates have two uses:**
  - (a) MT with preset l=1 sources: rotated exactly to the region centre, `'modem'` value rescale,
    SFF on by default
  - (b) arbitrary external sources from a `.prm`: taken **unmodified** (no rotation, no rescale,
    any number of modes), never on by default
- **The `FORCE_SPHERICAL` CMake guard** is relaxed to an explanatory status message, plus a
  run-time banner that names the active mode.
- **Depth averaging:** the volume-weighted mean of log σ per earth layer.
- **Primary solver:** S1 (`field1d`) by default; S2 as a cross-check.
- **Testing:** every step on **both** toolchains: WSL gfortran 13 with OpenMPI, and Windows Intel
  `ifx` with Intel MPI (VS 2022 CMake presets, `setvars.bat`). The gfortran and ifx results must
  agree.

### 2026-12-04 (recorded as §0 of the design)
- In the spherical build, SFF with an internally computed primary is on by default for MT forward
  and inverse jobs (overridable).
- Default source: the two l=1 MT modes. Mode 1 is uniform H toward local north; mode 2 is uniform
  H toward local **west**, with c₊ = −1/√2, c₋ = +1/√2, equal in amplitude to mode 1.
- The primary is **exact**: the source is rotated to the region centre, with no fake-pole
  translation. The SFF interior source stays −iωμ₀(σ−σ₁ᴅ)E₁ᴅ.
- Normalization: an internal primary uses `EGBERTKELBERT2012_MODEM` (÷ iωμ₀G); a file primary is
  used unscaled. Both can be overridden.

### 2026-12-25 (later)
- `model_operators_MPI.inc` is copied **unchanged**, with the same file name and routine names.
- The 5 bare `stop 1` calls in `output_convention.f90` become `errStop`, here and upstream in
  global1d (approved).
- Arbitrary sources (use b) default to **`source_convention = 'LWS'`**. To be revisited when that
  problem is taken up.
- **Workflow:** one commit per step. Push to `origin/spherical-sff` only after Claude has validated
  the step **and** the user has approved it.

### Still open
- **Reminder (user, 2026-12-27): rerun all the sensitivity and gradient tests separately,
  later**, beyond the reduced Step 6 suite (2 periods × 11 sites): `-A J`, `-S`, `-g`, `-M`
  vs `-F` differences, `-T`, and NLCG, with SFF on and off, on fuller data (all periods and
  sites of the reduced and the full templates), with (E) and (U), and on both toolchains. Also
  the two Step 6 tests not run: T6.4 (spherical vs Cartesian J patterns) and the inversion of
  Cartesian-generated data on the (E) grid. Use solver tolerance 1e-10 for `-g`, `-M` and any
  cross-compiler or SFF-vs-legacy inversion comparison (see the findings).
- Three-way diff of `ModelSpace` and `GridDef`: `ModEM-global` vs global1d.
- **The MF forward formulation in spherical coordinates: done (2026-12-28).** It runs with the
  generic operator `FWD_CtC/modelOperator3D.f90` and `sg_diff_oper_generic.f90`; the refusal
  (`1e5646d1`) is removed. Validated against SP and SP2 (forward, SFF on and off, serial and
  MPI) and with the full `-A`/`-g` matrix, on both toolchains: `docs/MF_spherical_report_and_plan.md`
  §8. Found on the way: upstream #14 (the boundary-edge source, which was also the MF `-A J`
  asymmetry) and #15 (`BICG`).
- **The time convention of complex source coefficients, LWS (user, 2026-12-28): planned,
  after the MF activation and the upstream propagation.** The LWS coefficients are complex and
  authored for +iωt; the `LWS` preset is mislabelled `TIME_NEGATIVE`. Today the time
  convention is applied only to the output (`apply_output_convention`,
  `primary1d_native_to_modem`): the coefficients are never conjugated, which is right only for
  real coefficients. Both 1D solvers and ModEM are natively -iωt, and one preset plays two
  roles (the coefficients' convention and the output's). With `LWS` = +iωt as the code stands,
  the two conjugations would cancel and treat c as a -iωt amplitude.
  - Plan: relabel `LWS` `TIME_POSITIVE`; conjugate the source coefficients once, next to
    `rescale_source_coeffs`, when the source convention's time differs from the solver's
    native; solve the primary and the 3D problem in -iωt; hand the primary to ModEM always in
    the convention ISIGN gives (not the source preset's); FWD1D-style file output keeps its
    per-preset output convention. The same change in global1d's FWD1D.
  - Why it is exact: A₋ = conj(A₊) for the 1D and the 3D operators (real σ, real grid), so
    A₋⁻¹ conj(c) = conj(A₊⁻¹ c), the SFF source -ISIGN iωμ (σ-σ1D) E_p included. IEEE
    arithmetic is conjugation-symmetric: equal to round-off, likely bit for bit (library
    complex functions may differ by ulps). Conditions: real σ and ε; only real factors on the
    coefficients (Condon-Shortley, normalization, RADIAL_POTENTIAL: all real); no hard-coded i
    (the `modem_normalize` factor 1/(iωμG) is one; not used by LWS, normalization 'none';
    audit the 1D path for others).
  - The data: no new output conjugation. `DataIO_ASCII` conjugates per data block from the
    header's sign line (`exp(+i\omega t)`), on reading and on writing. Exact for the complex
    types (impedances, tipper, interstation TF, the field types). To check before use with
    +iωt data: `Off_Diagonal_Rho_Phase` (the phase sign logic looks inverted: it negates when
    not conjugating), `Phase_Tensor` (the whole tensor changes sign), `Exy_Ampli_Phase` (no
    convention handling). `.esoln` files stay -iωt.
  - Tests: real coefficients byte-identical to today (up to the sign of a zero imaginary
    part); the phase test (source × e^{iφ}: internal E × e^{-iφ}, impedances unchanged, data
    written in +iωt × e^{+iφ}); a +iωt data file round trip; the LWS primary and predicted
    data against the +iωt MATLAB/SIEM reference (also settles the Condon-Shortley hypothesis).
  - Order (user, 2026-12-28): the MF activation commit; then propagate the bug fixes and the
    symmetry test additions to `upstream/develop` (not `main`), validated; then this step.
- **`-A O`, the operator test inside ModEM: tabled (user, 2026-12-28), to do later.**
  Upstream parses `-A O model.rho data.dat [fwd.ctrl]` and lists it in the help, but
  `Mod3DMT.f90` has no case for it ("not yet implemented"). Plan: `Otest(sigma0, allData)`
  in `SENS/SymmetryTest.f90`, set up through `initSolver` at the data's first period; the
  checks of `testing/MF/t_diffop.f90` (Curl, Grad, Div adjoints; Div Curl = Curl Grad = 0)
  and `t_mfop.f90` (V_E A symmetric, the adjoints of `MultA_N`, `M1solve`, `M2solve`,
  `AdjtBC` vs A_IB, `DivCgrad` symmetric, definite, = V_N DivC Grad), fixed seed, PASS/FAIL
  lines; MF only (`SP_FORM`: stop with a message); the master only under MPI; an `O` test in
  `run_adjoint_matrix.sh` (`adj_parse.py`), tol 1e-10. About 300 lines, mostly moved from the
  two test programs; keep `t_mfop` for the fused-vs-generic comparison of two builds.
- **The speed of the generic MF operator: tabled (user, 2026-12-28), to revisit once spherical
  MF runs correctly.** In Cartesian coordinates it takes 1.8 times the wall time of the fused
  Cartesian module (81 vs 45 s, gnu, cylinder `-F`), at 5 MB less peak memory. The gprof
  profile splits the extra time about evenly between the two `Curl`s of `Maxwell`, the D-ILU
  sweeps (couplings computed on the fly) and the divergence correction (`Div`: several
  divisions per node). Options, in the order proposed: (1) memory-neutral restructuring
  (branch-free couplings, one flux per edge per line in `Div`); (2) 2D coefficient arrays from
  the separable elements (negligible memory); (3) stored reciprocals (8–16 bytes per edge, not
  recommended). Report §4.5, and the commit messages of `24550336` and `cbb554f8`.
- **Resolved (2026-12-28): it was upstream #14, the Jmult source on the boundary edges
  (`051a0510`); MF `-A J` now 4.5e-6, gated.** MF `-A J` on the Cartesian cylinder: 0.3 %
  asymmetry, inherited from `main` (2026-12-27). d^T J m = 1.29200e7 vs m^T J^T d = 1.28815e7. The asymmetry stays at
  tolerance 1e-10, and a `main` build gives the same digits. The J^T side agrees with SP and
  SP2, so Jmult (MF's linearized forward problem) is the outlier. The matrix records it as
  KNOWN. To investigate (`docs/adjoint_gradient_test_report.md` §4).
- **ifx: crashes at the end of a run (found 2026-12-27, not from Step 8).**
  - **Serial `-S`: fixed (upstream #13, `48422788`).** It crashed in the cleanup:
    `deall_sensMatrix` looped over `dm` with unset bounds. It went unnoticed because Steps 6 to 8
    ran their jobs in the background (`gate job ... &`), where a failed job was not
    counted. They now count failed jobs from a file.
  - **MPI, still open.** A run crashes now and then with an access violation after
    `MPI_Finalize` and the run report, once all its output is written: Step 7's `pout_np3`
    once, and one MPI `-A J` in the matrix. Both times many MPI jobs were running at once.
    It did not come back in 14 runs: 3 alone, 8 with four at a time, and 3 with the
    `/check:all` MPI build, which reported nothing. gnu never shows it. If it returns, look at
    the process exit after `MPI_Finalize` (Intel MPI's teardown, the runtime's
    finalization).

---

## Findings that aren't obvious from the code

- **The `-A` and `-g` matrix (2026-12-27; `docs/adjoint_gradient_test_report.md`).**
  - Coverage: MF, SP and SP2 × Cartesian, spherical with SFF and spherical without SFF ×
    serial and MPI, on both toolchains.
  - Results: 0 FAIL. MPI equals serial to every digit, after fixes #10, #11 and #12 and
    `8bd83ab6`. Before those fixes, MPI L, P and S differed from serial by 2e-3 to 16 %, from the
    yZMax unpack and from the start guess that was not zeroed.
  - S is exactly symmetric; L and P to round-off; J to the solve tolerance (SP 1e-6, SP2 5e-5).
  - With file BCs (`-A L`/`P` with e, `-A S`, `-b`) the SFF is not used: those runs take the
    legacy boundary values from the file.
  - On Windows, Intel MPI's `MPI_Init` can fail with "unable to allocate shared memory" when
    many MPI jobs run at once. The matrix now retries such runs.
- **ifx: the preset source and the written-and-read source are not bit-identical.**
  - The `-E average src.prm` primary and the preset primary differ by 1.4e-15 on ifx; on gnu
    they are byte-identical.
  - ifx writes and reads `es24.16` exactly (tested on 10^6 values), so the coefficient file
    is not the cause. The two paths reach the coefficients by different arithmetic, which
    ifx's default fast floating-point model rounds differently.
  - The total field then differs by about 1e-5, because the solver stops after a different
    number of iterations.
  - run_step8 therefore requires identical bytes on gnu and uses tolerances on ifx: 1e-12
    for the primary and 1e-4 for the total field and the data.
- **Two routes to the same 1D model agree only to the solver tolerance.** On the cylinder,
  `-E` with `Primary1D.model.prm` (the averaged model written out) and with `'average'` give
  the same primary to 1.5e-15, but total fields that differ by 2.5e-5: the log10 round trip
  of the layer values changes σ₁ᴅ at the rounding level, and the QMR iterations stop at a
  different count (125 vs 127). On the halfspace (dE = 0) they agree to 1.5e-15.
- **The gradient test needs a tight solver tolerance.** At the default QMR tolerance (1e-7)
  `-g` showed a 5 % bias between f(m0+dm) − f(m0) and the directional derivative, the same
  with SFF on or off and in the Cartesian build, so not an SFF effect: the finite difference
  of the penalty takes the difference of two solves, each with a relative error of about the
  tolerance. At 1e-10 the bias is 3e-4 for dm = 0.01 and 4e-5 for dm = 0.001 (Step 6, T6.2).
  The same holds for `-M` against a forward difference of `-F` runs.
- **NLCG paths at the default tolerance differ between compilers by a few %, and that is
  the solver, not SFF.** At 1e-7 the initial gradient norms of gnu and ifx differ by 4.7e-4
  (SFF) and 1.5e-4 (legacy), against the converged value (1e-10) by about 1e-3 for both. The
  first quadratic line search starts from a trial step of 1 model unit, where the curvature
  term is only 1.5 % of the change in the penalty, so the fitted step differs by 2.6 % (SFF)
  and 0.6 % (legacy), and the paths separate; after 5 iterations the rms agree within 0.3 %.
  At 1e-10 the two compilers give the same gradient norm to 6 digits and the same
  first-iteration rms within 1e-5, and SFF and legacy agree within 1e-4 (45.914 vs 45.910).
  So the 1.5 % SFF vs legacy difference after one iteration at 1e-7 (46.32 vs 47.00) is
  also the solver tolerance. The ifx-vs-gnu inversion gate is therefore one iteration at
  1e-10.
- **ModEM's LOG10 conversions are single precision.** `setType_modelParam` (`ModelSpace.f90`)
  converts between LOG10 and LOGE/LINEAR with `log(10.)`, a default-real constant (relative
  error 1.4e-8). A LOG10 model is therefore off by about 1.4e-8·|log10 ρ| in its log
  conductivity. T4.2 saw 2.2e-8 for the LOG10 copy of the cylinder (LOGE and LINEAR: 1.2e-14).
  Fixed 2026-12-26 (user decision, separate commit): `log(10.0d0)`. LOG10 models change by
  about 1e-8 in log conductivity; LOGE and LINEAR models are unaffected. Listed in
  `docs/upstream_bug_fixes.md`.
- **The volume-averaged primary moved the cylinder's edge sites by up to 6.5 %** (1000 s; ZXY at
  the sites `021-061`, `041-061`) against the halfspace primary. The cylinder model has a
  vertical contact through the full depth (10 Ω·m in the west 24 of 68 columns, 100 Ω·m in the
  east), crossing the south and north sides. The SFF sets the secondary field to zero on the
  sides, so wherever the side columns differ from σ₁ᴅ the side field is wrong by about
  |Z(column)/Z(σ₁ᴅ) − 1|. Measured one cell in: with the halfspace, 64–77 % on the S, N and W
  sides and 0.1–3 % on the east side; with the volume mean (≈40 Ω·m), 29–83 % on all four.
  The sites near the east side see the difference. Against Cartesian: volume mean ZXY 6.6 % max,
  0.42 % median; halfspace 4.6 %, 0.27 %. This led to the boundary rule (decisions, Step 4
  amendment). No layered model can match a structure that crosses the sides; the options are
  more padding, nesting, or side values that vary along the sides (not implemented).

- **global1d's `deall_modelParam` frees an undefined pointer** unless the `modelParam_t` is a
  static. It runs `deallocate(P%crust%cond, STAT=status)` whenever `P%allocated` is set, but
  `modelShell_t%cond` has no `=> null()` and nothing allocates it for a `.prm` read. `STAT=` does
  not protect against an undefined pointer. FWD1D is unaffected because its variables are
  main-program statics, which start zeroed. Primary1D's are stack locals, so it crashed in `free()`
  in about half of the release runs and in none of the debug runs or the runs under gdb (gdb turns
  off address randomization). Fixed in ModEM's `f90/GLOBAL` by default initialization (decision
  2026-12-26), and the same fix is in global1d's working tree, not yet committed there.
- **ModEM's `PI` is wrong in the 11th decimal:** `math_constants` has `PI = 3.14159265357898`
  (true value …358979, the digits transposed), an error of 1.1e-11. global1d's copy is identical,
  so the two codes agree. It is not changed, but tests at 1e-12 must not compare against
  `acos(-1)`: T3.1 builds its centre from `acos(0d0)`.
- **The data reader sets `nPol = 2` for every transmitter**, SFF included; the mode count of an
  SFF run comes from the primary (the `.esoln` for a file primary, the source file for use b).
- **The halfspace null test (T3.5) misses the analytic Z by up to 0.11 %** (3.98 s) on the cylinder
  grid. dE is exactly 0, so this is the 3D operator's own discretization of the plane wave, not
  the primary. The dominant term is the first-order surface stencil (first earth dz = 28.26 m):
  emulating it gives 9.96e-4 at 3.98 s and 2.5e-4 at 63 s, and the error scales as √T as
  expected. The legacy boundary conditions give 1.06 %.

- **Identical modules:** `math_constants` (`EARTH_R = 6371` km) and `polpak` are identical in ModEM
  and global1d.
- **ModEM supersets:** ModEM's `utilities` (MPI-safe `errStop` via `ModEM_abort`) and
  `sg_vector` (`place_holder`, checked I/O) are supersets of global1d's.
- **`file_units`:** global1d adds `ioQRESP = 26`, which is free in ModEM.
- **`ModEM-global` vs global1d:** `modelmap`, `model_operators`, `paramfunc`, `GridCalc`,
  `sg_spherical`, `sg_vector` and `utilities` are identical. `modeldef` differs only by
  global1d's `nModes`. `ModelSpace` differs by 103 lines and `GridDef` by 28.
- **Two `grid_t` layouts:**
  - global1d and global: `nx` = φ, `ny` = θ colatitude N→S, radians, `r` in km, `r(1)` at the top
    of the air
  - regional ModEM: `nx` = latitude S→N, `ny` = longitude, degrees, depth in m

  `field1d` reads `grid%nx` as the φ count.
- **ModEM's `coordFlip_*`** (`sg_spherical`) only transposes x↔y; the θ and r reversals are
  commented out. It is called only from `GridCalcS`, about 20 times, all on metric elements. The
  global branch defines it but never calls it.
- **global1d's validated path to ModEM's grid:** `apply_output_convention` (reverse θ, negate θ;
  reverse r, negate r), then `transpose_12_reverse_3` in FWD1D's `.esoln` writer.
- **FWD1D's committed default** is `OUTPUT_CONVENTION = 'LWS'`, although its comments say
  `EGBERTKELBERT2012_MODEM`. When comparing, always run FWD1D with an explicit convention.
- **MPI module name:** under `#ifdef MPI`, global `model_operators.f90` uses `MPI_declaration`;
  ModEM's module is `Declaration_MPI`.
- **`model_operators_MPI.inc`** routine names (`create_model_param_place_holder`, `Pack/Unpack_
  model_para_values`) match ModEM's 3D `ModelParam_MPI.inc`. That's harmless, because they are
  module-scoped.
- **Test model pairs:** matched Cartesian and spherical models for brute-force comparison are in
  `debug-serial/CylinderModel/` (`Halfspace`, `CylinderModel`, 48×68×44, 6-period templates). They
  are not committed.
- **The grid as read by `read_modelParam` (WS format) has `xEdge`/`yEdge` without the origin.**
  `read_modelParam_ws` calls `update_airlayers` → `setup_grid` **before** it reads the origin
  line. `grid%ox`/`oy` are set, but `xEdge(1) = 0` (USA 0.25°: `ox` = −0.574°, `xEdge(1)` = 0;
  cylinder: ox = −200 km Cartesian, 43.2° spherical). Investigated 2026-12-25:
  - **Not affected:** the solver, metric elements, data functionals (serial and MPI), and the
    SFF `-E` path. They all work on a `copy_grid`, which reruns `setup_grid` (`modelOperator3D`'s
    `mGrid`, SensComp's `setGrid`). Or they re-read the grid from an `.esoln` header and run
    `setup_grid` (`read_solnVectorMTX(grid, …)`). MPI (np=4) data are byte-identical to serial.
  - **Affected: nested BCs** (`NESTED_BC`, fwd.ctrl's E0 file). `interpolate_BC_from_E_soln(…,
    grid, …)` takes the boundary sample points from the main grid's `xCenter`/`xEdge`/`yEdge`
    (`nestedEM`'s `OneSliceAtCenter`). They are shifted by (−ox, −oy) relative to `Large_Grid`,
    which is correct.
  - **The nested-BC path also crashes** before any of this matters: no one allocates `bAll`
    before `unpack_BC_from_file` (serial and MPI). It segfaults in `initSolver`
    (`bAll%combs(iTx)`), in the pristine code too.
  - **Self-nesting test** (a model nested in its own `.esoln`; throwaway worktree
    `ModEM-nesttest`, `bAll` allocated). Max relative difference from the original run, ZXY/ZYX:
    Cartesian 1.7e-3/1.8e-2 with the grid as read, 8e-5/2e-5 with a `copy_grid`; spherical
    2.2e-2/1.8e-2 against 4e-5/2e-5. The cylinder's boundary region is nearly 1D, so the effect
    is mild here. A model with lateral structure near the edges would be hit much harder.
  - **Fixed 2026-12-25** (separate commit, approved):
    - `read_modelParam_ws` reruns `setup_grid` after it reads the origin and `rotdeg`.
    - `read_modelParam_mackie` calls `setup_grid` (it never did).
    - `unpack_BC_from_file(grid, bAll)` creates `bAll` itself. This also fixes the MPI workers on
      the RHS-file and E0-file BC paths, where nobody allocated it.
    - Harness: `nest_cart_cyl` and `nest_sph_cyl_U`, gated by `check_nest.sh`.

    Results:
    - All B1/B2 outputs are byte-identical to the baseline.
    - Nest gates: gnu serial ≤ 8.3e-5; gnu MPI np=4 ≤ 2.1e-5; Intel serial ≤ 9.5e-5.
    - The Mackie fix is compiled but untested: no test model is in that format.
- **Debug builds can't run a case:**
  - `-ffpe-trap=zero` stops in `update_airlayers` → `copy_grid(oldgrid, grid)` → `setup_grid`:
    `1/dz` before the air `dz` are set.
  - `-fcheck=pointer` stops in `update_txDict`: `size(txDict)` on an unassociated pointer.
  - Both are harmless in release. `-fcheck=bounds` alone runs.
- **Legacy spherical BCs (baselines, 2026-12-25):** on the cylinder model, the `-E` (nested 1D
  primary from file) runs are *worse* than the `-F` uniform-source runs vs Cartesian: ZXY 34 %,
  ZYX 11 % at 1000 s at the anomaly sites, against 4.7 % and 2.0 %. On the halfspace both are
  within about 1 % of the analytic response. These are the numbers the internal primary has to
  beat.
- **The `debug/run_E_tests.sh` data file is stale:** its "+ SFF" `Full_Impedance` block is rejected
  by the current reader. B3 uses `USA.0.25x0.25.E3D.TIE.LMM1-2.3per.MT.dat` and `sff_2mode.dat`
  instead.
- **ifx error #6645** in pristine `modelParam_IO_Binary.f90`: separate module procedures were
  declared as plain `subroutine`. Fixed with `module subroutine` (Step 0); gfortran accepts both.
- **ModEM file-name arguments are `character(80)`.** Long absolute paths are silently truncated;
  the harness passes relative paths.
- **USA 0.25° `-E` runs need about 6.7 GB each.** Two of them under WSL, alongside other jobs, got
  `sph_E2mode` OOM-killed; run B3 alone, with `JOBS=1`, under WSL.
- **`.gitignore`** has `Testing` (case-insensitive on Windows), which hides all of `testing/`;
  `testing/SFF/` is re-included explicitly. `debug/` and `debug-*/` (test inputs) are not in git.
- **`create_cvector`'s `gridType` is `character(len=80)`, not assumed length.** Passing
  `trim('EDGE')` makes it read past the actual argument: it prints "not a known tag" and the
  caller segfaults. Pass `EDGE`/`FACE` (GridDef, length 80) or a length-80 variable.
- **`Primary1D` vs standalone FWD1D is not bitwise** (normwise ≤ 2e-14 on the `.esoln`, 1.7e-13 on
  the 6-digit ASCII files). The cause is compile flags: ModEM builds with `-O3`, FWD1D with
  global1d's `-O2`. The ASCII surface and Q-response files come out identical.
- **No "fake grid" options (2026-12-25, after Step 2, at the user's request):** nothing a user sets
  suggests that the grid is rotated or moved.
  - `&spherical_mt` (`fake_grid`, `fake_center_latlon`, `fake_data_orientation`, from commit
    `480538dc`) was read and sent over MPI but never used. Removed, with its `userdef_control`
    fields and its section in `docs/source/modem_namelist.rst`. A namelist that still has it (every
    generated namelist did) is accepted, and the section is ignored with a warning.
  - `primary_fake_center[_latlon]` (Step 2) is gone from `&primary1d`. FWD1D's fake pole survives
    only as `primary1d_cfg_t%fake_center`, which the unit tests set for FWD1D parity (T2.3,
    `s1_fake`).
  - `userdef_control` counts are now `N_FLOAT_DOUBLES = 3` and `N_LOGICALS = 4`.
  - The "rotate to fake pole" comments in `f90/GLOBAL/FWD/field1d*.f90` are global1d's own and stay,
    to keep the two copies in step.
- **B3 runtimes (USA 0.25°, `-E`, 3 periods, serial):** gnu about 3000–3200 s per case, Intel about
  3600 s. Steps 0 and 2 leave B3 byte-identical on both toolchains.
- **The banner's options lines** describe the internal primary only. In `-E`, nested or legacy runs
  they are marked "(not used in this run)": the file primary is never rotated or rescaled.
- **Nested-BC results differ between MPI and serial** (gnu, np=4) by about 1e-5 in Z; the nest
  gate holds for both. This is unchanged since the fix commit: the Step 2 MPI nest results are
  byte-identical to the fix commit's. Non-nested MPI runs are byte-identical to serial.
- **Calling a `.bat` from Git Bash:** `cmd //c name.bat` isn't found by bare name (`.\name.bat`
  works), and paths with spaces don't survive the quoting, so the harness passes relative paths.
  In the batch file, `for /r` does not accept a loop variable as its root.
- **Toolchains:** WSL has gfortran 13.3, cmake, OpenMPI and python3 with numpy. Windows has oneAPI
  `ifx` and Intel MPI under `C:\Program Files (x86)\Intel\oneAPI`, and CMake bundled with VS 2022
  Community. There is no Fortran compiler in Git Bash itself.
