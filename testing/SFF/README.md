# testing/SFF — test harness for the internal 1D primary (SFF)

The plan, the list of tests and the results log are in
`docs/SFF_internal_primary_implementation.md`.

| script | what it does |
|---|---|
| `build_gnu.sh <src> <buildroot> cfg…` | WSL gfortran/OpenMPI builds into `<buildroot>/gnu-<cfg>` (`cart sph sph-dbg cart-mpi sph-mpi`) |
| `build_intel.bat <src> <buildroot> cfg…` | the same with Windows ifx/Intel MPI (VS 2022 CMake/Ninja), into `intel-<cfg>` |
| `run_cases.sh <gnu\|intel> <buildroot> <runroot> cases\|all` | forward cases B1–B3 (header lists them) |
| `compare_dat.py a.dat b.dat [--identical]` | compares two ModEM data files: rel/phase differences and worst sites |
| `analytic_halfspace.py <template> <out> [--rho ρ \| --prm layered.prm]` | analytic plane-wave impedance of a halfspace (B1) or of a layered global1d `.prm` |
| `baseline_report.sh` | the Step 1 comparison report |
| `make_reduced_template.py`, `shift_origin.py` | regenerate `data/` and the equator-centred `_E` models |
| `make_layered.py <grid.rho> <out.rho> <out.prm> [top:bot:ρ …]` | a laterally uniform layered model on the grid of a `.rho`, as a ModEM `.rho` and a matching global1d `.prm` (one layer per grid layer) |
| `make_sff_template.py <MT template> <out> <nmodes> <nsites> <periods…>` | an SFF raw-field template (`+ SFF MODE nn` blocks) from the sites of an MT template; `data/cyl_sff3_U.dat` is 3 modes × 3 periods × 8 sites |
| `check_nest.sh <runroot>/<toolchain>` | gate: the `nest_` self-nesting cases reproduce their base cases (off-diagonal Z ≤ 1e-3) |
| `unit/run_unit_gnu.sh <buildroot> <baseline buildroot> <global1d>` | Step 0 unit tests T0.3–T0.7 |
| `unit/run_step2_gnu.sh <buildroot> <global1d>` | Step 2 tests T2.2, T2.3, T2.5: `Primary1D` vs standalone FWD1D, one FWD1D build per option variant |
| `unit/run_step2_intel.sh <buildroot>` | T2.5 and T2.4 with ifx (replays the gnu variants; run the gnu script first) |
| `unit/run_step3_gnu.sh <buildroot> <global1d>` | Step 3 tests T3.1–T3.8 (the computed primary in `-F` runs; anchors against FWD1D on the dump's grid); `TC=intel` or `unit/run_step3_intel.sh` for ifx, which also compares with the gnu primaries |
| `unit/run_step4.sh <buildroot>` | Step 4 tests T4.1–T4.7 (`primary_model = 'average'`, both `average_rule`s, and the report on the layered model); `TC=intel` for ifx, which also compares with the gnu primaries |
| `unit/run_step5.sh <buildroot>` | Step 5 tests T5.1–T5.6 (the per-type configuration: `&forward`, `&forward_mt`, ..., the `spherical_mt` preset and default, the report, `namelist.resolved.nl`, the refusals, mixed MT + TIDE data, and the default vs Cartesian on the (EK) cylinder); `TC=intel` for ifx, which also compares with the gnu run |
| `unit/surface_e.py cart <sph> <cart> <hs_sph> <hs_cart>`, `norm <none> <modem>` | T5.3: the surface field vs Cartesian (per-cell surface / top-of-air transfer, the halfspace geometry factor divided out), and `'none'` / `'modem'` = iωμ₀G |
| `make_equator_km.py <cart.rho> <out.rho> [--data sph.dat cart.dat out.dat]` | the (EK) variant: the Cartesian model as a spherical one at the equator, with the same cell widths in km |
| `unit/average_ref.py [--boundary] <model.rho> <Primary1D.model.prm> [tol]` | T4.2: the depth-averaged model, from true spherical-cell volumes (volume rule) or the median over the side cells (`--boundary`), against the run's |
| `unit/perturb_rho.py <in.rho> <out.rho> [a]` | adds a deterministic lateral pattern, so that every layer's side cells differ (T4.2) |
| `unit/side_secondary.py <run dir>` | T4.7: the report's expected side errors vs the run's secondary field one cell in from each side |
| `unit/convert_rho_type.py <in.rho> <out.rho> <LOGE\|LOG10\|LINEAR>` | rewrites a model file in another `paramType` |
| `unit/test_step3.f90` | `rotation` (T3.1, T3.4), `anchor` (FWD1D on the grid of a dump, T3.2/T3.3), `bc2rhs` (a dump's boundary values as an RHS file, T3.6) |
| `unit/esoln_modes.py <dump> [tol]` | T3.4: the two modes' surface \|E\| at the centre |
| `unit/build_unit_{gnu.sh,intel.bat}` | link a unit-test program against a ModEM build |
| `unit/compare_fwd1d.py [--values] <tol> a b …` | compares FWD1D output files (`.esoln`, ASCII) pairwise; `--values` compares only the numbers and the grid sizes of `.esoln` headers (files from different writers) |
| `unit/usa_coarse.grd` | the USA 0.25° grid with 8×8 lateral cells merged (36×17×59), for the Step 2 tests |

`baseline/<toolchain>/<case>.dat` holds the pristine-code responses (commit `802ba091`) that
regressions are compared against: B1 and B2 (the six cylinder and halfspace cases), and B3
(`sph_E2mode`, 31 MB, and `sph_E2mode_raw`: the `-E` file-primary SFF on the USA 0.25° grid,
whose inputs are local, below).

**Local data, not in git:** the large models come from `debug/` (USA 0.25°, the `-E` inputs)
and `debug-serial/CylinderModel/` (the matched Cartesian and spherical cylinder models).
`shift_origin.py` writes the `_E` models into `debug-serial/CylinderModel/E/`. The unit tests
also read `ModEM-global1d/MTsource/`.
