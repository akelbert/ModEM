# testing/SFF — test harness for the internal 1D primary (SFF)

The plan, the list of tests and the results log are in
`docs/SFF_internal_primary_implementation.md`.

| script | what it does |
|---|---|
| `build_gnu.sh <src> <buildroot> cfg…` | WSL gfortran/OpenMPI builds into `<buildroot>/gnu-<cfg>` (`cart sph sph-dbg cart-mpi sph-mpi`) |
| `build_intel.bat <src> <buildroot> cfg…` | the same with Windows ifx/Intel MPI (VS 2022 CMake/Ninja), into `intel-<cfg>` |
| `run_cases.sh <gnu\|intel> <buildroot> <runroot> cases\|all` | forward cases B1–B3 (header lists them) |
| `compare_dat.py a.dat b.dat [--identical]` | compares two ModEM data files: rel/phase differences and worst sites |
| `analytic_halfspace.py` | analytic halfspace impedance for B1 |
| `baseline_report.sh` | the Step 1 comparison report |
| `make_reduced_template.py`, `shift_origin.py` | regenerate `data/` and the equator-centred `_E` models |
| `check_nest.sh <runroot>/<toolchain>` | gate: the `nest_` self-nesting cases reproduce their base cases (off-diagonal Z ≤ 1e-3) |
| `unit/run_unit_gnu.sh <buildroot> <baseline buildroot> <global1d>` | Step 0 unit tests T0.3–T0.7 |
| `unit/run_step2_gnu.sh <buildroot> <global1d>` | Step 2 tests T2.2, T2.3, T2.5: `Primary1D` vs standalone FWD1D, one FWD1D build per option variant |
| `unit/run_step2_intel.sh <buildroot>` | T2.5 and T2.4 with ifx (replays the gnu variants; run the gnu script first) |
| `unit/build_unit_{gnu.sh,intel.bat}` | link a unit-test program against a ModEM build |
| `unit/compare_fwd1d.py <tol> a b …` | compares FWD1D output files (`.esoln`, ASCII) pairwise |
| `unit/usa_coarse.grd` | the USA 0.25° grid with 8×8 lateral cells merged (36×17×59), for the Step 2 tests |

`baseline/<toolchain>/<case>.dat` holds the pristine-code responses (commit `802ba091`) that
regressions are compared against.

**Local data, not in git:** the large models come from `debug/` (USA 0.25°, the `-E` inputs)
and `debug-serial/CylinderModel/` (the matched Cartesian and spherical cylinder models).
`shift_origin.py` writes the `_E` models into `debug-serial/CylinderModel/E/`. The unit tests
also read `ModEM-global1d/MTsource/`.
