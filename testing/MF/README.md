# testing/MF: the generic (grid-elements) MF forward operator

| File | What it does |
|---|---|
| `t_diffop.f90` | Unit test of the generic difference operators (`f90/FIELDS/FiniteDiff3D/sg_diff_oper_generic.f90`) on a model grid, random vectors: the adjoint identities of Curl/Curl and Grad/-Div in the volume-weighted inner products, Div Curl = 0 and Curl Grad = 0, and in Cartesian coordinates equality with the operators of `sg_diff_oper.f90` (`Grad` identical). A negative control prints the adjoint error of the old `(J(i)-J(i-1))/l_F` divergence (not gated). |
| `run_diffop_gnu.sh` | Builds and runs `t_diffop` against a Cartesian and a spherical gnu build: `run_diffop_gnu.sh <cart build> <sph build> <model.rho> [work dir]` (WSL) |
| `run_diffop_intel.bat` | The same with ifx, one build at a time: `run_diffop_intel.bat <build> <cart\|sph> <model.rho> <work dir>` (no spaces in the work dir) |
| `t_mfop.f90` | Operator test of the MF forward module (`modelOperator3D`, fused or generic) on the grid and conductivity of a model, at one period, random vectors with a fixed seed: V_E A symmetric, `MultA_N(adjt)` its adjoint, `AdjtBC` the transpose of A_IB, `DivCgrad` symmetric, negative definite and equal to V_N DivC Grad, `M1solve`/`M2solve` adjoints, `DivCgradILU` symmetric. Writes the operator outputs to `mfop.bin`; given another build's `mfop.bin`, compares to it (fused vs generic Cartesian: round-off). |
| `run_mfop_gnu.sh` | Builds and runs `t_mfop` against a serial gnu build (all its objects but `Mod3DMT`): `run_mfop_gnu.sh <build> <model.rho> <period> <work dir> [ref.bin]` (WSL) |
| `run_mfop_intel.bat` | The same with ifx: `run_mfop_intel.bat <build> <cart\|sph> <model.rho> <period> <work dir> [ref.bin]` (relative paths) |
| `run_sph_validation.sh` | Spherical MF against SP and SP2 on the SFF cases of `testing/SFF/run_cases.sh` (halfspace and cylinder, U and E primaries), the SFF on and off, serial and MPI np 3; gates MF vs SP2 and MF-MPI vs MF; SP vs SP2 and the halfspaces vs analytic are printed. `run_sph_validation.sh <gnu\|intel> <build root> <run root> [tol] [ptol]` |
| `run_sph_exact.sh` | The SFF exact cases: layered models with the matching 1D primary (U and E grids, the MT preset; a 3-mode arbitrary source), MF against SP2 per component, scaled by its field in that mode; tol 1e-10. `run_sph_exact.sh <gnu\|intel> <build root> <global1d repo> <run root> [tol]`; `SKIP_RUNS=1` compares only |
| `run_compare_gnu.sh` | Runs two MF executables, one after the other, on the same `-F` problem and compares them: peak memory, wall time, solver iterations, divergence corrections; the predicted data (`compare_dat.py`) and the E fields (`esoln_blocks.py close`) to a tolerance. `run_compare_gnu.sh <exe A> <exe B> <model.rho> <data.dat> <fwd.ctrl> <work dir> [tol]` (WSL) |
| `run_compare_intel.ps1` | The same on Windows with ifx builds (peak working set). |

Builds: `FORM=MFG` in `testing/SFF/build_gnu.sh` and `build_intel.bat` builds MF with the generic operator (`-DMF_GENERIC=ON`) into `<root>/gnu-mfg-<config>`, `intel-mfg-<config>`.

The test scripts link all the objects in a build's object directory: a build directory first configured with the other MF operator keeps the stale objects (`3D_MT/FWD/modelOperator3D.f90.o`, `sg_diff_oper.f90.o`), which give duplicate symbols; delete them or use a fresh build directory.

The cylinder model: `debug-serial/CylinderModel/CylinderModel+QuarterSpace+Spherical.rho`.
