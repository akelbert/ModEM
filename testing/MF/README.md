# testing/MF: the generic (grid-elements) MF forward operator

| File | What it does |
|---|---|
| `t_diffop.f90` | Unit test of the generic difference operators (`f90/FIELDS/FiniteDiff3D/sg_diff_oper_generic.f90`) on a model grid, random vectors: the adjoint identities of Curl/Curl and Grad/-Div in the volume-weighted inner products, Div Curl = 0 and Curl Grad = 0, and in Cartesian coordinates equality with the operators of `sg_diff_oper.f90` (`Grad` identical). A negative control prints the adjoint error of the old `(J(i)-J(i-1))/l_F` divergence (not gated). |
| `run_diffop_gnu.sh` | Builds and runs `t_diffop` against a Cartesian and a spherical gnu build: `run_diffop_gnu.sh <cart build> <sph build> <model.rho> [work dir]` (WSL) |
| `run_diffop_intel.bat` | The same with ifx, one build at a time: `run_diffop_intel.bat <build> <cart\|sph> <model.rho> <work dir>` (no spaces in the work dir) |

| `run_compare_gnu.sh` | Runs two MF executables, one after the other, on the same `-F` problem and compares them: peak memory, wall time, solver iterations, divergence corrections; the predicted data (`compare_dat.py`) and the E fields (`esoln_blocks.py close`) to a tolerance. `run_compare_gnu.sh <exe A> <exe B> <model.rho> <data.dat> <fwd.ctrl> <work dir> [tol]` (WSL) |
| `run_compare_intel.ps1` | The same on Windows with ifx builds (peak working set). |

Builds: `FORM=MFG` in `testing/SFF/build_gnu.sh` and `build_intel.bat` builds MF with the generic operator (`-DMF_GENERIC=ON`) into `<root>/gnu-mfg-<config>`, `intel-mfg-<config>`.

The cylinder model: `debug-serial/CylinderModel/CylinderModel+QuarterSpace+Spherical.rho`.
