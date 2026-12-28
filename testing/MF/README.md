# testing/MF: the generic (grid-elements) MF forward operator

| File | What it does |
|---|---|
| `t_diffop.f90` | Unit test of the generic difference operators (`f90/FIELDS/FiniteDiff3D/sg_diff_oper_generic.f90`) on a model grid, random vectors: the adjoint identities of Curl/Curl and Grad/-Div in the volume-weighted inner products, Div Curl = 0 and Curl Grad = 0, and in Cartesian coordinates equality with the operators of `sg_diff_oper.f90` (`Grad` identical). A negative control prints the adjoint error of the old `(J(i)-J(i-1))/l_F` divergence (not gated). |
| `run_diffop_gnu.sh` | Builds and runs `t_diffop` against a Cartesian and a spherical gnu build: `run_diffop_gnu.sh <cart build> <sph build> <model.rho> [work dir]` (WSL) |
| `run_diffop_intel.bat` | The same with ifx, one build at a time: `run_diffop_intel.bat <build> <cart\|sph> <model.rho> <work dir>` (no spaces in the work dir) |

The cylinder model: `debug-serial/CylinderModel/CylinderModel+QuarterSpace+Spherical.rho`.
