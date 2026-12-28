# testing/SFF — test harness for the internal 1D primary (SFF)

The plan, the list of tests and the results log are in
`docs/SFF_internal_primary_implementation.md`.

| script | what it does |
|---|---|
| `build_gnu.sh <src> <buildroot> cfg…` | WSL gfortran/OpenMPI builds into `<buildroot>/gnu-<cfg>` (`cart sph sph-dbg cart-mpi sph-mpi`); `FORM=MF\|SP\|SP2` (default SP2) picks the forward formulation, and MF and SP build into `gnu-mf-<cfg>`, `gnu-sp-<cfg>` |
| `build_intel.bat <src> <buildroot> cfg…` | the same with Windows ifx/Intel MPI (VS 2022 CMake/Ninja), into `intel-<cfg>` (`FORM` in the environment: `intel-mf-<cfg>`, `intel-sp-<cfg>`) |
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
| `unit/surface_e.py cart <sph> <cart> <hs_sph> <hs_cart>`, `norm <none> <modem>`, `surface <surf> <surf_air2> <modem> <modem_air2>` | T5.3: the surface field vs Cartesian (per-cell surface / top-of-air transfer, the halfspace geometry factor divided out); `'none'` / `'modem'` = iωμ₀G; `'surface'`: E = 1 at the surface at the centre for two air thicknesses, and the same field in the earth (see the section below) |
| `unit/run_step6.sh <buildroot>` | Step 6 tests T6.1–T6.6 (`-A J`, `-S`, `-g`, `-M` against `-F` differences, a 5-iteration `-I` NLCG, each with the default SFF and with `SFF = .false.`; MPI np=4 vs serial when `<buildroot>/gnu-sph-mpi` exists); `TC=intel` for ifx, which also compares with the gnu run |
| `unit/run_step7.sh <buildroot>` | Step 7 tests T7.1–T7.4 (the primary under MPI, computed on demand: `-F`, `-M`, `-T` at np = 2, 3, 5 byte-identical to serial; every (transmitter, mode) computed once per rank; `primary_output = 'modem'` on the master; `SFF = .false.`; an error in the primary stops every rank); `TC=intel` for ifx and Intel MPI, which also compares with the gnu run |
| `unit/run_step8.sh <buildroot>` | Step 8 tests T8.1–T8.3 (`-E` with a source `.prm`: `-E model average Primary1D.source.prm` reproduces the default run byte for byte (ifx: to round-off and the solver tolerance), and the model-file routes and a primary field file on the halfspace; the `.esoln` header tags; the mismatched inputs that stop the run; the `esoln_output` split files against the single file, serial, MPI and `-E`); `TC=intel` for ifx, which also compares with the gnu run |
| `unit/esoln_blocks.py tag <f> [expected]`, `same <a> <b> <label>`, `close <a> <b> <tol> <label>`, `concat <all> <label> <parts…>` | a ModEM `.esoln` as records: the header tag; the same grid and field blocks byte for byte (the tags may differ); the same within a relative tolerance per component; split files that concatenate to the single file |
| `unit/source_prm_edit.py <in> <out> drop-period <k> \| keep-modes <n>` | a global1d source `.prm` with a period left out, or fewer modes (T8.2) |
| `unit/mpi_primary_check.py <log> [--none]` | T7.2: from an MPI run's output, each rank computed each (transmitter, mode) primary at most once and only for its own tasks; `--none`: no primary was computed |
| `unit/run_adjoint_matrix.sh <buildroot>` | the `-A J, Q, L, P, S` symmetry tests and the `-g` gradient test over MF, SP, SP2 × Cartesian, spherical (default SFF and `SFF = .false.`) × serial, MPI (MF in spherical coordinates with the generic operator); `TC=intel`, `FORMS`, `NP`; results in `<buildroot>/adjmat[-intel]/results.tsv` (report: `docs/adjoint_gradient_test_report.md`) |
| `unit/adj_parse.py <J\|L\|P\|Q\|S\|g> <log> [tol]`, `same <test> <a> <b> [tol]` | the two numbers of a `-A` or `-g` log and their relative difference, PASS/FAIL at `tol`; `same`: two runs (MPI and serial) give the same numbers |
| `unit/adj_quote.py <gnu adjmat> <intel adjmat> <out.md>` | the result output of every matrix log, grouped by toolchain, formulation and configuration, with the verdicts of `results.tsv` / `results.merged.tsv`: the appendix of `docs/adjoint_gradient_test_report.md` |
| `unit/make_dmodel.py <model.rho> <out.rho> [amp] [--add]` | a smooth model perturbation (a Gaussian blob of amplitude `amp` in ln ρ, LOGE) on the grid of a `.rho`; `--add` writes the model plus the blob |
| `unit/make_synthetic.py <pred.dat> <out.dat> [--error 0.02] [--noise] [--seed 1]` | synthetic data from a predicted `.dat`: errors `error`·√\|ZxyZyx\| per site and period, and with `--noise` seeded Gaussian noise of that size |
| `unit/nlcg_rms.py <NLCG log> [--check] [--compare <other log> <tol>]` | T6.5/T6.6: the rms sequence of an NLCG log; `--check`: the penalty never increases at a fixed λ and the rms falls; `--compare`: the same sequence as another run within `tol` |
| `unit/jm_vs_fd.py <jm.dat> <f1.dat> <f0.dat> [tol]` | T6.3: `-M` output (J dm) against F(m0 + dm) − F(m0), datum by datum, relative to max \|dF\| per component (off-diagonals gated) |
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

## The scale of the primary field, and why spherical surface fields differ from Cartesian ones

Read this before comparing **fields** (`.esoln`) between the spherical SFF and Cartesian
ModEM. Data (impedances, tipper) do not depend on any of it. They are ratios of fields of the
same source modes, so the scale of the source cancels (T5.1: the halfspace Z is within 0.11 %
of the analytic value for every normalization).

**`primary_normalization`** (`&forward` or `&forward_<type>`) sets the scale of a computed
primary. The 1D field of a given source does not depend on where the grid's air ends; only
`'modem'` brings in the air thickness.

| value | the primary is scaled so that | depends on the air layers? |
|---|---|---|
| `'none'` | it is the field of the source as the source convention defines it (use b: the file's coefficients, unmodified) | no |
| `'modem'` | E ≈ 1 at the **top of the air**: the Cartesian code's convention. The field is multiplied by 1/(iωμ₀G), G = (3/2)·√(3/(4π))·d_air, with d_air the air thickness (top of the grid minus the Earth radius) | **yes, by construction** (∝ 1/d_air) |
| `'surface'` | each mode's dominant horizontal E is 1 **at the surface**, in the centre cell of the region (the mean of the cell's two surface edges) | no |
| `'auto'` (default) | `'modem'` for the MT plane-wave preset (use a), `'none'` for a source file | — |

`'modem'` is the default because it imitates the Cartesian field magnitudes. It gives E = 1
at the top only approximately: G is the l = 1 surface field per unit source in the
deep-induction limit at the equator, times d_air. Rerun with another air thickness and the
'modem' field below the air changes by the ratio of the thicknesses (T5.3 prints it). The
'surface' field stays the same.

### The Cartesian surface field

Cartesian ModEM sets E = 1 at the top of the air. In the flat air (σ = 0, quasi-static, no
lateral variation) d²E/dz² = 0, so E is linear in the height h above the ground:

$$E(h) = E_s\,(1 + h/C), \qquad C = -E/(\partial E/\partial z) \text{ at the surface (z down)},$$

where C is the Earth's C-response. With E(d_air) = 1, the surface field is
**E_s = C/(C + d_air)**: it depends on the air thickness and on the period. Under `'surface'`
the spherical code has E_s = 1 instead. The two fields then differ by (C + d_air)/C, by design.

### The spherical air shell: E = αr + β/r², not linear

In the insulating air shell the magnetic field is a potential field, **H** = −∇V, with

$$V = R\left[a\,(r/R)^l + b\,(R/r)^{l+1}\right] Y_l^m,$$

where a is the external (source) part and b the internal (induced) part. The E-field of the
mode is toroidal, **E** = ψ(r) r̂ × ∇₁Y_l^m (∇₁: the gradient on the unit sphere). Its curl
has the radial component −l(l+1)ψY_l^m/r. Faraday's law (e^{−iωt}),
∇×**E** = iωμ₀**H** with H_r = −∂V/∂r, then gives

$$\psi(r) = \alpha\, r^l + \beta\, r^{-(l+1)}, \qquad
\alpha = \frac{i\omega\mu_0\, a\, R^{1-l}}{l+1}, \qquad
\beta = -\frac{i\omega\mu_0\, b\, R^{l+2}}{l}.$$

For the MT source (l = 1) this is **ψ(r) = αr + β/r²**. Both coefficients come from the
magnetic potential:
- α comes from the source part a;
- β comes from the induced part b;
- their ratio is set by the Earth below: b/a is the Q-response Q₁, so β/α = −2Q₁R³;
- the normalization sets the common scale of the two.

Over a thin shell (d_air ≪ R) both terms are linear in h to first order, and the flat
profile returns.

With d_air = 1000 km on R = 6371 km, the shell is not thin. The Earth fixes ψ at r = R
through its C-response (Z = iωμ₀C). With r pointing outward, the horizontal H is
(1/r)·d(rψ)/dr, so C = rψ/(d(rψ)/dr) at r = R. Take a good conductor (|C| ≪ d_air,
ψ(R) → 0, Q₁ → ½, β → −αR³) and b_top = R + d_air. Then

$$\frac{\psi(R)}{\psi(b_{top})} \to \frac{3\,C\,b_{top}^2}{b_{top}^3 - R^3},
\quad\text{while the flat profile gives}\quad \frac{C}{d_{air}},$$

so (surface E / top-of-air E), spherical over flat, is

$$\frac{3\,b_{top}^2}{R^2 + R\,b_{top} + b_{top}^2} = 1.1488.$$

With the full C of the 100 Ω·m halfspace it is 1.1487 at 4 s and 1.1474 at 1000 s. T5.3
measures **1.1510**, the same in every cell, period and mode to 7.8e-4:
- the spherical primary matches the analytic shell value to 4 digits (|E_s/E_top| = 0.11929
  at 1000 s, both);
- the Cartesian solver's surface field is 0.3 % below its analytic C/(C + d_air).

Under `'modem'`, then, the spherical surface field is about 1.15 times the Cartesian one for
the same top value. That is geometry, not an error.

**To compare fields with a Cartesian run:** compare (surface E / top-of-air E) of the same
component in the same cell, and divide out the halfspace geometry factor, as
`unit/surface_e.py cart` does. Or compare data.
