# ModEM with ISIGN = +1 (e^{+iωt}): the validation plan and the S1/S2 recode

**Now a build option (§6).** The work below was done on the branch `positive-isign-testing`
(from `spherical-sff` at `f23a8084`; commit `9cf226fd` set `math_constants.f90` `ISIGN = +1`)
and merged back into `spherical-sff`, where ISIGN is chosen at build time:
`-DISIGN_PLUS=ON` builds +1, the default −1. The branch is retired. The sections below keep
the history as it was written; "the +1 build" is now `-DISIGN_PLUS=ON`.

**Goal.** Run the whole code in e^{+iωt}, so that LWS source coefficients, which assume
e^{+iωt}, need no conjugation anywhere (the third option of the LWS discussion, taken all the
way). The code must give the same data as the ISIGN = −1 code. Every complex quantity inside is
the complex conjugate of its ISIGN = −1 counterpart. That is exact for real σ:
A₊ = conj(A₋), so A₊⁻¹ conj(b) = conj(A₋⁻¹ b). That identity is the **test oracle** (§2),
not a means of fixing the code.

**Rule for every fix: ISIGN, explicitly, never conjugation.** ISIGN in `math_constants.f90` is
the one global switch: build with −1 or +1 (now `-DISIGN_PLUS`, §6), and the whole code follows.
Wherever the code has an i that comes from ∂/∂t and is not written with ISIGN, the fix writes
ISIGN into that expression (e^{ISIGN·iωt}, so ∂/∂t → ISIGN·iω and the e^{−iωt} term iωμσ
becomes −ISIGN·iωμσ). No fix conjugates a solution, a primary or an operator to make up for a
hard-coded sign. At ISIGN = −1 each such expression is byte-identical to today's (the factor is
an exact ±1), which V1 checks.

## 1. The audit: what ISIGN reaches, and what it does not

I went through all 109 `ISIGN` uses in `f90/` and every `omega` / `cmplx(0,±1)` / `conjg` site in
`3D_MT`, `SENS` and `GLOBAL`.

**Already ISIGN-consistent** (flips correctly):
- the operators and solvers: MF (`FWD/modelOperator3D` `diag_sign`, `FWD_CtC`), SP, SP2
  (`VomegaMuSig` terms, the SP2 preconditioners `iwus`) and the divergence corrections
  (`iOmegaMuInv`, `i_omega_mu`);
- the sources: CSEM, SFF (b = −ISIGN iωμ₀ dσ E_P) and TIDE (`ISIGN*C_ONE`);
- `SolverSens` P and Q (`minus_i_omega_mu`);
- `EMfieldInterp`: B = curl E / (ISIGN iω);
- `DataFunc`: the impedance phase `atan2(ISIGN Im, Re)` and the phase tensor;
- `DataIO_ASCII`: a complex block is conjugated when its header sign ≠ ISIGN;
- `SensMatrix`: it writes ISIGN into the file.

**Not ISIGN-aware: must be fixed before the +1 runs mean anything:**

| # | Where | Problem under ISIGN = +1 | Fix |
|---|---|---|---|
| P1 | `FWD/boundary_ws.f90` and `boundary_wsS.f90`, through `Mod2d/WSfwd1Dmod.f90` and `WSfwd2Dmod.f90` (rebocc) | The legacy 2D/1D boundary-value solvers hard-code `DCMPLX(0, ωμσ)`, i.e. e^{−iωt}. The BCs of every Cartesian run, and of spherical runs with `SFF = .false.`, would be in the wrong convention. The 3D solve would then be wrong, not merely conjugated. | Write ISIGN into the three operator terms: `WSfwd1Dmod.f90` 46 and 112, `DCMPLX(R_ZERO, -ISIGN*Omue)` (and `-ISIGN*Omue*ss`); `WSfwd2Dmod.f90` 57, `DCMPLX(AA(jj,1), -ISIGN*Omue*AA(jj,4))`. These are the only time-derived i's in the 2D/1D solvers (`FwdTEmod`/`FwdTMmod` reach the operator only through `WSfwd2Dmod`'s `UpdateFreq`), and `boundary_ws*.f90` takes E only, with no i of its own. |
| P2 | `DataFunc.f90` 774–790 (Off_Diagonal_Rho_Phase, linearized) | The phase derivative is `c1 = i·conj(Z)/\|Z\|²` = i/Z. The phase is φ = ISIGN·arg Z, so dφ = Re(−ISIGN·i·dZ/Z), and i/Z is right only for ISIGN = −1. J and Jᵀ of phase data would have the wrong sign. | `c1 = -ISIGN*i*conj(Z)/\|Z\|²`, at both PHS sites |
| P3 | `Primary1D.f90` `primary1d_resolve_conventions` | The target convention is a preset (`EGBERTKELBERT2012_MODEM` and `LWS` are TIME_NEGATIVE), not ISIGN. The primary would reach ModEM in e^{−iωt}. | After the preset is chosen, set `target_conv%time_convention` from ISIGN (the primary always reaches ModEM in ModEM's convention; the LWS plan in the notes says the same) |
| P4 | `Primary1D.f90` 675 (`msfac` = 1/(iωμ₀G)) and `output_convention.f90` 607 | The 'modem' normalization factor is written in e^{−iωt}. Under +1 it should be its conjugate. Data are ratios and do not notice, but raw-field data (`Ex_Field`, ...) and the `.esoln` would. | `1/(−ISIGN·iωμ₀G)`, in the ModEM-facing convention |
| P5 | `.esoln` and `.rhs` files | They carry no time-convention tag. A file written by a −1 build and read by a +1 build is silently wrong: nested BCs, `-E` primaries, and the `-A L/P/S` inputs. | Write `ISIGN` into the `.esoln`/`.rhs` header (the `.esoln` already has header tags, T8.2). On reading, a tag ≠ ISIGN stops the run with a clear message (no conjugation); regenerate the file with the current build. A file without a tag is −1 (all existing files). |
| P6 | `Primary1D.f90` 1497–1507 (`column_impedance`, `intrinsic_impedance`) | Hard-coded e^{−iωt}. It feeds only the boundary report (side errors, magnitudes), so the effect is cosmetic. | Use `-ISIGN` in both, for consistency; the report is unchanged either way |
| P7 | `LWS` preset (`output_convention.f90` 254) | Labelled TIME_NEGATIVE; the coefficients are e^{+iωt} (the user's correction). | Relabel it TIME_POSITIVE (this is in the LWS plan already) |
| P8 | `FWD/modelOperator3D.f90` `DiluSetUp` (MF, Cartesian; found by V2) | The ILU preconditioner's diagonal is `xXO − iωμ₀σ`, the operator's diagonal for ISIGN = −1 only (`Maxwell` uses `diag_sign = ISIGN`). At +1 MF converged slowly or not at all. | `xXO + ISIGN·iωμ₀σ` |
| P9 | `Primary1D.f90` `fill_one` (the SFF primary on the ModEM grid; found by V4) | Converted the solver output to the `EGBERTKELBERT2012` preset's time convention (always e^{−iωt}) instead of the target's, and its 'modem' factor was a third hard-coded 1/(iωμ₀G). At +1 the primary came out in e^{−iωt}. | `st%target_conv` (time from ISIGN, P3); 1/(−ISIGN·iωμ₀G) |
| P10 | `DataIO_ASCII.f90`, the PHS components (write and read; found by V3) | The file phase was +phase when the block is conjugated and −phase otherwise: header·phase only for ISIGN = −1. The +1 build wrote the opposite phase for the same header. | −ISIGN·phase when conjugated, ISIGN·phase otherwise (the conjugation is unchanged) |
| P11 | `DataFunc.f90`, the linearized Phase_Tensor (found by V6) | PT = ISIGN·X⁻¹Y and the functional is Re(c dZ), so ∂/∂Y needs c = −ISIGN·i·(…); the eight dy coefficients had +i·(…). | `dcmplx(R_ZERO, -ISIGN*(…))` |

Not built, so not audited: the GPU maps (`cudaFortMap`, `hipFortMap`), `FWD_SPETSc2`, and `2D_MT`.
`spOpTools` 2105 ("not sure ISIGN should be here"): it is consistent with the SP operator.

**Phases (corrected by V3).** Internally ModEM computes the phase as ISIGN·arg(Z_ISIGN) =
arg(Z₊), the same for either ISIGN. In a file, a phase is arg Z in the block's header
convention: header·arg(Z₊). So the same header gives the same phases under either ISIGN, and
a + header and a − header give opposite phases. `DataIO_ASCII` had the file sign hard-coded for
ISIGN = −1 (P10). The phase tensor is written as computed, convention-independent, whatever the
header.

## 2. The validation set

Each test compares the +1 build (`positive-isign-testing`) against the −1 build
(`spherical-sff`) on the same inputs. Data files use the header sign of the input
template, and the reference results are the existing `spherical-sff` runs.

**The oracle, and why it is strict.** Krylov iterations on conj(A) with conj(b) are exactly the
conjugates of the iterations on (A, b): dot products, norms and the BiCG/QMR coefficients all
commute with conjugation. So the +1 runs must take **the same number of iterations and
divergence corrections** as the −1 runs. Data, which DataIO conjugates back for an e^{+iωt}
header, should agree to round-off or exactly (`csqrt` and `cexp` are conjugation-symmetric in
glibc and in Intel's libm). Gates: data ≤ 1e-10 relative, identical iteration logs. `.esoln`
fields: +1 = conj(−1) ≤ 1e-12 (`esoln_blocks.py close` needs a `--conj` option).

| | Test | What it covers | Gate |
|---|---|---|---|
| V0 | Builds: MF/SP/SP2 × cart/sph × serial/MPI, gnu + ifx | — | compile, no new warnings |
| V1 | **Regression of the fixes at ISIGN = −1.** P1–P5 and the S1/S2 recode built with ISIGN = −1 (a temporary local flip back) | The fixes are safe to merge into `spherical-sff` | byte-identical to `spherical-sff`: B1/B2 data and `.esoln`, the SFF unit steps 2–8, the adjoint matrix |
| V2 | `-F` Cartesian: hs, cyl (B1/B2), MF/SP/SP2, serial and MPI | P1; operators; solvers | data ≤ 1e-10 (expect identical); same iterations; `.esoln` = conj |
| V3 | `-F` per data type, each with header sign + and −: Full_Impedance, Off_Diagonal_Impedance, Full_Vertical_Components, Full_Interstation_TF, Off_Diagonal_Rho_Phase, Phase_Tensor, Exy_Ampli_Phase, SFF raw fields (`Ex_Field`, ...) | DataIO conjugation; `DataFunc`; the phase convention above | data identical to the −1 run on the same file; phases identical whatever the sign |
| V4 | `-F` spherical: legacy BCs (`SFF = .false.`), the default SFF (MT preset) with S1 and with S2, TIDE with a source file, nested BCs (self-nesting) | P1, P3, P4, the S1 and S2 recodes | as V2; `primary_output` dumps = conj of the −1 dumps |
| V5 | `-E` (B3 and T8) with primary files **regenerated** by the +1 build, and with the −1 files | P5 | regenerated: as V2. Old (untagged, −1) files under +1: refused with a clear message, never silently wrong |
| V6 | `-M`, `-T`: Cartesian and spherical, all data types of V3 | J, Jᵀ, P2 | J m data ≤ 1e-10 vs −1; Jᵀd model ≤ 1e-10 (a real model gradient must not change) |
| V7 | `run_adjoint_matrix.sh` (all of it: -A J, Q, L, P, S, -g; MF/SP/SP2 × 3 configs × serial/MPI), then `-A J` and `-g` on Rho_Phase and Phase_Tensor data | the adjoint structure under +1; **P2** (it is invisible to impedance data) | every gate as at −1; each number equal to the −1 run's to ~1e-10 |
| V8 | 5-iteration NLCG `-I` (T6.5), Cartesian and spherical | the whole inversion | rms sequence identical to −1 (`nlcg_rms.py --compare`, 1e-8) |
| V9 | MPI = serial for V2–V8 (np 2, 3, 5) | — | as on `spherical-sff` |
| V10 | `-S` and the `.sens` file: ISIGN is written; any reader of the `.sens` file is checked | SensMatrix | the J rows equal −1's after conjugation (complex types) |
| V11 | S1 and S2 unit tests: see §3, T-S1.1–T-S1.5 and T-S2.1–T-S2.3 | the recodes | §3 |
| V12 | **LWS:** relabel TIME_POSITIVE (P7); with S1 native +iωt the coefficients are used as given | the purpose of the branch | the MATLAB/SIEM +iωt comparison of the LWS plan (notes, `85d3ea47`); the phase test of a single complex coefficient; the data round trip |
| V13 | gnu and ifx: V2, V4, V7 on both | — | ifx = gnu to the tolerances of the existing suites |

**Expected failures before the fixes (a check on the tests).** With only `9cf226fd`:
- V2 fails on every Cartesian case (P1: BCs in the wrong convention);
- V4 fails with SFF on (P3);
- V7 still passes. The phase derivative c1 (P2) builds the linearized data functional L, which
  J and Jᵀ share. They stay consistent with each other, so the symmetry test cannot see P2.
  V6 (J m against the −1 run) is the test that catches it.

I'll run V2 on `9cf226fd` first to confirm that P1 is real, then make the fixes.

## 3. Recoding S1 (`field1d.f90`) and S2 (`field1d_s2.f90`) to use ISIGN directly

### 3.1 S1 (`field1d.f90`)

**Approach (recommended): parameterize, don't hard-code.** S1 uses ISIGN itself (`field1d.f90`
already sees it, through `use utilities` → `math_constants`). Below, s stands for `-ISIGN` as
written in the code (s = +1 is e^{−iωt}, the current code; s = −1 is e^{+iωt}); there is no
separate S1 sign variable. Every i that comes from
∂/∂t becomes s·i. Built with ISIGN = −1, S1 stays byte-identical to today, so the change can go
back into `spherical-sff` and global1d without a fork. The unit tests therefore compare two
builds, one at ISIGN = −1 and one at +1.
Hard-coding +iωt would leave two diverging copies of S1.

**What changes (current line numbers):**

| Line | Now (e^{−iωt}) | Becomes | Why |
|---|---|---|---|
| 555 | `kl = sqrt(i ω μ₀ σ)` | `sqrt(s·i ω μ₀ σ)` | k² from ∂t. `sqrt(conj w) = conj(sqrt w)` off the negative real axis, so kl₊ = conj(kl₋) |
| 691 | `rnp0 = tnp − i ω μ₀ τ` | `tnp − s·i ω μ₀ τ` | the thin sheet (∂t) |
| 955, 1539 | `iommu0 = i ω μ₀` | `s·i ω μ₀` | Faraday's law: E from the potential |
| 325 `rbsls0` type 1 | `Sl = (e^{iz−Im z0} − e^{−iz−Im z0})/2i` | `−\|Im z0\|` in place of `−Im z0` | sin z is real-analytic; only the overflow scaling e^{−Im z0} depends on the sign of Im z0, which flips with kl. Im z0 > 0 at s = +1, so `abs` is byte-identical there |
| 337–338 type 2 | `Sl = −i e^{iz+Im z0}`, `Rl(1) = 1/z − i` | `−s·i e^{s·iz+\|Im z0\|}`, `1/z − s·i` | the second (decaying) solution is the h⁽¹⁾-type function in e^{−iωt} and the h⁽²⁾-type in e^{+iωt}: its conjugate |
| 475 `rbslprop` | Wronskian `wr = −i` | `−s·i` | the Wronskian of the conjugated pair is the conjugate |
| 375–376 `rrbessel` large-\|z\| branch | guard `Im z > 40`, `R₁ = i + 1/z` | `s·Im z > 40`, `R₁ = s·i + 1/z` | the h⁽²⁾ closed form becomes h⁽¹⁾ |
| comments 506, 794–797, 867–870, 1205, 1401, 1444, 1506 | "native e^{−iωt}" | "e^{−s iωt}", and the sign of Im Q, Im C | — |

**What does not change:**
- `contFrac` and the `rrbessel` downward recursion (analytic in z);
- `airprop` (real);
- every **spatial** i: `vsharm`'s e^{imφ} (`Yp = i m P/sinθ`, lines 159–223), and the
  Y_l^{−m} = (−1)^m conj(Y_l^{m}) pairing in the field assembly (lines 1036–1590). These are
  geometry, not time;
- the Q and C formulas (they follow from `rnp0`). Under +1 they come out with the literature's
  signs (Im C < 0), and the conjugation note in `qResponse1d` goes away.

**`output_convention.f90`:** `native_convention('S1')` returns time = TIME_POSITIVE when
ISIGN = +1, and so does `native_convention('S2')` (§3.2). With P3 the target is ISIGN too, so
`Primary1D` passes both solvers' output straight through, at either ISIGN.

**The global1d copy.** `ModEM-global1d/EARTH/FWD/field1d.f90` is identical to ModEM's copy today.
Make the change in one place and copy it, as before (FWD1D standalone: its OUTPUT_CONVENTION
handling then sees the S1 native time from `native_convention`).

### 3.2 S2 (`field1d_s2.f90`)

S2 is written the same way as S1 (the same Riccati-Bessel scaling, Wronskian propagation and
thin sheet), and it already has `use math_constants` (line 100). The same rule applies: every
i from ∂/∂t carries ISIGN; s again stands for `-ISIGN` as written in the code.

| Line | Now (e^{−iωt}) | Becomes | Why |
|---|---|---|---|
| 302 | `kl = sqrt(i ω μ₀ σ)` | `sqrt(s·i ω μ₀ σ)` | as S1 555 |
| 422 | `rnp0 = tnp − i ω μ₀ τ rn0` | `tnp − s·i ω μ₀ τ rn0` | the thin sheet, as S1 691 |
| 649, 923 | `iomu0 = i ω μ₀` | `s·i ω μ₀` | E from the toroidal potential (lines 740, 760, 854, 871 and the surface fields), as S1 955, 1539 |
| 208 `riccati_rescaled` type 1 | `exp(±ci z − aimag(z0))` | `−abs(aimag(z0))` | the overflow scaling only, as S1 325 |
| 222–223 type 2 | `F0 = −ci e^{ci z + aimag z0}`, `R1 = 1/z − ci` | `−s·ci e^{s·ci z + abs(aimag z0)}`, `1/z − s·ci` | the decaying solution, as S1 337–338 |
| 245 `propagate` | Wronskian `wr = (0, −1)` | `(0, −s)` | as S1 475 |
| comments 20–43, 533, 898 | "native e^{−iωt}" | "e^{ISIGN·iωt}" | — |

**What does not change:** `riccati_ratio_psi`'s downward recursion (analytic in z), line 367
(already `abs`), the spatial i's and the Y_l^{−m} = (−1)^m conj(Y_l^m) pairing (line 568). S2
has no large-|z| closed-form branch like S1's `rrbessel` 375–376.

**`output_convention.f90`:** `native_convention('S2')` returns time = TIME_POSITIVE when
ISIGN = +1. The `SUNEGBERT2012` preset keeps its literature convention (TIME_NEGATIVE), so the
"S2 native = SUNEGBERT2012 exactly" identity (line 289) holds at ISIGN = −1 only; update the
comment. Under +1, FWD1D with `OUTPUT_CONVENTION = SUNEGBERT2012` converts to that declared
output convention, as for any preset that differs from native.

**The global1d copy:** `ModEM-global1d/EARTH/FWD/field1d_s2.f90` is identical today; sync it with S1.

### 3.3 What conjugation remains

`DataIO_ASCII` conjugates a complex data block when its file header sign ≠ ISIGN. That depends on
the header and on ISIGN, and stays as it is. Nothing else in the code conjugates for the time
convention.

### 3.4 Unit tests

| | Test | Gate |
|---|---|---|
| T-S1.1 | The oracle: S1 in the ISIGN = +1 build with coefficients c equals conj(S1 in the −1 build with conj(c)), all components, H and E, EDGE and FACE staggering, USA coarse grid, l ≤ 30, periods 1 s – 1e5 s, the core at 1e5 S/m (the large-\|z\| branch) | ≤ 1e-14 relative (expect exact) |
| T-S1.2 | The ISIGN = −1 build byte-identical to the pre-recode code | identical |
| T-S1.3 | Q_l, C_l in the +1 build = conj of the −1 build; halfspace C against the analytic e^{+iωt} value (Im C < 0) | 1e-12 |
| T-S1.4 | S1 vs S2 in the +1 build through `Primary1D` (both native e^{+iωt}): the existing `test_s1_vs_s2_l1m0` ratio = +1 | as today |
| T-S2.1 | The oracle for S2, as T-S1.1: the +1 build with c equals conj(the −1 build with conj(c)); the SUNEGBERT2012 benchmark tests (S2 against the paper) in both builds | ≤ 1e-14 relative; benchmarks as today |
| T-S2.2 | The ISIGN = −1 build of S2 byte-identical to the pre-recode code | identical |
| T-S2.3 | The overflow regimes (thick-layer sub-stepping, l ≫ \|kl r\|) in the +1 build | no NaN, matches T-S2.1 |
| T-S1.5 | The overflow regimes: thick-layer sub-stepping (Im kl·dr > 200) and l ≫ \|kl r\| underflow, in the +1 build | no NaN, matches T-S1.1 |

## 4. Order of work

1. **Confirm P1.** Run V2 on `9cf226fd` (the flip alone); the Cartesian data should be clearly wrong.
2. **Fix P1–P5 and P7,** each as its own commit. Run V1 at ISIGN = −1 (byte-identical) after
   each.
3. **The S1 and S2 recodes** (§3), S1 first: T-S1.1–T-S1.5, then T-S2.1–T-S2.3; then V1 again.
4. **The +1 runs:** V2–V10 and V13, gnu then ifx.
5. **LWS** (V12).
6. **Decide what goes back to `spherical-sff`:**
   - P1–P5 and the S1/S2 recode: these are neutral at −1 and make the code correct at +1.
   - P2 (and P1) also concern upstream, as latent bugs under ISIGN = +1.

## 5. Progress

| Step | Commit | Status |
|---|---|---|
| Drivers: `testing/isign/validate_isign.sh` (Cartesian V1, V2), `validate_isign_sph.sh` (spherical V1, V4, V5); `esoln_blocks.py close --conj` | `9d1ff05b`, `9b9b4bba` | written |
| 1. Confirm P1: V2 on the flip alone (SP2, gnu) | — | **confirmed**: data off by 22 % (halfspace) and 26 % (cylinder), different iteration counts, `.esoln` ≠ conj |
| P1 `WSfwd1Dmod`/`WSfwd2Dmod`: `-ISIGN*Omue` | `07e46616` | committed |
| P2 `DataFunc` phase derivative: `-ISIGN*i` | `d7f08620` | committed |
| P3 `primary1d_resolve_conventions`: target time from ISIGN | `e8e63175` | committed |
| P4 msfac, `apply_modem_normalization` (optional `time_sign`, default ISIGN) | `8961d956` | committed |
| P5 `.esoln`/`.rhs` tag (+1 only), refused on mismatch | `4a8a6111` | committed |
| P6 `column_impedance`, `intrinsic_impedance`, `layer_up` | `d5cd86ca` | committed |
| P7 LWS TIME_POSITIVE | `85976dab` | committed |
| P8 MF `Dilu` preconditioner: `+ISIGN*i*omega*mu0*sigma` | `1b0f4096` | committed |
| P9 `fill_one`: the target convention and 1/(−ISIGN·iωμ₀G) | `f9e3dbf3` | committed |
| P10 `DataIO_ASCII` phase sign | `449357f9` | committed |
| P11 Phase_Tensor d/dY | `89f332cb` | committed |
| S1 recode | `6b20fe9a` | committed |
| S2 recode; `native_convention` follows ISIGN | `17c7ceb2` | committed |
| V1 Cartesian (gnu), MF/SP/SP2 serial and MPI | — | **12/12 PASS**: the −1 build byte-identical to `spherical-sff` |
| V2 Cartesian (gnu), SP2 and SP | — | **PASS**: +1 data = −1 data exactly (0.0), `.esoln` = exact conj, the same iteration counts |
| V2 Cartesian (gnu), MF | — | FAIL before P8 (7 % on the cylinder, 800 iterations); with P8 **23/23 PASS** (V1 and V2, exact) |
| V1 spherical (gnu): s1, s1_mpi, s2, off, hs_E, tide, nest | — | **7/7 PASS** (byte-identical to `spherical-sff`, before P9) |
| V4 spherical (gnu) | — | `off` (legacy BCs): **PASS, exact**. Every SFF case FAIL before P9: the +1 primary equalled the −1 primary. Re-running with P9 |
| V5 (P5) | — | **4/4 PASS**: a file of the other convention is refused both ways; tags '+1' / none |
| V3 (gnu), before P10 | — | every complex type, ρ and the phase tensor: +1 = −1 exactly; the phases opposite (P10) |
| V6 (gnu), before P11 | — | `-M`: all equal except the phases (P10) and the phase tensor, 30–70 % (P11). `-T` of Off_Diagonal_Rho_Phase and Phase_Tensor stops with NaNs in the adjoint source **in `spherical-sff` too**: a pre-existing bug, not ISIGN; V6 `-T` now uses the complex types |
| V3 + V6 (gnu) with P10, P11 | — | **6/6 PASS**, exact |
| V4 spherical (gnu) with P9 | — | every case exact except `s2` (3e-5 at 1000 s: S2's ±m sums added in the opposite order under conjugation, 1–2 ulp, amplified by BICG to the solver tolerance) |
| S2: each ±m pair in one addition | `9d1ba428` | committed; V4 then exact in every case. V1 `s2` differs from the old `spherical-sff` by 1.4e-5 (the ≤ 1.6 ulp change of the primary), expected |
| Merged into `spherical-sff`; ISIGN a CMake option (§6) | — | done |

Still to do: V7 (adjoint matrix at +1), V8–V10, V13 (ifx), V12 (LWS). The global1d copies
(`field1d.f90`, `field1d_s2.f90`, `output_convention.f90`) and FWD1D's
`apply_modem_normalization` call are done on the `global1d` branch (P7 not ported there).

## 6. The build option

`f90/UTILS/math_constants.f90`:

```fortran
#ifdef ISIGN_PLUS
  integer, parameter             :: ISIGN = +1
#else
  integer, parameter             :: ISIGN = -1
#endif
```

- **CMake:** `option(ISIGN_PLUS ... OFF)` defines the preprocessor symbol. Every Fortran file
  is preprocessed already (`-cpp`, `/fpp`, and the legacy Makefiles), and ISIGN stays a
  compile-time constant.
- **Helper scripts:** `testing/SFF/build_gnu.sh` and `build_intel.bat` take `ISIGN=+1|-1`
  (default −1). They always pass `-DISIGN_PLUS=ON|OFF` explicitly, because CMake caches options:
  a reused build directory follows the request.
- **Run report:** every run prints `Time convention: ISIGN = ±1` after the
  serial/parallel line.
- **Mixing the two builds' files:** `.esoln` and `.rhs` files are tagged (P5) and refused by a
  build of the other convention. Data files carry their convention in the header and are
  converted on read and write.
- **Validation:** `testing/isign/validate_isign.sh` and `validate_isign_sph.sh` take
  `<source> <ref source> <root>`. The trees plus and minus are `<source>` built at +1 and −1,
  and ref is `<ref source>` at −1 (`testing/isign/trees.sh`). A source without the option, such
  as upstream `develop`, sets ISIGN in `math_constants.f90`. For one, the other tree is built
  from a copy with the other value, `<root>/src-alt`, as before.
  `validate_isign_types.sh <tc> <root>` uses those builds.
