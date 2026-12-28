# MF in spherical coordinates: report and implementation plan

Date: 2026-12-28. Branch `spherical-sff`, at `fec48c7f`.

The question: can the classic matrix-free forward formulation (MF) be made to work in spherical
coordinates, without changing its performance in Cartesian coordinates and keeping its main
advantage, low memory? The suggested route is a second `modelOperator3D` module built from the
grid elements of `GridCalcS` and generic difference operators, as in `sg_diff_oper`.

**Short answer: yes.**
- The spherical operator can be a separate module that CMake selects only for spherical builds,
  so the Cartesian MF code and its performance stay exactly as they are.
- Written as a composition of metric-weighted difference operators, it is short: an estimated
  600 lines, against 1,900 for the Cartesian module.
- With a few choices (§4.3), its memory equals that of Cartesian MF to within about 1 % of a
  run's peak.
- The operator is algebraically the same as the one SP and SP2 assemble in spherical
  coordinates. SP and SP2 are validated there, so they give an exact reference, operator by operator.
- The 2018–2021 draft (branch `gridelements`) failed for a reason that can be identified
  (§3.2): its divergence correction was not symmetric in spherical coordinates.

## 1. Where MF depends on Cartesian geometry

Only two files of the MF formulation contain Cartesian metrics. Everything else that a spherical
MF build compiles is shared with SP and SP2, which already work in spherical coordinates:
`GridCalcS`, `boundary_wsS`, `EMfieldInterp`, `ModelMap`, `ForwardSolver` with the SFF,
`SolverSens`, MPI.

| File | Cartesian content |
|---|---|
| `f90/3D_MT/FWD/modelOperator3D.f90` | All stencil coefficients come from `dx`, `delX` etc.: curl-curl (`xXY` … `zZO`), the D-ILU preconditioner, `AdjtBC`, the divergence-correction operator (`db1`, `db2`, `c`), `DivC` (uses `delXinv`) |
| `f90/3D_MT/FWD/EMsolve3D.f90` | `Div` (twice, the source divergence `phi0`) and `Grad` (the correction of E) from `sg_diff_oper`, which use `delX`, `dx` |
| `f90/FIELDS/FiniteDiff3D/sg_diff_oper.f90` | `Div`, `Grad`, `Curl`: Cartesian metrics built in (`grid%dx`, `delX`, `dXinv`) |

So `sg_diff_oper` cannot be used for spherical coordinates as it stands: its operators are the
Cartesian metric operators, not the topological ones.

The interface a replacement module must provide is small. These are the routines the rest of the
code calls:
- `solver.f90`: `multA_N`, `M1solve`, `M2solve`, `DivCgrad`, `DivCgradILU`;
- `EMsolve3D.f90`: `MultA_N`, `AdjtBC`, `DivC`, the init/setup/cleanup routines, `Div`, `Grad`;
- `ForwardSolver.f90`: `ModelDataInit`, `ModelDataCleanUp`, `UpdateFreq`, `UpdateCond`,
  `UpdateFreqCond`, `ComputeBC`.

## 2. The operator, in grid elements

Write T for the topological curl (edges → faces, entries ±1), G for the topological gradient
(nodes → edges), and these diagonal grid elements, all already computed by `GridCalc`/`GridCalcS`:

| | element | `GridCalc` name |
|---|---|---|
| l_E | edge length | `EdgeLength`, public `l_E` |
| S_E | dual-face area normal to an edge | `EdgeArea` |
| V_E = l_E S_E | edge volume | `EdgeVolume`, public `V_E` |
| S_F | face area | `FaceArea`, public `S_F` |
| l̃_F | dual-edge length through a face | `FaceLength` |
| V_N | node volume | `NodeVolume`, public `V_N` |

The equations MF solves, in this notation:
- **Curl-curl, unweighted (MF's `Maxwell`):** C E = S_E⁻¹ Tᵀ (l̃_F / S_F) T (l_E E).
- **Symmetric system (`MultA_N`):** V_E (C + iωμσ) E, with CC = l_E Tᵀ (l̃_F / S_F) T l_E. This is
  exactly the matrix that SP assembles in `CurlCurlSetUp` (`FWD_SP/modelOperator3D.f90`, lines 339–344).
- **Divergence of a current (unweighted, MF's `DivC`, `Div`):** div J = V_N⁻¹ Gᵀ (S_E J).
- **Gradient (`Grad`):** grad φ = l_E⁻¹ G φ.
- **Divergence-correction operator, node-volume weighted (`DivCgrad`):** V_N div σ grad = Gᵀ (σ S_E / l_E) G.
  This is SP's `VDsG`. It is symmetric because σ S_E / l_E is a property of each edge.

In Cartesian coordinates these reduce to the coefficients of the current module, which makes
them checkable against it. Two examples:
- `xY(ix,iy)` = 1/(delY·dx), the coupling of Ex to Ey, equals (1/S_E)·(l̃_F/S_F)·l_E with
  S_E = delY·delZ, l̃_F = delZ, S_F = dx·dy and l_E = dy.
- `db2%x` = σ V_N/(dx·delX) = σ·delY·delZ/dx = σ S_E/l_E, with V_N = delX·delY·delZ.

Every spherical element factors as a longitude interval times a function of colatitude and
radius, e.g. `leng_xijk = r(k) sin θ(j) Δφ(i)` in `UTILS/elements.f90`. §4.4 uses this.

## 3. What was tried before

### 3.1 The 2018–2021 `gridelements` branch

The draft you remembered is on `origin/gridelements` (tip `fac5995c`, marked "do not use").
Its commits record the attempts:
- `56d9abfc` (2018): grid elements in MF. It works in Cartesian coordinates with no runtime
  drawback, and "runs for spherical but takes 6 times longer than Cartesian, with the same tiny model".
- `fccae6a5` (2020): two variants. `FWD/modelOperator3D.f90` is a stencil with 3D coefficient
  arrays; `FWD_CtC/modelOperator3D.f90` composes `Curl(Curl(E))`.
- `48fe5143`, `829c25c2`, `078a5e9f` (2021): several bugs fixed in `Maxwell`. "Mode 1 now works;
  mode 2 stalls." "Spherical version is clearly broken and it is most likely the divergence
  correction." The author was "unsure why dividing the RHS f by volume elements to compute phi0 works".
- `5cc38364` (2021): SFF on top of it; "BICG never converges".

What the draft did, and how it compares with what is needed now:

| | `gridelements` draft | needed |
|---|---|---|
| Curl-curl, stencil variant | 30 full 3D coefficient arrays (`xXYm`, `xYmm`, …): about 80 bytes per edge, roughly 4.5 complex edge vectors | composition, or separable 1D × 2D factors (§4) |
| Curl-curl, composed variant (`FWD_CtC`) | `Curl` made metric-aware inside `sg_diff_oper` (which then depends on `gridcalc`). `Maxwell` allocates two work vectors and `Curl` a third, **on every call**. Separate passes for each diagonal multiply | persistent work vector; metric products fused into the difference loops |
| `div σ grad` | σ V_N /(l_E l_F), evaluated per node | σ S_E / l_E, per edge |
| `Div`, `Grad` | (E(i) − E(i−1)) / l_F; (φ(i+1) − φ(i)) / l_E | V_N⁻¹ Gᵀ(S_E E); l_E⁻¹ G φ |

### 3.2 Why the draft's spherical runs stalled

The most likely cause is the divergence correction, as the 2021 commit messages suspected.
- **The divergence-correction operator was not symmetric.** In the draft, the coefficient that
  couples nodes i and i+1 through the edge between them is σ V_N(i)/(l_E l_F(i)) at node i and
  σ V_N(i+1)/(l_E l_F(i+1)) at node i+1. In Cartesian coordinates V_N/l_F is the dual-face area
  S_E at both ends, so the two agree. In spherical coordinates V_N/l_F varies with r and θ from node
  to node, so the matrix is not symmetric. The divergence correction solves it with conjugate
  gradients (`PCG`), which needs a symmetric matrix.
- **The divergence was not conservative.** Δ E / l_F is not a divergence on a curvilinear grid:
  the areas S_E that the current passes through change from edge to edge. The source term `phi0` and
  `DivC` therefore did not measure the divergence that the correction removes.

With a wrong correction each outer iteration damages the solution, and the second mode, whose
current crosses the strongest metric variation, would suffer most. The same reasoning answers the
note about `phi0`. For the adjoint, the RHS b is already weighted by V_E, so dividing by V_E turns
it back into an unweighted source. That is correct, and with the conservative divergence above it
stays correct in spherical coordinates.

The draft's slowness has separate causes: allocation of two or three work vectors per operator
application, and extra memory passes. These explain the 20 % noted in the module header
(`modelOperator3D.f90`, lines 18–24).

### 3.3 What is different now

- SP and SP2 run in spherical coordinates and are validated: the SFF Steps 3–8, and the `-A` and
  `-g` matrix (`docs/adjoint_gradient_test_report.md`).
- They use the same `GridCalcS` elements and the same topology. A correct spherical MF operator
  is therefore the same discrete operator, so the MF and SP solutions must agree to solver tolerance.
  On the Cartesian cylinder today, `-A J` m^T J^T d is 1.288147e7 (MF), 1.288154e7 (SP) and
  1.288094e7 (SP2): the three agree to solver tolerance. MF's d^T J m (1.292002e7) is the known
  0.3 % outlier.
- The SFF is implemented in `ForwardSolver.f90`, which is shared by every formulation. A
  spherical MF inherits it: the anomalous source iωμΔσ E_p reaches `FWDSolve3D` as an interior source.

## 4. Design

### 4.1 Layout

- **New file `f90/3D_MT/FWD/modelOperator3D_S.f90`** defining `module modelOperator3D`, with the
  public interface of §1. CMake compiles it instead of `modelOperator3D.f90` when
  `BUILD_SPHERICAL` and `FORWARD_FORMULATION=MF`. This follows the existing pairs `GridCalc`/`GridCalcS`
  and `boundary_ws`/`boundary_wsS`.
- **The Cartesian module is not touched.** Cartesian builds compile exactly the same operator
  code, so their results, run time and memory cannot change.
- **`EMsolve3D.f90`: one change.** It drops its own `use sg_diff_oper` and gets `Div` and `Grad`
  through `modelOperator3D`.
  - The Cartesian module already re-exports them from `sg_diff_oper` (it uses the module without
    `private`), so Cartesian builds call the same routines.
  - The spherical module exports its own metric versions under those names.
- **Remove the refusal:** the CMake warning and the stop in `Main.f90` (`1e5646d1`).

### 4.2 The difference operators

I recommend adding to `sg_diff_oper` four **topological** operators that take the metric weights
as arguments. With weights, they keep `sg_diff_oper` free of any dependence on `GridCalc`:
- `CurlT(E, F, wE, wF)`: F = wF ∘ T(wE ∘ E), edges → all faces;
- `CurlTt(F, E, wF, wE)`: E = wE ∘ Tᵀ(wF ∘ F), faces → interior edges;
- `GradT(φ, E, wE)`: E = wE ∘ G φ, nodes → interior edges;
- `DivT(E, φ, wE, wN)`: φ = wN ∘ Gᵀ(wE ∘ E), edges → interior nodes.

Each is one loop nest of about 25 lines, with the weights applied inside the loop: no temporary
vectors and no extra passes. The existing Cartesian `Curl`, `Grad` and `Div` stay as they are, so no
Cartesian caller changes. Then:

```
Maxwell(E)   = CurlTt(CurlT(E, l_E, w_F), 1/S_E)  ± iωμσ E      w_F = l̃_F / S_F
MultA_N(E)   = V_E ∘ Maxwell(E)
Div(J)       = DivT(J, S_E, 1/V_N)
Grad(φ)      = GradT(φ, 1/l_E)
DivC(E)      = DivT(E, σ' S_E, 1/V_N)                    σ' = σ with SIGMA_AIR in the air, as now
DivCgrad(φ)  = Gᵀ (W ∘ G φ),  W = σ' S_E / l_E           one edge weight, stored
AdjtBC(E)    = the boundary rows of l_E Tᵀ w_F T l_E (E / V_E), E zero on the boundary
```

`DivCgrad` is applied as the 7-point stencil of the Cartesian code, with db2 = W and db1 = W
shifted by one node. Written as GradT then DivT, it would need an edge work vector (16 bytes per
edge) inside every PCG iteration. `AdjtBC` runs once per adjoint solve, so its temporary edge
vector costs nothing in the iterations.

The D-ILU preconditioners (`DiluSetUp`, `M1solve`, `M2solve`, and `DivCgradILU`) keep the
structure of the Cartesian code. The only change is where their coefficients come from. Each
same-component coupling, such as that between Ex(ix,iy,iz) and Ex(ix,iy−1,iz) through the z-face
between them, is −(1/S_E)(i) · w_F(f) · l_E(j). It is computed in the loop from the stored weights.
The diagonal is the sum of the four face terms plus iωμσ.

### 4.3 Memory

Bytes per edge, with Ne edges; faces ≈ Ne, nodes and cells ≈ Ne/3. One complex edge vector = 16 Ne.

| Array | Cartesian MF | spherical MF |
|---|---|---|
| `sigma_E`, `V_E`, `V_N`, `sigma_C` | 8 + 8 + 2.7 + 2.7 | same |
| `Adiag` = iωμσ (complex) | 16 | **0**: computed from `sigma_E` in the loop |
| `Dilu` | 16 | 16 |
| `db1`, `db2` (divergence correction) | 16 | **8**: one edge weight W; db1 is W shifted by one node |
| `c`, `d` (corner diagonals) | 5.3 | 5.3 |
| curl-curl coefficients | ~0 (1D/2D arrays) | **w_F = l̃_F/S_F: 8**; **1/S_E: 8** |
| face work vector (persistent) | 0 | **16** |
| `l_E`, `S_F` (`GridCalc`) | already allocated by `EMfieldInterp` | shared, no copy |
| **total, operator module** | **≈ 75** | **≈ 83** |

The spherical module needs about 8 bytes per edge more than the Cartesian one: about 4 MB on the
test grid (48 × 68 × 56 cells, 0.55 million edges). That is under 1 % of the run's peak. The
Krylov solvers dominate: QMR keeps 15 complex work vectors (240 bytes per edge) and BICG 13, plus
the RHS, the solution and the stored fields.

**Measured peak memory** (serial `-F` on the test cylinder, gnu builds, `/usr/bin/time -v`):

| build | coordinates | peak RSS | wall time | BICG iterations |
|---|---|---|---|---|
| MF | Cartesian | **235 MB** | 1:11 | 629 |
| SP | Cartesian | 571 MB | 1:10 | 615 |
| SP | spherical, `SFF = .false.` | 612 MB | 1:13 | 733 |
| SP | spherical, default SFF | 748 MB | 1:18 | 680 |
| SP2 | Cartesian | 1,199 MB | 0:41 | 341 |
| SP2 | spherical, `SFF = .false.` | 1,526 MB | 0:46 | 434 |
| SP2 | spherical, default SFF | 1,617 MB | 0:57 | 432 |

The five runs in the first measurement ran at the same time, as did the two `SFF = .false.`
runs, so the wall times are only indicative. The memory figures are not affected.

What the measurements say:
- **MF's advantage is large:** 2.4 times less memory than SP and 5 times less than SP2 on this
  grid. That is the reason to have it in spherical coordinates.
- **Spherical geometry alone costs SP 7 %** (612 against 571 MB). A spherical MF without the SFF
  should therefore be close to 235 MB plus the 4 MB of §4.3.
- **The default SFF costs 90–136 MB** in these runs: the stored primaries of every transmitter
  and mode, the anomalous conductivity, and the 1D solutions. That is about half of MF's whole
  footprint on this grid. A spherical MF with the SFF would pay it too. Measuring where it goes,
  and whether the primaries can be held per (transmitter, mode) as under MPI, is worth a separate
  look (Step M6).

### 4.4 Speed, and a fallback if the composition is too slow

Cartesian MF applies the operator in one fused pass over 2D coefficient arrays. The composition
makes two passes:
- the first reads E, l_E and w_F and writes the face vector;
- the second reads the face vector, 1/S_E, σ and E, and writes the result.

That is roughly 2.5 times the memory traffic of the Cartesian `Maxwell`. `Maxwell` is one part of
a solver iteration, next to two preconditioner solves and about ten vector updates, so the
expected cost is 20–40 % more time per iteration than Cartesian MF. Iteration counts should match
SP's, as they do in Cartesian coordinates.

If the measured cost is too high, the separability noted in §2 gives a fallback with Cartesian-like
memory traffic:
- every weight is a 1D longitude factor times a 2D (θ, r) array;
- the stencil coefficients can then be stored as 2D arrays, as in the Cartesian code, and the
  3D `w_F` and `1/S_E` vectors are not needed.

The fallback is longer code, so it should follow only a measurement.

### 4.5 Scope

- Regional spherical grids, as for SP and SP2 now.
- Global grids with poles or a periodic longitude are out of scope. The pole elements in
  `GridCalcS` (zero lengths, cap volumes) need their own handling in any formulation.
- The MF `-A J` asymmetry of 0.3 % (`docs/adjoint_gradient_test_report.md` §4, item 1) is
  inherited from upstream and also affects Cartesian MF. Expect it in spherical MF too. It is
  investigated separately; Step M5 records it as KNOWN for spherical MF on the same terms.

## 5. Implementation plan

Each step gets its own commit, validated on both toolchains (gfortran + OpenMPI, ifx + Intel MPI),
and is pushed after your approval.

**Step M1: the topological operators.**
- Add `CurlT`, `CurlTt`, `GradT` and `DivT` to `sg_diff_oper`, with OpenMP on the outer loops.
- No caller yet, so nothing changes.
- Test: a unit program that checks them against the Cartesian `Curl`, `Grad` and `Div` with
  Cartesian weights (equal to round-off), and checks the adjoint identities on random vectors:
  ⟨T x, y⟩ = ⟨x, Tᵀ y⟩ and ⟨G φ, x⟩ = ⟨φ, Gᵀ x⟩.

**Step M2: the spherical operator module.**
- Write `modelOperator3D_S.f90` as in §4.2 and select it in CMake.
- Change the `use` line in `EMsolve3D.f90`; remove the MF refusal (CMake and `Main.f90`).
- Tests:
  - **Cartesian unchanged:** Cartesian MF outputs are byte-identical to the baselines (the SFF
    Step 3–8 regressions B1, B2, nest, B3) on both toolchains.
  - **A first spherical run:** `-F` on the spherical cylinder, with the default SFF and with
    `SFF = .false.`, both modes converge.

**Step M3: the operator test `-A O`.**
- The option is parsed (model, data, control file) but not implemented. Implement it for MF, on
  random interior vectors x, y:
  - V_E A is symmetric: ⟨y, V_E A x⟩ = ⟨x, V_E A y⟩ (transpose, not conjugate);
  - `AdjtBC` is the adjoint of the boundary part: ⟨A_IB b, x⟩ = ⟨b, AdjtBC(x)⟩;
  - `DivCgrad` is symmetric and positive;
  - Div·Grad = DivCgrad with σ = 1;
  - the preconditioner: M1 M2 equals the D-ILU factorization on a small grid.
- Run it in both geometries.
- Its first use is spherical MF; SP and SP2 can be added later.

**Step M4: agreement with SP in spherical coordinates.**
- **The same discrete system:** on the spherical cylinder, `-F` E fields and predicted data of
  MF and SP agree to solver tolerance (expected about 1e-6 at 1e-7; at tolerance 1e-10 the agreement
  should tighten accordingly). This is checked with SFF on and off, and serial and MPI.
- **SFF exact cases:** a layered model with the SFF has zero secondary field. The halfspace and
  layered `.prm` cases of `run_step8.sh` give the primary to round-off.
- **Iteration counts:** comparable to SP's.

**Step M5: the `-A` and `-g` matrix for MF in spherical coordinates.**
- Run `run_adjoint_matrix.sh` with MF `sph_on` and `sph_off` added (the refusal check removed), on
  both toolchains, serial and MPI.
- Update `docs/adjoint_gradient_test_report.md`, including the appendix.

**Step M6: memory and speed.**
- Peak memory and time per iteration of spherical MF against Cartesian MF on the same grid size,
  and against SP and SP2 in spherical coordinates (the script of §4.3).
- Targets: memory within 5 % of Cartesian MF; time per iteration within 1.4 times Cartesian MF.
- If the time target is missed: fuse the diagonal into the second pass, then, if needed, the
  separable fallback of §4.4.
- Measure the memory the default SFF adds (§4.3: 90–136 MB on the test grid) and where it goes.
  Reducing it is a separate change.

**Step M7: documentation.**
- CMake messages, the user notes, and `docs/SFF_internal_primary_notes.md` (the "MF in
  spherical coordinates" open item).

## 6. Risks

| Risk | How it shows | Mitigation |
|---|---|---|
| A sign or index convention of `GridCalcS` (coordinate flips, the −½ shift of the dual grid) is applied wrongly | M1/M3 adjoint tests fail, or M4 disagrees with SP | SP uses exactly these vectors; M4 compares operator applications with SP's assembled matrix on the same random vector, if the end-to-end comparison is not conclusive |
| The D-ILU built from on-the-fly coefficients is slow | M6 time per iteration | precompute the four coupling factors per component as 2D arrays (separability) |
| Mode 2 convergence still poor | M2/M4 iteration counts | compare with SP's iteration counts; check the divergence correction with `-A O` (DivCgrad symmetric, Div·Grad identity) |
| The MF `-A J` asymmetry | M5 | KNOWN, as in Cartesian; separate investigation |
