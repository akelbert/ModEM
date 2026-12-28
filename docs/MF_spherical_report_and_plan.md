# MF in spherical coordinates: report and implementation plan

Date: 2026-12-28. Branch `spherical-sff`. Revised the same day after review: the operators are now
the generic `Curl`, `Div` and `Grad` of `f90/FIELDS/FiniteDiff3D/sg_diff_oper.f90_new`, corrected
(§2), and memory comes first.

The question: can the classic matrix-free forward formulation (MF) be made to work in spherical
coordinates, without changing its performance in Cartesian coordinates and keeping its main
advantage, low memory? The route: a second `modelOperator3D` module written with the generic
difference operators of `sg_diff_oper` and the grid elements of `GridCalcS`.

**Short answer: yes.**
- The generic module `sg_diff_oper.f90_new` is the right basis. Its `Curl` (both directions) and
  `Grad` are correct. Its `Div` is wrong in spherical coordinates, and that is the divergence
  correction bug: the fix is a one-line change of formula (§2.2).
- Its memory problem has a clear cause: `Curl` copies its input into a local vector that is
  never deallocated. Every call leaks one full vector, about 9 MB on the test grid (§2.3).
- Written with these operators, a new `modelOperator3D` is short: about 500 lines, against
  1,900 for the Cartesian module. The curl-curl operator is one line, the divergence correction
  operator another.
- With the choices of §4.4 it needs **less** memory than the Cartesian module: about 67 bytes per
  edge against 75.
- The Cartesian MF operator stays as it is, so its speed cannot change. The only Cartesian
  change is in the two calls to `Div` (§4.2): no new arrays, and results change at round-off.
- The operator is algebraically the matrix SP and SP2 assemble from the same `GridCalcS`
  elements. SP is validated in spherical coordinates, so it is an exact reference.

## 1. Where MF depends on Cartesian geometry

Only these files of the MF formulation contain Cartesian metrics. Everything else that a
spherical MF build compiles is shared with SP and SP2, which already work in spherical
coordinates: `GridCalcS`, `boundary_wsS`, `EMfieldInterp`, `ModelMap`, `ForwardSolver` with the
SFF, `SolverSens`, MPI.

| File | Cartesian content |
|---|---|
| `f90/3D_MT/FWD/modelOperator3D.f90` | All stencil coefficients come from `dx`, `delX` etc.: curl-curl (`xXY` … `zZO`), the D-ILU preconditioner, `AdjtBC`, the divergence-correction operator (`db1`, `db2`, `c`), `DivC` (uses `delXinv`) |
| `f90/3D_MT/FWD/EMsolve3D.f90` | `Div` (twice, the source divergence `phi0`) and `Grad` (in each divergence correction), from `sg_diff_oper` |
| `f90/FIELDS/FiniteDiff3D/sg_diff_oper.f90` | `Div`, `Grad`, `Curl` with Cartesian metrics built in (`grid%dx`, `delX`, `dXinv`) |

`EMsolve3D` and `modelOperator3D` are the only modules that use `sg_diff_oper`, and
`modelOperator3D` does not call it. SP and SP2 have their own operators (`SP_Topology`).

The interface a replacement `modelOperator3D` must provide is small:
- `solver.f90`: `multA_N`, `M1solve`, `M2solve`, `DivCgrad`, `DivCgradILU`;
- `EMsolve3D.f90`: `MultA_N`, `AdjtBC`, `DivC`, the init/setup/cleanup routines;
- `ForwardSolver.f90`: `ModelDataInit`, `ModelDataCleanUp`, `UpdateFreq`, `UpdateCond`,
  `UpdateFreqCond`, `ComputeBC`.

## 2. The generic `sg_diff_oper.f90_new`

### 2.1 The operators, in grid elements

Write T for the topological curl (edges → faces, entries ±1) and G for the topological gradient
(nodes → edges), and use the grid elements of `GridCalc`/`GridCalcS` (all public there):

| | element | routine |
|---|---|---|
| l_E | edge length | `EdgeLength` |
| S_E | dual-face area around an edge | `EdgeArea` |
| V_E = l_E S_E | edge volume | `EdgeVolume` (computed as this product) |
| S_F | face area | `FaceArea` |
| l_F | dual-edge length through a face | `FaceLength` |
| V_N, V_C | node (dual-cell) and cell volumes | `NodeVolume`, `CellVolume` |

The correct operators are:

| operator | formula | in `_new` |
|---|---|---|
| `Curl`, edges → faces | S_F⁻¹ ∘ T(l_E ∘ E) | correct |
| `Curl`, faces → edges (interior) | S_E⁻¹ ∘ Tᵀ(l_F ∘ H) | correct |
| `Grad`, nodes → edges | l_E⁻¹ ∘ G φ | correct |
| `Grad`, cells → faces | l_F⁻¹ ∘ (difference of φ across the face) | correct |
| `Div`, edges → nodes | −V_N⁻¹ ∘ Gᵀ(S_E ∘ J) | **wrong**: (J(i) − J(i−1)) / l_F |
| `Div`, faces → cells | V_C⁻¹ ∘ D(S_F ∘ F) | **wrong**: (F(i+1) − F(i)) / l_E, two index bugs |

I checked the index pattern of the faces → edges `Curl` against the edges → faces one. It is the
exact transpose Tᵀ, as you said: the transpose of `Curl` is `Curl` applied to a face vector. With
the weights, the two are adjoint in the volume-weighted inner products, V_F = l_F S_F on faces:

  ⟨Curl E, H⟩_{V_F} = Eᵀ l_E Tᵀ l_F H = ⟨E, Curl H⟩_{V_E}.

The same holds for the pair `Grad`/`Div` once `Div` is the conservative one:

  ⟨Grad φ, J⟩_{V_E} = φᵀ Gᵀ (S_E J) = −⟨φ, Div J⟩_{V_N}   (interior nodes).

These two identities are what make the MF system symmetric. With them:
- **Maxwell, symmetric form (`MultA_N`):** V_E ∘ [Curl(Curl E)/μ₀ ± iωμ₀σ E] =
  l_E ∘ Tᵀ(l_F/S_F ∘ T(l_E ∘ E))/μ₀ ± iωμ₀σ V_E E. This is exactly the matrix SP assembles in
  `CurlCurlSetUp` (`FWD_SP/modelOperator3D.f90`, lines 339–344).
- **Divergence correction (`DivCgrad`):** V_N ∘ Div(σ' Grad φ) = −Gᵀ(σ' S_E/l_E ∘ G φ), with σ'
  the conductivity with `SIGMA_AIR` in the air, as now. It is symmetric because σ' S_E / l_E is a
  property of each edge. This is SP's `VDsG`.

In Cartesian coordinates the operators reduce to the current ones: for example S_E/V_N =
delY·delZ/(delX·delY·delZ) = 1/delX in `Div`.

### 2.2 `Div` is the divergence correction bug

`Div` (edges → nodes) in `_new` computes (Jx(i) − Jx(i−1)) / l_F%x(i,j,k), and similarly for y
and z. Two things are wrong in spherical coordinates:
- **It is not conservative.** A divergence is the net flux out of the dual cell, divided by its
  volume. The flux through a dual face is J S_E, and S_E changes from edge to edge (with r and θ).
  ΔJ / l does not see that change.
- **The index is not the right element.** `l_F%x(i,j,k)` belongs to the x-face at cell-centre y
  and z, not to the dual edge through the node (i, j, k). In spherical coordinates its r and θ are
  those of the cell centre.

Consequences:
- `Div` is not −Grad† in the inner products above.
- So `Div(σ Grad)` weighted by V_N is not symmetric, and `PCG` needs a symmetric operator. The
  `gridelements` draft built its `DivCgrad` the same way (σ V_N/(l_E l_F), per node, §3.2).
- `phi0`, the divergence of the source, and `DivC` measure a different quantity from the one the
  correction removes.

The fix is the conservative formula −V_N⁻¹ Gᵀ(S_E ∘ J): one line per component. `DivC` becomes
`Div(σ' ∘ E)` and `DivCgrad` becomes `Div(σ' ∘ Grad φ)`, so the correction is consistent by
construction.

The faces → cells `Div` has the same non-conservative form and two further bugs:
`l_E%y(iz,iy,iz)` (the first index should be `ix`) and `inV%grid%dz(iz)` (a Cartesian spacing).
MF does not use it. It gets the conservative formula V_C⁻¹ D(S_F ∘ F).

### 2.3 Why `_new` raised memory

`Curl` begins with `Vtemp = V1`:
- `=` is overloaded for `cvector` (`copy_cvector`). It allocates a new copy, because a fresh local
  `cvector` has `allocated = .false.`.
- `cvector` has pointer components, so `Vtemp` is not freed on return, and there is no `deall`.
- Every call therefore leaks one complex vector: 16 bytes per edge or face, about 9 MB on the
  test grid. A forward solve applies the operator about twice per iteration, twice `Curl` each
  time, over hundreds of iterations. Memory grows by gigabytes.

It also allocates l_E, S_F, l_F and S_E on first use, hidden inside `Curl` (32 bytes per edge,
never freed), and makes two extra passes over memory: `diagMult` before the differences,
`diagDiv` after.

All three are implementation details, not properties of the generic approach:
- the weights can be applied inside the difference loop, as `l_E%z(:,iy+1,iz)*E%z(:,iy+1,iz) − …`,
  so no temporary vector and no extra pass;
- the operators should not allocate anything. The elements are set up once by the operator
  module, and the operators stop with an error if an element they need is missing.

Minor: `_new` predates `e97e7f2c` (it uses `STOP` instead of `errStop`, and writes to unit 11).

## 3. What was tried before

### 3.1 The 2018–2021 `gridelements` branch

The draft is on `origin/gridelements` (tip `fac5995c`, marked "do not use"). Its commits record
the attempts:
- `56d9abfc` (2018): grid elements in MF. It works in Cartesian coordinates and "runs for spherical
  but takes 6 times longer than Cartesian, with the same tiny model".
- `fccae6a5` (2020): two variants. `FWD/modelOperator3D.f90` is a stencil with 3D coefficient
  arrays; `FWD_CtC/modelOperator3D.f90` composes `Curl(Curl(E))`.
- `48fe5143`, `829c25c2`, `078a5e9f` (2021): bugs fixed in `Maxwell`. "Mode 1 now works; mode 2
  stalls." "Spherical version is clearly broken and it is most likely the divergence correction."
  The author was "unsure why dividing the RHS f by volume elements to compute phi0 works".
- `5cc38364` (2021): SFF on top of it; "BICG never converges".

| | `gridelements` draft | this plan |
|---|---|---|
| Curl-curl, stencil variant | 30 full 3D coefficient arrays (about 80 bytes per edge) | not used |
| Curl-curl, composed (`FWD_CtC`) | `Curl` metric-aware, as in `_new`. `Maxwell` allocates two work vectors and `Curl` a third, **on every call** | `Curl` with the weights in the loop; one persistent face vector |
| `div σ grad` | σ V_N /(l_E l_F), per node: not symmetric | `Div(σ' Grad φ)` = −V_N⁻¹ Gᵀ(σ' S_E/l_E) G: symmetric |
| `Div` | ΔE / l_F | −V_N⁻¹ Gᵀ(S_E ∘ E) |

### 3.2 Why the draft's spherical runs stalled

The divergence correction, as the 2021 commits suspected (§2.2).
- The coupling of nodes i and i+1 through the edge between them was σ V_N(i)/(l_E l_F(i)) at node i
  and σ V_N(i+1)/(l_E l_F(i+1)) at node i+1. In Cartesian coordinates V_N/l_F is S_E at both ends;
  in spherical coordinates it varies with r and θ, so the matrix was not symmetric and `PCG` failed.
- The divergence was not conservative, so `phi0` and `DivC` did not measure what the correction
  removes. Each outer iteration then damages the solution. Mode 2, whose current crosses the
  strongest metric variation, suffers most.

The note about `phi0`: the adjoint RHS is weighted by V_E, so dividing by V_E turns it back into
an unweighted source. That is correct, and stays correct with the conservative `Div`.

The slowness had a separate cause: work vectors allocated on each application, and the extra passes.

### 3.3 What is different now

- SP and SP2 run in spherical coordinates and are validated: SFF Steps 3–8, and the `-A` and `-g`
  matrix (`docs/adjoint_gradient_test_report.md`).
- They use the same `GridCalcS` elements, so the spherical MF operator is the same discrete
  operator, and MF and SP must agree to solver tolerance. On the Cartesian cylinder today, `-A J`
  m^T J^T d is 1.288147e7 (MF), 1.288154e7 (SP) and 1.288094e7 (SP2).
- The SFF is in `ForwardSolver.f90`, shared by every formulation. A spherical MF inherits it.

## 4. Design

### 4.1 Layout

- **`sg_diff_oper.f90` becomes the generic module:** `_new`, with `Div` corrected (§2.2), the
  weights applied in the loops, no allocation, `errStop`. Same names and arguments, so callers do
  not change. `_new` is removed.
- **New file `f90/3D_MT/FWD/modelOperator3D_GE.f90`** ("grid elements"), defining
  `module modelOperator3D` with the interface of §1, written with `Curl`, `Div`, `Grad` (§4.3).
  It holds no geometry of its own, so the same file works in both coordinate systems.
- **CMake** compiles it instead of `modelOperator3D.f90` when `BUILD_SPHERICAL` and
  `FORWARD_FORMULATION=MF`. A new option, off by default, also selects it for Cartesian MF, for
  testing and benchmarking (§4.5). This follows the `GridCalc`/`GridCalcS` pattern.
- **The Cartesian `modelOperator3D.f90` is not touched.** Its fused stencils stay the default for
  Cartesian MF.
- **Remove the refusal:** the CMake warning and the stop in `Main.f90` (`1e5646d1`).

### 4.2 The Cartesian path

The Cartesian MF build uses `sg_diff_oper` only through `EMsolve3D`: `Div` twice per forward solve
(for `phi0`) and `Grad` once per divergence correction.
- **`Grad`** divides by `l_E%x(ix,:,:)`, which `EdgeLength` sets to `dx(ix)` exactly. The result
  is byte-identical to the current `Grad`.
- **`Div`** becomes −V_N⁻¹ Gᵀ(S_E ∘ J). In Cartesian coordinates this equals the current formula
  except for round-off. Cartesian MF results then change at round-off level, not byte for byte.
- **Memory:** `Div` evaluates S_E as V_E / l_E in the loop. That is its definition in `EdgeVolume`,
  and MF already holds V_E and V_N. l_E is allocated in every run, for `EMfieldInterp`. So the
  Cartesian build allocates no new array.
- **The alternative** (decision D1, §6): keep the current Cartesian `Div` as a private routine of
  the Cartesian `modelOperator3D` and export it from there. Cartesian results stay byte-identical,
  at the cost of two `Div` versions in the code.

### 4.3 The operator module

```
MultA_N(E)   = V_E ∘ Curl(Curl(E)/μ₀) ± iωμ₀ σ V_E ∘ E     (Curl(E) into the persistent face vector)
DivC(E)      = Div(σ' ∘ E)
DivCgrad(φ)  = V_N ∘ Div(σ' ∘ Grad(φ))                     (edge work vector, see below)
phi0         = Div(f)                                      (EMsolve3D, unchanged)
AdjtBC(x)    = the boundary rows of l_E Tᵀ(l_F/S_F ∘ T(l_E ∘ x))
```

- **`MultA_N`** is the composition of the two `Curl`s and a diagonal pass for iωμ₀σV_E. It does
  not store `Adiag`; σ and V_E are already there.
- **`DivCgrad`** needs an edge work vector between `Grad` and `Div`. It is allocated at the start
  of each divergence correction and freed at the end. The correction runs between Krylov calls,
  when their 13–15 work vectors are freed (`solver.f90`), so the work vector does not add to the
  peak. This needs two calls in `SdivCorr`; the Cartesian module gets empty routines for them.
- **`AdjtBC`**, once per adjoint solve: `Curl` edges → faces, then the faces → edges loop on the
  boundary edges, without the S_E division. In `sg_diff_oper` this is the same loop as the
  interior `Curl`, with an optional argument for the boundary edges.
- **The D-ILU preconditioners** (`DiluSetUp`, `M1solve`, `M2solve`; `DivCgradILU`) are sequential
  sweeps and stay explicit loops, with the structure of the Cartesian code. A same-component
  coupling, such as Ex(ix,iy,iz) to Ex(ix,iy−1,iz) through the z-face between them, is
  −l_E(e)·(l_F/S_F)(f)·l_E(e′). It is computed in the loop from l_E, l_F and S_F. The diagonal
  `Dilu` is stored (complex, 16 bytes per edge), as in the Cartesian code.

### 4.4 Memory

Bytes per edge, with Ne edges; faces ≈ Ne, nodes and cells ≈ Ne/3. One complex edge vector = 16.

| Array | Cartesian MF (fused) | `modelOperator3D_GE` |
|---|---|---|
| `sigma_E`, `V_E`, `V_N`, `sigma_C` | 8 + 8 + 2.7 + 2.7 | same |
| `Adiag` = iωμσ (complex) | 16 | **0**: σ V_E in the loop |
| `Dilu` | 16 | 16 |
| `db1`, `db2` (divergence correction) | 16 | **0**: `Div(σ' Grad φ)` |
| `c`, `d` (node diagonals of `DivCgrad` and its ILU) | 5.3 | 5.3 |
| curl-curl coefficients | ~0 (1D/2D arrays) | **l_F: 8** |
| S_E | – | **0**: V_E / l_E in the loop |
| face work vector (persistent) | 0 | **16** |
| **total, operator module** | **≈ 75** | **≈ 67** |
| l_E, S_F | allocated in every run for `EMfieldInterp` (16) | shared, no copy |
| edge work vector of `DivCgrad` | – | 16, during the divergence correction only: not at the peak |

The generic module needs about 8 bytes per edge less than the Cartesian one: about 4 MB less on
the test grid (48 × 68 × 56 cells, 0.55 million edges). The Krylov solvers dominate the peak:
BICG keeps 13 complex work vectors (208 bytes per edge), QMR 15.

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

The five runs of the first measurement ran at the same time, as did the two `SFF = .false.` runs,
so the wall times are only indicative. The memory figures are not affected.

What the measurements say:
- **MF's advantage is large:** 2.4 times less memory than SP and 5 times less than SP2 on this
  grid. That is the reason to have it in spherical coordinates.
- **A spherical MF without the SFF** should therefore be at about 235 MB, or a little less.
- **The default SFF costs 90–136 MB** in these runs: the stored primaries of every transmitter and
  mode, the anomalous conductivity, and the 1D solutions. That is about half of MF's footprint on
  this grid, and a spherical MF with the SFF pays it too. Where it goes, and whether the primaries
  can be held per (transmitter, mode) as under MPI, is worth a separate look (Step M6).

Further savings, if they are wanted: l_F could be stored in separable form (every spherical element
is a longitude factor times a function of θ and r, e.g. `leng_xijk = r(k) sin θ(j) Δφ(i)` in
`UTILS/elements.f90`), which saves another 8 bytes per edge at the price of a second storage type.
I would not do it without a reason.

### 4.5 Speed

The composition makes three passes over memory where the Cartesian `Maxwell` makes one:
- `Curl` edges → faces reads E, l_E and S_F and writes the face vector;
- `Curl` faces → edges reads it, l_F, V_E and l_E, and writes the result;
- the diagonal pass reads E, σ and V_E and updates the result.

That is roughly 3 times the memory traffic of the Cartesian `Maxwell`, which is one part of a
solver iteration, next to two preconditioner sweeps and about ten vector updates. Expect 20–50 %
more time per iteration than Cartesian MF. Iteration counts should match SP's. The Cartesian
default is not affected, since it keeps the fused module.

Building `modelOperator3D_GE` for Cartesian MF (the CMake option of §4.1) gives two things:
- **the strongest test of the new module:** in Cartesian coordinates it must reproduce the current
  MF operator to round-off, with the same iteration counts, before any spherical run;
- **a benchmark:** if its time comes close to the fused module, you could later decide to retire
  the fused module and keep one MF operator. Its memory is already lower.

### 4.6 Scope

- Regional spherical grids, as for SP and SP2 now.
- Global grids with poles or a periodic longitude are out of scope. The pole elements in
  `GridCalcS` (zero lengths, cap volumes) need their own handling in any formulation.
- The MF `-A J` asymmetry of 0.3 % (`docs/adjoint_gradient_test_report.md` §4, item 1) is
  inherited from upstream and affects Cartesian MF. Expect it in spherical MF too. It is
  investigated separately; Step M5 records it as KNOWN on the same terms.

## 5. Implementation plan

Each step gets its own commit, validated on both toolchains (gfortran + OpenMPI, ifx + Intel MPI),
and is pushed after your approval.

**Step M1: the generic `sg_diff_oper`.**
- Replace `sg_diff_oper.f90` with the corrected generic module (§2, §4.2); remove `_new`.
- Set up l_E in `ModelDataInit` of the Cartesian module if it is not yet allocated (it is the
  array `EMfieldInterp` uses; ownership stays with `GridCalc`).
- Test: a unit program on a small Cartesian and a small spherical grid, with random vectors:
  - the adjoint identities ⟨Curl E, H⟩_{V_F} = ⟨E, Curl H⟩_{V_E} and
    ⟨Grad φ, J⟩_{V_E} = −⟨φ, Div J⟩_{V_N};
  - Div(Curl H) = 0 and Curl(Grad φ) = 0 on interior elements (exact, topological);
  - in Cartesian coordinates, equal to the old operators to round-off (`Grad` exactly).
- Test: Cartesian MF regressions (SFF Steps 3–8: B1, B2, nest, B3) agree with the baselines to
  round-off, and memory is unchanged.

**Step M2: `modelOperator3D_GE` and the Cartesian comparison.**
- Write the module (§4.3), the CMake selection and the Cartesian option; add the two divergence
  correction calls in `SdivCorr`.
- Test, in Cartesian coordinates: `-F` on the cylinder with the generic module against the fused
  one. The operator applications agree to round-off, the solutions to solver tolerance, and the
  iteration counts are equal or nearly so. Peak memory is lower.

**Step M3: the operator test `-A O`.**
- The option is parsed (model, data, control file) but not implemented. Implement it for MF, on
  random interior vectors x, y:
  - V_E A is symmetric: ⟨y, V_E A x⟩ = ⟨x, V_E A y⟩ (transpose, not conjugate);
  - `AdjtBC` is the adjoint of the boundary part: ⟨A_IB b, x⟩ = ⟨b, AdjtBC(x)⟩;
  - `DivCgrad` is symmetric and definite, with the sign of the Cartesian code;
  - the preconditioner: M1 M2 equals the D-ILU factorization on a small grid.
- Run it with both modules in Cartesian coordinates, and with the generic module in spherical.

**Step M4: spherical MF, and agreement with SP.**
- Remove the MF refusal (CMake and `Main.f90`).
- On the spherical cylinder, `-F` E fields and predicted data of MF and SP agree to solver
  tolerance, with SFF on and off, serial and MPI. Iteration counts comparable to SP's.
- SFF exact cases: the halfspace and layered `.prm` cases of `run_step8.sh` give the primary to
  round-off (zero secondary field).

**Step M5: the `-A` and `-g` matrix for MF in spherical coordinates.**
- Run `run_adjoint_matrix.sh` with MF `sph_on` and `sph_off` added, on both toolchains, serial
  and MPI. Update `docs/adjoint_gradient_test_report.md`, including the appendix.

**Step M6: memory and speed.**
- Peak memory and time per iteration of the generic module against the fused one (Cartesian), and
  against SP and SP2 in spherical coordinates (the script of §4.4).
- Targets: memory no more than Cartesian MF; time per iteration within 1.5 times Cartesian MF.
- If the time target is missed, the options are fusing the diagonal pass into the second `Curl`,
  then precomputed D-ILU coupling factors.
- Measure where the default SFF's 90–136 MB go. Reducing it is a separate change.

**Step M7: documentation.**
- CMake messages, the user notes, and `docs/SFF_internal_primary_notes.md` (the "MF in spherical
  coordinates" open item).

## 6. Decisions

- **D1, Cartesian `Div`:** use the generic, conservative `Div` in Cartesian MF too (results change
  at round-off; no new memory; one `Div` in the code), or keep the current Cartesian `Div` inside the
  Cartesian module (byte-identical results; two versions). I recommend the generic one.
- **D2, the Cartesian option for the generic module:** I recommend building it, off by default,
  for the Step M2 comparison and the Step M6 benchmark. Whether it ever becomes the Cartesian
  default is for later, after the measurements.

## 7. Risks

| Risk | How it shows | Mitigation |
|---|---|---|
| A sign or index convention of `GridCalcS` (coordinate flips, the −½ shift of the dual grid) is applied wrongly | M1 adjoint tests fail, or M4 disagrees with SP | SP uses exactly these elements; compare operator applications with SP's assembled matrix on the same random vector |
| The composition is slower than the target | M2/M6 time per iteration | fuse the diagonal into the second `Curl`; precompute the D-ILU coupling factors as 2D arrays (separability) |
| S_E = V_E / l_E is not exact for some element | M1 adjoint test | `EdgeVolume` computes V_E as this product in both `GridCalc` and `GridCalcS`; otherwise store S_E (8 bytes per edge) |
| Mode 2 convergence still poor | M4 iteration counts | compare with SP; check `DivCgrad` with `-A O` |
| The MF `-A J` asymmetry | M5 | KNOWN, as in Cartesian; separate investigation |

## 8. Status (2026-12-28): spherical MF is active

| Step | Commit | Result |
|---|---|---|
| M1 the generic `sg_diff_oper` | `cf7ced9a`, `cbb554f8` | `sg_diff_oper_generic.f90` (the corrected `_new`), selected by CMake for the generic MF only; the Cartesian `sg_diff_oper.f90` is unchanged. `testing/MF/t_diffop.f90`: the adjoint identities ~1e-14, Div Curl = Curl Grad = 0 ~3e-16, Cartesian equality to round-off (`Grad` exact); gnu and ifx |
| M2 the generic module | `24550336` | `FWD_CtC/modelOperator3D.f90`; `-DMF_GENERIC=ON` builds it for Cartesian MF (off by default; spherical MF always uses it). Cartesian `-F`, cylinder: data identical at 1e-10, E 6e-8 to 8e-8; iterations within 2 %; peak memory 5 MB lower; wall time 1.8× (tabled, §4.5 and the SFF notes) |
| M3 the operator test | `2f2d2de9` | `testing/MF/t_mfop.f90` instead of `-A O` (tabled; plan in the SFF notes): V_E A symmetric, the adjoints of `MultA_N`, `M1solve`, `M2solve`, `AdjtBC` vs A_IB, `DivCgrad` symmetric, definite and V_N DivC Grad: all ≤ 5e-14 (gnu, ifx; fused and generic Cartesian, generic spherical). Fused vs generic Cartesian operator outputs: ≤ 1.4e-13 |
| M4 spherical MF vs SP and SP2 | `76abdf23` (scripts) | `testing/MF/run_sph_validation.sh`: halfspace and cylinder, U and E primaries, SFF on and off, serial and MPI np 3: **PASS, 16/16 gates on gnu and on ifx**. MF vs SP2 ≤ 6e-5, phase ≤ 0.002° (SP vs SP2 alike); MPI = serial exactly; halfspaces vs analytic the same as SP2's. Iterations between SP2's and SP's (cylinder, SFF on: SP2 645, MF 932, SP 959) |
| M4 the SFF exact cases | the activation commit | `testing/MF/run_sph_exact.sh`: layered models with the matching 1D primary (`primary_model = 'file'`), U and E grids with the MT preset, and a 3-mode arbitrary source (`primary_source_file`): MF = SP2 to round-off of each field's scale (gnu ≤ 3e-17, ifx ≤ 1.1e-16). MF takes 1.7–2.0× SP2's iterations here (the secondary is tiny: the edge averaging of the layers) |
| M5 the `-A`/`-g` matrix | | MF, both toolchains, serial and MPI: 54 PASS, 6 INFO, 0 FAIL each; `-A J` ≤ 4.5e-6 (`docs/adjoint_gradient_test_report.md`, update of 2026-12-28) |
| M6 memory and speed | | Cartesian measured (M2); speed work tabled |
| M7 documentation | | this section; the SFF notes; the adjoint report |

Two pre-existing MF bugs, shared with Cartesian MF and present upstream, were found by the
validation and fixed (`docs/upstream_bug_fixes.md`):
- **#14, `051a0510`:** the MF right-hand side kept the interior source on the boundary edges,
  which the reduced system cannot match. With the SFF on the cylinder (whose anomaly reaches
  the boundary), BICG stalled at |b_B|/|b| = 0.129 and the solve cycled to the iteration
  limit (4560 iterations, data wrong by up to 100 %). The same bug was the 0.3 % MF `-A J`
  asymmetry (risk table, §7): the `Jmult` source is nonzero on the boundary edges whenever dm
  reaches the boundary. Cartesian `-F` is byte-identical.
- **#15, `ec6bb908`:** `BICG` returned x = 0 (and read `rerr(0)`) when no iteration improved on
  its start, which is what made the stalled solve cycle instead of merely stalling.

Activated in the commit after this section: the runtime refusal in `Main.f90` and the CMake
warning are removed; `run_adjoint_matrix.sh` runs MF in spherical coordinates and gates MF
`-A J` like every other test.
