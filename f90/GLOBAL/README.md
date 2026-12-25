# f90/GLOBAL — global spherical model stack and 1D global forward solver

These sources come from **ModEM-global1d** at commit `bb4af1b0` (2026-12-04),
directory `EARTH/`. They are compiled **only in the spherical build**
(`-DBUILD_SPHERICAL=ON`; see `f90/CMakeLists.txt`). There they provide the
internally computed 1D primary field for SFF (design:
`docs/SFF_internal_primary_design.md`; plan and test log:
`docs/SFF_internal_primary_implementation.md`; running notes:
`docs/SFF_internal_primary_notes.md`).

The layout mirrors global1d and the global branch of ModEM:

| file | module |
|---|---|
| `ModelSpace.f90` | `GlobalModelSpace` |
| `modelParam/modeldef.f90` | `global_modeldef` |
| `modelParam/modelmap.f90` | `global_modelmap` |
| `modelParam/model_operators.f90` | `global_model_operators` |
| `modelParam/model_operators_MPI.inc` | (included by `model_operators.f90`) |
| `modelParam/paramfunc.f90` | `global_paramfunc` |
| `FWD/field1d.f90` | `field1d` (solver S1) |
| `FWD/field1d_s2.f90` | `field1d_s2` (solver S2) |
| `FWD/output_convention.f90` | `output_convention` |

## Changes relative to global1d

File names are unchanged. Only the module names in the model stack change,
because ModEM has its own `ModelSpace`, `modelParam_t` and friends. Fortran
requires module names to be unique in one program; type and procedure names
need not be, as long as each user renames them on `use`:

```fortran
use GlobalModelSpace, only: global_modelParam_t => modelParam_t, &
                            global_read_modelParam => read_modelParam
```

The full list of edits:

1. Module renames: `ModelSpace` → `GlobalModelSpace`; `modeldef`, `modelmap`,
   `model_operators`, `paramfunc` get a `global_` prefix. Their `use`
   statements are renamed to match.
2. `model_operators.f90`: `use MPI_declaration` → `use Declaration_MPI`
   (ModEM's name for the same module).
3. `paramfunc.f90`: adds `use file_units` and `use utilities`. global1d's
   `GridDef` re-exports both. ModEM's `GridDef` imports only the few names it
   needs, so it does not.
4. `output_convention.f90`: the five bare `stop 1` became
   `call errStop(...)`. The same edit is in global1d (not yet committed there),
   so this file is identical in both repositories.

`field1d.f90`, `field1d_s2.f90` and `model_operators_MPI.inc` are unchanged.

To bring in a later global1d version, copy the files and redo edits 1–3.
Edits 3 and 4 can be applied upstream instead, so that only the renames remain.

## Reconciled shared modules

global1d also uses `math_constants`, `utilities`, `polpak`, `file_units`,
`GridDef`, `sg_vector`, `sg_scalar` and `sg_spherical`. These are **not**
copied: ModEM's own versions were brought up to a superset (Step 0):

- `3D_MT/GridDef.f90` gained the global grid fields and routines
  (`create_grid_global`, `read_grid`, `coords_convention`).
- `UTILS/file_units.f90` gained `ioQRESP`.
- `FIELDS/FiniteDiff3D/sg_spherical.f90` gained the convention-driven
  `coordFlip`.
- `3D_MT/GridCalcS.f90` gained `setup_global_grid`, which builds the
  KELBERT2006-convention view of a regional spherical grid.

## Reviving the global branch

The global branch's `ModelSpace` is the global1d one. To build global-branch
code that does `use ModelSpace` against this directory, add a three-line
wrapper:

```fortran
module ModelSpace
  use GlobalModelSpace
end module ModelSpace
```
