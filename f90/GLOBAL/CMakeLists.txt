# f90/GLOBAL CMakeLists.txt
#
# Global spherical model stack and the 1D global forward solver, from
# ModEM-global1d (see README.md). Compiled only in the spherical build, where
# it provides the internally computed 1D primary field for SFF. Module names
# carry a global_ prefix (GlobalModelSpace, global_modeldef, ...) so that they
# coexist with ModEM's own ModelSpace.

target_sources(${MODEM_EXE}
    PRIVATE ModelSpace.f90
    PRIVATE modelParam/modeldef.f90
    PRIVATE modelParam/modelmap.f90
    PRIVATE modelParam/model_operators.f90
    PRIVATE modelParam/paramfunc.f90
    PRIVATE FWD/field1d.f90
    PRIVATE FWD/field1d_s2.f90
    PRIVATE FWD/output_convention.f90
)

# model_operators.f90 includes model_operators_MPI.inc (MPI builds)
target_include_directories(${MODEM_EXE} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/modelParam)
