# 3D_MT/FWD_CtC CMakeLists.txt: the generic MF forward operator in grid elements
# (module modelOperator3D, replacing FWD/modelOperator3D.f90; see MF_USE_GENERIC)

target_sources(${MODEM_EXE}
    PRIVATE modelOperator3D.f90
)
