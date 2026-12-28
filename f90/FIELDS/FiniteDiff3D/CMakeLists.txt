# f90/FIELDS/FiniteDiff3D

target_sources(${MODEM_EXE}
    PRIVATE sg_boundary.f90
    PRIVATE sg_scalar.f90
    PRIVATE sg_sparse_vector.f90
    PRIVATE sg_spherical.f90
    PRIVATE sg_vector.f90
)
# module sg_diff_oper: the generic version (grid elements) for the generic MF
# operator, the Cartesian version otherwise
if (MF_USE_GENERIC)
    target_sources(${MODEM_EXE}
        PRIVATE sg_diff_oper_generic.f90
    )
else()
    target_sources(${MODEM_EXE}
        PRIVATE sg_diff_oper.f90
    )
endif()
