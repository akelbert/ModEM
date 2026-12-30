cmake_minimum_required(VERSION 3.17.0)

project(ModEM VERSION 0
        DESCRIPTION "ModEM"
        LANGUAGES Fortran)

enable_language(Fortran)

option(BUILD_MPI "Build MPI version of MPI" ON)
option(BUILD_HDF5 "Build with HDF5" OFF)
option(FG "Build the Fine-Grained ModEM Version - (Only compatiable with SP2)" OFF)
option(USE_C_TIMERS "Use the C timers in ModEM_timers" OFF)
option(BUILD_SPHERICAL "Specify whether to build Spherical Coordinate version of ModEM" OFF)
option(MODEM_MEMORY "Compile the ModEM Memory utilitie and C memory routines" OFF)
option(ISIGN_PLUS "Build with the time convention exp(+i*omega*t) (ISIGN = +1); the default is exp(-i*omega*t)" OFF)
option(MF_GENERIC "MF: build the generic (grid-elements) forward operator, FWD_CtC, also in Cartesian coordinates" OFF)

set(FORWARD_FORMULATION "SP2" CACHE STRING "Set the forward formulation: < MF | SP | SP2 >")
set(MODEM_BUILD_DIMS "3D" CACHE STRING "Specify whether to build either the 2D or 3D versino of ModEM < 2D | 3D >")
set(BUILD_GPU "OFF" CACHE STRING "Specify whether to build GPU options: < OFF | CUDA | HIP >")

# Set a default build type if none was specified
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  message(STATUS "Setting build type to 'Release' as none was specified.")
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Choose the type of build." FORCE)
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug" "Release" "MinSizeRel" "RelWithDebInfo")
endif()


set(SUPPORTED_FORWARD_FORMULATIONS "MF;SP;SP2")
set(SUPPORTED_MODEM_DIMS "2D;3D")
set(SUPPORTED_GPU_OPTS "off;OFF;CUDA;HIP")

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}")

if (USE_C_TIMERS OR BUILD_HDF5)
        enable_language(C)
endif()

if (MODEM_MEMORY)
        enable_language(C)
        add_compile_definitions(MODEM_MEMORY)
endif()

if (NOT BUILD_GPU IN_LIST SUPPORTED_GPU_OPTS)
        message(FATAL_ERROR "-DBUILD_GPU option ('${BUILD_GPU}') was not valid - choose from: ${SUPPORTED_GPU_OPTS}")
endif()

if (BUILD_GPU STREQUAL CUDA)
        enable_language(CUDA)

        # Turning CMAKE_CUDA_ARCHITECTURES to OFF will make
        # nvcc target the lowest possible CUDA Compute Capability.
        # But this will allow users to pass in their own desired Compute
        # Capability via: -DCMAKE_CUDA_ARCHITECTURES=<option>.
        # Options here can be: all, all-major, native, or a specific version(s): "35;50;72"
        # Note: The removal of decimal places.
        #
        # One option here would be to use 'native', but on HPC systems, there might not be a 
        # GPU available where one compiles the code as they are only available on compute nodes,
        # thus, we shouldn't use it here, but users can pass it in themselves.
        if (NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
            set(CMAKE_CUDA_ARCHITECTURES OFF)
        else()
            set(CUDA_ARCHITECTURES $CMAKE_CUDA_ARCHITECTURES)
        endif()

elseif (BUILD_GPU STREQUAL HIP)
        enable_language(HIP)
endif()

if (NOT FORWARD_FORMULATION IN_LIST SUPPORTED_FORWARD_FORMULATIONS )
        message(FATAL_ERROR "-DFORWARD_FORMULATION option ('${FORWARD_FORMULATION}') was not valid choose from: ${SUPPORTED_FORWARD_FORMULATIONS}")
endif()

if (NOT MODEM_BUILD_DIMS IN_LIST SUPPORTED_MODEM_DIMS)
        message(FATAL_ERROR "-DMODEM_BUILD_DIMS option ('${MODEM_BUILD_DIMS}') was not valid choose from ${SUPPORTED_MODEM_DIMS}")
endif()

if (FG AND NOT FORWARD_FORMULATION STREQUAL SP2)
        message(FATAL_ERROR "You cannot build 'FG' with '${FORWARD_FORMULATION}' - Only SP2: -DFG=on -DFORWARD_FORMULATION=SP2")
endif()

if (BUILD_SPHERICAL)
    # The spherical build used to require -DFORCE_SPHERICAL. It is now accepted
    # (for old scripts) but has no effect. Explain what the build does instead.
    # Keep this message in step with the SFF internal-primary work
    # (docs/SFF_internal_primary_implementation.md).
    message(STATUS "Building Spherical version of ModEM (gridCoords = SPHERICAL)")
    message(STATUS "  Spherical coordinates serve two uses:")
    message(STATUS "   (a) MT with plane-wave-like sources. By default MT data use the secondary")
    message(STATUS "       field formulation (SFF) with an internally computed 1D primary (the exact")
    message(STATUS "       l=1 MT source; preset 'spherical_mt'). &forward_mt SFF = .false. gives the")
    message(STATUS "       legacy quasi-1D boundary conditions, which are approximate on a sphere.")
    message(STATUS "   (b) Arbitrary external sources (spherical-harmonic coefficients in a .prm,")
    message(STATUS "       primary_source_file), used exactly as given, without rotation or rescaling.")
    message(STATUS "  Every run reports the forward configuration of each transmitter type.")
    if (FORCE_SPHERICAL)
        message(STATUS "  (-DFORCE_SPHERICAL is no longer needed and has no effect.)")
    endif()
    add_compile_definitions(BUILD_SPHERICAL)
endif()

# The time convention: ISIGN in f90/UTILS/math_constants.f90
if (ISIGN_PLUS)
    message(STATUS "Time convention exp(+i*omega*t): ISIGN = +1 (-DISIGN_PLUS=ON)")
    add_compile_definitions(ISIGN_PLUS)
else()
    message(STATUS "Time convention exp(-i*omega*t): ISIGN = -1 (the default; -DISIGN_PLUS=ON for +1)")
endif()

# The MF forward operator: the Cartesian one (FWD/modelOperator3D.f90 with
# sg_diff_oper.f90), or the generic one in grid elements (FWD_CtC/modelOperator3D.f90
# with sg_diff_oper_generic.f90). Spherical MF always uses the generic one;
# Cartesian MF with -DMF_GENERIC=ON, for validation and comparison.
set(MF_USE_GENERIC OFF)
if (FORWARD_FORMULATION STREQUAL "MF" AND (BUILD_SPHERICAL OR MF_GENERIC))
    set(MF_USE_GENERIC ON)
    message(STATUS "MF: the generic forward operator in grid elements (FWD_CtC)")
endif()

if (BUILD_MPI)
        add_compile_definitions(MPI)
endif()

if (BUILD_HDF5)
        add_compile_definitions(HDF5)
endif()

if (BUILD_GPU STREQUAL "CUDA")
        add_compile_definitions(CUDA)
elseif (BUILD_GPU STREQUAL "HIP")
        add_compile_definitions(HIP)
endif()

if (FG)
        add_compile_definitions(FG)
endif()

if (FORWARD_FORMULATION STREQUAL "SP" OR FORWARD_FORMULATION STREQUAL "SP2")
    add_compile_definitions(SP_FORM)
endif()

# Source Code
add_subdirectory(f90)
