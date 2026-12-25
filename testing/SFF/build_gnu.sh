#!/bin/bash
# Build ModEM with the WSL/Linux GNU toolchain (gfortran [+ OpenMPI]).
#
# Usage: build_gnu.sh <ModEM source root> <build root> [config ...]
#   configs: cart sph sph-dbg cart-mpi sph-mpi   (default: cart sph)
# Each config builds into <build root>/gnu-<config>/ ; the executable keeps
# ModEM's own name (Mod3DMT_SP2 / Mod3DMT_SP2_SPH).
#
# Example (from Windows):  wsl bash testing/SFF/build_gnu.sh . build-test cart sph
set -e
SRC=$(cd "$1" && pwd); ROOT=$2; shift 2
CONFIGS=${@:-cart sph}
mkdir -p "$ROOT"; ROOT=$(cd "$ROOT" && pwd)
NPROC=$(nproc)

for cfg in $CONFIGS; do
    B="$ROOT/gnu-$cfg"
    COMMON="-DFORWARD_FORMULATION=SP2 -DMODEM_BUILD_DIMS=3D -DBUILD_GPU=OFF -DBUILD_HDF5=OFF"
    case $cfg in
        cart)     OPTS="-DCMAKE_BUILD_TYPE=Release -DBUILD_MPI=OFF -DCMAKE_Fortran_COMPILER=gfortran" ;;
        sph)      OPTS="-DCMAKE_BUILD_TYPE=Release -DBUILD_MPI=OFF -DBUILD_SPHERICAL=ON -DFORCE_SPHERICAL=ON -DCMAKE_Fortran_COMPILER=gfortran" ;;
        sph-dbg)  OPTS="-DCMAKE_BUILD_TYPE=Debug -DBUILD_MPI=OFF -DBUILD_SPHERICAL=ON -DFORCE_SPHERICAL=ON -DCMAKE_Fortran_COMPILER=gfortran"
                  OPTS="$OPTS -DCMAKE_Fortran_FLAGS_DEBUG=-g\ -O0\ -fcheck=all\ -ffpe-trap=invalid,zero,overflow\ -fbacktrace" ;;
        cart-mpi) OPTS="-DCMAKE_BUILD_TYPE=Release -DBUILD_MPI=ON -DCMAKE_Fortran_COMPILER=mpif90" ;;
        sph-mpi)  OPTS="-DCMAKE_BUILD_TYPE=Release -DBUILD_MPI=ON -DBUILD_SPHERICAL=ON -DFORCE_SPHERICAL=ON -DCMAKE_Fortran_COMPILER=mpif90" ;;
        *) echo "unknown config $cfg"; exit 2 ;;
    esac
    echo "=== [gnu-$cfg] configure ($SRC -> $B)"
    eval cmake -S "\"$SRC\"" -B "\"$B\"" $COMMON $OPTS > "$B.configure.log" 2>&1 || { tail -30 "$B.configure.log"; exit 1; }
    echo "=== [gnu-$cfg] build"
    cmake --build "$B" -j "$NPROC" > "$B.build.log" 2>&1 || { grep -iE -B2 -A6 'error' "$B.build.log" | head -60; exit 1; }
    ls -1 "$B"/Mod3DMT_* 2>/dev/null | grep -v '\.' || true
    echo "=== [gnu-$cfg] warnings: $(grep -ci 'warning' "$B.build.log")"
done
