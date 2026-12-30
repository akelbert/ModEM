#!/bin/bash
# Build ModEM with the WSL/Linux GNU toolchain (gfortran [+ OpenMPI]).
#
# Usage: build_gnu.sh <ModEM source root> <build root> [config ...]
#   configs: cart sph sph-dbg cart-mpi sph-mpi   (default: cart sph)
# Each config builds into <build root>/gnu-<config>/ ; the executable keeps
# ModEM's own name (Mod3DMT_SP2 / Mod3DMT_SP2_SPH).
# FORM=MF|SP|SP2 (default SP2) picks the forward formulation; MF and SP build
# into <build root>/gnu-<mf|sp>-<config>/ (Mod3DMT_MF, Mod3DMT_SP, ...).
# FORM=MFG is MF with the generic operator in grid elements (-DMF_GENERIC=ON), into
# <build root>/gnu-mfg-<config>/ (spherical MF uses it always).
# ISIGN=+1 builds the time convention exp(+i omega t) (-DISIGN_PLUS=ON); the default
# -1 passes -DISIGN_PLUS=OFF, so a reused build directory is never left at +1.
#
# Example (from Windows):  wsl bash testing/SFF/build_gnu.sh . build-test cart sph
set -e
SRC=$(cd "$1" && pwd); ROOT=$2; shift 2
CONFIGS=${@:-cart sph}
mkdir -p "$ROOT"; ROOT=$(cd "$ROOT" && pwd)
NPROC=$(nproc)
FORM=${FORM:-SP2}
case $FORM in MF|SP|SP2|MFG) ;; *) echo "FORM must be MF, SP, SP2 or MFG"; exit 2 ;; esac
FFORM=$FORM; GEN=""
if [ "$FORM" = MFG ]; then FFORM=MF; GEN="-DMF_GENERIC=ON"; fi
case ${ISIGN:--1} in
    +1|1) GEN="$GEN -DISIGN_PLUS=ON" ;;
    -1)   GEN="$GEN -DISIGN_PLUS=OFF" ;;
    *) echo "ISIGN must be +1 or -1"; exit 2 ;;
esac

for cfg in $CONFIGS; do
    if [ "$FORM" = SP2 ]; then B="$ROOT/gnu-$cfg"; else B="$ROOT/gnu-$(echo $FORM | tr A-Z a-z)-$cfg"; fi
    COMMON="-DFORWARD_FORMULATION=$FFORM $GEN -DMODEM_BUILD_DIMS=3D -DBUILD_GPU=OFF -DBUILD_HDF5=OFF"
    case $cfg in
        cart)     OPTS="-DCMAKE_BUILD_TYPE=Release -DBUILD_MPI=OFF -DCMAKE_Fortran_COMPILER=gfortran" ;;
        sph)      OPTS="-DCMAKE_BUILD_TYPE=Release -DBUILD_MPI=OFF -DBUILD_SPHERICAL=ON -DFORCE_SPHERICAL=ON -DCMAKE_Fortran_COMPILER=gfortran" ;;
        sph-dbg)  OPTS="-DCMAKE_BUILD_TYPE=Debug -DBUILD_MPI=OFF -DBUILD_SPHERICAL=ON -DFORCE_SPHERICAL=ON -DCMAKE_Fortran_COMPILER=gfortran"
                  OPTS="$OPTS -DCMAKE_Fortran_FLAGS_DEBUG=-g\ -O0\ -fcheck=all\ -ffpe-trap=invalid,zero,overflow\ -fbacktrace" ;;
        cart-mpi) OPTS="-DCMAKE_BUILD_TYPE=Release -DBUILD_MPI=ON -DCMAKE_Fortran_COMPILER=mpif90" ;;
        sph-mpi)  OPTS="-DCMAKE_BUILD_TYPE=Release -DBUILD_MPI=ON -DBUILD_SPHERICAL=ON -DFORCE_SPHERICAL=ON -DCMAKE_Fortran_COMPILER=mpif90" ;;
        *) echo "unknown config $cfg"; exit 2 ;;
    esac
    echo "=== [$(basename "$B")] configure ($SRC -> $B)"
    eval cmake -S "\"$SRC\"" -B "\"$B\"" $COMMON $OPTS > "$B.configure.log" 2>&1 || { tail -30 "$B.configure.log"; exit 1; }
    echo "=== [$(basename "$B")] build"
    cmake --build "$B" -j "$NPROC" > "$B.build.log" 2>&1 || { grep -iE -B2 -A6 'error' "$B.build.log" | head -60; exit 1; }
    ls -1 "$B"/Mod3DMT_* 2>/dev/null | grep -v '\.' || true
    echo "=== [$(basename "$B")] warnings: $(grep -ci 'warning' "$B.build.log")"
done
