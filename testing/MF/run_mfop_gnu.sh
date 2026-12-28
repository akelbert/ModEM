#!/bin/bash
# Build and run the operator test of the MF forward module (t_mfop.f90) against
# an existing serial gnu CMake build of ModEM (MF: fused or generic, Cartesian
# or spherical): the test is linked with all the objects of the build but Mod3DMT.
#   run_mfop_gnu.sh <build dir> <model.rho> <period> <work dir> [<ref.bin>]
# writes <work dir>/mfop.bin; with ref.bin (from another build) compares to it.
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
B=$(realpath "$1"); RHO=$(realpath "$2"); PER=$3
mkdir -p "$4"; W=$(realpath "$4")
REF=(); [ -n "$5" ] && REF=("$(realpath "$5")")
dir=$(ls -d "$B"/f90/CMakeFiles/Mod3DMT_*.dir | head -1)
defs=$(grep '^Fortran_DEFINES' "$dir/flags.make" | sed 's/^Fortran_DEFINES = //')
FLAGS="-O2 -cpp -ffree-line-length-none -fallow-argument-mismatch $defs"
mapfile -t objs < <(find "$dir" -name '*.o' ! -name 'Mod3DMT.f90.o' | sort)
gfortran $FLAGS -I"$B/f90/obj" -J"$W" "$HERE/t_mfop.f90" "${objs[@]}" -lopenblas -o "$W/t_mfop"
cd "$W" && ./t_mfop "$RHO" "$PER" mfop.bin "${REF[@]}" | grep -v 'Computing\|^ *$'
