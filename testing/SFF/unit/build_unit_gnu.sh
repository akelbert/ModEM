#!/bin/bash
# Build a unit-test program against an existing gnu CMake build of ModEM:
# uses its module files (f90/obj) and links all of its objects except the main
# program.
#   build_unit_gnu.sh <cmake build dir> <prog.f90> <out exe>
# Special case, the global1d reference for T0.6:
#   build_unit_gnu.sh --global1d <ModEM-global1d dir> <prog.f90> <out exe>
set -e
if [ "$1" = "--global1d" ]; then
    G=$(realpath "$2"); prog=$(realpath "$3"); out=$4
    work=$(mktemp -d)
    srcs="UTILS/math_constants.f90 UTILS/utilities.f90 UTILS/polpak.f90 UTILS/file_units.f90
          EARTH/GridDef.f90 FIELDS/FiniteDiff3D/sg_vector.f90 FIELDS/FiniteDiff3D/sg_scalar.f90
          EARTH/modelParam/paramfunc.f90 EARTH/modelParam/modeldef.f90
          EARTH/modelParam/model_operators.f90 EARTH/modelParam/modelmap.f90 EARTH/ModelSpace.f90"
    objs=()
    for s in $srcs; do
        o=$work/$(basename "$s" .f90).o
        gfortran -O2 -cpp -ffree-line-length-none -J"$work" -c "$G/$s" -o "$o"
        objs+=("$o")
    done
    gfortran -O2 -cpp -ffree-line-length-none -DGLOBAL1D_REF -I"$work" "$prog" "${objs[@]}" -o "$out"
    rm -rf "$work"
    exit 0
fi
B=$(realpath "$1"); prog=$(realpath "$2"); out=$3
dir=$(ls -d "$B"/f90/CMakeFiles/Mod3DMT_*.dir | head -1)
defs=$(grep '^Fortran_DEFINES' "$dir/flags.make" | sed 's/^Fortran_DEFINES = //')
mapfile -t objs < <(find "$dir" -name '*.o' ! -name 'Mod3DMT.f90.o' | sort)
gfortran -O2 -cpp -ffree-line-length-none -fallow-argument-mismatch $defs \
    -I"$B/f90/obj" -J"$(dirname "$out")" "$prog" "${objs[@]}" -lopenblas -o "$out"
