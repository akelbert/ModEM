#!/bin/bash
# Build and run the unit test of the generic difference operators (t_diffop.f90)
# against existing gnu CMake builds of ModEM, one Cartesian and one spherical:
# sg_diff_oper_generic.f90 is compiled on its own and replaces sg_diff_oper.f90
# in the link (both define module sg_diff_oper).
#   run_diffop_gnu.sh <cartesian build dir> <spherical build dir> <model.rho> [work dir]
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
SRC=$(cd "$HERE/../.." && pwd)
CART=$(realpath "$1"); SPH=$(realpath "$2"); RHO=$(realpath "$3")
WORK=${4:-$(mktemp -d)}; mkdir -p "$WORK"; WORK=$(realpath "$WORK")
fail=0
for pair in "cart:$CART" "sph:$SPH"; do
    geom=${pair%%:*}; B=${pair#*:}
    W="$WORK/$geom"; mkdir -p "$W"
    dir=$(ls -d "$B"/f90/CMakeFiles/Mod3DMT_*.dir | head -1)
    defs=$(grep '^Fortran_DEFINES' "$dir/flags.make" | sed 's/^Fortran_DEFINES = //')
    FLAGS="-O2 -cpp -ffree-line-length-none -fallow-argument-mismatch $defs"
    gfortran $FLAGS -I"$B/f90/obj" -J"$W" -c "$SRC/f90/FIELDS/FiniteDiff3D/sg_diff_oper_generic.f90" \
        -o "$W/sg_diff_oper_generic.o"
    mapfile -t objs < <(find "$dir" -name '*.o' ! -name 'Mod3DMT.f90.o' ! -name 'sg_diff_oper.f90.o' | sort)
    gfortran $FLAGS -I"$W" -I"$B/f90/obj" -J"$W" "$HERE/t_diffop.f90" "$W/sg_diff_oper_generic.o" \
        "${objs[@]}" -lopenblas -o "$W/t_diffop"
    (cd "$W" && ./t_diffop "$RHO" "$geom" | grep -v 'Computing\|^ *$') || fail=1
done
exit $fail
