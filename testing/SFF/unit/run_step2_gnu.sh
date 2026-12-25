#!/bin/bash
# Step 2 tests (T2.2, T2.3, T2.5), gnu toolchain (WSL).
#   run_step2_gnu.sh <buildroot> <ModEM-global1d dir>
# <buildroot>/gnu-sph must exist. Builds test_step2 against it, and one
# standalone FWD1D per variant from ModEM-global1d (its compile-time
# parameters set with sed), runs both on the same inputs and compares every
# file FWD1D writes with the file Primary1D writes under the same name
# (compare_fwd1d.py, normwise rel <= TOL). Inputs: usa_coarse.grd (here; the
# USA 0.25 deg grid with 8x8 lateral cells merged) and, from ModEM-global1d,
# MTsource/layered.prm and the MTsource .prm sources.
# The FWD1D outputs are kept in <buildroot>/step2/<variant>/fwd1d for T2.4.
# Exit status 1 if any test fails.
set -e
here=$(cd "$(dirname "$0")" && pwd)
B=$(realpath "$1"); G=$(realpath "$2")
TOL=${TOL:-1e-12}
O=$B/step2; mkdir -p "$O"
PY=$(command -v python3 || command -v python)

bash "$here/build_unit_gnu.sh" "$B/gnu-sph" "$here/test_step2.f90" "$O/test_step2"

# the global1d module stack, once
FO=$O/fwd1d_objs; mkdir -p "$FO"
srcs="UTILS/math_constants.f90 UTILS/utilities.f90 UTILS/polpak.f90 UTILS/file_units.f90
      EARTH/GridDef.f90 FIELDS/FiniteDiff3D/sg_vector.f90 EARTH/FWD/output_convention.f90
      EARTH/FWD/field1d.f90 EARTH/FWD/field1d_s2.f90 FIELDS/FiniteDiff3D/sg_scalar.f90
      EARTH/modelParam/paramfunc.f90 EARTH/modelParam/modeldef.f90
      EARTH/modelParam/model_operators.f90 EARTH/modelParam/modelmap.f90 EARTH/ModelSpace.f90"
fobjs=()
for s in $srcs; do
    o=$FO/$(basename "$s" .f90).o
    gfortran -O2 -cpp -ffree-line-length-none -J"$FO" -c "$G/$s" -o "$o"
    fobjs+=("$o")
done

# build_fwd1d <exe> NAME=VALUE ... : FWD1D.f90 with those parameters
build_fwd1d() {
    local exe=$1; shift
    local src=$O/$(basename "$exe").f90
    cp "$G/FWD1D.f90" "$src"
    for kv in "$@"; do
        local k=${kv%%=*} v=${kv#*=}
        sed -i -E "s/(parameter +:: +$k *= *)('[^']*'|\.true\.|\.false\.)/\1$v/" "$src"
        grep -qE "parameter +:: +$k *= *$v" "$src" || { echo "build_fwd1d: could not set $k=$v"; exit 1; }
    done
    gfortran -O2 -cpp -ffree-line-length-none -I"$FO" "$src" "${fobjs[@]}" -o "$exe"
}

cp "$here/usa_coarse.grd" "$O/grid.grd"
for f in layered.prm MTsource.3per.prm MTsource.3per3mode.prm; do cp "$G/MTsource/$f" "$O/"; done

fail=0
echo "##### T2.5 remap (primary1d_native_to_modem vs FWD1D's .esoln path)"
(cd "$O" && ./test_step2 remap grid.grd > remap.log 2>&1) || fail=1
grep "PASS\|FAIL\|test_step2:" "$O/remap.log" || { echo "FAIL  remap: no result (see $O/remap.log)"; fail=1; }

# variant <name> <source> "<FWD1D params>" "<test_step2 options>" [fake_lat fake_lon]
variant() {
    local name=$1 src=$2 fparams=$3 topts=$4 flat=$5 flon=$6
    local d=$O/$name; rm -rf "$d"; mkdir -p "$d/fwd1d" "$d/p1d"
    echo "$src|$topts" > "$d/opts"   # replayed by run_step2_intel.sh (T2.4)
    build_fwd1d "$O/FWD1D_$name" $fparams
    (cd "$d/fwd1d" && "$O/FWD1D_$name" ../../layered.prm ../../$src ../../grid.grd out $flat $flon > log 2>&1) \
        || { echo "FAIL  $name: FWD1D failed (see $d/fwd1d/log)"; fail=1; return; }
    (cd "$d/p1d" && "$O/test_step2" run ../../layered.prm ../../$src ../../grid.grd out $topts > log 2>&1) \
        || { echo "FAIL  $name: Primary1D failed (see $d/p1d/log)"; fail=1; return; }
    local pairs=() n=0
    for f in "$d"/fwd1d/out.*; do
        pairs+=("$d/p1d/$(basename "$f")" "$f"); n=$((n+1))
    done
    local np=$(ls "$d"/p1d/out.* 2>/dev/null | wc -l)
    [ "$np" = "$n" ] || { echo "FAIL  $name: $np Primary1D files vs $n FWD1D files"; fail=1; }
    echo "--- $name ($n files)"
    "$PY" "$here/compare_fwd1d.py" "$TOL" "${pairs[@]}" || fail=1
}

echo "##### T2.2 Primary1D vs standalone FWD1D, explicit convention, S1 and S2"
variant s1_ek12m MTsource.3per.prm \
    "SOLVER='S1' OUTPUT_CONVENTION='EGBERTKELBERT2012_MODEM' OUTPUT_FORMAT='MODEM' ESOLN_OUTPUT='ALL' OUTPUT_SURFACE=.true. OUTPUT_QRESPONSE=.true." \
    "solver=S1 source_convention=EGBERTKELBERT2012_MODEM output=modem esoln_output=ALL surface_output=T qresponse_output=T"
variant s2_ek12m MTsource.3per.prm \
    "SOLVER='S2' OUTPUT_CONVENTION='EGBERTKELBERT2012_MODEM' OUTPUT_FORMAT='MODEM' ESOLN_OUTPUT='ALL' OUTPUT_SURFACE=.true. OUTPUT_QRESPONSE=.true." \
    "solver=S2 source_convention=EGBERTKELBERT2012_MODEM output=modem esoln_output=ALL surface_output=T qresponse_output=T"

echo "##### T2.3 each option once against the matching FWD1D"
# source_convention='auto' with a source file is LWS (FWD1D's own default)
variant s1_auto_lws MTsource.3per.prm \
    "SOLVER='S1' OUTPUT_CONVENTION='LWS' OUTPUT_FORMAT='MODEM' ESOLN_OUTPUT='PER_PERIOD' OUTPUT_SURFACE=.false. OUTPUT_QRESPONSE=.false." \
    "solver=S1 source_convention=auto output=modem esoln_output=PER_PERIOD surface_output=F qresponse_output=F"
variant s2_k2006_ppm MTsource.3per3mode.prm \
    "SOLVER='S2' OUTPUT_CONVENTION='KELBERT2006' OUTPUT_FORMAT='MODEM' ESOLN_OUTPUT='PER_PERIOD_MODE' OUTPUT_SURFACE=.false. OUTPUT_QRESPONSE=.true." \
    "solver=S2 source_convention=KELBERT2006 output=modem esoln_output=PER_PERIOD_MODE surface_output=F qresponse_output=T"
variant s1_ek12_global MTsource.3per.prm \
    "SOLVER='S1' OUTPUT_CONVENTION='EGBERTKELBERT2012' OUTPUT_FORMAT='GLOBAL' OUTPUT_SURFACE=.true. OUTPUT_QRESPONSE=.false." \
    "solver=S1 source_convention=EGBERTKELBERT2012 output=global surface_output=T qresponse_output=F"
variant s2_se12_global MTsource.3per3mode.prm \
    "SOLVER='S2' OUTPUT_CONVENTION='SUNEGBERT2012' OUTPUT_FORMAT='GLOBAL' OUTPUT_SURFACE=.false. OUTPUT_QRESPONSE=.false." \
    "solver=S2 source_convention=SUNEGBERT2012 output=global surface_output=F qresponse_output=F"
variant s1_native_off MTsource.3per.prm \
    "SOLVER='S1' OUTPUT_CONVENTION='NATIVE' OUTPUT_FORMAT='OFF' OUTPUT_SURFACE=.true. OUTPUT_QRESPONSE=.true." \
    "solver=S1 source_convention=NATIVE output=off surface_output=T qresponse_output=T"
variant s1_fake MTsource.3per.prm \
    "SOLVER='S1' OUTPUT_CONVENTION='EGBERTKELBERT2012_MODEM' OUTPUT_FORMAT='MODEM' ESOLN_OUTPUT='ALL' OUTPUT_SURFACE=.true. OUTPUT_QRESPONSE=.false." \
    "solver=S1 source_convention=EGBERTKELBERT2012_MODEM output=modem surface_output=T qresponse_output=F fake_center=0,-90" \
    0 -90

# primary_normalization overrides the preset: EGBERTKELBERT2012 + 'modem'
# must equal FWD1D's EGBERTKELBERT2012_MODEM (s1_ek12m), and
# EGBERTKELBERT2012_MODEM + 'none' FWD1D's EGBERTKELBERT2012 (s1_ek12_global's
# surface files)
echo "--- normalization overrides"
d=$O/norm; rm -rf "$d"; mkdir -p "$d/modem" "$d/none"
(cd "$d/modem" && "$O/test_step2" run ../../layered.prm ../../MTsource.3per.prm ../../grid.grd out \
    solver=S1 source_convention=EGBERTKELBERT2012 normalization=modem output=modem surface_output=T qresponse_output=F > log 2>&1) || fail=1
(cd "$d/none" && "$O/test_step2" run ../../layered.prm ../../MTsource.3per.prm ../../grid.grd out \
    solver=S1 source_convention=EGBERTKELBERT2012_MODEM normalization=none output=off surface_output=T qresponse_output=F > log 2>&1) || fail=1
"$PY" "$here/compare_fwd1d.py" "$TOL"     "$d/modem/out.s1.EGBERTKELBERT2012.esoln" "$O/s1_ek12m/fwd1d/out.s1.EGBERTKELBERT2012_MODEM.esoln" || fail=1
pairs=()
for f in "$O"/s1_ek12m/fwd1d/out.*.surface; do
    b=$(basename "$f"); pairs+=("$d/modem/${b/EGBERTKELBERT2012_MODEM/EGBERTKELBERT2012}" "$f")
done
for f in "$O"/s1_ek12_global/fwd1d/out.*.surface; do
    b=$(basename "$f"); pairs+=("$d/none/${b/EGBERTKELBERT2012/EGBERTKELBERT2012_MODEM}" "$f")
done
# the surface headers name the convention: compare the numbers only
"$PY" - "$TOL" "${pairs[@]}" <<'EOF2' || fail=1
import sys
import numpy as np
tol = float(sys.argv[1]); f = sys.argv[2:]; bad = 0
for a, b in zip(f[0::2], f[1::2]):
    A = np.loadtxt(a, comments='#'); Bv = np.loadtxt(b, comments='#')
    ok = A.shape == Bv.shape
    r = np.max(np.abs(A - Bv)) / np.max(np.abs(Bv)) if ok else np.inf
    ok = ok and r <= tol
    print(('PASS' if ok else 'FAIL') + '  %-60s rel %.2e vs %s' % (a.split('/')[-1], r, b.split('/')[-1]))
    bad += 0 if ok else 1
sys.exit(1 if bad else 0)
EOF2

exit $fail
