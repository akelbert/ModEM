#!/bin/bash
# Step 3 tests: the internal 1D primary (Primary1D) feeding the SFF.
#   run_step3_gnu.sh <buildroot> <ModEM-global1d dir>         (gnu, WSL)
#   TC=intel run_step3_gnu.sh ...  or  run_step3_intel.sh ...  (ifx, Git Bash)
# Needs <buildroot>/<TC>-{sph,cart} (build_gnu.sh, build_intel.bat). Works in
# <buildroot>/step3 (gnu) or <buildroot>/step3-intel. The Intel run also
# compares its primaries with the gnu run's, if that exists (rel <= 1e-10).
#   T3.1, T3.4 the rotated MT preset (test_step3 rotation)
#   T3.2 equivalence anchor: the Primary1D dump (primary_output='modem') of a
#        -F SFF run vs FWD1D's driver on the global view of the same grid,
#        same layered .prm and the rotated preset (Primary1D.source.prm);
#        (U) and (E), S1 and S2; rel <= 1e-12
#   T3.3 use (b): MTsource.3per3mode.prm, 3 modes, (U), LWS, no rotation/rescale
#   T3.4 equal surface |E| of the two modes at the centre, (E)
#   T3.5 null tests: the layered and halfspace models as their own primary:
#        dE = 0 (total field == primary), Z vs the analytic plane-wave Z
#   T3.6 discrete residual (informational): total-field -F on the layered
#        model with the primary's exact boundary values (an RHS file) vs the primary
#   T3.7 cylinder (U): file primary (the dump) == computed primary
#   T3.8 Cartesian: an internal request stops with the design 6.11 message;
#        a file primary runs
# The .prm and .rho routes of the layered model are compared too (rel <= 1e-10).
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
T=$(cd "$HERE/.." && pwd)                    # testing/SFF
REPO=$(cd "$T/../.." && pwd)
B=$(cd "$1" && pwd); G=$(cd "$2" && pwd)
TESTDATA=${TESTDATA:-$REPO/debug-serial/CylinderModel}
TC=${TC:-gnu}
if [ "$TC" = intel ]; then
    S=$B/step3-intel; EXT=.exe
    export PATH="/c/Program Files (x86)/Intel/oneAPI/compiler/latest/bin:$PATH"
else
    S=$B/step3; EXT=
fi
mkdir -p "$S"; cd "$S"
SPH=$B/$TC-sph/Mod3DMT_SP2_SPH$EXT; CART=$B/$TC-cart/Mod3DMT_SP2$EXT
D=$T/data; BASE=$T/baseline/$TC
PY=$(command -v python3 || command -v python)
cmpf() { "$PY" "$HERE/compare_fwd1d.py" "$@"; }
NFAIL=0
gate() { if "$@"; then :; else NFAIL=$((NFAIL+1)); fi; }

echo "##### build test_step3"
if [ "$TC" = intel ]; then
    # cmd.exe and Git Bash disagree on quoting paths with spaces: call the batch
    # file from its directory, with relative paths (the repository has no spaces)
    rel() { realpath --relative-to="$HERE" "$1" | tr '/' '\\'; }
    (cd "$HERE" && cmd //c '.\build_unit_intel.bat' "$(rel "$B/intel-sph")" test_step3.f90 "$(rel "$S")\test_step3.exe") \
        > build_test_step3.log 2>&1 || { tail -20 build_test_step3.log; exit 1; }
else
    bash "$HERE/build_unit_gnu.sh" "$B/gnu-sph" "$HERE/test_step3.f90" "$S/test_step3"
fi

echo "##### models"
"$PY" "$T/make_layered.py" "$TESTDATA/Halfspace+Spherical.rho" layered_U.rho layered_U.prm
"$PY" "$T/make_layered.py" "$TESTDATA/E/Halfspace+Spherical_E.rho" layered_E.rho layered_E.prm
cp "$TESTDATA/Halfspace+Spherical.rho" hs_U.rho
cp "$TESTDATA/Halfspace.rho" hs_cart.rho
cp "$G/MTsource/MTsource.3per3mode.prm" .
"$PY" "$T/make_sff_template.py" "$D/cyl_sph_3per.dat" sff3_U.dat 3 8 10 100 1000

echo "##### T3.1, T3.4 rotation"
gate ./test_step3 rotation "$G/MTsource/MTsource.3per.prm" > rotation.log 2>&1
grep "PASS\|FAIL" rotation.log

# namelist <file> <primary_model_file> [extra &forward lines] -- [&primary1d lines]
namelist() {
    local f=$1 m=$2; shift 2
    { echo "&forward"; echo "  SFF = .true."; echo "  primary_model = 'file'"
      echo "  primary_model_file = '$m'"; echo "  primary_field = 'compute'"
      while [ $# -gt 0 ] && [ "$1" != -- ]; do echo "  $1"; shift; done; [ "$1" = -- ] && shift
      echo "/"; echo "&primary1d"; echo "  primary_output = 'modem'"
      while [ $# -gt 0 ]; do echo "  $1"; shift; done; echo "/"; } > "$f"
}
# run <name> <exe> <model> <template> [namelist|-] [rhs]
run() {
    local W=$S/$1; mkdir -p "$W"
    cp "$3" "$W/model.rho"; cp "$4" "$W/template.dat"; cp "$D/sff_test.fwd" "$W/fwd.ctrl"
    rm -f "$W/namelist.modem.nl"; [ -n "$5" ] && [ "$5" != - ] && cp "$5" "$W/namelist.modem.nl"
    local extra=""; [ -n "$6" ] && extra=$6
    local t0=$(date +%s)
    if ( cd "$W" && "$2" -F model.rho template.dat out.dat out.esoln fwd.ctrl $extra > run.log 2>&1 ); then
        echo "[$1] ok in $(( $(date +%s) - t0 )) s"; return 0
    else
        echo "[$1] FAILED (see $W/run.log)"; return 1
    fi
}

echo "##### runs"
namelist nl_A_U.nl ../layered_U.prm
namelist nl_A_U_s2.nl ../layered_U.prm -- "primary_solver = 'S2'"
namelist nl_A_E.nl ../layered_E.prm
namelist nl_B_U.nl model.rho
namelist nl_C_U.nl ../layered_U.prm "external_source_file = '../MTsource.3per3mode.prm'"
namelist nl_hs.nl model.rho
namelist nl_cyl.nl ../hs_U.rho
{ echo "&forward"; echo "  SFF = .true."; echo "  primary_model = 'file'"; echo "  primary_model_file = '../hs_U.rho'"
  echo "  primary_field = 'file'"; echo "  primary_field_file = '../cyl_U/Primary1D.s1.EGBERTKELBERT2012_MODEM.esoln'"; echo "/"; } > nl_cyl_file.nl
namelist nl_cart_compute.nl model.rho
{ echo "&forward"; echo "  SFF = .true."; echo "  primary_model = 'file'"; echo "  primary_model_file = '../hs_cart.rho'"
  echo "  primary_field = 'file'"; echo "  primary_field_file = '../cart_hs/out.esoln'"; echo "/"; } > nl_cart_file.nl

gate run A_U    "$SPH" layered_U.rho "$D/cyl_sph_3per.dat"   nl_A_U.nl &
gate run A_U_s2 "$SPH" layered_U.rho "$D/cyl_sph_3per.dat"   nl_A_U_s2.nl &
gate run A_E    "$SPH" layered_E.rho "$D/cyl_sph_3per_E.dat" nl_A_E.nl &
gate run B_U    "$SPH" layered_U.rho "$D/cyl_sph_3per.dat"   nl_B_U.nl &
wait
gate run C_U    "$SPH" layered_U.rho sff3_U.dat              nl_C_U.nl &
gate run hs_U   "$SPH" "$TESTDATA/Halfspace+Spherical.rho"     "$D/cyl_sph_3per.dat"   nl_hs.nl &
gate run hs_E   "$SPH" "$TESTDATA/E/Halfspace+Spherical_E.rho" "$D/cyl_sph_3per_E.dat" nl_hs.nl &
gate run cart_hs "$CART" "$TESTDATA/Halfspace.rho" "$D/cyl_cart_3per.dat" - &
wait
gate run cyl_U  "$SPH" "$TESTDATA/CylinderModel+QuarterSpace+Spherical.rho" "$D/cyl_sph_3per.dat" nl_cyl.nl &
gate run cart_cyl_file "$CART" "$TESTDATA/CylinderModel+QuarterSpace.rho" "$D/cyl_cart_3per.dat" nl_cart_file.nl &
if run cart_refuse "$CART" "$TESTDATA/Halfspace.rho" "$D/cyl_cart_3per.dat" nl_cart_compute.nl > /dev/null; then
    echo "FAIL  T3.8 the Cartesian build ran an internal-primary request"; NFAIL=$((NFAIL+1))
else
    # (ifx wraps list-directed stderr at 80 columns, continuing with a blank: join first)
    if sed ':a;N;$!ba;s/\n //g' cart_refuse/run.log | grep -q "only available in the spherical build"; then
        echo "PASS  T3.8 Cartesian build: an internal-primary request stops with the design 6.11 message"
    else
        echo "FAIL  T3.8 Cartesian build stopped without the expected message"; NFAIL=$((NFAIL+1))
    fi
fi
./test_step3 bc2rhs A_U/Primary1D.s1.EGBERTKELBERT2012_MODEM.esoln A_U.rhs > bc2rhs.log 2>&1 || { echo "bc2rhs FAILED"; NFAIL=$((NFAIL+1)); }
gate run r6_U "$SPH" layered_U.rho "$D/cyl_sph_3per.dat" - ../A_U.rhs &
wait
gate run cyl_U_file "$SPH" "$TESTDATA/CylinderModel+QuarterSpace+Spherical.rho" "$D/cyl_sph_3per.dat" nl_cyl_file.nl

echo "##### T3.2 equivalence anchor (FWD1D driver on the dump's grid)"
K=EGBERTKELBERT2012_MODEM
./test_step3 anchor A_U/Primary1D.s1.$K.esoln layered_U.prm A_U/Primary1D.source.prm anchor_A_U source_convention=$K > anchor_A_U.log 2>&1 || { echo "FAIL  anchor_A_U: the FWD1D driver failed (see anchor_A_U.log)"; NFAIL=$((NFAIL+1)); }
./test_step3 anchor A_U_s2/Primary1D.s2.$K.esoln layered_U.prm A_U_s2/Primary1D.source.prm anchor_A_U_s2 source_convention=$K solver=S2 > anchor_A_U_s2.log 2>&1 || { echo "FAIL  anchor_A_U_s2: the FWD1D driver failed (see anchor_A_U_s2.log)"; NFAIL=$((NFAIL+1)); }
./test_step3 anchor A_E/Primary1D.s1.$K.esoln layered_E.prm A_E/Primary1D.source.prm anchor_A_E source_convention=$K > anchor_A_E.log 2>&1 || { echo "FAIL  anchor_A_E: the FWD1D driver failed (see anchor_A_E.log)"; NFAIL=$((NFAIL+1)); }
./test_step3 anchor C_U/Primary1D.s1.LWS.esoln layered_U.prm MTsource.3per3mode.prm anchor_C_U > anchor_C_U.log 2>&1 || { echo "FAIL  anchor_C_U: the FWD1D driver failed (see anchor_C_U.log)"; NFAIL=$((NFAIL+1)); }
gate cmpf --values 1e-12 A_U/Primary1D.s1.$K.esoln anchor_A_U.s1.$K.esoln \
                         A_U_s2/Primary1D.s2.$K.esoln anchor_A_U_s2.s2.$K.esoln \
                         A_E/Primary1D.s1.$K.esoln anchor_A_E.s1.$K.esoln
echo "##### T3.3 use (b), 3 modes, LWS"
gate cmpf --values 1e-12 C_U/Primary1D.s1.LWS.esoln anchor_C_U.s1.LWS.esoln
for p in "(use b)" "no rotation, no rescale" "normalization 'none'"; do
    if grep -q "$p" C_U/run.log; then echo "PASS  T3.3 log: $p"; else echo "FAIL  T3.3 log: $p"; NFAIL=$((NFAIL+1)); fi
done
echo "##### S1 vs S2 (cross-check, informational) and the .rho vs .prm routes of the layered model"
cmpf --values 1 A_U/Primary1D.s1.$K.esoln A_U_s2/Primary1D.s2.$K.esoln | sed 's/^PASS/INFO/'
gate cmpf --values 1e-10 B_U/Primary1D.s1.$K.esoln A_U/Primary1D.s1.$K.esoln
echo "##### T3.4 equal surface |E| of the two modes, (E)"
gate "$PY" "$HERE/esoln_modes.py" hs_E/Primary1D.s1.$K.esoln 1e-2
echo "##### T3.5 null tests: total field == primary"
gate cmpf 0 hs_U/out.esoln hs_U/Primary1D.s1.$K.esoln hs_E/out.esoln hs_E/Primary1D.s1.$K.esoln \
            B_U/out.esoln B_U/Primary1D.s1.$K.esoln
cmpf 1 A_U/out.esoln A_U/Primary1D.s1.$K.esoln | sed 's/^PASS/INFO  (.prm route: sigma1D from 10^-log10 rho, the model from exp(ln rho))/'
echo "##### T3.5 Z vs analytic plane-wave Z"
"$PY" "$T/analytic_halfspace.py" "$D/cyl_sph_3per.dat"   an_hs_U.dat --rho 100
"$PY" "$T/analytic_halfspace.py" "$D/cyl_sph_3per_E.dat" an_hs_E.dat --rho 100
"$PY" "$T/analytic_halfspace.py" "$D/cyl_sph_3per.dat"   an_layered_U.dat --prm layered_U.prm
for c in "hs_U an_hs_U" "hs_E an_hs_E" "B_U an_layered_U"; do
    set -- $c; echo "== $1 vs $2"
    "$PY" "$T/compare_dat.py" $1/out.dat $2.dat --label-a SFF --label-b analytic | grep "ZXY\|ZYX" || true
done
echo "##### T3.6 discrete residual (informational): total field with exact BCs vs the primary"
cmpf --values 1 r6_U/out.esoln A_U/Primary1D.s1.$K.esoln | sed 's/^PASS/INFO/'
"$PY" "$T/compare_dat.py" r6_U/out.dat A_U/out.dat --label-a total-field --label-b SFF | grep "ZXY\|ZYX" || true
echo "##### T3.7 cylinder (U): file primary == computed primary"
gate "$PY" "$T/compare_dat.py" cyl_U_file/out.dat cyl_U/out.dat --identical
gate cmpf 0 cyl_U_file/out.esoln cyl_U/out.esoln
echo "##### cylinder (U) vs Cartesian and vs legacy spherical BCs (informational; Step 5 gates)"
"$PY" "$T/compare_dat.py" cyl_U/out.dat "$BASE/cart_cyl.dat" --label-a SFF --label-b cart | grep "ZXY\|ZYX" || true
"$PY" "$T/compare_dat.py" "$BASE/sph_cyl_U.dat" "$BASE/cart_cyl.dat" --label-a legacy --label-b cart | grep "ZXY\|ZYX" || true
echo "##### T3.8 Cartesian file primary (informational: vs the total-field cylinder)"
"$PY" "$T/compare_dat.py" cart_cyl_file/out.dat "$BASE/cart_cyl.dat" --label-a SFF-file --label-b total | grep "ZXY\|ZYX" || true

if [ "$TC" = intel ] && [ -d "$B/step3" ]; then
    echo "##### ifx vs gnu: the computed primaries (rel <= 1e-10)"
    pairs=()
    for f in A_U/Primary1D.s1.$K.esoln A_U_s2/Primary1D.s2.$K.esoln A_E/Primary1D.s1.$K.esoln \
             B_U/Primary1D.s1.$K.esoln C_U/Primary1D.s1.LWS.esoln hs_E/Primary1D.s1.$K.esoln; do
        pairs+=("$f" "$B/step3/$f")
    done
    gate cmpf --values 1e-10 "${pairs[@]}"
fi

echo
if [ $NFAIL -eq 0 ]; then echo "run_step3 ($TC): all gates passed"; else echo "run_step3 ($TC): $NFAIL gate(s) FAILED"; exit 1; fi
