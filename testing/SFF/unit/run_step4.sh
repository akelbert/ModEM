#!/bin/bash
# Step 4 tests: the depth-averaged 1D model (primary_model = 'average').
#   run_step4.sh <buildroot>                  (gnu, WSL)
#   TC=intel run_step4.sh <buildroot>         (ifx, Git Bash); also compares with the gnu run
# Needs <buildroot>/<TC>-sph (build_gnu.sh, build_intel.bat). Works in <buildroot>/step4[-intel].
#   T4.1 a laterally uniform input is reproduced: 'average' of the layered and halfspace
#        models gives the same primary as the model given as a file (rel 0), with either
#        average_rule, and dE = 0
#   T4.2 per-layer averages vs an independent Python reference: average_rule = 'volume'
#        (true spherical-cell volumes; the cylinder in LOGE, LOG10 and LINEAR) and
#        'boundary' (the default: median over the side cells; (U), (E)); both also on a
#        perturbed cylinder whose side cells all differ
#   T4.3 'average' vs 'file' with the same profile: identical data
#   T4.4 gfortran vs ifx (TC=intel)
#   T4.5 the boundary rule on the cylinder is its halfspace (100 ohm-m is the side
#        median): the same primary and total field as the halfspace file primary (rel 0)
#   T4.6 the plain-language report: in every run, with the expected numbers
#   T4.7 the report's expected side errors vs the measured secondary field next to the
#        sides (side_secondary.py), both rules
# plus: 'average' with primary_field = 'file', and an unknown average_rule, stop with a
# message; the cylinder with each rule vs Cartesian (informational).
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
T=$(cd "$HERE/.." && pwd)                    # testing/SFF
REPO=$(cd "$T/../.." && pwd)
B=$(cd "$1" && pwd)
TESTDATA=${TESTDATA:-$REPO/debug-serial/CylinderModel}
TC=${TC:-gnu}
if [ "$TC" = intel ]; then
    S=$B/step4-intel; EXT=.exe
    export PATH="/c/Program Files (x86)/Intel/oneAPI/compiler/latest/bin:$PATH"
else
    S=$B/step4; EXT=
fi
mkdir -p "$S"; cd "$S"
SPH=$B/$TC-sph/Mod3DMT_SP2_SPH$EXT
D=$T/data; BASE=$T/baseline/$TC
PY=$(command -v python3 || command -v python)
cmpf() { "$PY" "$HERE/compare_fwd1d.py" "$@"; }
NFAIL=0
gate() { if "$@"; then :; else NFAIL=$((NFAIL+1)); fi; }
K=EGBERTKELBERT2012_MODEM
DUMP=Primary1D.s1.$K.esoln

echo "##### models"
"$PY" "$T/make_layered.py" "$TESTDATA/Halfspace+Spherical.rho" layered_U.rho layered_U.prm
CYL=$TESTDATA/CylinderModel+QuarterSpace+Spherical.rho
CYL_E=$TESTDATA/E/CylinderModel+QuarterSpace+Spherical_E.rho
"$PY" "$HERE/convert_rho_type.py" "$CYL" cyl_U_LOG10.rho LOG10
"$PY" "$HERE/convert_rho_type.py" "$CYL" cyl_U_LINEAR.rho LINEAR

# namelists: average or file, primary_output = 'modem'
nl() {  # nl <file> <average|file> [primary_field] [average_rule] [primary_model_file]
    { echo "&forward"; echo "  SFF = .true."
      if [ "$2" = average ]; then echo "  primary_model = 'average'"
      else echo "  primary_model = 'file'"; echo "  primary_model_file = '${5:-model.rho}'"; fi
      if [ "${3:-compute}" = file ]; then echo "  primary_field = 'file'"; echo "  primary_field_file = 'model.rho'"
      else echo "  primary_field = 'compute'"; fi
      echo "/"; echo "&primary1d"; echo "  primary_output = 'modem'"
      [ -n "$4" ] && echo "  average_rule = '$4'"
      echo "/"; } > "$1"
}
nl nl_avg.nl average; nl nl_avg_vol.nl average compute volume; nl nl_file.nl file
nl nl_avg_file.nl average file; nl nl_bad_rule.nl average compute median
nl nl_hsp.nl file compute "" ../hs_U.rho
cp "$TESTDATA/Halfspace+Spherical.rho" hs_U.rho
"$PY" "$HERE/perturb_rho.py" "$CYL" pert_U.rho
run() {  # run <name> <model> <template> <namelist>
    local W=$S/$1; mkdir -p "$W"
    cp "$2" "$W/model.rho"; cp "$3" "$W/template.dat"; cp "$D/sff_test.fwd" "$W/fwd.ctrl"; cp "$4" "$W/namelist.modem.nl"
    local t0=$(date +%s)
    if ( cd "$W" && "$SPH" -F model.rho template.dat out.dat out.esoln fwd.ctrl > run.log 2>&1 ); then
        echo "[$1] ok in $(( $(date +%s) - t0 )) s"; return 0
    else
        echo "[$1] FAILED (see $W/run.log)"; return 1
    fi
}

echo "##### runs"
gate run avg_lay  layered_U.rho "$D/cyl_sph_3per.dat" nl_avg.nl &
gate run file_lay layered_U.rho "$D/cyl_sph_3per.dat" nl_file.nl &
gate run avg_hs   "$TESTDATA/Halfspace+Spherical.rho" "$D/cyl_sph_3per.dat" nl_avg.nl &
gate run file_hs  "$TESTDATA/Halfspace+Spherical.rho" "$D/cyl_sph_3per.dat" nl_file.nl &
wait
gate run avg_hs_vol "$TESTDATA/Halfspace+Spherical.rho" "$D/cyl_sph_3per.dat" nl_avg_vol.nl &
gate run avg_cyl_U        "$CYL"            "$D/cyl_sph_3per.dat"   nl_avg.nl &
gate run avg_cyl_U_vol    "$CYL"            "$D/cyl_sph_3per.dat"   nl_avg_vol.nl &
gate run hsp_cyl_U        "$CYL"            "$D/cyl_sph_3per.dat"   nl_hsp.nl &
wait
gate run avg_cyl_U_LOG10  cyl_U_LOG10.rho   "$D/cyl_sph_3per.dat"   nl_avg_vol.nl &
gate run avg_cyl_U_LINEAR cyl_U_LINEAR.rho  "$D/cyl_sph_3per.dat"   nl_avg_vol.nl &
gate run avg_cyl_E        "$CYL_E"          "$D/cyl_sph_3per_E.dat" nl_avg.nl &
wait
gate run avg_pert_U       pert_U.rho        "$D/cyl_sph_3per.dat"   nl_avg.nl &
gate run avg_pert_U_vol   pert_U.rho        "$D/cyl_sph_3per.dat"   nl_avg_vol.nl &
wait
if run avg_file_refuse "$TESTDATA/Halfspace+Spherical.rho" "$D/cyl_sph_3per.dat" nl_avg_file.nl > /dev/null; then
    echo "FAIL  'average' with primary_field = 'file' ran"; NFAIL=$((NFAIL+1))
elif sed ':a;N;$!ba;s/\n //g' avg_file_refuse/run.log | grep -q "primary_model = 'average' with primary_field = 'file' is not supported"; then
    echo "PASS  'average' with primary_field = 'file' stops with a message"
else
    echo "FAIL  'average' with primary_field = 'file' stopped without the expected message"; NFAIL=$((NFAIL+1))
fi
if run bad_rule "$TESTDATA/Halfspace+Spherical.rho" "$D/cyl_sph_3per.dat" nl_bad_rule.nl > /dev/null; then
    echo "FAIL  average_rule = 'median' ran"; NFAIL=$((NFAIL+1))
elif sed ':a;N;$!ba;s/\n //g' bad_rule/run.log | grep -q "average_rule must be 'boundary' or 'volume'"; then
    echo "PASS  an unknown average_rule stops with a message"
else
    echo "FAIL  an unknown average_rule stopped without the expected message"; NFAIL=$((NFAIL+1))
fi
for c in avg_lay:boundary avg_hs:boundary avg_cyl_U:boundary avg_hs_vol:volume avg_cyl_U_vol:volume; do
    r=${c#*:}; c=${c%:*}
    if grep -q "depth-averaged model ($r rule):" $c/run.log && grep -q "average_rule='$r'" $c/run.log; then
        echo "PASS  $c: the log names the depth-averaged model and the $r rule"
    else
        echo "FAIL  $c: the log does not name the depth-averaged model and the $r rule"; NFAIL=$((NFAIL+1))
    fi
done

echo "##### T4.1 a laterally uniform input is reproduced: average == file, and dE = 0"
gate cmpf 0 avg_lay/$DUMP file_lay/$DUMP avg_hs/$DUMP file_hs/$DUMP avg_hs_vol/$DUMP file_hs/$DUMP \
            avg_lay/out.esoln avg_lay/$DUMP avg_hs/out.esoln avg_hs/$DUMP
echo "##### T4.2 depth averages vs the Python reference"
gate "$PY" "$HERE/average_ref.py" "$CYL"             avg_cyl_U_vol/Primary1D.model.prm
gate "$PY" "$HERE/average_ref.py" cyl_U_LOG10.rho    avg_cyl_U_LOG10/Primary1D.model.prm
gate "$PY" "$HERE/average_ref.py" cyl_U_LINEAR.rho   avg_cyl_U_LINEAR/Primary1D.model.prm
gate "$PY" "$HERE/average_ref.py" pert_U.rho         avg_pert_U_vol/Primary1D.model.prm
gate "$PY" "$HERE/average_ref.py" --boundary "$CYL"   avg_cyl_U/Primary1D.model.prm
gate "$PY" "$HERE/average_ref.py" --boundary "$CYL_E" avg_cyl_E/Primary1D.model.prm
gate "$PY" "$HERE/average_ref.py" --boundary pert_U.rho avg_pert_U/Primary1D.model.prm
echo "##### T4.3 average vs file with the same profile: identical data"
gate "$PY" "$T/compare_dat.py" avg_lay/out.dat file_lay/out.dat --identical
gate "$PY" "$T/compare_dat.py" avg_hs/out.dat  file_hs/out.dat  --identical
echo "##### the cylinder's paramType (informational: all three agree to rounding)"
cmpf --values 1 avg_cyl_U_LOG10/$DUMP avg_cyl_U_vol/$DUMP avg_cyl_U_LINEAR/$DUMP avg_cyl_U_vol/$DUMP | sed 's/^PASS/INFO/'
echo "##### T4.5 the boundary rule on the cylinder = the halfspace primary"
gate cmpf 0 avg_cyl_U/$DUMP hsp_cyl_U/$DUMP avg_cyl_U/out.esoln hsp_cyl_U/out.esoln
echo "##### T4.6 the report on the layered model"
for c in avg_lay file_lay avg_hs file_hs avg_hs_vol avg_cyl_U avg_cyl_U_vol hsp_cyl_U avg_cyl_U_LOG10 \
         avg_cyl_U_LINEAR avg_cyl_E avg_pert_U avg_pert_U_vol; do
    if grep -q "Primary1D: about the layered model of the primary" $c/run.log && grep -q "Options (&forward" $c/run.log; then :
    else echo "FAIL  $c: no report on the layered model"; NFAIL=$((NFAIL+1)); fi
done
echo "PASS  the report is in every run with the internal primary (unless listed above)"
chk() {  # chk <run> <text>
    if grep -qF "$2" $1/run.log; then echo "PASS  $1 report: $2"
    else echo "FAIL  $1 report lacks: $2"; NFAIL=$((NFAIL+1)); fi
}
chk avg_hs        "below 1 % at every period"
chk avg_lay       "below 1 % at every period"
chk avg_cyl_U     "Largest expected error at the sides:   68.4 %"
chk avg_cyl_U     "WARNING: data at sites within about one penetration depth"
chk avg_cyl_U_vol "Largest expected error at the sides:   70.4 %"
echo "##### T4.7 the report's expected side errors vs the measured secondary field"
gate "$PY" "$HERE/side_secondary.py" avg_cyl_U
gate "$PY" "$HERE/side_secondary.py" avg_cyl_U_vol
echo "##### cylinder (U): each rule vs Cartesian (informational)"
"$PY" "$T/compare_dat.py" avg_cyl_U/out.dat     "$BASE/cart_cyl.dat" --label-a boundary --label-b cart | grep "ZXY\|ZYX" || true
"$PY" "$T/compare_dat.py" avg_cyl_U_vol/out.dat "$BASE/cart_cyl.dat" --label-a volume   --label-b cart | grep "ZXY\|ZYX" || true

if [ "$TC" = intel ] && [ -d "$B/step4" ]; then
    echo "##### T4.4 ifx vs gnu: the primaries (rel <= 1e-10)"
    pairs=()
    for c in avg_lay avg_hs avg_hs_vol avg_cyl_U avg_cyl_U_vol hsp_cyl_U avg_cyl_U_LOG10 avg_cyl_U_LINEAR \
             avg_cyl_E avg_pert_U avg_pert_U_vol; do
        pairs+=("$c/$DUMP" "$B/step4/$c/$DUMP")
    done
    gate cmpf --values 1e-10 "${pairs[@]}"
fi

echo
if [ $NFAIL -eq 0 ]; then echo "run_step4 ($TC): all gates passed"; else echo "run_step4 ($TC): $NFAIL gate(s) FAILED"; exit 1; fi
