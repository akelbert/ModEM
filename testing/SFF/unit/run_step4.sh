#!/bin/bash
# Step 4 tests: the depth-averaged 1D model (primary_model = 'average').
#   run_step4.sh <buildroot>                  (gnu, WSL)
#   TC=intel run_step4.sh <buildroot>         (ifx, Git Bash); also compares with the gnu run
# Needs <buildroot>/<TC>-sph (build_gnu.sh, build_intel.bat). Works in <buildroot>/step4[-intel].
#   T4.1 a laterally uniform input is reproduced: 'average' of the layered and halfspace
#        models gives the same primary as the model given as a file (rel 0), and dE = 0
#   T4.2 the cylinder's per-layer averages vs an independent Python reference (true
#        spherical-cell volumes), for the model in LOGE, LOG10 and LINEAR; (U) and (E)
#   T4.3 'average' vs 'file' with the same profile: identical data
#   T4.4 gfortran vs ifx (TC=intel)
# plus: 'average' with primary_field = 'file' stops with a message; the cylinder with the
# averaged primary vs the halfspace primary and vs Cartesian (informational).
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

# namelists: average or file (model.rho, the run's own model), primary_output = 'modem'
nl() {  # nl <file> <average|file> [primary_field]
    { echo "&forward"; echo "  SFF = .true."
      if [ "$2" = average ]; then echo "  primary_model = 'average'"
      else echo "  primary_model = 'file'"; echo "  primary_model_file = 'model.rho'"; fi
      if [ "${3:-compute}" = file ]; then echo "  primary_field = 'file'"; echo "  primary_field_file = 'model.rho'"
      else echo "  primary_field = 'compute'"; fi
      echo "/"; echo "&primary1d"; echo "  primary_output = 'modem'"; echo "/"; } > "$1"
}
nl nl_avg.nl average; nl nl_file.nl file; nl nl_avg_file.nl average file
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
gate run avg_cyl_U        "$CYL"            "$D/cyl_sph_3per.dat"   nl_avg.nl &
gate run avg_cyl_U_LOG10  cyl_U_LOG10.rho   "$D/cyl_sph_3per.dat"   nl_avg.nl &
gate run avg_cyl_U_LINEAR cyl_U_LINEAR.rho  "$D/cyl_sph_3per.dat"   nl_avg.nl &
gate run avg_cyl_E        "$CYL_E"          "$D/cyl_sph_3per_E.dat" nl_avg.nl &
wait
if run avg_file_refuse "$TESTDATA/Halfspace+Spherical.rho" "$D/cyl_sph_3per.dat" nl_avg_file.nl > /dev/null; then
    echo "FAIL  'average' with primary_field = 'file' ran"; NFAIL=$((NFAIL+1))
elif sed ':a;N;$!ba;s/\n //g' avg_file_refuse/run.log | grep -q "primary_model=average, primary_field=file) is not supported"; then
    echo "PASS  'average' with primary_field = 'file' stops with a message"
else
    echo "FAIL  'average' with primary_field = 'file' stopped without the expected message"; NFAIL=$((NFAIL+1))
fi
for c in avg_lay avg_hs avg_cyl_U; do
    if grep -q "depth-averaged model:" $c/run.log && grep -q "the 3D model averaged over each earth layer" $c/run.log; then
        echo "PASS  $c: the log names the depth-averaged model"
    else
        echo "FAIL  $c: the log does not name the depth-averaged model"; NFAIL=$((NFAIL+1))
    fi
done

echo "##### T4.1 a laterally uniform input is reproduced: average == file, and dE = 0"
gate cmpf 0 avg_lay/$DUMP file_lay/$DUMP avg_hs/$DUMP file_hs/$DUMP \
            avg_lay/out.esoln avg_lay/$DUMP avg_hs/out.esoln avg_hs/$DUMP
echo "##### T4.2 the cylinder's depth averages vs the Python reference"
gate "$PY" "$HERE/average_ref.py" "$CYL"             avg_cyl_U/Primary1D.model.prm
# (LOG10: ModEM converts with the single-precision constant log(10.) in setType_modelParam,
#  rel 1.4e-8, so |d log10 rho| ~ 1.4e-8 |log10 rho|; see the notes)
gate "$PY" "$HERE/average_ref.py" cyl_U_LOG10.rho    avg_cyl_U_LOG10/Primary1D.model.prm 5e-8
gate "$PY" "$HERE/average_ref.py" cyl_U_LINEAR.rho   avg_cyl_U_LINEAR/Primary1D.model.prm
gate "$PY" "$HERE/average_ref.py" "$CYL_E"           avg_cyl_E/Primary1D.model.prm
echo "##### T4.3 average vs file with the same profile: identical data"
gate "$PY" "$T/compare_dat.py" avg_lay/out.dat file_lay/out.dat --identical
gate "$PY" "$T/compare_dat.py" avg_hs/out.dat  file_hs/out.dat  --identical
echo "##### the cylinder's paramType (informational: LINEAR is exact; LOG10 carries ModEM's single-precision log(10.))"
cmpf --values 1 avg_cyl_U_LOG10/$DUMP avg_cyl_U/$DUMP avg_cyl_U_LINEAR/$DUMP avg_cyl_U/$DUMP | sed 's/^PASS/INFO/'
echo "##### cylinder (U) with the averaged primary vs the halfspace primary (Step 3 run) and vs Cartesian (informational)"
[ -f "$B/step3/cyl_U/out.dat" ] && "$PY" "$T/compare_dat.py" avg_cyl_U/out.dat "$B/step3/cyl_U/out.dat" \
    --label-a average --label-b halfspace | grep "ZXY\|ZYX" || true
"$PY" "$T/compare_dat.py" avg_cyl_U/out.dat "$BASE/cart_cyl.dat" --label-a average --label-b cart | grep "ZXY\|ZYX" || true

if [ "$TC" = intel ] && [ -d "$B/step4" ]; then
    echo "##### T4.4 ifx vs gnu: the primaries (rel <= 1e-10)"
    pairs=()
    for c in avg_lay avg_hs avg_cyl_U avg_cyl_U_LOG10 avg_cyl_U_LINEAR avg_cyl_E; do
        pairs+=("$c/$DUMP" "$B/step4/$c/$DUMP")
    done
    gate cmpf --values 1e-10 "${pairs[@]}"
fi

echo
if [ $NFAIL -eq 0 ]; then echo "run_step4 ($TC): all gates passed"; else echo "run_step4 ($TC): $NFAIL gate(s) FAILED"; exit 1; fi
