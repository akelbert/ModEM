#!/bin/bash
# Step 8 tests: the -E source path (a source .prm as -E's primary: use b), the per-(period, mode)
# output, and the source and normalization in the .esoln header.
#   run_step8.sh <buildroot>              (gnu, WSL: <buildroot>/gnu-sph, gnu-sph-mpi, gnu-cart)
#   TC=intel run_step8.sh <buildroot>     (ifx + Intel MPI, Git Bash: intel-*); also compares
#                                         with the gnu run
#   T8.1 -E cyl.rho average Primary1D.source.prm (the rotated preset that the default run writes,
#        read with source_convention = 'EGBERTKELBERT2012_MODEM') reproduces the default -F run:
#        the data, the total field and the primary, byte for byte (the header tags differ).
#        The 1D model as a file: the halfspace's own .rho, byte for byte; Primary1D.model.prm,
#        within 1e-12 on the halfspace (the log10 round trip of the values). On the cylinder the
#        .prm route is informational: a different rounding of sigma1D changes the solver's
#        iterations, so it agrees to the solver tolerance only. A primary field file (-E with
#        the default run's primary dump and the halfspace .rho) reproduces it too. MPI np 3.
#        The header tags: 'SFF preset modem', 'SFF source modem', 'SFF source none' (LWS),
#        'SFF field file', and blank without the SFF.
#   T8.2 mismatched inputs stop the run, with a message that names the first mismatch: a source
#        without one of the data's periods, a source with fewer modes, 'average' with a field
#        file, a global1d .prm model with a field file, a model interface inside a grid layer,
#        forward keys in the namelist with -E, a source .prm in the Cartesian build
#   T8.3 esoln_output = 'PER_PERIOD' and 'PER_PERIOD_MODE': the split files (the total field
#        and the primary dump) concatenate to the single file, byte for byte (serial, MPI np 3,
#        and -E); each split file has its transmitter's tag
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
T=$(cd "$HERE/.." && pwd)                    # testing/SFF
REPO=$(cd "$T/../.." && pwd)
B=$(cd "$1" && pwd)
TESTDATA=${TESTDATA:-$REPO/debug-serial/CylinderModel}
TC=${TC:-gnu}
if [ "$TC" = intel ]; then
    S=$B/step8-intel; EXT=.exe
    IMPI="/c/Program Files (x86)/Intel/oneAPI/mpi/latest"
    export PATH="/c/Program Files (x86)/Intel/oneAPI/compiler/latest/bin:$IMPI/bin:$IMPI/opt/mpi/libfabric/bin:$PATH"
else
    S=$B/step8; EXT=
fi
mkdir -p "$S"; cd "$S"
SPH=$B/$TC-sph/Mod3DMT_SP2_SPH$EXT
MPI_SPH=$B/$TC-sph-mpi/Mod3DMT_SP2_SPH$EXT
CART=$B/$TC-cart/Mod3DMT_SP2$EXT
D=$T/data
PY=$(command -v python3 || command -v python)
EB="$HERE/esoln_blocks.py"
NFAIL=0
# a failed job is counted from $JOBFAIL at the end: jobs often run in the background
# (gate job ... &), where an NFAIL increment would be lost in the subshell
gate() { if "$@"; then :; elif [ "$1" != job ]; then NFAIL=$((NFAIL+1)); fi; }
JOBFAIL=$S/jobs_failed.txt; : > "$JOBFAIL"
mask() { sed 's/\[20[0-9][0-9]-[0-9-]*\]//g' "$1"; }
logjoin() { sed ':a;N;$!ba;s/\n //g' "$1"; }   # ifx wraps long lines at 80 columns
mpi() {
    local np=$1; shift
    if [ "$TC" = intel ]; then mpiexec -n "$np" -localonly "$@"
    else mpirun --oversubscribe -np "$np" "$@"; fi
}

echo "##### inputs"
mkdir -p in; cd in
cp "$TESTDATA/CylinderModel+QuarterSpace+Spherical.rho" cyl.rho
cp "$TESTDATA/Halfspace+Spherical.rho" hs.rho
cp "$TESTDATA/CylinderModel+QuarterSpace.rho" cyl_cart.rho
cp "$D/cyl_cart_3per.dat" dc.dat
cp "$D/sff_test.fwd" fwd.ctrl
cp "$D/sff_off.nl" off.nl
cp "$D/cyl_sph_3per.dat" du.dat
printf '%s\n' "&primary1d" "  primary_output = 'modem'" "/" > pout.nl
printf '%s\n' "&primary1d" "  source_convention = 'EGBERTKELBERT2012_MODEM'" "  primary_output = 'modem'" "/" > ek.nl
printf '%s\n' "&forward" "  esoln_output = 'PER_PERIOD_MODE'" "/" "&primary1d" "  primary_output = 'modem'" "/" > ppm.nl
printf '%s\n' "&forward" "  esoln_output = 'PER_PERIOD'" "/" "&primary1d" "  primary_output = 'modem'" "/" > pp.nl
printf '%s\n' "&forward" "  esoln_output = 'PER_PERIOD_MODE'" "/" \
              "&primary1d" "  source_convention = 'EGBERTKELBERT2012_MODEM'" "  primary_output = 'modem'" "/" > ekppm.nl
printf '%s\n' "&forward_mt" "  SFF = .true." "/" > fwdkey.nl
cd "$S"

job() {  # job <name> <namelist|-> <launcher...>: in $S/<name>, the inputs (and extra files) copied
    local n=$1 nl=$2; shift 2
    local W=$S/$n; rm -rf "$W"; mkdir -p "$W"; cp "$S"/in/* "$W/"
    [ "$nl" != - ] && cp "$S/in/$nl" "$W/namelist.modem.nl"
    for f in ${EXTRA[$n]}; do cp "$S/$f" "$W/"; done
    local t0=$(date +%s)
    if ( cd "$W" && "$@" > run.log 2>&1 ); then
        echo "[$n] ok in $(( $(date +%s) - t0 )) s"; return 0
    else
        echo "[$n] FAILED (see $W/run.log)"
        [ -n "$EXPECT_STOP" ] || echo "$n" >> "$JOBFAIL"   # (stops: the failure is the test)
        return 1
    fi
}
declare -A EXTRA
same_dat() {  # same_dat <a> <b> <label>: identical data, the date stamps masked
    if [ -z "$(diff <(mask "$1") <(mask "$2"))" ]; then echo "PASS  $3: identical data"
    else echo "FAIL  $3: the data differ"; NFAIL=$((NFAIL+1)); fi
}
P=Primary1D.s1.EGBERTKELBERT2012_MODEM

echo "##### runs: the default (the source and model files for -E)"
gate job pout pout.nl "$SPH" -F cyl.rho du.dat out.dat out.esoln fwd.ctrl &
gate job hpout pout.nl "$SPH" -F hs.rho du.dat out.dat out.esoln fwd.ctrl &
gate job off off.nl "$SPH" -F cyl.rho du.dat out.dat out.esoln fwd.ctrl &
gate job ppm ppm.nl "$SPH" -F cyl.rho du.dat out.dat out.esoln fwd.ctrl &
wait
gate job pp pp.nl "$SPH" -F cyl.rho du.dat out.dat out.esoln fwd.ctrl &
gate job ppm_np3 ppm.nl mpi 3 "$MPI_SPH" -F cyl.rho du.dat out.dat out.esoln fwd.ctrl &
cp pout/Primary1D.source.prm src.prm; cp pout/Primary1D.model.prm model.prm; cp pout/$P.esoln prim.esoln
cp hpout/Primary1D.source.prm src_hs.prm; cp hpout/Primary1D.model.prm model_hs.prm; cp hpout/$P.esoln prim_hs.esoln
"$PY" "$HERE/source_prm_edit.py" src.prm src_drop2.prm drop-period 2
"$PY" "$HERE/source_prm_edit.py" src.prm src_1mode.prm keep-modes 1
# a model .prm with its third interface 10 m deeper: inside grid layer 4
"$PY" - model.prm model_off.prm <<'EOF'
import sys
lines = open(sys.argv[1]).read().splitlines(); n = 0
for i, ln in enumerate(lines):
    if ln.lower().startswith('log degree 0 layer'):
        n += 1
        if n == 3:
            d = float(ln.split()[-1]); lines[i] = 'log degree 0 layer %24.16E' % (d + 0.01)
open(sys.argv[2], 'w', newline='\n').write('\n'.join(lines) + '\n')
EOF
for n in esrc esrc_np3 esrc_ppm esrc_lws esrcm; do EXTRA[$n]="src.prm model.prm"; done
for n in hsrcm hsrcr; do EXTRA[$n]="src_hs.prm model_hs.prm"; done
EXTRA[hfile]="prim_hs.esoln"
EXTRA[m_noper]="src_drop2.prm"; EXTRA[m_1mode]="src_1mode.prm"; EXTRA[m_avgfile]="prim.esoln"
EXTRA[m_prmfile]="prim.esoln model.prm"; EXTRA[m_offgrid]="src.prm model_off.prm"
EXTRA[m_fwdkey]="src.prm"; EXTRA[m_cart]="src.prm"
echo "##### runs: -E"
gate job esrc ek.nl "$SPH" -E cyl.rho average src.prm du.dat out.dat out.esoln fwd.ctrl &
gate job hsrcm ek.nl "$SPH" -E hs.rho model_hs.prm src_hs.prm du.dat out.dat out.esoln fwd.ctrl &
gate job hsrcr ek.nl "$SPH" -E hs.rho hs.rho src_hs.prm du.dat out.dat out.esoln fwd.ctrl &
gate job hfile - "$SPH" -E hs.rho hs.rho prim_hs.esoln du.dat out.dat out.esoln fwd.ctrl &
wait
gate job esrc_np3 ek.nl mpi 3 "$MPI_SPH" -E cyl.rho average src.prm du.dat out.dat out.esoln fwd.ctrl &
gate job esrc_ppm ekppm.nl "$SPH" -E cyl.rho average src.prm du.dat out.dat out.esoln fwd.ctrl &
gate job esrc_lws pout.nl "$SPH" -E cyl.rho average src.prm du.dat out.dat out.esoln fwd.ctrl &
gate job esrcm ek.nl "$SPH" -E cyl.rho model.prm src.prm du.dat out.dat out.esoln fwd.ctrl &
wait

echo "##### T8.1 -E with a source .prm reproduces the default"
if [ "$TC" = gnu ]; then
    same_dat esrc/out.dat pout/out.dat "-E average + Primary1D.source.prm vs the default -F (cylinder)"
    gate "$PY" "$EB" same esrc/out.esoln pout/out.esoln "-E average + source vs the default, total field"
    gate "$PY" "$EB" same esrc/$P.esoln pout/$P.esoln "-E average + source vs the default, primary"
    gate "$PY" "$EB" same hsrcr/out.esoln hpout/out.esoln "-E halfspace .rho + source vs the default (halfspace)"
else
    echo "--- -E average + Primary1D.source.prm vs the default -F (cylinder; ifx: solver tolerance)"
    gate "$PY" "$T/compare_dat.py" esrc/out.dat pout/out.dat --tol 1e-4
    # ifx: the preset and the read source reach the coefficients by different arithmetic,
    # which ifx's default fast fp model rounds differently by a few ulp (the es24.16 write
    # and read round-trip exactly); the solver then takes another iteration count
    gate "$PY" "$EB" close esrc/$P.esoln pout/$P.esoln 1e-12 "-E average + source vs the default, primary (ifx: round-off)"
    gate "$PY" "$EB" close hsrcr/out.esoln hpout/out.esoln 1e-12 "-E halfspace .rho + source vs the default (halfspace; ifx: round-off)"
    gate "$PY" "$EB" close esrc/out.esoln pout/out.esoln 1e-4 "-E average + source vs the default, total field (ifx: solver tolerance)"
fi
gate "$PY" "$EB" close hsrcm/out.esoln hpout/out.esoln 1e-12 "-E Primary1D.model.prm + source vs the default (halfspace)"
gate "$PY" "$EB" same hfile/out.esoln hpout/out.esoln "-E halfspace .rho + the primary field file vs the default (halfspace)"
gate "$PY" "$EB" same esrc_np3/out.esoln esrc/out.esoln "-E average + source, MPI np 3 vs serial"
same_dat esrc_np3/out.dat esrc/out.dat "-E average + source, MPI np 3 vs serial"
echo "--- informational: -E Primary1D.model.prm + source on the cylinder (solver tolerance)"
"$PY" "$T/compare_dat.py" esrcm/out.dat pout/out.dat 2>&1 | grep -E "ZXY|ZYX" || true
echo "--- the header tags"
gate "$PY" "$EB" tag pout/out.esoln "SFF preset modem"
gate "$PY" "$EB" tag pout/$P.esoln "SFF preset modem"
gate "$PY" "$EB" tag esrc/out.esoln "SFF source modem"
gate "$PY" "$EB" tag esrc_lws/out.esoln "SFF source none"
gate "$PY" "$EB" tag hfile/out.esoln "SFF field file"
gate "$PY" "$EB" tag off/out.esoln ""

echo "##### T8.2 mismatched inputs stop the run"
stops() {  # stops <name> <expected message> <namelist|-> <launcher...>
    local n=$1 msg=$2 nl=$3; shift 3
    if EXPECT_STOP=1 job "$n" "$nl" "$@" > /dev/null; then echo "FAIL  $n: ran to the end, but should stop"; NFAIL=$((NFAIL+1))
    elif logjoin "$n/run.log" | grep -qF -- "$msg"; then echo "PASS  $n: stops: ...$msg..."
    else echo "FAIL  $n: stopped without: $msg"; grep -i "error" "$n/run.log" | head -3; NFAIL=$((NFAIL+1)); fi
}
stops m_noper "transmitter 2 (period" ek.nl "$SPH" -E cyl.rho average src_drop2.prm du.dat out.dat out.esoln fwd.ctrl
if logjoin m_noper/run.log | grep -q "has no period block in the primary_source_file src_drop2.prm"; then
    echo "PASS  m_noper: the message names the file"
else echo "FAIL  m_noper: the message does not name the file"; NFAIL=$((NFAIL+1)); fi
stops m_1mode "transmitter 1 has 2 polarizations, but the primary_source_file has 1 modes per period" ek.nl \
    "$SPH" -E cyl.rho average src_1mode.prm du.dat out.dat out.esoln fwd.ctrl
stops m_avgfile "'average' as the primary 1D model needs a source .prm" - \
    "$SPH" -E cyl.rho average prim.esoln du.dat out.dat out.esoln fwd.ctrl
stops m_prmfile "the primary 1D model model.prm is a global1d .prm; with a primary field file" - \
    "$SPH" -E cyl.rho model.prm prim.esoln du.dat out.dat out.esoln fwd.ctrl
stops m_offgrid "lies inside grid layer 4" ek.nl "$SPH" -E cyl.rho model_off.prm src.prm du.dat out.dat out.esoln fwd.ctrl
stops m_fwdkey "the -E job takes its primary from the command line" fwdkey.nl \
    "$SPH" -E cyl.rho average src.prm du.dat out.dat out.esoln fwd.ctrl
stops m_cart "only available in the spherical build" - "$CART" -E cyl_cart.rho cyl_cart.rho src.prm dc.dat out.dat out.esoln fwd.ctrl

echo "##### T8.3 the split files concatenate to the single file"
parts() {  # parts <dir> <base> <mode|period>: the split files of <base>.esoln in order
    local d=$1 b=$2 k=$3 f=()
    for i in 1 2 3; do
        if [ "$k" = mode ]; then f+=("$d/$b.per0$i.mode01.esoln" "$d/$b.per0$i.mode02.esoln"); else f+=("$d/$b.per0$i.esoln"); fi
    done
    echo "${f[@]}"
}
gate "$PY" "$EB" concat pout/out.esoln "PER_PERIOD_MODE, total field" $(parts ppm out mode)
gate "$PY" "$EB" concat pout/$P.esoln "PER_PERIOD_MODE, the primary dump" $(parts ppm $P mode)
gate "$PY" "$EB" concat pout/out.esoln "PER_PERIOD, total field" $(parts pp out period)
gate "$PY" "$EB" concat pout/$P.esoln "PER_PERIOD, the primary dump" $(parts pp $P period)
gate "$PY" "$EB" concat pout/out.esoln "PER_PERIOD_MODE under MPI np 3, total field" $(parts ppm_np3 out mode)
gate "$PY" "$EB" concat esrc/out.esoln "PER_PERIOD_MODE with -E, total field" $(parts esrc_ppm out mode)
gate "$PY" "$EB" tag ppm/out.per02.mode01.esoln "SFF preset modem"
gate "$PY" "$EB" tag esrc_ppm/out.per03.mode02.esoln "SFF source modem"
same_dat ppm/out.dat pout/out.dat "PER_PERIOD_MODE: the data are those of the default"

if [ "$TC" = intel ] && [ -d "$B/step8" ]; then
    echo "##### ifx vs gnu"
    gate "$PY" "$T/compare_dat.py" esrc/out.dat "$B/step8/esrc/out.dat" --label-a ifx --label-b gnu --tol 1e-4 --ptol 0.01
fi

echo
NJOB=$(wc -l < "$JOBFAIL")
if [ "$NJOB" -gt 0 ]; then echo "FAIL  $NJOB job(s) did not run to the end: $(tr '
' ' ' < "$JOBFAIL")"; NFAIL=$((NFAIL+NJOB)); fi
if [ $NFAIL -eq 0 ]; then echo "run_step8 ($TC): all gates passed"; else echo "run_step8 ($TC): $NFAIL gate(s) FAILED"; exit 1; fi
