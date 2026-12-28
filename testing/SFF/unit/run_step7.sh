#!/bin/bash
# Step 7 tests: MPI, with the SFF primary computed by each worker on demand, for the
# (transmitter, mode) tasks the master hands it.
#   run_step7.sh <buildroot>              (gnu + OpenMPI, WSL: <buildroot>/gnu-sph, gnu-sph-mpi)
#   TC=intel run_step7.sh <buildroot>     (ifx + Intel MPI, Git Bash: intel-sph, intel-sph-mpi);
#                                         also compares with the gnu run
#   T7.1 np = 2, 3, 5 vs serial, byte-identical: the default SFF forward on the cylinder (U)
#        (3 periods) and np = 3 on the (EK) cylinder (T5.2's case); -M (J m) and -T (J^T d)
#        on the reduced cylinder data (T6.1's case) with np = 2, 3, 5. (-A J, the adjoint test
#        itself, runs in serial only: under MPI ModEM prints so and exits.)
#   T7.2 each worker computes the primaries of exactly the tasks it solves, once each
#        (mpi_primary_check.py); the master only sets up, unless it writes the primary out
#        (primary_output = 'modem': then its file equals the serial one); the times
#   T7.3 SFF = .false. under MPI (np = 3) equals serial and the B2 baseline; no primary
#   T7.4 an error in the fill of one (transmitter, mode) on one worker (the test-only
#        MODEM_SFF_TEST_FAIL) stops every rank, with the message, well before the time limit;
#        so does an error in the setup (every rank)
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
T=$(cd "$HERE/.." && pwd)                    # testing/SFF
REPO=$(cd "$T/../.." && pwd)
B=$(cd "$1" && pwd)
TESTDATA=${TESTDATA:-$REPO/debug-serial/CylinderModel}
TC=${TC:-gnu}
if [ "$TC" = intel ]; then
    S=$B/step7-intel; EXT=.exe
    IMPI="/c/Program Files (x86)/Intel/oneAPI/mpi/latest"
    export PATH="/c/Program Files (x86)/Intel/oneAPI/compiler/latest/bin:$IMPI/bin:$IMPI/opt/mpi/libfabric/bin:$PATH"
else
    S=$B/step7; EXT=
fi
mkdir -p "$S"; cd "$S"
SPH=$B/$TC-sph/Mod3DMT_SP2_SPH$EXT
MPI_SPH=$B/$TC-sph-mpi/Mod3DMT_SP2_SPH$EXT
D=$T/data; BASE=$T/baseline/$TC
PY=$(command -v python3 || command -v python)
NFAIL=0
# a failed job is counted from $JOBFAIL at the end: jobs often run in the background
# (gate job ... &), where an NFAIL increment would be lost in the subshell
gate() { if "$@"; then :; elif [ "$1" != job ]; then NFAIL=$((NFAIL+1)); fi; }
JOBFAIL=$S/jobs_failed.txt; : > "$JOBFAIL"
mask() { sed 's/\[20[0-9][0-9]-[0-9-]*\]//g' "$1"; }
logjoin() { sed ':a;N;$!ba;s/\n //g' "$1"; }   # ifx wraps long lines at 80 columns
# mpi <np> [NAME=value] <exe> <args...>: the toolchain's launcher, with an optional
# variable; MPI_TIMEOUT=<s> runs the launcher under timeout (timeout cannot run a function)
mpi() {
    local np=$1; shift
    local env=() pre=()
    [ -n "$MPI_TIMEOUT" ] && pre=(timeout "$MPI_TIMEOUT")
    if [[ "$1" == *=* ]]; then
        if [ "$TC" = intel ]; then env=(-genv "${1%%=*}" "${1#*=}"); else export "$1"; env=(-x "${1%%=*}"); fi
        shift
    fi
    if [ "$TC" = intel ]; then "${pre[@]}" mpiexec -n "$np" -localonly "${env[@]}" "$@"
    else "${pre[@]}" mpirun --oversubscribe -np "$np" "${env[@]}" "$@"; fi
}

echo "##### inputs"
mkdir -p in; cd in
cp "$TESTDATA/CylinderModel+QuarterSpace+Spherical.rho" cyl.rho
"$PY" "$T/make_equator_km.py" "$TESTDATA/CylinderModel+QuarterSpace.rho" cyl_EK.rho
cp "$D/sff_test.fwd" fwd.ctrl
cp "$D/sff_off.nl" off.nl
cp "$D/cyl_sph_3per.dat" du.dat
cp "$D/cyl_sph_3per_EK.dat" dek.dat
"$PY" "$T/make_reduced_template.py" "$D/cyl_sph_3per.dat" red.dat --periods 0,2 --stride 16
"$PY" "$HERE/make_dmodel.py" cyl.rho dm_cyl.rho 0.1
printf '%s\n' "&primary1d" "  primary_output = 'modem'" "/" > pout.nl
printf '%s\n' "&forward_mt" "  preset = 'spherical'" "/" > bad_preset.nl
cd "$S"

job() {  # job <name> <namelist|-> <launcher...>: in $S/<name>, the inputs copied
    local n=$1 nl=$2; shift 2
    local W=$S/$n; rm -rf "$W"; mkdir -p "$W"; cp "$S"/in/* "$W/"
    [ "$nl" != - ] && cp "$S/in/$nl" "$W/namelist.modem.nl"
    local t0=$(date +%s)
    if ( cd "$W" && "$@" > run.log 2>&1 ); then
        echo "[$n] ok in $(( $(date +%s) - t0 )) s"; return 0
    else
        echo "[$n] FAILED (see $W/run.log)"
        [ -n "$EXPECT_STOP" ] || echo "$n" >> "$JOBFAIL"   # (stops: the failure is the test)
        return 1
    fi
}
same() {  # same <a> <b> <label>: byte-identical files
    if cmp -s "$1" "$2"; then echo "PASS  $3: identical"
    else echo "FAIL  $3: the files differ ($1, $2)"; NFAIL=$((NFAIL+1)); fi
}
same_dat() {  # same_dat <a> <b> <label>: identical data, the date stamps masked
    if [ -z "$(diff <(mask "$1") <(mask "$2"))" ]; then echo "PASS  $3: identical data"
    else echo "FAIL  $3: the data differ"; NFAIL=$((NFAIL+1)); fi
}
FWD=(-F cyl.rho du.dat out.dat out.esoln fwd.ctrl)

echo "##### runs"
gate job fu_ser - "$SPH" "${FWD[@]}" &
gate job fek_ser - "$SPH" -F cyl_EK.rho dek.dat out.dat out.esoln fwd.ctrl &
gate job off_ser off.nl "$SPH" "${FWD[@]}" &
gate job pout_ser pout.nl "$SPH" "${FWD[@]}" &
gate job fred - "$SPH" -F cyl.rho red.dat pred.dat pred.esoln fwd.ctrl &
wait
"$PY" "$HERE/make_synthetic.py" fred/pred.dat in/syn.dat --error 0.02
JM=(-M cyl.rho dm_cyl.rho syn.dat jm.dat fwd.ctrl)
JT=(-T cyl.rho syn.dat jtd.rho fwd.ctrl)
gate job jm_ser - "$SPH" "${JM[@]}" &
gate job jt_ser - "$SPH" "${JT[@]}" &
for np in 2 3 5; do gate job fu_np$np - mpi $np "$MPI_SPH" "${FWD[@]}"; done
wait
gate job fek_np3 - mpi 3 "$MPI_SPH" -F cyl_EK.rho dek.dat out.dat out.esoln fwd.ctrl
gate job off_np3 off.nl mpi 3 "$MPI_SPH" "${FWD[@]}"
gate job pout_np3 pout.nl mpi 3 "$MPI_SPH" "${FWD[@]}"
for np in 2 3 5; do
    gate job jm_np$np - mpi $np "$MPI_SPH" "${JM[@]}"
    gate job jt_np$np - mpi $np "$MPI_SPH" "${JT[@]}"
done

echo "##### T7.1 MPI vs serial, byte-identical"
for np in 2 3 5; do
    same fu_np$np/out.esoln fu_ser/out.esoln "cylinder (U) default SFF, np=$np vs serial, out.esoln"
    same_dat fu_np$np/out.dat fu_ser/out.dat "cylinder (U) default SFF, np=$np vs serial"
done
same fek_np3/out.esoln fek_ser/out.esoln "cylinder (EK) default SFF, np=3 vs serial, out.esoln"
same_dat fek_np3/out.dat fek_ser/out.dat "cylinder (EK) default SFF, np=3 vs serial"
for np in 2 3 5; do
    if [ -s jm_np$np/jm.dat ]; then same_dat jm_np$np/jm.dat jm_ser/jm.dat "-M np=$np vs serial, J m"
    else echo "FAIL  -M np=$np: no jm.dat"; NFAIL=$((NFAIL+1)); fi
    if [ -s jt_np$np/jtd.rho ]; then same jt_np$np/jtd.rho jt_ser/jtd.rho "-T np=$np vs serial, J^T d"
    else echo "FAIL  -T np=$np: no jtd.rho"; NFAIL=$((NFAIL+1)); fi
done

echo "##### T7.2 the primary on demand, per worker"
for r in fu_np2 fu_np3 fu_np5 fek_np3 jm_np3 jm_np5 jt_np3 jt_np5 pout_np3; do
    gate "$PY" "$HERE/mpi_primary_check.py" $r/run.log
done
for r in fu_np3 jt_np5; do
    if logjoin $r/run.log | grep -q "Set up the primary of the MT transmitters in .* s; the workers compute the fields on demand"; then
        echo "PASS  $r: the master only sets up the primary"
    else echo "FAIL  $r: no set-up line from the master"; NFAIL=$((NFAIL+1)); fi
done
if logjoin pout_np3/run.log | grep -q "Computed the primary electric field solutions of the MT transmitters in"; then
    echo "PASS  pout_np3: the master computes every primary to write it out"
else echo "FAIL  pout_np3: the master did not compute the primary"; NFAIL=$((NFAIL+1)); fi
pser=$(ls pout_ser/Primary1D*.esoln 2>/dev/null | head -1); pmpi=$(ls pout_np3/Primary1D*.esoln 2>/dev/null | head -1)
if [ -n "$pser" ] && [ -n "$pmpi" ]; then same "$pmpi" "$pser" "primary_output = 'modem', np=3 vs serial, $(basename "$pser")"
else echo "FAIL  primary_output = 'modem': the file is missing (serial '$pser', np=3 '$pmpi')"; NFAIL=$((NFAIL+1)); fi
same pout_np3/out.esoln fu_ser/out.esoln "primary_output = 'modem', np=3: the same field"
echo "--- informational: the time of the primary"
logjoin fu_ser/run.log | grep -o "Computed the primary electric field solutions of the MT transmitters in *[0-9.]* s" || true
logjoin fu_np5/run.log | grep -o "Set up the primary of the MT transmitters in *[0-9.]* s" || true

echo "##### T7.3 SFF = .false. under MPI"
same off_np3/out.esoln off_ser/out.esoln "legacy BCs, np=3 vs serial, out.esoln"
same_dat off_np3/out.dat off_ser/out.dat "legacy BCs, np=3 vs serial"
same_dat off_ser/out.dat "$BASE/sph_cyl_U.dat" "legacy BCs, serial vs baseline sph_cyl_U (B2)"
gate "$PY" "$HERE/mpi_primary_check.py" off_np3/run.log --none

echo "##### T7.4 errors under MPI stop every rank"
stops() {  # stops <name> <limit s> <expected message> <namelist|-> <launcher...>
    local n=$1 lim=$2 msg=$3 nl=$4; shift 4
    local t0=$(date +%s) rc=0
    MPI_TIMEOUT=$lim EXPECT_STOP=1 job "$n" "$nl" "$@" > /dev/null || rc=$?
    local dt=$(( $(date +%s) - t0 ))
    if [ "$rc" = 0 ]; then echo "FAIL  $n: ran to the end, but should stop"; NFAIL=$((NFAIL+1))
    elif [ "$dt" -ge "$lim" ]; then echo "FAIL  $n: still running after $lim s (killed)"; NFAIL=$((NFAIL+1))
    elif logjoin "$n/run.log" | grep -qF -- "$msg"; then echo "PASS  $n: every rank stops in $dt s: ...$msg..."
    else echo "FAIL  $n: stopped without: $msg"; grep -i "error" "$n/run.log" | head -3; NFAIL=$((NFAIL+1)); fi
}
stops fail_fill 300 "MODEM_SFF_TEST_FAIL (test only): stop in the fill of transmitter 2, mode 1" - \
    mpi 3 MODEM_SFF_TEST_FAIL="2 1" "$MPI_SPH" "${FWD[@]}"
stops fail_setup 300 "preset must be 'spherical_mt' or 'none'" bad_preset.nl mpi 3 "$MPI_SPH" "${FWD[@]}"
if [ "$TC" = gnu ]; then
    left=$(pgrep -f "gnu-sph-mpi/Mod3DMT_SP2_SPH" | wc -l)
else
    left=$(tasklist 2>/dev/null | grep -c "Mod3DMT_SP2_SPH" || true)
fi
if [ "$left" = 0 ]; then echo "PASS  T7.4: no process left behind"
else echo "FAIL  T7.4: $left process(es) left behind"; NFAIL=$((NFAIL+1)); fi

if [ "$TC" = intel ] && [ -d "$B/step7" ]; then
    echo "##### ifx vs gnu"
    gate "$PY" "$T/compare_dat.py" fu_np3/out.dat "$B/step7/fu_np3/out.dat" --label-a ifx --label-b gnu --tol 1e-4 --ptol 0.01
fi

echo
NJOB=$(wc -l < "$JOBFAIL")
if [ "$NJOB" -gt 0 ]; then echo "FAIL  $NJOB job(s) did not run to the end: $(tr '
' ' ' < "$JOBFAIL")"; NFAIL=$((NFAIL+NJOB)); fi
if [ $NFAIL -eq 0 ]; then echo "run_step7 ($TC): all gates passed"; else echo "run_step7 ($TC): $NFAIL gate(s) FAILED"; exit 1; fi
