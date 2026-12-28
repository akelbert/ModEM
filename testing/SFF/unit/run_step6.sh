#!/bin/bash
# Step 6 tests: sensitivities and inversion with the default SFF (the spherical_mt preset,
# which MT data get in every job with forward solves), against the same jobs with the
# legacy boundary conditions (&forward SFF = .false.).
#   run_step6.sh <buildroot>              (gnu, WSL; also MPI np=4 if <buildroot>/gnu-sph-mpi)
#   TC=intel run_step6.sh <buildroot>     (ifx, Git Bash); also compares with the gnu run
# Data: the cylinder (U) template reduced to 2 periods (4 s, 1000 s) and 11 sites; synthetic
# data = the SFF cylinder response + 2 % Gaussian noise (seeded), errors 2 % of sqrt|ZxyZyx|.
#   T6.1 -A J (d^T J m = m^T J^T d, rel <= 1e-4) and -S (|J m| from the full J, calcJ,
#        vs Jmult, rel <= 1e-3), on the cylinder, SFF default and off; the report names the job
#   T6.2 -g from the halfspace (away from the misfit minimum), dm = 0.01 and 0.001, solver
#        tolerance 1e-10: f(m0+dm) - f(m0) = df/dm dm within 1e-3, SFF default and off.
#        (At the default 1e-7 the forward-solve error of the two misfits makes a 5 % bias,
#        SFF or not, Cartesian too: a property of the finite difference, not of the gradient.)
#   T6.3 -M against brute force: J dm vs F(m0+dm) - F(m0), datum by datum, from the
#        halfspace, dm = 0.01, tolerance 1e-10 (off-diagonal Z within 1 %), SFF default and off
#   T6.5 -I NLCG, 5 iterations, from the halfspace: the penalty never increases at a fixed
#        lambda and the rms falls; the primary is computed once (one Primary1D model line)
#        and the report shows the -I job; SFF default vs off (informational)
#   T6.6 gnu MPI np=4 -I vs serial (rms sequence rel <= 1e-6); ifx vs gnu (TC=intel): one
#        NLCG iteration at solver tolerance 1e-10 (rms rel <= 1e-4) and J dm; the 5 iterations
#        at the default 1e-7 are compared for information only. At 1e-7 the two compilers'
#        gradients differ by about 5e-4, and the first quadratic line search (a trial step of
#        1 model unit, where the curvature is 1.5 % of the change) turns that into a 2.6 %
#        different step; both runs still reach the same rms within 0.3 %.
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
T=$(cd "$HERE/.." && pwd)                    # testing/SFF
REPO=$(cd "$T/../.." && pwd)
B=$(cd "$1" && pwd)
TESTDATA=${TESTDATA:-$REPO/debug-serial/CylinderModel}
TC=${TC:-gnu}
if [ "$TC" = intel ]; then
    S=$B/step6-intel; EXT=.exe
    export PATH="/c/Program Files (x86)/Intel/oneAPI/compiler/latest/bin:$PATH"
else
    S=$B/step6; EXT=
fi
mkdir -p "$S"; cd "$S"
SPH=$B/$TC-sph/Mod3DMT_SP2_SPH$EXT
MPI_SPH=$B/gnu-sph-mpi/Mod3DMT_SP2_SPH
D=$T/data
PY=$(command -v python3 || command -v python)
NFAIL=0
# a failed job is counted from $JOBFAIL at the end: jobs often run in the background
# (gate job ... &), where an NFAIL increment would be lost in the subshell
gate() { if "$@"; then :; elif [ "$1" != job ]; then NFAIL=$((NFAIL+1)); fi; }
JOBFAIL=$S/jobs_failed.txt; : > "$JOBFAIL"
logjoin() { sed ':a;N;$!ba;s/\n //g' "$1"; }   # ifx wraps long lines at 80 columns

echo "##### inputs"
mkdir -p in; cd in
cp "$TESTDATA/CylinderModel+QuarterSpace+Spherical.rho" cyl.rho
cp "$TESTDATA/Halfspace+Spherical.rho" hs.rho
cp "$D/sff_test.fwd" fwd.ctrl
sed 's/^\(Misfit tolerance for EM forward solver *:\).*/\1 1.0e-10/; s/^\(Misfit tolerance for EM adjoint solver *:\).*/\1 1.0e-10/' \
    fwd.ctrl > fwd_tight.ctrl
[ "$(grep -c ' 1.0e-10$' fwd_tight.ctrl)" = 2 ] || { echo "fwd_tight.ctrl: tolerances not set"; exit 1; }
cp "$D/sff_off.nl" off.nl
"$PY" "$T/make_reduced_template.py" "$D/cyl_sph_3per.dat" red.dat --periods 0,2 --stride 16
"$PY" "$HERE/make_dmodel.py" cyl.rho dm_cyl.rho 0.1
"$PY" "$HERE/make_dmodel.py" hs.rho dm001.rho 0.01
"$PY" "$HERE/make_dmodel.py" hs.rho dm0001.rho 0.001
"$PY" "$HERE/make_dmodel.py" hs.rho hs_plus001.rho 0.01 --add
cat > inv.ctrl <<'EOF'
Model and data output file name    : inv
Initial damping factor lambda      : 1.
To update lambda divide by         : 10.
Initial search step in model units : 1.
Restart when rms diff is less than : 2.0e-3
Exit search when rms is less than  : 1.05
Exit when lambda is less than      : 1.0e-4
Maximum number of iterations       : 5
EOF
sed 's/^\(Model and data output file name *:\).*/\1 inv1/; s/^\(Maximum number of iterations *:\).*/\1 1/' inv.ctrl > inv1.ctrl
[ "$(grep -c ' inv1$\| 1$' inv1.ctrl)" = 2 ] || { echo "inv1.ctrl: not set"; exit 1; }
cd "$S"

job() {  # job <name> <on|off> <exe> <args...>: in $S/<name>, the inputs copied
    local n=$1 mode=$2 x=$3; shift 3
    local W=$S/$n; rm -rf "$W"; mkdir -p "$W"; cp "$S"/in/* "$W/"
    [ "$mode" = off ] && cp "$S/in/off.nl" "$W/namelist.modem.nl"
    local t0=$(date +%s)
    if ( cd "$W" && "$x" "$@" > run.log 2>&1 ); then
        echo "[$n] ok in $(( $(date +%s) - t0 )) s"; return 0
    else
        echo "[$n] FAILED (see $W/run.log)"
        [ -n "$EXPECT_STOP" ] || echo "$n" >> "$JOBFAIL"   # (stops: the failure is the test)
        return 1
    fi
}
chk() {  # chk <run> <text>
    if logjoin "$S/$1/run.log" | grep -qF -- "$2"; then echo "PASS  $1 log: $2"
    else echo "FAIL  $1 log lacks: $2"; NFAIL=$((NFAIL+1)); fi
}

echo "##### runs"
gate job fwd_cyl on "$SPH" -F cyl.rho red.dat pred.dat pred.esoln fwd.ctrl
"$PY" "$HERE/make_synthetic.py" fwd_cyl/pred.dat in/syn.dat --error 0.02 --noise
for m in on off; do
    gate job adj_$m   $m "$SPH" -A J cyl.rho dm_cyl.rho syn.dat jtd.rho jm.dat fwd.ctrl &
    gate job sens_$m  $m "$SPH" -S cyl.rho dm_cyl.rho syn.dat jm_rows.dat fwd.ctrl &
    gate job g001_$m  $m "$SPH" -g hs.rho syn.dat dm001.rho fwd_tight.ctrl &
    gate job g0001_$m $m "$SPH" -g hs.rho syn.dat dm0001.rho fwd_tight.ctrl &
    gate job inv1t_$m $m "$SPH" -I NLCG hs.rho syn.dat inv1.ctrl fwd_tight.ctrl &
    wait
    gate job jm_$m  $m "$SPH" -M hs.rho dm001.rho syn.dat jm.dat fwd_tight.ctrl &
    gate job f0_$m  $m "$SPH" -F hs.rho syn.dat f0.dat f0.esoln fwd_tight.ctrl &
    gate job f1_$m  $m "$SPH" -F hs_plus001.rho syn.dat f1.dat f1.esoln fwd_tight.ctrl &
    gate job inv_$m $m "$SPH" -I NLCG hs.rho syn.dat inv.ctrl fwd.ctrl &
    wait
done
if [ "$TC" = gnu ] && [ -x "$MPI_SPH" ]; then
    gate job inv_on_mpi on mpirun --oversubscribe -np 4 "$MPI_SPH" -I NLCG hs.rho syn.dat inv.ctrl fwd.ctrl
fi

echo "##### T6.1 -A J and -S"
for m in on off; do
    gate "$PY" - adj_$m/run.log $m <<'EOF'
import re, sys
v = [float(re.search(r'dot product #\d:\s*(\S+)', l).group(1)) for l in open(sys.argv[1]) if 'dot product #' in l]
r = abs(v[0] - v[1]) / abs(v[0])
ok = len(v) == 2 and r <= 1e-4
print('%s  T6.1 -A J (%s): d^T J m = %.9e, m^T J^T d = %.9e, rel %.2e' % ('PASS' if ok else 'FAIL', sys.argv[2], v[0], v[1], r))
sys.exit(0 if ok else 1)
EOF
    gate "$PY" - sens_$m/run.log $m <<'EOF'
import re, sys
v = [float(l.split(':')[1]) for l in open(sys.argv[1]) if '|d| using' in l]
r = abs(v[0] - v[1]) / abs(v[0])
ok = len(v) == 2 and r <= 1e-3
print('%s  T6.1 -S (%s): |J m| calcJ %.7e, Jmult %.7e, rel %.2e' % ('PASS' if ok else 'FAIL', sys.argv[2], v[0], v[1], r))
sys.exit(0 if ok else 1)
EOF
done
chk adj_on  "MT: 2 transmitter(s) -> secondary field formulation (SFF)"
chk adj_on  "why: default for MT data in spherical coordinates in a -A job: the spherical_mt preset"
chk sens_on "why: default for MT data in spherical coordinates in a -S job: the spherical_mt preset"
chk adj_off "MT: 2 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)"

echo "##### T6.2 -g from the halfspace, solver tolerance 1e-10"
for r in g001_on g0001_on g001_off g0001_off; do
    gate "$PY" - $r/run.log $r <<'EOF'
import sys
L = open(sys.argv[1]).read().split('\n')
i = [k for k, l in enumerate(L) if 'Total derivative test' in l][0]
fd = float(L[i + 1].split(':')[1]); gd = float(L[i + 2].split(':')[1])
ok = abs(fd / gd - 1) <= 1e-3
print('%s  T6.2 %s: f(m0+dm) - f(m0) = %.7e, df/dm dm = %.7e, ratio - 1 = %.2e'
      % ('PASS' if ok else 'FAIL', sys.argv[2], fd, gd, fd / gd - 1))
sys.exit(0 if ok else 1)
EOF
done
chk g001_on "why: default for MT data in spherical coordinates in a -g job: the spherical_mt preset"

echo "##### T6.3 -M vs F(m0+dm) - F(m0), from the halfspace, dm = 0.01"
for m in on off; do
    echo "--- $m"
    gate "$PY" "$HERE/jm_vs_fd.py" jm_$m/jm.dat f1_$m/f1.dat f0_$m/f0.dat 0.01
done
chk jm_on "why: default for MT data in spherical coordinates in a -M job: the spherical_mt preset"
echo "--- informational: J dm, SFF default vs off"
"$PY" "$T/compare_dat.py" jm_on/jm.dat jm_off/jm.dat --label-a "Jm SFF" --label-b "Jm off" | grep "ZXY\|ZYX" || true

echo "##### T6.5 -I NLCG, 5 iterations"
for m in on off; do
    echo "--- $m"
    gate "$PY" "$HERE/nlcg_rms.py" inv_$m/inv_NLCG.log --check
done
chk inv_on "why: default for MT data in spherical coordinates in a -I job: the spherical_mt preset"
n=$(logjoin inv_on/run.log | grep -c "Primary1D: layered model (" || true)
if [ "$n" = 1 ]; then echo "PASS  inv_on: the primary is computed once (one layered model line)"
else echo "FAIL  inv_on: $n layered model lines (expected 1)"; NFAIL=$((NFAIL+1)); fi

echo "--- informational: one NLCG iteration at 1e-10, SFF default vs off"
"$PY" "$HERE/nlcg_rms.py" inv1t_on/inv1_NLCG.log | tail -1
"$PY" "$HERE/nlcg_rms.py" inv1t_off/inv1_NLCG.log | tail -1

if [ -f inv_on_mpi/run.log ]; then
    echo "##### T6.6 MPI np=4 vs serial"
    gate "$PY" "$HERE/nlcg_rms.py" inv_on_mpi/inv_NLCG.log --compare inv_on/inv_NLCG.log 1e-6
fi
if [ "$TC" = intel ] && [ -d "$B/step6" ]; then
    echo "##### T6.6 ifx vs gnu"
    for m in on off; do
        echo "--- $m: one NLCG iteration at solver tolerance 1e-10 (gated)"
        gate "$PY" "$HERE/nlcg_rms.py" inv1t_$m/inv1_NLCG.log --compare "$B/step6/inv1t_$m/inv1_NLCG.log" 1e-4
        echo "--- $m: 5 iterations at the default 1e-7 (informational: the first quadratic line"
        echo "    search turns the 1e-4 gradient difference of the 1e-7 solves into a few % in the step)"
        "$PY" "$HERE/nlcg_rms.py" inv_$m/inv_NLCG.log --compare "$B/step6/inv_$m/inv_NLCG.log" 1e-4 | tail -1 | sed 's/^FAIL/info/' || true
        gate "$PY" "$T/compare_dat.py" jm_$m/jm.dat "$B/step6/jm_$m/jm.dat" --label-a ifx --label-b gnu --tol 1e-4 --ptol 0.01
    done
fi

echo
NJOB=$(wc -l < "$JOBFAIL")
if [ "$NJOB" -gt 0 ]; then echo "FAIL  $NJOB job(s) did not run to the end: $(tr '
' ' ' < "$JOBFAIL")"; NFAIL=$((NFAIL+NJOB)); fi
if [ $NFAIL -eq 0 ]; then echo "run_step6 ($TC): all gates passed"; else echo "run_step6 ($TC): $NFAIL gate(s) FAILED"; exit 1; fi
