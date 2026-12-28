#!/bin/bash
# Compare two MF executables on the same forward problem (-F): the Cartesian
# operator (FWD/modelOperator3D.f90) against the generic one in grid elements
# (FWD_CtC, -DMF_GENERIC=ON), or any two builds. The runs are one after the
# other, not concurrent, so the times can be compared.
#   run_compare_gnu.sh <exe A> <exe B> <model.rho> <data.dat> <fwd.ctrl> <work dir> [tol]
# For each run: peak memory (/usr/bin/time -v), wall time, the number of solver
# iterations, the number of divergence corrections. Then the predicted data
# (compare_dat.py, rel. tol, default 1e-6) and the E fields (esoln_blocks.py
# close, same tol) of B against A.
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
SFF="$HERE/../SFF"
A=$(realpath "$1"); B=$(realpath "$2"); RHO=$(realpath "$3"); DAT=$(realpath "$4"); CTRL=$(realpath "$5")
W=$6; TOL=${7:-1e-6}
mkdir -p "$W"; W=$(realpath "$W")
PY=${PY:-python3}
run() { # run <tag> <exe>
    local d="$W/$1"; rm -rf "$d"; mkdir -p "$d"
    cp "$RHO" "$d/model.rho"; cp "$DAT" "$d/data.dat"; cp "$CTRL" "$d/fwd.ctrl"
    ( cd "$d" && /usr/bin/time -v "$2" -F model.rho data.dat pred.dat e.esoln fwd.ctrl > run.log 2> time.log ) \
        || { echo "$1: the run failed"; tail -20 "$d/run.log"; exit 1; }
    printf '%-4s peak RSS %7.1f MB  wall %8s  solver iterations %6s  divergence corrections %4s\n' "$1" \
        "$(awk '/Maximum resident/{print $NF/1024}' "$d/time.log")" \
        "$(awk -F': ' '/Elapsed/{print $2}' "$d/time.log")" \
        "$(grep 'finished solving:' "$d/run.log" | awk '{s+=$3} END{print s}')" \
        "$(grep -c 'finished divergence correction' "$d/run.log")"
}
echo "A: $A"
echo "B: $B"
run A "$A"
run B "$B"
rc=0
"$PY" "$SFF/compare_dat.py" "$W/B/pred.dat" "$W/A/pred.dat" --label-a B --label-b A --tol "$TOL" --ptol 1e-3 || rc=1
"$PY" "$SFF/unit/esoln_blocks.py" close "$W/B/e.esoln" "$W/A/e.esoln" "$TOL" "E fields, B vs A" || rc=1
exit $rc
