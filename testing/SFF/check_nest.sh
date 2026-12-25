#!/bin/bash
# Gate for the self-nesting cases: each nest_<case> must reproduce <case> (the
# same model, its BCs interpolated from its own E solution) to solver
# tolerance. Off-diagonal Z, rel max <= TOL (default 1e-3; the correct code
# gives ~1e-4, a mislocated BC ~1e-2).
#   check_nest.sh <run root>/<toolchain>
HERE=$(cd "$(dirname "$0")" && pwd); R=$1; TOL=${TOL:-1e-3}; st=0
PY=$(command -v python3 || command -v python)
for c in cart_cyl sph_cyl_U; do
    echo "## nest_$c vs $c"
    "$PY" "$HERE/compare_dat.py" "$R/$c/out.dat" "$R/nest_$c/out.dat" --label-a $c --label-b nest_$c --tol $TOL \
        | grep "ZXY\|ZYX\|GATE" || st=1
    [ ${PIPESTATUS[0]} -eq 0 ] || st=1
done
exit $st
