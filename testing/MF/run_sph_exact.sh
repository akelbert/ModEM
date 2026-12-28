#!/bin/bash
# The SFF exact cases for the spherical MF: laterally uniform layered models, with the 1D
# primary computed on the same layers (primary_model = 'file', the matching global1d .prm),
# so that sigma - sigma1D = 0 and the secondary field vanishes: MF must reproduce SP2 exactly.
#   A_U, A_E  layered on the U and the E grid, the MT preset (use a)
#   C_U       layered U, an arbitrary 3-mode source (primary_source_file, use b), raw SFF fields
#   run_sph_exact.sh <gnu|intel> <build root> <global1d repo root> <run root> [tol]
# Executables: <build root>/<tc>-sph/Mod3DMT_SP2_SPH, <tc>-mf-sph/Mod3DMT_MF_SPH.
# Gate: MF vs SP2 within tol (default 1e-10), per component, scaled by its field in that mode. Prints "sph exact: PASS|FAIL".
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
T=$(cd "$HERE/../SFF" && pwd); D=$T/data
REPO=$(cd "$HERE/../.." && pwd)
TC=$1; BR=$(cd "$2" && pwd); G=$(cd "$3" && pwd); mkdir -p "$4"; S=$(cd "$4" && pwd)
TOL=${5:-1e-10}
TESTDATA=${TESTDATA:-$REPO/debug-serial/CylinderModel}
if [ "$TC" = intel ]; then EXT=.exe; PY=${PY:-/c/ProgramData/anaconda3/python}
    export PATH="/c/Program Files (x86)/Intel/oneAPI/compiler/latest/bin:/c/Program Files (x86)/Intel/oneAPI/mpi/latest/bin:$PATH"
else EXT=; PY=${PY:-python3}; fi
declare -A EXE=( [SP2]=$BR/$TC-sph/Mod3DMT_SP2_SPH$EXT [MF]=$BR/$TC-mf-sph/Mod3DMT_MF_SPH$EXT )
cd "$S"
"$PY" "$T/make_layered.py" "$TESTDATA/Halfspace+Spherical.rho" layered_U.rho layered_U.prm > /dev/null
"$PY" "$T/make_layered.py" "$TESTDATA/E/Halfspace+Spherical_E.rho" layered_E.rho layered_E.prm > /dev/null
cp "$G/MTsource/MTsource.3per3mode.prm" .
"$PY" "$T/make_sff_template.py" "$D/cyl_sph_3per.dat" sff3_U.dat 3 8 10 100 1000 > /dev/null
nl() { # nl <file> <primary_model_file> [extra &forward line]
    { echo "&forward"; echo "  SFF = .true."; echo "  primary_model = 'file'"
      echo "  primary_model_file = '$2'"; echo "  primary_field = 'compute'"
      [ -n "$3" ] && echo "  $3"; echo "/"; } > "$1"
}
nl nl_A_U.nl ../../layered_U.prm
nl nl_A_E.nl ../../layered_E.prm
nl nl_C_U.nl ../../layered_U.prm "primary_source_file = '../../MTsource.3per3mode.prm'"
run() { # run <case> <form> <model> <template> <namelist>
    local W=$S/$1/$2; rm -rf "$W"; mkdir -p "$W"
    cp "$3" "$W/model.rho"; cp "$4" "$W/template.dat"; cp "$D/sff_test.fwd" "$W/fwd.ctrl"
    cp "$5" "$W/namelist.modem.nl"
    if ( cd "$W" && "${EXE[$2]}" -F model.rho template.dat out.dat out.esoln fwd.ctrl > run.log 2>&1 ); then
        echo "[$1/$2] ok"; else echo "[$1/$2] FAILED (see $W/run.log)"; fi
}
[ -z "$SKIP_RUNS" ] && for f in SP2 MF; do
    run A_U $f layered_U.rho "$D/cyl_sph_3per.dat"   nl_A_U.nl
    run A_E $f layered_E.rho "$D/cyl_sph_3per_E.dat" nl_A_E.nl
    run C_U $f layered_U.rho sff3_U.dat              nl_C_U.nl
done
# MF vs SP2, line by line (the files list the same data in the same order; the SFF raw-field
# templates repeat (period, site, component) once per mode, so compare_dat.py's matching does
# not apply), per mode and field: max |MF - SP2| over a component, scaled by max |SP2| over all
# the components of the same field in that mode (Z: ZXX..ZYY; E: Ex, Ey; B: Bx, By, Bz). A
# per-datum or per-component relative error is meaningless for the components that vanish
# (ZXX, ZYY on a layered model; By, Ex for some modes: 1e-11 to 1e-24, round-off).
blockcmp() {
    "$PY" - "$1" "$2" "$TOL" <<'PYEOF'
import sys, collections
def rd(f):
    out, mode = [], '00'
    for l in open(f):
        if l.startswith('+'): mode = l.split()[-1]
        elif l[:1] in '#>': continue
        else:
            t = l.split()
            out.append((mode, t[7], t[0], t[1], complex(float(t[8]), float(t[9]))))
    return out
a, b, tol = rd(sys.argv[1]), rd(sys.argv[2]), float(sys.argv[3])
if [x[:4] for x in a] != [x[:4] for x in b]:
    print('  the two files list different data: FAIL'); sys.exit(1)
fam = lambda c: c[0] if c[0] in 'EB' else 'Z'
blk = collections.defaultdict(list); scale = collections.defaultdict(float)
for x, y in zip(a, b):
    blk[(x[0], x[1])].append((x[4], y[4]))
    scale[(x[0], fam(x[1]))] = max(scale[(x[0], fam(x[1]))], abs(y[4]))
worst = 0.0
for k in sorted(blk):
    m = scale[(k[0], fam(k[1]))]
    e = max(abs(x - y) for x, y in blk[k]) / m if m > 0 else 0.0
    worst = max(worst, e)
    print('  mode %s %-9s max|SP2| %.3e  max|MF-SP2|/scale %.2e (scale %.3e)' % (k[0], k[1], max(abs(y) for _, y in blk[k]), e, m))
ok = worst <= tol
print('  GATE (max over blocks %.2e <= %.1e): %s' % (worst, tol, 'PASS' if ok else 'FAIL'))
sys.exit(0 if ok else 1)
PYEOF
}
its() { grep -h 'finished solving:' "$1" | sed 's/.*solving: *//' | awk '{s+=$1} END{print s+0}'; }
NF=0
for c in A_U A_E C_U; do
    echo "--- $c: MF vs SP2 (solver iterations: SP2 $(its $c/SP2/run.log), MF $(its $c/MF/run.log))"
    if [ -s $c/MF/out.dat ] && [ -s $c/SP2/out.dat ]; then
        blockcmp $c/MF/out.dat $c/SP2/out.dat || NF=$((NF+1))
    else echo "  missing output: FAIL"; NF=$((NF+1)); fi
done
if [ $NF = 0 ]; then echo "sph exact: PASS"; else echo "sph exact: FAIL ($NF)"; exit 1; fi
