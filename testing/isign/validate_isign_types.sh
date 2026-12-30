#!/bin/bash
# Validation of the time convention ISIGN: every data type and both header signs (V3), and the
# linearized data functionals -M (J dm) and -T (J^T d), which catch P2 (V6). Cartesian.
#
#   validate_isign_types.sh <gnu|intel> <root>
#     the builds of validate_isign.sh in <root> (trees plus, ISIGN = +1, and minus, -1)
#   FORMS (default "SP2"); STAGES (default "V3 V6").
#
# Inputs: the cylinder of debug-serial/CylinderModel; templates from testing/SFF/data/
# cyl_cart_3per.dat by make_types_template.py: every MT type (Full_Impedance,
# Off_Diagonal_Impedance, Full_Vertical_Components, Off_Diagonal_Rho_Phase, Phase_Tensor),
# header exp(+i\omega t) (P) and exp(-i\omega t) (M).
#   V3  -F, plus vs minus on P and on M: every component within 1e-10 (compare_types.py);
#       P vs M in each build: the complex types conjugated, the real types (rho, phase,
#       phase tensor) equal, within 1e-10
#   V6  -M with dm (the cylinder's 10 % perturbation) on P: plus vs minus within 1e-10;
#       -T with the plus -F data on P, its complex types only (-T of Off_Diagonal_Rho_Phase and
#       Phase_Tensor stops with NaNs in the adjoint source in spherical-sff too, a separate bug):
#       the two gradients (models) within 1e-10
# Results: <root>/<tc>/results_types.tsv; exit 1 if any FAIL.
set -u
TC=$1; mkdir -p "$2"; ROOT=$(cd "$2" && pwd)
HERE=$(cd "$(dirname "$0")" && pwd)
T=$(cd "$HERE/../SFF" && pwd); REPO=$(cd "$HERE/../.." && pwd)
TESTDATA=${TESTDATA:-$REPO/../ModEM/debug-serial/CylinderModel}
D=$T/data
PY=${PY:-$(command -v python3 || command -v python)}
STAGES=${STAGES:-V3 V6}
FORMS=${FORMS:-SP2}
if [ "$TC" = intel ]; then EXT=.exe; export PATH="/c/Program Files (x86)/Intel/oneAPI/compiler/latest/bin:$PATH"; else EXT=; fi
W=$ROOT/$TC/types; mkdir -p "$W"; R=$ROOT/$TC/results_types.tsv
[ -f "$R" ] || printf 'status\tstage\ttest\tnote\n' > "$R"
has() { case " $STAGES " in *" $1 "*) return 0 ;; esac; return 1; }
rec() {
    printf '%s\t%s\t%s\t%s\n' "$1" "$2" "$3" "$4" >> "$R"
    printf '%-5s %-6s %-30s %s\n' "$1" "$2" "$3" "$4"
}
exe() { local tag=""; [ "$2" != SP2 ] && tag="$(echo "$2" | tr A-Z a-z)-"; echo "$ROOT/$1/$TC-${tag}cart/Mod3DMT_$2$EXT"; }
ctypes() {  # ctypes <stage> <test> <a> <b> [--conj]
    local out; out=$("$PY" "$HERE/compare_types.py" "$3" "$4" 1e-10 --label "$2" ${5:-})
    echo "$out" > "$3.cmp"
    case $(echo "$out" | tail -1) in PASS*) rec PASS "$1" "$2" "$(echo "$out" | tail -1 | cut -d: -f2-)" ;;
        *) rec FAIL "$1" "$2" "$(echo "$out" | tail -1 | cut -d: -f2-) ($3.cmp)" ;; esac
}
cmprho() {  # cmprho <a.rho> <b.rho> <tol>: every number after the header line
    "$PY" - "$1" "$2" "$3" <<'EOF'
import sys
def nums(fn):
    out = []
    for line in open(fn).readlines()[1:]:
        for w in line.split():
            try: out.append(float(w))
            except ValueError: pass
    return out
a, b = nums(sys.argv[1]), nums(sys.argv[2])
if len(a) != len(b):
    print('FAIL different sizes %d %d' % (len(a), len(b))); sys.exit(1)
m = max(abs(x) for x in b) or 1.0
r = max(abs(x - y) for x, y in zip(a, b)) / m
print('%s max|a-b|/max|b| = %.2e' % ('PASS' if r <= float(sys.argv[3]) else 'FAIL', r))
sys.exit(0 if r <= float(sys.argv[3]) else 1)
EOF
}

t0=$(date +%s)
echo "##### validate_isign_types ($TC): $ROOT"
I=$W/in; mkdir -p "$I"
cp "$TESTDATA/CylinderModel+QuarterSpace.rho" "$I/cyl.rho"
cp "$D/sff_test.fwd" "$I/fwd.ctrl"
"$PY" "$HERE/make_types_template.py" "$D/cyl_cart_3per.dat" "$I/P.dat" +
"$PY" "$HERE/make_types_template.py" "$D/cyl_cart_3per.dat" "$I/M.dat" -
"$PY" "$T/unit/make_dmodel.py" "$I/cyl.rho" "$I/dm.rho" 0.1 > /dev/null
job() {  # job <dir> <exe> <args...>
    local d=$1 x=$2; shift 2
    rm -rf "$d"; mkdir -p "$d"; cp "$I"/* "$d/"
    ( cd "$d" && "$x" "$@" > run.log 2>&1 )
}

for f in $FORMS; do
    if has V3; then
        echo "##### V3 ($f): every data type, header + and -"
        for tree in plus minus; do for s in P M; do
            job "$W/$f/$tree/F$s" "$(exe $tree $f)" -F cyl.rho $s.dat out.dat out.esoln fwd.ctrl &
        done; done
        wait
        for s in P M; do
            a=$W/$f/plus/F$s/out.dat; b=$W/$f/minus/F$s/out.dat
            if [ -s "$a" ] && [ -s "$b" ]; then ctypes V3 "$f $s plus vs minus" "$a" "$b"
            else rec FAIL V3 "$f $s plus vs minus" "a run failed"; fi
        done
        for tree in plus minus; do
            a=$W/$f/$tree/FP/out.dat; b=$W/$f/$tree/FM/out.dat
            if [ -s "$a" ] && [ -s "$b" ]; then ctypes V3 "$f $tree P vs conj M" "$a" "$b" --conj
            else rec FAIL V3 "$f $tree P vs conj M" "a run failed"; fi
        done
    fi
    if has V6; then
        echo "##### V6 ($f): -M and -T"
        dat=$W/$f/plus/FP/out.dat
        [ -s "$dat" ] || { rec FAIL V6 "$f" "no plus -F data ($dat): run V3 first"; continue; }
        # ModEM file names are character(80): relative names only. The complex blocks only.
        "$PY" - "$dat" "$I/d.dat" <<'EOF'
import sys
out, keep, blk = [], True, []
def flush():
    if blk and keep:
        out.extend(blk)
for ln in open(sys.argv[1]).read().split('\n'):
    if ln.startswith('#') and blk and not blk[-1].startswith('#'):
        flush(); blk = []
    blk.append(ln)
    if ln.startswith('>') and len([l for l in blk if l.startswith('>')]) == 1:
        keep = ln.split()[1] not in ('Off_Diagonal_Rho_Phase', 'Phase_Tensor')
flush()
open(sys.argv[2], 'w', newline='\n').write('\n'.join(out).rstrip('\n') + '\n')
EOF
        for tree in plus minus; do
            job "$W/$f/$tree/M" "$(exe $tree $f)" -M cyl.rho dm.rho P.dat jm.dat fwd.ctrl &
            job "$W/$f/$tree/T" "$(exe $tree $f)" -T cyl.rho d.dat jtd.rho fwd.ctrl &
        done
        wait
        a=$W/$f/plus/M/jm.dat; b=$W/$f/minus/M/jm.dat
        if [ -s "$a" ] && [ -s "$b" ]; then ctypes V6 "$f -M plus vs minus" "$a" "$b"
        else rec FAIL V6 "$f -M plus vs minus" "a run failed"; fi
        a=$W/$f/plus/T/jtd.rho; b=$W/$f/minus/T/jtd.rho
        if [ -s "$a" ] && [ -s "$b" ]; then
            n=$(cmprho "$a" "$b" 1e-10)
            case $n in PASS*) rec PASS V6 "$f -T plus vs minus" "${n#PASS }" ;; *) rec FAIL V6 "$f -T plus vs minus" "${n#FAIL }" ;; esac
        else rec FAIL V6 "$f -T plus vs minus" "a run failed"; fi
    fi
done

npass=$(grep -c '^PASS' "$R"); nfail=$(grep -c '^FAIL' "$R")
echo
echo "validate_isign_types ($TC): $npass PASS, $nfail FAIL in $(( ($(date +%s) - t0) / 60 )) min; $R"
[ "$nfail" = 0 ]
