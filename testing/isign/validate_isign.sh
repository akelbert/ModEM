#!/bin/bash
# Validation of positive-isign-testing (docs/positive_isign_plan.md, section 2), one toolchain.
#
#   validate_isign.sh <gnu|intel> <plus source> <ref source> <root>
#     <plus source>: this branch, ISIGN = +1 as committed
#     <ref source>:  spherical-sff (ISIGN = -1), the reference
#     gnu: from WSL (gfortran + OpenMPI); intel: from Git Bash (ifx + Intel MPI)
#   SKIP_BUILD=1 reuses the builds; NP (default 3) MPI ranks; FORMS (default "SP2 SP MF");
#   STAGES (default "build V1 V2"), a subset to run; TREES (default "plus minus ref"), the trees to build.
#
# Trees, each built for FORMS x {cart, cart-mpi} into <root>/<tree>/<tc>-[mf-|sp-]cart[-mpi]:
#   plus   <plus source>, ISIGN = +1
#   minus  a copy of the <plus source> working tree (without .git and build-*) with ISIGN set
#          to -1 in math_constants.f90 (a copy, not git: git in WSL cannot read Windows worktrees)
#   ref    <ref source>
# Stages (inputs: the Cartesian cylinder and halfspace of debug-serial/CylinderModel, the
# 3-period template testing/SFF/data/cyl_cart_3per.dat, header exp(+i\omega t)):
#   V1  -F minus vs ref: data and .esoln byte-identical (the fixes are neutral at ISIGN = -1)
#   V2  -F plus vs minus: data within 1e-10; the same solver iteration counts (every "finished
#       solving" line); the .esoln of plus = conj(.esoln of minus) within 1e-12
# Results: <root>/<tc>/results.tsv (status, stage, test, note); exit 1 if any FAIL.
set -u
TC=$1; PLUS=$(cd "$2" && pwd); REF=$(cd "$3" && pwd); mkdir -p "$4"; ROOT=$(cd "$4" && pwd)
HERE=$(cd "$(dirname "$0")" && pwd)
T=$(cd "$HERE/../SFF" && pwd); REPO=$(cd "$HERE/../.." && pwd)
TESTDATA=${TESTDATA:-$REPO/../ModEM/debug-serial/CylinderModel}
D=$T/data
PY=${PY:-$(command -v python3 || command -v python)}
NP=${NP:-3}
STAGES=${STAGES:-build V1 V2}
FORMS=${FORMS:-SP2 SP MF}
ORIGPATH=$PATH
if [ "$TC" = intel ]; then
    EXT=.exe
    IMPI="/c/Program Files (x86)/Intel/oneAPI/mpi/latest"
    export PATH="/c/Program Files (x86)/Intel/oneAPI/compiler/latest/bin:$IMPI/bin:$IMPI/opt/mpi/libfabric/bin:$PATH"
else
    EXT=
fi
W=$ROOT/$TC; mkdir -p "$W"; R=$W/results.tsv
[ -f "$R" ] || printf 'status\tstage\ttest\tnote\n' > "$R"
has() { case " $STAGES " in *" $1 "*) return 0 ;; esac; return 1; }
rec() {  # rec <status> <stage> <test> <note>
    printf '%s\t%s\t%s\t%s\n' "$1" "$2" "$3" "$4" >> "$R"
    printf '%-5s %-6s %-28s %s\n' "$1" "$2" "$3" "$4"
}
exe() {  # exe <tree> <form> <cart|sph> [mpi]
    local tag=""; [ "$2" != SP2 ] && tag="$(echo "$2" | tr A-Z a-z)-"
    local name=Mod3DMT_$2; [ "$3" = sph ] && name=${name}_SPH
    echo "$ROOT/$1/$TC-$tag$3${4:+-$4}/$name$EXT"
}
launch() {  # launch <tree> <form> <ser|mpi>: the command prefix, as an array in L
    if [ "$3" = mpi ]; then
        if [ "$TC" = intel ]; then L=(mpiexec -n "$NP" -localonly "$(exe $1 $2 cart mpi)")
        else L=(mpirun --oversubscribe -np "$NP" "$(exe $1 $2 cart mpi)"); fi
    else L=("$(exe $1 $2 cart)"); fi
}
run() {  # run <dir> <log name> <cmd...>: in <dir>; Intel MPI's shared-memory start failure is retried
    local dir=$1 n=$2 k rc; shift 2
    for k in 0 1 2 3; do
        rc=0; ( cd "$dir" && "$@" > "$n.log" 2>&1 ) || rc=$?
        grep -q "unable to allocate shared memory" "$dir/$n.log" || return $rc
        sleep $((5 + 5 * k))
    done
    return $rc
}
newdir() { rm -rf "$1"; mkdir -p "$1"; cp "$W/in/"* "$1/"; }
cmpdat() {  # cmpdat <a.dat> <b.dat> <tol>: 0 if within tol
    "$PY" "$T/compare_dat.py" "$1" "$2" --tol "$3" > "$1.cmp" 2>&1
}
maxrel() { grep -E "GATE|max" "$1.cmp" | tail -1 | tr -s ' \t' ' ' | cut -c1-120; }
iters() {  # the iteration count of every solve, in order; under MPI the workers take the
           # solves as they come free, so the counts are sorted (the multiset is compared)
    local c
    c=$(grep 'finished solving:' "$1" | awk '{for (i = 1; i < NF; i++) if ($i == "solving:") print $(i+1)}')
    if grep -q '^node\[' "$1"; then c=$(echo "$c" | sort -n); fi
    echo $c
}

t0=$(date +%s)
echo "##### validate_isign ($TC): plus $PLUS ($(git -C "$PLUS" log --oneline -1 | cut -c1-60)), ref $REF ($(git -C "$REF" log --oneline -1 | cut -c1-60))"

# ---------------------------------------------------------------- the minus source
MINUS=$ROOT/src-minus
if has build && [ "${SKIP_BUILD:-0}" != 1 ]; then
    rm -rf "$MINUS"; mkdir -p "$MINUS"
    ( cd "$PLUS" && tar --exclude='./build-*' --exclude=./.git -cf - . ) | tar -x -C "$MINUS"
    MC=$MINUS/f90/UTILS/math_constants.f90
    sed -i 's/^\( *integer, parameter *:: *ISIGN *= *\)+1/\1-1/' "$MC"
    if grep -q 'ISIGN *= *-1' "$MC"; then rec PASS build "minus source" "ISIGN = -1, a copy of $PLUS"
    else rec FAIL build "minus source" "could not set ISIGN = -1 in $MC"; exit 1; fi
fi

# ---------------------------------------------------------------- builds
if has build && [ "${SKIP_BUILD:-0}" != 1 ]; then
    echo "##### builds"
    bld() {  # bld <tree> <src> <form> <cfg>
        local tree=$1 src=$2 f=$3 cfg=$4 x
        case $cfg in cart) x=$(exe $tree $f cart) ;; cart-mpi) x=$(exe $tree $f cart mpi) ;; sph) x=$(exe $tree $f sph) ;; esac
        rm -f "$x"
        if [ "$TC" = gnu ]; then
            FORM=$f bash "$T/build_gnu.sh" "$src" "$ROOT/$tree" $cfg > "$W/build_${tree}_${f}_$cfg.log" 2>&1
        else
            local bat="$W/b_${tree}_${f}_$cfg.bat"
            { printf '@echo off\r\n'
              printf 'call "C:\\Program Files\\Microsoft Visual Studio\\2022\\Community\\VC\\Auxiliary\\Build\\vcvars64.bat" >nul\r\n'
              printf 'call "C:\\Program Files (x86)\\Intel\\oneAPI\\compiler\\latest\\env\\vars.bat" intel64 >nul\r\n'
              printf 'call "C:\\Program Files (x86)\\Intel\\oneAPI\\mpi\\latest\\env\\vars.bat" >nul\r\n'
            } > "$bat"
            printf 'set "FORM=%s"\r\ncall "%s" "%s" "%s" %s\r\n' "$f" \
                "$(cygpath -w "$T/build_intel.bat")" "$(cygpath -w "$src")" "$(cygpath -w "$ROOT/$tree")" "$cfg" >> "$bat"
            ( cd "$W" && PATH="$ORIGPATH" cmd //c ".\\$(basename "$bat")" ) > "$W/build_${tree}_${f}_$cfg.log" 2>&1
        fi
        if [ -f "$x" ]; then rec PASS build "$tree $f $cfg" "$(basename "$x")"
        else rec FAIL build "$tree $f $cfg" "no executable (see $W/build_${tree}_${f}_$cfg.log)"; fi
    }
    for tree in ${TREES:-plus minus ref}; do
        case $tree in plus) src=$PLUS ;; minus) src=$MINUS ;; ref) src=$REF ;; esac
        for f in $FORMS; do for cfg in cart cart-mpi; do bld $tree "$src" $f $cfg; done; done
    done
fi

# ---------------------------------------------------------------- inputs
mkdir -p "$W/in"; cd "$W/in"
cp "$TESTDATA/CylinderModel+QuarterSpace.rho" cyl.rho
cp "$TESTDATA/Halfspace.rho" hs.rho
cp "$D/cyl_cart_3per.dat" tmpl.dat
cp "$D/sff_test.fwd" fwd.ctrl
cd "$W"

# ---------------------------------------------------------------- -F runs, every tree
fwd_runs() {  # the -F runs of the trees named, for every form and mode
    local f mode tree m
    for f in $FORMS; do
        for mode in ser mpi; do
            for tree in "$@"; do
                [ -f "$W/F/$tree/$f-$mode/.done" ] && continue
                launch $tree $f $mode
                for m in hs cyl; do
                    local Wd=$W/F/$tree/$f-$mode/$m; newdir "$Wd"
                    run "$Wd" run "${L[@]}" -F $m.rho tmpl.dat out.dat out.esoln fwd.ctrl &
                done
                wait; touch "$W/F/$tree/$f-$mode/.done"
            done
        done
    done
}
NEED=""; has V1 && NEED="minus ref"; has V2 && NEED="plus minus $NEED"
NEED=$(echo $NEED | tr ' ' '\n' | sort -u | tr '\n' ' ')
[ -n "$NEED" ] && { rm -rf "$W/F"; echo "##### -F runs: $NEED"; fwd_runs $NEED; }

# ---------------------------------------------------------------- V1
if has V1; then
    echo "##### V1: minus (ISIGN = -1) vs ref, byte-identical"
    for f in $FORMS; do for mode in ser mpi; do for m in hs cyl; do
        a=$W/F/minus/$f-$mode/$m; b=$W/F/ref/$f-$mode/$m
        if [ ! -s "$a/out.dat" ] || [ ! -s "$b/out.dat" ]; then rec FAIL V1 "$f $mode $m" "a run failed ($a/run.log, $b/run.log)"; continue; fi
        if cmp -s "$a/out.dat" "$b/out.dat" && cmp -s "$a/out.esoln" "$b/out.esoln"; then
            rec PASS V1 "$f $mode $m" "data and .esoln byte-identical"
        else
            cmpdat "$a/out.dat" "$b/out.dat" 1e-6; rec FAIL V1 "$f $mode $m" "not byte-identical: $(maxrel "$a/out.dat")"
        fi
    done; done; done
fi

# ---------------------------------------------------------------- V2
if has V2; then
    echo "##### V2: plus (ISIGN = +1) vs minus"
    for f in $FORMS; do for mode in ser mpi; do for m in hs cyl; do
        a=$W/F/plus/$f-$mode/$m; b=$W/F/minus/$f-$mode/$m
        if [ ! -s "$a/out.dat" ] || [ ! -s "$b/out.dat" ]; then rec FAIL V2 "$f $mode $m" "a run failed ($a/run.log, $b/run.log)"; continue; fi
        if cmpdat "$a/out.dat" "$b/out.dat" 1e-10; then rec PASS V2 "$f $mode $m data" "$(maxrel "$a/out.dat")"
        else rec FAIL V2 "$f $mode $m data" "$(maxrel "$a/out.dat")"; fi
        ia=$(iters "$a/run.log"); ib=$(iters "$b/run.log")
        if [ "$ia" = "$ib" ]; then rec PASS V2 "$f $mode $m iters" "$ia"
        else rec FAIL V2 "$f $mode $m iters" "plus: $ia| minus: $ib"; fi
        n=$("$PY" "$T/unit/esoln_blocks.py" close "$a/out.esoln" "$b/out.esoln" 1e-12 "$f $mode $m" --conj)
        case $n in PASS*) rec PASS V2 "$f $mode $m esoln" "${n#*: }" ;; *) rec FAIL V2 "$f $mode $m esoln" "${n#*: }" ;; esac
    done; done; done
fi

npass=$(grep -c '^PASS' "$R"); nfail=$(grep -c '^FAIL' "$R")
echo
echo "validate_isign ($TC): $npass PASS, $nfail FAIL in $(( ($(date +%s) - t0) / 60 )) min; $R"
[ "$nfail" = 0 ]
