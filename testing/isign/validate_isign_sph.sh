#!/bin/bash
# Validation of positive-isign-testing, spherical (docs/positive_isign_plan.md: V1, V4, V5).
#
#   validate_isign_sph.sh <gnu|intel> <plus source> <ref source> <root>
#     the same arguments and trees as validate_isign.sh (plus: ISIGN = +1; minus: the plus
#     source at ISIGN = -1, <root>/src-minus, made by validate_isign.sh or here; ref: spherical-sff)
#   SKIP_BUILD=1 reuses the builds; NP (default 3); STAGES (default "build V1 V4 V5");
#   TREES (default "plus minus ref"), the trees to build.
#
# Builds: SP2 spherical, serial and MPI, into <root>/<tree>/<tc>-sph[-mpi].
# Cases (testing/SFF/data, the models of debug-serial/CylinderModel), serial unless named mpi:
#   s1       the cylinder (U grid), the default: SFF with the MT preset, S1 (primary_output =
#            'modem': the primary itself is compared too, the S1 oracle T-S1.1 on this grid)
#   s1_mpi   the same, MPI
#   s2       the same, &primary1d primary_solver = 'S2' (T-S2.1 likewise)
#   off      the same, SFF = .false. (the legacy 2D/1D BCs, P1)
#   hs_E     the halfspace on the E grid, the default
#   tide     MT + one TIDE transmitter with a source file (TIDE: SFF, primary_output = 'modem')
#   nest     the cylinder nested in its own s1 solution (this tree's)
# Stages:
#   V1  minus vs ref, every case: data and .esoln byte-identical
#   V4  plus vs minus, every case: data within 1e-10; the same iteration counts; .esoln of
#       plus = conj(minus) within 1e-12; the tide case's primary dumps (*.esoln), conj
#   V5  P5: plus nested in the minus s1 .esoln stops (time convention); minus nested in the
#       plus s1 .esoln stops; the plus .esoln is tagged '+1', the minus one is not
# Results: <root>/<tc>/results_sph.tsv; exit 1 if any FAIL.
set -u
TC=$1; PLUS=$(cd "$2" && pwd); REF=$(cd "$3" && pwd); mkdir -p "$4"; ROOT=$(cd "$4" && pwd)
HERE=$(cd "$(dirname "$0")" && pwd)
T=$(cd "$HERE/../SFF" && pwd); REPO=$(cd "$HERE/../.." && pwd)
TESTDATA=${TESTDATA:-$REPO/../ModEM/debug-serial/CylinderModel}
D=$T/data
PY=${PY:-$(command -v python3 || command -v python)}
NP=${NP:-3}
STAGES=${STAGES:-build V1 V4 V5}
ORIGPATH=$PATH
if [ "$TC" = intel ]; then
    EXT=.exe
    IMPI="/c/Program Files (x86)/Intel/oneAPI/mpi/latest"
    export PATH="/c/Program Files (x86)/Intel/oneAPI/compiler/latest/bin:$IMPI/bin:$IMPI/opt/mpi/libfabric/bin:$PATH"
else
    EXT=
fi
W=$ROOT/$TC/sph; mkdir -p "$W"; R=$ROOT/$TC/results_sph.tsv
[ -f "$R" ] || printf 'status\tstage\ttest\tnote\n' > "$R"
has() { case " $STAGES " in *" $1 "*) return 0 ;; esac; return 1; }
rec() {
    printf '%s\t%s\t%s\t%s\n' "$1" "$2" "$3" "$4" >> "$R"
    printf '%-5s %-6s %-28s %s\n' "$1" "$2" "$3" "$4"
}
exe() { echo "$ROOT/$1/$TC-sph${2:+-$2}/Mod3DMT_SP2_SPH$EXT"; }   # exe <tree> [mpi]
run() {  # run <dir> <log name> <cmd...>
    local dir=$1 n=$2 k rc; shift 2
    for k in 0 1 2 3; do
        rc=0; ( cd "$dir" && "$@" > "$n.log" 2>&1 ) || rc=$?
        grep -q "unable to allocate shared memory" "$dir/$n.log" || return $rc
        sleep $((5 + 5 * k))
    done
    return $rc
}
cmpdat() { "$PY" "$T/compare_dat.py" "$1" "$2" --tol "$3" > "$1.cmp" 2>&1; }
maxrel() { grep -E "GATE|max" "$1.cmp" | tail -1 | tr -s ' \t' ' ' | cut -c1-120; }
iters() {  # the iteration count of every solve, in order; under MPI the workers take the
           # solves as they come free, so the counts are sorted (the multiset is compared)
    local c
    c=$(grep 'finished solving:' "$1" | awk '{for (i = 1; i < NF; i++) if ($i == "solving:") print $(i+1)}')
    if grep -q '^node\[' "$1"; then c=$(echo "$c" | sort -n); fi
    echo $c
}
logjoin() { sed ':a;N;$!ba;s/\n //g' "$1"; }   # ifx wraps list-directed output

t0=$(date +%s)
echo "##### validate_isign_sph ($TC): plus $PLUS, ref $REF"

# ---------------------------------------------------------------- the minus source
MINUS=$ROOT/src-minus
if has build && [ "${SKIP_BUILD:-0}" != 1 ] && [ ! -f "$MINUS/f90/UTILS/math_constants.f90" ]; then
    mkdir -p "$MINUS"
    ( cd "$PLUS" && tar --exclude='./build-*' --exclude=./.git -cf - . ) | tar -x -C "$MINUS"
    sed -i 's/^\( *integer, parameter *:: *ISIGN *= *\)+1/\1-1/' "$MINUS/f90/UTILS/math_constants.f90"
fi
if has build; then
    if grep -q 'ISIGN *= *-1' "$MINUS/f90/UTILS/math_constants.f90" 2>/dev/null; then rec PASS build "minus source" "ISIGN = -1 ($MINUS)"
    else rec FAIL build "minus source" "no ISIGN = -1 source at $MINUS"; exit 1; fi
fi

# ---------------------------------------------------------------- builds
if has build && [ "${SKIP_BUILD:-0}" != 1 ]; then
    echo "##### builds"
    bld() {  # bld <tree> <src> <cfg>
        local tree=$1 src=$2 cfg=$3 x
        case $cfg in sph) x=$(exe $tree) ;; sph-mpi) x=$(exe $tree mpi) ;; esac
        rm -f "$x"
        if [ "$TC" = gnu ]; then
            FORM=SP2 bash "$T/build_gnu.sh" "$src" "$ROOT/$tree" $cfg > "$W/build_${tree}_$cfg.log" 2>&1
        else
            local bat="$W/b_${tree}_$cfg.bat"
            { printf '@echo off\r\n'
              printf 'call "C:\\Program Files\\Microsoft Visual Studio\\2022\\Community\\VC\\Auxiliary\\Build\\vcvars64.bat" >nul\r\n'
              printf 'call "C:\\Program Files (x86)\\Intel\\oneAPI\\compiler\\latest\\env\\vars.bat" intel64 >nul\r\n'
              printf 'call "C:\\Program Files (x86)\\Intel\\oneAPI\\mpi\\latest\\env\\vars.bat" >nul\r\n'
            } > "$bat"
            printf 'set "FORM=SP2"\r\ncall "%s" "%s" "%s" %s\r\n' \
                "$(cygpath -w "$T/build_intel.bat")" "$(cygpath -w "$src")" "$(cygpath -w "$ROOT/$tree")" "$cfg" >> "$bat"
            ( cd "$W" && PATH="$ORIGPATH" cmd //c ".\\$(basename "$bat")" ) > "$W/build_${tree}_$cfg.log" 2>&1
        fi
        if [ -f "$x" ]; then rec PASS build "$tree SP2 $cfg" "$(basename "$x")"
        else rec FAIL build "$tree SP2 $cfg" "no executable (see $W/build_${tree}_$cfg.log)"; fi
    }
    for tree in ${TREES:-plus minus ref}; do
        case $tree in plus) src=$PLUS ;; minus) src=$MINUS ;; ref) src=$REF ;; esac
        for cfg in sph sph-mpi; do bld $tree "$src" $cfg; done
    done
fi

# ---------------------------------------------------------------- inputs
I=$W/in; mkdir -p "$I"
nlw() { local f=$1; shift; printf '%s\n' "$@" > "$I/$f"; }
nlw nl_s1.nl   "&primary1d" "  primary_output = 'modem'" "/"
nlw nl_s2.nl   "&primary1d" "  primary_solver = 'S2'" "  primary_output = 'modem'" "/"
nlw nl_tide.nl "&forward_tide" "  SFF = .true." "  primary_model = 'average'" "  primary_field = 'compute'" \
               "  primary_source_file = 'tide_source_1mode.prm'" "/" "&primary1d" "  primary_output = 'modem'" "/"
CYL_U=$TESTDATA/CylinderModel+QuarterSpace+Spherical.rho; HS_E=$TESTDATA/E/Halfspace+Spherical_E.rho
CASES="s1 s1_mpi s2 off hs_E tide"
case_in() {  # case_in <case> <dir>: model, template, namelist, extra files
    local c=$1 d=$2
    cp "$D/sff_test.fwd" "$d/fwd.ctrl"
    case $c in
        s1|s1_mpi) cp "$CYL_U" "$d/model.rho"; cp "$D/cyl_sph_3per.dat" "$d/template.dat"; cp "$I/nl_s1.nl" "$d/namelist.modem.nl" ;;
        nest*) cp "$CYL_U" "$d/model.rho"; cp "$D/cyl_sph_3per.dat" "$d/template.dat" ;;
        s2)   cp "$CYL_U" "$d/model.rho"; cp "$D/cyl_sph_3per.dat" "$d/template.dat"; cp "$I/nl_s2.nl" "$d/namelist.modem.nl" ;;
        off)  cp "$CYL_U" "$d/model.rho"; cp "$D/cyl_sph_3per.dat" "$d/template.dat"; cp "$D/sff_off.nl" "$d/namelist.modem.nl" ;;
        hs_E) cp "$HS_E" "$d/model.rho"; cp "$D/cyl_sph_3per_E.dat" "$d/template.dat" ;;
        tide) cp "$CYL_U" "$d/model.rho"; cp "$D/cyl_sph_tide.dat" "$d/template.dat"; cp "$I/nl_tide.nl" "$d/namelist.modem.nl"
              cp "$D/tide_source_1mode.prm" "$d/" ;;
    esac
}
fwd() {  # fwd <tree> <case> [nested.esoln]: run in $W/F/<tree>/<case>
    local tree=$1 c=$2 d=$W/F/$1/$2 L
    rm -rf "$d"; mkdir -p "$d"; case_in $c "$d"
    [ -n "${3:-}" ] && cp "$3" "$d/nested.esoln"
    case $c in
        *_mpi) if [ "$TC" = intel ]; then L=(mpiexec -n "$NP" -localonly "$(exe $tree mpi)")
               else L=(mpirun --oversubscribe -np "$NP" "$(exe $tree mpi)"); fi ;;
        *) L=("$(exe $tree)") ;;
    esac
    run "$d" run "${L[@]}" -F model.rho template.dat out.dat out.esoln fwd.ctrl
}

NEED=""; has V1 && NEED="minus ref"; { has V4 || has V5; } && NEED="plus minus $NEED"
NEED=$(echo $NEED | tr ' ' '\n' | sort -u | tr '\n' ' ')
if [ -n "$NEED" ]; then
    echo "##### -F runs: $NEED"
    for tree in $NEED; do
        for c in $CASES; do fwd $tree $c & done
        wait
        fwd $tree nest "$W/F/$tree/s1/out.esoln" &
    done
    wait
fi
ALL="$CASES nest"

# ---------------------------------------------------------------- V1
if has V1; then
    echo "##### V1: minus (ISIGN = -1) vs ref, byte-identical"
    for c in $ALL; do
        a=$W/F/minus/$c; b=$W/F/ref/$c
        if [ ! -s "$a/out.dat" ] || [ ! -s "$b/out.dat" ]; then rec FAIL V1 "sph $c" "a run failed ($a/run.log, $b/run.log)"; continue; fi
        if cmp -s "$a/out.dat" "$b/out.dat" && cmp -s "$a/out.esoln" "$b/out.esoln"; then rec PASS V1 "sph $c" "data and .esoln byte-identical"
        else cmpdat "$a/out.dat" "$b/out.dat" 1e-6; rec FAIL V1 "sph $c" "not byte-identical: $(maxrel "$a/out.dat")"; fi
    done
fi

# ---------------------------------------------------------------- V4
if has V4; then
    echo "##### V4: plus (ISIGN = +1) vs minus"
    for c in $ALL; do
        a=$W/F/plus/$c; b=$W/F/minus/$c
        if [ ! -s "$a/out.dat" ] || [ ! -s "$b/out.dat" ]; then rec FAIL V4 "sph $c" "a run failed ($a/run.log, $b/run.log)"; continue; fi
        if cmpdat "$a/out.dat" "$b/out.dat" 1e-10; then rec PASS V4 "sph $c data" "$(maxrel "$a/out.dat")"
        else rec FAIL V4 "sph $c data" "$(maxrel "$a/out.dat")"; fi
        ia=$(iters "$a/run.log"); ib=$(iters "$b/run.log")
        if [ "$ia" = "$ib" ]; then rec PASS V4 "sph $c iters" "$ia"
        else rec FAIL V4 "sph $c iters" "plus: $ia| minus: $ib"; fi
        for e in out.esoln $(cd "$b" && ls Primary1D*.esoln 2>/dev/null); do
            if [ ! -f "$a/$e" ]; then rec FAIL V4 "sph $c $e" "missing in plus"; continue; fi
            n=$("$PY" "$T/unit/esoln_blocks.py" close "$a/$e" "$b/$e" 1e-12 "$c $e" --conj)
            case $n in PASS*) rec PASS V4 "sph $c $e" "${n#*: }" ;; *) rec FAIL V4 "sph $c $e" "${n#*: }" ;; esac
        done
    done
fi

# ---------------------------------------------------------------- V5 (P5)
if has V5; then
    echo "##### V5: the .esoln time-convention tag (P5)"
    for pair in "plus minus" "minus plus"; do
        set -- $pair
        if fwd $1 nest_x "$W/F/$2/s1/out.esoln"; then rec FAIL V5 "$1 nested in $2" "ran, but should stop"
        elif logjoin "$W/F/$1/nest_x/run.log" | grep -q "time convention (ISIGN)"; then rec PASS V5 "$1 nested in $2" "stops: time convention (ISIGN) differs"
        else rec FAIL V5 "$1 nested in $2" "stopped without the message ($W/F/$1/nest_x/run.log)"; fi
    done
    tp=$("$PY" "$T/unit/esoln_blocks.py" tag "$W/F/plus/s1/out.esoln"); tm=$("$PY" "$T/unit/esoln_blocks.py" tag "$W/F/minus/s1/out.esoln")
    case $tp in *+1) rec PASS V5 "plus tag" "'$tp'" ;; *) rec FAIL V5 "plus tag" "'$tp' (no +1)" ;; esac
    case $tm in *+1) rec FAIL V5 "minus tag" "'$tm' (+1)" ;; *) rec PASS V5 "minus tag" "'$tm'" ;; esac
fi

npass=$(grep -c '^PASS' "$R"); nfail=$(grep -c '^FAIL' "$R")
echo
echo "validate_isign_sph ($TC): $npass PASS, $nfail FAIL in $(( ($(date +%s) - t0) / 60 )) min; $R"
[ "$nfail" = 0 ]
