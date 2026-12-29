#!/bin/bash
# Validation of the upstream branch develop-fixes (upstream develop + the bug fixes #1-#15 and
# the -A symmetry tests under MPI) against unmodified develop, with one toolchain, Cartesian.
#
#   validate_develop.sh <gnu|intel> <fixed source> <pristine source> <root>
#     gnu: from WSL (gfortran + OpenMPI); intel: from Git Bash (ifx + Intel MPI)
#   SKIP_BUILD=1 reuses the builds; NP (default 3) MPI ranks; STAGES (default
#   "build regress nest nml M S mix adj"), a subset to run.
#
# Builds (testing/SFF/build_gnu.sh, build_intel.bat):
#   <root>/{fixed,pristine}/<tc>-[mf-|sp-]cart[-mpi]  MF, SP, SP2, serial and MPI
#   <root>/fixed/<tc>-sph                              spherical SP2, compile check only
# Stages (inputs: the Cartesian cylinder and halfspace of debug-serial/CylinderModel):
#   regress  -F, fixed vs pristine, MF/SP/SP2 x serial/MPI: byte-identical data and .esoln for
#            the LOGE models; the LOG10 copy of the cylinder within 1e-6 (#4 changes it by ~1e-8)
#            and the LOG10 copy vs the LOGE model within 1e-6; MPI vs serial
#   nest     #1, #2: the cylinder nested in its own E solution reproduces it (off-diagonal Z
#            <= 1e-3), SP2 and MF, serial and MPI (pristine: crashes)
#   nml      #6, #7, #9: the -N template runs unchanged and gives the data of a run without it
#   M        #10: MPI -M equals serial (pristine: J m ~ 0)
#   S        #13: -S runs to the end (pristine ifx: crashes at the cleanup); MPI -S = serial
#   mix      #8: MT + TIDE data: the TIDE field without a .source file is zero, the MT data
#            equal the MT-only run
#   adj      testing/SFF/unit/run_adjoint_matrix.sh, CONFIGS=cart:cart, FORMS="SP2 SP MF" on
#            the fixed builds (-A J, Q, L, P, S, -g; serial, MPI, MPI vs serial: #10, #11, #12,
#            #14 and the MPI -A commits); and the pristine serial -A J for MF and SP2 (#14)
# Results: <root>/<tc>/results.tsv (status, stage, test, note); the pristine behaviour is
# recorded as INFO; exit 1 if any FAIL.
set -u
TC=$1; FIX=$(cd "$2" && pwd); PRI=$(cd "$3" && pwd); mkdir -p "$4"; ROOT=$(cd "$4" && pwd)
HERE=$(cd "$(dirname "$0")" && pwd)
T=$(cd "$HERE/../SFF" && pwd); REPO=$(cd "$HERE/../.." && pwd)
TESTDATA=${TESTDATA:-$REPO/debug-serial/CylinderModel}
D=$T/data
PY=${PY:-$(command -v python3 || command -v python)}
NP=${NP:-3}
STAGES=${STAGES:-build regress nest nml M S mix adj}
FORMS="SP2 SP MF"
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
    printf '%-5s %-8s %-28s %s\n' "$1" "$2" "$3" "$4"
}
exe() {  # exe <fixed|pristine> <form> <cart|sph> [mpi]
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
cmpdat() {  # cmpdat <a.dat> <b.dat> <tol> [compare_dat args]: 0 if within tol; prints the max line
    local a=$1 b=$2 tol=$3; shift 3
    "$PY" "$T/compare_dat.py" "$a" "$b" --tol "$tol" "$@" > "$a.cmp" 2>&1
}
maxrel() { grep -E "GATE|max" "$1.cmp" | tail -1 | tr -s ' \t' ' ' | cut -c1-120; }

t0=$(date +%s)
echo "##### validate_develop ($TC): fixed $FIX, pristine $PRI ($(git -C "$FIX" log --oneline -1 | cut -c1-60); $(git -C "$PRI" log --oneline -1 | cut -c1-60))"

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
            # the MSVC and oneAPI environments explicitly: build_intel.bat skips them when ifx and
            # a `link` (Git's) are already on PATH, as they are when called from this script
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
    for tree in fixed pristine; do
        src=$FIX; [ $tree = pristine ] && src=$PRI
        for f in $FORMS; do for cfg in cart cart-mpi; do bld $tree "$src" $f $cfg; done; done
    done
    bld fixed "$FIX" SP2 sph
fi

# ---------------------------------------------------------------- inputs
mkdir -p "$W/in"; cd "$W/in"
cp "$TESTDATA/CylinderModel+QuarterSpace.rho" cyl.rho
cp "$TESTDATA/Halfspace.rho" hs.rho
"$PY" "$T/unit/convert_rho_type.py" cyl.rho cyl10.rho LOG10
cp "$D/cyl_cart_3per.dat" tmpl.dat
cp "$D/sff_test.fwd" fwd.ctrl
"$PY" "$T/make_reduced_template.py" tmpl.dat red.dat --periods 0,2 --stride 16 > /dev/null
"$PY" "$T/unit/make_dmodel.py" cyl.rho dm.rho 0.1 > /dev/null
# MT + one TIDE transmitter (no .source file) at two of the template's sites
{ cat tmpl.dat
  printf '%s\n' "# one TIDE transmitter" "# TxID Period(s) Amplitude Code GG_Lat GG_Lon X Y Z Component Real Imag Error" \
    "+ TIDE" "> Ex_Field" "> exp(+i\\omega t)" "> [V/m]" "> 0.00" "> 45.000 -90.000" "> 1 2"
  grep ' 001-001 .* ZXY' tmpl.dat | head -1 | awk '{printf "M2 %s 1.0 %s %s %s %s %s %s Ex_Field 0.000000E+00 0.000000E+00 1.000000E+05\n",$1,$2,$3,$4,$5,$6,$7}'
  grep ' 021-031 .* ZXY' tmpl.dat | head -1 | awk '{printf "M2 %s 1.0 %s %s %s %s %s %s Ex_Field 0.000000E+00 0.000000E+00 1.000000E+05\n",$1,$2,$3,$4,$5,$6,$7}'
} > mix.dat
cd "$W"

# ---------------------------------------------------------------- regress
if has regress; then
    echo "##### regress: -F fixed vs pristine"
    for f in $FORMS; do
        for mode in ser mpi; do
            for tree in fixed pristine; do
                launch $tree $f $mode
                for m in hs cyl cyl10; do
                    Wd=$W/regress/$tree/$f-$mode/$m; newdir "$Wd"
                    run "$Wd" run "${L[@]}" -F $m.rho tmpl.dat out.dat out.esoln fwd.ctrl &
                done
            done
            wait
            for m in hs cyl cyl10; do
                a=$W/regress/fixed/$f-$mode/$m; b=$W/regress/pristine/$f-$mode/$m
                if [ ! -s "$a/out.dat" ]; then rec FAIL regress "$f $mode $m" "fixed run failed ($a/run.log)"; continue; fi
                if [ ! -s "$b/out.dat" ]; then rec FAIL regress "$f $mode $m" "pristine run failed ($b/run.log)"; continue; fi
                if [ $m = cyl10 ]; then
                    # #4: the gate is the LOG10 copy against the LOGE model (the fixed code: the same
                    # data); fixed vs pristine differs by the solver tolerance (the 1e-8 model error
                    # changes the iterations), informational
                    cmpdat "$a/out.dat" "$b/out.dat" 1e-6
                    rec INFO regress "$f $mode $m" "fixed vs pristine (#4): $(maxrel "$a/out.dat")"
                    cmpdat "$b/out.dat" "$W/regress/pristine/$f-$mode/cyl/out.dat" 1e-10
                    rec INFO regress "$f $mode pristine_cyl10_vs_loge" "$(maxrel "$b/out.dat")"
                    if cmpdat "$a/out.dat" "$W/regress/fixed/$f-$mode/cyl/out.dat" 1e-10; then rec PASS regress "$f $mode cyl10_vs_loge" "within 1e-10: $(maxrel "$a/out.dat")"
                    else rec FAIL regress "$f $mode cyl10_vs_loge" "$(maxrel "$a/out.dat")"; fi
                else
                    local_note="$(grep -c . "$a/out.dat") lines"
                    if cmp -s "$a/out.dat" "$b/out.dat" && cmp -s "$a/out.esoln" "$b/out.esoln"; then
                        rec PASS regress "$f $mode $m" "data and .esoln byte-identical ($local_note)"
                    else
                        cmpdat "$a/out.dat" "$b/out.dat" 1e-6; rec FAIL regress "$f $mode $m" "not byte-identical: $(maxrel "$a/out.dat")"
                    fi
                fi
            done
        done
        for m in hs cyl; do
            a=$W/regress/fixed/$f-mpi/$m/out.dat; b=$W/regress/fixed/$f-ser/$m/out.dat
            [ -s "$a" ] && [ -s "$b" ] || continue
            if cmp -s "$a" "$b"; then rec PASS regress "$f mpi_vs_ser $m" "byte-identical"
            elif cmpdat "$a" "$b" 1e-6; then rec PASS regress "$f mpi_vs_ser $m" "within 1e-6: $(maxrel "$a")"
            else rec FAIL regress "$f mpi_vs_ser $m" "$(maxrel "$a")"; fi
        done
    done
fi

# ---------------------------------------------------------------- nest (#1, #2)
if has nest; then
    echo "##### nest: #1, #2"
    for f in SP2 MF; do
        base=$W/regress/fixed/$f-ser/cyl
        [ -s "$base/out.esoln" ] || { rec FAIL nest "$f" "no base solution ($base; run the regress stage)"; continue; }
        for mode in ser mpi; do
            for tree in fixed pristine; do
                launch $tree $f $mode
                Wd=$W/nest/$tree/$f-$mode; newdir "$Wd"; cp "$base/out.esoln" "$Wd/nested.esoln"
                run "$Wd" run "${L[@]}" -F cyl.rho tmpl.dat out.dat out.esoln fwd.ctrl &
            done
        done
        wait
        for mode in ser mpi; do
            a=$W/nest/fixed/$f-$mode; b=$W/nest/pristine/$f-$mode
            if [ -s "$a/out.dat" ] && cmpdat "$a/out.dat" "$base/out.dat" 1e-3 --comps ZXY,ZYX; then
                rec PASS nest "$f $mode" "nested = base: $(maxrel "$a/out.dat")"
            else rec FAIL nest "$f $mode" "$( [ -s "$a/out.dat" ] && maxrel "$a/out.dat" || echo "run failed ($a/run.log)")"; fi
            if [ -s "$b/out.dat" ]; then cmpdat "$b/out.dat" "$base/out.dat" 1e-3 --comps ZXY,ZYX
                rec INFO nest "pristine $f $mode" "ran: $(maxrel "$b/out.dat")"
            else rec INFO nest "pristine $f $mode" "failed (expected: #2): $(grep -iE -m1 'segmentation|error|sigsegv|forrtl' "$b/run.log" | cut -c1-80)"; fi
        done
    done
fi

# ---------------------------------------------------------------- nml (#6, #7, #9)
if has nml; then
    echo "##### nml: #6, #7, #9"
    for tree in fixed pristine; do
        launch $tree SP2 ser
        Wd=$W/nml/$tree; newdir "$Wd"
        run "$Wd" gen "${L[@]}" -N
        Wr=$W/nml/$tree-ref; newdir "$Wr"
        run "$Wr" run "${L[@]}" -F cyl.rho red.dat out.dat out.esoln fwd.ctrl &
        if [ -s "$Wd/namelist.modem.nl" ]; then run "$Wd" run "${L[@]}" -F cyl.rho red.dat out.dat out.esoln fwd.ctrl & fi
        wait
        st=FAIL; [ $tree = pristine ] && st=INFO
        if [ ! -s "$Wd/namelist.modem.nl" ]; then rec $st nml "$tree -N" "no namelist written ($Wd/gen.log)"
        elif [ -s "$Wd/out.dat" ] && cmp -s "$Wd/out.dat" "$Wr/out.dat"; then
            io=$(grep -c "'&io' was read\|&io' was read\|section '&io'" "$Wd/run.log")
            fw=$(grep -c "&forward' was read" "$Wd/run.log")
            [ $tree = fixed ] && st=PASS
            rec $st nml "$tree -N" "the template runs; data identical to no namelist; &io messages $io, &forward messages $fw"
        else
            rec $st nml "$tree -N" "the template does not run: $(grep -iE -m1 'cannot match|too many|error' "$Wd/run.log" | cut -c1-90)"
        fi
    done
fi

# ---------------------------------------------------------------- M (#10)
if has M; then
    echo "##### M: #10"
    for f in $FORMS; do
        for tree in fixed pristine; do for mode in ser mpi; do
            launch $tree $f $mode; Wd=$W/M/$tree/$f-$mode; newdir "$Wd"
            run "$Wd" run "${L[@]}" -M cyl.rho dm.rho red.dat jm.dat fwd.ctrl &
        done; done
        wait
        for tree in fixed pristine; do
            a=$W/M/$tree/$f-mpi/jm.dat; b=$W/M/$tree/$f-ser/jm.dat
            st=FAIL; [ $tree = pristine ] && st=INFO
            if [ -s "$a" ] && [ -s "$b" ] && cmpdat "$a" "$b" 1e-5; then
                [ $tree = fixed ] && st=PASS; rec $st M "$tree $f mpi_vs_ser" "$(maxrel "$a")"
            else rec $st M "$tree $f mpi_vs_ser" "$( [ -s "$a" ] && [ -s "$b" ] && maxrel "$a" || echo "a run failed")"; fi
        done
    done
fi

# ---------------------------------------------------------------- S (#13)
if has S; then
    echo "##### S: #13"
    for f in SP2 MF; do
        for tree in fixed pristine; do for mode in ser mpi; do
            launch $tree $f $mode; Wd=$W/S/$tree/$f-$mode; newdir "$Wd"
            run "$Wd" run "${L[@]}" -S cyl.rho dm.rho red.dat sd.dat fwd.ctrl &
        done; done
        wait
        for tree in fixed pristine; do for mode in ser mpi; do
            Wd=$W/S/$tree/$f-$mode; rc=0
            grep -qiE "forrtl|segmentation|sigsegv|access violation|subscript|backtrace" "$Wd/run.log" && rc=1
            [ -s "$Wd/sd.dat" ] || rc=1
            st=FAIL; [ $tree = pristine ] && st=INFO
            if [ $rc = 0 ]; then [ $tree = fixed ] && st=PASS; rec $st S "$tree $f $mode" "ran to the end"
            else rec $st S "$tree $f $mode" "crashed or no output: $(grep -iE -m1 'forrtl|segmentation|sigsegv|access violation|subscript' "$Wd/run.log" | cut -c1-80)"; fi
        done; done
        a=$W/S/fixed/$f-mpi/sd.dat; b=$W/S/fixed/$f-ser/sd.dat
        if [ -s "$a" ] && [ -s "$b" ] && cmpdat "$a" "$b" 1e-5; then rec PASS S "fixed $f mpi_vs_ser" "$(maxrel "$a")"
        else rec FAIL S "fixed $f mpi_vs_ser" "$( [ -s "$a" ] && [ -s "$b" ] && maxrel "$a" || echo "a run failed")"; fi
    done
fi

# ---------------------------------------------------------------- mix (#8)
if has mix; then
    echo "##### mix: #8"
    for tree in fixed pristine; do for mode in ser mpi; do
        launch $tree SP2 $mode; Wd=$W/mix/$tree/$mode; newdir "$Wd"
        run "$Wd" run "${L[@]}" -F cyl.rho mix.dat out.dat out.esoln fwd.ctrl &
    done; done
    wait
    for tree in fixed pristine; do for mode in ser mpi; do
        Wd=$W/mix/$tree/$mode; ref=$W/regress/$tree/SP2-$mode/cyl/out.dat
        st=FAIL; [ $tree = pristine ] && st=INFO
        if [ ! -s "$Wd/out.dat" ]; then rec $st mix "$tree $mode" "run failed ($Wd/run.log)"; continue; fi
        res=$("$PY" - "$Wd/out.dat" "$ref" <<'EOF'
import sys
mix = open(sys.argv[1]).read().split('\n'); ref = open(sys.argv[2]).read().split('\n')
z = lambda L: [l for l in L if l[:1] not in '#+>' and ' Z' in l]
ex = [l.split() for l in mix if 'Ex_Field' in l and l[:1] not in '#+>']
amax = max(abs(complex(float(r[-3]), float(r[-2]))) for r in ex) if ex else -1
print(('ok' if z(mix) == z(ref) else 'MT data differ from the MT-only run'), len(ex), '%.3e' % amax)
EOF
)
        set -- $res
        if [ "$1" = ok ] && [ "$2" = 2 ] && [ "$3" = 0.000e+00 ]; then [ $tree = fixed ] && st=PASS
            rec $st mix "$tree $mode" "TIDE field zero; MT data = MT-only run"
        else rec $st mix "$tree $mode" "$res (MT match, n TIDE data, max |TIDE|)"; fi
    done; done
fi

# ---------------------------------------------------------------- adj
if has adj; then
    echo "##### adj: run_adjoint_matrix (fixed builds, Cartesian)"
    A=$ROOT/fixed/adjmat; [ "$TC" = intel ] && A=$ROOT/fixed/adjmat-intel
    TC=$TC CONFIGS=cart:cart FORMS="$FORMS" NP=$NP TESTDATA=$TESTDATA bash "$T/unit/run_adjoint_matrix.sh" "$ROOT/fixed" > "$W/adjmat.log" 2>&1
    if [ -f "$A/results.tsv" ]; then
        np=$(cut -f6 "$A/results.tsv" | grep -c '^PASS'); nf=$(cut -f6 "$A/results.tsv" | grep -c '^FAIL'); ni=$(cut -f6 "$A/results.tsv" | grep -c '^INFO')
        st=PASS; [ "$nf" -gt 0 ] && st=FAIL
        rec $st adj matrix "$np PASS, $ni INFO, $nf FAIL ($A/results.tsv)"
        jl=$(awk -F'\t' '$5=="J" && $4!="mpi_vs_ser" {printf "%s %s %s; ", $2, $4, $9}' "$A/results.tsv")
        rec INFO adj "fixed -A J rel" "$jl"
        echo "##### adj: pristine serial -A J (MF, SP2), the same inputs"
        for f in MF SP2; do
            Wd=$W/adjJ/pristine/$f; newdir "$Wd"
            cp "$A/in/syn_cart.dat" "$A/in/dm_cyl_cart.rho" "$Wd/"
            run "$Wd" J "$(exe pristine $f cart)" -A J cyl.rho dm_cyl_cart.rho syn_cart.dat jtd.rho jm.dat fwd.ctrl &
        done
        wait
        for f in MF SP2; do
            rec INFO adj "pristine $f -A J" "$("$PY" "$T/unit/adj_parse.py" J "$W/adjJ/pristine/$f/J.log" 1e-3 | tr '\t' ' ')"
        done
    else rec FAIL adj matrix "no results ($W/adjmat.log)"; fi
fi

echo
NF=$(cut -f1 "$R" | grep -c '^FAIL'); NPASS=$(cut -f1 "$R" | grep -c '^PASS')
echo "validate_develop ($TC): $NPASS PASS, $NF FAIL in $(( ($(date +%s) - t0) / 60 )) min; $R"
[ "$NF" -eq 0 ]
