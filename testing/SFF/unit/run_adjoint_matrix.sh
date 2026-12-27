#!/bin/bash
# The adjoint symmetry tests (-A J, Q, L, P, S) and the gradient test (-g) over the build matrix:
# the forward formulations (MF = classic matrix-free, SP, SP2) x Cartesian and spherical
# coordinates (spherical with the default SFF and with SFF = .false.) x serial and MPI.
#   run_adjoint_matrix.sh <buildroot>            (gnu + OpenMPI, WSL)
#   TC=intel run_adjoint_matrix.sh <buildroot>   (ifx + Intel MPI, Git Bash)
#   FORMS="SP2 SP MF" (default) and NP=3 (default) choose the formulations and the MPI ranks.
# Builds: <buildroot>/<tc>-[mf-|sp-]<cart|sph>[-mpi] (testing/SFF/build_gnu.sh and
# build_intel.bat with FORM=MF|SP|SP2). The cylinder model and the reduced data (2 periods,
# 11 sites), as in Step 6. Per configuration:
#   prep (serial)      -F, then a random field e (-A e) and a random forcing b (-b, then -A b),
#                      shared by the serial and MPI runs
#   -A J  model dm     d^T J m = m^T J^T d                          (tol 1e-3: two solves at 1e-7)
#   -A Q  model dm     d^T Q m = m^T Q^T d (zero for these data)    (tol 1e-8)
#   -A L  model e      d^T L e = e^T L^T d, real parts              (tol 1e-8: no solve)
#   -A P  model dm e   e^T P m = m^T P^T e                          (tol 1e-8: no solve)
#   -A S  model b      b^T S^{-1} b = b^T S^{-T} b                  (tol 1e-6)
#   (-A L and -A P read e as a field file, which makes the run take its boundary conditions
#    from it: their background solve uses the legacy BCs of e, not the SFF. -A S and -b
#    likewise run without the SFF default.)
#   -g    halfspace    f(m0+dm) - f(m0) = df/dm dm, dm = 0.01, solver tolerance 1e-10 (tol 1e-3);
#                      and at the default 1e-7 (informational: a known bias of a few %)
#   MPI vs serial: the same numbers within 1e-8 (-g at 1e-10: 1e-6)
# MF with spherical coordinates is refused (it does not work yet): that is checked instead.
# MF -A J fails on the Cartesian cylinder (0.3 %, also at 1e-10 and on main): recorded as
# KNOWN, not counted as a failure; any other MF J outcome is gated as usual.
# Results: <buildroot>/adjmat[-intel]/results.tsv, one line per test.
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
T=$(cd "$HERE/.." && pwd)                    # testing/SFF
REPO=$(cd "$T/../.." && pwd)
B=$(cd "$1" && pwd)
TESTDATA=${TESTDATA:-$REPO/debug-serial/CylinderModel}
TC=${TC:-gnu}
FORMS=${FORMS:-SP2 SP MF}
NP=${NP:-3}
if [ "$TC" = intel ]; then
    S=$B/adjmat-intel; EXT=.exe
    IMPI="/c/Program Files (x86)/Intel/oneAPI/mpi/latest"
    export PATH="/c/Program Files (x86)/Intel/oneAPI/compiler/latest/bin:$IMPI/bin:$IMPI/opt/mpi/libfabric/bin:$PATH"
else
    S=$B/adjmat; EXT=
fi
mkdir -p "$S"; cd "$S"
D=$T/data
PY=$(command -v python3 || command -v python)
AP="$HERE/adj_parse.py"
R=$S/results.tsv
printf 'toolchain\tform\tconfig\tmode\ttest\tstatus\tvalue1\tvalue2\trel\tnote\n' > "$R"
mpi() {  # mpi <np> <exe> <args...>
    local np=$1; shift
    if [ "$TC" = intel ]; then mpiexec -n "$np" -localonly "$@"
    else mpirun --oversubscribe -np "$np" "$@"; fi
}
exe() {  # exe <form> <cart|sph> [mpi]: the executable path
    local f=$1 c=$2 tag=""
    [ "$f" != SP2 ] && tag="$(echo "$f" | tr A-Z a-z)-"
    local name=Mod3DMT_$f; [ "$c" = sph ] && name=${name}_SPH
    echo "$B/$TC-$tag$c${3:+-$3}/$name$EXT"
}
st() { printf '%s				%s' "$1" "$2"; }   # st <status> <note>: a result line without numbers
record() {  # record <form> <config> <mode> <test> <parser output line>
    local line=$5
    # MF's J and J^T disagree by 0.3 % on the Cartesian cylinder, at any solver tolerance,
    # and identically on main: a known upstream issue (docs/adjoint_gradient_test_report.md)
    if [ "$1 $4" = "MF J" ] && [ "$3" != mpi_vs_ser ] && [ "$(cut -f1 <<< "$line")" = FAIL ]; then
        line="KNOWN${line#FAIL} (MF Jmult: inherited from main, see the report)"
    fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$TC" "$1" "$2" "$3" "$4" "$line" >> "$R"
    printf '%-4s %-4s %-8s %-6s %-12s %s\n' "$(cut -f1 <<< "$line")" "$1" "$2" "$3" "$4" "$(cut -f2- <<< "$line" | tr '\t' ' ')"
}

echo "##### inputs"
mkdir -p in; cd in
cp "$TESTDATA/CylinderModel+QuarterSpace+Spherical.rho" cyl_sph.rho
cp "$TESTDATA/Halfspace+Spherical.rho" hs_sph.rho
cp "$TESTDATA/CylinderModel+QuarterSpace.rho" cyl_cart.rho
cp "$TESTDATA/Halfspace.rho" hs_cart.rho
cp "$D/sff_test.fwd" fwd.ctrl
sed 's/^\(Misfit tolerance for EM forward solver *:\).*/\1 1.0e-10/; s/^\(Misfit tolerance for EM adjoint solver *:\).*/\1 1.0e-10/' \
    fwd.ctrl > fwd_tight.ctrl
[ "$(grep -c ' 1.0e-10$' fwd_tight.ctrl)" = 2 ] || { echo "fwd_tight.ctrl: tolerances not set"; exit 1; }
cp "$D/sff_off.nl" off.nl
"$PY" "$T/make_reduced_template.py" "$D/cyl_sph_3per.dat" red_sph.dat --periods 0,2 --stride 16
"$PY" "$T/make_reduced_template.py" "$D/cyl_cart_3per.dat" red_cart.dat --periods 0,2 --stride 16
for c in sph cart; do
    "$PY" "$HERE/make_dmodel.py" cyl_$c.rho dm_cyl_$c.rho 0.1
    "$PY" "$HERE/make_dmodel.py" hs_$c.rho dm001_$c.rho 0.01
done
cd "$S"
# synthetic data (2 % errors and noise), from the SP2 serial forward on each cylinder
for c in sph cart; do
    W=$S/syn_$c; rm -rf "$W"; mkdir -p "$W"; cp in/* "$W/"
    ( cd "$W" && "$(exe SP2 $c)" -F cyl_$c.rho red_$c.dat pred.dat pred.esoln fwd.ctrl > run.log 2>&1 ) \
        || { echo "syn_$c: the forward run FAILED (see $W/run.log)"; exit 1; }
    "$PY" "$HERE/make_synthetic.py" "$W/pred.dat" in/syn_$c.dat --error 0.02 --noise
done

job() {  # job <dir> <launcher...>: in <dir>, logs to <name>.log, returns the exit status
    local W=$1 n=$2 k rc; shift 2
    # Intel MPI on Windows: with several MPI jobs at once, MPI_Init can fail to allocate its
    # shared memory; the run never started, so it is retried (up to 3 more times)
    for k in 0 1 2 3; do
        rc=0; ( cd "$W" && "$@" > "$n.log" 2>&1 ) || rc=$?
        grep -q "unable to allocate shared memory" "$W/$n.log" || return $rc
        echo "  ($W/$n: MPI_Init could not allocate shared memory; retrying)" >&2
        sleep $((5 + 5 * k))
    done
    return $rc
}
mf_refused() {  # mf_refused <dir> <log name>: the MF spherical build stops with its message
    sed ':a;N;$!ba;s/\n //g' "$1/$2.log" | grep -q "matrix-free forward formulation (MF) in spherical coordinates"
}
prep() {  # prep <form> <cart|sph> <on|off|cart>: the random inputs, made once (serially) so
          # that the serial and MPI runs use the same ones
    local f=$1 c=$2 v=$3
    local W=$S/$f/${c}_$v/prep; rm -rf "$W"; mkdir -p "$W"; cp in/* "$W/"
    [ "$v" = off ] && cp "$W/off.nl" "$W/namelist.modem.nl"
    local X; X=$(exe $f $c)
    local m=cyl_$c.rho d=syn_$c.dat
    # the background field, and a random field e (-A e): L e0 = 0 for the background field
    # itself (Z linearized about E applied to E), so -A L and -A P take a random e
    job "$W" F "$X" -F $m red_$c.dat pred.dat e.esoln fwd.ctrl || return 1
    job "$W" e "$X" -A e $m $d e.esoln er.esoln 0.05 fwd.ctrl || return 1
    # a random forcing b for -A S (-A b), on the layout of the boundary conditions (-b)
    job "$W" bc "$X" -b $m $d bc.rhs fwd.ctrl || return 1
    job "$W" b "$X" -A b $m $d bc.rhs br.rhs 0.05 fwd.ctrl || return 1
    [ -s "$W/er.esoln" ] && [ -s "$W/br.rhs" ]
}
config() {  # config <form> <cart|sph> <on|off|cart> <ser|mpi>: one full set of tests
    local f=$1 c=$2 v=$3 mode=$4
    local W=$S/$f/${c}_$v/$mode; rm -rf "$W"; mkdir -p "$W"; cp in/* "$W/"
    [ "$v" = off ] && cp "$W/off.nl" "$W/namelist.modem.nl"
    local X L=()
    if [ "$mode" = mpi ]; then X=$(exe $f $c mpi); L=(mpi "$NP" "$X"); else X=$(exe $f $c); L=("$X"); fi
    [ -f "$X" ] || { record $f ${c}_$v $mode build "$(st FAIL "no executable $X")"; return; }
    local m=cyl_$c.rho dm=dm_cyl_$c.rho d=syn_$c.dat
    if [ "$f" = MF ] && [ "$c" = sph ]; then
        job "$W" F "${L[@]}" -F $m red_$c.dat pred.dat e.esoln fwd.ctrl || true
        if mf_refused "$W" F; then
            record $f ${c}_$v $mode refusal "$(st PASS "stops at startup: MF does not work in spherical coordinates yet")"
        else
            record $f ${c}_$v $mode refusal "$(st FAIL "ran, or stopped without the MF message")"
        fi
        return
    fi
    cp "$S/$f/${c}_$v/prep/er.esoln" "$S/$f/${c}_$v/prep/br.rhs" "$W/"
    job "$W" J "${L[@]}" -A J $m $dm $d jtd.rho jm.dat fwd.ctrl &
    job "$W" Q "${L[@]}" -A Q $m $dm $d qtd.rho qm.dat fwd.ctrl &
    job "$W" L "${L[@]}" -A L $m er.esoln $d ltd.rhs le.dat fwd.ctrl &
    job "$W" P "${L[@]}" -A P $m $dm er.esoln $d pte.rho pm.rhs fwd.ctrl &
    job "$W" S "${L[@]}" -A S $m br.rhs $d se.esoln fwd.ctrl &
    job "$W" g "${L[@]}" -g hs_$c.rho $d dm001_$c.rho fwd_tight.ctrl &
    job "$W" gdef "${L[@]}" -g hs_$c.rho $d dm001_$c.rho fwd.ctrl &
    wait
    local t
    for t in J Q L P S g; do
        if [ -f "$W/$t.log" ]; then record $f ${c}_$v $mode $t "$("$PY" "$AP" $t "$W/$t.log" || true)"
        else record $f ${c}_$v $mode $t "$(st FAIL "not run")"; fi
    done
    local line; line=$("$PY" "$AP" g "$W/gdef.log" 1 || true)
    record $f ${c}_$v $mode g_default "INFO${line#PASS}"
}

echo "##### runs (status form config mode test: value1 value2 rel note)"
for f in $FORMS; do
    for cv in cart:cart sph:on sph:off; do
        c=${cv%:*}; v=${cv#*:}
        [ "$f" = MF ] && [ "$c" = sph ] && [ "$v" = off ] && continue
        if [ ! "$f$c" = MFsph ] && ! prep $f $c $v; then
            record $f ${c}_$v prep inputs "$(st FAIL "the random inputs were not made (see $S/$f/${c}_$v/prep)")"
            continue
        fi
        config $f $c $v ser &
        config $f $c $v mpi &
        wait
        if [ ! "$f$c" = MFsph ]; then
            for t in J Q L P S g; do
                a=$S/$f/${c}_$v/mpi/$t.log; b=$S/$f/${c}_$v/ser/$t.log
                tol=1e-8; [ $t = g ] && tol=1e-6
                if [ -f "$a" ] && [ -f "$b" ]; then
                    record $f ${c}_$v mpi_vs_ser $t "$("$PY" "$AP" same $t "$a" "$b" $tol || true)"
                fi
            done
        fi
    done
done

echo
echo "results: $R"
NFAIL=$(cut -f6 "$R" | grep -c '^FAIL' || true)    # counted here: the configurations run in subshells
if [ $NFAIL -eq 0 ]; then echo "run_adjoint_matrix ($TC): all gates passed"
else echo "run_adjoint_matrix ($TC): $NFAIL gate(s) FAILED"; exit 1; fi
