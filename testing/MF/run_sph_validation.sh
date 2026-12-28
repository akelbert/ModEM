#!/bin/bash
# Validation of the spherical MF (the generic operator, FWD_CtC) against SP and SP2,
# on the SFF test cases of testing/SFF/run_cases.sh: the halfspace and the cylinder,
# the primary of the default (U) and the equator-centred (E) models; the SFF on (the
# default) and off (data/sff_off.nl); serial, and MF with MPI (np 3).
#   run_sph_validation.sh <gnu|intel> <build root> <run root> [tol] [ptol]
# gnu from WSL, intel from Git Bash. The executables: <build root>/<tc>-sph/Mod3DMT_SP2_SPH,
# <tc>-sp-sph/Mod3DMT_SP_SPH, <tc>-mf-sph/Mod3DMT_MF_SPH, <tc>-mf-sph-mpi/Mod3DMT_MF_SPH.
# Gates (off-diagonal Z, compare_dat.py): MF vs SP2 and MF (MPI) vs MF within tol (default
# 1e-4) and ptol degrees (default 0.01); SP vs SP2 is printed as the yardstick, and the
# halfspaces against the analytic impedance, ungated. SKIP_RUNS=1: the comparisons only. Prints "sph validation: PASS|FAIL".
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
SFF=$(cd "$HERE/../SFF" && pwd)
TC=$1; BR=$(cd "$2" && pwd); mkdir -p "$3"; RR=$(cd "$3" && pwd)
TOL=${4:-1e-4}; PTOL=${5:-0.01}
if [ "$TC" = intel ]; then
    EXT=.exe; PY=${PY:-/c/ProgramData/anaconda3/python}
    IMPI="/c/Program Files (x86)/Intel/oneAPI/mpi/latest"
    export PATH="/c/Program Files (x86)/Intel/oneAPI/compiler/latest/bin:$IMPI/bin:$IMPI/opt/mpi/libfabric/bin:$PATH"
    MPI="mpiexec -n 3 -localonly"
else
    EXT=; PY=${PY:-python3}
    MPI="mpirun --oversubscribe -np 3"
fi
CASES="sph_hs_U sph_cyl_U sph_hs_E sph_cyl_E"
declare -A EXE=( [SP2]=$BR/$TC-sph/Mod3DMT_SP2_SPH$EXT [SP]=$BR/$TC-sp-sph/Mod3DMT_SP_SPH$EXT
                 [MF]=$BR/$TC-mf-sph/Mod3DMT_MF_SPH$EXT [MFmpi]=$BR/$TC-mf-sph-mpi/Mod3DMT_MF_SPH$EXT )
for f in SP2 SP MF MFmpi; do [ -x "${EXE[$f]}" ] || { echo "missing ${EXE[$f]}"; exit 2; }; done

[ -z "$SKIP_RUNS" ] && for nl in on off; do
    NLF=""; [ $nl = off ] && NLF=$SFF/data/sff_off.nl
    for f in SP2 SP MF; do
        echo "=== SFF $nl, $f"
        NAMELIST=$NLF SPH_EXE=${EXE[$f]} JOBS=4 bash "$SFF/run_cases.sh" $TC "$BR" "$RR/$nl/$f" $CASES
    done
    echo "=== SFF $nl, MF (MPI np 3)"
    NAMELIST=$NLF SPH_EXE=${EXE[MFmpi]} LAUNCH="$MPI" JOBS=1 bash "$SFF/run_cases.sh" $TC "$BR" "$RR/$nl/MFmpi" $CASES
done

"$PY" "$SFF/analytic_halfspace.py" "$SFF/data/cyl_sph_3per.dat"   "$RR/analytic_U.dat" > /dev/null
"$PY" "$SFF/analytic_halfspace.py" "$SFF/data/cyl_sph_3per_E.dat" "$RR/analytic_E.dat" > /dev/null
NF=0
gate() { # gate <label> <a.dat> <b.dat>
    echo "--- $1"
    if [ ! -s "$2" ] || [ ! -s "$3" ]; then echo "GATE: missing output: FAIL"; NF=$((NF+1)); return; fi
    "$PY" "$SFF/compare_dat.py" --worst 1 --comps ZXY,ZYX --tol "$TOL" --ptol "$PTOL" "$2" "$3" \
        --label-a "${1%% *}" --label-b ref || NF=$((NF+1))
}
show() { echo "--- $1 (ungated)"; "$PY" "$SFF/compare_dat.py" --worst 1 --comps ZXY,ZYX "$2" "$3" --label-a "${1%% *}" --label-b ref || true; }
iters() { grep -h 'finished solving:' "$1" 2>/dev/null | sed 's/.*finished solving: *//' | awk '{s+=$1} END{print s+0}'; }
for nl in on off; do
    for c in $CASES; do
        R=$RR/$nl
        echo "##### SFF $nl, $c   (solver iterations: SP2 $(iters "$R/SP2/$TC/$c/run.log")," \
             "SP $(iters "$R/SP/$TC/$c/run.log"), MF $(iters "$R/MF/$TC/$c/run.log")," \
             "MF-MPI $(iters "$R/MFmpi/$TC/$c/run.log"))"
        gate "MF vs SP2" "$R/MF/$TC/$c/out.dat" "$R/SP2/$TC/$c/out.dat"
        gate "MF-MPI vs MF" "$R/MFmpi/$TC/$c/out.dat" "$R/MF/$TC/$c/out.dat"
        show "SP vs SP2" "$R/SP/$TC/$c/out.dat" "$R/SP2/$TC/$c/out.dat"
        case $c in
            sph_hs_U) show "MF vs analytic" "$R/MF/$TC/$c/out.dat" "$RR/analytic_U.dat"
                      show "SP2 vs analytic" "$R/SP2/$TC/$c/out.dat" "$RR/analytic_U.dat" ;;
            sph_hs_E) show "MF vs analytic" "$R/MF/$TC/$c/out.dat" "$RR/analytic_E.dat"
                      show "SP2 vs analytic" "$R/SP2/$TC/$c/out.dat" "$RR/analytic_E.dat" ;;
        esac
    done
done
if [ $NF = 0 ]; then echo "sph validation: PASS"; else echo "sph validation: FAIL ($NF gates)"; exit 1; fi
