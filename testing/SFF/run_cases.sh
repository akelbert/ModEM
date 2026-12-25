#!/bin/bash
# Run a set of ModEM forward test cases with one toolchain's executables.
#
# Usage: run_cases.sh <toolchain> <build root> <run root> case [case ...]
#   toolchain : gnu   (run from WSL; executables  <build root>/gnu-{cart,sph}/Mod3DMT_SP2[_SPH])
#               intel (run from Git Bash on Windows; <build root>/intel-{cart,sph}/*.exe)
#   cases     : cart_hs cart_cyl sph_hs_U sph_cyl_U sph_hs_E sph_cyl_E   or  all
# Outputs:      <run root>/<toolchain>/<case>/{out.dat,out.esoln,run.log}
# Environment:  TESTDATA (default: <repo>/debug-serial/CylinderModel) -- large models
#               NAMELIST (optional) -- copied into each case directory as namelist.modem.nl
#               JOBS (default 6) -- cases run in parallel
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
TC=$1; BROOT=$(cd "$2" && pwd); RROOT=$3; shift 3
CASES="$*"; [ "$CASES" = "all" ] && CASES="cart_hs cart_cyl sph_hs_U sph_cyl_U sph_hs_E sph_cyl_E"
TESTDATA=${TESTDATA:-$REPO/debug-serial/CylinderModel}
DATA=$HERE/data
EDATA=${EDATA:-$REPO/debug}
JOBS=${JOBS:-6}
mkdir -p "$RROOT/$TC"; RROOT=$(cd "$RROOT" && pwd)

if [ "$TC" = intel ]; then
    EXT=.exe
    export PATH="/c/Program Files (x86)/Intel/oneAPI/compiler/latest/bin:/c/Program Files (x86)/Intel/oneAPI/mpi/latest/bin:$PATH"
else
    EXT=
fi
CART="$BROOT/$TC-cart/Mod3DMT_SP2$EXT"
SPH="$BROOT/$TC-sph/Mod3DMT_SP2_SPH$EXT"

case_args() {   # -> EXE MODEL DATA
    case $1 in
        cart_hs)   echo "$CART|$TESTDATA/Halfspace.rho|$DATA/cyl_cart_3per.dat" ;;
        cart_cyl)  echo "$CART|$TESTDATA/CylinderModel+QuarterSpace.rho|$DATA/cyl_cart_3per.dat" ;;
        sph_hs_U)  echo "$SPH|$TESTDATA/Halfspace+Spherical.rho|$DATA/cyl_sph_3per.dat" ;;
        sph_cyl_U) echo "$SPH|$TESTDATA/CylinderModel+QuarterSpace+Spherical.rho|$DATA/cyl_sph_3per.dat" ;;
        sph_hs_E)  echo "$SPH|$TESTDATA/E/Halfspace+Spherical_E.rho|$DATA/cyl_sph_3per_E.dat" ;;
        sph_cyl_E) echo "$SPH|$TESTDATA/E/CylinderModel+QuarterSpace+Spherical_E.rho|$DATA/cyl_sph_3per_E.dat" ;;
        # B3: the pre-existing file-primary SFF -E test on the USA 0.25 grid, 2-mode primary.
        # (debug/run_E_tests.sh's own data file has a "+ SFF" Full_Impedance block, which the
        #  current reader rejects by design; use the "+ MT" impedance file and the raw-field file.)
        sph_E2mode)     echo "$SPH|$EDATA/USA.0.25x0.25.3D.rho|$EDATA/USA.0.25x0.25.E3D.TIE.LMM1-2.3per.MT.dat" ;;
        sph_E2mode_raw) echo "$SPH|$EDATA/USA.0.25x0.25.3D.rho|$EDATA/sff_2mode.dat" ;;
        *) echo "unknown case $1" >&2; return 1 ;;
    esac
}

run_one() {
    local c=$1; IFS='|' read -r EXE MODEL DAT <<< "$(case_args "$c")"
    local D="$RROOT/$TC/$c"; mkdir -p "$D"; cd "$D"
    cp "$MODEL" model.rho; cp "$DAT" template.dat; cp "$DATA/sff_test.fwd" fwd.ctrl
    [ -n "$NAMELIST" ] && cp "$NAMELIST" namelist.modem.nl
    local t0=$(date +%s)
    if run_job > run.log 2>&1; then st=ok; else st=FAILED; fi
    rm -f model.rho
    echo "[$TC/$c] $st in $(( $(date +%s) - t0 )) s"
}
run_job() {
    if [ "${c#sph_E2mode}" != "$c" ]; then
        cp "$EDATA/fwd.ctrl" fwd.ctrl
        # ModEM file-name arguments are character(80): pass relative paths
        local E; E=$(realpath --relative-to=. "$EDATA")
        "$EXE" -E model.rho "$E/USA.0.25x0.25.1D.rho" "$E/USA.0.25x0.25.E1D.TIE.LMM1-2.3per.soln" template.dat out.dat out.esoln fwd.ctrl
    else
        "$EXE" -F model.rho template.dat out.dat out.esoln fwd.ctrl
    fi
}
export -f run_one case_args run_job
export RROOT TC CART SPH TESTDATA DATA NAMELIST EDATA
printf '%s\n' $CASES | xargs -P "$JOBS" -I{} bash -c 'run_one {}'
