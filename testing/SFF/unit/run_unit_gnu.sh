#!/bin/bash
# Step 0 unit tests (T0.3-T0.7), gnu toolchain (WSL).
#   run_unit_gnu.sh <buildroot> <baseline buildroot> <ModEM-global1d dir> [<ModEM model.rho>]
# <buildroot>/gnu-sph and <baseline buildroot>/gnu-sph must exist (build_gnu.sh);
# <buildroot>/gnu-sph-dbg is used too, if it exists (bounds-checked run).
# Inputs: the USA 0.25 deg model (default: debug/USA.0.25x0.25.3D.rho, local
# data, not in git) and, from ModEM-global1d, MTsource/USA.0.25x0.25.grd and
# the MTsource .prm files. Exit status 1 if any test fails.
set -e
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../../.." && pwd)
B=$(realpath "$1"); BASE=$(realpath "$2"); G=$(realpath "$3")
RHO=$(realpath "${4:-$repo/debug/USA.0.25x0.25.3D.rho}")
O=$B/unit; mkdir -p "$O"

build() { bash "$here/build_unit_gnu.sh" "$@"; }
build "$B/gnu-sph"    "$here/test_step0.f90"  "$O/test_step0"
build "$B/gnu-sph"    "$here/t06_prm.f90"     "$O/t06_prm"
build "$B/gnu-sph"    "$here/t04_metrics.f90" "$O/t04_metrics_new"
build "$BASE/gnu-sph" "$here/t04_metrics.f90" "$O/t04_metrics_base"
build --global1d "$G" "$here/t06_prm.f90"     "$O/t06_prm_ref"
[ -d "$B/gnu-sph-dbg" ] && build "$B/gnu-sph-dbg" "$here/test_step0.f90" "$O/test_step0_dbg"

cd "$O"
cp "$RHO" usa.rho
cp "$G/MTsource/USA.0.25x0.25.grd" usa.grd
for f in layered.prm halfspace.prm MTsource.3per.prm MTsource.3per3mode.prm; do cp "$G/MTsource/$f" .; done
fail=0

echo "##### T0.3, T0.5, T0.7 (test_step0)"
./test_step0 usa.rho usa.grd layered.prm > test_step0.log 2>&1 || fail=1
grep "PASS\|FAIL\|INFO\|max abs\|test_step0:" test_step0.log
if [ -x test_step0_dbg ]; then
    echo "##### same, bounds-checked build"
    ./test_step0_dbg usa.rho usa.grd layered.prm > test_step0_dbg.log 2>&1 || fail=1
    grep "FAIL\|test_step0:\|At line\|Fortran runtime" test_step0_dbg.log
fi

echo "##### T0.6 (GlobalModelSpace vs standalone global1d)"
for p in layered:layered.prm layered:halfspace.prm source:MTsource.3per.prm source:MTsource.3per3mode.prm; do
    k=${p%%:*}; f=${p#*:}
    ./t06_prm "$k" "$f" "$f.modem.txt" > /dev/null 2>&1
    ./t06_prm_ref "$k" "$f" "$f.ref.txt" > /dev/null 2>&1
    if cmp -s "$f.modem.txt" "$f.ref.txt"; then r=PASS; else r=FAIL; fail=1; fi
    printf "%s  T0.6 %-24s %s values identical\n" $r "$f" "$(head -1 "$f.modem.txt")"
done

echo "##### T0.4 (metric elements, pristine vs working tree)"
./t04_metrics_base usa.rho m_base.bin > /dev/null 2>&1
./t04_metrics_new  usa.rho m_new.bin  > /dev/null 2>&1
if cmp -s m_base.bin m_new.bin; then echo "PASS  T0.4 all 8 element sets bitwise identical ($(stat -c %s m_new.bin) bytes)"
else echo "FAIL  T0.4 element dumps differ"; fail=1; fi
rm -f m_base.bin m_new.bin

exit $fail
