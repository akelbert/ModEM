#!/bin/bash
# Step 2 tests with the Intel toolchain (Git Bash on Windows): T2.5 and T2.4.
#   run_step2_intel.sh <buildroot>
# <buildroot>/intel-sph must exist, and run_step2_gnu.sh must have run on the
# same <buildroot> (it leaves <buildroot>/step2/<variant>/{opts,fwd1d/}).
# Builds test_step2 against intel-sph, runs T2.5 (remap, bitwise), then replays
# every gnu variant with the ifx-built Primary1D and compares its files with
# the gfortran-built standalone FWD1D's (compare_fwd1d.py, rel <= TOL,
# default 1e-10). Exit status 1 if any test fails.
set -e
here=$(cd "$(dirname "$0")" && pwd)
B=$(cd "$1" && pwd)
TOL=${TOL:-1e-10}
O=$B/step2
I=$B/step2-intel; mkdir -p "$I"
PY=$(command -v python3 || command -v python)
# cmd.exe and Git Bash disagree on quoting paths with spaces: call the batch
# file from this directory, with relative paths (the repository has no spaces)
rel() { realpath --relative-to="$here" "$1" | tr '/' '\\'; }
(cd "$here" && cmd //c '.\build_unit_intel.bat' "$(rel "$B/intel-sph")" test_step2.f90 "$(rel "$I")\\test_step2.exe") \
    > "$I/build.log" 2>&1 || { tail -20 "$I/build.log"; exit 1; }
export PATH="/c/Program Files (x86)/Intel/oneAPI/compiler/latest/bin:$PATH"

fail=0
cp "$O/grid.grd" "$O/layered.prm" "$O"/MTsource.*.prm "$I/"
echo "##### T2.5 remap, ifx"
(cd "$I" && ./test_step2.exe remap grid.grd > remap.log 2>&1) || fail=1
grep "PASS\|FAIL\|test_step2:" "$I/remap.log" || { echo "FAIL  remap: no result (see $I/remap.log)"; fail=1; }

echo "##### T2.4 ifx Primary1D vs gfortran FWD1D (rel <= $TOL)"
for od in "$O"/*/opts; do
    v=$(basename "$(dirname "$od")")
    IFS='|' read -r src topts < "$od"
    d=$I/$v/p1d; mkdir -p "$d"   # the depth of the gnu run: headers quote the input paths
    (cd "$d" && "$I/test_step2.exe" run ../../layered.prm ../../$src ../../grid.grd out $topts > log 2>&1) \
        || { echo "FAIL  $v: Primary1D (ifx) failed (see $d/log)"; fail=1; continue; }
    pairs=(); n=0
    for f in "$O/$v"/fwd1d/out.*; do pairs+=("$d/$(basename "$f")" "$f"); n=$((n+1)); done
    echo "--- $v ($n files)"
    "$PY" "$here/compare_fwd1d.py" "$TOL" "${pairs[@]}" || fail=1
done
exit $fail
