#!/bin/bash
# Step 5 tests: the forward configuration per transmitter type (SFFConfig.f90): the namelist
# groups &forward (every type) and &forward_mt, &forward_tide, ...; the spherical_mt preset,
# which MT data get by default in the spherical build (-F here; Step 6 tests the other jobs); the report and the
# resolved namelist (namelist.resolved.nl).
#   run_step5.sh <buildroot>                  (gnu, WSL)
#   TC=intel run_step5.sh <buildroot>         (ifx, Git Bash); also compares with the gnu run
# Needs <buildroot>/<TC>-{sph,cart} (build_gnu.sh, build_intel.bat). Works in <buildroot>/step5[-intel].
#   T5.1 halfspace, default (no namelist): (U), (E), (EK), and &forward_mt preset =
#        'spherical_mt', vs the analytic plane-wave Z (rel <= 0.15 %, the T3.5 level)
#   T5.2 the cylinder, default, vs Cartesian: (EK) (the same cells in km) within 5 % / 1 deg
#        at all sites, 2 % / 1 deg at the near-1D sites; (U) informational
#   T5.3 the field itself vs Cartesian (surface_e.py cart: polarization, sign, magnitude
#        once the two source scalings are taken out), and primary_normalization = 'none'
#        (a preset override) vs the default 'modem' scale (surface_e.py norm), and
#        primary_normalization = 'surface': E = 1 at the surface at the centre with 1000 km
#        and 500 km of air, the same field in the earth, and the same data as 'modem'
#        (surface_e.py surface; the halfspace and the cylinder)
#   T5.4 (E) vs (U) halfspace, default: the same data (rel <= 1e-12)
#   T5.5 per-type configuration: mixed MT + TIDE data -- default (TIDE keeps its own
#        source), and TIDE with the SFF (use b) next to the MT default: each type's data
#        equal its single-type run; the refusals (each with its message); the report; the
#        resolved namelist reproduces the run; the -N templates, run as they are
#   T5.6 SFF = .false. (legacy BCs) and Cartesian runs equal the B1/B2 baselines (date
#        stamps masked); ifx vs gnu (TC=intel)
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
T=$(cd "$HERE/.." && pwd)                    # testing/SFF
REPO=$(cd "$T/../.." && pwd)
B=$(cd "$1" && pwd)
TESTDATA=${TESTDATA:-$REPO/debug-serial/CylinderModel}
TC=${TC:-gnu}
if [ "$TC" = intel ]; then
    S=$B/step5-intel; EXT=.exe
    export PATH="/c/Program Files (x86)/Intel/oneAPI/compiler/latest/bin:$PATH"
else
    S=$B/step5; EXT=
fi
mkdir -p "$S"; cd "$S"
SPH=$B/$TC-sph/Mod3DMT_SP2_SPH$EXT
CART=$B/$TC-cart/Mod3DMT_SP2$EXT
D=$T/data; BASE=$T/baseline/$TC
PY=$(command -v python3 || command -v python)
cmpd() { "$PY" "$T/compare_dat.py" "$@"; }
NFAIL=0
gate() { if "$@"; then :; else NFAIL=$((NFAIL+1)); fi; }
mask() { sed 's/\[20[0-9][0-9]-[0-9-]*\]//g' "$1"; }
same_dat() {  # same_dat <a> <b> <label>
    if [ -z "$(diff <(mask "$1") <(mask "$2"))" ]; then echo "PASS  $3: identical data"
    else echo "FAIL  $3: the data differ"; NFAIL=$((NFAIL+1)); fi
}
logjoin() { sed ':a;N;$!ba;s/\n //g' "$1"; }   # ifx wraps list-directed output

echo "##### models and namelists"
HS_U=$TESTDATA/Halfspace+Spherical.rho; CYL_U=$TESTDATA/CylinderModel+QuarterSpace+Spherical.rho
HS_E=$TESTDATA/E/Halfspace+Spherical_E.rho; CYL_E=$TESTDATA/E/CylinderModel+QuarterSpace+Spherical_E.rho
"$PY" "$T/make_equator_km.py" "$TESTDATA/Halfspace.rho" hs_EK.rho
"$PY" "$T/make_equator_km.py" "$TESTDATA/CylinderModel+QuarterSpace.rho" cyl_EK.rho
DU=$D/cyl_sph_3per.dat; DE=$D/cyl_sph_3per_E.dat; DEK=$D/cyl_sph_3per_EK.dat; DC=$D/cyl_cart_3per.dat
DMIX=$D/cyl_sph_tide.dat; DTIDE=$D/cyl_sph_tide_only.dat; SRC=$D/tide_source_1mode.prm
nlw() { local f=$1; shift; printf '%s\n' "$@" > "$f"; }     # one line per argument
nlw nl_mt_preset.nl  "&forward_mt" "  preset = 'spherical_mt'" "/"
nlw nl_mt_none.nl    "&forward_mt" "  preset = 'spherical_mt'" "  primary_normalization = 'none'" "/"
nlw nl_mt_surface.nl "&forward_mt" "  preset = 'spherical_mt'" "  primary_normalization = 'surface'" "/"
# the same forward control with the air top at 500 km instead of 1000 km
sed 's/^\(Number of air layers and min top dz in km *: *12\) 1000\./\1 500./' "$D/sff_test.fwd" > fwd500.ctrl
grep -q ': 12 500\.' fwd500.ctrl || { echo "fwd500.ctrl: the air-layer line was not changed"; exit 1; }
nlw nl_all_preset.nl "&forward" "  preset = 'spherical_mt'" "/"
TIDE_ON=("&forward_tide" "  SFF = .true." "  primary_model = 'average'" "  primary_field = 'compute'")
nlw nl_tide_src.nl   "${TIDE_ON[@]}" "  primary_source_file = 'tide_source_1mode.prm'" "/" \
                     "&primary1d" "  primary_output = 'modem'" "/"
# refused
nlw nl_all_bare.nl   "&forward" "  SFF = .true." "/"
nlw nl_tide_nosrc.nl "${TIDE_ON[@]}" "/"
nlw nl_conflict.nl   "&forward" "  SFF = .false." "/" "&forward_mt" "  preset = 'spherical_mt'" "/"
nlw nl_tide_preset.nl "&forward_tide" "  preset = 'spherical_mt'" "/"
nlw nl_mt_nosff.nl   "&forward_mt" "  primary_normalization = 'none'" "/"
nlw nl_mt_preset_off.nl "&forward_mt" "  preset = 'spherical_mt'" "  SFF = .false." "/"
nlw nl_mt_preset_src.nl "&forward_mt" "  preset = 'spherical_mt'" "  primary_source_file = 'x.prm'" "/"
nlw nl_bad_preset.nl "&forward_mt" "  preset = 'spherical'" "/"
# accepted with a note
nlw nl_mt_off_keys.nl "&forward_mt" "  SFF = .false." "  primary_model = 'average'" "/"
OFF=$D/sff_off.nl
( mkdir -p tmpl_sph && cd tmpl_sph && rm -f namelist.modem.nl && "$SPH" -N > run.log 2>&1 ) || true
( mkdir -p tmpl_cart && cd tmpl_cart && rm -f namelist.modem.nl && "$CART" -N > run.log 2>&1 ) || true

run() {  # [FWD=<forward control file>] run <name> <exe> <model> <template> [namelist] [extra file]
    local W=$S/$1; rm -rf "$W"; mkdir -p "$W"
    cp "$3" "$W/model.rho"; cp "$4" "$W/template.dat"; cp "${FWD:-$D/sff_test.fwd}" "$W/fwd.ctrl"
    [ -n "$5" ] && cp "$5" "$W/namelist.modem.nl"
    [ -n "$6" ] && cp "$6" "$W/"
    local t0=$(date +%s)
    if ( cd "$W" && "$2" -F model.rho template.dat out.dat out.esoln fwd.ctrl > run.log 2>&1 ); then
        echo "[$1] ok in $(( $(date +%s) - t0 )) s"; return 0
    else
        echo "[$1] FAILED (see $W/run.log)"; return 1
    fi
}
refused() {  # refused <name> <exe> <template> <namelist> <expected message part>
    if run "$1" "$2" "$HS_U" "$3" "$4" > /dev/null; then
        echo "FAIL  $1: ran, but should stop"; NFAIL=$((NFAIL+1))
    elif logjoin "$1/run.log" | grep -qF -- "$5"; then
        echo "PASS  $1 stops: ...$5..."
    else
        echo "FAIL  $1 stopped without: $5"; logjoin "$1/run.log" | grep -i "error\|stop" | head -3; NFAIL=$((NFAIL+1))
    fi
}

echo "##### runs"
gate run cart_hs  "$CART" "$TESTDATA/Halfspace.rho" "$DC" &
gate run cart_cyl "$CART" "$TESTDATA/CylinderModel+QuarterSpace.rho" "$DC" &
gate run hs_U   "$SPH" "$HS_U" "$DU" &
gate run hs_E   "$SPH" "$HS_E" "$DE" &
wait
gate run hs_EK  "$SPH" hs_EK.rho  "$DEK" &
gate run cyl_EK "$SPH" cyl_EK.rho "$DEK" &
gate run cyl_U  "$SPH" "$CYL_U" "$DU" &
gate run hs_U_preset "$SPH" "$HS_U" "$DU" nl_mt_preset.nl &
wait
gate run hs_U_allpreset "$SPH" "$HS_U" "$DU" nl_all_preset.nl &
gate run hs_EK_none "$SPH" hs_EK.rho "$DEK" nl_mt_none.nl &
gate run hs_EK_surf "$SPH" hs_EK.rho "$DEK" nl_mt_surface.nl &
FWD=$S/fwd500.ctrl gate run hs_EK_surf500 "$SPH" hs_EK.rho "$DEK" nl_mt_surface.nl &
FWD=$S/fwd500.ctrl gate run hs_EK_500 "$SPH" hs_EK.rho "$DEK" &
gate run cyl_EK_surf "$SPH" cyl_EK.rho "$DEK" nl_mt_surface.nl &
gate run cyl_U_tmpl "$SPH" "$CYL_U" "$DU" tmpl_sph/namelist.modem.nl &
gate run cyl_EK_off "$SPH" cyl_EK.rho "$DEK" "$OFF" &
wait
gate run hs_U_off  "$SPH" "$HS_U"  "$DU" "$OFF" &
gate run cyl_U_off "$SPH" "$CYL_U" "$DU" "$OFF" &
gate run hs_E_off  "$SPH" "$HS_E"  "$DE" "$OFF" &
gate run cyl_E_off "$SPH" "$CYL_E" "$DE" "$OFF" &
wait
gate run mix      "$SPH" "$CYL_U" "$DMIX" &
gate run mix_off  "$SPH" "$CYL_U" "$DMIX" "$OFF" &
gate run mix_src  "$SPH" "$CYL_U" "$DMIX"  nl_tide_src.nl "$SRC" &
gate run tide_src "$SPH" "$CYL_U" "$DTIDE" nl_tide_src.nl "$SRC" &
wait
gate run hs_U_offkeys "$SPH" "$HS_U" "$DU" nl_mt_off_keys.nl &
gate run cart_hs_tmpl "$CART" "$TESTDATA/Halfspace.rho" "$DC" tmpl_cart/namelist.modem.nl &
gate run cyl_U_res "$SPH" "$CYL_U" "$DU" cyl_U/namelist.resolved.nl &
gate run mix_src_res "$SPH" "$CYL_U" "$DMIX" mix_src/namelist.resolved.nl "$SRC" &
wait

chk() {  # chk <run> <text>
    if logjoin $1/run.log | grep -qF -- "$2"; then echo "PASS  $1 log: $2"
    else echo "FAIL  $1 log lacks: $2"; NFAIL=$((NFAIL+1)); fi
}
echo "##### T5.1 halfspace vs the analytic plane-wave Z (rel <= 0.15 %)"
"$PY" "$T/analytic_halfspace.py" "$DU"  an_U.dat  --rho 100
"$PY" "$T/analytic_halfspace.py" "$DE"  an_E.dat  --rho 100
"$PY" "$T/analytic_halfspace.py" "$DEK" an_EK.dat --rho 100
gate cmpd hs_U/out.dat    an_U.dat  --label-a default --label-b analytic --tol 1.5e-3 --ptol 0.1
gate cmpd hs_E/out.dat    an_E.dat  --label-a default --label-b analytic --tol 1.5e-3 --ptol 0.1
gate cmpd hs_EK/out.dat   an_EK.dat --label-a default --label-b analytic --tol 1.5e-3 --ptol 0.1
echo "##### the preset written out (&forward_mt, &forward), the -N template and the resolved namelist: = the default"
same_dat hs_U_preset/out.dat    hs_U/out.dat  "hs_U, &forward_mt preset vs default"
same_dat hs_U_allpreset/out.dat hs_U/out.dat  "hs_U, &forward preset (MT-only data) vs default"
same_dat cyl_U_tmpl/out.dat     cyl_U/out.dat "cyl_U, the -N template vs default"
same_dat cyl_U_res/out.dat      cyl_U/out.dat "cyl_U, its namelist.resolved.nl vs the run that wrote it"
same_dat mix_src_res/out.dat    mix_src/out.dat "mix_src, its namelist.resolved.nl vs the run that wrote it"
echo "##### legacy BCs on the halfspace (informational: the T5.1 improvement)"
cmpd hs_U_off/out.dat an_U.dat --label-a legacy --label-b analytic | grep "ZXY\|ZYX" || true

echo "##### T5.2 cylinder vs Cartesian"
gate cmpd cyl_EK/out.dat cart_cyl/out.dat --label-a "default(EK)" --label-b cart --tol 0.05 --ptol 1
NEAR=001-001,001-061,041-001,041-061,001-031,041-031,021-061   # corners, N/S profile ends, the east end
gate cmpd cyl_EK/out.dat cart_cyl/out.dat --label-a "default(EK)" --label-b cart --sites $NEAR --tol 0.02 --ptol 1
echo "--- informational: (EK) legacy, (U) default and legacy"
cmpd cyl_EK_off/out.dat cart_cyl/out.dat --label-a "legacy(EK)" --label-b cart | grep "ZXY\|ZYX" || true
cmpd cyl_U/out.dat      cart_cyl/out.dat --label-a "default(U)" --label-b cart | grep "ZXY\|ZYX" || true
cmpd cyl_U_off/out.dat  cart_cyl/out.dat --label-a "legacy(U)"  --label-b cart | grep "ZXY\|ZYX" || true

echo "##### T5.3 the field vs Cartesian; primary_normalization = 'none'"
gate "$PY" "$HERE/surface_e.py" cart cyl_EK/out.esoln cart_cyl/out.esoln hs_EK/out.esoln cart_hs/out.esoln
gate "$PY" "$HERE/surface_e.py" norm hs_EK_none/out.esoln hs_EK/out.esoln
gate cmpd hs_EK_none/out.dat hs_EK/out.dat --label-a none --label-b modem --tol 1e-10 --ptol 1e-8
echo "--- primary_normalization = 'surface': E = 1 at the surface at the centre, for any air layers"
gate "$PY" "$HERE/surface_e.py" surface hs_EK_surf/out.esoln hs_EK_surf500/out.esoln hs_EK/out.esoln hs_EK_500/out.esoln
gate cmpd hs_EK_surf/out.dat hs_EK/out.dat --label-a surface --label-b modem --tol 1e-10 --ptol 1e-8
# the cylinder: a rescaled RHS converges along another path, so equal to the solver tolerance
gate cmpd cyl_EK_surf/out.dat cyl_EK/out.dat --label-a "surface (cylinder)" --label-b modem --tol 1e-4 --ptol 0.01
echo "--- informational: the halfspace with 500 km of air vs analytic"
cmpd hs_EK_500/out.dat an_EK.dat --label-a "default, 500 km air" --label-b analytic | grep "ZXY\|ZYX" || true

echo "##### T5.4 (E) vs (U) halfspace, default"
gate cmpd hs_E/out.dat hs_U/out.dat --label-a E --label-b U --tol 1e-12 --ptol 1e-9

echo "##### T5.5 per-type configuration"
echo "--- mixed MT + TIDE data: each type's data equal its single-type run"
gate cmpd mix/out.dat cyl_U/out.dat --label-a mixed --label-b "MT only" --comps ZXX,ZXY,ZYX,ZYY,TX,TY --tol 0 --ptol 1e-9
gate cmpd mix/out.dat mix_off/out.dat --label-a mixed --label-b "SFF off" --comps Ex_Field --tol 0 --ptol 1e-9
gate cmpd mix_off/out.dat cyl_U_off/out.dat --label-a "mixed, off" --label-b "MT only, off" --comps ZXX,ZXY,ZYX,ZYY,TX,TY --tol 0 --ptol 1e-9
gate cmpd mix_src/out.dat cyl_U/out.dat --label-a "mixed, TIDE SFF" --label-b "MT only" --comps ZXX,ZXY,ZYX,ZYY,TX,TY --tol 0 --ptol 1e-9
gate cmpd mix_src/out.dat tide_src/out.dat --label-a "mixed, TIDE SFF" --label-b "TIDE only" --comps Ex_Field --tol 1e-12 --ptol 1e-9
if "$PY" - tide_src/out.dat <<'EOF'
import sys
v = [abs(complex(float(r[-3]), float(r[-2]))) for r in (l.split() for l in open(sys.argv[1]))
     if len(r) > 3 and r[-4] == 'Ex_Field']
ok = len(v) == 2 and all(x > 0 and x == x and x < 1e30 for x in v)
print('%s  TIDE with the SFF (use b): |Ex| = %s' % ('PASS' if ok else 'FAIL', ', '.join('%.3e' % x for x in v)))
sys.exit(0 if ok else 1)
EOF
then :; else NFAIL=$((NFAIL+1)); fi
for f in mix_src/Primary1D.MT.s1.EGBERTKELBERT2012_MODEM.esoln mix_src/Primary1D.TIDE.s1.LWS.esoln \
         tide_src/Primary1D.s1.LWS.esoln; do
    if [ -f $f ]; then echo "PASS  primary output: $f"; else echo "FAIL  no $f"; NFAIL=$((NFAIL+1)); fi
done
echo "--- refusals"
refused r_all_bare     "$SPH" "$DU"   nl_all_bare.nl   "&forward: SFF = .true. needs primary_model primary_field"
refused r_tide_nosrc   "$SPH" "$DMIX" nl_tide_nosrc.nl "TIDE transmitters: a computed primary needs a primary_source_file (use b)"
refused r_conflict     "$SPH" "$DMIX" nl_conflict.nl   "so the &forward_<type> groups must not set it too (found in &forward_mt)"
refused r_all_preset   "$SPH" "$DMIX" nl_all_preset.nl "the data also have TIDE transmitters"
refused r_tide_preset  "$SPH" "$DMIX" nl_tide_preset.nl "&forward_tide: preset = 'spherical_mt' is for MT transmitters"
refused r_mt_nosff     "$SPH" "$DU"   nl_mt_nosff.nl   "&forward_mt sets primary_normalization but not SFF"
refused r_preset_off   "$SPH" "$DU"   nl_mt_preset_off.nl "SFF = .false. contradicts preset = 'spherical_mt'"
refused r_preset_src   "$SPH" "$DU"   nl_mt_preset_src.nl "primary_source_file must be left out"
refused r_bad_preset   "$SPH" "$DU"   nl_bad_preset.nl "preset must be 'spherical_mt' or 'none'"
if run r_cart_preset "$CART" "$TESTDATA/Halfspace.rho" "$DC" nl_mt_preset.nl > /dev/null; then
    echo "FAIL  r_cart_preset: the Cartesian build ran preset = 'spherical_mt'"; NFAIL=$((NFAIL+1))
elif logjoin r_cart_preset/run.log | grep -qF "needs spherical coordinates, but this is a Cartesian build"; then
    echo "PASS  r_cart_preset stops: the Cartesian build refuses preset = 'spherical_mt'"
else
    echo "FAIL  r_cart_preset stopped without the expected message"; NFAIL=$((NFAIL+1))
fi
echo "--- the report"
chk cyl_U  "MT: 3 transmitter(s) -> secondary field formulation (SFF)"
chk cyl_U  "why: default for MT data in spherical coordinates in a -F job: the spherical_mt preset"
chk mix    "TIDE: 1 transmitter(s) -> its own source (no SFF)"
chk mix    "the SFF of a non-MT type is never assumed"
chk mix_src "TIDE: 1 transmitter(s) -> secondary field formulation (SFF)"
chk mix_src "source: tide_source_1mode.prm (use b, taken unmodified)"
chk hs_U_off "MT: 3 transmitter(s) -> legacy quasi-1D boundary conditions (no SFF)"
chk hs_U_off "why: &forward: SFF = .false."
chk hs_EK_none "&forward_mt, overrides the preset"
chk cyl_U_res "&forward_mt (= preset)"
chk hs_U_offkeys "note: ignored with SFF = .false.: primary_model"
chk cart_hs "why: default of the Cartesian build"
chk cyl_U_tmpl "Optional namelist section '&settings' was read!"
chk cyl_U_tmpl "Optional namelist section '&forward_mt' was read!"
same_dat hs_U_offkeys/out.dat hs_U_off/out.dat "hs_U, SFF = .false. with an ignored key vs SFF = .false."
echo "--- the -N templates"
tp() {  # tp <dir> <grep -E pattern> <expect: yes|no>
    if grep -qE -- "$2" $1/namelist.modem.nl 2>/dev/null; then h=yes; else h=no; fi
    if [ "$h" = "$3" ]; then echo "PASS  $1 template ($3): $2"
    else echo "FAIL  $1 template should $( [ $3 = yes ] && echo have || echo lack ): $2"; NFAIL=$((NFAIL+1)); fi
}
tp tmpl_sph  '^ *&forward_mt' yes
tp tmpl_sph  '^ +preset = "spherical_mt"' yes
tp tmpl_sph  '^ +SFF = \.true\.' no
tp tmpl_sph  '^ +primary_model *=' no
tp tmpl_cart '^ +preset = "spherical_mt"' no
tp tmpl_cart '^ +SFF = \.false\.' yes
same_dat cart_hs_tmpl/out.dat "$BASE/cart_hs.dat" "cart_hs, the Cartesian -N template vs baseline"

echo "##### T5.6 legacy and Cartesian runs equal the B1/B2 baselines"
for c in hs_U:sph_hs_U cyl_U:sph_cyl_U hs_E:sph_hs_E cyl_E:sph_cyl_E; do
    same_dat ${c%:*}_off/out.dat "$BASE/${c#*:}.dat" "${c%:*}, SFF = .false. vs baseline ${c#*:}"
done
same_dat cart_hs/out.dat  "$BASE/cart_hs.dat"  "cart_hs vs baseline"
same_dat cart_cyl/out.dat "$BASE/cart_cyl.dat" "cart_cyl vs baseline"

if [ "$TC" = intel ] && [ -d "$B/step5" ]; then
    echo "##### ifx vs gnu (data, off-diagonal rel <= 1e-4: the solver tolerance, as in Steps 1-2)"
    for c in hs_U hs_E hs_EK cyl_EK cyl_U hs_EK_none mix mix_src tide_src; do
        if cmpd $c/out.dat "$B/step5/$c/out.dat" --label-a ifx --label-b gnu --tol 1e-4 --ptol 0.01 > $c.ifxgnu.txt; then
            echo "PASS  $c ifx vs gnu (off-diagonal $(grep -o 'GATE (off-diagonal Z / tipper rel max [0-9.e+-]*' $c.ifxgnu.txt | grep -o 'rel max .*'))"
        else echo "FAIL  $c ifx vs gnu"; cat $c.ifxgnu.txt; NFAIL=$((NFAIL+1)); fi
    done
fi

echo
if [ $NFAIL -eq 0 ]; then echo "run_step5 ($TC): all gates passed"; else echo "run_step5 ($TC): $NFAIL gate(s) FAILED"; exit 1; fi
