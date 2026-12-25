#!/bin/bash
# Accuracy report for one run root (both toolchains): Cartesian & spherical vs analytic,
# spherical vs Cartesian, and gnu vs intel. Run from WSL: bash baseline_report.sh <run root>
H="$(cd "$(dirname "$0")" && pwd)"; R="$1"
C() { python3 "$H/compare_dat.py" --worst 2 "$@"; }
A() { python3 "$H/analytic_halfspace.py" "$@"; }
A "$H/data/cyl_cart_3per.dat"  "$R/analytic_cart.dat"
A "$H/data/cyl_sph_3per.dat"   "$R/analytic_sph.dat"
A "$H/data/cyl_sph_3per_E.dat" "$R/analytic_sph_E.dat"
for tc in gnu intel; do
  echo "############ $tc: halfspace vs analytic (B1, B2 vs B4)"
  C "$R/$tc/cart_hs/out.dat"  "$R/analytic_cart.dat"  --comps ZXY,ZYX --label-a cart --label-b analytic
  C "$R/$tc/sph_hs_U/out.dat" "$R/analytic_sph.dat"   --comps ZXY,ZYX --label-a sphU --label-b analytic
  C "$R/$tc/sph_hs_E/out.dat" "$R/analytic_sph_E.dat" --comps ZXY,ZYX --label-a sphE --label-b analytic
  echo "############ $tc: cylinder, spherical vs Cartesian (B2 vs B1)"
  C "$R/$tc/sph_cyl_U/out.dat" "$R/$tc/cart_cyl/out.dat" --label-a sphU --label-b cart
  C "$R/$tc/sph_cyl_E/out.dat" "$R/$tc/cart_cyl/out.dat" --label-a sphE --label-b cart
done
echo "############ gnu vs intel"
for c in cart_hs cart_cyl sph_hs_U sph_cyl_U sph_hs_E sph_cyl_E; do
  C "$R/gnu/$c/out.dat" "$R/intel/$c/out.dat" --label-a gnu --label-b intel --comps ZXY,ZYX | sed "s/^/[$c] /"
done
