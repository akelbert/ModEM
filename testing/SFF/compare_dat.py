#!/usr/bin/env python3
"""Compare two ModEM ASCII data files (impedance / tipper blocks) datum by datum.

Data are matched on (period, site code, component). For every component it prints the
max and median relative difference |a-b|/|b| of the complex value, the max phase
difference in degrees, and the worst sites. With --identical it checks that the two files
are textually identical and stops there (used for the regression gates).

usage: compare_dat.py a.dat b.dat [--label-a A --label-b B] [--identical]
                      [--sites code,code,...] [--tol REL] [--ptol DEG] [--worst N]
Field blocks (Ex_Field, ... : a transmitter name before the period) are read too, and
gated with the off-diagonal impedances and the tipper.
exit status: 0 if within --tol and --ptol (or identical), 1 otherwise.
"""
import argparse
import sys

import numpy as np


def read_dat(fn):
    d = {}
    with open(fn) as f:
        for line in f:
            if not line.strip() or line[0] in "#+>":
                continue
            r = line.split()
            try:
                float(r[0])
            except ValueError:
                # field blocks (Ex_Field, ...): tx period amplitude code <coordinates> comp real
                # imag err (templates repeat lat/lon in X/Y, ModEM's output does not)
                c = next(i for i, t in enumerate(r) if t.endswith("_Field"))
                d[(float(r[1]), r[3], r[c])] = complex(float(r[c + 1]), float(r[c + 2]))
                continue
            # period code lat lon X Y Z comp real imag err
            d[(float(r[0]), r[1], r[7])] = complex(float(r[8]), float(r[9]))
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("a"); ap.add_argument("b")
    ap.add_argument("--label-a", default="A"); ap.add_argument("--label-b", default="B")
    ap.add_argument("--identical", action="store_true")
    ap.add_argument("--sites", default="")
    ap.add_argument("--comps", default="")
    ap.add_argument("--tol", type=float, default=None)
    ap.add_argument("--ptol", type=float, default=None)
    ap.add_argument("--worst", type=int, default=3)
    a = ap.parse_args()

    if a.identical:
        same = open(a.a).read() == open(a.b).read()
        print("IDENTICAL" if same else "DIFFERENT", a.a, a.b)
        sys.exit(0 if same else 1)

    A, B = read_dat(a.a), read_dat(a.b)
    keys = sorted(set(A) & set(B))
    if a.sites:
        sel = set(a.sites.split(","))
        keys = [k for k in keys if k[1] in sel]
    if a.comps:
        sel = set(a.comps.split(","))
        keys = [k for k in keys if k[2] in sel]
    print("%s=%s  %s=%s  matched %d (only-A %d, only-B %d)" % (
        a.label_a, a.a, a.label_b, a.b, len(keys), len(set(A) - set(B)), len(set(B) - set(A))))
    worst_all = 0.0
    worst_ph = 0.0
    for comp in sorted({k[2] for k in keys}):
        ks = [k for k in keys if k[2] == comp]
        va = np.array([A[k] for k in ks]); vb = np.array([B[k] for k in ks])
        nz = np.abs(vb) > 0
        if not nz.any():
            print("  %-4s all-zero reference" % comp); continue
        rel = np.abs(va[nz] - vb[nz]) / np.abs(vb[nz])
        dph = np.degrees(np.abs(np.angle(va[nz] / vb[nz])))
        ksn = [k for k, z in zip(ks, nz) if z]
        order = np.argsort(rel)[::-1][:a.worst]
        worst = ", ".join("%s@%.3gs %.2e" % (ksn[i][1], ksn[i][0], rel[i]) for i in order)
        print("  %-4s n=%4d  rel max %.3e  median %.3e  dphase max %7.3f deg | worst: %s" % (
            comp, nz.sum(), rel.max(), np.median(rel), dph.max(), worst))
        if comp in ("ZXY", "ZYX", "TX", "TY") or comp.endswith("_Field"):
            worst_all = max(worst_all, rel.max())
            worst_ph = max(worst_ph, dph.max())
    ok = True
    if a.tol is not None:
        g = worst_all <= a.tol
        ok = ok and g
        print("GATE (off-diagonal Z / tipper rel max %.3e <= %.3e): %s" % (worst_all, a.tol, "PASS" if g else "FAIL"))
    if a.ptol is not None:
        g = worst_ph <= a.ptol
        ok = ok and g
        print("GATE (off-diagonal Z / tipper phase max %.3f <= %.3f deg): %s" % (worst_ph, a.ptol, "PASS" if g else "FAIL"))
    if a.tol is not None or a.ptol is not None:
        sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
