#!/usr/bin/env python3
"""Write the analytic plane-wave impedance of a uniform halfspace in ModEM data format.

Uses the template's (period, site, component) lines, with ZXY = c and ZYX = -c, where
c = sqrt(i*omega*mu0*rho) in the exp(+i omega t) convention given by the template header,
converted to ModEM's practical units [mV/km]/[nT] (divide the SI impedance by mu0*1e3).
ZXX = ZYY = 0.

usage: analytic_halfspace.py template.dat out.dat --rho 100
"""
import argparse
import cmath
import math

MU0 = 4e-7 * math.pi


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("template"); ap.add_argument("out")
    ap.add_argument("--rho", type=float, default=100.0)
    a = ap.parse_args()
    out = []
    for l in open(a.template).read().splitlines():
        if l.strip() and l[0] not in "#+>":
            r = l.split()
            w = 2 * math.pi / float(r[0])
            c = cmath.sqrt(1j * w * MU0 * a.rho) / (MU0 * 1e3)
            z = {"ZXY": c, "ZYX": -c}.get(r[7], 0j)
            l = " ".join(r[:8] + ["%.6E" % z.real, "%.6E" % z.imag, r[10]])
        out.append(l)
    open(a.out, "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
