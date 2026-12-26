#!/usr/bin/env python3
"""Write the analytic plane-wave impedance of a uniform halfspace in ModEM data format.

Uses the template's (period, site, component) lines, with ZXY = c and ZYX = -c, where
c = sqrt(i*omega*mu0*rho) in the exp(+i omega t) convention given by the template header,
converted to ModEM's practical units [mV/km]/[nT] (divide the SI impedance by mu0*1e3).
ZXX = ZYY = 0.

With --prm layered.prm (a global1d layered model: layer bottom depths in km,
log10 resistivity; the last layer is the bottom halfspace), c is instead the
plane-wave impedance of the layered earth, by the standard recursion from the
bottom up.

usage: analytic_halfspace.py template.dat out.dat [--rho 100 | --prm layered.prm]
"""
import argparse
import cmath
import math

MU0 = 4e-7 * math.pi


def read_layered_prm(path):
    """(bottom depths in m, resistivities) of a global1d layered .prm"""
    depths, rhos, lines = [], [], open(path).read().splitlines()
    for i, l in enumerate(lines):
        if ' layer ' in l and l.split()[0] == 'log':
            depths.append(float(l.split('layer')[1].split()[0]) * 1e3)
            rhos.append(10 ** float(lines[i + 2].split()[2]))
    return depths, rhos


def layered_c(w, depths, rhos):
    """impedance E/H (ohm) of a layered earth, exp(+i w t), the last layer a halfspace"""
    k = [cmath.sqrt(1j * w * MU0 / r) for r in rhos]
    z = 1j * w * MU0 / k[-1]
    for n in range(len(rhos) - 2, -1, -1):
        h = depths[n] - (depths[n - 1] if n > 0 else 0.0)
        z0 = 1j * w * MU0 / k[n]
        t = cmath.tanh(k[n] * h)
        z = z0 * (z + z0 * t) / (z0 + z * t)
    return z


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("template"); ap.add_argument("out")
    ap.add_argument("--rho", type=float, default=100.0)
    ap.add_argument("--prm", default=None)
    a = ap.parse_args()
    if a.prm:
        depths, rhos = read_layered_prm(a.prm)
    out = []
    for l in open(a.template).read().splitlines():
        if l.strip() and l[0] not in "#+>":
            r = l.split()
            w = 2 * math.pi / float(r[0])
            if a.prm:
                c = layered_c(w, depths, rhos) / (MU0 * 1e3)
            else:
                c = cmath.sqrt(1j * w * MU0 * a.rho) / (MU0 * 1e3)
            z = {"ZXY": c, "ZYX": -c}.get(r[7], 0j)
            l = " ".join(r[:8] + ["%.6E" % z.real, "%.6E" % z.imag, r[10]])
        out.append(l)
    open(a.out, "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
