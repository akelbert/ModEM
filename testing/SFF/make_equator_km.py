#!/usr/bin/env python3
"""Make the (EK) variant: a Cartesian model and template as a spherical one at the equator,
with the same cell sizes in km.

The (E) variant (shift_origin.py) moves the (U) model to the equator but keeps its widths in
degrees, so its east-west cells are 1/cos(46 deg) = 1.4 times wider there than in the
Cartesian model, and the cylinder is 40 % wider. (EK) converts the Cartesian widths instead,
at R = 6371 km (111.195 km per degree), around the equator (on the CylinderModel grid the
domain spans |lat| <= 3.7 deg and the sites |lat| <= 1.8 deg, where cos(lat) >= 0.998): the
closest spherical twin of the Cartesian model. The values, the vertical grid and the paramType are copied as they are (both grids
index the same cells).

Template: the lines of the spherical template (for its header and line format), with each
site moved to the position of the same site code in the Cartesian template (X north, Y east,
in metres, from the Cartesian model origin), written with 6 decimals.

usage: make_equator_km.py cart.rho out.rho [--data sph_template.dat cart_template.dat out.dat]
                          [--lon0 -97.5]
"""
import argparse
import math

KM_PER_DEG = 6371.0 * math.pi / 180.0


def read_rho_layout(lines):
    nx, ny, nz = (int(v) for v in lines[1].split()[:3])
    toks, i = [], 2
    while len(toks) < nx + ny + nz:
        toks += lines[i].split(); i += 1
    dx = [float(v) for v in toks[:nx]]
    dy = [float(v) for v in toks[nx:nx + ny]]
    dz = [float(v) for v in toks[nx + ny:nx + ny + nz]]
    return nx, ny, nz, dx, dy, dz, i


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("rho_in"); ap.add_argument("rho_out")
    ap.add_argument("--data", nargs=3, default=None)
    ap.add_argument("--lon0", type=float, default=-97.5)
    a = ap.parse_args()

    lines = open(a.rho_in).read().splitlines()
    nx, ny, nz, dx, dy, dz, ibody = read_rho_layout(lines)
    # the origin line: the last line with 3 numbers
    io = max(i for i, l in enumerate(lines) if len(l.split()) == 3)
    cox, coy = (float(v) for v in lines[io].split()[:2])
    dxd = [d / 1e3 / KM_PER_DEG for d in dx]
    dyd = [d / 1e3 / KM_PER_DEG for d in dy]
    ox = -sum(dxd) / 2.0
    oy = a.lon0 - sum(dyd) / 2.0
    out = [lines[0], lines[1],
           " ".join("%.10f" % d for d in dxd), " ".join("%.10f" % d for d in dyd),
           " ".join("%g" % d for d in dz)]
    out += lines[ibody:io]
    out.append("%.10f %.10f 0" % (ox, oy))
    out += lines[io + 1:]
    open(a.rho_out, "w").write("\n".join(out) + "\n")
    print("(EK) model: lat %.4f..%.4f, lon %.4f..%.4f deg" % (ox, ox + sum(dxd), oy, oy + sum(dyd)))

    if a.data:
        sph_t, cart_t, out_t = a.data
        pos = {}
        for l in open(cart_t).read().splitlines():
            if l.strip() and l[0] not in "#+>":
                r = l.split()
                pos[r[1]] = (float(r[4]), float(r[5]))
        res = []
        for l in open(sph_t).read().splitlines():
            if l.strip() and l[0] not in "#+>":
                r = l.split()
                X, Y = pos[r[1]]
                lat = ox + (X - cox) / 1e3 / KM_PER_DEG
                lon = oy + (Y - coy) / 1e3 / KM_PER_DEG
                l = "%s %s %11.6f %11.6f %13.6f %13.6f %12.3f %s %s" % (
                    r[0], r[1], lat, lon, lat, lon, float(r[6]), r[7], " ".join(r[8:]))
            res.append(l)
        open(out_t, "w").write("\n".join(res) + "\n")


if __name__ == "__main__":
    main()
