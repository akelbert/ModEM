#!/usr/bin/env python3
"""Move a spherical ModEM model (and optionally its data template) on the sphere.

The spherical .rho origin line holds (ox, oy, oz) = SW corner latitude and longitude in
degrees (verified on CylinderModel: ox + padding = first site latitude). By default the
region centre is moved to the equator (--to-lat 0) at the same longitude. The template's
lat/lon columns (GG_Lat GG_Lon and the X/Y columns, which hold degrees in spherical
templates) are shifted by the same amounts.

usage: shift_origin.py in.rho out.rho [--data in.dat out.dat] [--to-lat 0] [--to-lon LON]
"""
import argparse


def read_tokens_rho(lines):
    nx, ny, nz = (int(v) for v in lines[1].split()[:3])
    toks, i = [], 2
    while len(toks) < nx + ny + nz:
        toks += lines[i].split(); i += 1
    dx = [float(v) for v in toks[:nx]]
    dy = [float(v) for v in toks[nx:nx + ny]]
    return dx, dy


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("rho_in"); ap.add_argument("rho_out")
    ap.add_argument("--data", nargs=2, default=None)
    ap.add_argument("--to-lat", type=float, default=0.0)
    ap.add_argument("--to-lon", type=float, default=None)
    a = ap.parse_args()

    lines = open(a.rho_in).read().splitlines()
    dx, dy = read_tokens_rho(lines)
    # origin line = last line with exactly 3 numeric tokens
    io = max(i for i, l in enumerate(lines) if len(l.split()) == 3 and
             all(t.replace('.', '', 1).replace('-', '', 1).replace('e', '', 1).replace('+', '', 1).isdigit()
                 for t in l.split()))
    ox, oy, oz = (float(v) for v in lines[io].split())
    clat, clon = ox + sum(dx) / 2, oy + sum(dy) / 2
    # round the shift to 1e-3 deg so the 3-decimal site coordinates move exactly
    dlat = round(a.to_lat - clat, 3)
    dlon = 0.0 if a.to_lon is None else round(a.to_lon - clon, 3)
    lines[io] = "%.8f %.8f %g" % (ox + dlat, oy + dlon, oz)
    open(a.rho_out, "w").write("\n".join(lines) + "\n")
    print("centre (%.4f, %.4f) -> (%.4f, %.4f); dlat=%.6f dlon=%.6f" % (
        clat, clon, clat + dlat, clon + dlon, dlat, dlon))

    if a.data:
        out = []
        for l in open(a.data[0]).read().splitlines():
            if l.strip() and l[0] not in "#+>":
                r = l.split()
                lat, lon = float(r[2]) + dlat, float(r[3]) + dlon
                X, Y = float(r[4]) + dlat, float(r[5]) + dlon
                l = "%s %s %8.3f %8.3f %12.3f %12.3f %12.3f %s %s" % (
                    r[0], r[1], lat, lon, X, Y, float(r[6]), r[7], " ".join(r[8:]))
            out.append(l)
        open(a.data[1], "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
