#!/usr/bin/env python3
"""T4.2 reference for primary_model = 'average'.

    average_ref.py [--boundary] <model.rho> <Primary1D.model.prm> [tol]

Reads a spherical ModEM model (WS format: dx latitude and dy longitude widths in
degrees, dz in metres, origin line 'lat0 lon0 0'), computes the depth-averaged 1D
model independently of ModEM: in each earth layer the mean of ln(conductivity)
weighted by the true volumes of the spherical cells,
    V = (r_top^3 - r_bot^3)/3 * dlon * (sin lat_n - sin lat_s),  r = 6371 km - depth,
or, with --boundary (average_rule = 'boundary', the default rule), the median
of ln(conductivity) over the side cells of the layer (the outermost ring,
unweighted), and compares it with the layered model that the run wrote (Primary1D.model.prm:
layer bottoms in km and log10 resistivity). Pass if |log10 rho| differs by at
most tol (default 1e-12) and the layer bottoms agree to 1e-9 km.
"""
import math
import statistics
import sys

R = 6371.0e3


def read_rho(fname):
    lines = open(fname).read().split('\n')
    h = lines[1].split()
    nx, ny, nz, ptype = int(h[0]), int(h[1]), int(h[2]), (h[4] if len(h) > 4 else 'LINEAR').upper()
    toks = ' '.join(lines[2:]).split()
    p = 0
    dx = [float(t) for t in toks[p:p + nx]]; p += nx
    dy = [float(t) for t in toks[p:p + ny]]; p += ny
    dz = [float(t) for t in toks[p:p + nz]]; p += nz
    v = [[[0.0] * nz for _ in range(ny)] for _ in range(nx)]
    for k in range(nz):
        for j in range(ny):
            for i in range(nx - 1, -1, -1):       # the WS order: i = nx..1
                v[i][j][k] = float(toks[p]); p += 1
    ox, oy = float(toks[p]), float(toks[p + 1])
    return nx, ny, nz, ptype, dx, dy, dz, v, ox


def ln_sigma(val, ptype):
    # ModEM model files hold resistivity: LOGE = ln rho, LOG10 = log10 rho, LINEAR = rho
    if ptype == 'LOGE':
        return -val
    if ptype == 'LOG10':
        return -val * math.log(10.0)
    if ptype == 'LINEAR':
        return -math.log(val)
    raise SystemExit('unknown paramType ' + ptype)


def read_prm(fname):
    bottoms, logrho = [], []
    lines = open(fname).read().split('\n')
    for n, l in enumerate(lines):
        if l.strip().startswith('log degree 0 layer'):
            bottoms.append(float(l.split()[-1]))
            logrho.append(float(lines[n + 2].split()[2]))
    return bottoms, logrho


def main():
    args = sys.argv[1:]
    boundary = args[0] == '--boundary'
    if boundary:
        args = args[1:]
    model, prm = args[0:2]
    tol = float(args[2]) if len(args) > 2 else 1e-12
    nx, ny, nz, ptype, dx, dy, dz, v, ox = read_rho(model)
    lat = [ox]
    for d in dx:
        lat.append(lat[-1] + d)
    area = [[math.radians(dy[j]) * (math.sin(math.radians(lat[i + 1])) - math.sin(math.radians(lat[i])))
             for j in range(ny)] for i in range(nx)]
    bottoms, logrho = read_prm(prm)
    if len(bottoms) != nz:
        print('FAIL  T4.2 %s has %d layers, the model %d' % (prm, len(bottoms), nz))
        return 1
    z, worst, worstz, nvar = 0.0, 0.0, 0.0, 0
    for k in range(nz):
        rt, rb = R - z, R - z - dz[k]
        shell = (rt ** 3 - rb ** 3) / 3.0
        num = den = 0.0
        vals = set()
        for i in range(nx):
            for j in range(ny):
                w = shell * area[i][j]
                num += w * ln_sigma(v[i][j][k], ptype)
                den += w
                vals.add(v[i][j][k])
        nvar += len(vals) > 1
        if boundary:
            side = [ln_sigma(v[i][j][k], ptype) for i in range(nx) for j in range(ny)
                    if i in (0, nx - 1) or j in (0, ny - 1)]
            ref = -statistics.median(side) / math.log(10.0)
        else:
            ref = -(num / den) / math.log(10.0)      # log10 resistivity
        z += dz[k]
        worst = max(worst, abs(ref - logrho[k]))
        worstz = max(worstz, abs(z / 1e3 - bottoms[k]))
    ok = worst <= tol and worstz <= 1e-9
    print('%s  T4.2 depth average (%s rule) of %s (%s, %d of %d layers laterally varying) vs %s: '
          'max |d log10 rho| %.2e, max |d bottom| %.1e km'
          % ('PASS' if ok else 'FAIL', 'boundary' if boundary else 'volume', model.split('/')[-1], ptype, nvar, nz, prm, worst, worstz))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
