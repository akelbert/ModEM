#!/usr/bin/env python3
"""Write a laterally uniform layered model on the grid of a ModEM (WS) model.

usage: make_layered.py <grid.rho> <out.rho> <out.prm> [top_km:bottom_km:rho_ohmm ...]

The resistivity of each earth layer of the grid is taken at the layer's mid
depth from the profile (default: 100 ohm-m to 10 km, 1000 to 100 km, 30 to
410 km, 3 below). Writes the same model twice:
  out.rho  a ModEM WS model (LOGE: natural log of resistivity) on the grid
  out.prm  a global1d layered .prm: one layer per grid earth layer, its bottom
           depth in km and log10 resistivity, full double precision, so the
           layer interfaces are on the grid depths (Primary1D's requirement)
The core of the 1D model starts at the grid bottom, as for a ModEM model file.
"""
import math
import sys


def main():
    src, out_rho, out_prm = sys.argv[1:4]
    prof = [(0, 10, 100.0), (10, 100, 1000.0), (100, 410, 30.0), (410, 1e9, 3.0)]
    if len(sys.argv) > 4:
        prof = [tuple(float(x) for x in a.split(':')) for a in sys.argv[4:]]
    lines = open(src).read().splitlines()
    comment = lines[0]
    h = lines[1].split()
    nx, ny, nz = int(h[0]), int(h[1]), int(h[2])
    toks, i = [], 2
    while len(toks) < nx + ny + nz:
        toks += lines[i].split()
        i += 1
    dz = [float(t) for t in toks[nx + ny:nx + ny + nz]]
    # the origin and rotation lines: the last two non-empty lines
    tail = [l for l in lines if l.strip()][-2:]

    bottoms, rhos, z = [], [], 0.0
    for d in dz:
        mid = (z + d / 2) / 1e3
        rho = [r for (a, b, r) in prof if a <= mid < b][0]
        z += d
        bottoms.append(z / 1e3)
        rhos.append(rho)

    with open(out_rho, 'w') as f:
        f.write('# layered model on the grid of %s (make_layered.py)\n' % src.split('/')[-1])
        f.write('%d %d %d 0 LOGE\n' % (nx, ny, nz))
        for j in range(i - 2):
            f.write(lines[2 + j] + '\n')
        for k in range(nz):
            f.write('\n')
            v = '%.17E' % math.log(rhos[k])
            for _ in range(ny):
                f.write(' '.join([v] * nx) + '\n')
        f.write('\n' + tail[0] + '\n' + tail[1] + '\n')

    with open(out_prm, 'w') as f:
        f.write('Format: harmonic layers %d degree 0\n' % nz)
        for k in range(nz):
            f.write('\nlog degree 0 layer %.17e\n' % bottoms[k])
            f.write('l\tm\tvalue\tmin\tmax\n')
            f.write('0 0 %.17e  -1.0  1.0  const\n' % math.log10(rhos[k]))
    print('%s, %s: %d layers to %.3f km' % (out_rho, out_prm, nz, bottoms[-1]))


if __name__ == '__main__':
    main()
