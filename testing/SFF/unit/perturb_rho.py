#!/usr/bin/env python3
"""Add a deterministic lateral pattern to a ModEM model (WS format, any paramType).

usage: perturb_rho.py <in.rho> <out.rho> [amplitude]

Every earth cell gets ln(rho) + a * sin(1.7 i + 2.3 j + 0.9 k) (default a = 0.3),
so that the cells of every layer, its side cells included, take distinct values:
the median of the side cells (an even count) is then the mean of two different
values, and the volume mean differs from it. The header, the grid and the origin
lines are copied.
"""
import math
import sys


def main():
    fin, fout = sys.argv[1:3]
    a = float(sys.argv[3]) if len(sys.argv) > 3 else 0.3
    lines = open(fin).read().split('\n')
    h = lines[1].split()
    nx, ny, nz = int(h[0]), int(h[1]), int(h[2])
    ptype = (h[4] if len(h) > 4 else 'LINEAR').upper()
    toks = ' '.join(lines[2:]).split()
    n0 = nx + ny + nz
    vals = [float(t) for t in toks[n0:n0 + nx * ny * nz]]
    out = []
    p = 0
    for k in range(nz):
        for j in range(ny):
            for i in range(nx - 1, -1, -1):          # the WS order: i = nx..1
                d = a * math.sin(1.7 * (i + 1) + 2.3 * (j + 1) + 0.9 * (k + 1))
                v = vals[p]
                if ptype == 'LOGE':
                    v = v + d
                elif ptype == 'LOG10':
                    v = v + d / math.log(10.0)
                else:
                    v = v * math.exp(d)
                out.append(v)
                p += 1
    res = [lines[0], lines[1], ' '.join(toks[:nx]), ' '.join(toks[nx:nx + ny]), ' '.join(toks[nx + ny:n0])]
    for r in range(0, len(out), nx):
        res.append(' '.join('%.15e' % x for x in out[r:r + nx]))
    rest = toks[n0 + nx * ny * nz:]
    res.append(' '.join(rest[:3]))
    if len(rest) > 3:
        res.append(' '.join(rest[3:]))
    open(fout, 'w').write('\n'.join(res) + '\n')


if __name__ == '__main__':
    main()
