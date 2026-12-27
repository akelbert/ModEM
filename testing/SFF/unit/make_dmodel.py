#!/usr/bin/env python3
"""A smooth model perturbation (Step 6 tests: -A J, -S, -g).

usage: make_dmodel.py <model.rho> <out.rho> [amplitude] [--add]

Writes a ModEM model file (WS format, paramType LOGE) on the grid of model.rho whose
earth values are a perturbation of ln(rho): amplitude * a Gaussian blob centred
laterally in the grid at 1/3 of its earth depth (default amplitude 0.1). The header
line, the grid and the origin lines are copied; the air cells are not in the file.
With --add, writes model + perturbation instead (model.rho must be LOGE): the model
m0 + dm of a brute-force difference F(m0 + dm) - F(m0), to compare with J dm (-M).
"""
import math
import sys


def main():
    args = [x for x in sys.argv[1:] if x != '--add']
    add = '--add' in sys.argv[1:]
    fin, fout = args[0:2]
    a = float(args[2]) if len(args) > 2 else 0.1
    lines = open(fin).read().split('\n')
    h = lines[1].split()
    nx, ny, nz = int(h[0]), int(h[1]), int(h[2])
    toks = ' '.join(lines[2:]).split()
    n0 = nx + ny + nz
    if add and (len(h) < 5 or h[4].upper() != 'LOGE'):
        sys.exit('make_dmodel.py --add: the model must be LOGE')
    base = [float(t) for t in toks[n0:n0 + nx * ny * nz]] if add else None
    ic, jc, kc = (nx - 1) / 2.0, (ny - 1) / 2.0, nz / 3.0
    si, sj, sk = nx / 6.0, ny / 6.0, nz / 6.0
    out = []
    for k in range(nz):
        for j in range(ny):
            for i in range(nx - 1, -1, -1):          # the WS order: i = nx..1
                r2 = ((i - ic) / si) ** 2 + ((j - jc) / sj) ** 2 + ((k - kc) / sk) ** 2
                out.append(a * math.exp(-0.5 * r2) + (base[len(out)] if add else 0.0))
    hdr = '%d %d %d 0 LOGE' % (nx, ny, nz)
    title = 'model + perturbation' if add else 'model perturbation'
    res = ['# Step 6 %s (make_dmodel.py, amplitude %g)' % (title, a), hdr,
           ' '.join(toks[:nx]), ' '.join(toks[nx:nx + ny]), ' '.join(toks[nx + ny:n0])]
    for r in range(0, len(out), nx):
        res.append(' '.join('%.15e' % x for x in out[r:r + nx]))
    rest = toks[n0 + nx * ny * nz:]
    res.append(' '.join(rest[:3]))
    if len(rest) > 3:
        res.append(' '.join(rest[3:]))
    open(fout, 'w', newline='\n').write('\n'.join(res) + '\n')


if __name__ == '__main__':
    main()
