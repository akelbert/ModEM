#!/usr/bin/env python3
"""Rewrite a ModEM WS model file in another paramType (resistivity, as ModEM stores it).

    convert_rho_type.py <in.rho> <out.rho> <LOGE|LOG10|LINEAR>

The grid lines and the origin/rotation lines are copied; the values are converted
from the input's paramType and written with 17 significant digits.
"""
import math
import sys


def main():
    src, out, to = sys.argv[1], sys.argv[2], sys.argv[3].upper()
    lines = open(src).read().split('\n')
    h = lines[1].split()
    nx, ny, nz = int(h[0]), int(h[1]), int(h[2])
    frm = (h[4] if len(h) > 4 else 'LINEAR').upper()
    # the grid: the lines after the header up to nx+ny+nz numbers
    n, i = 0, 2
    while n < nx + ny + nz:
        n += len(lines[i].split()); i += 1
    grid_lines = lines[2:i]
    toks = ' '.join(lines[i:]).split()
    nv = nx * ny * nz
    vals, tail = toks[:nv], toks[nv:]
    ln_rho = {'LOGE': lambda x: x, 'LOG10': lambda x: x * math.log(10.0), 'LINEAR': math.log}[frm]
    put = {'LOGE': lambda x: x, 'LOG10': lambda x: x / math.log(10.0), 'LINEAR': math.exp}[to]
    with open(out, 'w') as f:
        f.write(lines[0] + ' (%s -> %s, convert_rho_type.py)\n' % (frm, to))
        f.write('%d %d %d 0 %s\n' % (nx, ny, nz, to))
        f.write('\n'.join(grid_lines) + '\n')
        p = 0
        for k in range(nz):
            f.write('\n')
            for j in range(ny):
                f.write(' '.join('%.17E' % put(ln_rho(float(vals[p + q]))) for q in range(nx)) + '\n')
                p += nx
        # origin (3 numbers) and rotation (1 number)
        f.write('\n' + ' '.join(tail[:3]) + '\n' + ' '.join(tail[3:4]) + '\n')


if __name__ == '__main__':
    main()
