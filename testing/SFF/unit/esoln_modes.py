#!/usr/bin/env python3
"""T3.4: the two preset modes have equal surface |E| at the region centre.

usage: esoln_modes.py <dump.esoln> [tol]

Reads a ModEM .esoln (Fortran unformatted; header, dx, dy, dz, then per
period and mode: block header, Ex, Ey, Ez on the edges). At the surface
(k = nzAir+1), takes mode 1's Ey (east) and mode 2's Ex (north) on the edges
nearest the lateral centre of the grid and reports |Ey1|/|Ex2| per period.
Exit status 1 if any |ratio - 1| > tol (default 1e-2).
"""
import sys

import numpy as np


def records(path):
    data = open(path, 'rb').read()
    out, p = [], 0
    while p < len(data):
        n = int.from_bytes(data[p:p + 4], 'little')
        out.append(data[p + 4:p + 4 + n])
        p += 8 + n
    return out


def main():
    path = sys.argv[1]
    tol = float(sys.argv[2]) if len(sys.argv) > 2 else 1e-2
    r = records(path)
    nper, nmode, nx, ny, nz, nza = np.frombuffer(r[0][20:44], '<i4')
    if nmode != 2:
        sys.exit('esoln_modes.py: needs 2 modes, the file has %d' % nmode)
    blocks = r[4:]
    k = nza          # 0-based index of the surface node layer (nzAir+1)
    i0, j0 = nx // 2, ny // 2
    bad = 0
    for ip in range(nper):
        b1 = blocks[(2 * ip) * 4:(2 * ip) * 4 + 4]
        b2 = blocks[(2 * ip + 1) * 4:(2 * ip + 1) * 4 + 4]
        omega = np.frombuffer(b1[0][:8], '<f8')[0]
        ey1 = np.frombuffer(b1[2], '<c16').reshape((nx + 1, ny, nz + 1), order='F')
        ex2 = np.frombuffer(b2[1], '<c16').reshape((nx, ny + 1, nz + 1), order='F')
        a = abs(ey1[i0, j0, k])
        b = abs(ex2[i0, j0, k])
        ratio = a / b
        ok = abs(ratio - 1) <= tol
        bad += 0 if ok else 1
        print('%s  T3.4 period %10.4f s: |Ey mode 1| / |Ex mode 2| at the centre = %.6f'
              % ('PASS' if ok else 'FAIL', 2 * np.pi / omega, ratio))
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
