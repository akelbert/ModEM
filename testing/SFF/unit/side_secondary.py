#!/usr/bin/env python3
"""T4.7: the Primary1D report's expected side errors vs the secondary field of the run.

usage: side_secondary.py <run dir>

The run must have the internal primary with primary_output = 'modem': it reads
<dir>/run.log (the report table: per period, the largest |Z(column)/Z(layered) - 1|
on the south, north, west and east sides), <dir>/out.esoln (the total field) and
<dir>/Primary1D.s1.EGBERTKELBERT2012_MODEM.esoln (the primary). The secondary field
E - E1D is measured at the surface on the tangential edges one cell in from each
side (the side itself is 0 by construction), as max |E_s| / max |E_p| over the
modes. For each period and side:
  predicted >= 10 %: pass if 0.4 <= measured / predicted <= 1.3 (the 1D-column
                     estimate is close at short periods; at periods whose
                     penetration depth is comparable to the domain the side
                     error is spread laterally and comes out up to 2x smaller);
  predicted <  1 %:  pass if measured < 5 % (the field of interior structure that
                     reaches the side is not in the prediction).
Exit status 1 if any check fails.
"""
import re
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


def blocks(path):
    r = records(path)
    nper, nmode, nx, ny, nz, nza = np.frombuffer(r[0][20:44], '<i4')
    out = []
    b = r[4:]
    for ib in range(nper * nmode):
        h, rx, ry = b[4 * ib], b[4 * ib + 1], b[4 * ib + 2]
        omega = np.frombuffer(h[:8], '<f8')[0]
        ex = np.frombuffer(rx, '<c16').reshape((nx, ny + 1, nz + 1), order='F')
        ey = np.frombuffer(ry, '<c16').reshape((nx + 1, ny, nz + 1), order='F')
        out.append((2 * np.pi / omega, ex, ey))
    return nx, ny, nza, out


def report(path):
    rows = {}
    pat = re.compile(r'^\s+([0-9.]+E[+-]\d+)\s+[0-9.]+\s+([0-9.]+)%\s+([0-9.]+)%\s+([0-9.]+)%\s+([0-9.]+)%')
    for line in open(path):
        m = pat.match(line)
        if m:
            rows[float(m.group(1))] = [float(m.group(g)) / 100 for g in range(2, 6)]
    return rows


def main():
    d = sys.argv[1]
    pred = report(d + '/run.log')
    if not pred:
        print('FAIL  T4.7 %s: no report table in run.log' % d)
        return 1
    nx, ny, k, bt = blocks(d + '/out.esoln')
    _, _, _, bp = blocks(d + '/Primary1D.s1.EGBERTKELBERT2012_MODEM.esoln')
    meas = {}
    for (T, ext, eyt), (_, exp_, eyp) in zip(bt, bp):
        sx = np.abs(ext[:, :, k] - exp_[:, :, k])
        sy = np.abs(eyt[:, :, k] - eyp[:, :, k])
        ref = max(np.abs(exp_[:, :, k]).max(), np.abs(eyp[:, :, k]).max())
        f = [sy[1, 2:-2].max(), sy[nx - 1, 2:-2].max(), sx[2:-2, 1].max(), sx[2:-2, ny - 1].max()]
        f = [x / ref for x in f]
        key = min(pred, key=lambda t: abs(t - T) / T)
        meas[key] = [max(a, b) for a, b in zip(meas.get(key, [0, 0, 0, 0]), f)]
    bad = 0
    for T in sorted(pred):
        for s, p, m in zip(('south', 'north', 'west', 'east'), pred[T], meas[T]):
            if p >= 0.10:
                ok = 0.4 <= m / p <= 1.3
            elif p < 0.01:
                ok = m < 0.05
            else:
                ok = True
            bad += 0 if ok else 1
            print('%s  T4.7 %s %9.2f s %-5s side: expected %6.1f %%, measured %6.1f %%'
                  % ('PASS' if ok else 'FAIL', d.split('/')[-1], T, s, 100 * p, 100 * m))
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
