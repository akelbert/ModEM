#!/usr/bin/env python3
"""T5.3: the field magnitude and sign of the SFF default against Cartesian, and the
'none' / 'modem' normalization ratio.

usage: surface_e.py cart <sph.esoln> <cart.esoln> <hs_sph.esoln> <hs_cart.esoln> [rtol] [ptol_deg]
       surface_e.py norm <none.esoln> <modem.esoln> [tol]

cart: all four files on the same cell layout (the (EK) spherical twins of the Cartesian
      models). The two runs scale their sources differently (Cartesian: E = 1 at the top of
      the air; SFF: the primary's own scale, close to a fixed H), so the absolute surface E
      differs by 1 + C_local/d_air, period by period. Compared instead: the dominant
      tangential component's surface / top-of-air ratio. On the halfspace pair, sph/cart of
      that ratio is the spherical air geometry alone, a constant (gate: spread <= 0.2 %).
      On the anomaly pair, divided by that constant, at the corner cells 5 in from the sides:
      pass if the east corners (column = the 1D model) are within rtol (default 0.03) and
      ptol (default 2 deg), and every corner has a positive real part (the same sign). The
      west corners sit on the 10 ohm-m side, which the side-median primary misfits; their
      deviation is printed, not gated (the boundary report's warning).
norm: the primary scale of 'modem' is 1/(i omega mu0 G), G = (3/2) sqrt(3/(4 pi)) d_air
      (d_air: the air column of the grid, from the file's dz). The SFF is linear in the
      primary, so E('none') / E('modem') must be i omega mu0 G on every edge; pass if the
      largest relative deviation is <= tol (default 1e-8).
"""
import math
import sys

import numpy as np

MU0 = 4e-7 * math.pi


def records(path):
    data = open(path, 'rb').read()
    out, p = [], 0
    while p < len(data):
        n = int.from_bytes(data[p:p + 4], 'little')
        out.append(data[p + 4:p + 4 + n])
        p += 8 + n
    return out


def read(path):
    r = records(path)
    nper, nmode, nx, ny, nz, nza = (int(v) for v in np.frombuffer(r[0][20:44], '<i4'))
    dz = np.frombuffer(r[3], '<f8')
    blocks = []
    for ib in range(nper * nmode):
        h = r[4 + 4 * ib]
        omega = np.frombuffer(h[:8], '<f8')[0]
        name = h[16:36].decode().strip()
        ex = np.frombuffer(r[5 + 4 * ib], '<c16').reshape((nx, ny + 1, nz + 1), order='F')
        ey = np.frombuffer(r[6 + 4 * ib], '<c16').reshape((nx + 1, ny, nz + 1), order='F')
        ez = np.frombuffer(r[7 + 4 * ib], '<c16')
        blocks.append((omega, name, ex, ey, ez))
    return nx, ny, nza, dz, blocks


def transfer(blocks, k, i, j, ib):
    """Surface over top-of-air field of the dominant component at cell (i, j): independent of
    how the source is scaled (Cartesian: E = 1 at the top; SFF: the primary's own scale)."""
    _, name, ex, ey, _ = blocks[ib]
    f = ey if name.startswith('Ey') else ex
    return f[i, j, k] / f[i, j, 0]


def cart(a):
    fs, fc, hs, hc = a[:4]
    rtol = float(a[4]) if len(a) > 4 else 0.03
    ptol = float(a[5]) if len(a) > 5 else 2.0
    S, C, HS, HC = read(fs), read(fc), read(hs), read(hc)
    nx, ny = S[0], S[1]
    if any((X[0], X[1]) != (nx, ny) for X in (C, HS, HC)):
        print('FAIL  T5.3 the files have different cell layouts')
        return 1
    # the halfspace pair: the ratio of the transfers is the spherical air geometry alone
    # (about (a + d_air) / a), the same at every cell, period and mode
    cells = [(5, 5), (5, ny - 5), (nx - 5, 5), (nx - 5, ny - 5)]
    g = np.array([transfer(HS[4], HS[2], i, j, b) / transfer(HC[4], HC[2], i, j, b)
                  for b in range(len(HS[4])) for i, j in cells])
    g0 = np.mean(g)
    spread = np.max(np.abs(g / g0 - 1))
    bad = 0 if spread <= 2e-3 else 1
    print('%s  T5.3 halfspace: sph/cart surface-over-top-of-air E = %.4f (geometry), spread %.1e'
          % ('PASS' if not bad else 'FAIL', abs(g0), spread))
    # the anomaly model: gate where the side column equals the 1D model (east, j = ny - 5);
    # the west side (10 ohm-m against the 100 ohm-m primary) carries the SFF side error
    for b, (om, name, *_rest) in enumerate(S[4]):
        if name != C[4][b][1]:
            print('FAIL  T5.3 mode %s vs %s' % (name, C[4][b][1]))
            bad += 1
            continue
        r = {c: transfer(S[4], S[2], *c, b) / transfer(C[4], C[2], *c, b) / g0 for c in cells}
        east = np.array([r[c] for c in cells if c[1] == ny - 5])
        west = np.array([r[c] for c in cells if c[1] == 5])
        mag = np.max(np.abs(np.abs(east) - 1))
        ph = np.max(np.degrees(np.abs(np.angle(east))))
        same = bool(np.all(np.array(list(r.values())).real > 0))
        ok = mag <= rtol and ph <= ptol and same
        bad += 0 if ok else 1
        print('%s  T5.3 %9.2f s mode %-2s: east corners |r| - 1 %.2e, phase %.2f deg; same sign %s'
              ' | west corners (side error, not gated) %.2e, %.2f deg'
              % ('PASS' if ok else 'FAIL', 2 * math.pi / om, name, mag, ph, same,
                 np.max(np.abs(np.abs(west) - 1)), np.max(np.degrees(np.abs(np.angle(west))))))
    return 1 if bad else 0


def norm(a):
    fn, fm = a[0], a[1]
    tol = float(a[2]) if len(a) > 2 else 1e-8
    _, _, _, dz, bn = read(fn)
    nx, ny, nza, _, bm = read(fm)
    d_air = float(np.sum(dz[:nza]))
    G = 1.5 * math.sqrt(3.0 / (4.0 * math.pi)) * d_air
    worst = 0.0
    for (om, name, exn, eyn, ezn), (_, _, exm, eym, ezm) in zip(bn, bm):
        f = 1j * om * MU0 * G
        for n, m in ((exn, exm), (eyn, eym), (ezn, ezm)):
            n = n.ravel(); m = m.ravel()
            if m.size == 0 or not np.any(m):
                continue
            nz = np.abs(m) > 1e-30 * np.abs(m).max()
            worst = max(worst, np.max(np.abs(n[nz] / m[nz] - f)) / abs(f))
    ok = worst <= tol
    print("%s  T5.3 E('none') / E('modem') = i omega mu0 G on every edge (d_air %.1f km): "
          "max rel deviation %.2e" % ('PASS' if ok else 'FAIL', d_air / 1e3, worst))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit({'cart': cart, 'norm': norm}[sys.argv[1]](sys.argv[2:]))
