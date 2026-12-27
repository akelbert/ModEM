#!/usr/bin/env python3
"""T6.3: J dm (-M) against the brute-force difference F(m0 + dm) - F(m0), datum by datum.

usage: jm_vs_fd.py <jm.dat> <f1.dat> <f0.dat> [tol]

For each impedance component, the largest |J dm - (F1 - F0)| over its data, relative
to the largest |F1 - F0| of that component. Gated on the off-diagonal components:
pass if each is <= tol (default 0.01; the second-order term of a small dm).
"""
import sys


def read(path):
    out = {}
    for l in open(path):
        t = l.split()
        if len(t) >= 11 and not l.startswith(('#', '>')) and t[7].startswith(('Z', 'T')):
            out[(t[0], t[1], t[7])] = complex(float(t[8]), float(t[9]))
    return out


def main():
    jm, f1, f0 = (read(p) for p in sys.argv[1:4])
    tol = float(sys.argv[4]) if len(sys.argv) > 4 else 0.01
    comps = sorted({k[2] for k in jm})
    bad = 0
    for c in comps:
        keys = [k for k in jm if k[2] == c]
        fd = {k: f1[k] - f0[k] for k in keys}
        scale = max(abs(v) for v in fd.values())
        err = max(abs(jm[k] - fd[k]) for k in keys) / scale
        gated = c in ('ZXY', 'ZYX', 'TX', 'TY')
        ok = err <= tol or not gated
        bad += not ok
        print('%s  %s: |J dm - (F(m0+dm) - F(m0))| / max|dF| = %.2e over %d data%s'
              % ('PASS' if ok else 'FAIL', c, err, len(keys), '' if gated else ' (not gated)'))
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
