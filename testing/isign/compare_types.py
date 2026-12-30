#!/usr/bin/env python3
"""Compare two ModEM data files block by block, every data type (V3).

  compare_types.py <a.dat> <b.dat> <tol> [--conj] [--label L]

Data are matched on (type, period, site, component). Per (type, component): max |a - b| over
the max |b| of that component (complex types: a and b complex; real types: the value). With
--conj, b is taken to the other time convention first: complex values conjugated, phases
(PHS*) negated (a phase is arg Z in the file's convention); the other real values (apparent
resistivity, the phase tensor) are compared as they are.
Prints one line per (type, component) and a summary line; exit 0 if all within tol.
"""
import argparse
import sys


def read(fn):
    d, t, cplx = {}, None, None
    for line in open(fn):
        if line.startswith('>'):
            w = line[1:].split()
            if t is None and w:
                t = w[0]       # the first header line of a block: the type
            continue
        if line.startswith('#'):
            cplx = 'Imag' in line
            t = None
            continue
        if line.startswith('+') or not line.strip():
            continue
        r = line.split()
        try:
            float(r[0])
        except ValueError:
            r = r[1:]          # a transmitter name first (field blocks)
        if cplx:
            v = complex(float(r[8]), float(r[9]))
        else:
            v = float(r[8])
        d[(t, r[0], r[1], r[7])] = (v, cplx)
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('a'); ap.add_argument('b'); ap.add_argument('tol', type=float)
    ap.add_argument('--conj', action='store_true'); ap.add_argument('--label', default='')
    o = ap.parse_args()
    A, B = read(o.a), read(o.b)
    if set(A) != set(B):
        print('FAIL  %s: the files hold different data (%d vs %d; %d in one only)'
              % (o.label, len(A), len(B), len(set(A) ^ set(B))))
        return 1
    groups = {}
    for k, (vb, cplx) in B.items():
        va = A[k][0]
        if o.conj and cplx:
            vb = vb.conjugate()
        elif o.conj and k[3].startswith('PHS'):
            vb = -vb
        g = groups.setdefault((k[0], k[3]), [0.0, 0.0])
        g[0] = max(g[0], abs(va - vb)); g[1] = max(g[1], abs(vb))
    worst, bad = 0.0, 0
    for (t, c), (dmax, bmax) in sorted(groups.items()):
        r = dmax / bmax if bmax > 0 else dmax
        worst = max(worst, r)
        ok = r <= o.tol
        bad += not ok
        print('  %-4s %-26s %-6s max|a-b|/max|b| = %.2e' % ('ok' if ok else 'BAD', t, c, r))
    print('%s  %s: %d components, worst %.2e (tol %g)%s'
          % ('PASS' if not bad else 'FAIL', o.label, len(groups), worst, o.tol,
             ', b conjugated' if o.conj else ''))
    return 0 if not bad else 1


if __name__ == '__main__':
    sys.exit(main())
