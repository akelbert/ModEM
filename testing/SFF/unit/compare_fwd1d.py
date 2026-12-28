#!/usr/bin/env python3
"""Compare FWD1D output files: Primary1D (ModEM) vs standalone FWD1D (global1d).

usage: compare_fwd1d.py [--values] <tol> <fileA> <fileB> [<fileA> <fileB> ...]

File types, by extension:
  .esoln   Fortran unformatted sequential (4-byte record markers): the header
           record must be identical byte for byte, except its first 20 bytes
           (the version field: since Step 8, the tag saying where the field came
           from); every real or complex record is compared numerically.
  other    ASCII (.hfield, .efield, .surface, .qresp): the non-numeric tokens
           must be identical, the numeric ones are compared numerically.
With --values (.esoln written by different writers, e.g. ModEM's
write_solnVectorMTX vs FWD1D): the header record need only agree in the
period and mode counts and the grid sizes, and block headers in omega and the
period and mode indices; the version string, mode names and origin are labels
that the two writers spell differently.
The measure is normwise per record (per file for ASCII):
max|a-b| / max|b|. Prints one line per pair; exit status 1 if any pair is
above tol or does not match structurally.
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
        m = int.from_bytes(data[p + 4 + n:p + 8 + n], 'little')
        if m != n:
            raise ValueError('%s: bad record marker at byte %d' % (path, p))
        p += 8 + n
    return out


def rel(a, b):
    s = np.max(np.abs(b)) if b.size else 0.0
    d = np.max(np.abs(a - b)) if a.size else 0.0
    return d / s if s > 0 else d


def cmp_esoln(fa, fb, values=False):
    ra, rb = records(fa), records(fb)
    if len(ra) != len(rb):
        return None, 'record count %d vs %d' % (len(ra), len(rb))
    if values:
        if ra[0][20:44] != rb[0][20:44]:      # nPer, nMode, nx, ny, nz, nzAir
            return None, 'header sizes differ'
    elif ra[0][20:] != rb[0][20:]:           # the version field (the tag) may differ
        return None, 'header record differs'
    worst, nrec = 0.0, 0
    for i in range(1, len(ra)):
        a, b = ra[i], rb[i]
        if len(a) != len(b):
            return None, 'record %d length %d vs %d' % (i, len(a), len(b))
        if len(a) == 8 + 4 + 4 + 20:            # omega, iFreq, iMode, ModeName
            if (a[8:16] if values else a[8:]) != (b[8:16] if values else b[8:]):
                return None, 'block header %d differs' % i
            worst = max(worst, rel(np.frombuffer(a[:8], '<f8'), np.frombuffer(b[:8], '<f8')))
            continue
        # dx/dy/dz are real(8); field arrays are complex(8): either way f8
        worst = max(worst, rel(np.frombuffer(a, '<f8'), np.frombuffer(b, '<f8')))
        nrec += 1
    return worst, '%d records' % nrec


NUM = re.compile(r'^[-+]?(\d+\.?\d*|\.\d+)([eEdD][-+]?\d+)?$')


def cmp_ascii(fa, fb):
    ta = open(fa).read().split()
    tb = open(fb).read().split()
    if len(ta) != len(tb):
        return None, 'token count %d vs %d' % (len(ta), len(tb))
    na, nb = [], []
    for x, y in zip(ta, tb):
        if NUM.match(x) and NUM.match(y):
            na.append(float(x.replace('D', 'E').replace('d', 'e')))
            nb.append(float(y.replace('D', 'E').replace('d', 'e')))
        elif x != y:
            return None, 'token %r vs %r' % (x, y)
    return rel(np.array(na), np.array(nb)), '%d numbers' % len(na)


def main():
    args = sys.argv[1:]
    values = args[0] == '--values'
    if values:
        args = args[1:]
    tol = float(args[0])
    files = args[1:]
    bad = 0
    for fa, fb in zip(files[0::2], files[1::2]):
        try:
            if fa.endswith('.esoln'):
                r, info = cmp_esoln(fa, fb, values)
            else:
                r, info = cmp_ascii(fa, fb)
        except (OSError, ValueError) as e:
            r, info = None, str(e)
        if r is None:
            print('FAIL  %-60s %s' % (fa.split('/')[-1], info))
            bad += 1
        else:
            ok = r <= tol
            bad += 0 if ok else 1
            print('%s  %-60s rel %.2e (%s)' % ('PASS' if ok else 'FAIL', fa.split('/')[-1], r, info))
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
