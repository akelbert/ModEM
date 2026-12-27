#!/usr/bin/env python3
"""T6.5: the misfit of a short NLCG inversion, iteration by iteration.

usage: nlcg_rms.py <name>_NLCG.log [--check] [--compare other_NLCG.log tol]

Reads the printf lines ('START: f=... m2=... rms=... lambda=...') of the log: the
starting value, and for each completed iteration (a 'Completed NLCG iteration' line)
the last value before it, which is the model the line search accepted. Prints the
sequence. --check: pass if the penalty f does not increase from one iteration to the
next at the same lambda, and the final rms is below the starting one.
--compare: pass if the rms sequences of the two logs agree to rel tol (another
toolchain, or MPI vs serial).
"""
import re
import sys

LINE = re.compile(r'^\s*(\S+):\s*f=\s*(\S+)\s+m2=\s*(\S+)\s+rms=\s*(\S+)\s+lambda=\s*(\S+)')


def iterations(path):
    seq, last = [], None
    for l in open(path):
        m = LINE.match(l)
        if m:
            last = (m.group(1), float(m.group(2)), float(m.group(4)), float(m.group(5)))
            if m.group(1) == 'START' and not seq:
                seq.append(last)
        elif 'Completed NLCG iteration' in l and last is not None:
            seq.append(last)
    return seq


def main():
    a = sys.argv[1:]
    seq = iterations(a[0])
    for i, (tag, f, rms, lam) in enumerate(seq):
        print('      iteration %2d (%-8s) f=%.6e rms=%.6f lambda=%.3e' % (i, tag, f, rms, lam))
    bad = 0
    if '--check' in a:
        if len(seq) < 2:
            print('FAIL  %s: no completed iteration' % a[0]); return 1
        for (t0, f0, r0, l0), (t1, f1, r1, l1) in zip(seq, seq[1:]):
            if l1 == l0 and f1 > f0 * (1 + 1e-12):
                bad += 1
        ok = bad == 0 and seq[-1][2] < seq[0][2]
        print('%s  NLCG: %d iterations, rms %.4f -> %.4f, the penalty never increases at a fixed lambda'
              % ('PASS' if ok else 'FAIL', len(seq) - 1, seq[0][2], seq[-1][2]))
        if not ok:
            return 1
    if '--compare' in a:
        i = a.index('--compare')
        other, tol = iterations(a[i + 1]), float(a[i + 2])
        n = min(len(seq), len(other))
        worst = max(abs(x[2] - y[2]) / abs(y[2]) for x, y in zip(seq[:n], other[:n]))
        ok = len(seq) == len(other) and worst <= tol
        print('%s  NLCG rms sequences: %d vs %d iterations, rel max %.2e (tol %.1e)'
              % ('PASS' if ok else 'FAIL', len(seq) - 1, len(other) - 1, worst, tol))
        if not ok:
            return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
