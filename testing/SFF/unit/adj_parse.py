#!/usr/bin/env python3
"""The results of ModEM's adjoint symmetry tests (-A J|L|P|Q|S) and the gradient test (-g).

usage: adj_parse.py <J|L|P|Q|S|g> <run.log> [tol]
       adj_parse.py same <test> <log a> <log b> [tol]

Prints one tab-separated line: status, the two numbers compared (the first
frequency for the per-frequency tests), the worst relative difference, and a
note. Exit status 0 for PASS (and INFO), 1 for FAIL.
  J        dot product #1 (d^T J m) vs #2 (m^T J^T d)
  L P Q S  per frequency, dot product #1 vs #2. #2 of L is printed complex
           (e^T L^T d): its real part is compared. Q is zero for impedance
           and tipper data (no direct dependence on the model): both zero is
           a PASS.
  g        f(m0+dm) - f(m0) vs df/dm|_{m0} x dm; the relative difference is
           |ratio - 1|.
  same     the numbers of two runs of one test (MPI vs serial): the worst
           relative difference over all of them.
The whole log is searched with whitespace that may span lines, because ifx
wraps list-directed output at 80 columns.
"""
import re
import sys

NUM = r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?'
CPLX = r'\(\s*(' + NUM + r')\s*,\s*(' + NUM + r')\s*\)'
DEFAULT_TOL = {'J': 1e-3, 'L': 1e-8, 'P': 1e-8, 'Q': 1e-8, 'S': 1e-6, 'g': 1e-3}


def num(s):
    return float(s.replace('D', 'E').replace('d', 'e'))


def values(test, text):
    """[(v1, v2), ...]: per frequency, or one pair for J and g."""
    text = re.sub(r'node\[\d+\]:', ' ', text)
    if test == 'J':
        v = [num(m.group(1)) for m in re.finditer(r'dot product #[12]:\s*(' + NUM + r')', text)]
        return [tuple(v[:2])] if len(v) >= 2 else []
    if test == 'g':
        a = re.search(r'f\(m0\+dm\) - f\(m0\):\s*(' + NUM + ')', text)
        b = re.search(r'df/dm\|_\{m0\} x dm:\s*(' + NUM + ')', text)
        return [(num(a.group(1)), num(b.group(1)))] if a and b else []
    pairs = {}
    pat = r'frequency #\s*(\d+)\s+dot product #([12]):\s*(?:' + CPLX + '|(' + NUM + '))'
    for m in re.finditer(pat, text):
        f, k = int(m.group(1)), int(m.group(2))
        v = num(m.group(3)) if m.group(3) is not None else num(m.group(5))   # real part
        pairs.setdefault(f, {})[k] = v
    return [(p[1], p[2]) for f, p in sorted(pairs.items()) if 1 in p and 2 in p]


def rel(a, b):
    if a == 0 and b == 0:
        return 0.0
    return abs(a - b) / max(abs(a), abs(b))


def main():
    a = sys.argv[1:]
    if a[0] == 'same':
        test, la, lb = a[1], a[2], a[3]
        tol = float(a[4]) if len(a) > 4 else 1e-8
        va, vb = values(test, open(la, errors='replace').read()), values(test, open(lb, errors='replace').read())
        if not va or len(va) != len(vb):
            print('FAIL\t\t\t\tthe two runs do not have the same numbers (%d vs %d)' % (len(va), len(vb)))
            return 1
        worst = max(max(rel(x[0], y[0]), rel(x[1], y[1])) for x, y in zip(va, vb))
        ok = worst <= tol
        print('%s\t%.10e\t%.10e\t%.2e\tvs the other run, tol %.0e' % ('PASS' if ok else 'FAIL', va[0][0], vb[0][0], worst, tol))
        return 0 if ok else 1
    test, log = a[0], a[1]
    tol = float(a[2]) if len(a) > 2 else DEFAULT_TOL[test]
    v = values(test, open(log, errors='replace').read())
    if not v:
        print('FAIL\t\t\t\tno result in the log')
        return 1
    if test == 'g':
        r = abs(v[0][0] / v[0][1] - 1) if v[0][1] != 0 else float('inf')
    else:
        r = max(rel(x, y) for x, y in v)
    note = '%d frequencies' % len(v) if test in 'LPQS' else ''
    if test == 'Q' and all(x == 0 and y == 0 for x, y in v):
        note = 'Q = 0 (no direct model dependence of these data)'
    ok = r <= tol
    print('%s\t%.10e\t%.10e\t%.2e\t%s; tol %.0e' % ('PASS' if ok else 'FAIL', v[0][0], v[0][1], r, note, tol))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
