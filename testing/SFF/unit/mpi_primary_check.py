#!/usr/bin/env python3
"""T7.2: who computed which SFF primary in an MPI run (Step 7).

usage: mpi_primary_check.py <run.log> [--none]

Reads the worker lines
    node[NNN]: SFF: computed the primary of transmitter i, mode m in x s
    node[NNN]:  Solving the SFF problem for period    i: ... secs & mode #  m
and checks that each worker computed the primary of exactly the
(transmitter, mode) tasks it solved, each once, and that every task solved was
computed by the worker that solved it. Prints the count and the time per rank.
--none: pass if no primary was computed on demand (the legacy BCs, or a
primary from a file).
"""
import re
import sys
from collections import defaultdict

COMPUTED = re.compile(r'node\[(\d+)\]:\s*SFF: computed the primary of transmitter (\d+), mode (\d+) in\s+(\S+) s')
SOLVED = re.compile(r'node\[(\d+)\]:\s*Solving the SFF problem for period\s+(\d+):.*mode #\s*(\d+)')


def main():
    a = sys.argv[1:]
    text = open(a[0], errors='replace').read()
    computed = defaultdict(int)
    seconds = defaultdict(float)
    for m in COMPUTED.finditer(text):
        key = (int(m.group(1)), int(m.group(2)), int(m.group(3)))
        computed[key] += 1
        seconds[key[0]] += float(m.group(4))
    solved = {(int(m.group(1)), int(m.group(2)), int(m.group(3))) for m in SOLVED.finditer(text)}

    if '--none' in a:
        ok = not computed
        print('%s  %s: %d primaries computed on demand (expected none)'
              % ('PASS' if ok else 'FAIL', a[0], sum(computed.values())))
        return 0 if ok else 1

    twice = [k for k, n in computed.items() if n > 1]
    unsolved = sorted(set(computed) - solved)
    missing = sorted(solved - set(computed))
    tasks = {(t, m) for _, t, m in solved}
    ok = bool(solved) and not twice and not unsolved and not missing
    ranks = sorted({r for r, _, _ in computed})
    per_rank = ', '.join('rank %d: %d in %.3f s' % (r, sum(1 for k in computed if k[0] == r), seconds[r])
                         for r in ranks)
    print('%s  %s: %d (transmitter, mode) tasks; each worker computed the primaries of the tasks it '
          'solved, once each (%s)' % ('PASS' if ok else 'FAIL', a[0], len(tasks), per_rank))
    if twice:
        print('      computed more than once on a rank:', twice[:5])
    if unsolved:
        print('      computed but not solved on that rank:', unsolved[:5])
    if missing:
        print('      solved without computing its primary on that rank:', missing[:5])
    if not solved:
        print('      no SFF solves found in the log')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
