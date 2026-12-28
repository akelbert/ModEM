#!/usr/bin/env python3
"""Edits a global1d harmonic source .prm (as Primary1D.source.prm), for the T8.2 mismatches.

  source_prm_edit.py <in.prm> <out.prm> drop-period <k>   leave out the k-th period (1-based)
  source_prm_edit.py <in.prm> <out.prm> keep-modes <n>    keep only the first n modes per period

The file: a "Format: harmonic periods P modes M degree L" line, then one block per (period,
mode), periods outer: a "linear degree L period T secs mode m" line, a column line, and
(L+1)^2 coefficient lines; blocks are separated by blank lines.
"""
import re
import sys


def parse(path):
    with open(path) as f:
        text = f.read()
    lines = text.splitlines()
    head = lines[0]
    blocks, cur = [], None
    for ln in lines[1:]:
        if ln.lower().startswith('linear'):
            cur = [ln]
            blocks.append(cur)
        elif cur is not None and ln.strip():
            cur.append(ln)
    return head, blocks


def main(argv):
    if len(argv) != 5:
        print(__doc__)
        return 2
    src, out, op, k = argv[1], argv[2], argv[3], int(argv[4])
    head, blocks = parse(src)
    m = re.search(r'periods\s+(\d+)\s+modes\s+(\d+)', head, re.I)
    nper, nmode = int(m.group(1)), int(m.group(2))
    if len(blocks) != nper * nmode:
        raise SystemExit(f'{src}: {len(blocks)} blocks, expected {nper} x {nmode}')
    keep = []
    for ip in range(nper):
        for im in range(nmode):
            b = blocks[ip * nmode + im]
            if op == 'drop-period' and ip + 1 == k:
                continue
            if op == 'keep-modes' and im + 1 > k:
                continue
            keep.append(b)
    if op == 'drop-period':
        nper -= 1
    elif op == 'keep-modes':
        nmode = k
    else:
        raise SystemExit(f'unknown operation {op}')
    head = re.sub(r'periods\s+\d+\s+modes\s+\d+', f'periods {nper} modes {nmode}', head, flags=re.I)
    with open(out, 'w', newline='\n') as f:
        f.write(head + '\n')
        for b in keep:
            f.write('\n' + '\n'.join(b) + '\n')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))
