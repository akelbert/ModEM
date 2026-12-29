#!/usr/bin/env python3
"""ModEM .esoln files (Fortran unformatted sequential, 4-byte record markers), as records.

  esoln_blocks.py tag <file> [expected]
      the header's 20-character version field (the tag); with `expected`, PASS/FAIL
  esoln_blocks.py same <a> <b> <label>
      the same grid and the same field blocks, byte for byte; the tags may differ
  esoln_blocks.py close <a> <b> <tol> <label> [--conj]
      the same grid and blocks, and the fields agree: max |a-b| / max |b| <= tol for
      every component of every block (all-zero components skipped); with --conj, conj(a)
      is compared with b (a field of the other time convention, ISIGN)
  esoln_blocks.py concat <all> <label> <part> [<part> ...]
      the parts (split files, esoln_output = 'PER_PERIOD' or 'PER_PERIOD_MODE') have the
      grid of <all>, and their field blocks, in the order given, are the blocks of <all>

The layout (ModEM's FileWriteInit and EfileWrite, ioAscii.f90): record 1 is the header
(version(20), nPer, nMode, nx, ny, nz, nzAir as int32, ox, oy, oz, rotdeg as float64);
records 2-4 are dx, dy, dz; then per (period, mode) one record (omega, iFreq, iMode,
ModeName(20)) and three records (Ex, Ey, Ez).
"""
import struct
import sys


def records(path):
    out = []
    with open(path, 'rb') as f:
        data = f.read()
    i = 0
    while i < len(data):
        (n,) = struct.unpack_from('<i', data, i)
        rec = data[i + 4:i + 4 + n]
        (m,) = struct.unpack_from('<i', data, i + 4 + n)
        if m != n:
            raise ValueError(f'{path}: record markers differ at byte {i} ({n} vs {m})')
        out.append(rec)
        i += 8 + n
    return out


def first_record(path):
    with open(path, 'rb') as f:
        (n,) = struct.unpack('<i', f.read(4))
        return f.read(n)


def header(recs):
    h = recs[0]
    version = h[:20].decode('latin-1')
    nper, nmode, nx, ny, nz, nzair = struct.unpack_from('<6i', h, 20)
    return version, nper, nmode, (nx, ny, nz, nzair), h[20 + 8:]   # grid part: no nPer/nMode


def blocks(recs):
    body = recs[4:]
    if len(body) % 4:
        raise ValueError('the field records are not in groups of 4')
    return [tuple(body[k:k + 4]) for k in range(0, len(body), 4)]


def main(argv):
    if len(argv) < 3:
        print(__doc__)
        return 2
    cmd = argv[1]
    if cmd == 'tag':
        v = first_record(argv[2])[:20].decode('latin-1').rstrip()
        if len(argv) > 3:
            want = argv[3]
            ok = (v == want)
            print(f"{'PASS' if ok else 'FAIL'}  {argv[2]}: header tag '{v}'" + ('' if ok else f" (expected '{want}')"))
            return 0 if ok else 1
        print(v)
        return 0
    if cmd == 'same':
        a, b, label = argv[2], argv[3], argv[4]
        ra, rb = records(a), records(b)
        ha, hb = header(ra), header(rb)
        ok = ha[1:] == hb[1:] and ra[1:4] == rb[1:4] and blocks(ra) == blocks(rb)
        if ok:
            print(f"PASS  {label}: the same field, byte for byte (tags '{ha[0].rstrip()}', '{hb[0].rstrip()}')")
            return 0
        nb = sum(1 for x, y in zip(blocks(ra), blocks(rb)) if x != y)
        print(f"FAIL  {label}: the files differ (header {ha[1:4]} vs {hb[1:4]}; {nb} block(s) differ)")
        return 1
    if cmd == 'close':
        import numpy as np
        a, b, tol, label = argv[2], argv[3], float(argv[4]), argv[5]
        conj = '--conj' in argv[6:]
        ra, rb = records(a), records(b)
        if header(ra)[1:] != header(rb)[1:] or ra[1:4] != rb[1:4]:
            print(f'FAIL  {label}: the files are on different grids or hold different blocks')
            return 1
        r = 0.0
        for x, y in zip(blocks(ra), blocks(rb)):
            for cx, cy in zip(x[1:], y[1:]):
                u, v = np.frombuffer(cx, dtype='<c16'), np.frombuffer(cy, dtype='<c16')
                if conj:
                    u = np.conj(u)
                if np.abs(v).max() > 0:
                    r = max(r, np.abs(u - v).max() / np.abs(v).max())
        ok = r <= tol
        print(f"{'PASS' if ok else 'FAIL'}  {label}: max |{'conj(a)' if conj else 'a'}-b|/max|b| per component = {r:.2e} (tol {tol:g})")
        return 0 if ok else 1
    if cmd == 'concat':
        allf, label, parts = argv[2], argv[3], argv[4:]
        ra = records(allf)
        ha = header(ra)
        want = blocks(ra)
        got = []
        for p in parts:
            rp = records(p)
            hp = header(rp)
            if hp[3:] != ha[3:] or rp[1:4] != ra[1:4]:
                print(f'FAIL  {label}: {p} is on another grid')
                return 1
            bp = blocks(rp)
            if hp[1] * hp[2] != len(bp):
                print(f'FAIL  {label}: {p} says {hp[1]} x {hp[2]} blocks but has {len(bp)}')
                return 1
            got += bp
        ok = (got == want)
        print(f"{'PASS' if ok else 'FAIL'}  {label}: {len(parts)} files, {len(got)} blocks"
              + (' = the single file, byte for byte' if ok else f' vs {len(want)} in the single file: they differ'))
        return 0 if ok else 1
    print(__doc__)
    return 2


if __name__ == '__main__':
    sys.exit(main(sys.argv))
