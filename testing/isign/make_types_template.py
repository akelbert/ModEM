#!/usr/bin/env python3
"""A ModEM data template with every MT data type, from a Full_Impedance template (V3).

  make_types_template.py <in.dat> <out.dat> <+|-> [--types T1,T2,...]

The periods and sites of <in.dat>'s first block, written as one block per type, each with
the header sign exp(<sign>i\\omega t) and zero values. Types (default all):
Full_Impedance, Off_Diagonal_Impedance, Full_Vertical_Components, Off_Diagonal_Rho_Phase,
Phase_Tensor. (Full_Interstation_TF needs reference sites; not here.)
"""
import argparse

COMPS = {
    'Full_Impedance': (['ZXX', 'ZXY', 'ZYX', 'ZYY'], True, '[mV/km]/[nT]'),
    'Off_Diagonal_Impedance': (['ZXY', 'ZYX'], True, '[mV/km]/[nT]'),
    'Full_Vertical_Components': (['TX', 'TY'], True, '[]'),
    'Off_Diagonal_Rho_Phase': (['RHOXY', 'PHSXY', 'RHOYX', 'PHSYX'], False, '[]'),
    'Phase_Tensor': (['PTXX', 'PTXY', 'PTYX', 'PTYY'], False, '[]'),
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('inp'); ap.add_argument('out'); ap.add_argument('sign', choices=['+', '-'])
    ap.add_argument('--types', default=','.join(COMPS))
    a = ap.parse_args()
    head, rows, seen, nblk = [], [], set(), 0
    for line in open(a.inp):
        if line.startswith('>'):
            if not rows:
                head.append(line.split(None, 1)[1].strip() if len(line.split()) > 1 else '')
            continue
        if line.startswith('#') or line.startswith('+') or not line.strip():
            if rows and line.startswith('#'):
                nblk += 1
            if nblk:
                break
            continue
        r = line.split()
        key = (r[0], r[1])
        if key not in seen:
            seen.add(key)
            rows.append(r[:7])
    orient, origin = head[3], head[4]
    periods = sorted({r[0] for r in rows}, key=float)
    sites = list(dict.fromkeys(r[1] for r in rows))
    with open(a.out, 'w', newline='\n') as f:
        for t in a.types.split(','):
            comps, cplx, units = COMPS[t]
            # each block: two comment lines, the transmitter type, the header
            f.write('# V3: %s, header sign %s\n' % (t, a.sign))
            f.write('# Period(s) Code GG_Lat GG_Lon X(m) Y(m) Z(m) Component %s Error\n+ MT\n'
                    % ('Real Imag' if cplx else 'Value'))
            f.write('> %s\n> exp(%si\\omega t)\n> %s\n> %s\n> %s\n> %d %d\n'
                    % (t, a.sign, units, orient, origin, len(periods), len(sites)))
            for r in rows:
                for c in comps:
                    v = '0.000000E+00 0.000000E+00' if cplx else '0.000000E+00'
                    f.write('%s %s\n' % (' '.join(r), '%s %s 1.000000E+00' % (c, v)))


if __name__ == '__main__':
    main()
