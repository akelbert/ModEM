#!/usr/bin/env python3
"""Write an SFF raw-field data template with N modes (Tx_type SFF).

usage: make_sff_template.py <MT template.dat> <out.dat> <nmodes> <nsites> <period_s> [...]

Takes the first <nsites> sites (code, lat, lon, X, Y, Z) of an MT impedance
template and writes, for every mode and the components Ex, Ey, Bx, By, Bz, a
'+ SFF MODE nn' block at the given periods, in the format of
debug/sff_2mode.dat (zero values, error 1e13: a template for -F).
"""
import sys


def main():
    src, out, nmodes, nsites = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    periods = [float(p) for p in sys.argv[5:]]
    sites, seen = [], set()
    for line in open(src):
        if line[:1] in '#>+' or not line.strip():
            continue
        t = line.split()
        if t[1] not in seen:
            seen.add(t[1])
            sites.append(t[1:7])
        if len(sites) == nsites:
            break
    lat0 = sum(float(s[1]) for s in sites) / len(sites)
    lon0 = sum(float(s[2]) for s in sites) / len(sites)
    units = {'Ex_Field': '[V/m]', 'Ey_Field': '[V/m]', 'Bx_Field': '[T]', 'By_Field': '[T]', 'Bz_Field': '[T]'}
    with open(out, 'w') as f:
        for m in range(1, nmodes + 1):
            for comp in ('Ex_Field', 'Ey_Field', 'Bx_Field', 'By_Field', 'Bz_Field'):
                f.write('#  SFF raw-field template (mode %02d, %s)\n' % (m, comp))
                f.write('#  Period(s) Code GG_Lat GG_Lon X(m) Y(m) Z(m) Component Real Imag Error\n')
                f.write('+  SFF MODE %02d\n>  %s\n>  exp(-i\\omega t)\n>  %s\n>      0.00\n' % (m, comp, units[comp]))
                f.write('>  %10.3f %10.3f\n>  %6d %6d\n' % (lat0, lon0, len(periods), len(sites)))
                for p in periods:
                    for s in sites:
                        f.write('   %13.6E %15s %12s %12s %14s %14s %10s   %s    0.000000E+00    0.000000E+00'
                                '    1.000000E+13\n' % (p, s[0], s[1], s[2], s[3], s[4], s[5], comp))
    print('%s: %d modes x 5 components, %d periods, %d sites' % (out, nmodes, len(periods), len(sites)))


if __name__ == '__main__':
    main()
