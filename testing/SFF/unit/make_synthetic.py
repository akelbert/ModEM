#!/usr/bin/env python3
"""Synthetic data with errors (Step 6 tests: -g, -I) from a ModEM data file.

usage: make_synthetic.py <pred.dat> <out.dat> [--error 0.02] [--noise] [--seed 1]

For every impedance block line (Full_Impedance), the error is set to
error * sqrt(|ZXY| |ZYX|) of its site and period (the usual ModEM error floor).
With --noise, Gaussian noise of that standard deviation is added to the real and
imaginary parts (seeded: the same file every time). Other lines are copied.
"""
import argparse
import math
import random


def main():
    p = argparse.ArgumentParser()
    p.add_argument('pred'); p.add_argument('out')
    p.add_argument('--error', type=float, default=0.02)
    p.add_argument('--noise', action='store_true')
    p.add_argument('--seed', type=int, default=1)
    a = p.parse_args()
    lines = open(a.pred).read().split('\n')
    # |ZXY|, |ZYX| per (period, site)
    off = {}
    for l in lines:
        t = l.split()
        if len(t) >= 11 and t[7] in ('ZXY', 'ZYX') and not l.startswith(('#', '>')):
            off.setdefault((t[0], t[1]), {})[t[7]] = math.hypot(float(t[8]), float(t[9]))
    rng = random.Random(a.seed)
    out = []
    for l in lines:
        t = l.split()
        if len(t) >= 11 and t[7] in ('ZXX', 'ZXY', 'ZYX', 'ZYY') and not l.startswith(('#', '>')):
            z = off[(t[0], t[1])]
            err = a.error * math.sqrt(z['ZXY'] * z['ZYX'])
            re, im = float(t[8]), float(t[9])
            if a.noise:
                re += rng.gauss(0.0, err); im += rng.gauss(0.0, err)
            out.append(' '.join(t[:8]) + '  %15.6E %15.6E %15.6E' % (re, im, err))
        else:
            out.append(l)
    open(a.out, 'w', newline='\n').write('\n'.join(out))


if __name__ == '__main__':
    main()
