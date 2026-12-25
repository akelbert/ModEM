#!/usr/bin/env python3
"""Make a reduced ModEM data template (fewer periods and sites) for fast tests.

Keeps the periods whose 0-based indices are given in --periods. Keeps the sites on the
central N-S and E-W profiles (every --stride-th site) plus the four corners, which are
the "near-1D" sites. Site codes are 'iii-jjj' grid indices, identical in the Cartesian
and spherical CylinderModel templates, so the reduced files stay comparable code by code.

usage: make_reduced_template.py in.dat out.dat [--periods 0,2,4] [--stride 2]
"""
import argparse


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("infile")
    ap.add_argument("outfile")
    ap.add_argument("--periods", default="0,2,4")
    ap.add_argument("--stride", type=int, default=2)
    a = ap.parse_args()

    with open(a.infile) as f:
        lines = f.read().splitlines()

    # Header: comment lines, '+' / '>' block lines; the last '>' line holds "nPer nSites".
    nhead = 0
    while nhead < len(lines) and lines[nhead][:1] in "#+>":
        nhead += 1
    head, body = lines[:nhead], [l for l in lines[nhead:] if l.strip()]

    rows = [l.split() for l in body]
    periods = sorted({float(r[0]) for r in rows})
    keep_per = {periods[int(i)] for i in a.periods.split(",")}
    ij = [tuple(int(v) for v in r[1].split("-")) for r in rows]
    imax = max(i for i, _ in ij); jmax = max(j for _, j in ij)
    ic, jc = (imax + 1) // 2, (jmax + 1) // 2

    def keep_site(i, j):
        if (i, j) in {(1, 1), (1, jmax), (imax, 1), (imax, jmax)}:
            return True
        return (i == ic and (j - 1) % a.stride == 0) or (j == jc and (i - 1) % a.stride == 0)

    out = [l for l, r, (i, j) in zip(body, rows, ij)
           if float(r[0]) in keep_per and keep_site(i, j)]
    nsites = len({r.split()[1] for r in out})
    head[-1] = "> %d %d" % (len(keep_per), nsites)
    with open(a.outfile, "w") as f:
        f.write("\n".join(head + out) + "\n")
    print("%s: %d periods, %d sites, %d data lines" % (a.outfile, len(keep_per), nsites, len(out)))


if __name__ == "__main__":
    main()
