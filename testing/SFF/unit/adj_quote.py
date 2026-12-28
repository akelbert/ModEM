"""Quote the result output of the -A / -g matrix logs, grouped by toolchain, form, config.

usage: python adj_quote.py <gnu adjmat dir> <intel adjmat dir> <out.md>
"""
import os, re, sys

KEEP = re.compile(
    r"Running job|I am a (SERIAL|PARALLEL)|Symmetry test for|dot product|"
    r"Compute f\(m0|Compute df/dm|f\(m0\)|f\(m0\+dm\)|df/dm\|_\{m0\}|Total derivative|"
    r"Forward configuration, per transmitter|transmitter\(s\) ->|^\s+why:|"
    r"Error|MPI_ABORT|errorcode|does not work yet")
TESTS = [("J", "-A J: J and J^T"), ("Q", "-A Q: Q and Q^T"), ("L", "-A L: L and L^T"),
         ("P", "-A P: P and P^T"), ("S", "-A S: S^-1 and S^-T"),
         ("g", "-g at solver tolerance 1e-10"), ("gdef", "-g at the default tolerance 1e-7")]
FORMS = ["MF", "SP", "SP2"]
CONFIGS = [("cart_cart", "Cartesian"), ("sph_on", "spherical, SFF on (default)"),
           ("sph_off", "spherical, SFF = .false.")]
MODES = [("ser", "serial"), ("mpi", "MPI, 3 ranks")]


def extract(path, whole=False):
    with open(path, encoding="utf-8", errors="replace") as f:
        lines = [l.rstrip("\r\n").rstrip() for l in f]
    if whole:
        return [l for l in lines]
    out = []
    inblock = False
    for i, l in enumerate(lines):
        if "Forward configuration, per transmitter" in l:
            inblock = True
        if inblock:
            out.append(l)
            if "The resolved configuration is written" in l:
                inblock = False
            continue
        if KEEP.search(l):
            out.append(l)
            if "with command line options" in l and i + 1 < len(lines):
                out.append(lines[i + 1].rstrip())
            # ifx wraps output at 80 columns: keep a wrapped label such as " [e^T L^T d]"
            if i + 1 < len(lines) and re.fullmatch(r" \[[^\]]*\]", lines[i + 1]):
                out.append(lines[i + 1])
    return out


def tsv(path):
    rows = {}
    if not os.path.exists(path):
        return rows
    with open(path, encoding="utf-8") as f:
        next(f)
        for l in f:
            c = l.rstrip("\r\n").split("\t")
            rows[(c[1], c[2], c[3], c[4])] = c
    return rows


def main():
    gnu, intel, outp = sys.argv[1:4]
    tool = [("gfortran + OpenMPI (WSL)", gnu, tsv(os.path.join(gnu, "results.tsv"))),
            ("ifx + Intel MPI (Windows)", intel, tsv(os.path.join(intel, "results.merged.tsv")))]
    md = []
    for tname, root, res in tool:
        md.append(f"### {tname}\n")
        for form in FORMS:
            for cfg, cname in CONFIGS:
                d = os.path.join(root, form, cfg)
                if not os.path.isdir(d):
                    continue
                md.append(f"#### {tname.split(' (')[0]} · {form} · {cname}\n")
                if form == "MF" and cfg != "cart_cart":
                    for mode, mname in MODES:
                        p = os.path.join(d, mode, "F.log")
                        md.append(f"{mname}, `-F` (the refusal), the whole log, `{form}/{cfg}/{mode}/F.log`:\n")
                        md.append("```text\n" + "\n".join(extract(p, whole=True)) + "\n```\n")
                    for mode, _ in MODES:
                        r = res.get((form, cfg, mode, "refusal"))
                        if r:
                            md.append(f"Verdict ({mode} refusal): {r[5]}, {r[9]}.\n")
                    continue
                for t, tlabel in TESTS:
                    md.append(f"**{tlabel}**\n")
                    for mode, mname in MODES:
                        p = os.path.join(d, mode, t + ".log")
                        md.append(f"{mname} (`{form}/{cfg}/{mode}/{t}.log`):\n")
                        if os.path.exists(p):
                            md.append("```text\n" + "\n".join(extract(p)) + "\n```\n")
                        else:
                            md.append("_no log_\n")
                    key = "g_default" if t == "gdef" else t
                    verd = []
                    for mode in ("ser", "mpi", "mpi_vs_ser"):
                        r = res.get((form, cfg, mode, key))
                        if r:
                            st = r[5]
                            if st == "FAIL" and form == "MF" and key == "J" and mode != "mpi_vs_ser":
                                st = "KNOWN"
                            verd.append(f"{mode.replace('_', ' ')} {st} (rel {r[8]})")
                    if verd:
                        md.append("Verdict: " + "; ".join(verd) + ".\n")
    with open(outp, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(md))


main()
