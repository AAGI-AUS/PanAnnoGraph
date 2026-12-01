#!/usr/bin/env python3
# Author: Kristina Gagalova
# Date: 2026-12-01
"""Where do single-base indels sit? Homopolymer context, split by place and by how many pieces carry them.

Sequencing and assembly errors pile up as 1-bp indels in homopolymer runs, and they are private to one assembly. Real indels also
favour runs (polymerase slippage), so a run is not proof of an error; the comparison that matters is between variants that several
assemblies share (independent assemblies do not make the same error) and variants carried by one.

    python scripts/indel_context.py results/genome/variants.tsv data/raw/rice/IRGSP_nipponbare.fasta
"""
import argparse
import sys
from collections import Counter, defaultdict


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf).upper()
    return seqs


def run_length(seq: str, p: int, base: str) -> int:
    """Length of the run of `base` in the reference that touches position p (the base at p, and the bases just before it)."""
    n = len(seq)
    right = 0
    while p + right < n and seq[p + right] == base:
        right += 1
    left = 0
    while p - 1 - left >= 0 and seq[p - 1 - left] == base:
        left += 1
    return left + right


def bucket(k: int) -> str:
    return "0-2" if k <= 2 else ("3" if k == 3 else ("4" if k == 4 else "5+"))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("variants")
    ap.add_argument("fasta")
    a = ap.parse_args(argv)
    fa = read_fasta(a.fasta)
    groups: dict = defaultdict(Counter)       # (place, sharing) -> run bucket -> count
    per_sample: dict = defaultdict(lambda: defaultdict(Counter))   # sample -> place -> bucket
    missing = 0
    with open(a.variants) as fh:
        ix = {c: i for i, c in enumerate(fh.readline().rstrip("\n").split("\t"))}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            kind = f[ix["kind"]]
            if kind not in ("INS", "DEL") or int(f[ix["ref_len"]]) + int(f[ix["alt_len"]]) != 1:
                continue
            seq = fa.get(f[ix["chrom"]])
            if seq is None:
                missing += 1
                continue
            base = (f[ix["ref"]] if kind == "DEL" else f[ix["alt"]]).upper()
            loc, cons = f[ix["location"]], f[ix["consequence"]]
            place = "CDS frameshift" if "frameshift" in cons else ("intron" if loc == "intron" else None)
            if place is None:
                continue
            b = bucket(run_length(seq, int(f[ix["start0"]]), base))
            single = int(f[ix["n_carrier_pieces"]]) == 1
            groups[(place, "carried by one piece" if single else "carried by several")][b] += 1
            if single:
                per_sample[f[ix["carrier_samples"]]][place][b] += 1

    def row(label, c):
        n = sum(c.values())
        if not n:
            return f"  {label:<44}{0:>9}"
        ge4 = (c["4"] + c["5+"]) / n * 100
        ge5 = c["5+"] / n * 100
        return f"  {label:<44}{n:>9}   run 0-2: {100*c['0-2']/n:4.1f}%  3: {100*c['3']/n:4.1f}%  4: {100*c['4']/n:4.1f}%  5+: {ge5:4.1f}%   (4 or longer: {ge4:4.1f}%)"

    print("## 1-bp indels, by place and by sharing: length of the reference homopolymer run they sit in")
    for place in ("intron", "CDS frameshift"):
        for sharing in ("carried by several", "carried by one piece"):
            print(row(f"{place}, {sharing}", groups[(place, sharing)]))
    print("\n## per sample: 1-bp indels that only this sample carries, share sitting in a run of 4 or longer")
    print(f"  {'sample':<14}{'intron n':>10}{'intron %':>10}{'CDS-fs n':>10}{'CDS-fs %':>10}")
    def ge4(c):
        n = sum(c.values()); return (n, (100 * (c['4'] + c['5+']) / n) if n else 0.0)
    for s in sorted(per_sample, key=lambda k: -sum(per_sample[k]["CDS frameshift"].values())):
        (ni, pi), (nc, pc) = ge4(per_sample[s]["intron"]), ge4(per_sample[s]["CDS frameshift"])
        print(f"  {s:<14}{ni:>10}{pi:>9.1f}%{nc:>10}{pc:>9.1f}%")
    if missing:
        print(f"\n  ({missing} indels skipped: sequence name not in the FASTA)", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
