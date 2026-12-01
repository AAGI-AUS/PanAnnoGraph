#!/usr/bin/env python3
# Author: Kristina Gagalova
# Date: 2026-12-01
"""Private 1-bp indels, per sample: how many, how they compare with intron indels, and whether they sit next to other differences.

Why: in the rice run, frameshifts carried by a single assembly were 2x more common than expected and concentrated in three samples. Two checks
that do not need the reads:
  * selection: real private frameshifts are filtered by selection, so in the CDS they should be rarer than private indels in introns.
    Errors do not care where they fall. The ratio CDS-frameshift / intron, compared BETWEEN samples, shows which samples look filtered.
  * clustering: a misaligned or badly assembled stretch leaves several differences close together in ONE sample; a real private mutation
    is usually alone. For each private 1-bp indel: is another variant of the same sample within 10 bp (and within 50 bp)? A private SNV is the baseline.

    python scripts/private_indels.py results/genome/variants.tsv
"""
import argparse
import sys
from bisect import bisect_left
from collections import defaultdict


def nearest_other(positions: list, p: int) -> int:
    """Distance from p to the closest other entry in the sorted list `positions` (which contains p itself); big if none."""
    i = bisect_left(positions, p)
    if i + 1 < len(positions) and positions[i + 1] == p:
        return 0
    best = 10 ** 9
    if i > 0:
        best = p - positions[i - 1]
    if i + 1 < len(positions):
        best = min(best, positions[i + 1] - p)
    return best


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("variants")
    a = ap.parse_args(argv)
    # per sample and class: [n, within 10 bp, within 50 bp]
    stats: dict = defaultdict(lambda: defaultdict(lambda: [0, 0, 0]))

    def flush(rows):
        if not rows:
            return
        pos: dict = defaultdict(list)
        for p, samples, *_ in rows:
            for s in samples:
                pos[s].append(p)
        for lst in pos.values():
            lst.sort()
        for p, samples, kind, one_bp, loc, cons, n_pieces in rows:
            if n_pieces != 1 or len(samples) != 1:
                continue
            s = samples[0]
            if kind in ("INS", "DEL") and one_bp:
                cls = "indel CDS-fs" if "frameshift" in cons else ("indel intron" if loc == "intron" else None)
            elif kind == "SNV":
                cls = "SNV"
            else:
                cls = None
            if cls is None:
                continue
            d = nearest_other(pos[s], p)
            t = stats[s][cls]
            t[0] += 1
            t[1] += d <= 10
            t[2] += d <= 50

    with open(a.variants) as fh:
        ix = {c: i for i, c in enumerate(fh.readline().rstrip("\n").split("\t"))}
        gene, rows = None, []
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[ix["gene"]] != gene:
                flush(rows)
                gene, rows = f[ix["gene"]], []
            rows.append((int(f[ix["start0"]]), f[ix["carrier_samples"]].split(","), f[ix["kind"]],
                         int(f[ix["ref_len"]]) + int(f[ix["alt_len"]]) == 1, f[ix["location"]], f[ix["consequence"]],
                         int(f[ix["n_carrier_pieces"]])))
        flush(rows)

    def pct(t, k):
        return f"{100 * t[k] / t[0]:5.1f}%" if t[0] else "    - "

    print("## per sample: private 1-bp indels, and how often another variant of the same sample lies close by")
    print(f"  {'sample':<13}{'CDS-fs n':>9}{'intron n':>9}{'CDS-fs/intron':>14}{'private SNVs':>13}   within 10 bp of another variant of the same sample:"
          f"{'CDS-fs':>9}{'intron indel':>14}{'SNV (baseline)':>16}")
    order = sorted(stats, key=lambda s: -stats[s]["indel CDS-fs"][0] / max(1, stats[s]["indel intron"][0]))
    for s in order:
        c, i, v = stats[s]["indel CDS-fs"], stats[s]["indel intron"], stats[s]["SNV"]
        ratio = f"{c[0] / i[0]:.2f}" if i[0] else "-"
        print(f"  {s:<13}{c[0]:>9}{i[0]:>9}{ratio:>14}{v[0]:>13}   {'':<51}{pct(c, 1):>9}{pct(i, 1):>14}{pct(v, 1):>16}")
    print("\n  Same, within 50 bp:")
    for s in order:
        c, i, v = stats[s]["indel CDS-fs"], stats[s]["indel intron"], stats[s]["SNV"]
        print(f"  {s:<13}{'':<50}{pct(c, 2):>9}{pct(i, 2):>14}{pct(v, 2):>16}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
