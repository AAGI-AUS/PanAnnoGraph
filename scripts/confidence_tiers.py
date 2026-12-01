#!/usr/bin/env python3
# Author: Kristina Gagalova
# Date: 2026-12-01
"""Confidence tiers for the high-impact variants (frameshift, stop gained/lost, start lost, splice donor/acceptor), and a gene-by-sample table.

The evidence behind the rules (rice run, 12 samples besides the reference; see docs/CONFIDENCE.md and docs/DECISIONS.md D-030, D-031):
  * a variant carried by two or more independent assemblies is not an error of one assembly                          -> tier high
  * a variant carried by almost all the other samples (default: all but one) is most likely a feature of the reference -> reference_like
  * a private variant is judged against its own sample:
        indel_excess  the sample has more than FACTOR x the cohort median of (private 1-bp intron indels per private SNV)
        snv_excess    the sample has more than FACTOR x the cohort median number of private SNVs
    private indel in an indel_excess sample  -> tier low
    any other private variant                -> tier medium (its sample's flags are in the `sample_flags` column)
  snv_excess does NOT lower the tier (it did in version 1; `--strict` restores that): a sample with many private SNVs and a normal indel balance looks
  like a distinct lineage with no close relative in the set, not like a noisy assembly.

    python scripts/confidence_tiers.py results/genome/variants.tsv --outdir results/genome

Writes   sample_quality.tsv      one row per sample
         high_impact_tiers.tsv   one row per high-impact variant, with tier, reference_like and sample_flags
         gene_lof_matrix.tsv     one row per gene that has any high-impact variant, one column per sample; each cell is the best evidence that sample has:
                                   H  a high-tier variant carried by 2 or more samples (not reference-like)
                                   R  only reference-like variants (carried by nearly all the other samples: the reference's allele differs)
                                   M  a private variant, sample ordinary           L  a private indel in an indel_excess sample           .  none
                                 (when a sample has several, the first of H, R, M, L in that order is shown)
Nothing is removed: the tier is a label, the choice of filter is yours.
"""
import argparse
import statistics
import sys
from collections import Counter, defaultdict

HIGH = ["splice_acceptor_variant", "splice_donor_variant", "stop_gained", "frameshift_variant", "stop_lost", "start_lost"]
INDELS = ("INS", "DEL", "DELINS")
RANK = {"H": 0, "R": 1, "M": 2, "L": 3}


def high_class(consequence: str):
    for t in HIGH:
        if t in consequence:
            return t
    return None


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("variants")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--factor", type=float, default=2.0, help="how many times the cohort median counts as an excess (default 2)")
    ap.add_argument("--strict", action="store_true", help="first version of the rule: snv_excess also lowers every private variant to low")
    ap.add_argument("--reference-like-min", type=int, help="carried by at least this many samples counts as reference_like (default: all samples but one)")
    a = ap.parse_args(argv)

    # ---- pass 1: per-sample counts
    total: Counter = Counter()
    priv_snv: Counter = Counter()
    priv_intron_indel1: Counter = Counter()
    priv_cds_fs1: Counter = Counter()
    with open(a.variants) as fh:
        ix = {c: i for i, c in enumerate(fh.readline().rstrip("\n").split("\t"))}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            samples = f[ix["carrier_samples"]].split(",")
            for s in samples:
                total[s] += 1
            if len(samples) != 1:
                continue
            s, kind = samples[0], f[ix["kind"]]
            if kind == "SNV":
                priv_snv[s] += 1
            elif kind in ("INS", "DEL") and int(f[ix["ref_len"]]) + int(f[ix["alt_len"]]) == 1:
                if f[ix["location"]] == "intron":
                    priv_intron_indel1[s] += 1
                if "frameshift" in f[ix["consequence"]]:
                    priv_cds_fs1[s] += 1
    samples = sorted(total)
    ratio = {s: 100 * priv_intron_indel1[s] / priv_snv[s] if priv_snv[s] else 0.0 for s in samples}
    med_snv = statistics.median(priv_snv[s] for s in samples)
    med_ratio = statistics.median(ratio[s] for s in samples)
    indel_excess = {s: ratio[s] > a.factor * med_ratio for s in samples}
    snv_excess = {s: priv_snv[s] > a.factor * med_snv for s in samples}
    ref_like_min = a.reference_like_min or (len(samples) - 1)

    # ---- pass 2: tier the high-impact variants
    counts: dict = defaultdict(Counter)
    ref_like_n: Counter = Counter()
    by_sample: dict = defaultdict(Counter)
    matrix: dict = {}          # gene -> {sample: best code}
    cols = ["gene", "id", "chrom", "start1", "kind", "ref", "alt", "consequence", "protein", "carrier_samples", "n_carrier_samples", "tier",
            "reference_like", "sample_flags"]
    with open(a.variants) as fh, open(f"{a.outdir}/high_impact_tiers.tsv", "w") as out:
        ix = {c: i for i, c in enumerate(fh.readline().rstrip("\n").split("\t"))}
        out.write("\t".join(cols) + "\n")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            cls = high_class(f[ix["consequence"]])
            if cls is None:
                continue
            carriers = f[ix["carrier_samples"]].split(",")
            gene = f[ix["gene"]]
            flags, ref_like = "-", "-"
            if len(carriers) >= 2:
                tier = "high"
                ref_like = "yes" if len(carriers) >= ref_like_min else "no"
                code = "R" if ref_like == "yes" else "H"
                for c_ in carriers:
                    by_sample[c_]["high"] += 1
                if ref_like == "yes":
                    ref_like_n[cls] += 1
            else:
                s = carriers[0]
                is_indel = f[ix["kind"]] in INDELS
                low = (is_indel and indel_excess[s]) or (a.strict and snv_excess[s])
                tier = "low" if low else "medium"
                code = "L" if low else "M"
                flags = ",".join(n for n, d in (("indel_excess", indel_excess), ("snv_excess", snv_excess)) if d[s]) or "-"
                by_sample[s][tier] += 1
            counts[cls][tier] += 1
            row = matrix.setdefault(gene, {})
            for c_ in carriers:
                if c_ not in row or RANK[code] < RANK[row[c_]]:
                    row[c_] = code
            out.write("\t".join([gene, f[ix["id"]], f[ix["chrom"]], f[ix["start1"]], f[ix["kind"]], f[ix["ref"]], f[ix["alt"]],
                                 f[ix["consequence"]], f[ix["protein"]], f[ix["carrier_samples"]], str(len(carriers)), tier, ref_like, flags]) + "\n")

    with open(f"{a.outdir}/gene_lof_matrix.tsv", "w") as out:
        out.write("gene\t" + "\t".join(samples) + "\n")
        for gene, row in matrix.items():
            out.write(gene + "\t" + "\t".join(row.get(s, ".") for s in samples) + "\n")

    with open(f"{a.outdir}/sample_quality.tsv", "w") as out:
        out.write("sample\tvariants\tprivate_snv\tprivate_intron_indel_1bp\tintron_indels_per_100_private_snv\tprivate_cds_frameshift_1bp\t"
                  "indel_excess\tsnv_excess\thigh_impact_shared\thigh_impact_private_medium\thigh_impact_private_low\n")
        for s in sorted(samples, key=lambda s: -ratio[s]):
            out.write(f"{s}\t{total[s]}\t{priv_snv[s]}\t{priv_intron_indel1[s]}\t{ratio[s]:.1f}\t{priv_cds_fs1[s]}\t"
                      f"{'yes' if indel_excess[s] else 'no'}\t{'yes' if snv_excess[s] else 'no'}\t"
                      f"{by_sample[s]['high']}\t{by_sample[s]['medium']}\t{by_sample[s]['low']}\n")

    print(f"## samples (cohort medians: {med_snv:,.0f} private SNVs; {med_ratio:.1f} private 1-bp intron indels per 100 private SNVs; excess = more than {a.factor:g}x)")
    print(f"  {'sample':<13}{'private SNVs':>13}{'indels/100 SNVs':>17}   {'high-impact: shared':>20}{'private ordinary':>17}{'private low':>12}   flags")
    for s in sorted(samples, key=lambda s: -ratio[s]):
        fl = ", ".join(n for n, d in (("indel_excess", indel_excess), ("snv_excess", snv_excess)) if d[s]) or "-"
        print(f"  {s:<13}{priv_snv[s]:>13,}{ratio[s]:>17.1f}   {by_sample[s]['high']:>20,}{by_sample[s]['medium']:>17,}{by_sample[s]['low']:>12,}   {fl}")
    print("\n## high-impact variants by tier   (high = two or more samples carry it; low = a private indel in an indel_excess sample; medium = every other private one)"
          + ("   [--strict: snv_excess also lowers]" if a.strict else ""))
    print(f"  {'':<26}{'high':>9}{'(reference-like)':>18}{'medium':>9}{'low':>9}{'total':>9}")
    tot = Counter()
    for cls in HIGH:
        c = counts[cls]
        if not c:
            continue
        print(f"  {cls:<26}{c['high']:>9,}{ref_like_n[cls]:>18,}{c['medium']:>9,}{c['low']:>9,}{sum(c.values()):>9,}")
        tot.update(c)
    print(f"  {'all':<26}{tot['high']:>9,}{sum(ref_like_n.values()):>18,}{tot['medium']:>9,}{tot['low']:>9,}{sum(tot.values()):>9,}")
    print(f"  (reference-like = carried by {ref_like_min} or more of the {len(samples)} samples)")
    cell = Counter(code for row in matrix.values() for code in row.values())
    print(f"\n## gene_lof_matrix.tsv: {len(matrix):,} genes with a high-impact variant; sample-gene cells H {cell['H']:,}  R {cell['R']:,}  M {cell['M']:,}  L {cell['L']:,}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
