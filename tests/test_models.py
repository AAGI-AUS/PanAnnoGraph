import pytest

from panannograph import gff3
from panannograph.models import build_transcripts, locate, locate_gene

LABEL_TO_CLASS = {
    "synonymous_variant": "CDS", "missense_variant": "CDS", "stop_gained": "CDS", "stop_lost": "CDS",
    "start_lost": "CDS", "frameshift_variant": "CDS", "inframe_insertion": "CDS", "inframe_deletion": "CDS",
    "intron_variant": "intron", "5_prime_UTR_variant": "5UTR", "3_prime_UTR_variant": "3UTR", "intergenic_variant": "outside",
}


def txs_for(toy, gene):
    roots = gff3.find_roots(toy["gff3"], {gene})
    return build_transcripts(gff3.collect_descendants(toy["gff3"], roots)[gene])


def test_toy_transcripts_are_built(toy):
    (a,) = txs_for(toy, "TOY_gA")
    assert a.id == "TOY_gA.1" and a.strand == "+" and a.exons == [(30, 65), (85, 118)] and a.cds == [(50, 65), (85, 103)]
    (b,) = txs_for(toy, "TOY_gB")
    assert b.strand == "-" and b.cds_length() == 18


def test_derived_utrs_match_the_explicit_utr_features(toy):
    """The file has explicit UTR features for the toy genes; our exon-minus-CDS rule must agree base by base."""
    feats = list(gff3.iter_features(toy["gff3"]))
    for gene in ("TOY_gA", "TOY_gB"):
        (tx,) = txs_for(toy, gene)
        for f in feats:
            if f.type in ("five_prime_UTR", "three_prime_UTR") and any(p.startswith(gene) for p in f.parents):
                want = "5UTR" if f.type == "five_prime_UTR" else "3UTR"
                for p in range(f.start0, f.end0):
                    assert locate(tx, p, p + 1) == want, (gene, p)


def test_toy_truth_table_locations(toy):
    models = {g: txs_for(toy, g) for g in ("TOY_gA", "TOY_gB")}
    for line in open(toy["dir"] / "expected_variants.tsv").read().splitlines()[1:]:
        f = line.split("\t")
        start0, ref, alt, gene, cons = int(f[2]), f[3], f[4], f[6], f[7]
        end0 = start0 + (0 if ref == "-" else len(ref))
        got = locate_gene(models.get(gene, models["TOY_gA"]), start0, end0)
        assert got == LABEL_TO_CLASS[cons], (f[0], cons, got)


def test_variants_outside_both_genes(toy):
    for g in ("TOY_gA", "TOY_gB"):
        assert locate_gene(txs_for(toy, g), 128, 129) == "outside"


def test_boundaries_and_spans(toy):
    (a,) = txs_for(toy, "TOY_gA")
    assert locate(a, 50, 51) == "CDS" and locate(a, 49, 50) == "5UTR"          # CDS starts at 50
    assert locate(a, 64, 65) == "CDS" and locate(a, 65, 66) == "intron"         # exon 1 ends at 65
    assert locate(a, 63, 67) == "CDS+intron"                                     # a deletion across the boundary
    assert locate(a, 65, 65) == "CDS+intron"                                     # an insertion exactly at the boundary
    assert locate(a, 56, 56) == "CDS"                                            # an insertion inside the CDS
    assert locate(a, 0, 5) == "outside" and locate(a, 25, 35) == "outside+5UTR"


def test_isoforms_with_different_exons():
    """Like LOC_Os01g01050: isoform 2's exon 2 starts later, so a base can be CDS in one isoform and intron in the other."""
    lines = ["##gff-version 3"]
    def add(t, s, e, attrs, strand="+"):
        lines.append(f"chr1\tx\t{t}\t{s}\t{e}\t.\t{strand}\t.\t{attrs}")
    add("gene", 101, 400, "ID=G")
    add("mRNA", 101, 400, "ID=G.1;Parent=G"); add("mRNA", 101, 400, "ID=G.2;Parent=G")
    for tx, e2 in (("G.1", 201), ("G.2", 251)):
        add("exon", 101, 150, f"ID={tx}.e1;Parent={tx}"); add("exon", e2, 400, f"ID={tx}.e2;Parent={tx}")
        add("CDS", 121, 150, f"Parent={tx}"); add("CDS", e2, 380, f"Parent={tx}")
    import tempfile, os
    path = os.path.join(tempfile.mkdtemp(), "x.gff3")
    open(path, "w").write("\n".join(lines) + "\n")
    txs = build_transcripts(gff3.collect_descendants(path, gff3.find_roots(path, {"G"}))["G"])
    assert [t.id for t in txs] == ["G.1", "G.2"]
    assert locate_gene(txs, 119, 120) == "5UTR"            # same in both isoforms -> one word
    assert locate_gene(txs, 219, 220) == "G.1:CDS;G.2:intron"
    assert locate_gene(txs, 389, 390) == "3UTR"


def test_non_coding_transcript_and_gene_without_mrna():
    import tempfile, os
    path = os.path.join(tempfile.mkdtemp(), "nc.gff3")
    open(path, "w").write("##gff-version 3\n"
        "c\tx\tgene\t11\t60\t.\t+\t.\tID=N\n"
        "c\tx\tncRNA\t11\t60\t.\t+\t.\tID=N.1;Parent=N\n"
        "c\tx\texon\t11\t20\t.\t+\t.\tParent=N.1\nc\tx\texon\t41\t60\t.\t+\t.\tParent=N.1\n"
        "c\tx\tgene\t101\t120\t.\t-\t.\tID=D\n"
        "c\tx\tCDS\t101\t120\t.\t-\t0\tParent=D\n")
    (n,) = build_transcripts(gff3.collect_descendants(path, gff3.find_roots(path, {"N"}))["N"])
    assert not n.coding and locate(n, 12, 13) == "exon" and locate(n, 30, 31) == "intron"
    (d,) = build_transcripts(gff3.collect_descendants(path, gff3.find_roots(path, {"D"}))["D"])
    assert d.id == "D" and locate(d, 105, 106) == "CDS"


def test_utr_sides_flip_with_strand():
    import tempfile, os
    path = os.path.join(tempfile.mkdtemp(), "s.gff3")
    rows = []
    for strand, g in (("+", "P"), ("-", "M")):
        rows += [f"c\tx\tgene\t1\t100\t.\t{strand}\t.\tID={g}", f"c\tx\tmRNA\t1\t100\t.\t{strand}\t.\tID={g}.1;Parent={g}",
                 f"c\tx\texon\t1\t100\t.\t{strand}\t.\tParent={g}.1", f"c\tx\tCDS\t31\t70\t.\t{strand}\t0\tParent={g}.1"]
    open(path, "w").write("##gff-version 3\n" + "\n".join(rows) + "\n")
    out = {}
    for g in "PM":
        (t,) = build_transcripts(gff3.collect_descendants(path, gff3.find_roots(path, {g}))[g])
        out[g] = (locate(t, 5, 6), locate(t, 90, 91))
    assert out["P"] == ("5UTR", "3UTR") and out["M"] == ("3UTR", "5UTR")
