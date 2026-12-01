import csv

from panannograph.cli import main


def run(capsys, *argv):
    rc = main(list(map(str, argv)))
    out = capsys.readouterr()
    return rc, out.out, out.err


def tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def truth(toy):
    rows = {}
    for line in open(toy["dir"] / "expected_variants.tsv").read().splitlines()[1:]:
        f = line.split("\t")
        rows[(int(f[2]), "" if f[3] == "-" else f[3], "" if f[4] == "-" else f[4])] = f
    return rows


def short_to_allele(x):
    return "" if x == "-" else x


def test_gene_a_table_matches_the_truth(capsys, toy, tmp_path):
    out = tmp_path / "a.tsv"
    rc, text, _ = run(capsys, "variants", toy["gfa"], toy["gff3"], "--feature", "TOY_gA", "--ref-sample", "REF",
                      "--ref-fasta", toy["fa"], "--out", out, "--quiet")
    assert rc == 0 and "== FASTA" in text
    rows = tsv(out)
    want = {k: f for k, f in truth(toy).items() if f[6] == "TOY_gA"}
    assert len(rows) == len(want) == 11
    for r in rows:
        key = (int(r["start0"]), short_to_allele(r["ref"]), short_to_allele(r["alt"]))
        assert key in want, key
        assert r["carriers"].split(",") == sorted(want[key][5].split(","))
        assert int(r["start1"]) == int(r["start0"]) + 1


def test_locations_in_the_table_agree_with_the_truth(capsys, toy, tmp_path):
    labels = {"intron_variant": "intron", "5_prime_UTR_variant": "5UTR", "3_prime_UTR_variant": "3UTR"}
    for gene in ("TOY_gA", "TOY_gB"):
        out = tmp_path / f"{gene}.tsv"
        run(capsys, "variants", toy["gfa"], toy["gff3"], "--feature", gene, "--ref-sample", "REF", "--out", out, "--quiet")
        t = truth(toy)
        for r in tsv(out):
            f = t[(int(r["start0"]), short_to_allele(r["ref"]), short_to_allele(r["alt"]))]
            assert r["location"] == labels.get(f[7], "CDS"), (r["id"], f[7], r["location"])


def test_minus_strand_gene_is_reported_in_transcript_terms(capsys, toy, tmp_path):
    out = tmp_path / "b.tsv"
    rc, text, _ = run(capsys, "variants", toy["gfa"], toy["gff3"], "--feature", "TOY_gB", "--ref-sample", "REF",
                      "--ref-fasta", toy["fa"], "--out", out, "--quiet")
    rows = tsv(out)
    assert rc == 0 and "strand -" in text and len(rows) == 3 and {r["location"] for r in rows} == {"CDS"}
    assert {r["strand"] for r in rows} == {"-"}
    # transcript order: gene_pos rises down the table while the plus-strand start1 falls
    assert [int(r["gene_pos"]) for r in rows] == [21, 23, 27]
    assert [int(r["start1"]) for r in rows] == sorted((int(r["start1"]) for r in rows), reverse=True)
    # plus-strand alleles, and the same alleles as the transcript reads them (checked against the hand-written truth: AAA>AAC, TGG>TAG, GGG>GGA)
    assert [(r["ref"], r["alt"]) for r in rows] == [("T", "G"), ("C", "T"), ("C", "T")]
    assert [(r["ref_tx"], r["alt_tx"]) for r in rows] == [("A", "C"), ("G", "A"), ("G", "A")]
    assert "ref_tx" in text and "Rows are listed in transcript order" in text


def test_plus_order_option_restores_plus_strand_order(capsys, toy, tmp_path):
    out = tmp_path / "b.tsv"
    run(capsys, "variants", toy["gfa"], toy["gff3"], "--feature", "TOY_gB", "--ref-sample", "REF", "--plus-order", "--out", out, "--quiet")
    assert [int(r["gene_pos"]) for r in tsv(out)] == [27, 23, 21]


def test_plus_strand_gene_has_no_transcript_columns_on_screen_but_in_the_file(capsys, toy, tmp_path):
    out = tmp_path / "a.tsv"
    rc, text, _ = run(capsys, "variants", toy["gfa"], toy["gff3"], "--feature", "TOY_gA", "--ref-sample", "REF", "--out", out, "--quiet")
    assert "ref_tx" not in text
    rows = tsv(out)
    assert all(r["ref_tx"] == r["ref"] and r["alt_tx"] == r["alt"] and r["strand"] == "+" for r in rows)
    assert next(r for r in rows if r["start0"] == "51")["gene_pos"] == "22"          # start-lost SNV, gene starts at base 30


def test_gene_position_for_snv_insertion_and_deletion():
    from panannograph.cli import gene_position
    assert gene_position("+", 2, 26, 10, 11) == 9 and gene_position("+", 2, 26, 10, 10) == 9    # SNV, insertion before base 10
    assert gene_position("-", 2, 26, 10, 11) == 16                                              # base 10 is 16th from the high end
    assert gene_position("-", 2, 26, 10, 12) == 15                                              # deletion [10,12): first base met is 11
    assert gene_position("-", 2, 26, 10, 10) == 17                                              # insertion: base after it (in transcript direction) is 9


def test_report_flank_brings_in_the_intergenic_variant(capsys, toy, tmp_path):
    out = tmp_path / "a.tsv"
    run(capsys, "variants", toy["gfa"], toy["gff3"], "--feature", "TOY_gA", "--ref-sample", "REF", "--report-flank", "30",
        "--out", out, "--quiet")
    rows = tsv(out)
    assert len(rows) == 12 and [r for r in rows if r["location"] == "outside"][0]["carriers"] == "ALT4"


def test_sample_filter_and_net_change(capsys, toy):
    rc, text, _ = run(capsys, "variants", toy["gfa"], toy["gff3"], "--feature", "TOY_gA", "--ref-sample", "REF",
                      "--sample", "ALT3", "--quiet")
    assert rc == 0 and "Variants  3 " in text
    line = next(l for l in text.splitlines() if l.strip().startswith("ALT5"))
    assert line.split()[1] == "-1" and "yes" in line   # ALT5 lost one base and covers the whole gene


def test_genotype_matrix(capsys, toy, tmp_path):
    gt = tmp_path / "g.tsv"
    run(capsys, "variants", toy["gfa"], toy["gff3"], "--feature", "TOY_gA", "--ref-sample", "REF", "--genotypes", gt, "--quiet")
    rows = [l.rstrip("\n").split("\t") for l in open(gt)]
    head = rows[0]
    assert head[:4] == ["id", "start0", "ref", "alt"] and head[4:] == ["ALT1", "ALT2", "ALT3", "ALT4", "ALT5"]
    v = next(r for r in rows if r[1] == "58")                       # V01, carried by ALT1 and ALT4
    assert dict(zip(head[4:], v[4:])) == {"ALT1": "1", "ALT2": "0", "ALT3": "0", "ALT4": "1", "ALT5": "0"}


def test_wrong_fasta_and_errors(capsys, toy, tmp_path):
    ref = open(toy["fa"]).read().splitlines()
    s = list(ref[1]); s[60] = "A" if s[60] != "A" else "C"
    bad = tmp_path / "bad.fa"
    bad.write_text(ref[0] + "\n" + "".join(s) + "\n")
    rc, text, _ = run(capsys, "variants", toy["gfa"], toy["gff3"], "--feature", "TOY_gA", "--ref-sample", "REF", "--ref-fasta", bad, "--quiet")
    assert rc == 2 and "!= FASTA" in text
    rc, _, err = run(capsys, "variants", toy["gfa"], toy["gff3"], "--feature", "NOPE", "--ref-sample", "REF")
    assert rc == 2 and "not found" in err
    rc, _, err = run(capsys, "variants", toy["gfa"], toy["gff3"], "--feature", "TOY_gA")
    assert rc == 2 and "--ref-sample is required" in err


def test_works_on_a_subset_cut_from_the_toy_graph(capsys, toy, tmp_path):
    """The rice pieces are read this way: `subset` output fed back into `variants`."""
    run(capsys, "subset", toy["gfa"], toy["gff3"], "--ref-sample", "REF", "--feature", "TOY_gA", "--flank", "10",
        "--outdir", tmp_path / "m", "--quiet")
    d = tmp_path / "m" / "TOY_gA"
    out = tmp_path / "v.tsv"
    rc, _, _ = run(capsys, "variants", d / "mini.gfa", d / "mini.gff3", "--feature", "TOY_gA", "--ref-sample", "REF",
                   "--flank", "10", "--out", out, "--quiet")
    assert rc == 0 and len(tsv(out)) == 11


# ----------------------------------------------------------------------------- readable names and multi-allelic output
def _gene_gff(tmp_path, end=26):
    g = tmp_path / "g.gff3"
    g.write_text("##gff-version 3\n"
                 f"chr1\tx\tgene\t3\t{end}\t.\t+\t.\tID=G\n"
                 f"chr1\tx\tmRNA\t3\t{end}\t.\t+\t.\tID=G.1;Parent=G\n"
                 f"chr1\tx\texon\t3\t{end}\t.\t+\t.\tParent=G.1\n"
                 f"chr1\tx\tCDS\t6\t{end - 3}\t.\t+\t0\tParent=G.1\n")
    return g


def test_long_piece_names_are_shortened_on_screen_only(capsys, tmp_path):
    from graphbuilder import build_gfa
    ref = "GATTACAGCTTGCAAGTCCAGGTTACGT"
    pieces = [dict(sample="S", hap="0", seqid="WGGU01000550.1_S_Ctg558", carries={0}),
              dict(sample="S", hap="0", seqid="CM020658.1_S_chromosome1", carries=set()),
              dict(sample="T", hap="0", seqid="chr1", carries={0})]
    gfa = tmp_path / "g.gfa"
    gfa.write_text(build_gfa(ref, [(7, 1, "T")], pieces, ref_piece=("REF", "0", "chr1")))
    out = tmp_path / "v.tsv"
    rc, text, _ = run(capsys, "variants", gfa, _gene_gff(tmp_path), "--feature", "G", "--ref-sample", "REF", "--flank", "3",
                      "--out", out, "--quiet")
    assert rc == 0
    assert "S:Ctg558" in text and "S:chromosome1" in text                       # readable names on screen
    assert "S#0#WGGU01000550.1_S_Ctg558 = " not in text.split("(short names")[0]   # not in the net-change rows
    assert "S:Ctg558 = S#0#WGGU01000550.1_S_Ctg558" in text                     # and the legend gives the full name
    assert "S#0#WGGU01000550.1_S_Ctg558" in open(out).read()                    # files keep the full name
    rc, text2, _ = run(capsys, "variants", gfa, _gene_gff(tmp_path), "--feature", "G", "--ref-sample", "REF", "--flank", "3",
                       "--full-names", "--quiet")
    assert "S#0#WGGU01000550.1_S_Ctg558" in text2 and "short names" not in text2


def test_carriers_are_not_cut_off_on_screen(capsys, tmp_path):
    from graphbuilder import build_gfa
    ref = "GATTACAGCTTGCAAGTCCAGGTTACGT"
    pieces = [dict(sample=f"VeryLongSampleName{i:02d}", hap="0", seqid="chr1", carries={0}) for i in range(8)]
    gfa = tmp_path / "g.gfa"
    gfa.write_text(build_gfa(ref, [(7, 1, "T")], pieces))
    rc, text, _ = run(capsys, "variants", gfa, _gene_gff(tmp_path), "--feature", "G", "--ref-sample", "REF", "--flank", "3", "--quiet")
    row = next(l for l in text.splitlines() if l.strip().startswith("V0001"))
    assert all(f"VeryLongSampleName{i:02d}" in row for i in range(8))


def test_multi_allelic_site_columns_and_genotype_codes(capsys, tmp_path):
    from graphbuilder import build_gfa
    from test_variants import LADDER_REF, ladder_pieces, ladder_variants
    gfa = tmp_path / "l.gfa"
    gfa.write_text(build_gfa(LADDER_REF, ladder_variants(), ladder_pieces()))
    gff = tmp_path / "l.gff3"
    gff.write_text("##gff-version 3\nchr1\tx\tgene\t1\t18\t.\t+\t.\tID=G\nchr1\tx\tmRNA\t1\t18\t.\t+\t.\tID=G.1;Parent=G\n"
                   "chr1\tx\texon\t1\t18\t.\t+\t.\tParent=G.1\n")
    out, gt = tmp_path / "l.tsv", tmp_path / "gt.tsv"
    rc, _, _ = run(capsys, "variants", gfa, gff, "--feature", "G", "--ref-sample", "REF", "--flank", "2", "--out", out,
                   "--genotypes", gt, "--quiet")
    assert rc == 0
    rows = {(r["start0"], r["alt"]): r for r in tsv(out)}
    plus1 = rows[("3", "TATC")]
    assert (plus1["n_carrier_pieces"], plus1["n_other"], plus1["n_ref"], plus1["n_missing"]) == ("1", "2", "1", "0")
    g = [l.rstrip("\n").split("\t") for l in open(gt)]
    head = g[0]
    row = next(r for r in g[1:] if r[1] == "3" and r[3] == "TATC")
    assert dict(zip(head[4:], row[4:])) == {"A": "1", "B": "2", "C": "0", "D": "2"}


# ----------------------------------------------------------------------------- the five report changes
def _big_case(tmp_path):
    import random as _r
    from graphbuilder import build_gfa
    rng = _r.Random(5)
    ref = "".join(rng.choice("ACGT") for _ in range(2400))
    alt = "A" if ref[1500] != "A" else "C"
    pieces = [dict(sample="S", hap="0", seqid="chr1", carries={0}), dict(sample="S", hap="0", seqid="ctg9", carries={0}),
              dict(sample="T", hap="0", seqid="chr1", carries=set())]
    gfa = tmp_path / "big.gfa"
    gfa.write_text(build_gfa(ref, [(1500, 1, alt)], pieces))
    gff = tmp_path / "big.gff3"
    gff.write_text("##gff-version 3\nchr1\tx\tgene\t1001\t2000\t.\t+\t.\tID=G\nchr1\tx\tmRNA\t1001\t2000\t.\t+\t.\tID=G.1;Parent=G\n"
                   "chr1\tx\texon\t1001\t2000\t.\t+\t.\tParent=G.1\n")
    return gfa, gff


def test_start1_is_one_number_without_a_comma(capsys, tmp_path):
    gfa, gff = _big_case(tmp_path)
    out = tmp_path / "v.tsv"
    rc, text, _ = run(capsys, "variants", gfa, gff, "--feature", "G", "--ref-sample", "REF", "--flank", "200", "--out", out, "--quiet")
    row = next(l for l in text.splitlines() if l.strip().startswith("V0001"))
    assert rc == 0 and "1501" in row and "1,501" not in row
    assert tsv(out)[0]["start1"] == "1501"


def test_pieces_and_samples_are_counted_separately(capsys, tmp_path):
    gfa, gff = _big_case(tmp_path)      # sample S has two pieces and both carry the variant
    out = tmp_path / "v.tsv"
    rc, text, _ = run(capsys, "variants", gfa, gff, "--feature", "G", "--ref-sample", "REF", "--flank", "200", "--out", out, "--quiet")
    r = tsv(out)[0]
    assert (r["n_carrier_pieces"], r["n_carrier_samples"], r["n_pieces"], r["n_samples"]) == ("2", "1", "3", "2")
    assert r["carrier_samples"] == "S" and len(r["carriers"].split(",")) == 2
    assert (r["n_ref"], r["n_other"], r["n_missing"]) == ("1", "0", "0")
    assert "Counts per variant" in text and "carrying" in text and "(samples)" in text and "3 pieces from 2 samples" in text


def test_counts_table_adds_up_for_every_row(capsys, toy):
    rc, text, _ = run(capsys, "variants", toy["gfa"], toy["gff3"], "--feature", "TOY_gA", "--ref-sample", "REF", "--quiet", "--show", "50")
    block = text.split("Counts per variant")[1].splitlines()
    rows = [l.split() for l in block if l.strip().startswith("V0")]
    assert len(rows) == 11
    for r in rows:      # id, carrying pieces, carrying samples, reference, other, not covered, total, ok
        assert int(r[1]) + int(r[3]) + int(r[4]) + int(r[5]) == int(r[6]) == 5 and r[-1] == "ok"


def test_coverage_column_has_the_new_wording(capsys, toy):
    rc, text, _ = run(capsys, "variants", toy["gfa"], toy["gff3"], "--feature", "TOY_gA", "--ref-sample", "REF", "--quiet")
    assert "gene is overlapping entirely on segment" in text and "covers the whole gene" not in text


# ----------------------------------------------------------------------------- protein consequences in the report (CP-9)
def _truth(toy):
    t = {}
    for line in open(toy["dir"] / "expected_variants.tsv").read().splitlines()[1:]:
        f = line.split("\t")
        t[(int(f[2]), "" if f[3] == "-" else f[3], "" if f[4] == "-" else f[4])] = f
    return t


def test_report_consequences_match_the_truth_table_for_both_genes(capsys, toy, tmp_path):
    truth = _truth(toy)
    seen = 0
    for gene, n in (("TOY_gA", 11), ("TOY_gB", 3)):
        out = tmp_path / f"{gene}.tsv"
        rc, text, _ = run(capsys, "variants", toy["gfa"], toy["gff3"], "--feature", gene, "--ref-sample", "REF", "--out", out, "--quiet")
        rows = tsv(out)
        assert rc == 0 and len(rows) == n and "ok: starts with M, one stop at the end" in text
        for r in rows:
            f = truth[(int(r["start0"]), short_to_allele(r["ref"]), short_to_allele(r["alt"]))]
            assert r["consequence"] == f[7], (r["id"], r["consequence"], f[7])
            if f[8] != "-":
                assert r["protein"] == f[8], (r["id"], r["protein"], f[8])
            seen += 1
    assert seen == 14                                          # V12 (intergenic) needs --report-flank


def test_effects_file_has_one_row_per_variant_and_transcript(capsys, toy, tmp_path):
    eff = tmp_path / "e.tsv"
    run(capsys, "variants", toy["gfa"], toy["gff3"], "--feature", "TOY_gB", "--ref-sample", "REF", "--effects", eff, "--quiet")
    rows = tsv(eff)
    assert len(rows) == 3 and {r["transcript"] for r in rows} == {"TOY_gB.1"} and {r["strand"] for r in rows} == {"-"}
    by = {r["protein"]: r for r in rows}
    k = by["p.Lys2Asn"]                                           # plus-strand T>G is A>C in the transcript: AAA > AAC
    assert (k["ref"], k["alt"], k["ref_tx"], k["alt_tx"], k["codon_ref"], k["codon_alt"], k["cds_change"]) == ("T", "G", "A", "C", "AAA", "AAC", "c.6A>C")
    assert (k["codon_no"], k["codon_pos"]) == ("2", "3")


def test_haplotype_file_reads_each_pieces_variants_together(capsys, toy, tmp_path):
    hap = tmp_path / "h.tsv"
    run(capsys, "variants", toy["gfa"], toy["gff3"], "--feature", "TOY_gA", "--ref-sample", "REF", "--haplotypes", hap, "--quiet")
    rows = {r["piece"]: r for r in tsv(hap)}
    assert set(rows) == {"ALT1", "ALT2", "ALT3", "ALT4", "ALT5"}
    assert (rows["ALT3"]["n_cds_variants"], rows["ALT3"]["consequence"], rows["ALT3"]["protein"]) == \
           ("3", "start_lost", "p.[Met1Thr;Ala2_Glu3insAsn;Arg8del]")
    assert rows["ALT5"]["consequence"] == "frameshift_variant" and "first changed amino acid 7" in rows["ALT5"]["detail"]


def test_a_piece_with_no_coding_change_is_listed_as_none(capsys, toy, tmp_path):
    hap = tmp_path / "h.tsv"
    run(capsys, "variants", toy["gfa"], toy["gff3"], "--feature", "TOY_gB", "--ref-sample", "REF", "--haplotypes", hap, "--quiet")
    rows = {r["piece"]: r for r in tsv(hap)}
    assert rows["ALT3"]["consequence"] == "none" and rows["ALT3"]["n_cds_variants"] == "0" and rows["ALT3"]["protein"] == "-"
    assert rows["ALT2"]["protein"] == "p.Trp3Ter"


def _two_isoform_case(tmp_path):
    from graphbuilder import build_gfa
    cds1 = "ATGGCTGAAATGAAGGGATTCCGGAAATGGTAA"                       # M A E M K G F R K W *   (isoform 2 starts at the second ATG)
    ref = "C" * 10 + cds1 + "G" * 10
    gfa = tmp_path / "iso.gfa"
    gfa.write_text(build_gfa(ref, [(14, 1, "A")], [dict(sample="S", hap="0", seqid="chr1", carries={0}),
                                                   dict(sample="T", hap="0", seqid="chr1", carries=set())]))
    gff = tmp_path / "iso.gff3"
    gff.write_text("##gff-version 3\n"
                   "chr1\tx\tgene\t11\t43\t.\t+\t.\tID=G\n"
                   "chr1\tx\tmRNA\t11\t43\t.\t+\t.\tID=G.1;Parent=G\nchr1\tx\texon\t11\t43\t.\t+\t.\tParent=G.1\nchr1\tx\tCDS\t11\t43\t.\t+\t0\tParent=G.1\n"
                   "chr1\tx\tmRNA\t11\t43\t.\t+\t.\tID=G.2;Parent=G\nchr1\tx\texon\t11\t43\t.\t+\t.\tParent=G.2\nchr1\tx\tCDS\t20\t43\t.\t+\t0\tParent=G.2\n")
    return gfa, gff, ref


def test_isoforms_that_disagree_are_reported_per_transcript(capsys, tmp_path):
    gfa, gff, ref = _two_isoform_case(tmp_path)
    assert ref[14] == "C"                                            # GCT: the variant is C>A, GCT > GAT (Ala > Asp) in isoform 1 only
    out, eff, hap = tmp_path / "v.tsv", tmp_path / "e.tsv", tmp_path / "h.tsv"
    rc, text, _ = run(capsys, "variants", gfa, gff, "--feature", "G", "--ref-sample", "REF", "--flank", "3", "--out", out,
                      "--effects", eff, "--haplotypes", hap, "--quiet")
    assert rc == 0 and text.count("ok: starts with M") == 2
    (row,) = tsv(out)
    assert row["consequence"] == "G.1:missense_variant;G.2:5_prime_UTR_variant"
    assert row["protein"] == "G.1:p.Ala2Asp;G.2:-"
    assert {r["transcript"]: r["consequence"] for r in tsv(eff)} == {"G.1": "missense_variant", "G.2": "5_prime_UTR_variant"}
    haps = {(r["piece"], r["transcript"]): r for r in tsv(hap)}
    assert haps[("S", "G.1")]["n_cds_variants"] == "1" and haps[("S", "G.2")]["consequence"] == "none"


def test_a_gene_whose_cds_is_not_a_clean_orf_is_flagged(capsys, tmp_path):
    from graphbuilder import build_gfa
    ref = "C" * 10 + "CTGGAAGGTTAA" + "G" * 10                      # no start codon
    gfa = tmp_path / "bad.gfa"
    gfa.write_text(build_gfa(ref, [(14, 1, "T")], [dict(sample="S", hap="0", seqid="chr1", carries={0})]))
    gff = tmp_path / "bad.gff3"
    gff.write_text("##gff-version 3\nchr1\tx\tgene\t11\t22\t.\t+\t.\tID=G\nchr1\tx\tmRNA\t11\t22\t.\t+\t.\tID=G.1;Parent=G\n"
                   "chr1\tx\texon\t11\t22\t.\t+\t.\tParent=G.1\nchr1\tx\tCDS\t11\t22\t.\t+\t0\tParent=G.1\n")
    rc, text, _ = run(capsys, "variants", gfa, gff, "--feature", "G", "--ref-sample", "REF", "--flank", "3", "--quiet")
    assert rc == 0 and "PROBLEM: does not start with M" in text


def test_two_separate_variants_in_one_codon_are_read_together_per_haplotype(capsys, tmp_path):
    """AAA (Lys): the 1st base alone gives Gln, the 3rd alone gives Asn, both together give His. The variant table lists the two
    changes separately; the haplotype that carries both must be reported as one change, Lys to His."""
    from graphbuilder import build_gfa
    ref = "C" * 10 + "ATGAAAGGTTAA" + "G" * 10
    pieces = [dict(sample="S", hap="0", seqid="chr1", carries={0, 1}), dict(sample="T", hap="0", seqid="chr1", carries={0}),
              dict(sample="U", hap="0", seqid="chr1", carries={1})]
    gfa = tmp_path / "c.gfa"
    gfa.write_text(build_gfa(ref, [(13, 1, "C"), (15, 1, "C")], pieces))
    gff = tmp_path / "c.gff3"
    gff.write_text("##gff-version 3\nchr1\tx\tgene\t11\t22\t.\t+\t.\tID=G\nchr1\tx\tmRNA\t11\t22\t.\t+\t.\tID=G.1;Parent=G\n"
                   "chr1\tx\texon\t11\t22\t.\t+\t.\tParent=G.1\nchr1\tx\tCDS\t11\t22\t.\t+\t0\tParent=G.1\n")
    out, hap = tmp_path / "v.tsv", tmp_path / "h.tsv"
    rc, text, _ = run(capsys, "variants", gfa, gff, "--feature", "G", "--ref-sample", "REF", "--flank", "3", "--out", out,
                      "--haplotypes", hap, "--quiet")
    assert rc == 0
    assert sorted(r["protein"] for r in tsv(out)) == ["p.Lys2Asn", "p.Lys2Gln"]          # two separate variants
    assert {r["piece"]: r["protein"] for r in tsv(hap)} == {"S": "p.Lys2His", "T": "p.Lys2Gln", "U": "p.Lys2Asn"}
