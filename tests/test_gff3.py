import pytest

from panannograph import gff3


def test_attributes_decode():
    a = gff3.parse_attributes("ID=g1;Note=a%2Cb%3Bc;Name=x y;flag;")
    assert a == {"ID": "g1", "Note": "a,b;c", "Name": "x y", "flag": ""}


def test_toy_features(toy):
    feats = list(gff3.iter_features(toy["gff3"]))
    assert len(feats) == 14
    n, types, seqids = gff3.summarise(toy["gff3"])
    assert n == 14 and types["CDS"] == 3 and seqids == {"chr1": 14}
    cds = [f for f in feats if f.type == "CDS" and f.parents == ["TOY_gA.1"]]
    assert [(f.start, f.end, f.start0, f.end0) for f in cds] == [(51, 65, 50, 65), (86, 103, 85, 103)]


def test_trees_by_id_and_name(toy):
    roots = gff3.find_roots(toy["gff3"], {"TOY_gA", "toy_gene_B", "missing"})
    assert set(roots) == {"TOY_gA", "toy_gene_B"}
    trees = gff3.collect_descendants(toy["gff3"], roots)
    assert [f.type for f in trees["TOY_gA"]].count("exon") == 2 and len(trees["TOY_gA"]) == 8
    assert len(trees["toy_gene_B"]) == 6 and trees["toy_gene_B"][0].strand == "-"


def test_child_listed_before_parent_is_still_found(tmp_path):
    p = tmp_path / "x.gff3"
    p.write_text("##gff-version 3\n"
                 "c\t.\texon\t1\t5\t.\t+\t.\tID=e1;Parent=t1\n"
                 "c\t.\tmRNA\t1\t10\t.\t+\t.\tID=t1;Parent=g1\n"
                 "c\t.\tgene\t1\t10\t.\t+\t.\tID=g1\n")
    roots = gff3.find_roots(str(p), {"g1"})
    assert [f.type for f in gff3.collect_descendants(str(p), roots)["g1"]] == ["exon", "mRNA", "gene"]


def test_errors_name_the_line(tmp_path):
    p = tmp_path / "x.gff3"
    p.write_text("c\t.\tgene\t1\t10\t.\t+\t.\n")
    with pytest.raises(gff3.GFF3Error, match="line 1"):
        list(gff3.iter_features(str(p)))
    p.write_text("c\t.\tgene\t10\t1\t.\t+\t.\tID=a\n")
    with pytest.raises(gff3.GFF3Error, match="after end"):
        list(gff3.iter_features(str(p)))


def test_fasta_section_ends_the_features(tmp_path):
    p = tmp_path / "x.gff3"
    p.write_text("c\t.\tgene\t1\t10\t.\t+\t.\tID=a\n##FASTA\n>c\nACGT\n")
    assert len(list(gff3.iter_features(str(p)))) == 1


def test_seqid_matching():
    assert gff3.norm_seqid("Chr01") == gff3.norm_seqid("chr1") == gff3.norm_seqid("CHROMOSOME_1") == "1"
    assert gff3.match_seqid("chr1", ["chr1", "chr2"]) == ("chr1", "exact")
    assert gff3.match_seqid("Chr1", ["chr1", "chr2"]) == ("chr1", "normalised")
    assert gff3.match_seqid("Chr1", ["chr1", "Chr01"]) == (None, None)  # ambiguous: refuse to guess
    assert gff3.match_seqid("Chr3", ["chr1"]) == (None, None)
