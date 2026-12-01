"""CP-11: the genome-wide command must agree with the one-gene command, be deterministic across worker counts, survive bad
genes, flag the cases that need flagging, and give the same answers through a real gfaidx index."""
import csv
import shutil
import subprocess
from pathlib import Path

import pytest

from panannograph import genome as G
from panannograph.cli import main
from graphbuilder import build_gfa

TOY = Path(__file__).parent / "fixtures" / "toy"
GFA, GFF, FA = str(TOY / "toy.gfa"), str(TOY / "toy.gff3"), str(TOY / "toy_ref.fa")


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def run_genome(tmp_path, name="out", extra=(), gfa=GFA, gff=GFF, ref="REF", capsys=None):
    out = tmp_path / name
    rc = main(["genome", gff, "--gfa", gfa, "--ref-sample", ref, "--outdir", str(out), "--quiet", *extra])
    assert rc == 0
    return out


# ---------------------------------------------------------------------------------------------- agrees with `variants`
@pytest.mark.parametrize("gene", ["TOY_gA", "TOY_gB"])
def test_genome_rows_equal_the_one_gene_command(tmp_path, gene):
    out = run_genome(tmp_path, extra=["--ref-fasta", FA])
    single = tmp_path / f"{gene}.tsv"
    eff = tmp_path / f"{gene}.eff.tsv"
    hap = tmp_path / f"{gene}.hap.tsv"
    assert main(["variants", GFA, GFF, "--feature", gene, "--ref-sample", "REF", "--flank", "200", "--out", str(single),
                 "--effects", str(eff), "--haplotypes", str(hap), "--show", "0", "--quiet"]) == 0
    for table, ref_file in (("variants.tsv", single), ("effects.tsv", eff), ("haplotypes.tsv", hap)):
        mine = [r for r in read_tsv(out / table) if r["gene"] == gene]
        theirs = read_tsv(ref_file)
        assert len(mine) == len(theirs) > 0, table
        for a, b in zip(mine, theirs):
            a = {k: v for k, v in a.items() if k not in ("gene", "id")}
            b = {k: v for k, v in b.items() if k != "id"}
            assert a == b, (table, a, b)


def test_every_hand_labelled_truth_variant_comes_out_with_its_label(tmp_path):
    out = run_genome(tmp_path)
    got = {(r["gene"], int(r["start0"]), r["ref"], r["alt"]): r for r in read_tsv(out / "variants.tsv")}
    truth = [t for t in read_tsv(TOY / "expected_variants.tsv") if t["gene"] != "-"]
    assert len(truth) == 14 and len(got) == 14
    for t in truth:
        key = (t["gene"], int(t["start0"]), t["ref"], t["alt"])
        assert key in got, key
        assert got[key]["consequence"] == t["consequence"], (t["id"], got[key]["consequence"], t["consequence"])
        assert got[key]["protein"] == t["protein"], (t["id"], got[key]["protein"], t["protein"])
        assert set(got[key]["carriers"].split(",")) == set(t["carriers"].split(",")), t["id"]


# --------------------------------------------------------------------------------------------------- determinism
def test_one_worker_and_three_workers_give_identical_files(tmp_path):
    a = run_genome(tmp_path, "j1", ["--jobs", "1"])
    b = run_genome(tmp_path, "j3", ["--jobs", "3"])
    for name in ("variants.tsv", "effects.tsv", "haplotypes.tsv"):
        assert (a / name).read_text() == (b / name).read_text(), name
    ga, gb = read_tsv(a / "genes.tsv"), read_tsv(b / "genes.tsv")
    for r1, r2 in zip(ga, gb):
        for k in r1:
            if k not in ("fetch_ms", "analysis_ms"):
                assert r1[k] == r2[k], k


# ---------------------------------------------------------------------------------------------------- the QC record
def test_gene_record_counts(tmp_path):
    out = run_genome(tmp_path, extra=["--ref-fasta", FA])
    rows = {r["gene"]: r for r in read_tsv(out / "genes.tsv")}
    a, b = rows["TOY_gA"], rows["TOY_gB"]
    assert (a["strand"], b["strand"]) == ("+", "-")
    assert a["n_variants"] == "11" and b["n_variants"] == "3"
    assert a["n_pieces"] == "5" and a["n_samples"] == "5"
    assert a["proteins_ok"] == "1" and a["proteins_problem"] == "0" and a["flags"] == "-"
    # gene A: start_lost, frameshift, stop_gained, stop_lost are the high-impact ones, each carried by exactly one haplotype
    assert a["n_high_impact"] == "4" and a["n_high_single_piece"] == "4"
    assert b["n_high_impact"] == "1" and b["n_high_single_piece"] == "1"
    assert (a["n_missense"], a["n_synonymous"]) == ("1", "1") and (b["n_missense"], b["n_synonymous"]) == ("1", "1")
    assert int(a["n_snv"]) + int(a["n_indel"]) == 11


def test_reference_only_gene_is_flagged_not_called_conserved(tmp_path):
    ref = "ACGT" * 30
    gfa = tmp_path / "ref_only.gfa"
    gfa.write_text(build_gfa(ref, [], [], ref_piece=("REF", "0", "chrX")))
    gff = tmp_path / "g.gff3"
    gff.write_text("##gff-version 3\nchrX\tx\tgene\t11\t100\t.\t+\t.\tID=G1\n")
    out = run_genome(tmp_path, gfa=str(gfa), gff=str(gff))
    r = read_tsv(out / "genes.tsv")[0]
    assert "reference_only" in r["flags"].split(";")
    assert r["n_variants"] == "0" and r["n_pieces"] == "0"
    assert "no_transcript_model" in r["flags"].split(";")


def test_gene_without_transcripts_still_lists_variants_with_no_consequence(tmp_path):
    ref = "ACGTTGCA" * 12
    gfa = tmp_path / "te.gfa"
    gfa.write_text(build_gfa(ref, [(41, 1, "T")], [dict(sample="S1", hap="0", seqid="chrX", carries={0})], ref_piece=("REF", "0", "chrX")))
    gff = tmp_path / "g.gff3"
    gff.write_text("##gff-version 3\nchrX\tx\tgene\t11\t90\t.\t+\t.\tID=TE1\n")
    out = run_genome(tmp_path, gfa=str(gfa), gff=str(gff))
    v = read_tsv(out / "variants.tsv")
    assert len(v) == 1 and v[0]["consequence"] == "-" and v[0]["gene"] == "TE1"
    assert "no_transcript_model" in read_tsv(out / "genes.tsv")[0]["flags"]


def test_gene_on_an_unknown_sequence_fails_alone_and_the_run_continues(tmp_path):
    bad = tmp_path / "mixed.gff3"
    bad.write_text(open(GFF).read() + "nowhere\tx\tgene\t5\t50\t.\t+\t.\tID=LOST1\n")
    out = run_genome(tmp_path, gff=str(bad))
    rows = {r["gene"]: r for r in read_tsv(out / "genes.tsv")}
    assert set(rows) == {"TOY_gA", "TOY_gB", "LOST1"}
    assert rows["LOST1"]["flags"] == "failed" and rows["LOST1"]["error"] != "-"
    assert rows["TOY_gA"]["flags"] == "-" and rows["TOY_gA"]["n_variants"] == "11"


def test_genome_with_a_wrong_reference_sequence_is_flagged(tmp_path):
    wrong = tmp_path / "wrong.fa"
    seq = "".join(l.strip() for l in open(FA) if not l.startswith(">"))
    flipped = ("T" if seq[40] != "T" else "A").join([seq[:40], seq[41:]])
    wrong.write_text(">chr1\n" + flipped + "\n")
    out = run_genome(tmp_path, extra=["--ref-fasta", str(wrong)])
    flags = {r["gene"]: r["flags"] for r in read_tsv(out / "genes.tsv")}
    assert "ref_mismatch" in flags["TOY_gA"].split(";")


def test_broad_piece_flag_follows_the_ratio(tmp_path):
    out = run_genome(tmp_path, extra=["--max-ratio", "0.5"])        # absurdly strict: every gene has a haplotype longer than half the reference
    assert all("broad_piece" in r["flags"].split(";") for r in read_tsv(out / "genes.tsv"))
    out = run_genome(tmp_path, "loose", ["--max-ratio", "50"])
    assert all("broad_piece" not in r["flags"] for r in read_tsv(out / "genes.tsv"))


def test_chroms_genes_and_limit_selectors(tmp_path):
    assert {r["gene"] for r in read_tsv(run_genome(tmp_path, "l1", ["--limit", "1"]) / "genes.tsv")} == {"TOY_gA"}
    lst = tmp_path / "ids.txt"
    lst.write_text("# comment\nTOY_gB\n")
    assert {r["gene"] for r in read_tsv(run_genome(tmp_path, "l2", ["--genes", str(lst)]) / "genes.tsv")} == {"TOY_gB"}
    assert {r["gene"] for r in read_tsv(run_genome(tmp_path, "l3", ["--chroms", "chr1"]) / "genes.tsv")} == {"TOY_gA", "TOY_gB"}
    assert main(["genome", GFF, "--gfa", GFA, "--ref-sample", "REF", "--outdir", str(tmp_path / "l4"), "--chroms", "nope", "--quiet"]) != 0


def test_needs_exactly_one_graph_source(tmp_path):
    assert main(["genome", GFF, "--ref-sample", "REF", "--outdir", str(tmp_path / "x"), "--quiet"]) != 0
    assert main(["genome", GFF, "--gfa", GFA, "--index", "x.gz", "--ref-sample", "REF", "--outdir", str(tmp_path / "x"), "--quiet"]) != 0


def test_annotation_is_read_in_one_pass_and_matches_the_per_gene_tree(tmp_path):
    from panannograph.cli import _find_feature_tree
    from panannograph.models import build_transcripts
    tasks = {t.gene_id: t for t in G.load_gene_tasks(GFF)}
    for gid, t in tasks.items():
        ref = build_transcripts(_find_feature_tree(GFF, gid))
        assert [(x.id, x.exons, x.cds, x.strand) for x in t.txs] == [(x.id, x.exons, x.cds, x.strand) for x in ref]


# --------------------------------------------------------------------------------- through a real gfaidx index (if present)
needs_gfaidx = pytest.mark.skipif(shutil.which("gfaidx") is None, reason="gfaidx is not on PATH")


@pytest.fixture(scope="module")
def toy_index(tmp_path_factory):
    d = tmp_path_factory.mktemp("gfaidx")
    gz = d / "toy.indexed.gfa.gz"
    tmp = d / "tmp"
    tmp.mkdir()
    subprocess.run(["gfaidx", "index_gfa", GFA, str(gz), "--tmp_dir", str(tmp)], check=True, capture_output=True)
    subprocess.run(["gfaidx", "index_coordinates", str(gz), str(gz) + ".cdx", "--reference", "REF"], check=True, capture_output=True)
    return str(gz)


@needs_gfaidx
def test_through_gfaidx_the_results_equal_the_direct_ones(tmp_path, toy_index):
    direct = run_genome(tmp_path, "direct", ["--ref-fasta", FA])
    out = tmp_path / "via_gfaidx"
    assert main(["genome", GFF, "--index", toy_index, "--ref-sample", "REF", "--outdir", str(out), "--ref-fasta", FA,
                 "--pad", "20", "--jobs", "2", "--quiet"]) == 0
    for name in ("variants.tsv", "effects.tsv", "haplotypes.tsv"):
        assert (out / name).read_text() == (direct / name).read_text(), name
    for r in read_tsv(out / "genes.tsv"):
        assert r["flags"] == "-", r


@needs_gfaidx
def test_gfaidx_failure_is_reported_per_gene(tmp_path, toy_index):
    out = tmp_path / "bad"
    bad = tmp_path / "bad.gff3"
    bad.write_text(open(GFF).read() + "nowhere\tx\tgene\t5\t50\t.\t+\t.\tID=LOST1\n")
    assert main(["genome", str(bad), "--index", toy_index, "--ref-sample", "REF", "--outdir", str(out), "--pad", "20", "--quiet"]) == 0
    rows = {r["gene"]: r for r in read_tsv(out / "genes.tsv")}
    assert rows["LOST1"]["flags"] == "failed" and "gfaidx" in rows["LOST1"]["error"]
    assert rows["TOY_gA"]["flags"] == "-"


def test_missing_gfaidx_program_is_a_clear_per_gene_error(tmp_path):
    out = tmp_path / "nogx"
    assert main(["genome", GFF, "--index", str(tmp_path / "x.gz"), "--gfaidx", "/no/such/gfaidx", "--ref-sample", "REF",
                 "--outdir", str(out), "--quiet"]) == 0
    assert all(r["flags"] == "failed" and "not found" in r["error"] for r in read_tsv(out / "genes.tsv"))


def test_variant_ids_are_numbered_by_position_inside_the_gene_whatever_the_flank(tmp_path):
    a = run_genome(tmp_path, "pad_small", ["--chroms", "chr1"])
    ids = {}
    for r in read_tsv(a / "variants.tsv"):
        ids.setdefault(r["gene"], []).append((int(r["start0"]), r["id"]))
    for gene, lst in ids.items():
        by_pos = sorted(lst)
        assert [i for _, i in by_pos] == [f"V{k + 1:04d}" for k in range(len(by_pos))], gene
    ev = {(r["gene"], r["id"]) for r in read_tsv(a / "effects.tsv")}
    assert ev <= {(r["gene"], r["id"]) for r in read_tsv(a / "variants.tsv")}
