"""Guards the plant test set in tests/fixtures/rice_mini/ (cut from the real rice graph with `subset`).

The same checker runs on a mini set cut from the toy graph (always), and on the real rice pieces when they
are present (skipped otherwise, so a fresh clone still passes). Facts for the real genes come from the
`overlap` runs of 2026-11-30 (see docs/DATA_SOURCES.md).
"""
import csv
import re
from pathlib import Path

import pytest

from panannograph import gff3
from panannograph.cli import main

RICE_MINI = Path(__file__).resolve().parent / "fixtures" / "rice_mini"
REAL = {  # gene -> (gene length in bp, strand)
    "LOC_Os01g01050": (4131, "+"),
    "LOC_Os01g01130": (3059, "-"),
}


def check_mini(d: Path, gene: str, ref_sample: str, gene_len: int, strand: str, n_samples: int, capsys):
    gfa, gff = d / "mini.gfa", d / "mini.gff3"
    assert gfa.exists() and gff.exists()
    # every feature of the gene is covered by the reference walk
    rc = main(["overlap", str(gfa), str(gff), "--feature", gene, "--ref-sample", ref_sample])
    out = capsys.readouterr().out
    assert rc == 0 and "MISSING" not in out and f"strand {strand}  ({gene_len:,} bp)" in out
    # graph header kept, all samples present
    text = gfa.read_text().splitlines()
    assert text[0].startswith("H\tVN:Z:1.1")
    m = re.search(r"(\d+) walks from (\d+) samples", (d / "README.md").read_text())
    assert m and int(m.group(2)) == n_samples
    # the gene's own transcripts: coding length is a multiple of 3 and exons contain their CDS
    roots = gff3.find_roots(str(gff), {gene})
    tree = gff3.collect_descendants(str(gff), roots)[gene]
    mrnas = [f for f in tree if f.type == "mRNA"]
    assert mrnas
    for t in mrnas:
        cds = [f for f in tree if f.type == "CDS" and t.id in f.parents]
        exons = [f for f in tree if f.type == "exon" and t.id in f.parents]
        assert sum(f.length for f in cds) % 3 == 0, t.id
        assert all(any(e.start <= c.start and c.end <= e.end for e in exons) for c in cds), t.id


def test_checker_on_a_toy_mini_set(toy, tmp_path, capsys):
    assert main(["subset", toy["gfa"], toy["gff3"], "--ref-sample", "REF", "--feature", "TOY_gA", "--feature", "TOY_gB",
                 "--flank", "10", "--outdir", str(tmp_path), "--quiet"]) == 0
    capsys.readouterr()
    check_mini(tmp_path / "TOY_gA", "TOY_gA", "REF", 88, "+", 6, capsys)
    check_mini(tmp_path / "TOY_gB", "TOY_gB", "REF", 47, "-", 6, capsys)


@pytest.mark.skipif(not RICE_MINI.exists(), reason="rice_mini fixtures not created yet (see docs/PARSER_NOTES.md)")
def test_real_rice_pieces(capsys):
    found = {p.name for p in RICE_MINI.iterdir() if p.is_dir()}
    assert found, "rice_mini is empty"
    for gene in found & set(REAL):
        ln, strand = REAL[gene]
        check_mini(RICE_MINI / gene, gene, "IRGSP", ln, strand, 13, capsys)


def _variants_run(d: Path, gene: str, capsys, tmp_path):
    out = tmp_path / f"{gene}.tsv"
    rc = main(["variants", str(d / "mini.gfa"), str(d / "mini.gff3"), "--feature", gene, "--ref-sample", "IRGSP",
               "--flank", "500", "--out", str(out), "--show", "0", "--quiet"])
    text = capsys.readouterr().out
    return rc, text, out


@pytest.mark.skipif(not RICE_MINI.exists(), reason="rice_mini fixtures not created yet")
def test_real_rice_variants_run_and_are_consistent(capsys, tmp_path):
    for gene in sorted(set(REAL) & {p.name for p in RICE_MINI.iterdir() if p.is_dir()}):
        rc, text, out = _variants_run(RICE_MINI / gene, gene, capsys, tmp_path)
        assert rc == 0, text
        m = re.search(r"Pieces\s+(\d+) other haplotype piece", text)
        assert m and int(m.group(1)) >= 12                # 13 samples, so 12+ pieces besides the reference
        n_pieces = int(m.group(1))
        rows = list(csv.DictReader(open(out), delimiter="\t"))
        assert rows, f"no variants called for {gene}"
        for r in rows:
            assert r["kind"] in {"SNV", "MNV", "INS", "DEL", "DELINS"} and int(r["start0"]) >= 0
            assert int(r["n_carrier_pieces"]) >= 1                 # every variant has at least one carrier
            assert r["location"]                             # and a location
            # every piece is exactly one of: carrier, reference, other allele, not covered
            assert int(r["n_carrier_pieces"]) + int(r["n_ref"]) + int(r["n_other"]) + int(r["n_missing"]) == n_pieces == int(r["n_pieces"])
            assert int(r["n_carrier_samples"]) <= int(r["n_carrier_pieces"]) and int(r["n_samples"]) == 12


@pytest.mark.skipif(not (RICE_MINI / "LOC_Os01g01050").exists(), reason="rice piece not present")
def test_azucena_is_8bp_longer_across_LOC_Os01g01050(capsys, tmp_path):
    """GrAnnoT paper, Fig. S1: the gene is 4,131 bp in Nipponbare and 4,139 bp in Azucena. Reproduced on 2026-11-30:
    one 8 bp insertion (TATCTATC) at Chr1:23,315, in intron 1, inside a TATC repeat."""
    d = RICE_MINI / "LOC_Os01g01050"
    rc, text, out = _variants_run(d, "LOC_Os01g01050", capsys, tmp_path)
    line = next(l for l in text.splitlines() if l.strip().startswith("AzucenaRS1"))
    assert line.split()[1] == "+8" and line.split()[2] == "1"
    rows = list(csv.DictReader(open(out), delimiter="\t"))
    hit = [r for r in rows if "AzucenaRS1" in r["carriers"].split(",")]
    assert any(r["kind"] == "INS" and r["alt"] == "TATCTATC" and r["start1"] == "23315" and r["location"] == "intron" for r in hit)



# ----------------------------------------------------------------------------- protein level, real genes (CP-9)
CODING = {"synonymous_variant", "missense_variant", "stop_gained", "stop_lost", "start_lost", "frameshift_variant",
          "inframe_insertion", "inframe_deletion", "protein_altering_variant", "coding_sequence_variant", "stop_retained_variant"}
PROTEIN_LENGTHS = {"LOC_Os01g01050": ["355 amino acids", "332 amino acids"],   # CDS 1068 and 999 bp, from the overlap runs
                   "LOC_Os01g01130": ["407 amino acids"]}                       # CDS 1224 bp


def _protein_run(d, gene, capsys, tmp_path):
    out, eff = tmp_path / f"{gene}.tsv", tmp_path / f"{gene}_eff.tsv"
    rc = main(["variants", str(d / "mini.gfa"), str(d / "mini.gff3"), "--feature", gene, "--ref-sample", "IRGSP", "--flank", "500",
               "--out", str(out), "--effects", str(eff), "--haplotypes", str(tmp_path / f"{gene}_hap.tsv"), "--show", "0", "--quiet"])
    return rc, capsys.readouterr().out, list(csv.DictReader(open(out), delimiter="\t")), list(csv.DictReader(open(eff), delimiter="\t"))


@pytest.mark.skipif(not RICE_MINI.exists(), reason="rice_mini fixtures not created yet")
def test_real_reference_proteins_are_clean_and_coding_variants_are_classified(capsys, tmp_path):
    for gene in sorted(set(PROTEIN_LENGTHS) & {p.name for p in RICE_MINI.iterdir() if p.is_dir()}):
        rc, text, rows, eff = _protein_run(RICE_MINI / gene, gene, capsys, tmp_path)
        assert rc == 0 and "PROBLEM" not in text, text
        assert text.count("ok: starts with M, one stop at the end") == len(PROTEIN_LENGTHS[gene])
        assert all(length in text for length in PROTEIN_LENGTHS[gene]), text
        # one row per variant and transcript: isoforms number their amino acids differently (His47 in one, His24 in the other),
        # so the combined cell in the variant table reads `transcript:value;transcript:value` and is not tested by prefix
        by_id = {}
        for e in eff:
            by_id.setdefault(e["id"], []).append(e)
        for r in rows:
            effs = by_id[r["id"]]
            if r["location"] == "CDS":                              # every transcript agrees it is coding
                assert all(e["consequence"] in CODING for e in effs), r
                assert all(e["protein"].startswith("p.") for e in effs if e["consequence"] != "coding_sequence_variant"), r
            elif "CDS" not in r["location"]:
                assert not any(e["consequence"] in {"synonymous_variant", "missense_variant", "stop_gained"} for e in effs), r
        for e in eff:
            if e["consequence"] in CODING:
                assert e["codon_pos"] in {"1", "2", "3"} or e["consequence"] in {"frameshift_variant", "inframe_insertion",
                                                                                   "inframe_deletion", "coding_sequence_variant"}


@pytest.mark.skipif(not (RICE_MINI / "LOC_Os01g01130").exists(), reason="rice piece not present")
def test_minus_strand_gene_coding_variants_sit_mostly_at_the_third_codon_position(capsys, tmp_path):
    """Worked out by hand from the exon coordinates before the classifier existed: V0018, V0015, V0014, V0013 and V0007 are at the
    third base of a codon and V0017 at the second (CDS bases 135, 402, 675, 747, 1200 and 308)."""
    rc, text, rows, eff = _protein_run(RICE_MINI / "LOC_Os01g01130", "LOC_Os01g01130", capsys, tmp_path)
    coding = [e for e in eff if e["codon_pos"] != "-"]
    from collections import Counter
    assert len(coding) == 6 and Counter(e["codon_pos"] for e in coding) == {"3": 5, "2": 1}
    assert sorted(int(e["cds_change"].split(">")[0][2:-1]) for e in coding) == [135, 308, 402, 675, 747, 1200]
