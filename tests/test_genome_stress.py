"""Random chromosomes: fetching each gene's region through gfaidx must give exactly what analysing the whole chromosome gives,
for any worker count, on both strands, with sparse and with dense (interacting) indels."""
import csv
import shutil
import subprocess

import pytest

from panannograph.cli import main
from randomgenome import write_chromosome

needs_gfaidx = pytest.mark.skipif(shutil.which("gfaidx") is None, reason="gfaidx is not on PATH")


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def keyed(rows, ignore):
    return sorted(tuple((k, v) for k, v in r.items() if k not in ignore) for r in rows)


def run(prefix, outdir, extra):
    assert main(["genome", prefix + ".gff3", "--ref-sample", "REF", "--ref-fasta", prefix + ".fa", "--outdir", str(outdir), "--quiet", *extra]) == 0


@pytest.mark.parametrize("seed,dense", [(1, False), (2, False), (11, True)])
def test_workers_do_not_change_the_answer(tmp_path, seed, dense):
    prefix = str(tmp_path / "c")
    write_chromosome(prefix, seed, n_genes=10 if dense else 25, n_vars=400 if dense else 200, dense=dense)
    run(prefix, tmp_path / "j1", ["--gfa", prefix + ".gfa", "--jobs", "1"])
    run(prefix, tmp_path / "j4", ["--gfa", prefix + ".gfa", "--jobs", "4"])
    for name in ("variants.tsv", "effects.tsv", "haplotypes.tsv"):
        assert (tmp_path / "j1" / name).read_text() == (tmp_path / "j4" / name).read_text(), name
    genes = read_tsv(tmp_path / "j1" / "genes.tsv")
    assert len(genes) == (10 if dense else 25) and all(g["proteins_problem"] == "0" and g["flags"] == "-" for g in genes), [g for g in genes if g["flags"] != "-"]


@needs_gfaidx
@pytest.mark.parametrize("seed,dense", [(1, False), (3, False), (11, True), (12, True)])
def test_region_by_region_through_gfaidx_equals_the_whole_chromosome(tmp_path, seed, dense):
    prefix = str(tmp_path / "c")
    write_chromosome(prefix, seed, n_genes=10 if dense else 25, n_vars=400 if dense else 200, dense=dense)
    gz, tmp = prefix + ".indexed.gfa.gz", tmp_path / "tmp"
    tmp.mkdir()
    subprocess.run(["gfaidx", "index_gfa", prefix + ".gfa", gz, "--tmp_dir", str(tmp)], check=True, capture_output=True)
    subprocess.run(["gfaidx", "index_coordinates", gz, gz + ".cdx", "--reference", "REF"], check=True, capture_output=True)
    run(prefix, tmp_path / "whole", ["--gfa", prefix + ".gfa"])
    run(prefix, tmp_path / "region", ["--index", gz, "--jobs", "4"])
    # ids and the per-region piece counts legitimately differ (the whole-chromosome run counts every haplotype piece it was given)
    for name, ignore in (("variants.tsv", {"id", "n_ref", "n_missing", "n_pieces", "n_samples"}), ("effects.tsv", {"id"}),
                         ("haplotypes.tsv", {"id"})):
        a, b = read_tsv(tmp_path / "whole" / name), read_tsv(tmp_path / "region" / name)
        assert len(a) == len(b) > 0, name
        assert keyed(a, ignore) == keyed(b, ignore), name
    assert all(g["flags"] == "-" for g in read_tsv(tmp_path / "region" / "genes.tsv"))


def test_a_few_random_genes_agree_with_the_one_gene_command(tmp_path):
    prefix = str(tmp_path / "c")
    genes, _ = write_chromosome(prefix, 5, n_genes=12, n_vars=300)
    run(prefix, tmp_path / "all", ["--gfa", prefix + ".gfa"])
    rows = read_tsv(tmp_path / "all" / "variants.tsv")
    for g in genes[::4]:
        one = tmp_path / f"{g['id']}.tsv"
        assert main(["variants", prefix + ".gfa", prefix + ".gff3", "--feature", g["id"], "--ref-sample", "REF", "--flank", "50",
                     "--out", str(one), "--show", "0", "--quiet"]) == 0
        mine = keyed([r for r in rows if r["gene"] == g["id"]], {"gene", "id"})
        theirs = keyed(read_tsv(one), {"id"})
        assert mine == theirs, g["id"]
