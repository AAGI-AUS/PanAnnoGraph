"""Guards the toy fixture: committed files are current, and the GFA spells the haplotypes it claims to.

The tiny reader below is deliberately NOT our future parser, so a parser bug cannot hide a fixture bug.
"""
import importlib.util
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIX = ROOT / "tests" / "fixtures" / "toy"

spec = importlib.util.spec_from_file_location("make_toy_fixture", ROOT / "scripts" / "make_toy_fixture.py")
gen = importlib.util.module_from_spec(spec)
sys.modules["make_toy_fixture"] = gen
spec.loader.exec_module(gen)


def test_committed_files_are_current():
    assert gen.main(["--check"]) == 0, "run: python3 scripts/make_toy_fixture.py"


def read_gfa(path):
    segs, walks, links = {}, {}, set()
    for line in path.read_text().splitlines():
        f = line.split("\t")
        if f[0] == "S":
            segs[f[1]] = f[2]
        elif f[0] == "L":
            links.add((f[1], f[2], f[3], f[4]))
        elif f[0] == "W":
            walks[(f[1], f[2], f[3])] = (int(f[4]), int(f[5]), f[6])
    return segs, walks, links


def spell(segs, walk):
    import re
    out = []
    for orient, sid in re.findall(r"([<>])(\d+)", walk):
        out.append(segs[sid] if orient == ">" else gen.rc(segs[sid]))
    return "".join(out)


def test_walks_spell_haplotypes():
    segs, walks, links = read_gfa(FIX / "toy.gfa")
    assert len(walks) == 6
    for (sample, hap, seqid), (start, end, walk) in walks.items():
        seq = spell(segs, walk)
        assert (start, len(seq)) == (0, end), sample
        want = gen.REF if sample == "REF" else gen.apply_variants(sample)
        assert seq == (gen.rc(want) if sample == "ALT3" else want), sample
    # every consecutive pair on a forward walk is a declared link
    for (sample, _, _), (_, _, walk) in walks.items():
        if walk.startswith(">"):
            ids = walk[1:].split(">")
            assert all((a, "+", b, "+") in {(x, o1, y, o2) for x, o1, y, o2 in links} for a, b in zip(ids, ids[1:]))


def test_expected_table_matches_reference():
    rows = [l.split("\t") for l in (FIX / "expected_variants.tsv").read_text().splitlines()[1:]]
    assert len(rows) == 15
    for vid, chrom, start0, ref, alt, carriers, gene, cons, prot, note in rows:
        start0 = int(start0)
        want_ref = "" if ref == "-" else ref
        assert gen.REF[start0 : start0 + len(want_ref)] == want_ref, vid
    assert {r[7] for r in rows} >= {"synonymous_variant", "missense_variant", "stop_gained", "stop_lost",
                                    "start_lost", "frameshift_variant", "inframe_insertion", "inframe_deletion",
                                    "intron_variant", "5_prime_UTR_variant", "3_prime_UTR_variant", "intergenic_variant"}


def test_gff_gene_coordinates_match_reference():
    a_cds = []
    for line in (FIX / "toy.gff3").read_text().splitlines():
        if line.startswith("#"):
            continue
        f = line.split("\t")
        if f[2] == "CDS" and "TOY_gA" in f[8]:
            a_cds.append(gen.REF[int(f[3]) - 1 : int(f[4])])
    assert "".join(a_cds) == gen.A_CDS
