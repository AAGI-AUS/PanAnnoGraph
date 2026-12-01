"""Variant extraction from the graph (CP-8).

Three kinds of test:
  1. the toy truth table (hand-labelled, independent of the code under test)
  2. hand-built graphs for each awkward case
  3. random graphs, where every haplotype must be rebuilt exactly from the variants called for it
"""
import random

import pytest

from graphbuilder import apply_keys, build_gfa, haplotype_text
from panannograph.dna import revcomp
from panannograph.variants import call_region, read_pieces, split_reference


def call(gfa_text, tmp_path, ref_sample="REF"):
    p = tmp_path / "g.gfa"
    p.write_text(gfa_text)
    pieces, seqs = read_pieces(str(p))
    ref, others = split_reference(pieces, ref_sample)
    return call_region(ref, others, seqs)


def keys(table):
    return {(v.start0, v.ref, v.alt): tuple(v.carriers) for v in table.variants}


# ----------------------------------------------------------------------------- 1. toy truth table
def test_toy_matches_the_truth_table_exactly(toy):
    pieces, seqs = read_pieces(toy["gfa"])
    ref, others = split_reference(pieces, "REF")
    table = call_region(ref, others, seqs)
    expected = {}
    for line in open(toy["dir"] / "expected_variants.tsv").read().splitlines()[1:]:
        f = line.split("\t")
        r, a = ("" if f[3] == "-" else f[3]), ("" if f[4] == "-" else f[4])
        expected[(int(f[2]), r, a)] = tuple(sorted(f[5].split(",")))
    got = {k: tuple(sorted(v)) for k, v in keys(table).items()}
    assert got == expected
    assert len(got) == 15


def test_toy_every_haplotype_is_rebuilt_from_its_variants(toy, gen):
    pieces, seqs = read_pieces(toy["gfa"])
    ref, others = split_reference(pieces, "REF")
    table = call_region(ref, others, seqs)
    for pr in table.piece_results:
        sample = pr.piece.sample
        want = gen.apply_variants(sample)
        got = apply_keys(gen.REF, 0, [k for k in pr.keys])
        assert got == want, sample


def test_toy_reverse_stored_haplotype_is_flagged_and_called(toy):
    pieces, seqs = read_pieces(toy["gfa"])
    ref, others = split_reference(pieces, "REF")
    table = call_region(ref, others, seqs)
    alt3 = next(pr for pr in table.piece_results if pr.piece.sample == "ALT3")
    assert alt3.piece.flipped and len(alt3.keys) == 3


def test_toy_counts_reference_and_missing(toy):
    pieces, seqs = read_pieces(toy["gfa"])
    ref, others = split_reference(pieces, "REF")
    table = call_region(ref, others, seqs)
    v01 = next(v for v in table.variants if v.start0 == 58)
    assert v01.carriers == ["ALT1", "ALT4"] and v01.n_ref == 3 and v01.missing == []


# ----------------------------------------------------------------------------- 2. hand-built cases
REF = "GATTACAGCTTGCAAGTCCAGGTTACGT"  # 28 bp, no repeats near the positions used below


def two(carries_a, carries_b=frozenset()):
    return [dict(sample="A", hap="1", seqid="c", carries=set(carries_a)),
            dict(sample="B", hap="1", seqid="c", carries=set(carries_b))]


def test_snv(tmp_path):
    t = call(build_gfa(REF, [(7, 1, "T")], two({0})), tmp_path)
    assert keys(t) == {(7, "G", "T"): ("A",)}
    v = t.variants[0]
    assert (v.kind, v.n_ref, v.missing) == ("SNV", 1, [])


def test_insertion_and_deletion(tmp_path):
    t = call(build_gfa(REF, [(9, 0, "GT"), (14, 2, "")], two({0, 1}, {1})), tmp_path)
    assert keys(t) == {(9, "", "GT"): ("A",), (14, "AG", ""): ("A", "B")}
    assert {v.kind for v in t.variants} == {"INS", "DEL"}


def test_adjacent_changes_stay_one_mnv(tmp_path):
    t = call(build_gfa(REF, [(5, 2, "TT")], two({0})), tmp_path)  # REF[5:7] = "CA"
    assert keys(t) == {(5, "CA", "TT"): ("A",)} and t.variants[0].kind == "MNV"


def test_two_snvs_inside_one_bubble_are_split(tmp_path):
    alt = list(REF[4:16]); alt[1] = "T"; alt[8] = "G"   # REF[5]='C'->T, REF[12]='C'->G
    t = call(build_gfa(REF, [(4, 12, "".join(alt))], two({0})), tmp_path)
    assert keys(t) == {(5, "C", "T"): ("A",), (12, "C", "G"): ("A",)}


def test_replacement_of_different_length_is_a_delins(tmp_path):
    t = call(build_gfa(REF, [(10, 3, "GGGGG")], two({0})), tmp_path)   # REF[10:13] = "TGC"
    (v,) = t.variants
    assert v.kind == "DELINS" and apply_keys(REF, 0, [(v.start0, v.ref, v.alt)]) == REF[:10] + "GGGGG" + REF[13:]


def test_deletion_in_a_homopolymer_is_left_aligned(tmp_path):
    ref = "GATAAACCCGTT"                        # AAA at 3..5
    t = call(build_gfa(ref, [(5, 1, "")], two({0})), tmp_path)   # the graph deletes the RIGHT-most A
    assert keys(t) == {(3, "A", ""): ("A",)}


def test_insertion_in_a_homopolymer_is_left_aligned(tmp_path):
    ref = "GATAAACCCGTT"
    t = call(build_gfa(ref, [(6, 0, "A")], two({0})), tmp_path)  # after the AAA
    assert keys(t) == {(3, "", "A"): ("A",)}


def test_tandem_repeat_expansion_with_repeated_segments(tmp_path):
    gfa = "H\tVN:Z:1.1\nS\t1\tGGG\nS\t2\tACT\nS\t3\tCCC\n" \
          "W\tREF\t0\tchr1\t0\t12\t>1>2>2>3\nW\tA\t1\tc\t0\t15\t>1>2>2>2>3\n"
    t = call(gfa, tmp_path)
    assert keys(t) == {(3, "", "ACT"): ("A",)}


def test_same_sequence_through_different_segments_is_not_a_variant(tmp_path):
    gfa = "H\tVN:Z:1.1\nS\t1\tAA\nS\t2\tCC\nS\t3\tGG\nS\t4\tCC\n" \
          "W\tREF\t0\tchr1\t0\t6\t>1>2>3\nW\tA\t1\tc\t0\t6\t>1>4>3\n"
    t = call(gfa, tmp_path)
    assert t.variants == [] and t.piece_results[0].cov_start == 0


def test_inverted_segment_is_read_with_its_orientation(tmp_path):
    gfa = "H\tVN:Z:1.1\nS\t1\tTTT\nS\t2\tACGGT\nS\t3\tAAA\n" \
          "W\tREF\t0\tchr1\t0\t11\t>1>2>3\nW\tA\t1\tc\t0\t11\t>1<2>3\n"
    t = call(gfa, tmp_path)
    assert revcomp("ACGGT") == "ACCGT"
    assert keys(t) == {(5, "G", "C"): ("A",)}


def test_non_numeric_segment_ids(tmp_path):
    t = call(build_gfa(REF, [(7, 1, "T"), (20, 0, "AC")], two({0, 1}), id_fmt=lambda i: f"s{i}"), tmp_path)
    assert set(keys(t)) == {(7, "G", "T"), (20, "", "AC")}


def test_reverse_stored_walk_gives_the_same_calls(tmp_path):
    fwd = call(build_gfa(REF, [(7, 1, "T"), (14, 2, "")], two({0, 1})), tmp_path)
    rev_pieces = [dict(sample="A", hap="1", seqid="c", carries={0, 1}, reverse=True),
                  dict(sample="B", hap="1", seqid="c", carries=set())]
    rev = call(build_gfa(REF, [(7, 1, "T"), (14, 2, "")], rev_pieces), tmp_path)
    assert keys(rev) == keys(fwd) and rev.piece_results[0].piece.flipped


def test_one_sample_with_two_pieces_keeps_both_labelled(tmp_path):
    pieces = [dict(sample="S", hap="0", seqid="chr1", carries={0}), dict(sample="S", hap="0", seqid="ctg9", carries=set()),
              dict(sample="T", hap="0", seqid="chr1", carries={0})]
    t = call(build_gfa(REF, [(7, 1, "T")], pieces), tmp_path)
    assert keys(t) == {(7, "G", "T"): ("S#0#chr1", "T")}
    assert t.variants[0].n_ref == 1  # the S contig piece spells the reference


def test_clipped_haplotype_is_missing_not_reference(tmp_path):
    variants = [(2, 1, "C"), (15, 1, "A")]
    pieces = [dict(sample="A", hap="1", seqid="c", carries=set(), clip=(2, 0)),   # starts after variant 0
              dict(sample="B", hap="1", seqid="c", carries={0, 1})]
    t = call(build_gfa(REF, variants, pieces), tmp_path)
    v0 = next(v for v in t.variants if v.start0 == 2)
    v1 = next(v for v in t.variants if v.start0 == 15)
    assert v0.missing == ["A"] and v0.n_ref == 0 and v0.carriers == ["B"]
    assert v1.missing == [] and v1.n_ref == 1


def test_haplotype_without_shared_segments_is_all_missing(tmp_path):
    gfa = "H\tVN:Z:1.1\nS\t1\tAAA\nS\t2\tCCC\nS\t3\tGGG\nS\t4\tTTT\nS\t5\tCCA\nS\t6\tGGC\n" \
          "W\tREF\t0\tchr1\t0\t9\t>1>2>6\nW\tA\t1\tc\t0\t6\t>3>4\nW\tB\t1\tc\t0\t9\t>1>5>6\n"
    t = call(gfa, tmp_path)
    a_res = next(pr for pr in t.piece_results if pr.piece.sample == "A")
    assert a_res.cov_start is None and a_res.warnings
    assert keys(t) == {(5, "C", "A"): ("B",)}
    assert t.variants[0].missing == ["A"]


def test_no_variants_at_all(tmp_path):
    t = call(build_gfa(REF, [], two(set())), tmp_path)
    assert t.variants == [] and all(pr.cov_start == 0 for pr in t.piece_results)


# ----------------------------------------------------------------------------- 3. random graphs
def random_case(rng):
    n = rng.randint(60, 160)
    base = []
    while len(base) < n:                        # repeats and homopolymers force normalisation
        r = rng.random()
        if r < 0.15:
            base += [rng.choice("ACGT")] * rng.randint(3, 6)
        elif r < 0.25:
            base += list(rng.choice(["AT", "CA", "GAT", "TTC"]) * rng.randint(2, 4))
        else:
            base.append(rng.choice("ACGT"))
    ref = "".join(base)[:n]
    variants, pos = [], rng.randint(1, 8)
    while pos < len(ref) - 6 and len(variants) < 10:
        kind = rng.choice(["snv", "snv", "mnv", "ins", "del", "delins", "bubble2"])
        if kind == "snv":
            rl, alt = 1, rng.choice([c for c in "ACGT" if c != ref[pos]])
        elif kind == "mnv":
            rl = rng.randint(2, 3)
            if pos + rl > len(ref) - 2:
                break
            alt = "".join(rng.choice([c for c in "ACGT" if c != ref[pos + i]]) for i in range(rl))
        elif kind == "ins":
            rl, alt = 0, "".join(rng.choice("ACGT") for _ in range(rng.randint(1, 6)))
        elif kind == "del":
            rl, alt = rng.randint(1, 6), ""
        elif kind == "delins":
            rl, alt = rng.randint(1, 4), "".join(rng.choice("ACGT") for _ in range(rng.randint(5, 8)))
        else:
            rl = rng.randint(8, 14)
            if pos + rl > len(ref) - 2:
                break
            alt = list(ref[pos : pos + rl])
            for i in rng.sample(range(rl), 2):
                alt[i] = rng.choice([c for c in "ACGT" if c != alt[i]])
            alt = "".join(alt)
        if pos + rl > len(ref) - 2:   # a variant needs a shared segment after it, as real pieces always have
            break
        if alt == ref[pos : pos + rl]:
            continue
        variants.append((pos, rl, alt))
        pos += rl + rng.choice([0, 0, 1, 2, 5, 9])   # 0 = the next variant touches this one
    return ref, variants


@pytest.mark.parametrize("seed", range(300))
def test_random_graphs_rebuild_every_haplotype(seed, tmp_path):
    rng = random.Random(seed)
    ref, variants = random_case(rng)
    if not variants:
        pytest.skip("no variants drawn")
    pieces = []
    for k in range(rng.randint(2, 5)):
        pieces.append(dict(sample=f"H{k}", hap="1", seqid=f"c{k}",
                           carries={i for i in range(len(variants)) if rng.random() < 0.5}, reverse=rng.random() < 0.3))
    table = call(build_gfa(ref, variants, pieces), tmp_path)
    for pr in table.piece_results:
        i = int(pr.piece.sample[1:])
        want = haplotype_text(ref, variants, pieces[i]["carries"])
        # every called reference allele is the real reference, and the haplotype is rebuilt exactly
        assert apply_keys(ref, 0, pr.keys) == want, (seed, pr.piece.label, variants)
    # called variants are normalised: alleles differ, no shared first or last base unless it is a pure indel shift
    for v in table.variants:
        assert v.ref != v.alt
        assert not (v.ref and v.alt and v.ref[0] == v.alt[0] and len(v.ref) != len(v.alt))


# ----------------------------------------------------------------------------- multi-allelic sites (repeat ladder)
LADDER_REF = "AAGTATCTATCGGATCCA"  # (TATC)x2 at 3..10


def ladder_pieces():
    return [dict(sample="A", hap="1", seqid="c", carries={0}),      # +1 unit
            dict(sample="B", hap="1", seqid="c", carries={1}),      # +2 units
            dict(sample="C", hap="1", seqid="c", carries=set()),    # same as the reference
            dict(sample="D", hap="1", seqid="c", carries={2})]      # -1 unit


def ladder_variants():
    # the two insertions are laid out after the repeat; the deletion removes the first unit
    return [(11, 0, "TATC"), (11, 0, "TATCTATC"), (3, 4, "")]


def test_repeat_alleles_land_on_one_coordinate(tmp_path):
    t = call(build_gfa(LADDER_REF, ladder_variants(), ladder_pieces()), tmp_path)
    assert keys(t) == {(3, "", "TATC"): ("A",), (3, "", "TATCTATC"): ("B",), (3, "TATC", ""): ("D",)}


def test_other_alleles_are_not_counted_as_reference(tmp_path):
    t = call(build_gfa(LADDER_REF, ladder_variants(), ladder_pieces()), tmp_path)
    by = {(v.start0, v.ref, v.alt): v for v in t.variants}
    plus1 = by[(3, "", "TATC")]
    assert (plus1.carriers, plus1.n_other, plus1.n_ref, plus1.missing) == (["A"], 2, 1, [])     # B and D have other alleles; only C is reference
    minus1 = by[(3, "TATC", "")]
    assert (minus1.carriers, minus1.n_other, minus1.n_ref) == (["D"], 2, 1)


def test_every_piece_is_exactly_one_of_four_things_on_random_graphs():
    import os, tempfile
    d = tempfile.mkdtemp()
    path = os.path.join(d, "g.gfa")
    for seed in range(400, 520):
        rng = random.Random(seed)
        ref, variants = random_case(rng)
        if not variants:
            continue
        pieces = [dict(sample=f"H{k}", hap="1", seqid=f"c{k}", carries={i for i in range(len(variants)) if rng.random() < 0.5},
                       reverse=rng.random() < 0.3, clip=(rng.choice([0, 0, 1]), 0) if rng.random() < 0.2 else (0, 0))
                  for k in range(rng.randint(2, 5))]
        for p in pieces:
            if p.get("reverse"):
                p["clip"] = (0, 0)
        open(path, "w").write(build_gfa(ref, variants, pieces))
        pcs, seqs = read_pieces(path)
        r, others = split_reference(pcs, "REF")
        table = call_region(r, others, seqs)
        for v in table.variants:
            assert len(v.carriers) + v.n_ref + v.n_other + len(v.missing) == len(others), (seed, v)
            assert len(v.carriers) >= 1
