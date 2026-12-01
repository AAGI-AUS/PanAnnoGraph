"""Protein consequences (CP-9).

  1. the toy truth table (hand-labelled, and re-checked against plain translation by the fixture generator)
  2. hand-built edge cases: several variants in one codon, splice sites, stop retained, partial overlap, ...
  3. random multi-exon genes on both strands: the CDS after the variants is rebuilt a second, naive way (edit the genome,
     move the exon boundaries, cut out the exons) and must equal what the classifier built
"""
import random

import pytest

from panannograph import gff3
from panannograph.consequence import (CODON, CdsModel, apply_edits, classify, haplotype_effect, translate_all, translate_to_stop,
                                      variant_effects)
from panannograph.dna import revcomp
from panannograph.models import Transcript, build_transcripts, splice_terms
from panannograph.variants import call_region, read_pieces, split_reference


# ----------------------------------------------------------------------------- 1. toy truth table
@pytest.fixture(scope="module")
def toy_models(toy):
    pieces, seqs = read_pieces(toy["gfa"])
    ref, others = split_reference(pieces, "REF")
    table = call_region(ref, others, seqs)
    get = lambda s, e: table.ref_seq[s - table.ref_start : e - table.ref_start]
    txs, models = {}, {}
    for gene in ("TOY_gA", "TOY_gB"):
        roots = gff3.find_roots(toy["gff3"], {gene})
        txs[gene] = build_transcripts(gff3.collect_descendants(toy["gff3"], roots)[gene])
        models[gene] = {t.id: (CdsModel(t, get) if t.coding else None) for t in txs[gene]}
    return txs, models, table


def truth_rows(toy):
    for line in open(toy["dir"] / "expected_variants.tsv").read().splitlines()[1:]:
        f = line.split("\t")
        yield f[0], int(f[2]), ("" if f[3] == "-" else f[3]), ("" if f[4] == "-" else f[4]), f[6], f[7], f[8]


def test_reference_proteins_are_clean(toy_models):
    txs, models, _ = toy_models
    assert models["TOY_gA"]["TOY_gA.1"].ref_protein == "MAEFKGFRKW*" and models["TOY_gA"]["TOY_gA.1"].ok
    assert models["TOY_gB"]["TOY_gB.1"].ref_protein == "MKWGF*" and models["TOY_gB"]["TOY_gB.1"].ok


def test_all_fifteen_truth_variants(toy, toy_models):
    txs, models, _ = toy_models
    n = 0
    for vid, s, r, a, gene, cons, prot in truth_rows(toy):
        g = gene if gene != "-" else "TOY_gA"
        (e,) = variant_effects(txs[g], models[g], s, r, a)
        assert e.primary == cons, (vid, e)
        if prot != "-":
            assert e.protein == prot, (vid, e)
        n += 1
    assert n == 15


def test_codon_details_for_a_snv_on_each_strand(toy, toy_models):
    txs, models, _ = toy_models
    rows = {v[0]: v for v in truth_rows(toy)}
    _, s, r, a, *_ = rows["V02"]                                     # plus strand: TTC > TCC, codon 4, middle base
    (e,) = variant_effects(txs["TOY_gA"], models["TOY_gA"], s, r, a)
    assert (e.codon_no, e.codon_pos, e.codon_ref, e.codon_alt, e.cds_change) == (4, 2, "TTC", "TCC", "c.11T>C")
    _, s, r, a, *_ = rows["V13"]                                     # minus strand: plus T>G is A>C in the transcript
    (e,) = variant_effects(txs["TOY_gB"], models["TOY_gB"], s, r, a)
    assert (e.codon_no, e.codon_pos, e.codon_ref, e.codon_alt, e.cds_change) == (2, 3, "AAA", "AAC", "c.6A>C")


def test_the_frameshift_is_described_from_the_first_changed_residue(toy, toy_models):
    txs, models, _ = toy_models
    rows = {v[0]: v for v in truth_rows(toy)}
    _, s, r, a, *_ = rows["V06"]
    (e,) = variant_effects(txs["TOY_gA"], models["TOY_gA"], s, r, a)
    assert e.protein == "p.Phe7Serfs" and "first changed amino acid 7: Phe>Ser" in e.detail
    assert "splice_region_variant" in e.terms and e.primary == "frameshift_variant"   # 3rd base of exon 2


def test_haplotype_effects_read_variants_together(toy_models, toy):
    txs, models, table = toy_models
    m = models["TOY_gA"]["TOY_gA.1"]
    by = {pr.piece.sample: pr for pr in table.piece_results}
    e = haplotype_effect(m, by["ALT3"].keys)       # start lost + an inserted Asn + a deleted Arg, all on one protein
    assert e.primary == "start_lost" and e.protein == "p.[Met1Thr;Ala2_Glu3insAsn;Arg8del]"
    assert haplotype_effect(m, by["ALT2"].keys).primary == "stop_gained"          # TGG>TAG
    assert haplotype_effect(m, by["ALT5"].keys).primary == "frameshift_variant"
    e1 = haplotype_effect(m, by["ALT1"].keys)                                      # synonymous + missense + UTR/intron variants
    assert (e1.primary, e1.protein) == ("missense_variant", "p.Phe4Ser")       # the silent Glu3 change leaves no trace
    assert haplotype_effect(models["TOY_gB"]["TOY_gB.1"], by["ALT3"].keys) is None  # ALT3 has nothing in gene B


# ----------------------------------------------------------------------------- 2. hand-built edge cases
def mini_gene(exons, strand="+", seq="", cds=None, phase=0):
    tx = Transcript("T", strand, list(exons), list(cds if cds is not None else exons))
    tx.phase = phase
    return tx, (lambda s, e: seq[s:e])


def test_two_variants_in_one_codon_are_read_together():
    seq = "ATGAGTGGTTAA"                                           # M S G *   (AGT = Ser at codon 2)
    tx, get = mini_gene([(0, 12)], seq=seq)
    m = CdsModel(tx, get)
    a = classify(m, [(3, "A", "T")])                               # AGT > TGT : Cys
    b = classify(m, [(4, "G", "C")])                               # AGT > ACT : Thr
    both = classify(m, [(3, "A", "T"), (4, "G", "C")])            # AGT > TCT : Ser again
    assert (a.primary, a.protein) == ("missense_variant", "p.Ser2Cys")
    assert (b.primary, b.protein) == ("missense_variant", "p.Ser2Thr")
    assert (both.primary, both.protein) == ("synonymous_variant", "p.Ser2=")      # one by one would have given two missense calls


def test_edit_order_does_not_matter():
    tx, get = mini_gene([(0, 12)], seq="ATGAGTGGTTAA")
    m = CdsModel(tx, get)
    e1 = classify(m, [(3, "A", "T"), (8, "T", "A")])
    e2 = classify(m, [(8, "T", "A"), (3, "A", "T")])
    assert (e1.primary, e1.protein) == (e2.primary, e2.protein)


def test_stop_codon_changes():
    tx, get = mini_gene([(0, 9)], seq="ATGGGTTAA")                # M G *
    m = CdsModel(tx, get)
    retained = classify(m, [(8, "A", "G")])                        # TAA > TAG: still a stop
    lost = classify(m, [(7, "A", "C")])                            # TAA > TCA: Ser
    assert (retained.primary, retained.protein) == ("stop_retained_variant", "p.Ter3=")
    assert (lost.primary, lost.protein) == ("stop_lost", "p.Ter3Ser")


def test_in_frame_changes_across_codon_boundaries():
    tx, get = mini_gene([(0, 15)], seq="ATGGAAGAAGGTTAA")          # M E E G *
    m = CdsModel(tx, get)
    d = classify(m, [(4, "AAG", "")])                              # 3 bases out of the middle of two codons: one Glu goes
    assert (d.primary, d.protein) == ("inframe_deletion", "p.Glu3del")
    r = classify(m, [(4, "AAG", "CCC")])                           # same bases replaced: two residues change
    assert (r.primary, r.protein) == ("missense_variant", "p.Glu2_Glu3delinsAlaGln")
    i = classify(m, [(6, "", "TTT")])                              # a whole codon inserted inside codon 2
    assert i.primary in ("inframe_insertion", "protein_altering_variant")


def test_frameshift_details():
    tx, get = mini_gene([(0, 15)], seq="ATGAATGAAAAATAA")          # M N E K *
    m = CdsModel(tx, get)
    ins = classify(m, [(4, "", "T")])                              # ATG ATA TGA: a stop two amino acids in
    assert (ins.primary, ins.protein) == ("frameshift_variant", "p.Asn2Ilefs")
    assert "new stop after 2 amino acids (reference 4)" in ins.detail
    dele = classify(m, [(3, "A", "")])                             # ATG ATG AAA AAT AA: no stop before the CDS ends
    assert dele.primary == "frameshift_variant" and "no stop within the original coding sequence" in dele.detail


def test_variant_that_runs_past_the_cds_edge_is_not_guessed():
    tx, get = mini_gene([(0, 12)], seq="CCCATGGGTTAA", cds=[(3, 12)])   # 3 bases of 5' UTR, then M G *
    m = CdsModel(tx, get)
    e = classify(m, [(1, "CCAT", "")])                              # deletes UTR bases and the A of ATG
    assert (e.primary, e.protein) == ("coding_sequence_variant", "?")
    assert classify(m, [(0, "C", "G")]) is None                     # entirely in the UTR: not a coding variant


def test_reading_frame_offset():
    tx, get = mini_gene([(0, 11)], seq="TCATGGGTTAA", phase=2)      # first two bases finish a codon from upstream: M G * after them
    m = CdsModel(tx, get)
    assert m.ref_protein == "MG*" and m.ok
    e = classify(m, [(6, "G", "C")])                                # GGT > GCT
    assert (e.primary, e.protein, e.codon_no) == ("missense_variant", "p.Gly2Ala", 2)
    assert classify(m, [(1, "C", "G")]).protein == "?"              # inside the leading partial codon: not translated


def test_reference_problems_are_reported():
    tx, get = mini_gene([(0, 9)], seq="CTGGGTTAA")
    assert CdsModel(tx, get).problems == ["does not start with M"]
    tx, get = mini_gene([(0, 10)], seq="ATGGGTTAAC")
    assert "length is not a multiple of 3" in CdsModel(tx, get).problems
    tx, get = mini_gene([(0, 12)], seq="ATGTAAGGTTAA")
    assert CdsModel(tx, get).problems == ["internal stop codon"]


def test_non_coding_transcript_and_boundary_insertions():
    nc = Transcript("N", "+", [(0, 10), (20, 30)], [])
    (e,) = variant_effects([nc], {"N": None}, 5, "A", "C")
    assert e.primary == "non_coding_transcript_exon_variant"
    seq = "ATGGGTTAA" + "A" * 10 + "ATGGGTTAA"
    tx, get = mini_gene([(0, 9), (19, 28)], seq=seq)
    m = CdsModel(tx, get)
    assert classify(m, [(9, "", "T")]) is None and classify(m, [(19, "", "T")]) is None      # at an exon edge: not inside the CDS
    (e,) = variant_effects([tx], {"T": m}, 9, "", "T")
    assert e.primary in ("intron_variant", "splice_donor_variant")


# ----------------------------------------------------------------------------- splice sites
@pytest.mark.parametrize("strand", ["+", "-"])
def test_splice_terms_by_distance_from_the_boundary(strand):
    tx = Transcript("T", strand, [(0, 30), (50, 80)], [(0, 30), (50, 80)])         # intron [30, 50)
    near_5, near_3 = ("donor", "acceptor") if strand == "+" else ("acceptor", "donor")  # which end of the intron is 5' in the transcript
    f = lambda p: splice_terms(tx, p, p + 1)
    assert f(30) == f(31) == {f"splice_{near_5}_variant"}
    assert f(48) == f(49) == {f"splice_{near_3}_variant"}
    assert all(f(p) == {"splice_region_variant"} for p in (32, 37, 42, 47))         # intron bases 3-8 from either end
    assert f(38) == f(41) == set() and f(40) == set()
    assert all(f(p) == {"splice_region_variant"} for p in (27, 28, 29, 50, 51, 52))  # 3 exon bases next to the boundary
    assert f(26) == set() and f(53) == set() and f(10) == set()
    assert splice_terms(tx, 30, 30) == {f"splice_{near_5}_variant", "splice_region_variant"}   # an insertion is placed by its two neighbours


def test_splice_site_variant_replaces_the_plain_intron_call():
    tx = Transcript("T", "+", [(0, 30), (50, 80)], [(0, 30), (50, 80)])
    (e,) = variant_effects([tx], {"T": None}, 30, "G", "A")
    assert e.primary == "splice_donor_variant" and "intron_variant" not in e.terms
    (e,) = variant_effects([tx], {"T": None}, 40, "G", "A")
    assert e.primary == "intron_variant"


# ----------------------------------------------------------------------------- 3. random multi-exon genes, both strands
NONSTOP = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if CODON[a + b + c] != "*"]


def random_gene(rng, valid=True):
    """A genome string, exon intervals (plus coordinates) and a strand. valid=True gives a real ORF (ATG, no internal stop,
    final stop) cut into 1-4 exons at arbitrary, non-codon-aligned places; valid=False is plain random sequence."""
    strand = rng.choice("+-")
    if valid:
        cds = "ATG" + "".join(rng.choice(NONSTOP) for _ in range(rng.randint(8, 30))) + rng.choice(["TAA", "TAG", "TGA"])
        n_ex = rng.randint(1, min(4, len(cds) // 12))
        cuts = sorted(rng.sample(range(10, len(cds) - 9), n_ex - 1)) if n_ex > 1 else []
        while any(b - a < 9 for a, b in zip([0] + cuts, cuts + [len(cds)])):
            cuts = sorted(rng.sample(range(10, len(cds) - 9), n_ex - 1))
        plus = revcomp(cds) if strand == "-" else cds
        bounds = [0] + cuts + [len(cds)]
        pieces = [plus[a:b] for a, b in zip(bounds, bounds[1:])]
    else:
        pieces = ["".join(rng.choice("ACGT") for _ in range(rng.randint(14, 60))) for _ in range(rng.randint(1, 4))]
    genome, exons = "".join(rng.choice("ACGT") for _ in range(rng.randint(5, 15))), []
    for k, piece in enumerate(pieces):
        if k:
            genome += "".join(rng.choice("ACGT") for _ in range(rng.randint(10, 30)))
        exons.append((len(genome), len(genome) + len(piece)))
        genome += piece
    return genome + "".join(rng.choice("ACGT") for _ in range(10)), exons, strand


def random_edits(rng, genome, exons):
    """Non-overlapping edits that lie wholly inside exons (insertions and deletions away from the exon edge)."""
    edits = []
    for es, ee in exons:
        cur = es
        for _ in range(rng.randint(0, 3)):
            kind = rng.choice(["snv", "snv", "mnv", "ins", "del", "delins"])
            if kind in ("snv", "mnv"):
                ln = 1 if kind == "snv" else rng.randint(2, 3)
                s = rng.randint(cur, ee - ln) if ee - ln >= cur else None
                if s is None:
                    break
                alt = "".join(rng.choice([c for c in "ACGT" if c != genome[s + i]]) for i in range(ln))
                edits.append((s, genome[s : s + ln], alt))
                cur = s + ln + 1
            elif kind == "ins":
                s = rng.randint(max(cur, es + 1), ee - 1) if ee - 1 >= max(cur, es + 1) else None
                if s is None:
                    break
                edits.append((s, "", "".join(rng.choice("ACGT") for _ in range(rng.randint(1, 7)))))
                cur = s + 1
            else:
                ln = rng.randint(1, 6)
                lo = max(cur, es + 1)
                s = rng.randint(lo, ee - 1 - ln) if ee - 1 - ln >= lo else None
                if s is None:
                    break
                alt = "" if kind == "del" else "".join(rng.choice("ACGT") for _ in range(rng.randint(1, 5)))
                if alt == genome[s : s + ln]:
                    break
                edits.append((s, genome[s : s + ln], alt))
                cur = s + ln + 1
    return edits


def naive_alt_cds(genome, exons, strand, edits):
    """Edit the genome, move every exon boundary by the length changes before it, cut the exons out."""
    g2 = genome
    for s, r, a in sorted(edits, reverse=True):
        g2 = g2[:s] + a + g2[s + len(r) :]
    delta = lambda x: sum(len(a) - len(r) for s, r, a in edits if s < x)
    plus = "".join(g2[es + delta(es) : ee + delta(ee)] for es, ee in exons)
    return revcomp(plus) if strand == "-" else plus


@pytest.mark.parametrize("seed", range(400))
def test_random_genes_rebuild_the_cds_the_naive_way(seed):
    rng = random.Random(seed)
    genome, exons, strand = random_gene(rng, valid=True)
    edits = random_edits(rng, genome, exons)
    tx = Transcript("T", strand, exons, exons)
    m = CdsModel(tx, lambda s, e: genome[s:e])
    plus_ref = "".join(genome[es:ee] for es, ee in exons)
    assert m.ref_cds == (revcomp(plus_ref) if strand == "-" else plus_ref)
    assert m.ok, m.problems
    alt_cds, t = apply_edits(m, edits)
    assert alt_cds == naive_alt_cds(genome, exons, strand, edits), (seed, strand, exons, edits)
    assert t.net == sum(len(a) - len(r) for s, r, a in edits) and t.n == len(edits) and not t.partial
    if edits:
        eff = classify(m, edits)
        assert eff is not None and (eff.protein.startswith("p.") or eff.protein == "?")
        assert ("frameshift_variant" in eff.terms) == (t.net % 3 != 0)
        for e in edits:                                            # each one alone must also work
            assert classify(m, [e]) is not None


@pytest.mark.parametrize("seed", range(200))
def test_random_sequence_with_stops_in_frame_never_crashes(seed):
    """Pseudogenes and bad annotations exist: random sequence has internal stops, and edits can fall after the first one."""
    rng = random.Random(seed)
    genome, exons, strand = random_gene(rng, valid=False)
    edits = random_edits(rng, genome, exons)
    m = CdsModel(Transcript("T", strand, exons, exons), lambda s, e: genome[s:e])
    assert apply_edits(m, edits)[0] == naive_alt_cds(genome, exons, strand, edits)
    for e in [edits] + [[x] for x in edits]:
        if e:
            eff = classify(m, e)
            assert eff is not None and eff.primary in ("coding_sequence_variant",) or eff.protein.startswith("p.")


def test_thousands_of_random_edits_agree_with_the_naive_rebuild():
    """Heavier version of the test above; still runs in a few seconds."""
    bad = total = 0
    for seed in range(1000, 4000):
        rng = random.Random(seed)
        genome, exons, strand = random_gene(rng, valid=seed % 2 == 0)
        edits = random_edits(rng, genome, exons)
        m = CdsModel(Transcript("T", strand, exons, exons), lambda s, e: genome[s:e])
        alt_cds, t = apply_edits(m, edits)
        total += len(edits)
        bad += alt_cds != naive_alt_cds(genome, exons, strand, edits)
    assert total > 4000 and bad == 0


def naive_snv_class(ref_cds, alt_cds):
    """Whole-frame comparison, no protein diffing: the simplest thing that can be right for a single substitution."""
    r, a = translate_all(ref_cds), translate_all(alt_cds)
    k = len(r) - 1                                       # a valid gene ends at its first stop
    if a[0] != "M":
        return "start_lost"
    if a[k] != "*":
        return "stop_lost"
    if any(a[i] == "*" and r[i] != "*" for i in range(k)):
        return "stop_gained"
    if a == r:
        changed = [i for i in range(len(r)) if ref_cds[3 * i : 3 * i + 3] != alt_cds[3 * i : 3 * i + 3]]
        return "stop_retained_variant" if changed == [k] else "synonymous_variant"
    return "missense_variant"


def test_random_snvs_match_a_naive_whole_frame_classification():
    from collections import Counter
    seen = Counter()
    for seed in range(5000, 8000):
        rng = random.Random(seed)
        genome, exons, strand = random_gene(rng, valid=True)
        es, ee = rng.choice(exons)
        s = rng.randint(es, ee - 1)
        edit = (s, genome[s], rng.choice([c for c in "ACGT" if c != genome[s]]))
        m = CdsModel(Transcript("T", strand, exons, exons), lambda a, b: genome[a:b])
        want = naive_snv_class(m.ref_cds, naive_alt_cds(genome, exons, strand, [edit]))
        got = classify(m, [edit]).primary
        assert got == want, (seed, strand, exons, edit, got, want)
        seen[want] += 1
    # the random draw really exercised every class, on both strands
    assert {"synonymous_variant", "missense_variant", "stop_gained", "start_lost", "stop_lost", "stop_retained_variant"} <= set(seen)
