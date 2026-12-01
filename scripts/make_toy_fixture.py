#!/usr/bin/env python3
# Author: Kristina Gagalova
# Date: 2026-11-30
"""Generate the toy test set in tests/fixtures/toy/ (GFA 1.1, GFF3, expected variants).

Why a toy set: it is tiny, deterministic, and every variant has a hand-written expected
consequence ("truth"), so parser and classifier tests do not depend on the 4 GB rice graph.

Layout of the fake chromosome `chr1` (reference sample REF):
  flank | gene A (+ strand, 2 exons, 1 intron, UTRs) | spacer | gene B (- strand, 1 exon) | flank

Haplotypes: ALT1..ALT5 carry different variants. ALT3 is stored REVERSE-COMPLEMENTED (walk uses
'<'), and alt contigs have different names (ctg names differ from 'chr1') on purpose.

Run:  python3 scripts/make_toy_fixture.py            (writes the files)
      python3 scripts/make_toy_fixture.py --check    (verify committed files are up to date)
"""
from __future__ import annotations

import argparse
import sys
from dataclasses import dataclass, field
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "tests" / "fixtures" / "toy"

# ------------------------------------------------------------------ sequence helpers
_COMP = str.maketrans("ACGT", "TGCA")
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: _AA[i] for i, (a, b, c) in enumerate((x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG")}


def rc(s: str) -> str:
    return s.translate(_COMP)[::-1]


def translate(cds: str) -> str:
    return "".join(CODON[cds[i : i + 3]] for i in range(0, len(cds) - len(cds) % 3, 3))


AA3 = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His", "I": "Ile",
       "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val", "*": "Ter"}


def to_stop(prot: str) -> str:
    return prot.split("*")[0] + "*" if "*" in prot else prot


def protein_label(ref_p: str, alt_p: str, frameshift: bool, codon: int) -> str:
    """HGVS-style protein change from two protein strings: first changed residue, trimmed ends."""
    i = 0
    while i < min(len(ref_p), len(alt_p)) and ref_p[i] == alt_p[i]:
        i += 1
    if i < len(alt_p) and alt_p[i] == "*" and i < len(ref_p) - 1:          # a stop appears where there was none
        return f"p.{AA3[ref_p[i]]}{i + 1}Ter"
    if frameshift:
        return f"p.{AA3[ref_p[i]]}{i + 1}{AA3[alt_p[i]]}fs"
    j = 0
    while j < min(len(ref_p), len(alt_p)) - i and ref_p[-1 - j] == alt_p[-1 - j]:
        j += 1
    r, a = ref_p[i : len(ref_p) - j], alt_p[i : len(alt_p) - j]
    if not r and not a:
        return f"p.{AA3[ref_p[codon - 1]]}{codon}="
    if len(r) == 1 and len(a) == 1:
        return f"p.{AA3[r]}{i + 1}{AA3[a]}"
    if not r:
        return f"p.{AA3[ref_p[i - 1]]}{i}_{AA3[ref_p[i]]}{i + 1}ins{''.join(AA3[x] for x in a)}"
    if not a:
        return f"p.{AA3[r[0]]}{i + 1}del" if len(r) == 1 else f"p.{AA3[r[0]]}{i + 1}_{AA3[r[-1]]}{i + len(r)}del"
    return f"p.{AA3[r[0]]}{i + 1}_{AA3[r[-1]]}{i + len(r)}delins{''.join(AA3[x] for x in a)}"


# ------------------------------------------------------------------ reference design
FLANK_L = "ACGTTGCAAGGCTTAACCGGATATCGCGTA"
A_5UTR = "CTTCAGCTAGGTTACCAGTC"
A_E1 = "ATGGCTGAATTCAAG"  # M A E F K
A_INTRON = "GTAAGTCCCCTTTTTTTCAG"
A_E2 = "GGATTCCGGAAATGGTAA"  # G F R K W *
A_3UTR = "GCTTAGGCATCCAAT"
SPACER = "TTAGGCATTCGACCATGGATCAGGTCCTAAGGTTCA"
B_5UTR = "CAGGTCAAGTCCATT"
B_CDS = "ATGAAATGGGGGTTTTGA"  # M K W G F *   (read on the minus strand)
B_3UTR = "TGGACTTAGCAATC"
FLANK_R = "GGCATCGATCCGTAAGCTTAGC"

A_CDS = A_E1 + A_E2
B_BLOCK = rc(B_5UTR + B_CDS + B_3UTR)  # what the plus strand shows for gene B

parts = [("flank_l", FLANK_L), ("a_5utr", A_5UTR), ("a_e1", A_E1), ("a_intron", A_INTRON), ("a_e2", A_E2),
         ("a_3utr", A_3UTR), ("spacer", SPACER), ("b_block", B_BLOCK), ("flank_r", FLANK_R)]
POS: dict[str, tuple[int, int]] = {}  # name -> [start0, end0)
REF = ""
for _n, _s in parts:
    POS[_n] = (len(REF), len(REF) + len(_s))
    REF += _s


def a_cds_index(pos: int) -> int:
    """CDS offset of a plus-strand coordinate in gene A (inverse of a_cds_pos)."""
    e1 = POS["a_e1"]
    return pos - e1[0] if pos < e1[1] else len(A_E1) + pos - POS["a_e2"][0]


def a_cds_pos(off: int) -> int:
    """plus-strand 0-based coordinate of gene A CDS offset `off`"""
    return POS["a_e1"][0] + off if off < len(A_E1) else POS["a_e2"][0] + off - len(A_E1)


def b_cds_pos(off: int) -> int:
    """plus-strand 0-based coordinate of gene B CDS offset `off` (minus strand: counted from the end)"""
    cds_start = POS["b_block"][0] + len(B_3UTR)
    return cds_start + len(B_CDS) - 1 - off


# ------------------------------------------------------------------ variants (hand-labelled truth)
@dataclass
class Variant:
    id: str
    start0: int  # plus-strand, 0-based
    ref_len: int  # 0 = insertion
    alt: str  # plus-strand allele ('' = deletion)
    carriers: list[str]
    gene: str
    consequence: str
    protein: str = "-"
    note: str = ""
    ref: str = field(init=False, default="")

    def __post_init__(self):
        self.ref = REF[self.start0 : self.start0 + self.ref_len]


def snv_a(off, new, **kw):
    p = a_cds_pos(off)
    return dict(start0=p, ref_len=1, alt=new, gene="TOY_gA", **kw)


def snv_b(off, new_cds_base, **kw):  # allele given on the CDS (minus) strand
    p = b_cds_pos(off)
    return dict(start0=p, ref_len=1, alt=new_cds_base.translate(_COMP), gene="TOY_gB", **kw)


V = [
    Variant(carriers=["ALT1", "ALT4"], id="V01", consequence="synonymous_variant", protein="p.Glu3=", note="GAA>GAG", **snv_a(8, "G")),
    Variant(carriers=["ALT1"], id="V02", consequence="missense_variant", protein="p.Phe4Ser", note="TTC>TCC", **snv_a(10, "C")),
    Variant(carriers=["ALT2"], id="V03", consequence="stop_gained", protein="p.Trp10Ter", note="TGG>TAG", **snv_a(28, "A")),
    Variant(carriers=["ALT4"], id="V04", consequence="stop_lost", protein="p.Ter11Gln", note="TAA>CAA", **snv_a(30, "C")),
    Variant(carriers=["ALT3"], id="V05", consequence="start_lost", protein="p.Met1Thr", note="ATG>ACG", **snv_a(1, "C")),
    Variant(carriers=["ALT5"], id="V06", consequence="frameshift_variant", protein="p.Phe7Serfs",
            note="delete A (CDS 17); codon 6 GGA>GGT is silent, first changed residue is 7",
            start0=a_cds_pos(17), ref_len=1, alt="", gene="TOY_gA"),
    Variant(carriers=["ALT3"], id="V07", consequence="inframe_insertion", protein="p.Ala2_Glu3insAsn", note="insert AAC after CDS 5",
            start0=a_cds_pos(6), ref_len=0, alt="AAC", gene="TOY_gA"),
    Variant(carriers=["ALT3"], id="V08", consequence="inframe_deletion", protein="p.Arg8del", note="delete CGG (CDS 21-23)",
            start0=a_cds_pos(21), ref_len=3, alt="", gene="TOY_gA"),
    # --- gene A, non-coding
    Variant(carriers=["ALT1"], id="V09", consequence="intron_variant", note="intron offset 8 C>T",
            start0=POS["a_intron"][0] + 8, ref_len=1, alt="T", gene="TOY_gA"),
    Variant(carriers=["ALT1"], id="V10", consequence="5_prime_UTR_variant", note="5'UTR offset 5",
            start0=POS["a_5utr"][0] + 5, ref_len=1, alt="T", gene="TOY_gA"),
    Variant(carriers=["ALT1"], id="V11", consequence="3_prime_UTR_variant", note="3'UTR offset 4",
            start0=POS["a_3utr"][0] + 4, ref_len=1, alt="T", gene="TOY_gA"),
    Variant(carriers=["ALT4"], id="V12", consequence="intergenic_variant", note="spacer offset 10",
            start0=POS["spacer"][0] + 10, ref_len=1, alt="T", gene="-"),
    # --- gene B (minus strand); alt shown on the plus strand in the graph
    Variant(carriers=["ALT1"], id="V13", consequence="missense_variant", protein="p.Lys2Asn", note="AAA>AAC (CDS strand)", **snv_b(5, "C")),
    Variant(carriers=["ALT2"], id="V14", consequence="stop_gained", protein="p.Trp3Ter", note="TGG>TAG (CDS strand)", **snv_b(7, "A")),
    Variant(carriers=["ALT1"], id="V15", consequence="synonymous_variant", protein="p.Gly4=", note="GGG>GGA (CDS strand)", **snv_b(11, "A")),
]
V.sort(key=lambda v: (v.start0, v.ref_len))

# (sample, hap, seqid, stored_reverse)
HAPLOTYPES = [("REF", 0, "chr1", False), ("ALT1", 1, "chr1", False), ("ALT2", 1, "chr1", False),
              ("ALT3", 1, "ctg_alt3", True), ("ALT4", 1, "chr1", False), ("ALT5", 1, "scaffold_5", False)]


# ------------------------------------------------------------------ graph construction
def build():
    """Return (segments, haplotype_walks). Segment ids are 1-based, ordered along the reference."""
    segs: list[str] = []

    def new(seq: str) -> int:
        segs.append(seq)
        return len(segs)

    backbone = []  # items: ("b", segid) or ("v", variant, ref_segid|None, alt_segid|None)
    cur = 0
    for v in V:
        assert v.start0 > cur, f"{v.id} touches the previous variant; leave at least 1 backbone base"
        backbone.append(("b", new(REF[cur : v.start0])))
        ref_id = new(v.ref) if v.ref_len else None
        alt_id = new(v.alt) if v.alt else None
        backbone.append(("v", v, ref_id, alt_id))
        cur = v.start0 + v.ref_len
    backbone.append(("b", new(REF[cur:])))

    walks = {}
    for sample, hap, seqid, rev in HAPLOTYPES:
        path = []
        for item in backbone:
            if item[0] == "b":
                path.append(item[1])
            else:
                _, v, ref_id, alt_id = item
                chosen = alt_id if sample in v.carriers else ref_id
                if chosen is not None:
                    path.append(chosen)
        walks[(sample, hap, seqid)] = (path, rev)
    return segs, walks


def apply_variants(sample: str) -> str:
    out, cur = [], 0
    for v in V:
        out.append(REF[cur : v.start0])
        out.append(v.alt if sample in v.carriers else v.ref)
        cur = v.start0 + v.ref_len
    out.append(REF[cur:])
    return "".join(out)


def walk_sequence(segs, path, rev) -> str:
    s = "".join(segs[i - 1] for i in path)
    return rc(s) if rev else s


def render_gfa(segs, walks) -> str:
    lines = ["H\tVN:Z:1.1\tRS:Z:REF"]  # same shape as the real rice graph: H VN:Z:1.1 RS:Z:<reference sample>
    lines += [f"S\t{i}\t{s}\tLN:i:{len(s)}" for i, s in enumerate(segs, 1)]
    edges = []
    seen = set()
    for (_, _, _), (path, _) in walks.items():
        for a, b in zip(path, path[1:]):
            if (a, b) not in seen:
                seen.add((a, b))
                edges.append((a, b))
    lines += [f"L\t{a}\t+\t{b}\t+\t0M" for a, b in sorted(edges)]
    for (sample, hap, seqid), (path, rev) in walks.items():
        seq_len = sum(len(segs[i - 1]) for i in path)
        walk = "".join(f"<{i}" for i in reversed(path)) if rev else "".join(f">{i}" for i in path)
        lines.append(f"W\t{sample}\t{hap}\t{seqid}\t0\t{seq_len}\t{walk}")
    return "\n".join(lines) + "\n"


def render_gff3() -> str:
    a_start, a_end = POS["a_5utr"][0], POS["a_3utr"][1]
    e1 = (POS["a_5utr"][0], POS["a_e1"][1])
    e2 = (POS["a_e2"][0], POS["a_3utr"][1])
    b_start, b_end = POS["b_block"]
    b3 = (b_start, b_start + len(B_3UTR))  # 3'UTR is first on the plus strand
    b_cds = (b3[1], b3[1] + len(B_CDS))
    b5 = (b_cds[1], b_end)
    rows = [
        ("gene", a_start, a_end, "+", ".", "ID=TOY_gA;Name=toy_gene_A"),
        ("mRNA", a_start, a_end, "+", ".", "ID=TOY_gA.1;Parent=TOY_gA"),
        ("five_prime_UTR", *POS["a_5utr"], "+", ".", "Parent=TOY_gA.1"),
        ("exon", *e1, "+", ".", "ID=TOY_gA.1.exon1;Parent=TOY_gA.1"),
        ("exon", *e2, "+", ".", "ID=TOY_gA.1.exon2;Parent=TOY_gA.1"),
        ("CDS", *POS["a_e1"], "+", "0", "ID=TOY_gA.1.cds1;Parent=TOY_gA.1"),
        ("CDS", *POS["a_e2"], "+", "0", "ID=TOY_gA.1.cds2;Parent=TOY_gA.1"),
        ("three_prime_UTR", *POS["a_3utr"], "+", ".", "Parent=TOY_gA.1"),
        ("gene", b_start, b_end, "-", ".", "ID=TOY_gB;Name=toy_gene_B"),
        ("mRNA", b_start, b_end, "-", ".", "ID=TOY_gB.1;Parent=TOY_gB"),
        ("three_prime_UTR", *b3, "-", ".", "Parent=TOY_gB.1"),
        ("exon", b_start, b_end, "-", ".", "ID=TOY_gB.1.exon1;Parent=TOY_gB.1"),
        ("CDS", *b_cds, "-", "0", "ID=TOY_gB.1.cds1;Parent=TOY_gB.1"),
        ("five_prime_UTR", *b5, "-", ".", "Parent=TOY_gB.1"),
    ]
    out = ["##gff-version 3", f"##sequence-region chr1 1 {len(REF)}"]
    for ftype, s0, e0, strand, phase, attrs in rows:
        out.append("\t".join(["chr1", "toy", ftype, str(s0 + 1), str(e0), ".", strand, phase, attrs]))
    return "\n".join(out) + "\n"


def render_expected() -> str:
    cols = ["id", "chrom", "start0", "ref", "alt", "carriers", "gene", "consequence", "protein", "note"]
    out = ["\t".join(cols)]
    for v in V:
        out.append("\t".join(["%s" % x for x in [v.id, "chr1", v.start0, v.ref or "-", v.alt or "-",
                                                 ",".join(v.carriers), v.gene, v.consequence, v.protein, v.note]]))
    return "\n".join(out) + "\n"


README = """# Toy test set

Generated by `scripts/make_toy_fixture.py`. Do not edit by hand; edit the script and regenerate.

| File | What it is |
|---|---|
| `toy.gfa` | GFA 1.1: header with `RS:Z:REF`, `S` (with `LN` tag), `L`, and `W` lines for 6 haplotypes |
| `toy.gff3` | Two genes on `chr1`: TOY_gA (+ strand, 2 exons, intron, UTRs) and TOY_gB (- strand) |
| `toy_ref.fa` | The reference sequence of `chr1` as FASTA (to test the graph-vs-FASTA check) |
| `expected_variants.tsv` | The 15 variants with hand-written expected consequence (the "truth") |

Things this set is built to catch:
- reference sample is `REF`; alt contigs are not all called `chr1` (`ctg_alt3`, `scaffold_5`)
- `ALT3` is stored as the reverse complement (walk uses `<`)
- one variant is shared by two haplotypes (V01) and must be reported once
- insertions (no reference segment), deletions (no alt segment), SNVs
- exons split by an intron (CDS offsets continue across it), a minus-strand gene
- start lost, stop gained, stop lost, synonymous, missense, frameshift, in-frame ins/del, UTR, intron, intergenic

`expected_variants.tsv` uses plus-strand, 0-based `start0`, with `-` for an empty allele.
"""


CODING = {"synonymous_variant", "missense_variant", "stop_gained", "stop_lost", "start_lost",
          "frameshift_variant", "inframe_insertion", "inframe_deletion"}


def mutated_a_cds(v: Variant) -> str:
    """Gene A CDS after applying one variant (exon boundaries shift when the variant changes length)."""
    mut = REF[: v.start0] + v.alt + REF[v.start0 + v.ref_len :]
    s1, t1 = POS["a_e1"]
    s2, t2 = POS["a_e2"]
    shift = len(v.alt) - v.ref_len
    if s1 <= v.start0 < t1:
        t1, s2, t2 = t1 + shift, s2 + shift, t2 + shift
    elif s2 <= v.start0 < t2:
        t2 += shift
    return mut[s1:t1] + mut[s2:t2]


def self_check():
    segs, walks = build()
    # 1. every walk spells the haplotype produced by applying its variants directly
    for (sample, _, _), (path, rev) in walks.items():
        got = walk_sequence(segs, path, rev)
        want = REF if sample == "REF" else apply_variants(sample)
        assert got == (rc(want) if rev else want), f"{sample}: walk does not spell the expected haplotype"
    # 2. reference proteins are sane, and gene B read from the plus strand gives its CDS
    assert translate(A_CDS) == "MAEFKGFRKW*", translate(A_CDS)
    assert translate(B_CDS) == "MKWGF*", translate(B_CDS)
    assert rc(REF[b_cds_pos(len(B_CDS) - 1) : b_cds_pos(0) + 1]) == B_CDS
    # 3. hand-written labels agree with an independent translation of each coding variant
    for v in V:
        if v.consequence not in CODING:
            continue
        if v.gene == "TOY_gA":
            ref_p, alt_p, shift = translate(A_CDS), to_stop(translate(mutated_a_cds(v))), len(v.alt) - v.ref_len
            _label_check(v, ref_p, alt_p, shift)
            codon = ((a_cds_index(v.start0)) // 3) + 1
        else:
            off = b_cds_pos(0) - v.start0
            assert rc(v.ref) == B_CDS[off], f"{v.id}: reference base does not match the CDS"
            cds = B_CDS[:off] + rc(v.alt) + B_CDS[off + 1 :]
            ref_p, alt_p, shift = translate(B_CDS), to_stop(translate(cds)), 0
            _label_check(v, ref_p, alt_p, 0)
            codon = off // 3 + 1
        assert v.protein == protein_label(ref_p, alt_p, shift % 3 != 0, codon), (v.id, v.protein, protein_label(ref_p, alt_p, shift % 3 != 0, codon))
    # 4. variants are separated, carriers are known samples
    known = {h[0] for h in HAPLOTYPES}
    for x, y in zip(V, V[1:]):
        assert x.start0 + x.ref_len < y.start0, f"{x.id} and {y.id} are adjacent or overlap"
    assert all(set(v.carriers) <= known for v in V)


def _label_check(v, ref_p, alt_p, shift):
    if shift % 3:
        assert v.consequence == "frameshift_variant", v.id
        return
    if shift:
        assert v.consequence in {"inframe_insertion", "inframe_deletion"} and len(alt_p) - len(ref_p) == shift // 3, v.id
        return
    diffs = [(i, a, b) for i, (a, b) in enumerate(zip(ref_p, alt_p)) if a != b]
    if not diffs:
        assert v.consequence == "synonymous_variant", v.id
        return
    (i, a, b), = diffs
    if i == 0:
        assert v.consequence == "start_lost", v.id
    elif b == "*":
        assert v.consequence == "stop_gained", v.id
    elif a == "*":
        assert v.consequence == "stop_lost", v.id
    else:
        assert v.consequence == "missense_variant", v.id


def render_all() -> dict[str, str]:
    self_check()
    segs, walks = build()
    return {"toy.gfa": render_gfa(segs, walks), "toy.gff3": render_gff3(),
            "expected_variants.tsv": render_expected(), "toy_ref.fa": f">chr1 toy reference\n{REF}\n", "README.md": README}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true", help="fail if the committed files differ from a fresh build")
    ap.add_argument("--outdir", default=str(OUT))
    args = ap.parse_args(argv)
    files = render_all()
    out = Path(args.outdir)
    if args.check:
        stale = [n for n, t in files.items() if not (out / n).exists() or (out / n).read_text() != t]
        if stale:
            print("Out of date:", ", ".join(stale), file=sys.stderr)
            return 1
        print("Toy fixture is up to date.")
        return 0
    out.mkdir(parents=True, exist_ok=True)
    for n, t in files.items():
        (out / n).write_text(t)
    print(f"Wrote {len(files)} files to {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
