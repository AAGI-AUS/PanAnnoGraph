"""One gene, analysed: variants, their effects on every transcript, and each haplotype's protein.

This is the single place where a `VariantTable` (from variants.py) becomes the tables people read. The one-gene
command (`variants`) and the genome-wide command (`genome`) both call `analyze_gene`, so they cannot drift apart.
"""
from __future__ import annotations

from dataclasses import dataclass, field

from .consequence import CdsModel, Effect, haplotype_effect, variant_effects
from .dna import revcomp
from .models import Transcript, locate_gene
from .variants import Variant, VariantTable, short

VARIANT_COLUMNS = ["id", "chrom", "start1", "start0", "kind", "ref", "alt", "ref_len", "alt_len",
                   "strand", "gene_pos", "ref_tx", "alt_tx",
                   "carriers", "carrier_samples", "n_carrier_pieces", "n_carrier_samples",
                   "n_ref", "n_other", "n_missing", "n_pieces", "n_samples", "location", "consequence", "protein"]
EFFECT_COLUMNS = ["id", "start1", "ref", "alt", "ref_tx", "alt_tx", "transcript", "strand", "consequence", "all_terms", "protein",
                  "cds_change", "codon_no", "codon_pos", "codon_ref", "codon_alt", "detail"]
HAPLOTYPE_COLUMNS = ["piece", "sample", "transcript", "n_cds_variants", "consequence", "all_terms", "protein", "detail"]

CODING = {"synonymous_variant", "missense_variant", "stop_gained", "stop_lost", "start_lost", "frameshift_variant",
          "inframe_insertion", "inframe_deletion", "protein_altering_variant", "stop_retained_variant"}
HIGH_IMPACT = {"frameshift_variant", "stop_gained", "stop_lost", "start_lost", "splice_donor_variant", "splice_acceptor_variant"}


def combine(effs, attr: str) -> str:
    """One value if every transcript agrees, else `transcript:value;transcript:value`."""
    vals = [getattr(e, attr) for e in effs]
    if len(set(map(str, vals))) == 1:
        return str(vals[0])
    return ";".join(f"{e.transcript}:{v}" for e, v in zip(effs, vals))


def gene_position(strand: str, g0: int, g1: int, start0: int, end0: int) -> int:
    """1-based position inside the gene, counted in the direction of transcription, of the first reference base the
    variant touches (for an insertion: the base after the insertion point, in that direction)."""
    if strand == "-":
        return g1 - end0 + 1 if end0 > start0 else g1 - start0 + 1
    return start0 - g0 + 1


@dataclass
class Protein:
    transcript: str
    strand: str
    coding: bool
    rebuilt: bool  # False when the CDS lies outside the region that was read from the graph
    cds_bp: int = 0
    amino_acids: int = 0
    ok: bool = False
    problems: list[str] = field(default_factory=list)


@dataclass
class GeneAnalysis:
    table: VariantTable
    models: dict
    proteins: list[Protein]
    inside: list[Variant]
    effects: dict  # variant id -> [Effect per transcript]
    rows: list[dict]  # one per variant, keys = VARIANT_COLUMNS
    effect_rows: list[list]  # one per variant x transcript, columns = EFFECT_COLUMNS
    hap_rows: list[list]  # one per piece x coding transcript, columns = HAPLOTYPE_COLUMNS


def build_models(txs: list[Transcript], table: VariantTable) -> tuple[dict, list[Protein]]:
    get_ref = lambda a, b: table.ref_seq[a - table.ref_start : b - table.ref_start]
    models: dict = {}
    proteins: list[Protein] = []
    for t in txs:
        if not t.coding:
            models[t.id] = None
            proteins.append(Protein(t.id, t.strand, False, False))
        elif t.cds[0][0] < table.ref_start or t.cds[-1][1] > table.ref_end:
            models[t.id] = None
            proteins.append(Protein(t.id, t.strand, True, False))
        else:
            m = CdsModel(t, get_ref)
            models[t.id] = m
            aa = len(m.ref_protein) - (1 if m.ref_protein.endswith("*") else 0)
            proteins.append(Protein(t.id, t.strand, True, True, m.L, aa, m.ok, list(m.problems)))
    return models, proteins


def analyze_gene(table: VariantTable, seqid: str, g0: int, g1: int, strand: str, txs: list[Transcript],
                 report_flank: int = 0, sample: str | None = None, plus_order: bool = False) -> GeneAnalysis:
    """`g0`, `g1`: gene start and end, 0-based half-open. Variants are reported if they touch [g0 - flank, g1 + flank)."""
    strand = "-" if strand == "-" else "+"
    models, proteins = build_models(txs, table)
    r0, r1 = g0 - report_flank, g1 + report_flank
    inside = [v for v in table.variants if r0 <= v.start0 < r1 or (v.ref and v.start0 < r1 and v.end0 > r0)]
    if sample:
        inside = [v for v in inside if any(c == sample or c.startswith(sample + "#") for c in v.carriers)]
    effects = {v.id: variant_effects(txs, models, v.start0, v.ref, v.alt) for v in inside} if txs else {}

    rows: list[dict] = []
    for v in inside:
        effs = effects.get(v.id, [])
        rows.append(dict(
            id=v.id, chrom=seqid, start1=v.start0 + 1, start0=v.start0, kind=v.kind, ref=short(v.ref), alt=short(v.alt),
            ref_len=len(v.ref), alt_len=len(v.alt), strand=strand, gene_pos=gene_position(strand, g0, g1, v.start0, v.end0),
            ref_tx=short(revcomp(v.ref) if strand == "-" else v.ref), alt_tx=short(revcomp(v.alt) if strand == "-" else v.alt),
            carriers=",".join(v.carriers), carrier_samples=",".join(v.carrier_samples),
            n_carrier_pieces=len(v.carriers), n_carrier_samples=len(v.carrier_samples),
            n_ref=v.n_ref, n_other=v.n_other, n_missing=len(v.missing), n_pieces=table.n_pieces, n_samples=table.n_samples,
            location=locate_gene(txs, v.start0, v.end0),
            consequence=combine(effs, "primary") if effs else "-", protein=combine(effs, "protein") if effs else "-"))
    if strand == "-" and not plus_order:
        rows.sort(key=lambda r: r["gene_pos"])   # list them in the order the transcript meets them

    effect_rows: list[list] = []
    for v in inside:
        for e in effects.get(v.id, []):
            effect_rows.append([
                v.id, v.start0 + 1, short(v.ref), short(v.alt), short(revcomp(v.ref) if strand == "-" else v.ref),
                short(revcomp(v.alt) if strand == "-" else v.alt), e.transcript, strand, e.primary, "&".join(e.terms),
                e.protein, e.cds_change, e.codon_no if e.codon_no is not None else "-",
                e.codon_pos if e.codon_pos is not None else "-", e.codon_ref, e.codon_alt, e.detail or "-"])

    hap_rows: list[list] = []
    for pr in table.piece_results:
        for t in txs:
            m = models.get(t.id)
            if m is None:
                continue
            e = haplotype_effect(m, pr.keys)
            hap_rows.append([pr.piece.label, pr.piece.sample, t.id, e.n_edits if e else 0, e.primary if e else "none",
                             "&".join(e.terms) if e else "-", e.protein if e else "-", (e.detail or "-") if e else "-"])
    return GeneAnalysis(table, models, proteins, inside, effects, rows, effect_rows, hap_rows)
