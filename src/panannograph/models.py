"""Transcript models from a GFF3 tree, and where a coordinate falls in them.

UTRs are derived as exon minus CDS, not read from the file: in the rice annotation only about two thirds of
transcripts have UTR features, so trusting them would mislabel the rest.

All coordinates are 0-based half-open on the plus strand, as in the graph code. A base is in the 5' UTR if it is
upstream of the CDS in the direction of transcription, so on a minus-strand gene the 5' UTR has the higher coordinates.
"""
from __future__ import annotations

from bisect import bisect_right
from dataclasses import dataclass, field

from .gff3 import Feature

CODING_PARTS = {"exon", "CDS"}
SKIP_AS_TRANSCRIPT = {"exon", "CDS", "five_prime_UTR", "three_prime_UTR", "UTR", "intron"}


@dataclass
class Transcript:
    id: str
    strand: str
    exons: list[tuple[int, int]]
    cds: list[tuple[int, int]]
    segments: list[tuple[int, int, str]] = field(default_factory=list)  # (start, end, class), sorted, no gaps inside
    phase: int = 0  # bases before the first complete codon (GFF3 phase of the first CDS piece in transcription order)

    def __post_init__(self) -> None:
        if not self.segments:                       # a hand-made Transcript works without build_transcripts
            self.segments = _segments(self.exons, self.cds, self.strand)

    @property
    def start0(self) -> int:
        return self.exons[0][0]

    @property
    def end0(self) -> int:
        return self.exons[-1][1]

    @property
    def coding(self) -> bool:
        return bool(self.cds)

    def cds_length(self) -> int:
        return sum(e - s for s, e in self.cds)

    @property
    def introns(self) -> list[tuple[int, int]]:
        return [(self.exons[i][1], self.exons[i + 1][0]) for i in range(len(self.exons) - 1)]


def _merge(iv: list[tuple[int, int]]) -> list[tuple[int, int]]:
    out: list[tuple[int, int]] = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def _segments(exons, cds, strand) -> list[tuple[int, int, str]]:
    exons, cds = _merge(exons), _merge(cds)
    lo = cds[0][0] if cds else None
    hi = cds[-1][1] if cds else None
    segs: list[tuple[int, int, str]] = []

    def utr(p: int) -> str:
        if lo is None:
            return "exon"
        if p < lo:
            return "5UTR" if strand != "-" else "3UTR"
        if p >= hi:
            return "3UTR" if strand != "-" else "5UTR"
        return "exon"  # between CDS pieces but outside them: should not happen in a clean annotation

    for i, (es, ee) in enumerate(exons):
        if i:
            segs.append((exons[i - 1][1], es, "intron"))
        cur = es
        for cs, ce in cds:
            if ce <= cur or cs >= ee:
                continue
            if cs > cur:
                segs.append((cur, cs, utr(cur)))
            a, b = max(cs, cur), min(ce, ee)
            segs.append((a, b, "CDS"))
            cur = b
        if cur < ee:
            segs.append((cur, ee, utr(cur)))
    return segs


def build_transcripts(tree: list[Feature]) -> list[Transcript]:
    """`tree` is a gene and all its descendants (gff3.collect_descendants). A transcript is any feature that has exon
    or CDS children; a gene with exon/CDS children and no mRNA is treated as one transcript."""
    kids: dict[str, list[Feature]] = {}
    for f in tree:
        for p in f.parents:
            kids.setdefault(p, []).append(f)
    out = []
    for f in tree:
        if f.type in SKIP_AS_TRANSCRIPT or not f.id:
            continue
        ch = kids.get(f.id, [])
        exons = [(c.start0, c.end0) for c in ch if c.type == "exon"]
        cds = [(c.start0, c.end0) for c in ch if c.type == "CDS"]
        if not exons and not cds:
            continue
        if not exons:
            exons = list(cds)
        exons = _merge(exons)
        tx = Transcript(f.id, f.strand, exons, _merge(cds))
        tx.segments = _segments(exons, cds, f.strand)
        pieces = [c for c in ch if c.type == "CDS"]
        if pieces:
            first = min(pieces, key=lambda c: c.start0) if f.strand != "-" else max(pieces, key=lambda c: c.end0)
            tx.phase = int(first.phase) if first.phase in ("0", "1", "2") else 0
        out.append(tx)
    return out


def locate(tx: Transcript, start0: int, end0: int) -> str:
    """Class of a reference interval within one transcript, e.g. 'CDS', 'intron', '5UTR', 'outside', or 'intron+CDS'
    when it crosses a boundary. An insertion (end0 == start0) is placed by the two bases around it."""
    if end0 <= start0:
        start0, end0 = start0 - 1, start0 + 1
    classes: list[str] = []

    def add(c: str) -> None:
        if not classes or classes[-1] != c:
            classes.append(c)

    if start0 < tx.start0:
        add("outside")
    i = max(bisect_right([s for s, _, _ in tx.segments], start0) - 1, 0)
    while i < len(tx.segments) and tx.segments[i][0] < end0:
        s, e, c = tx.segments[i]
        if e > start0:
            add(c)
        i += 1
    if end0 > tx.end0:
        add("outside")
    return "+".join(classes) if classes else "outside"


def locate_gene(txs: list[Transcript], start0: int, end0: int) -> str:
    """One string for all transcripts: the class itself when they agree, else `id:class;id:class`."""
    if not txs:
        return "outside"
    per = [(t.id, locate(t, start0, end0)) for t in txs]
    if len({c for _, c in per}) == 1:
        return per[0][1]
    return ";".join(f"{i}:{c}" for i, c in per)


def splice_terms(tx: Transcript, start0: int, end0: int) -> set[str]:
    """Sequence Ontology splice terms for an interval (an insertion is placed by the two bases around it).

    donor = the first 2 bases of an intron in the direction of transcription, acceptor = the last 2;
    splice region = up to 3 bases into the exon next to a boundary, or intron bases 3 to 8 from it."""
    if end0 <= start0:
        start0, end0 = start0 - 1, start0 + 1
    terms: set[str] = set()
    minus = tx.strand == "-"
    for a, b in tx.introns:                       # intron is [a, b)
        donor = (b - 2, b) if minus else (a, a + 2)
        acceptor = (a, a + 2) if minus else (b - 2, b)
        if start0 < donor[1] and end0 > donor[0]:
            terms.add("splice_donor_variant")
        if start0 < acceptor[1] and end0 > acceptor[0]:
            terms.add("splice_acceptor_variant")
        regions = [(a - 3, a), (b, b + 3), (a + 2, a + 8), (b - 8, b - 2)]      # exon sides, then intron sides
        if any(start0 < r1 and end0 > r0 for r0, r1 in regions):
            terms.add("splice_region_variant")
    return terms
