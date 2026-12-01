"""Variants from the graph: where a haplotype leaves the reference path and rejoins.

Method (written from the graph model, not from GrAnnoT's code):
  1. Each haplotype piece is read in the reference's direction (a reverse-stored walk is flipped).
  2. Anchors are oriented segments that occur exactly once in the reference and once in the haplotype. The longest
     run of anchors that keep the same order in both is kept (this drops anything rearranged).
  3. Between two consecutive anchors the two paths differ: that stretch is a bubble. Its two spellings
     (reference allele, haplotype allele) become variants:
       equal lengths  -> split at the bases that agree, so two SNVs inside one bubble stay two SNVs
       otherwise      -> trim shared ends, then left-align a pure insertion or deletion
  4. Identical variants from different haplotypes are merged; each lists who carries it, who has the
     reference allele, and who does not cover the position (missing).

Coordinates are 0-based on the reference sequence; an insertion has an empty reference allele and sits before
the base at `start0`.
"""
from __future__ import annotations

from bisect import bisect_left
from collections import Counter
from dataclasses import dataclass, field

from .dna import revcomp
from .gfa import GFAError, Walk, parse_p, parse_w

Token = tuple[str, str]  # (segment id, '+' or '-')
MAX_SPLIT = 500  # equal-length bubbles longer than this are not split into SNVs
SHOW = 50  # alleles longer than this are shortened when printed


@dataclass
class Piece:
    label: str
    sample: str
    hap: str
    seqid: str
    tokens: list[Token]
    start: int
    is_ref: bool = False
    flipped: bool = False


@dataclass
class PieceResult:
    piece: Piece
    keys: list[tuple[int, str, str]]  # (start0, ref, alt), sorted, non-overlapping
    cov_start: int | None  # reference interval this haplotype spells between its first and last anchor
    cov_end: int | None
    n_anchors: int
    warnings: list[str] = field(default_factory=list)


@dataclass
class Variant:
    id: str
    start0: int
    ref: str
    alt: str
    kind: str
    carriers: list[str]
    n_ref: int  # pieces that cover this site and carry NO variant there (really the reference allele)
    missing: list[str]  # pieces that do not cover this site
    n_other: int = 0  # pieces that cover this site but carry a DIFFERENT variant there (another allele)
    carrier_samples: list[str] = field(default_factory=list)  # distinct samples among the carrier pieces

    @property
    def end0(self) -> int:
        return self.start0 + len(self.ref)


@dataclass
class VariantTable:
    ref: Piece
    ref_start: int
    ref_end: int
    ref_seq: str
    variants: list[Variant]
    piece_results: list[PieceResult]
    n_pieces: int = 0
    n_samples: int = 0  # distinct samples among the pieces (a sample with a contig as well as a chromosome counts once)


# --------------------------------------------------------------------------------- reading
def read_pieces(path: str) -> tuple[list[Piece], dict[str, str]]:
    """Read every W/P line and every segment sequence of a SMALL graph (e.g. a `subset` output or a test fixture)."""
    seqs: dict[str, str] = {}
    walks: list[Walk] = []
    with open(path) as fh:
        for ln, line in enumerate(fh, 1):
            c = line[:1]
            if c == "S":
                f = line.rstrip("\n").split("\t")
                seqs[f[1]] = f[2]
            elif c in ("W", "P"):
                f = line.rstrip("\n").split("\t")
                try:
                    walks.append(parse_w(f) if c == "W" else parse_p(f))
                except (ValueError, GFAError) as e:
                    raise GFAError(f"line {ln}: {e}") from None
    return pieces_from_walks([(w.sample, w.hap, w.seqid, w.start or 0, list(w.steps())) for w in walks]), seqs


def pieces_from_walks(items) -> list[Piece]:
    """items: (sample, hap, seqid, start, tokens). Gives each piece a label: the sample name, or
    sample#hap#seqid when a sample has more than one piece (so none is ever merged away)."""
    count = Counter(i[0] for i in items)
    out = []
    for sample, hap, seqid, start, tokens in items:
        label = sample if count[sample] == 1 else f"{sample}#{hap}#{seqid}"
        out.append(Piece(label, sample, hap, seqid, tokens, start))
    return out


def split_reference(pieces: list[Piece], ref_sample: str, seqid: str | None = None) -> tuple[Piece, list[Piece]]:
    cands = [p for p in pieces if p.sample == ref_sample and (seqid is None or p.seqid == seqid)]
    if not cands:
        raise GFAError(f"no piece for reference sample '{ref_sample}'" + (f" on '{seqid}'" if seqid else ""))
    if len(cands) > 1:
        cands.sort(key=lambda p: -len(p.tokens))  # the long one is the chromosome; the rest become ordinary pieces
    ref = cands[0]
    ref.is_ref = True
    return ref, [p for p in pieces if p is not ref]


# --------------------------------------------------------------------------------- helpers
def oriented(seqs: dict[str, str], tok: Token) -> str:
    s = seqs[tok[0]]
    return s if tok[1] == "+" else revcomp(s)


def flip_tokens(tokens: list[Token]) -> list[Token]:
    return [(s, "-" if o == "+" else "+") for s, o in reversed(tokens)]


def _positions(tokens: list[Token]) -> dict[Token, list[int]]:
    d: dict[Token, list[int]] = {}
    for i, t in enumerate(tokens):
        d.setdefault(t, []).append(i)
    return d


def _lis(seq: list[int]) -> list[int]:
    """Indexes of one longest strictly increasing subsequence (patience sorting, O(n log n))."""
    tail_val: list[int] = []
    tail_idx: list[int] = []
    prev = [-1] * len(seq)
    for i, v in enumerate(seq):
        k = bisect_left(tail_val, v)
        if k:
            prev[i] = tail_idx[k - 1]
        if k == len(tail_val):
            tail_val.append(v)
            tail_idx.append(i)
        else:
            tail_val[k], tail_idx[k] = v, i
    out, i = [], (tail_idx[-1] if tail_idx else -1)
    while i != -1:
        out.append(i)
        i = prev[i]
    return out[::-1]


class RefLayout:
    def __init__(self, ref: Piece, seqs: dict[str, str]):
        self.tokens = ref.tokens
        self.starts: list[int] = []
        parts: list[str] = []
        pos = ref.start
        for t in ref.tokens:
            s = oriented(seqs, t)
            self.starts.append(pos)
            parts.append(s)
            pos += len(s)
        self.start, self.end, self.seq = ref.start, pos, "".join(parts)
        self.pos = _positions(ref.tokens)
        self.seg_pos = _positions([(t[0], "") for t in ref.tokens])

    def base(self, p: int) -> str:
        return self.seq[p - self.start]


# --------------------------------------------------------------------------------- normalising
def normalise(layout: RefLayout, pos: int, ref: str, alt: str, floor: int) -> tuple[int, str, str]:
    """Trim shared ends; left-align a pure insertion or deletion, but never left of `floor`."""
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while ref and alt and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    if bool(ref) != bool(alt):
        core = ref or alt
        while pos > floor and layout.base(pos - 1) == core[-1]:
            core = core[-1] + core[:-1]
            pos -= 1
        ref, alt = (core, "") if ref else ("", core)
    return pos, ref, alt


def decompose(layout: RefLayout, pos: int, ref: str, alt: str, floor: int) -> list[tuple[int, str, str]]:
    if ref == alt:
        return []
    if len(ref) == len(alt) and len(ref) <= MAX_SPLIT:
        out, i, n = [], 0, len(ref)
        while i < n:
            if ref[i] == alt[i]:
                i += 1
                continue
            j = i
            while j < n and ref[j] != alt[j]:
                j += 1
            out.append((pos + i, ref[i:j], alt[i:j]))
            i = j
        return out
    p, r, a = normalise(layout, pos, ref, alt, floor)
    return [(p, r, a)] if (r or a) else []


def sites_overlap(a: int, b: int, c: int, d: int) -> bool:
    """Do [a, b) and [c, d) touch the same site? Empty intervals are insertion points."""
    if a == b and c == d:
        return a == c
    if a == b:
        return c <= a < d
    if c == d:
        return a <= c < b
    return a < d and c < b


def kind_of(ref: str, alt: str) -> str:
    if not ref:
        return "INS"
    if not alt:
        return "DEL"
    if len(ref) == len(alt):
        return "SNV" if len(ref) == 1 else "MNV"
    return "DELINS"


# --------------------------------------------------------------------------------- one haplotype
def call_piece(layout: RefLayout, piece: Piece, seqs: dict[str, str]) -> PieceResult:
    warnings: list[str] = []
    tokens = piece.tokens
    # direction: compare orientations of segments seen once in each walk
    alt_seg = _positions([(t[0], "") for t in tokens])
    same = opp = 0
    for seg, rpos in layout.seg_pos.items():
        apos = alt_seg.get(seg)
        if len(rpos) == 1 and apos and len(apos) == 1:
            if layout.tokens[rpos[0]][1] == tokens[apos[0]][1]:
                same += 1
            else:
                opp += 1
    if opp > same:
        tokens = flip_tokens(tokens)
        piece.flipped = True

    alt_pos = _positions(tokens)
    pairs = sorted((ri[0], alt_pos[t][0]) for t, ri in layout.pos.items() if len(ri) == 1 and len(alt_pos.get(t, ())) == 1)
    if not pairs:
        return PieceResult(piece, [], None, None, 0, ["shares no unique segment with the reference; cannot call"])
    keep = _lis([a for _, a in pairs])
    anchors = [pairs[i] for i in keep]
    if len(anchors) < len(pairs):
        warnings.append(f"{len(pairs) - len(anchors)} shared segments are out of order (rearranged) and were ignored")

    bubbles = []  # (left anchor ref index, ref pos, ref allele, alt allele)
    for (r0, a0), (r1, a1) in zip(anchors, anchors[1:]):
        rt, at = layout.tokens[r0 + 1 : r1], tokens[a0 + 1 : a1]
        if rt == at:
            continue
        ra = "".join(oriented(seqs, t) for t in rt)
        aa = "".join(oriented(seqs, t) for t in at)
        bubbles.append((r0, layout.starts[r0 + 1], ra, aa))

    def build(local: bool) -> list[list[tuple[int, str, str]]]:
        out = []
        for r0, pos, ra, aa in bubbles:
            floor = layout.starts[r0] + 1 if local else layout.start  # +1: never land on the point where the previous bubble ended
            out.append(decompose(layout, pos, ra, aa, floor))
        return out

    def conflict(groups) -> bool:
        # a shifted indel may not start before the end of anything earlier in this haplotype
        # (that would slide it across a base this haplotype changed, or across an insertion point)
        prev_end = -1
        ins_at: set[int] = set()  # two insertions at one coordinate do not commute, so their order would be lost
        for g in groups:
            if any(k[0] < prev_end for k in g) or any(not k[1] and k[0] in ins_at for k in g):
                return True
            ins_at.update(k[0] for k in g if not k[1])
            if g:
                prev_end = max(prev_end, max(k[0] + len(k[1]) for k in g))
        return False

    groups = build(local=False)
    if conflict(groups):
        groups = build(local=True)
        warnings.append("some indels could not be left-aligned past a neighbouring variant")
    keys = sorted(k for g in groups for k in g)
    cov_start = layout.starts[anchors[0][0]]
    last = anchors[-1][0]
    cov_end = layout.starts[last] + len(oriented(seqs, layout.tokens[last]))
    return PieceResult(piece, keys, cov_start, cov_end, len(anchors), warnings)


# --------------------------------------------------------------------------------- whole region
def call_region(ref: Piece, others: list[Piece], seqs: dict[str, str]) -> VariantTable:
    layout = RefLayout(ref, seqs)
    results = [call_piece(layout, p, seqs) for p in others]
    sample_of = {pr.piece.label: pr.piece.sample for pr in results}
    by_key: dict[tuple[int, str, str], list[str]] = {}
    for pr in results:
        for k in pr.keys:
            by_key.setdefault(k, []).append(pr.piece.label)
    variants = []
    for n, k in enumerate(sorted(by_key, key=lambda k: (k[0], len(k[1]), k[2])), 1):
        start, r, a = k
        carriers = sorted(by_key[k])
        n_ref, n_other, missing = 0, 0, []
        end = start + len(r)
        for pr in results:
            if pr.piece.label in carriers:
                continue
            covered = pr.cov_start is not None and pr.cov_start <= start and end <= pr.cov_end
            if not covered:
                missing.append(pr.piece.label)
            elif any(sites_overlap(start, end, k[0], k[0] + len(k[1])) for k in pr.keys):
                n_other += 1  # has another allele at this site (e.g. a different repeat length)
            else:
                n_ref += 1
        samples = sorted({sample_of[c] for c in carriers})
        variants.append(Variant(f"V{n:04d}", start, r, a, kind_of(r, a), carriers, n_ref, sorted(missing), n_other, samples))
    return VariantTable(ref, layout.start, layout.end, layout.seq, variants, results, len(results),
                        len({pr.piece.sample for pr in results}))


def short(allele: str) -> str:
    if not allele:
        return "-"
    return allele if len(allele) <= SHOW else f"{allele[:20]}...{allele[-20:]}({len(allele)}bp)"
