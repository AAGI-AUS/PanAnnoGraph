"""What a variant (or a whole haplotype) does to a protein.

How it works, in one paragraph. For each transcript the coding sequence (CDS) is rebuilt from the reference, exon by exon,
and reverse-complemented for a minus-strand gene. A set of variants is applied to the plus-strand CDS (substitutions first,
then insertions and deletions), the result is turned round if the gene is on the minus strand, and both are translated. The two
proteins are compared, and the difference is named with Sequence Ontology terms (missense_variant, stop_gained, ...) and written
in HGVS protein style (p.Phe4Ser). A single variant is just a haplotype with one variant; a real haplotype can have several,
so two changes in one codon are read together instead of one by one.

Conventions that differ between tools, and what is used here:
  * frameshift: reported from the first amino acid that actually changes (p.Phe7Serfs), as HGVS says;
  * stop_lost: p.Ter11Gln; how far the protein extends is not worked out;
  * insertions and deletions in repeats are reported where the graph code left-aligned them (see docs/READING_VARIANTS.md);
  * a variant that straddles the edge of the CDS is called coding_sequence_variant with protein '?', never guessed at.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from difflib import SequenceMatcher

from .dna import revcomp
from .models import Transcript, locate, splice_terms

_B = "TCAG"
_AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: _AAS[i] for i, (a, b, c) in enumerate((x, y, z) for x in _B for y in _B for z in _B)}
AA3 = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His", "I": "Ile",
       "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val",
       "*": "Ter", "X": "Xaa"}

# most severe first (the order the Ensembl VEP uses, trimmed to the terms we can produce)
RANK = ["splice_acceptor_variant", "splice_donor_variant", "stop_gained", "frameshift_variant", "stop_lost", "start_lost",
        "inframe_insertion", "inframe_deletion", "protein_altering_variant", "missense_variant", "coding_sequence_variant",
        "splice_region_variant", "stop_retained_variant", "synonymous_variant", "5_prime_UTR_variant", "3_prime_UTR_variant",
        "non_coding_transcript_exon_variant", "intron_variant", "intergenic_variant"]
_RANKI = {t: i for i, t in enumerate(RANK)}


def pick_primary(terms) -> str:
    return min(terms, key=lambda t: _RANKI.get(t, 99)) if terms else "intergenic_variant"


def translate_all(seq: str) -> str:
    return "".join(CODON.get(seq[i : i + 3].upper(), "X") for i in range(0, len(seq) - len(seq) % 3, 3))


def translate_to_stop(seq: str) -> str:
    out = []
    for i in range(0, len(seq) - len(seq) % 3, 3):
        aa = CODON.get(seq[i : i + 3].upper(), "X")
        out.append(aa)
        if aa == "*":
            break
    return "".join(out)


@dataclass
class Effect:
    transcript: str
    primary: str
    terms: list[str]
    protein: str = "-"
    cds_change: str = "-"
    codon_no: int | None = None
    codon_pos: int | None = None
    codon_ref: str = "-"
    codon_alt: str = "-"
    detail: str = ""
    n_edits: int = 0  # how many of the given variants touch this transcript's coding sequence


@dataclass
class Touch:
    n: int = 0  # edits that touched the CDS
    first_tx: int | None = None  # first CDS base touched, counted in the direction of transcription (0-based)
    partial: bool = False
    net: int = 0


class CdsModel:
    """The coding sequence of one transcript, rebuilt from the reference."""

    def __init__(self, tx: Transcript, get_seq):
        self.tx, self.minus = tx, tx.strand == "-"
        self.plus_pos: list[int] = []
        parts = []
        for s, e in tx.cds:
            self.plus_pos.extend(range(s, e))
            parts.append(get_seq(s, e))
        self.plus_seq = "".join(parts).upper()
        self.index_of = {p: i for i, p in enumerate(self.plus_pos)}
        self.L = len(self.plus_pos)
        self.ref_cds = revcomp(self.plus_seq) if self.minus else self.plus_seq
        self.frame = tx.phase
        self.ref_protein = translate_to_stop(self.ref_cds[self.frame :])
        full = translate_all(self.ref_cds[self.frame :])
        self.problems: list[str] = []
        if (self.L - self.frame) % 3:
            self.problems.append("length is not a multiple of 3")
        if not full.startswith("M"):
            self.problems.append("does not start with M")
        if not full.endswith("*"):
            self.problems.append("does not end with a stop")
        if "*" in full[:-1]:
            self.problems.append("internal stop codon")

    @property
    def ok(self) -> bool:
        return not self.problems

    def codon(self, seq: str, n: int) -> str:
        """Codon number n (1-based) of a coding sequence."""
        a = self.frame + 3 * (n - 1)
        return seq[a : a + 3]


def apply_edits(m: CdsModel, edits) -> tuple[str, Touch]:
    """Apply (start0, ref, alt) plus-strand variants to the CDS. Returns the new CDS (in the direction of transcription)."""
    chars = list(m.plus_seq)
    t = Touch()
    firsts: list[int] = []

    def tx_index(i: int) -> int:
        return m.L - 1 - i if m.minus else i

    indels = []
    for s, r, a in sorted(edits):
        if r and len(a) == len(r):                                 # substitution / MNV: indices do not move
            idx = [m.index_of[p] for p in range(s, s + len(r)) if p in m.index_of]
            if not idx:
                continue
            if len(idx) != len(r):
                t.partial = True
            for p in range(s, s + len(r)):
                if p in m.index_of:
                    chars[m.index_of[p]] = a[p - s]
            t.n += 1
            firsts.append(min(tx_index(i) for i in idx))
        else:
            indels.append((s, r, a))
    out, cur = [], 0
    for s, r, a in indels:
        if r:                                                      # deletion / replacement of a different length
            idx = [m.index_of[p] for p in range(s, s + len(r)) if p in m.index_of]
            if not idx:
                continue
            if len(idx) != len(r) or idx[-1] - idx[0] + 1 != len(idx):
                t.partial = True
            if idx[0] < cur:
                t.partial = True
                continue
            out += ["".join(chars[cur : idx[0]]), a]
            cur = idx[-1] + 1
            t.net += len(a) - len(idx)
            t.n += 1
            firsts.append(min(tx_index(i) for i in idx))
        else:                                                      # insertion before plus coordinate s
            i, j = m.index_of.get(s), m.index_of.get(s - 1)
            if i is None or j is None or i != j + 1:
                continue                                           # at the edge of the CDS, not inside it
            if i < cur:
                t.partial = True
                continue
            out += ["".join(chars[cur:i]), a]
            cur = i
            t.net += len(a)
            t.n += 1
            firsts.append(tx_index(i - 1) if m.minus else i)       # the base after the insertion, in transcription order
    out.append("".join(chars[cur:]))
    alt_plus = "".join(out)
    t.first_tx = min(firsts) if firsts else None
    return (revcomp(alt_plus) if m.minus else alt_plus), t


# ----------------------------------------------------------------------------- protein differences
def diff_blocks(a: str, b: str) -> list[tuple[int, int, int, int]]:
    """Blocks (i1, i2, j1, j2) where protein a differs from b: a[i1:i2] became b[j1:j2]."""
    n = min(len(a), len(b))
    i = 0
    while i < n and a[i] == b[i]:
        i += 1
    j = 0
    while j < n - i and a[-1 - j] == b[-1 - j]:
        j += 1
    a2, b2 = a[i : len(a) - j], b[i : len(b) - j]
    if not a2 and not b2:
        return []
    sm = SequenceMatcher(None, a2, b2, autojunk=False)
    return [(i + p1, i + p2, i + q1, i + q2) for tag, p1, p2, q1, q2 in sm.get_opcodes() if tag != "equal"]


def _aa(x: str) -> str:
    return AA3.get(x, x)


def _at(p: str, i: int) -> str:
    """Three-letter name of residue i of protein p, or '' if there is no such residue."""
    return _aa(p[i]) if 0 <= i < len(p) else ""


def format_block(ref_p: str, alt_p: str, blk) -> str:
    i1, i2, j1, j2 = blk
    ins = "".join(_aa(x) for x in alt_p[j1:j2])
    if i2 - i1 == 1 and j2 - j1 == 1:
        return f"{_aa(ref_p[i1])}{i1 + 1}{ins}"
    if i1 == i2:                                                     # pure insertion
        left = f"{_aa(ref_p[i1 - 1])}{i1}" if i1 > 0 else ""
        right = f"{_aa(ref_p[i1])}{i1 + 1}" if i1 < len(ref_p) else ""
        return f"{left}_{right}ins{ins}" if left and right else f"{left or right}ins{ins}"
    span = f"{_aa(ref_p[i1])}{i1 + 1}" if i2 - i1 == 1 else f"{_aa(ref_p[i1])}{i1 + 1}_{_aa(ref_p[i2 - 1])}{i2}"
    return f"{span}del" if j1 == j2 else f"{span}delins{ins}"


def format_protein(ref_p, alt_p, blocks, terms, first_codon, first_diff) -> str:
    if "stop_gained" in terms and first_diff is not None:
        return f"p.{_at(ref_p, first_diff)}{first_diff + 1}Ter"
    if "frameshift_variant" in terms:
        i = first_diff if first_diff is not None else first_codon - 1
        i = max(min(i, len(ref_p) - 1), 0)
        return f"p.{_at(ref_p, i)}{i + 1}{_at(alt_p, i)}fs"
    if not blocks:
        i = max(min(first_codon, len(ref_p)) - 1, 0)
        return f"p.{_at(ref_p, i)}{i + 1}="
    parts = [format_block(ref_p, alt_p, b) for b in blocks]
    return "p." + (parts[0] if len(parts) == 1 else "[" + ";".join(parts) + "]")


# ----------------------------------------------------------------------------- the classifier
def classify(m: CdsModel, edits, extra_terms=()) -> Effect | None:
    """Effect of a set of variants on one transcript's protein, or None if none of them touches the CDS."""
    alt_cds, t = apply_edits(m, edits)
    if t.n == 0:
        return None
    tid = m.tx.id
    if t.partial or t.first_tx is None or t.first_tx < m.frame:
        terms = sorted({"coding_sequence_variant", *extra_terms}, key=lambda x: _RANKI.get(x, 99))
        return Effect(tid, pick_primary(terms), terms, "?", detail="the variant runs past the edge of the coding sequence; not translated",
                      n_edits=t.n)
    ref_p, alt_p = m.ref_protein, translate_to_stop(alt_cds[m.frame :])
    if not ref_p or t.first_tx - m.frame >= 3 * len(ref_p):
        terms = sorted({"coding_sequence_variant", *extra_terms}, key=lambda x: _RANKI.get(x, 99))
        return Effect(tid, pick_primary(terms), terms, "-", detail="after the first stop codon of the reference reading frame",
                      n_edits=t.n)
    blocks = diff_blocks(ref_p, alt_p)
    first_diff = blocks[0][0] if blocks else None
    first_codon = (t.first_tx - m.frame) // 3 + 1
    frameshift = t.net % 3 != 0
    terms: list[str] = list(extra_terms)

    if frameshift:
        terms.append("frameshift_variant")
    if ref_p.startswith("M") and not alt_p.startswith("M"):
        terms.append("start_lost")
    if alt_p.endswith("*") and len(alt_p) < len(ref_p) and first_diff == len(alt_p) - 1:
        terms.append("stop_gained")
    if not frameshift and ref_p.endswith("*") and not alt_p.endswith("*"):
        terms.append("stop_lost")
    if not blocks:
        last = first_codon == len(ref_p) and ref_p.endswith("*")
        terms.append("stop_retained_variant" if last else "synonymous_variant")
    elif not frameshift and "stop_gained" not in terms:
        if all(b[1] - b[0] == b[3] - b[2] for b in blocks):
            terms.append("missense_variant")
        elif t.net > 0 and all(b[0] == b[1] for b in blocks):
            terms.append("inframe_insertion")
        elif t.net < 0 and all(b[2] == b[3] for b in blocks):
            terms.append("inframe_deletion")
        else:
            terms.append("protein_altering_variant")
    terms = sorted(set(terms), key=lambda x: _RANKI.get(x, 99))
    primary = pick_primary(terms)
    # missense plus start/stop loss is reported as the loss, which is the more severe term
    eff = Effect(tid, primary, terms, n_edits=t.n)
    eff.protein = format_protein(ref_p, alt_p, blocks, terms, first_codon, first_diff)
    eff.codon_no = first_codon
    eff.codon_pos = (t.first_tx - m.frame) % 3 + 1
    if t.net == 0:
        eff.codon_ref, eff.codon_alt = m.codon(m.ref_cds, first_codon), m.codon(alt_cds, first_codon)
        if len(edits) == 1:
            s, r, a = next(iter(edits))
            if r and len(r) == len(a):
                rt, at = (revcomp(r), revcomp(a)) if m.minus else (r, a)
                eff.cds_change = f"c.{t.first_tx - m.frame + 1}{rt}>{at}" if len(r) == 1 else f"c.{t.first_tx - m.frame + 1}_{t.first_tx - m.frame + len(r)}{rt}>{at}"
    if frameshift:
        bits = []
        if first_diff is not None and first_diff < len(alt_p):
            bits.append(f"first changed amino acid {first_diff + 1}: {_at(ref_p, first_diff) or '-'}>{_at(alt_p, first_diff)}")
        bits.append(f"new stop after {len(alt_p) - 1} amino acids (reference {len(ref_p) - 1})" if alt_p.endswith("*")
                    else "no stop within the original coding sequence")
        eff.detail = "; ".join(bits)
    elif "stop_lost" in terms:
        eff.detail = "the protein is extended; how far is not worked out"
    return eff


_NONCODING = {"5UTR": "5_prime_UTR_variant", "3UTR": "3_prime_UTR_variant", "exon": "non_coding_transcript_exon_variant",
              "intron": "intron_variant", "outside": "intergenic_variant", "CDS": "coding_sequence_variant"}


def noncoding_effect(tx: Transcript, start0: int, end0: int) -> Effect:
    terms = {_NONCODING[c] for c in locate(tx, start0, end0).split("+")} | splice_terms(tx, start0, end0)
    if "intron_variant" in terms and ({"splice_donor_variant", "splice_acceptor_variant"} & terms):
        terms.discard("intron_variant")      # a splice-site variant is reported as that, not as a plain intron variant
    terms = sorted(terms, key=lambda x: _RANKI.get(x, 99))
    return Effect(tx.id, pick_primary(terms), terms)


def variant_effects(txs: list[Transcript], models: dict[str, CdsModel | None], start0: int, ref: str, alt: str) -> list[Effect]:
    """One Effect per transcript for a single variant."""
    out = []
    for tx in txs:
        end0 = start0 + len(ref)
        sp = splice_terms(tx, start0, end0)
        m = models.get(tx.id)
        eff = classify(m, [(start0, ref, alt)], sp) if m is not None else None
        if eff is None:
            eff = noncoding_effect(tx, start0, end0)
        out.append(eff)
    return out


def haplotype_effect(m: CdsModel, keys) -> Effect | None:
    """The protein effect of everything one haplotype carries in this transcript, read together."""
    sp: set[str] = set()
    for s, r, a in keys:
        sp |= splice_terms(m.tx, s, s + len(r))
    return classify(m, list(keys), sp)
