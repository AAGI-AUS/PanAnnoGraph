"""Streaming GFF3 reader. The rice annotation is about 78 MB, so nothing here loads the whole file.

GFF3 coordinates are 1-based and closed. Convert with `start0 = start - 1`, `end0 = end` for the
0-based half-open coordinates used by the graph code.
"""
from __future__ import annotations

import re
from collections import Counter
from dataclasses import dataclass
from typing import Callable, Iterator
from urllib.parse import unquote


class GFF3Error(ValueError):
    pass


@dataclass(slots=True)
class Feature:
    seqid: str
    source: str
    type: str
    start: int  # 1-based, closed
    end: int
    score: str
    strand: str
    phase: str
    attrs: dict[str, str]
    line_no: int
    attr_text: str = ""  # column 9 exactly as in the file (so copies are byte-faithful)

    @property
    def id(self) -> str | None:
        return self.attrs.get("ID")

    @property
    def name(self) -> str | None:
        return self.attrs.get("Name")

    @property
    def parents(self) -> list[str]:
        p = self.attrs.get("Parent")
        return p.split(",") if p else []

    @property
    def length(self) -> int:
        return self.end - self.start + 1

    @property
    def start0(self) -> int:
        return self.start - 1

    @property
    def end0(self) -> int:
        return self.end


def parse_attributes(text: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for part in text.strip().split(";"):
        part = part.strip()
        if not part:
            continue
        if "=" not in part:  # GTF-style or malformed: keep as a flag
            out[part] = ""
            continue
        k, v = part.split("=", 1)
        out[unquote(k.strip())] = unquote(v.strip())
    return out


def iter_features(path: str) -> Iterator[Feature]:
    with open(path, "r", buffering=1 << 20) as fh:
        for ln, line in enumerate(fh, 1):
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9:
                raise GFF3Error(f"line {ln}: expected 9 tab-separated columns, got {len(f)}")
            try:
                start, end = int(f[3]), int(f[4])
            except ValueError:
                raise GFF3Error(f"line {ln}: start/end are not integers") from None
            if start > end:
                raise GFF3Error(f"line {ln}: start {start} is after end {end}")
            yield Feature(f[0], f[1], f[2], start, end, f[5], f[6], f[7], parse_attributes(f[8]), ln, f[8])


def summarise(path: str) -> tuple[int, Counter, Counter]:
    """(number of features, counts by type, counts by seqid) without keeping features."""
    types: Counter = Counter()
    seqids: Counter = Counter()
    n = 0
    for ft in iter_features(path):
        n += 1
        types[ft.type] += 1
        seqids[ft.seqid] += 1
    return n, types, seqids


def find_roots(path: str, idents: set[str]) -> dict[str, Feature]:
    """Top-level lookup by ID or Name (first match wins). Missing identifiers are simply absent."""
    found: dict[str, Feature] = {}
    for ft in iter_features(path):
        for key in (ft.id, ft.name):
            if key in idents and key not in found:
                found[key] = ft
        if len(found) == len(idents):
            break
    return found


def collect_descendants(path: str, roots: dict[str, Feature]) -> dict[str, list[Feature]]:
    """For each root, the root first and then every descendant, in file order.

    Several passes may be needed because a child can appear before its parent; it stops when a pass adds nothing.
    """
    owner: dict[str, str] = {}  # feature ID -> root key
    for key, r in roots.items():
        if r.id:
            owner[r.id] = key
    members: dict[str, dict[int, Feature]] = {k: {} for k in roots}
    for key, r in roots.items():
        members[key][r.line_no] = r
    changed = True
    while changed:
        changed = False
        for ft in iter_features(path):
            for p in ft.parents:
                key = owner.get(p)
                if key is not None:
                    if ft.line_no not in members[key]:
                        members[key][ft.line_no] = ft
                        changed = True
                    if ft.id and ft.id not in owner:
                        owner[ft.id] = key
                        changed = True
                    break
    return {k: [m[i] for i in sorted(m)] for k, m in members.items()}


def top_level_overlapping(path: str, seqid_ok: Callable[[str], bool], start1: int, end1: int) -> list[Feature]:
    """Top-level features (no Parent) on a matching seqid that overlap [start1, end1] (1-based, closed)."""
    return [
        ft for ft in iter_features(path)
        if not ft.parents and seqid_ok(ft.seqid) and ft.start <= end1 and ft.end >= start1
    ]


_CHR_RE = re.compile(r"^(chromosome|chr)[_\-]?", re.I)


def norm_seqid(s: str) -> str:
    """'Chr01', 'chr1', 'CHR1', 'chromosome_1' all become '1'. Used only to suggest matches."""
    t = _CHR_RE.sub("", s)
    return t.lstrip("0").lower() or "0"


def match_seqid(target: str, candidates: set[str] | list[str]) -> tuple[str | None, str | None]:
    """(matched candidate, 'exact' | 'normalised') or (None, None). Ambiguous normalised matches return None."""
    cands = set(candidates)
    if target in cands:
        return target, "exact"
    hits = [c for c in cands if norm_seqid(c) == norm_seqid(target)]
    if len(hits) == 1:
        return hits[0], "normalised"
    return None, None
