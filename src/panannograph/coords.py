"""Walk coordinates: where each segment sits along a haplotype, and which segments a region covers."""
from __future__ import annotations

from array import array
from bisect import bisect_right
from dataclasses import dataclass

from .dna import revcomp
from .gfa import GFAError, SegmentLengths, Walk


@dataclass
class Hit:
    """A stretch of one segment covered by a query region."""

    seg_id: str
    orient: str  # '+' or '-' (direction the walk traverses the segment)
    seg_len: int
    ov_start: int  # 0-based, half-open, in walk (sequence) coordinates
    ov_end: int
    seg_ov_start: int  # same stretch in the segment's own forward coordinates
    seg_ov_end: int

    @property
    def length(self) -> int:
        return self.ov_end - self.ov_start

    def label(self) -> str:
        whole = self.seg_ov_start == 0 and self.seg_ov_end == self.seg_len
        span = "" if whole else f"[{self.seg_ov_start}:{self.seg_ov_end}]"
        return f"{self.seg_id}{self.orient}{span}"


class WalkCoords:
    """Cumulative start of every step of a walk. Coordinates are those of the sequence the walk spells
    (so they match a GFF3 on that sequence): the first base is at `walk.start` (0 when '*')."""

    def __init__(self, walk: Walk, seg_len: SegmentLengths):
        self.walk = walk
        self.ids: list[str] = []
        self.orients: list[str] = []
        self.lens = array("I")
        self.starts = array("q")
        pos = walk.start or 0
        self.start = pos
        for sid, o in walk.steps():
            n = seg_len.get(sid)
            if n == 0:
                raise GFAError(f"{walk.name}: segment {sid} has no known length")
            self.ids.append(sid)
            self.orients.append(o)
            self.lens.append(n)
            self.starts.append(pos)
            pos += n
        self.end = pos

    def __len__(self) -> int:
        return len(self.ids)

    def overlapping(self, start0: int, end0: int) -> list[Hit]:
        """Segments covered by [start0, end0) in walk coordinates; the region is clipped to the walk."""
        start0, end0 = max(start0, self.start), min(end0, self.end)
        if start0 >= end0:
            return []
        i = bisect_right(self.starts, start0) - 1
        hits = []
        while i < len(self.ids) and self.starts[i] < end0:
            s, n = self.starts[i], self.lens[i]
            a, b = max(start0, s), min(end0, s + n)
            if a < b:
                if self.orients[i] == "+":
                    fa, fb = a - s, b - s
                else:
                    fa, fb = n - (b - s), n - (a - s)
                hits.append(Hit(self.ids[i], self.orients[i], n, a, b, fa, fb))
            i += 1
        return hits

    def sequence(self, start0: int, end0: int, seqs: dict[str, str]) -> str:
        """Plus-strand sequence of the region, spelled by the walk (reverse-complements '-' steps)."""
        out = []
        for h in self.overlapping(start0, end0):
            if h.seg_id not in seqs:
                raise GFAError(f"no sequence loaded for segment {h.seg_id}")
            piece = seqs[h.seg_id][h.seg_ov_start : h.seg_ov_end]
            out.append(piece if h.orient == "+" else revcomp(piece))
        return "".join(out)
