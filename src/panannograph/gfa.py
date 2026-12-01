"""Streaming GFA 1.1 reader for Minigraph-Cactus graphs (S, L, W and P lines).

Written from the GFA 1.1 specification. Design goals:
  * never hold the whole graph in memory (rice is about 4 GiB of text)
  * keep sequences out of memory unless asked for specific segments
  * report problems instead of guessing (missing lengths, W-line length mismatches)

Conventions (same as GrAnnoT, so outputs are comparable):
  * sample = field 2 of a W line, or the first '#'-part of a P-line name
  * haplotype is kept as its own field and only ignored when the caller chooses to
"""
from __future__ import annotations

import re
import sys
from array import array
from collections import Counter
from dataclasses import dataclass, field
from typing import Callable, Iterator

_STEP_RE = re.compile(r"([<>])([^<>\s]+)")
_DENSE_GAP = 1_000_000  # switch to a dict if ids jump further than this past the end of the array


class GFAError(ValueError):
    """Raised for malformed GFA input."""


# --------------------------------------------------------------------------- walks
@dataclass
class Walk:
    """One haplotype path through the graph (a W line, or a P line mapped to the same shape)."""

    sample: str
    hap: str
    seqid: str
    start: int | None
    end: int | None
    raw: str  # W: ">1>2<3"   P: "1+,2+,3-"
    kind: str = "W"

    @property
    def name(self) -> str:
        return f"{self.sample}#{self.hap}#{self.seqid}"

    def steps(self) -> Iterator[tuple[str, str]]:
        """Yield (segment_id, '+' or '-')."""
        if self.kind == "W":
            for m in _STEP_RE.finditer(self.raw):
                yield m.group(2), "+" if m.group(1) == ">" else "-"
        else:
            for tok in self.raw.split(","):
                if not tok:
                    continue
                if tok[-1] not in "+-":
                    raise GFAError(f"bad path step {tok!r} in {self.name}")
                yield tok[:-1], tok[-1]

    def n_steps(self) -> int:
        if self.kind == "W":
            return self.raw.count(">") + self.raw.count("<")
        return self.raw.count(",") + 1 if self.raw else 0


def _opt_int(x: str) -> int | None:
    return None if x == "*" else int(x)


def parse_w(fields: list[str]) -> Walk:
    if len(fields) < 7:
        raise GFAError(f"W line needs 7 tab-separated fields, got {len(fields)}")
    return Walk(fields[1], fields[2], fields[3], _opt_int(fields[4]), _opt_int(fields[5]), fields[6], "W")


def parse_p(fields: list[str]) -> Walk:
    """P-line names look like sample#hap#seqid (GrAnnoT's requirement). Shorter names are padded."""
    if len(fields) < 3:
        raise GFAError(f"P line needs at least 3 tab-separated fields, got {len(fields)}")
    parts = fields[1].split("#")
    if len(parts) >= 3:
        sample, hap, seqid = parts[0], parts[1], "#".join(parts[2:])
    elif len(parts) == 2:
        sample, hap, seqid = parts[0], "0", parts[1]
    else:
        sample, hap, seqid = fields[1], "0", fields[1]
    return Walk(sample, hap, seqid, 0, None, fields[2], "P")


# --------------------------------------------------------------- segment length store
class SegmentLengths:
    """Segment id -> length. Dense uint32 array when ids are small integers, dict otherwise."""

    def __init__(self) -> None:
        self._arr: array | None = array("I")
        self._dict: dict[str, int] | None = None
        self.count = 0

    def _to_dict(self) -> None:
        assert self._arr is not None
        self._dict = {str(i): v for i, v in enumerate(self._arr) if v}
        self._arr = None

    def add(self, sid: str, length: int) -> None:
        self.count += 1
        if self._arr is not None:
            try:
                i = int(sid)
            except ValueError:
                self._to_dict()
            else:
                if i < 0 or i > len(self._arr) + _DENSE_GAP:
                    self._to_dict()
                else:
                    if i >= len(self._arr):
                        self._arr.extend([0] * (i + 1 - len(self._arr)))
                    self._arr[i] = length
                    return
        assert self._dict is not None
        self._dict[sid] = length

    def get(self, sid: str) -> int:
        """Length, or 0 if the segment is unknown (lengths are always >= 1)."""
        if self._arr is not None:
            try:
                i = int(sid)
            except ValueError:
                return 0
            return self._arr[i] if 0 <= i < len(self._arr) else 0
        return self._dict.get(sid, 0)  # type: ignore[union-attr]

    def __contains__(self, sid: str) -> bool:
        return self.get(sid) > 0


# ------------------------------------------------------------------------ scanning
@dataclass
class WalkInfo:
    sample: str
    hap: str
    seqid: str
    start: int | None
    end: int | None
    kind: str
    n_steps: int
    bp: int | None  # computed length; None when lengths were not computed
    missing: int  # steps whose segment length is unknown

    @property
    def name(self) -> str:
        return f"{self.sample}#{self.hap}#{self.seqid}"

    @property
    def declared_bp(self) -> int | None:
        if self.start is None or self.end is None:
            return None
        return self.end - self.start


@dataclass
class GraphScan:
    path: str
    headers: list[str] = field(default_factory=list)
    n_segments: int = 0
    n_links: int = 0
    n_walks: int = 0  # W lines
    n_paths: int = 0  # P lines
    other: Counter = field(default_factory=Counter)
    seg_bp: int = 0
    seg_min: int = 0
    seg_max: int = 0
    n_no_sequence: int = 0  # S lines with '*' and no LN tag
    seg_len: SegmentLengths = field(default_factory=SegmentLengths)
    walks: list[WalkInfo] = field(default_factory=list)
    kept: list[Walk] = field(default_factory=list)  # full Walk objects the caller asked to keep
    first_walk_line: int | None = None
    last_segment_line: int | None = None


def _segment_length(fields: list[str]) -> int:
    seq = fields[2]
    if seq != "*":
        return len(seq)
    for tag in fields[3:]:
        if tag.startswith("LN:i:"):
            return int(tag[5:])
    return 0


def scan_graph(
    path: str,
    keep: Callable[[str, str, str], bool] | None = None,
    compute_lengths: bool = True,
    progress: bool = False,
) -> GraphScan:
    """One streaming pass over the file.

    `keep(sample, hap, seqid)` decides which walks are returned in full (`GraphScan.kept`);
    all walks always get a light summary in `GraphScan.walks`.
    """
    g = GraphScan(path=path)
    with open(path, "r", buffering=1 << 20) as fh:
        for ln, line in enumerate(fh, 1):
            c = line[:1]
            if c == "S":
                f = line.rstrip("\n").split("\t")
                if len(f) < 3:
                    raise GFAError(f"line {ln}: S line needs an id and a sequence")
                n = _segment_length(f)
                if n == 0:
                    g.n_no_sequence += 1
                else:
                    g.seg_bp += n
                    g.seg_min = n if g.seg_min == 0 or n < g.seg_min else g.seg_min
                    g.seg_max = max(g.seg_max, n)
                g.seg_len.add(f[1], n)
                g.n_segments += 1
                g.last_segment_line = ln
            elif c == "L":
                g.n_links += 1
            elif c in ("W", "P"):
                if g.first_walk_line is None:
                    g.first_walk_line = ln
                f = line.rstrip("\n").split("\t")
                try:
                    w = parse_w(f) if c == "W" else parse_p(f)
                except (ValueError, GFAError) as e:
                    raise GFAError(f"line {ln}: {e}") from None
                bp: int | None = None
                missing = 0
                if compute_lengths:
                    bp = 0
                    for sid, _ in w.steps():
                        n = g.seg_len.get(sid)
                        if n == 0:
                            missing += 1
                        bp += n
                if c == "W":
                    g.n_walks += 1
                else:
                    g.n_paths += 1
                    if w.end is None and bp is not None:
                        w.end = bp
                g.walks.append(WalkInfo(w.sample, w.hap, w.seqid, w.start, w.end, c, w.n_steps(), bp, missing))
                if keep is not None and keep(w.sample, w.hap, w.seqid):
                    g.kept.append(w)
            elif c == "H":
                g.headers.append(line.rstrip("\n"))
            elif c in ("\n", "#", ""):
                continue
            else:
                g.other[c] += 1
            if progress and ln % 2_000_000 == 0:
                print(f"  ...{ln:,} lines", file=sys.stderr)
    return g


def read_segment_sequences(path: str, wanted: set[str]) -> dict[str, str]:
    """Second pass: sequences of just the requested segments (stops early once all are found)."""
    found: dict[str, str] = {}
    if not wanted:
        return found
    with open(path, "r", buffering=1 << 20) as fh:
        for line in fh:
            if line[:1] != "S":
                continue
            f = line.rstrip("\n").split("\t", 3)
            if f[1] in wanted:
                if f[2] != "*":
                    found[f[1]] = f[2]
                if len(found) == len(wanted):
                    break
    return found
