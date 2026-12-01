"""Cut a small, self-contained piece out of a big graph: one region of the reference and every haplotype's
path through it. Used to make test sets and to feed variant extraction without loading the whole graph.

How a haplotype's piece is found: the reference region covers a set of segments R. In each other walk, the
steps that land on R are located; steps that are close together form a cluster; the best cluster (most hits)
is the haplotype's piece, from its first to its last hit. Walks that hit R in several far-apart places
(duplications, rearrangements) are reported as warnings, not guessed at.
"""
from __future__ import annotations

import sys
from dataclasses import dataclass, field

from .gfa import GFAError, SegmentLengths, Walk, parse_p, parse_w, read_segment_sequences


@dataclass
class Region:
    name: str
    ref_seg_ids: list[str]  # reference steps in order (may repeat if the reference revisits a segment)
    ref_orient: dict[str, str] = field(default_factory=dict)


@dataclass
class SubWalk:
    sample: str
    hap: str
    seqid: str
    start: int  # coordinate of the first base of this piece on its own sequence
    end: int
    steps: list[tuple[str, str]]
    n_hits: int
    flipped: bool  # True if the walk traverses the region in the opposite direction to the reference

    def walk_string(self) -> str:
        return "".join((">" if o == "+" else "<") + s for s, o in self.steps)


@dataclass
class RegionResult:
    region: Region
    subwalks: list[SubWalk] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)


def extract_regions(
    gfa_path: str,
    regions: list[Region],
    seg_len: SegmentLengths,
    progress: bool = False,
) -> dict[str, RegionResult]:
    """One pass over the W/P lines, for all regions at once."""
    lookup: dict[str, list[int]] = {}
    for ri, r in enumerate(regions):
        for sid in set(r.ref_seg_ids):
            lookup.setdefault(sid, []).append(ri)
    results = {r.name: RegionResult(r) for r in regions}
    n_walks = n_hit = 0
    with open(gfa_path, "r", buffering=1 << 20) as fh:
        for ln, line in enumerate(fh, 1):
            c = line[:1]
            if c not in ("W", "P"):
                continue
            f = line.rstrip("\n").split("\t")
            try:
                w: Walk = parse_w(f) if c == "W" else parse_p(f)
            except (ValueError, GFAError) as e:
                raise GFAError(f"line {ln}: {e}") from None
            steps: list[tuple[str, str]] = []
            cum: list[int] = []  # base offset of each step from the walk's start
            hits: dict[int, list[tuple[int, str]]] = {}  # region index -> [(step index, seg id)]
            pos = 0
            for i, (sid, o) in enumerate(w.steps()):
                steps.append((sid, o))
                cum.append(pos)
                pos += seg_len.get(sid)
                for ri in lookup.get(sid, ()):
                    hits.setdefault(ri, []).append((i, sid))
            for ri, hl in hits.items():
                res = results[regions[ri].name]
                sw = _best_cluster(w, steps, cum, hl, regions[ri], seg_len, res)
                if sw is not None:
                    res.subwalks.append(sw)
            n_walks += 1
            if hits:
                n_hit += 1
                if progress:
                    print(f"  hit: {w.name} ({len(steps):,} steps) in {len(hits)} region(s)", file=sys.stderr)
    if progress:
        print(f"  scanned {n_walks} walks; {n_hit} pass through the region(s)", file=sys.stderr)
    return results


def _best_cluster(w, steps, cum, hl, region, seg_len, res):
    gap = 5 * len(region.ref_seg_ids) + 100
    clusters, cur = [], [hl[0]]
    for prev, nxt in zip(hl, hl[1:]):
        if nxt[0] - prev[0] > gap:
            clusters.append(cur)
            cur = []
        cur.append(nxt)
    clusters.append(cur)
    best = max(clusters, key=len)
    if len(clusters) > 1:
        res.warnings.append(f"{w.name}: hits in {len(clusters)} separate places; used the one with {len(best)} hits")
    i0, i1 = best[0][0], best[-1][0]
    sub = steps[i0 : i1 + 1]
    # direction relative to the reference: compare orientation of segments both walks share
    same = flipped = 0
    for sid, o in sub:
        ro = region.ref_orient.get(sid)
        if ro is None:
            continue
        if ro == o:
            same += 1
        else:
            flipped += 1
    is_flipped = flipped > same
    start = (w.start or 0) + cum[i0]
    end = start + sum(seg_len.get(s) for s, _ in sub)
    return SubWalk(w.sample, w.hap, w.seqid, start, end, sub, len(best), is_flipped)


def write_mini_gfa(path: str, gfa_source: str, results: RegionResult, header: str | None = None) -> int:
    """Write one region's S, L and W lines. Returns the number of segments written."""
    ids: set[str] = set()
    for sw in results.subwalks:
        ids.update(s for s, _ in sw.steps)
    seqs = read_segment_sequences(gfa_source, ids)
    missing = ids - set(seqs)
    if missing:
        raise GFAError(f"{len(missing)} segments have no sequence in {gfa_source} (e.g. {sorted(missing)[:3]})")

    def key(x: str):
        return (0, int(x), "") if x.isdigit() else (1, 0, x)

    links: set[tuple[str, str, str, str]] = set()
    for sw in results.subwalks:
        for (a, oa), (b, ob) in zip(sw.steps, sw.steps[1:]):
            links.add((a, oa, b, ob))
    with open(path, "w") as out:
        out.write((header if header and header.startswith("H") else "H\tVN:Z:1.1") + "\n")
        for sid in sorted(ids, key=key):
            out.write(f"S\t{sid}\t{seqs[sid]}\tLN:i:{len(seqs[sid])}\n")
        for a, oa, b, ob in sorted(links, key=lambda t: (key(t[0]), key(t[2]), t[1], t[3])):
            out.write(f"L\t{a}\t{oa}\t{b}\t{ob}\t0M\n")
        for sw in results.subwalks:
            out.write(f"W\t{sw.sample}\t{sw.hap}\t{sw.seqid}\t{sw.start}\t{sw.end}\t{sw.walk_string()}\n")
    return len(ids)
