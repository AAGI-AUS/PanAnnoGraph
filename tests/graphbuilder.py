"""Build small GFA graphs for tests: a reference string, a list of variants, and haplotypes that carry some of them.

variant = (start0, ref_len, alt)        ref_len 0 = insertion, alt '' = deletion
piece   = dict(sample, hap, seqid, carries=set of variant indexes, reverse=False, clip=(drop_first, drop_last))
"""
from __future__ import annotations

from panannograph.dna import revcomp


def build_gfa(ref: str, variants, pieces, id_fmt=str, ref_piece=("REF", "0", "chr1"), header="H\tVN:Z:1.1\tRS:Z:REF"):
    order = sorted(range(len(variants)), key=lambda i: (variants[i][0], variants[i][1]))
    segs: dict[int, str] = {}

    def new(seq):
        segs[len(segs) + 1] = seq
        return len(segs)

    backbone, cur = [], 0
    for i in order:
        s, rl, alt = variants[i]
        assert s >= cur, "variants overlap"
        if s > cur:
            backbone.append(("b", new(ref[cur:s])))
        rid = new(ref[s : s + rl]) if rl else None
        aid = new(alt) if alt else None
        backbone.append(("v", i, rid, aid))
        cur = s + rl
    if cur < len(ref):
        backbone.append(("b", new(ref[cur:])))

    def path(carries):
        out = []
        for item in backbone:
            if item[0] == "b":
                out.append(item[1])
            else:
                _, i, rid, aid = item
                pick = aid if i in carries else rid
                if pick is not None:
                    out.append(pick)
        return out

    lines = [header]
    lines += [f"S\t{id_fmt(i)}\t{s}" for i, s in segs.items()]
    links, wl = set(), []
    allp = [dict(sample=ref_piece[0], hap=ref_piece[1], seqid=ref_piece[2], carries=set())] + list(pieces)
    for p in allp:
        steps = path(p["carries"])
        drop_first, drop_last = p.get("clip", (0, 0))
        start = sum(len(segs[i]) for i in steps[:drop_first])
        steps = steps[drop_first : len(steps) - drop_last if drop_last else None]
        for a, b in zip(steps, steps[1:]):
            links.add((a, b))
        n = sum(len(segs[i]) for i in steps)
        if p.get("reverse"):
            walk = "".join(f"<{id_fmt(i)}" for i in reversed(steps))
        else:
            walk = "".join(f">{id_fmt(i)}" for i in steps)
        wl.append(f"W\t{p['sample']}\t{p['hap']}\t{p['seqid']}\t{start}\t{start + n}\t{walk}")
    lines += [f"L\t{id_fmt(a)}\t+\t{id_fmt(b)}\t+\t0M" for a, b in sorted(links)]
    return "\n".join(lines + wl) + "\n"


def apply_keys(ref: str, ref_start: int, keys) -> str:
    """Apply (start0, ref, alt) variants to the reference string (absolute coordinates)."""
    out, cur = [], 0
    for s, r, a in sorted(keys):
        s -= ref_start
        assert s >= cur, "called variants overlap"
        out.append(ref[cur:s])
        assert ref[s : s + len(r)] == r, f"ref allele {r!r} is not the reference at {s}"
        out.append(a)
        cur = s + len(r)
    out.append(ref[cur:])
    return "".join(out)


def haplotype_text(ref, variants, carries):
    """Spell a haplotype from the variant list, in the same order the graph builder lays segments out
    (two insertions at one coordinate keep their list order)."""
    out, cur = [], 0
    for i in sorted(carries, key=lambda i: (variants[i][0], variants[i][1], i)):
        s, rl, alt = variants[i]
        assert s >= cur
        out += [ref[cur:s], alt]
        cur = s + rl
    out.append(ref[cur:])
    return "".join(out)
