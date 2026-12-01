"""Command line: `python -m panannograph {inspect,overlap,subset} ...`"""
from __future__ import annotations

import argparse
import os
import re
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

from . import gff3
from .coords import WalkCoords
from .dna import revcomp
from .fasta import fasta_names, read_fasta_sequence
from .gfa import GFAError, GraphScan, Walk, read_segment_sequences, scan_graph
from .analysis import (EFFECT_COLUMNS, HAPLOTYPE_COLUMNS, VARIANT_COLUMNS, analyze_gene, combine as _combine,
                       gene_position)
from .consequence import CdsModel, haplotype_effect, variant_effects
from .models import build_transcripts, locate_gene
from .region import Region, extract_regions, write_mini_gfa
from .variants import call_region, pieces_from_walks, short, sites_overlap, split_reference

EXIT_OK, EXIT_PROBLEM = 0, 2


class UserError(Exception):
    pass


def human(n: float) -> str:
    for unit in ("B", "KiB", "MiB", "GiB"):
        if n < 1024 or unit == "GiB":
            return f"{n:.1f} {unit}" if unit != "B" else f"{int(n)} B"
        n /= 1024
    return str(n)


# ------------------------------------------------------------------------------ inspect
def cmd_inspect(a) -> int:
    g = scan_graph(a.gfa, compute_lengths=not a.fast, progress=sys.stderr.isatty() and not a.quiet)
    print(f"File      {a.gfa}  ({human(os.path.getsize(a.gfa))})")
    for h in g.headers[:5]:
        print(f"Header    {h}")
    print(f"Lines     S={g.n_segments:,}  L={g.n_links:,}  W={g.n_walks:,}  P={g.n_paths:,}"
          + (f"  other={dict(g.other)}" if g.other else ""))
    if g.n_segments:
        print(f"Segments  total {g.seg_bp:,} bp, shortest {g.seg_min:,}, longest {g.seg_max:,}, "
              f"mean {g.seg_bp / max(g.n_segments - g.n_no_sequence, 1):.1f}"
              + (f", {g.n_no_sequence:,} without sequence" if g.n_no_sequence else ""))
    if g.first_walk_line and g.last_segment_line and g.first_walk_line < g.last_segment_line:
        print("WARNING   some walks appear before the last S line; computed walk lengths may be incomplete")
    if not g.walks:
        print("PROBLEM   no W or P lines: this graph cannot be used for annotation (need a 'full' graph)")
        return EXIT_PROBLEM

    by_sample: dict[str, list] = defaultdict(list)
    for w in g.walks:
        by_sample[w.sample].append(w)
    refs = _header_ref_samples(g.headers)
    if refs:
        missing_ref = [r for r in refs if r not in by_sample]
        print(f"\nReference sample (header RS tag): {', '.join(refs)}"
              + (f"   <-- NOT among the walks' samples: {', '.join(missing_ref)}" if missing_ref else "   (use it as --ref-sample)"))
    print(f"\nSamples ({len(by_sample)}), from W/P lines. The reference is the one you pass as --ref-sample.")
    print(f"  {'sample':<24}{'haplotypes':>11}{'walks':>7}{'steps':>13}" + ("" if a.fast else f"{'total bp':>15}"))
    for s, ws in sorted(by_sample.items()):
        haps = len({w.hap for w in ws})
        steps = sum(w.n_steps for w in ws)
        bp = "" if a.fast else f"{sum(w.bp or 0 for w in ws):>15,}"
        print(f"  {s:<24}{haps:>11}{len(ws):>7}{steps:>13,}{bp}")

    print(f"\nWalks (showing {min(len(g.walks), a.max_walks)} of {len(g.walks)}; use --max-walks to see more)")
    print(f"  {'sample':<16}{'hap':<5}{'seqid':<22}{'start':>10}{'end':>12}{'steps':>10}{'bp':>12}  check")
    problems = sum(1 for w in g.walks if _walk_flag(w) not in ("ok", "(not computed)"))
    for w in g.walks[: a.max_walks]:
        print(f"  {w.sample:<16}{w.hap:<5}{w.seqid:<22}{_fmt(w.start):>10}{_fmt(w.end):>12}{w.n_steps:>10,}"
              f"{_fmt(w.bp):>12}  {_walk_flag(w)}")
    if problems:
        print(f"\nPROBLEM   {problems} walk(s) failed the length check (see 'check' column)")

    if a.gff:
        problems += _inspect_gff(a.gff, g)
    return EXIT_PROBLEM if problems else EXIT_OK


def _header_ref_samples(headers: list[str]) -> list[str]:
    """Reference sample names from an `RS:Z:` tag on the H line (Minigraph-Cactus writes one)."""
    out: list[str] = []
    for h in headers:
        for tag in h.split("\t")[1:]:
            if tag.startswith("RS:Z:"):
                out += tag[5:].split()
    return out


def _walk_flag(w) -> str:
    if w.missing:
        return f"unknown length for {w.missing} steps"
    if w.declared_bp is not None and w.bp is not None and w.declared_bp != w.bp:
        return f"LENGTH MISMATCH declared {w.declared_bp:,} vs computed {w.bp:,}"
    return "(not computed)" if w.bp is None else "ok"


def _fmt(x) -> str:
    return "*" if x is None else f"{x:,}"


def _inspect_gff(path: str, g: GraphScan) -> int:
    n, types, seqids = gff3.summarise(path)
    print(f"\nGFF3      {path}  ({human(os.path.getsize(path))}), {n:,} features")
    print("  types:  " + ", ".join(f"{t} {c:,}" for t, c in types.most_common(10)))
    walk_seqids: dict[str, set[str]] = defaultdict(set)
    for w in g.walks:
        walk_seqids[w.seqid].add(w.sample)
    names = set(walk_seqids)
    print(f"\n  GFF3 seqid -> graph walks   (names must match for features to land on the graph)")
    bad = 0
    for sq, cnt in seqids.most_common():
        m, how = gff3.match_seqid(sq, names)
        if m is None:
            bad += 1
            print(f"  {sq:<20}{cnt:>10,}  NOT FOUND in any walk")
        else:
            who = sorted(walk_seqids[m])
            shown = ", ".join(who[:6]) + (f", ... ({len(who)} samples)" if len(who) > 6 else "")
            note = "" if how == "exact" else f"  (only matches after normalising '{sq}' -> '{m}')"
            print(f"  {sq:<20}{cnt:>10,}  {how}: {m} in {shown}{note}")
    if bad:
        print(f"\nPROBLEM   {bad} GFF3 seqid(s) not found among the walks; rename one side before going further")
    return bad


# ------------------------------------------------------------------------------ helpers
def _find_feature_tree(gff_path: str, ident: str) -> list[gff3.Feature]:
    roots = gff3.find_roots(gff_path, {ident})
    if ident not in roots:
        raise UserError(f"feature '{ident}' not found (looked for ID or Name in {gff_path})")
    return gff3.collect_descendants(gff_path, roots)[ident]


def _need_ref_sample(a, gfa_path: str, seqid: str) -> None:
    if a.ref_sample:
        return
    g = scan_graph(gfa_path, compute_lengths=False)
    names = {w.seqid for w in g.walks}
    m, _ = gff3.match_seqid(seqid, names)
    cands = sorted({f"{w.sample}#{w.hap}" for w in g.walks if w.seqid == m}) if m else []
    raise UserError(
        "--ref-sample is required. "
        + (f"Walks named '{m}' belong to: {', '.join(cands[:12])}" if cands else f"No walk matches '{seqid}'; run `inspect --gff`.")
    )


def _pick_walk(kept: list[Walk], seqid: str, ref_sample: str) -> Walk:
    ok = [w for w in kept if gff3.match_seqid(seqid, [w.seqid])[0]]
    if not ok:
        raise UserError(f"no walk of sample '{ref_sample}' matches GFF3 seqid '{seqid}'. Run `inspect --gff` to compare names.")
    if len(ok) > 1:
        raise UserError("several walks match: " + ", ".join(w.name for w in ok) + ". Add --ref-hap.")
    return ok[0]


def _seg_labels(hits, limit: int, show_all: bool) -> str:
    labels = [h.label() for h in hits]
    if not show_all and len(labels) > limit:
        return " ".join(labels[:limit]) + f" ... (+{len(labels) - limit} more)"
    return " ".join(labels)


# ------------------------------------------------------------------------------ overlap
def cmd_overlap(a) -> int:
    tree = _find_feature_tree(a.gff3, a.feature)
    root = tree[0]
    _need_ref_sample(a, a.gfa, root.seqid)
    scan = scan_graph(
        a.gfa,
        keep=lambda s, h, q: s == a.ref_sample and (a.ref_hap is None or h == a.ref_hap)
        and gff3.match_seqid(root.seqid, [q])[0] is not None,
        compute_lengths=False,
    )
    walk = _pick_walk(scan.kept, root.seqid, a.ref_sample)
    coords = WalkCoords(walk, scan.seg_len)
    print(f"Feature   {a.feature}  {root.type}  {root.seqid}:{root.start:,}-{root.end:,}  strand {root.strand}"
          f"  ({root.length:,} bp)")
    print(f"Reference walk  {walk.name}  [{walk.kind} line]  {coords.start:,}-{coords.end:,}  {len(coords):,} steps")
    if walk.seqid != root.seqid:
        print(f"NOTE      GFF3 seqid '{root.seqid}' matched walk seqid '{walk.seqid}' after normalising names")

    rows = []
    all_ids: set[str] = set()
    for ft in tree:
        hits = coords.overlapping(ft.start0, ft.end0)
        covered = sum(h.length for h in hits)
        rows.append((ft, hits, covered))
        all_ids.update(h.seg_id for h in hits)
    seqs = read_segment_sequences(a.gfa, all_ids) if (a.sequence or a.ref_fasta) else {}

    fasta_seq = None
    if a.ref_fasta:
        for nm in (walk.seqid, root.seqid):
            fasta_seq = read_fasta_sequence(a.ref_fasta, nm)
            if fasta_seq is not None:
                break
        if fasta_seq is None:
            print(f"PROBLEM   '{walk.seqid}' not found in {a.ref_fasta}; its first names: {fasta_names(a.ref_fasta, 12)}")

    print(f"\n  {'type':<18}{'gff3 (1-based)':<22}{'bp':>8}{'segs':>6}  coverage  segments")
    problems = 0
    for ft, hits, covered in rows:
        cov = "ok" if covered == ft.length else f"MISSING {ft.length - covered}"
        problems += covered != ft.length
        print(f"  {ft.type:<18}{ft.start:>9,}-{ft.end:<11,}{ft.length:>8,}{len(hits):>6}  {cov:<8}  "
              f"{_seg_labels(hits, a.max_segments, a.all)}")
        if seqs and all(h.seg_id in seqs for h in hits) and covered == ft.length:
            graph_seq = coords.sequence(ft.start0, ft.end0, seqs)
            msg = f"      graph sequence {graph_seq[:48]}{'...' if len(graph_seq) > 48 else ''}"
            if fasta_seq is not None:
                ref = fasta_seq[ft.start0 : ft.end0]
                if ref.upper() == graph_seq.upper():
                    msg += "   == FASTA"
                else:
                    d = next((i for i, (x, y) in enumerate(zip(ref.upper(), graph_seq.upper())) if x != y), min(len(ref), len(graph_seq)))
                    msg += f"   != FASTA (first difference at offset {d}; FASTA {len(ref)} bp, graph {len(graph_seq)} bp)"
                    problems += 1
            print(msg)
    if problems:
        print(f"\nPROBLEM   {problems} check(s) failed. If every feature is off by the same amount, suspect a coordinate "
              f"offset or the wrong reference walk; if only one strand's genes fail, suspect strand handling.")
    return EXIT_PROBLEM if problems else EXIT_OK


# ------------------------------------------------------------------------------- subset
def _safe(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]", "_", name)


def cmd_subset(a) -> int:
    roots = gff3.find_roots(a.gff3, set(a.feature))
    missing = [f for f in a.feature if f not in roots]
    if missing:
        raise UserError(f"feature(s) not found in {a.gff3}: {', '.join(missing)}")
    roots_by_seq = {k: r for k, r in roots.items()}
    scan = scan_graph(
        a.gfa,
        keep=lambda s, h, q: s == a.ref_sample and (a.ref_hap is None or h == a.ref_hap)
        and any(gff3.match_seqid(r.seqid, [q])[0] for r in roots_by_seq.values()),
        compute_lengths=False,
    )
    regions, region_info = [], {}
    for key, r in roots_by_seq.items():
        walk = _pick_walk([w for w in scan.kept if gff3.match_seqid(r.seqid, [w.seqid])[0]], r.seqid, a.ref_sample)
        coords = WalkCoords(walk, scan.seg_len)
        s0, e0 = max(r.start0 - a.flank, coords.start), min(r.end0 + a.flank, coords.end)
        hits = coords.overlapping(s0, e0)
        region = Region(_safe(key), [h.seg_id for h in hits], {h.seg_id: h.orient for h in hits})
        regions.append(region)
        region_info[region.name] = (key, r, walk, s0, e0, len(hits))
        print(f"{key}: {r.seqid}:{s0 + 1:,}-{e0:,} on {walk.name}, {len(hits)} reference segments")
    results = extract_regions(a.gfa, regions, scan.seg_len, progress=not a.quiet)

    outroot = Path(a.outdir)
    for name, res in results.items():
        key, r, walk, s0, e0, nref = region_info[name]
        out = outroot / name
        out.mkdir(parents=True, exist_ok=True)
        nseg = write_mini_gfa(str(out / "mini.gfa"), a.gfa, res, scan.headers[0] if scan.headers else None)
        top = gff3.top_level_overlapping(a.gff3, lambda q: gff3.match_seqid(r.seqid, [q])[0] is not None, s0 + 1, e0)
        keyed = {(f.id or f"line{f.line_no}"): f for f in top}
        trees = gff3.collect_descendants(a.gff3, keyed)
        feats = sorted({ft.line_no: ft for t in trees.values() for ft in t}.values(), key=lambda f: f.line_no)
        with open(out / "mini.gff3", "w") as fh:
            fh.write("##gff-version 3\n")
            for ft in feats:
                fh.write("\t".join([ft.seqid, ft.source, ft.type, str(ft.start), str(ft.end), ft.score, ft.strand,
                                    ft.phase, ft.attr_text]) + "\n")
        samples = Counter(sw.sample for sw in res.subwalks)
        (out / "README.md").write_text(
            f"# {name}\n\nCut from `{os.path.basename(a.gfa)}` ({os.path.getsize(a.gfa):,} bytes) and "
            f"`{os.path.basename(a.gff3)}` ({os.path.getsize(a.gff3):,} bytes) by `panannograph subset`.\n\n"
            f"- feature: `{key}`, {r.seqid}:{r.start:,}-{r.end:,} strand {r.strand}\n"
            f"- region kept: {r.seqid}:{s0 + 1:,}-{e0:,} (flank {a.flank:,} bp)\n"
            f"- reference walk: `{walk.name}` (sample `{a.ref_sample}`)\n"
            f"- {nseg} segments, {len(res.subwalks)} walks from {len(samples)} samples, {len(feats)} GFF3 features\n"
            f"- GFF3 coordinates are the original ones; the reference W line keeps its original start, so\n"
            f"  `python -m panannograph overlap mini.gfa mini.gff3 --feature {key} --ref-sample {a.ref_sample}` works.\n"
            + ("\nWarnings:\n" + "\n".join(f"- {w}" for w in res.warnings) + "\n" if res.warnings else ""))
        print(f"wrote {out}/  ({nseg} segments, {len(res.subwalks)} walks, {len(feats)} GFF3 features)"
              + (f", {len(res.warnings)} warning(s)" if res.warnings else ""))
        for w in res.warnings[:5]:
            print(f"  warning: {w}")
    return EXIT_OK


# ----------------------------------------------------------------------------- variants
# the column lists, _combine and gene_position live in analysis.py (shared with the genome-wide command)

_TAIL = re.compile(r"(Ctg\d+|chromosome\d+|chr\w+|ctg\w+|scaffold\w+|Chr\w+)$", re.I)


def label_map(labels: list[str], full: bool = False) -> dict[str, str]:
    """Readable on-screen names: `Os125827RS1#0#WGGU01000550.1_Os125827RS1_Ctg558` -> `Os125827RS1:Ctg558`.
    The files always keep the full label; a short name that would be ambiguous falls back to the full one."""
    if full:
        return {l: l for l in labels}
    short = {}
    for l in labels:
        parts = l.split("#", 2)
        if len(parts) == 3:
            m = _TAIL.search(parts[2])
            short[l] = f"{parts[0]}:{m.group(1) if m else parts[2][-14:]}"
        else:
            short[l] = l
    from collections import Counter as _C
    dup = {v for v, n in _C(short.values()).items() if n > 1}
    return {l: (l if short[l] in dup else short[l]) for l in labels}


def cmd_variants(a) -> int:
    tree = _find_feature_tree(a.gff3, a.feature)
    root = tree[0]
    txs = build_transcripts(tree)
    strand = "-" if root.strand == "-" else "+"
    _need_ref_sample(a, a.gfa, root.seqid)
    scan = scan_graph(
        a.gfa,
        keep=lambda s, h, q: s == a.ref_sample and (a.ref_hap is None or h == a.ref_hap)
        and gff3.match_seqid(root.seqid, [q])[0] is not None,
        compute_lengths=False,
    )
    walk = _pick_walk(scan.kept, root.seqid, a.ref_sample)
    coords = WalkCoords(walk, scan.seg_len)
    s0, e0 = max(root.start0 - a.flank, coords.start), min(root.end0 + a.flank, coords.end)
    hits = coords.overlapping(s0, e0)
    region = Region(_safe(a.feature), [h.seg_id for h in hits], {h.seg_id: h.orient for h in hits})
    res = extract_regions(a.gfa, [region], scan.seg_len, progress=not a.quiet)[region.name]
    seqs = read_segment_sequences(a.gfa, {sid for sw in res.subwalks for sid, _ in sw.steps})
    pieces = pieces_from_walks([(sw.sample, sw.hap, sw.seqid, sw.start, list(sw.steps)) for sw in res.subwalks])
    ref, others = split_reference(pieces, a.ref_sample, seqid=walk.seqid)
    table = call_region(ref, others, seqs)

    g0, g1 = root.start0, root.end0
    r0, r1 = g0 - a.report_flank, g1 + a.report_flank
    print(f"Feature   {a.feature}  {root.type}  {root.seqid}:{root.start}-{root.end}  strand {root.strand}  ({root.length:,} bp)"
          f"  {len(txs)} transcript(s): {', '.join(t.id for t in txs) or 'none with exons'}")
    print(f"Pieces    {table.n_pieces} other haplotype piece(s) from {table.n_samples} sample(s), next to the reference piece "
          f"{ref.label} ({table.ref_start}-{table.ref_end}); variants reported in {r0 + 1}-{r1}")
    if strand == "-":
        print("Strand    minus: ref/alt are plus-strand alleles; ref_tx/alt_tx are the same alleles as the transcript reads them; "
              "gene_pos counts from the transcription start (the high-coordinate end).\n"
              "          Rows are listed in transcript order, so start1 DEcreases down the table (use --plus-order for the other order).")

    if a.ref_fasta:
        fa = read_fasta_sequence(a.ref_fasta, walk.seqid) or read_fasta_sequence(a.ref_fasta, root.seqid)
        if fa is None:
            print(f"PROBLEM   '{walk.seqid}' not found in {a.ref_fasta}")
        else:
            a0, a1 = max(r0, table.ref_start), min(r1, table.ref_end)
            ok = fa[a0:a1].upper() == table.ref_seq[a0 - table.ref_start : a1 - table.ref_start].upper()
            print(f"Reference spelled by the graph over {a0 + 1}-{a1}: {'== FASTA' if ok else '!= FASTA  <-- PROBLEM'}")
            if not ok:
                return EXIT_PROBLEM

    an = analyze_gene(table, root.seqid, g0, g1, strand, txs, report_flank=a.report_flank, sample=a.sample, plus_order=a.plus_order)
    models, inside, effects, rows = an.models, an.inside, an.effects, an.rows
    if any(p.coding for p in an.proteins):
        print("\nReference proteins (rebuilt from the graph's reference sequence)")
        for p in an.proteins:
            if not p.coding:
                print(f"  {p.transcript}  non-coding transcript")
            elif not p.rebuilt:
                print(f"  {p.transcript}  cannot be rebuilt: its coding sequence is outside the region read from the graph (raise --flank)")
            else:
                print(f"  {p.transcript}  strand {p.strand}  {p.cds_bp} bp of CDS  {p.amino_acids} amino acids  "
                      + ("ok: starts with M, one stop at the end" if p.ok else "PROBLEM: " + "; ".join(p.problems)))

    if a.out:
        Path(a.out).parent.mkdir(parents=True, exist_ok=True)
        with open(a.out, "w") as fh:
            fh.write("\t".join(VARIANT_COLUMNS) + "\n")
            for r in rows:
                fh.write("\t".join(str(r[c]) for c in VARIANT_COLUMNS) + "\n")
        print(f"Wrote     {len(rows)} variants to {a.out}")
    if a.effects:
        Path(a.effects).parent.mkdir(parents=True, exist_ok=True)
        with open(a.effects, "w") as fh:
            fh.write("\t".join(EFFECT_COLUMNS) + "\n")
            for r in an.effect_rows:
                fh.write("\t".join(str(x) for x in r) + "\n")
        print(f"Wrote     per-transcript effects to {a.effects}")
    hap_rows = an.hap_rows
    if a.haplotypes:
        Path(a.haplotypes).parent.mkdir(parents=True, exist_ok=True)
        with open(a.haplotypes, "w") as fh:
            fh.write("\t".join(HAPLOTYPE_COLUMNS) + "\n")
            for r in hap_rows:
                fh.write("\t".join(map(str, r)) + "\n")
        print(f"Wrote     protein effect of every haplotype piece to {a.haplotypes}")
    if a.genotypes:
        labels = [pr.piece.label for pr in table.piece_results]
        results_by_label = {pr.piece.label: pr for pr in table.piece_results}
        with open(a.genotypes, "w") as fh:
            fh.write("id\tstart0\tref\talt\t" + "\t".join(labels) + "\n")
            for v in inside:
                miss, car = set(v.missing), set(v.carriers)

                def code(x):
                    if x in miss:
                        return "."
                    if x in car:
                        return "1"
                    pr = results_by_label[x]
                    return "2" if any(sites_overlap(v.start0, v.end0, k[0], k[0] + len(k[1])) for k in pr.keys) else "0"
                fh.write(f"{v.id}\t{v.start0}\t{v.ref or '-'}\t{v.alt or '-'}\t" + "\t".join(code(x) for x in labels) + "\n")
        print(f"Wrote     genotype matrix to {a.genotypes}")

    kinds = Counter(v.kind for v in inside)
    where = Counter(r["location"] for r in rows)
    print(f"\nVariants  {len(inside)}   " + "  ".join(f"{k} {n}" for k, n in sorted(kinds.items())))
    print("Where     " + "  ".join(f"{k} {n}" for k, n in where.most_common(8)))
    if rows:
        cons = Counter(r["consequence"] for r in rows)
        print("Effect    " + "  ".join(f"{k} {n}" for k, n in cons.most_common(10)))

    labels = [pr.piece.label for pr in table.piece_results]
    names = label_map(labels, a.full_names)
    w = max([len(names[l]) for l in labels] + [5]) + 2
    print(f"\nNet length change inside the gene body, per haplotype piece (carried insertions minus deletions):")
    print(f"  {'piece':<{w}}{'net bp':>8}{'variants':>9}  gene is overlapping entirely on segment")
    for pr in table.piece_results:
        mine = [k for k in pr.keys if g0 <= k[0] < g1]
        net = sum(len(k[2]) - len(k[1]) for k in mine)
        full = pr.cov_start is not None and pr.cov_start <= g0 and pr.cov_end >= g1
        print(f"  {names[pr.piece.label]:<{w}}{(f'{net:+}' if net else '0'):>8}{len(mine):>9}  {'yes' if full else 'NO (partial or none)'}")
    shortened = [(names[l], l) for l in labels if names[l] != l]
    if shortened:
        print("  (short names; the .tsv files keep the full ones)")
        for sh, fl in shortened:
            print(f"    {sh} = {fl}")
    for pr in [pr for pr in table.piece_results if pr.warnings][:6]:
        print(f"  note {names[pr.piece.label]}: {'; '.join(pr.warnings)}")

    if a.show:
        shown = rows[: a.show]
        tx = strand == "-"
        wr = min(max([len(r["ref"]) for r in shown] + [3]), 32) + 2
        wa = min(max([len(r["alt"]) for r in shown] + [3]), 32) + 2
        wt = min(max([len(r["ref_tx"]) for r in shown] + [6]), 32) + 2
        wu = min(max([len(r["alt_tx"]) for r in shown] + [6]), 32) + 2
        wl = min(max([len(r["location"]) for r in shown] + [8]), 60) + 2
        wc = min(max([len(r["consequence"]) for r in shown] + [11]), 60) + 2
        wp = min(max([len(r["protein"]) for r in shown] + [7]), 40) + 2

        def cut(x: str, w_: int) -> str:
            return x if len(x) <= w_ - 2 else x[: w_ - 3] + "…"

        print(f"\n  Variants")
        print(f"  {'id':<8}{'start1':>10} {'kind':<7}{'ref':<{wr}}{'alt':<{wa}}"
              + (f"{'ref_tx':<{wt}}{'alt_tx':<{wu}}" if tx else "") + f"{'gene_pos':>9}  {'location':<{wl}}{'consequence':<{wc}}{'protein':<{wp}}carriers")
        for r in shown:
            who = ",".join(names.get(c, c) for c in r["carriers"].split(","))
            print(f"  {r['id']:<8}{r['start1']:>10} {r['kind']:<7}{cut(r['ref'], wr):<{wr}}{cut(r['alt'], wa):<{wa}}"
                  + (f"{cut(r['ref_tx'], wt):<{wt}}{cut(r['alt_tx'], wu):<{wu}}" if tx else "")
                  + f"{r['gene_pos']:>9}  {r['location']:<{wl}}{r['consequence']:<{wc}}{r['protein']:<{wp}}{who}")
        if len(rows) > a.show:
            print(f"  ... {len(rows) - a.show} more (use --show N or --out FILE)")

        # separate counts: every piece is exactly one of four things, so the four numbers add up to the total
        print(f"\n  Counts per variant. Every piece is exactly one of: carrying it / reference there / another allele there / not covered.")
        print(f"  A sample can have several pieces (e.g. a chromosome and a contig), so pieces and samples are counted separately.")
        hdr1 = ["", "carrying", "carrying", "reference", "other", "not", "total"]
        hdr2 = ["id", "(pieces)", "(samples)", "(pieces)", "allele", "covered", "pieces"]
        wid = [8, 11, 11, 11, 9, 9, 8]
        print("  " + "".join(f"{h:<{w_}}" if i == 0 else f"{h:>{w_}}" for i, (h, w_) in enumerate(zip(hdr1, wid))) + "   check")
        print("  " + "".join(f"{h:<{w_}}" if i == 0 else f"{h:>{w_}}" for i, (h, w_) in enumerate(zip(hdr2, wid))))
        for r in shown:
            tot = r["n_carrier_pieces"] + r["n_ref"] + r["n_other"] + r["n_missing"]
            okc = "ok" if tot == r["n_pieces"] else f"MISMATCH (expected {r['n_pieces']})"
            vals = [r["id"], r["n_carrier_pieces"], r["n_carrier_samples"], r["n_ref"], r["n_other"], r["n_missing"], tot]
            print("  " + "".join(f"{v!s:<{w_}}" if i == 0 else f"{v!s:>{w_}}" for i, (v, w_) in enumerate(zip(vals, wid))) + f"   {okc}")
        print(f"  (totals: {table.n_pieces} pieces from {table.n_samples} samples)")
    changed = [r for r in hap_rows if r[3] > 0]
    if hap_rows:
        print(f"\n  Protein effect per haplotype piece. All of a piece's variants in the coding sequence are read together, so two")
        print(f"  changes in one codon give one answer. {len(hap_rows) - len(changed)} of {len(hap_rows)} piece/transcript combinations "
              f"have the reference protein.")
        if changed:
            wp_ = max([len(names.get(r[0], r[0])) for r in changed] + [5]) + 2
            wt_ = max([len(r[2]) for r in changed] + [10]) + 2
            wc_ = max([len(r[4]) for r in changed] + [11]) + 2
            print(f"  {'piece':<{wp_}}{'transcript':<{wt_}}{'CDS variants':>13}  {'consequence':<{wc_}}protein")
            for r in changed[: max(a.show, 1) if a.show else 0]:
                print(f"  {names.get(r[0], r[0]):<{wp_}}{r[2]:<{wt_}}{r[3]:>13}  {r[4]:<{wc_}}{r[6]}")
    return EXIT_OK

# ---------------------------------------------------------------------------------- main
def cmd_genome(a) -> int:
    from . import genome as G
    if bool(a.index) == bool(a.gfa):
        raise UserError("give exactly one graph source: --index (a gfaidx index, for real graphs) or --gfa (a small GFA, for tests)")
    chroms = {c for c in a.chroms.split(",") if c} if a.chroms else None
    genes = None
    if a.genes:
        genes = {ln.strip().split()[0] for ln in open(a.genes) if ln.strip() and not ln.startswith("#")}
    types = tuple(t for t in a.types.split(",") if t)
    t0 = time.perf_counter()
    tasks = G.load_gene_tasks(a.gff3, types=types, chroms=chroms, genes=genes, limit=a.limit)
    if not tasks:
        raise UserError("no genes selected: check --types, --chroms, --genes and the sequence names in the GFF3")
    if not a.quiet:
        print(f"Genes     {len(tasks):,} selected from {a.gff3} (types: {', '.join(types)}); annotation read in {time.perf_counter() - t0:.1f} s",
              file=sys.stderr)
    fasta = G.read_fasta_all(a.ref_fasta) if a.ref_fasta else None
    if a.index:
        provider = G.GfaidxProvider(a.index, a.ref_sample, gfaidx=a.gfaidx, pad=a.pad, gap=a.gap, tmpdir=a.tmpdir)
    else:
        provider = G.DirectProvider(a.gfa)
    st = G.Settings(a.ref_sample, max_ratio=a.max_ratio, large_segments=a.large_segments, fasta=fasta)
    res = G.run_genome(tasks, provider, st, a.outdir, jobs=a.jobs, progress=not a.quiet)
    text = G.format_summary(res)
    Path(a.outdir, "summary.txt").write_text(text + "\n")
    print(text)
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="panannograph", description="GFA 1.1 graph + GFF3 inspection tools")
    sub = p.add_subparsers(dest="cmd", required=True)

    i = sub.add_parser("inspect", help="summarise a graph: counts, samples, walks, name check against a GFF3")
    i.add_argument("gfa")
    i.add_argument("--gff", help="also compare this GFF3's sequence names with the walks")
    i.add_argument("--fast", action="store_true", help="skip walk length computation")
    i.add_argument("--max-walks", type=int, default=60)
    i.add_argument("--quiet", action="store_true")
    i.set_defaults(fn=cmd_inspect)

    o = sub.add_parser("overlap", help="show which graph segments each exon/CDS/UTR of one gene covers")
    o.add_argument("gfa")
    o.add_argument("gff3")
    o.add_argument("--feature", required=True, help="gene ID or Name")
    o.add_argument("--ref-sample", help="sample whose coordinates the GFF3 uses")
    o.add_argument("--ref-hap", help="haplotype of the reference sample (default: any)")
    o.add_argument("--ref-fasta", help="compare graph sequence with this FASTA (implies --sequence)")
    o.add_argument("--sequence", action="store_true", help="print the sequence assembled from the graph")
    o.add_argument("--max-segments", type=int, default=10)
    o.add_argument("--all", action="store_true", help="list every segment")
    o.set_defaults(fn=cmd_overlap)

    s = sub.add_parser("subset", help="cut a small test graph (and GFF3) around one or more genes")
    s.add_argument("gfa")
    s.add_argument("gff3")
    s.add_argument("--ref-sample", required=True)
    s.add_argument("--ref-hap")
    s.add_argument("--feature", action="append", required=True, help="gene ID or Name (repeatable)")
    s.add_argument("--flank", type=int, default=1000, help="bp of reference kept on each side (default 1000)")
    s.add_argument("--outdir", required=True)
    s.add_argument("--quiet", action="store_true")
    s.set_defaults(fn=cmd_subset)

    v = sub.add_parser("variants", help="list the variants inside one gene, from the graph, with where each falls")
    v.add_argument("gfa")
    v.add_argument("gff3")
    v.add_argument("--feature", required=True, help="gene ID or Name")
    v.add_argument("--ref-sample", help="sample whose coordinates the GFF3 uses")
    v.add_argument("--ref-hap")
    v.add_argument("--flank", type=int, default=1000, help="bp of reference around the gene used to find each haplotype (default 1000)")
    v.add_argument("--report-flank", type=int, default=0, help="also report variants this many bp outside the gene (default 0)")
    v.add_argument("--sample", help="only variants carried by this sample")
    v.add_argument("--out", help="write all variants as a TSV")
    v.add_argument("--genotypes", help="write a variant x haplotype matrix (1 carrier, 0 reference, 2 other allele at the site, . not covered)")
    v.add_argument("--ref-fasta", help="check the graph's reference sequence against this FASTA")
    v.add_argument("--show", type=int, default=40, help="rows to print (default 40)")
    v.add_argument("--effects", help="write one row per variant and transcript with the full protein consequence")
    v.add_argument("--haplotypes", help="write the protein effect of every haplotype piece in every transcript")
    v.add_argument("--plus-order", action="store_true", help="list a minus-strand gene's variants by plus-strand position")
    v.add_argument("--full-names", action="store_true", help="print full piece names on screen (files always have them)")
    v.add_argument("--quiet", action="store_true")
    v.set_defaults(fn=cmd_variants)

    g = sub.add_parser("genome", help="analyse every gene of a GFF3 against a graph, in parallel: variants, protein effects, quality flags")
    g.add_argument("gff3")
    g.add_argument("--index", help="gfaidx index (the .gfa.gz made by `gfaidx index_gfa`, with its .cdx beside it)")
    g.add_argument("--gfa", help="a small GFA read whole (tests and toy graphs; every gene sees all of it)")
    g.add_argument("--ref-sample", required=True)
    g.add_argument("--outdir", required=True)
    g.add_argument("--jobs", type=int, default=1, help="worker processes (default 1)")
    g.add_argument("--gfaidx", default="gfaidx", help="path to the gfaidx program (default: on PATH)")
    g.add_argument("--pad", type=int, default=1000, help="bases fetched on each side of a gene (default 1000)")
    g.add_argument("--gap", default="10kb", help="gfaidx --haplotype_gap; 'none' turns it off (default 10kb; without it two rice genes got stretches 63x too long)")
    g.add_argument("--tmpdir", help="where gfaidx writes its temporary pieces (default /dev/shm when it exists)")
    g.add_argument("--ref-fasta", help="genome FASTA: each gene's reference is checked against it (flag ref_mismatch)")
    g.add_argument("--types", default="gene", help="top-level feature types that count as genes (default: gene)")
    g.add_argument("--chroms", help="only these sequences, comma separated (e.g. Chr1,Chr2)")
    g.add_argument("--genes", help="a file with one gene ID per line")
    g.add_argument("--limit", type=int, help="stop after this many genes")
    g.add_argument("--max-ratio", type=float, default=2.0, help="flag broad_piece when a haplotype's stretch is longer than this many times the reference's")
    g.add_argument("--large-segments", type=int, default=5000, help="flag large_piece above this many segments")
    g.add_argument("--quiet", action="store_true")
    g.set_defaults(fn=cmd_genome)
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        return args.fn(args)
    except (UserError, GFAError, gff3.GFF3Error) as e:
        print(f"ERROR     {e}", file=sys.stderr)
        return EXIT_PROBLEM
    except FileNotFoundError as e:
        print(f"ERROR     file not found: {e.filename}", file=sys.stderr)
        return EXIT_PROBLEM
