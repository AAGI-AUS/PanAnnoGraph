"""Every gene, in parallel (CP-11).

For each gene in the annotation: fetch that gene's piece of the graph (from a gfaidx index, or from a small GFA for tests),
call variants, work out their effects on every transcript and every haplotype's protein, and write the results plus a
one-line quality record. Genes are independent, so the work is spread over `jobs` processes.

Why gene by gene: one gfaidx fetch of a rice gene takes about 65 ms and 32 fetches run side by side without slowing down
(measured: 1,999 genes in 2.2 s), so the loop is cheap; the expensive parts of a naive loop (starting Python and re-reading the
annotation for every gene) are done once here.

The quality flags exist because a piece can be wrong in ways the variant table does not show:
  reference_only   no haplotype besides the reference passes through the gene (ChrSy, ChrUn): zero variants means "unknown"
  broad_piece      one haplotype's stretch is much longer than the reference's (gfaidx without --haplotype_gap did this: 63x)
  large_piece      very many graph segments in the region
  ref_mismatch     the graph's reference sequence differs from the genome FASTA
  protein_problem  a coding transcript does not start with M, has an internal stop, or its length is not a multiple of 3
  no_transcript_model  the gene has no exons or CDS, so no protein effects are given
  cds_outside_region   a CDS lies outside the region that was fetched
  partial_coverage some haplotype piece does not span the whole gene
  multi_piece_sample   a sample has more than one piece (a chromosome and contigs)
  fallback_alignment   an indel could not be left-aligned past a neighbouring variant
  rearranged           some shared segments appear in a different order on a haplotype (inversion, duplication, translocation)
  failed           the fetch or the analysis raised an error (see the error column)
"""
from __future__ import annotations

import copy
import multiprocessing as mp
import os
import subprocess
import sys
import tempfile
import time
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

from . import gff3
from .analysis import CODING, EFFECT_COLUMNS, HAPLOTYPE_COLUMNS, HIGH_IMPACT, VARIANT_COLUMNS, analyze_gene
from .consequence import pick_primary
from .gfa import GFAError
from .models import Transcript, build_transcripts
from .variants import Piece, call_region, read_pieces

GENE_COLUMNS = ["gene", "chrom", "start1", "end1", "strand", "n_transcripts", "n_coding_transcripts", "proteins_ok",
                "proteins_problem", "protein_problems", "n_pieces", "n_samples", "n_segments", "span_ratio", "n_variants",
                "n_snv", "n_indel", "n_coding_variants", "n_missense", "n_synonymous", "n_high_impact", "n_high_single_piece",
                "n_partial_pieces", "flags", "fetch_ms", "analysis_ms", "error"]


# ----------------------------------------------------------------------------------------------- the annotation, once
@dataclass
class GeneTask:
    gene_id: str
    seqid: str
    start0: int
    end0: int
    strand: str
    txs: list[Transcript] = field(default_factory=list)


def load_gene_tasks(path: str, types=("gene",), chroms: set[str] | None = None, genes: set[str] | None = None,
                    limit: int | None = None) -> list[GeneTask]:
    """One pass over the GFF3. A gene is a top-level feature of one of `types`; its transcripts come from its descendants."""
    children: dict[str, list[gff3.Feature]] = {}
    roots: list[gff3.Feature] = []
    for f in gff3.iter_features(path):
        ps = f.parents
        if not ps:
            roots.append(f)
        for p in ps:
            children.setdefault(p, []).append(f)
    tasks: list[GeneTask] = []
    for r in roots:
        if r.type not in types or not r.id:
            continue
        if chroms and not any(c == r.seqid or gff3.match_seqid(r.seqid, [c])[0] for c in chroms):
            continue
        if genes and r.id not in genes and (r.name or "") not in genes:
            continue
        tree, stack, seen = [r], [r.id], set()
        while stack:
            pid = stack.pop()
            if pid in seen:
                continue
            seen.add(pid)
            for ch in children.get(pid, []):
                tree.append(ch)
                if ch.id:
                    stack.append(ch.id)
        tasks.append(GeneTask(r.id, r.seqid, r.start0, r.end0, r.strand, build_transcripts(tree)))
        if limit and len(tasks) >= limit:
            break
    return tasks


# ------------------------------------------------------------------------------------------- where a gene's piece comes from
class FetchError(RuntimeError):
    pass


class GfaidxProvider:
    """Asks a gfaidx index for the region around a gene (one subprocess call, about 65 ms on the rice graph)."""

    def __init__(self, index: str, ref_sample: str, gfaidx: str = "gfaidx", pad: int = 1000, gap: str = "10kb",
                 tmpdir: str | None = None, timeout: int = 600):
        self.index, self.ref, self.exe, self.pad, self.gap, self.timeout = index, ref_sample, gfaidx, pad, gap, timeout
        self.tmpdir = tmpdir or ("/dev/shm" if os.path.isdir("/dev/shm") and os.access("/dev/shm", os.W_OK) else None)

    def fetch(self, task: GeneTask):
        s0, e0 = max(0, task.start0 - self.pad), task.end0 + self.pad
        fd, tmp = tempfile.mkstemp(suffix=".gfa", dir=self.tmpdir)
        os.close(fd)
        try:
            cmd = [self.exe, "get_region", self.index, f"{task.seqid}:{s0}-{e0}", tmp, "--reference", self.ref,
                   "--mode", "all", "--with_coords"]
            if self.gap and self.gap != "none":
                cmd += ["--haplotype_gap", self.gap]
            try:
                r = subprocess.run(cmd, capture_output=True, text=True, timeout=self.timeout)
            except FileNotFoundError:
                raise FetchError(f"gfaidx not found: {self.exe}") from None
            except subprocess.TimeoutExpired:
                raise FetchError(f"gfaidx timed out after {self.timeout} s") from None
            if r.returncode != 0:
                raise FetchError("gfaidx failed: " + (r.stderr or r.stdout).strip().splitlines()[-1][:200]
                                 if (r.stderr or r.stdout).strip() else "gfaidx failed")
            if os.path.getsize(tmp) == 0:
                raise FetchError("gfaidx returned nothing for this region")
            return read_pieces(tmp)
        finally:
            try:
                os.unlink(tmp)
            except OSError:
                pass


class DirectProvider:
    """For small graphs and tests: every gene sees the whole graph, read once from a GFA file."""

    def __init__(self, gfa: str):
        self.pieces, self.seqs = read_pieces(gfa)

    def fetch(self, task: GeneTask):
        return [copy.copy(p) for p in self.pieces], self.seqs


def pick_reference(pieces: list[Piece], ref_sample: str, seqid: str) -> tuple[Piece, list[Piece]]:
    cands = [p for p in pieces if p.sample == ref_sample]
    if not cands:
        raise GFAError(f"no piece for reference sample '{ref_sample}'")
    chosen = [p for p in cands if p.seqid == seqid] or [p for p in cands if gff3.match_seqid(seqid, [p.seqid])[0]]
    if not chosen:
        raise GFAError(f"reference sample '{ref_sample}' has no piece named like '{seqid}'")
    ref = max(chosen, key=lambda p: len(p.tokens))
    ref.is_ref = True
    return ref, [p for p in pieces if p is not ref]


# ---------------------------------------------------------------------------------------------------- one gene
@dataclass
class Settings:
    ref_sample: str
    max_ratio: float = 2.0
    large_segments: int = 5000
    fasta: dict | None = None


def piece_bp(piece: Piece, seqs: dict) -> int:
    return sum(len(seqs[sid]) for sid, _ in piece.tokens)


@dataclass
class GeneResult:
    gene: str
    summary: dict
    variants: list[str] = field(default_factory=list)
    effects: list[str] = field(default_factory=list)
    haps: list[str] = field(default_factory=list)


def _blank(task: GeneTask) -> dict:
    d = {c: "-" for c in GENE_COLUMNS}
    d.update(gene=task.gene_id, chrom=task.seqid, start1=task.start0 + 1, end1=task.end0, strand="-" if task.strand == "-" else "+",
             n_transcripts=len(task.txs), n_coding_transcripts=sum(1 for t in task.txs if t.coding))
    return d


def process_gene(task: GeneTask, provider, st: Settings) -> GeneResult:
    summary = _blank(task)
    t0 = time.perf_counter()
    try:
        pieces, seqs = provider.fetch(task)
        t1 = time.perf_counter()
        ref, others = pick_reference(pieces, st.ref_sample, task.seqid)
        table = call_region(ref, others, seqs)
        an = analyze_gene(table, task.seqid, task.start0, task.end0, task.strand, task.txs)
    except Exception as e:  # one bad gene must never stop a genome-wide run
        summary.update(flags="failed", error=(str(e).replace("\t", " ").replace("\n", " ")[:300] or type(e).__name__))
        summary["fetch_ms"] = int((time.perf_counter() - t0) * 1000)
        return GeneResult(task.gene_id, summary)

    flags: list[str] = []
    ref_bp = piece_bp(ref, seqs)
    other_max = max((piece_bp(p, seqs) for p in others), default=0)
    ratio = round(other_max / ref_bp, 2) if ref_bp else 0.0
    n_seg = len(seqs)
    if not others:
        flags.append("reference_only")
    if ratio > st.max_ratio:
        flags.append("broad_piece")
    if n_seg > st.large_segments:
        flags.append("large_piece")
    if table.n_pieces > table.n_samples:
        flags.append("multi_piece_sample")
    if not task.txs:
        flags.append("no_transcript_model")
    if any(p.coding and not p.rebuilt for p in an.proteins):
        flags.append("cds_outside_region")
    problems = [f"{p.transcript}: {'; '.join(p.problems)}" for p in an.proteins if p.coding and p.rebuilt and not p.ok]
    if problems:
        flags.append("protein_problem")
    partial = sum(1 for pr in table.piece_results if pr.cov_start is None or pr.cov_start > task.start0 or pr.cov_end < task.end0)
    if partial:
        flags.append("partial_coverage")
    if any(any("left-aligned" in w for w in pr.warnings) for pr in table.piece_results):
        flags.append("fallback_alignment")
    if any(any("out of order" in w for w in pr.warnings) for pr in table.piece_results):
        flags.append("rearranged")
    if st.fasta is not None:
        fa = st.fasta.get(task.seqid)
        a0, a1 = max(task.start0, table.ref_start), min(task.end0, table.ref_end)
        if fa is None:
            flags.append("fasta_missing")
        elif fa[a0:a1].upper() != table.ref_seq[a0 - table.ref_start : a1 - table.ref_start].upper():
            flags.append("ref_mismatch")

    top = {v.id: (pick_primary([e.primary for e in an.effects[v.id]]) if an.effects.get(v.id) else None) for v in an.inside}
    n_high = sum(1 for v in an.inside if top[v.id] in HIGH_IMPACT)
    n_high_single = sum(1 for v in an.inside if top[v.id] in HIGH_IMPACT and len(v.carriers) == 1)
    summary.update(
        proteins_ok=sum(1 for p in an.proteins if p.coding and p.rebuilt and p.ok),
        proteins_problem=len(problems), protein_problems="|".join(problems) or "-",
        n_pieces=table.n_pieces, n_samples=table.n_samples, n_segments=n_seg, span_ratio=ratio, n_variants=len(an.inside),
        n_snv=sum(1 for v in an.inside if v.kind == "SNV"), n_indel=sum(1 for v in an.inside if v.kind in ("INS", "DEL", "DELINS")),
        n_coding_variants=sum(1 for v in an.inside if top[v.id] in CODING), n_missense=sum(1 for v in an.inside if top[v.id] == "missense_variant"),
        n_synonymous=sum(1 for v in an.inside if top[v.id] == "synonymous_variant"), n_high_impact=n_high,
        n_high_single_piece=n_high_single, n_partial_pieces=partial, flags=";".join(flags) or "-",
        fetch_ms=int((t1 - t0) * 1000), analysis_ms=int((time.perf_counter() - t1) * 1000), error="-")
    # Variant ids are numbered by position within the gene, so they do not depend on how much flank was fetched.
    # (The one-gene command numbers everything it fetched; (gene, chrom, start1, ref, alt) is the real key in both.)
    newid = {v.id: f"V{i + 1:04d}" for i, v in enumerate(sorted(an.inside, key=lambda v: (v.start0, v.ref, v.alt)))}
    for r in an.rows:
        r["id"] = newid[r["id"]]
    for r in an.effect_rows:
        r[0] = newid[r[0]]
    g = task.gene_id
    return GeneResult(
        g, summary,
        variants=["\t".join([g] + [str(r[c]) for c in VARIANT_COLUMNS]) for r in an.rows],
        effects=["\t".join([g] + [str(x) for x in r]) for r in an.effect_rows],
        haps=["\t".join([g] + [str(x) for x in r]) for r in an.hap_rows])


# ------------------------------------------------------------------------------------------------------- the run
_STATE: dict = {}


def _work(task: GeneTask) -> GeneResult:
    return process_gene(task, _STATE["provider"], _STATE["settings"])


def read_fasta_all(path: str) -> dict[str, str]:
    out: dict[str, list[str]] = {}
    name = None
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                w = line[1:].split()
                name = w[0] if w else ""
                out[name] = []
            elif name is not None:
                out[name].append(line.strip())
    return {k: "".join(v) for k, v in out.items()}


def run_genome(tasks: list[GeneTask], provider, settings: Settings, outdir: str, jobs: int = 1, chunksize: int = 8,
               progress: bool = True) -> dict:
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    files = {
        "genes": ("genes.tsv", GENE_COLUMNS),
        "variants": ("variants.tsv", ["gene"] + VARIANT_COLUMNS),
        "effects": ("effects.tsv", ["gene"] + EFFECT_COLUMNS),
        "haps": ("haplotypes.tsv", ["gene"] + HAPLOTYPE_COLUMNS),
    }
    fh = {k: open(out / name, "w") for k, (name, cols) in files.items()}
    for k, (_, cols) in files.items():
        fh[k].write("\t".join(cols) + "\n")
    _STATE.update(provider=provider, settings=settings)
    flag_count: Counter = Counter()
    totals: Counter = Counter()
    t0 = time.perf_counter()
    done = 0
    try:
        if jobs <= 1:
            results = map(_work, tasks)
            pool = None
        else:
            pool = mp.get_context("fork").Pool(jobs)
            results = pool.imap(_work, tasks, chunksize=chunksize)
        for res in results:
            fh["genes"].write("\t".join(str(res.summary[c]) for c in GENE_COLUMNS) + "\n")
            for k, lines in (("variants", res.variants), ("effects", res.effects), ("haps", res.haps)):
                for ln in lines:
                    fh[k].write(ln + "\n")
            s = res.summary
            for f in str(s["flags"]).split(";"):
                if f != "-":
                    flag_count[f] += 1
            for k in ("n_variants", "n_snv", "n_indel", "n_coding_variants", "n_missense", "n_synonymous", "n_high_impact",
                      "n_high_single_piece"):
                totals[k] += int(s[k]) if str(s[k]).lstrip("-").isdigit() else 0
            totals["proteins_ok"] += int(s["proteins_ok"]) if str(s["proteins_ok"]).isdigit() else 0
            totals["proteins_problem"] += int(s["proteins_problem"]) if str(s["proteins_problem"]).isdigit() else 0
            done += 1
            if progress and done % 1000 == 0:
                print(f"  {done:,}/{len(tasks):,} genes  ({done / (time.perf_counter() - t0):.0f} genes/s)", file=sys.stderr)
        if pool:
            pool.close()
            pool.join()
    finally:
        for f in fh.values():
            f.close()
    secs = time.perf_counter() - t0
    return {"genes": done, "seconds": secs, "flags": flag_count, "totals": totals, "outdir": str(out)}


def format_summary(r: dict) -> str:
    t = r["totals"]
    lines = [f"Genes     {r['genes']:,} in {r['seconds']:.1f} s  ({r['genes'] / max(r['seconds'], 1e-9):.0f} genes/s)",
             f"Variants  {t['n_variants']:,}  (SNV {t['n_snv']:,}, indel {t['n_indel']:,});  coding {t['n_coding_variants']:,}: "
             f"missense {t['n_missense']:,}, synonymous {t['n_synonymous']:,};  high impact {t['n_high_impact']:,} "
             f"(of which carried by a single piece: {t['n_high_single_piece']:,})",
             f"Proteins  {t['proteins_ok']:,} transcripts translate cleanly, {t['proteins_problem']:,} have a problem",
             "Flags     " + ("  ".join(f"{k} {v:,}" for k, v in r["flags"].most_common()) or "none"),
             f"Files     {r['outdir']}/genes.tsv  variants.tsv  effects.tsv  haplotypes.tsv"]
    return "\n".join(lines)
