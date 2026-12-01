#!/usr/bin/env bash
# Author: Kristina Gagalova
# Date: 2026-12-01
# Apply checkpoint CP-11 (genome-wide command on a gfaidx index) to an existing PanAnnoGraph clone. Needs cp-9 first.
# On the rice VM it also re-runs 10 genes whose results we already trust and refuses to tag if any number differs.
set -euo pipefail
cd "$(dirname "$0")/.."
git rev-parse -q --verify refs/tags/cp-9 >/dev/null || { echo "cp-9 tag not found: finish the cp-9 step first." >&2; exit 1; }
chmod +x scripts/*.sh
PAG_REF_SAMPLE="${PAG_REF_SAMPLE:-IRGSP}"
PAG_GFF="${PAG_GFF:-data/raw/rice/nb_allFeatures.gff3}"
PAG_INDEX="${PAG_INDEX:-data/indexed/rice.indexed.gfa.gz}"
PAG_REF_FASTA="${PAG_REF_FASTA:-data/raw/rice/IRGSP_nipponbare.fasta}"
if [ -n "${GFAIDX_DIR:-}" ]; then export PATH="$GFAIDX_DIR:$PATH"; fi
mkdir -p results

echo "== 1. test suite (the gfaidx tests run only if gfaidx is on PATH: $(command -v gfaidx || echo 'not found, they will be skipped'))"
python -m pytest -q 2>&1 | tail -6

echo; echo "== 2. the genome command on 10 rice genes whose numbers we already trust"
if [ -f "$PAG_INDEX" ] && [ -f "$PAG_GFF" ] && command -v gfaidx >/dev/null; then
  EXPECT="${PAG_EXPECT_FILE:-results/cp11_expect.tsv}"
  if [ -z "${PAG_EXPECT_FILE:-}" ]; then   # gene, variants inside the gene, transcripts that translate cleanly (from the CP-8/CP-9 and the 8-gene runs)
    printf '%s\t%s\t%s\n' LOC_Os01g01050 29 2 LOC_Os01g01130 24 1 LOC_Os02g03170 12 1 LOC_Os02g02870 18 1 LOC_Os05g02920 27 1 \
      LOC_Os05g03030 8 1 LOC_Os08g03280 23 1 LOC_Os08g02880 2 1 LOC_Os11g03130 12 1 LOC_Os11g03020 13 1 > "$EXPECT"
  fi
  cut -f1 "$EXPECT" > results/cp11_genes.txt
  args=(genome "$PAG_GFF" --index "$PAG_INDEX" --ref-sample "$PAG_REF_SAMPLE" --genes results/cp11_genes.txt --outdir results/cp11_check --jobs 8 --quiet)
  [ -f "$PAG_REF_FASTA" ] && args+=(--ref-fasta "$PAG_REF_FASTA")
  python -m panannograph "${args[@]}" | sed 's/^/  /'
  echo
  awk -F'\t' 'NR==FNR {nv[$1]=$2; po[$1]=$3; next}
       FNR>1 && ($1 in nv) {ok = ($15==nv[$1] && $8==po[$1]); seen[$1]=1; if (!ok) bad++
         printf "  %-16s variants %3s (expected %3s)  proteins ok %s (expected %s)  flags %-26s %s\n", $1,$15,nv[$1],$8,po[$1],$24, ok ? "ok" : "MISMATCH"}
       END {for (g in nv) if (!(g in seen)) {print "  MISSING from genes.tsv: " g; bad++}; exit bad > 0}' "$EXPECT" results/cp11_check/genes.tsv \
    || { echo "A number differs from what we verified earlier: not tagging cp-11. Send me results/cp11_check/genes.tsv" >&2; exit 1; }
else
  echo "  (no gfaidx index at $PAG_INDEX, or gfaidx not on PATH: skipped. See docs/GFAIDX.md to install and index.)"
fi

grep -q "(CP-11)" docs/PROGRESS.md || cat >> docs/PROGRESS.md <<'EOT'

### 2026-12-01 (CP-11)
- New: `gfaidx` as the way to fetch a gene's piece (docs/GFAIDX.md; index of the 4.4 GB rice graph built in 8 min 29 s; one fetch about 65 ms);
  `analysis.py` (the per-gene analysis shared by `variants` and `genome`); `genome.py` and the `genome` command; `scripts/gene.sh`;
  `docs/READING_GENOME.md`.
- Found by checking an independent tool against ours: gfaidx's default piece selection took 63 to 64 times too long a stretch of one haplotype on
  two rice genes; `--haplotype_gap 10kb` fixes it and is now the default. With it, eight rice genes gave the same variants and the same number of
  segments as our own extraction.
- Stress test: seven random chromosomes (280 genes, both strands, sparse and dense indels): region-by-region through gfaidx equals analysing the
  whole chromosome (tests/test_genome_stress.py). One and several workers give identical files.
- A script of mine read generic environment variables (OUT, IDX) and wrote to the wrong directory when the shell still had them from an earlier
  block; settings are now `GENE_*`.
- Quality record per gene (`genes.tsv`) with flags: reference_only, broad_piece, large_piece, ref_mismatch, protein_problem, ...
- Next: run it on all 55,986 genes, read the flag counts, then decide the filters for single-piece frameshifts; CP-10 (visual page) is still open.
EOT

grep -q "D-026" docs/DECISIONS.md || cat >> docs/DECISIONS.md <<'EOT'

## D-026: Genes are fetched from a gfaidx index, not cut by our own pass over the graph
- Date: 2026-12-01
- Status: Accepted
- Decision: `gfaidx get_region` supplies each gene's piece (MIT licence, static Linux binary). Our own `subset` stays for making small test pieces.
- Reason: 66 ms per gene against 3 min 52 s; 1,999 genes in 2.2 s on 32 cores; an independent tool agreed with our own extraction on 8 rice genes, on the
  toy graph and on random chromosomes. Cost: an 8.5 minute, 2.5 GB index, once.

## D-027: gfaidx runs with `--haplotype_gap 10kb`
- Date: 2026-12-01
- Status: Accepted
- Decision: the default is 10kb (`--gap`); `none` turns it off. Every gene gets a `span_ratio` and a `broad_piece` flag above 2.
- Reason: without it two rice genes had a haplotype stretch 63 to 64 times the reference (424 kb for a 6.7 kb locus). With it the ratio was 1.0.
  One gene (LOC_Os04g16200) stays at 2.8 with the option, probably a real 16 kb insertion; the flag exists to surface such cases.

## D-028: The genome-wide run is gene by gene, in parallel, not one streaming pass
- Date: 2026-12-01
- Status: Accepted (supersedes the streaming plan of D-018; D-018's reason still holds and is met by indexing the graph once)
- Decision: read the annotation once, then fetch and analyse each gene in a worker process; results are written in annotation order, so the files do
  not depend on the number of workers. A gene that fails is recorded and skipped.
- Reason: simpler, restartable, and the same code as the one-gene path. Measured: the fetch is not the bottleneck.

## D-029: Missing evidence is flagged, not reported as "no variants"
- Date: 2026-12-01
- Status: Accepted
- Decision: a gene with no haplotype besides the reference (ChrSy, ChrUn) is `reference_only`; a transposon-like gene with no exons is
  `no_transcript_model`; variants carried by a single piece are counted separately for high-impact classes.
- Reason: zero variants must not be read as conservation when nothing was compared; single-piece frameshifts are the likeliest assembly errors.
EOT

git add -A
big=$(git diff --cached --name-only --diff-filter=AM -z | xargs -0 -r ls -l 2>/dev/null | awk '$5>1000000 {print $9" ("$5" bytes)"}')
[ -z "$big" ] || { echo "Refusing: staged files over 1 MB:"; echo "$big"; exit 1; }
if git diff --cached --quiet; then echo "Nothing new to commit."; else git commit -q -m "Checkpoint cp-11: genome-wide command on a gfaidx index, with per-gene quality flags"; fi
git rev-parse -q --verify refs/tags/cp-11 >/dev/null || git tag -a cp-11 -m "Genome-wide run"
echo; echo "tag cp-11 ok. Publish with: git push --follow-tags"
