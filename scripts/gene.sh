#!/usr/bin/env bash
# Author: Kristina Gagalova
# Date: 2026-12-01
# Analyse rice genes in seconds, using a gfaidx index of the graph.
#   bash scripts/gene.sh LOC_Os01g01130 [LOC_Os01g01050 ...]
# Settings (environment variables, all prefixed GENE_ so they cannot collide with other scripts):
#   GENE_IDX GENE_GFF GENE_FA GENE_SAMPLE GENE_PAD GENE_OUT GENE_GAP     (gfaidx must be on PATH)
# GENE_GAP is passed to gfaidx --haplotype_gap. Without it gfaidx can take a very broad stretch of a haplotype
# (63 times the reference length was seen on two rice genes); 10kb fixed those. Set GENE_GAP=none to turn it off.
set -euo pipefail
IDX=${GENE_IDX:-data/indexed/rice.indexed.gfa.gz}; GFF=${GENE_GFF:-data/raw/rice/nb_allFeatures.gff3}
FA=${GENE_FA:-data/raw/rice/IRGSP_nipponbare.fasta}; SAMPLE=${GENE_SAMPLE:-IRGSP}; PAD=${GENE_PAD:-1000}
OUT=${GENE_OUT:-results/genes}; GAP=${GENE_GAP:-10kb}
command -v gfaidx >/dev/null || { echo "gfaidx not found on PATH (see docs/GFAIDX.md)" >&2; exit 1; }
[ -f "$IDX" ] || { echo "index not found: $IDX" >&2; exit 1; }
mkdir -p "$OUT"
for g in "$@"; do
  chr=""; s=""; e=""
  read -r chr s e _ < <(awk -F'\t' -v g="$g" '$3=="gene" && $9 ~ ("ID=" g "(;|$)") {print $1, $4, $5, $7; exit}' "$GFF") || true
  [ -n "$chr" ] || { echo "gene $g not found in $GFF" >&2; continue; }
  s0=$(( s - 1 - PAD )); [ "$s0" -lt 0 ] && s0=0; e0=$(( e + PAD ))
  gap=(); [ "$GAP" != "none" ] && gap=(--haplotype_gap "$GAP")
  t0=$(date +%s%N)
  gfaidx get_region "$IDX" "$chr:$s0-$e0" "$OUT/$g.gfa" --reference "$SAMPLE" --mode all --with_coords "${gap[@]}" > "$OUT/$g.gfaidx.log" 2>&1 \
    || { echo "gfaidx failed for $g, see $OUT/$g.gfaidx.log" >&2; continue; }
  ms=$(( ($(date +%s%N) - t0) / 1000000 ))
  args=(variants "$OUT/$g.gfa" "$GFF" --feature "$g" --ref-sample "$SAMPLE" --flank $(( PAD / 2 )) --out "$OUT/$g.variants.tsv"
        --effects "$OUT/$g.effects.tsv" --haplotypes "$OUT/$g.haplotypes.tsv" --show 40 --quiet)
  [ -f "$FA" ] && args+=(--ref-fasta "$FA")
  echo "######## $g  ($chr:$s-$e)  fetched from the index in ${ms} ms"
  python -m panannograph "${args[@]}"
done
