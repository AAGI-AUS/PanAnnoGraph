#!/usr/bin/env bash
# Author: Kristina Gagalova
# Date: 2026-12-01
# Test the pipeline on real rice genes: one pass over the big graph cuts a piece for every chosen gene,
# then each piece gets the full variant + protein analysis. Prints a one-line summary per gene.
#   bash scripts/rice_test.sh                       (default: the 100th gene on each strand of Chr2, Chr5, Chr8, Chr11)
#   RICETEST_CHRS="Chr1 Chr3" RICETEST_NTH=300 bash scripts/rice_test.sh
# Settings are the RICETEST_* environment variables below; the defaults are relative to the repository root.
set -euo pipefail
GFA=${RICETEST_GFA:-data/raw/rice/RiceGraph_MGC.gfa}; GFF=${RICETEST_GFF:-data/raw/rice/nb_allFeatures.gff3}
FA=${RICETEST_FASTA:-data/raw/rice/IRGSP_nipponbare.fasta}; SAMPLE=${RICETEST_SAMPLE:-IRGSP}
CHRS=${RICETEST_CHRS:-"Chr2 Chr5 Chr8 Chr11"}; NTH=${RICETEST_NTH:-100}; OUT=${RICETEST_OUT:-results/rice_test}
rm -rf "$OUT"; mkdir -p "$OUT"

# 1. choose the genes: the NTH gene on each strand of each chromosome (away from the chromosome ends)
for c in $CHRS; do for s in + -; do
  awk -F'\t' -v c="$c" -v s="$s" -v n="$NTH" '$1==c && $3=="gene" && $7==s {k++; if (k==n) {match($9,/ID=[^;]+/); print substr($9,RSTART+3,RLENGTH-3); exit}}' "$GFF"
done; done > "$OUT/genes.txt"
echo "genes chosen: $(tr '\n' ' ' < "$OUT/genes.txt")"

# 2. ONE pass over the graph cuts a small piece for every gene
args=(); while read -r g; do args+=(--feature "$g"); done < "$OUT/genes.txt"
( time python -m panannograph subset "$GFA" "$GFF" --ref-sample "$SAMPLE" "${args[@]}" --flank 1000 --outdir "$OUT/pieces" --quiet ) > "$OUT/subset.log" 2>&1
grep -E "^real" "$OUT/subset.log" | sed 's/^/subset: /'

# 3. classify every piece (seconds each)
while read -r g; do
  d="$OUT/pieces/$g"
  python -m panannograph variants "$d/mini.gfa" "$d/mini.gff3" --feature "$g" --ref-sample "$SAMPLE" --flank 500 --ref-fasta "$FA" \
     --out "$d/variants.tsv" --effects "$d/effects.tsv" --haplotypes "$d/haplotypes.tsv" --show 0 --quiet > "$d/variants.txt" 2>&1 || echo "FAILED: $g (see $d/variants.txt)"
done < "$OUT/genes.txt"

# 4. one line per gene
echo
printf "%-16s %-6s %-3s %-3s %-9s %-9s %-4s %s\n" gene chrom str tx proteins fasta vars "coding effects (per variant)"
while read -r g; do
  f="$OUT/pieces/$g/variants.txt"; [ -s "$f" ] || { printf "%-16s no output\n" "$g"; continue; }
  read -r chrom strand < <(awk '/^Feature/{split($4,a,":"); print a[1], $6; exit}' "$f")
  ntx=$(grep -o '[0-9]* transcript(s)' "$f" | head -1 | cut -d' ' -f1)
  ok=$(grep -c 'ok: starts with M' "$f" || true); bad=$(grep -c 'PROBLEM:' "$f" || true)
  fa=$(grep -q '== FASTA' "$f" && echo "== FASTA" || echo "NOT MATCHED")
  nv=$(grep -m1 '^Variants' "$f" | awk '{print $2}')
  eff=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)c[$i]=i;next} $c["codon_pos"]!="-"{n[$c["consequence"]]++} END{for(k in n) printf "%s %d  ", k, n[k]}' "$OUT/pieces/$g/effects.tsv")
  printf "%-16s %-6s %-3s %-3s %-9s %-9s %-4s %s\n" "$g" "$chrom" "$strand" "${ntx:-?}" "$ok ok/$bad bad" "$fa" "${nv:-0}" "${eff:-none}"
done < "$OUT/genes.txt"

# 5. totals over all genes
echo
echo "reference proteins over all transcripts: $(cat $OUT/pieces/*/variants.txt | grep -c 'ok: starts with M') ok, $(cat $OUT/pieces/*/variants.txt | grep -c 'PROBLEM:') with a problem"
cat $OUT/pieces/*/variants.txt | grep 'PROBLEM' | head -5 || true
echo "consequences, all transcripts of all genes:"
cat "$OUT"/pieces/*/effects.tsv | awk -F'\t' '$1!="id"{n[$9]++} END{for(k in n) printf "  %-28s %d\n", k, n[k]}' | sort -k2 -n -r
echo "full output per gene: $OUT/pieces/<gene>/variants.txt (and effects.tsv, haplotypes.tsv)"
