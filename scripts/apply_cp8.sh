#!/usr/bin/env bash
# Author: Kristina Gagalova
# Date: 2026-12-01
# Apply checkpoint CP-8 (variants from the graph) to an existing PanAnnoGraph clone. Needs cp-6 first.
set -euo pipefail
cd "$(dirname "$0")/.."
git rev-parse -q --verify refs/tags/cp-6 >/dev/null || { echo "Apply cp5_patch.zip first (tag cp-6 not found)." >&2; exit 1; }
chmod +x scripts/*.sh
PAG_REF_SAMPLE="${PAG_REF_SAMPLE:-IRGSP}"
PAG_REF_FASTA="${PAG_REF_FASTA:-data/raw/rice/IRGSP_nipponbare.fasta}"
MINI=tests/fixtures/rice_mini
mkdir -p results

echo "== 1. test suite"
python -m pytest -q 2>&1 | tail -4

echo; echo "== 2. variants on the real rice pieces (output saved in results/, send me those files)"
found=0
if [ -d "$MINI" ]; then
  for d in "$MINI"/*/; do
    g=$(basename "$d"); found=1
    args=(variants "$d/mini.gfa" "$d/mini.gff3" --feature "$g" --ref-sample "$PAG_REF_SAMPLE" --flank 500
          --out "results/variants_$g.tsv" --genotypes "results/genotypes_$g.tsv" --show 60 --quiet)
    [ -f "$PAG_REF_FASTA" ] && args+=(--ref-fasta "$PAG_REF_FASTA")
    if python -m panannograph "${args[@]}" > "results/variants_$g.txt" 2>&1; then
      echo "  ok  $g: $(grep -m1 '^Variants' results/variants_$g.txt)"
      grep -m1 'AzucenaRS1' "results/variants_$g.txt" | sed 's/^/        /' || true
    else
      echo "  FAILED $g -- see results/variants_$g.txt"; exit 1
    fi
  done
fi
[ "$found" = 1 ] || echo "  (no $MINI yet; skipped)"

grep -q "(CP-8)" docs/PROGRESS.md || cat >> docs/PROGRESS.md <<'EOT'

### 2026-11-30 (CP-8)
- New: `variants` command (`variants.py`, `models.py`), `docs/READING_VARIANTS.md`, test helpers (`graphbuilder.py`).
- Toy truth table reproduced exactly (15 variants). Random graphs: every haplotype rebuilt exactly from its called variants
  (about 80,000 haplotypes over 23,000 graphs). 389 tests.
- Bugs found by the random tests and fixed: a left-aligned insertion could slide across a base changed by the same haplotype;
  two insertions could land on one coordinate and lose their order. Both now fall back to a safe alignment (about 2 % of haplotypes
  in dense random graphs; noted in the output).
- Real pieces: output in `results/variants_<gene>.txt`; the paper's Azucena +8 bp over `LOC_Os01g01050` is the check.
- Next: CP-9, the consequence classifier (synonymous / missense / stop / frameshift), per isoform and haplotype-aware.
EOT

grep -q "D-019" docs/DECISIONS.md || cat >> docs/DECISIONS.md <<'EOT'

## D-019: Variants come from anchors and bubbles, normalised against the reference only
- Date: 2026-11-30
- Status: Accepted
- Decision: Anchors are oriented segments unique in both walks; keep the longest same-order run; each stretch between anchors is a
  bubble; equal-length bubbles are split at matching bases; other bubbles are trimmed and indels left-aligned on the reference.
- Reason: the same event then has the same coordinates in every haplotype, so carriers merge. Verified on random graphs.

## D-020: Fallback alignment when left-aligning would cross a neighbour
- Date: 2026-11-30
- Status: Accepted
- Decision: If a left-aligned indel would start before the end of an earlier variant of the same haplotype, or land on the same
  coordinate as an earlier insertion, use a local alignment for that haplotype and record a note.
- Reason: found by random testing (insertions sliding over a changed base, and same-point insertions losing their order).
  The result is always correct for that haplotype; only the representation can differ between haplotypes.

## D-021: Location is derived from exons and CDS, per transcript
- Date: 2026-11-30
- Status: Accepted
- Decision: UTR = exon minus CDS (5' or 3' by strand); intron = gap between exons; when isoforms disagree the table shows
  `transcript:class` for each. UTR features in the file are not trusted (only about two thirds of transcripts have them).
- Reason: rice annotation facts in `docs/DATA_SOURCES.md`; checked base by base against the toy's explicit UTR features.
EOT

# commit and tag (refuse to add anything over 1 MB)
git add -A
big=$(git diff --cached --name-only --diff-filter=AM -z | xargs -0 -r ls -l 2>/dev/null | awk '$5>1000000 {print $9" ("$5" bytes)"}')
[ -z "$big" ] || { echo "Refusing: staged files over 1 MB:"; echo "$big"; exit 1; }
if git diff --cached --quiet; then echo "Nothing new to commit."; else git commit -q -m "Checkpoint cp-8: variants from the graph (bubbles, normalisation, gene-model location)"; fi
git rev-parse -q --verify refs/tags/cp-8 >/dev/null || git tag -a cp-8 -m "Variants from the graph"
echo; echo "tag cp-8 ok. Publish with: git push --follow-tags"
