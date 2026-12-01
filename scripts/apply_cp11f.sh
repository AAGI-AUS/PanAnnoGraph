#!/usr/bin/env bash
# Author: Kristina Gagalova
# Date: 2026-12-01
# Commit tier rule with the reference-like label and the gene-by-sample table, and tag cp-12. Needs cp-11.
set -euo pipefail
cd "$(dirname "$0")/.."
git rev-parse -q --verify refs/tags/cp-11 >/dev/null || { echo "cp-11 tag not found." >&2; exit 1; }
chmod +x scripts/*.sh scripts/*.py
if [ -n "${GFAIDX_DIR:-}" ]; then export PATH="$GFAIDX_DIR:$PATH"; fi
python -m pytest -q 2>&1 | tail -3
grep -q "D-032" docs/DECISIONS.md || cat >> docs/DECISIONS.md <<'EOT'

## D-032: Reference-like variants are labelled; the gene-by-sample table is the end product
- Date: 2026-12-01
- Status: Accepted
- Decision: a shared variant carried by all but one of the other samples is `reference_like`; `gene_lof_matrix.tsv` shows, per gene and sample, the best evidence
  (H shared, R reference-like only, M private ordinary, L private in an indel_excess sample).
- Reason: 2,204 of the 44,802 shared high-impact variants (4.9%) are carried by 11 or 12 of the 12 samples; they say the reference differs, not that the other
  accessions lost a function. A per-gene, per-sample table with its evidence level is what an analysis needs.
EOT
grep -q "cp-12" docs/CHECKPOINTS.md || echo "| 2026-12-01 | cp-12 | Confidence tiers v2, reference-like label, gene-by-sample table (D-030, D-031, D-032) |" >> docs/CHECKPOINTS.md
git add -A
big=$(git diff --cached --name-only --diff-filter=AM -z | xargs -0 -r ls -l 2>/dev/null | awk '$5>1000000 {print $9" ("$5" bytes)"}')
[ -z "$big" ] || { echo "Refusing: staged files over 1 MB:"; echo "$big"; exit 1; }
if git diff --cached --quiet; then echo "Nothing new to commit."; else git commit -q -m "Checkpoint cp-12: confidence tiers v2, reference-like label, gene-by-sample table"; fi
git rev-parse -q --verify refs/tags/cp-12 >/dev/null || git tag -a cp-12 -m "Confidence tiers and gene-level table"
echo; echo "tag cp-12 ok. Publish with: git push --follow-tags"
