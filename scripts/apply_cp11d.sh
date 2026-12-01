#!/usr/bin/env bash
# Author: Kristina Gagalova
# Date: 2026-12-01
# Commit the sample-quality scripts and the evidence note (no new tag: this documents the CP-11 result).
set -euo pipefail
cd "$(dirname "$0")/.."
chmod +x scripts/*.sh scripts/*.py
python -m pytest -q 2>&1 | tail -3
grep -q "D-030" docs/DECISIONS.md || cat >> docs/DECISIONS.md <<'EOT'

## D-030: High-impact variants are labelled by confidence, not removed
- Date: 2026-12-01
- Status: Accepted
- Decision: tier `high` = carried by two or more samples; `low` = private to one sample that has an excess of private indels per private SNV (for
  indels) or of private SNVs (any variant), judged against the cohort median; `medium` = other private variants. See docs/CONFIDENCE.md.
- Reason: 72% of high-impact variants are carried by one piece (37.5% of all variants), 68% of them come from three of twelve samples, and the
  indel-to-SNV balance of private variants differs 12-fold between samples. Homopolymer context and clustering did not explain it, so the rule is
  built on sharing and on per-sample measures. The graph cannot show whether those variants are errors; reads would.
EOT
git add -A
big=$(git diff --cached --name-only --diff-filter=AM -z | xargs -0 -r ls -l 2>/dev/null | awk '$5>1000000 {print $9" ("$5" bytes)"}')
[ -z "$big" ] || { echo "Refusing: staged files over 1 MB:"; echo "$big"; exit 1; }
if git diff --cached --quiet; then echo "Nothing new to commit."; else git commit -q -m "Sample-quality scripts and confidence tiers for high-impact variants (D-030)"; fi
echo "committed. Publish with: git push"
