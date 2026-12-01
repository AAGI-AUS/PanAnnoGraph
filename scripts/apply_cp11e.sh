#!/usr/bin/env bash
# Author: Kristina Gagalova
# Date: 2026-12-01
# Commit tier rule version 2 and the updated evidence note (no new tag).
set -euo pipefail
cd "$(dirname "$0")/.."
chmod +x scripts/*.sh scripts/*.py
if [ -n "${GFAIDX_DIR:-}" ]; then export PATH="$GFAIDX_DIR:$PATH"; fi
python -m pytest -q 2>&1 | tail -3
grep -q "D-031" docs/DECISIONS.md || cat >> docs/DECISIONS.md <<'EOT'

## D-031: An excess of private SNVs no longer lowers a variant's tier
- Date: 2026-12-01
- Status: Accepted (revises D-030; `--strict` keeps the old rule)
- Decision: `low` = a private indel in a sample with an excess of private indels per private SNV. Every other private variant is `medium` and carries its
  sample's flags in `sample_flags`. High-impact variants carried by 11 or 12 of the 12 other samples are probably features of the reference.
- Reason: the shared set splits the samples into two clades (about 8 and 4); Os127652RS1 has four times the private SNVs but an ordinary indel balance and
  shares fewer of its clade's variants, which fits a distinct lineage and not a noisy assembly. Isolation inflates SNVs and indels together. The comparison
  that said private loss-of-function variants were twice as common as expected used the wrong baseline: with matched baselines the enrichment is 1.3 to 1.6
  times in every class, which selection can explain.
EOT
git add -A
big=$(git diff --cached --name-only --diff-filter=AM -z | xargs -0 -r ls -l 2>/dev/null | awk '$5>1000000 {print $9" ("$5" bytes)"}')
[ -z "$big" ] || { echo "Refusing: staged files over 1 MB:"; echo "$big"; exit 1; }
if git diff --cached --quiet; then echo "Nothing new to commit."; else git commit -q -m "Tier rule v2: an excess of private SNVs no longer lowers the tier (D-031)"; fi
echo "committed. Publish with: git push"
