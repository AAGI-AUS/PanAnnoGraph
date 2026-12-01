#!/usr/bin/env bash
# Author: Kristina Gagalova
# Date: 2026-12-01
# Apply checkpoint CP-1 to an existing PanAnnoGraph clone. Safe to re-run.
set -euo pipefail
cd "$(dirname "$0")/.."
chmod +x scripts/checkpoint.sh

# CP-0 is the state before this patch (scaffold plus Python 3.10 fix)
git rev-parse -q --verify refs/tags/cp-0 >/dev/null || git tag -a cp-0 -m "Scaffold pushed to GitHub"

grep -q "docs/CHECKPOINTS.md" AGENTS.md || cat >> AGENTS.md <<'EOT'

## Checkpoints

- Read `docs/CHECKPOINTS.md` at the start of a session; it lists the plan and what is done.
- When a checkpoint's "Done when" condition is met, run `scripts/checkpoint.sh cp-N "message"`,
  update the status table in `docs/CHECKPOINTS.md`, then `git push --follow-tags`.
- GrAnnoT is an external tool. Do not copy its code here until the licence is confirmed
  (see `docs/GRANNOT_ASSESSMENT.md`).
EOT

grep -q "CP-1" docs/PROGRESS.md || cat >> docs/PROGRESS.md <<'EOT'

### 2026-11-30 (CP-1)
- Assessed GrAnnoT: use it as an external tool for annotation projection and cross-checking;
  we write our own parser, variant extraction and consequence classifier. Details in
  `docs/GRANNOT_ASSESSMENT.md`. Checkpoint plan is in `docs/CHECKPOINTS.md`.
- Dataset page lists `RiceGraph_MGC_paths.gfa` at 4,580,346,040 bytes (about 4.3 GiB), so the
  rice graph is large. Check disk and RAM on the VM before downloading (CP-2).
EOT

grep -q "D-006" docs/DECISIONS.md || cat >> docs/DECISIONS.md <<'EOT'

## D-006: GrAnnoT is an external tool, not a dependency we copy from
- Date: 2026-11-30
- Status: Accepted
- Decision: Run GrAnnoT as a separate program for annotation projection and cross-checks. Write our
  own S/W parser, bubble-based variant extraction and consequence classifier.
- Reason: GrAnnoT reports node-level variants, not synonymous/missense/stop classes, and has no
  documented library API. See `docs/GRANNOT_ASSESSMENT.md`.

## D-007: No GrAnnoT code copied until licence is confirmed
- Date: 2026-11-30
- Status: Accepted
- Reason: The paper says GPLv3; the README tail we read says MIT. Check `LICENSE` in the GrAnnoT repo.

## D-008: Take reference sequence from the graph
- Date: 2026-11-30
- Status: Proposed
- Decision: Build reference CDS sequences from the reference walk and `S` lines, so no separate
  Nipponbare FASTA is needed. Verify with the CDS translation sanity check in `docs/CHECKPOINTS.md`.
EOT

grep -q "4,580,346,040" docs/DATA_SOURCES.md || cat >> docs/DATA_SOURCES.md <<'EOT'

## File sizes (from the dataset page JSON, V6, 2025-10-29)

| File | Bytes | About |
|---|---|---|
| `RiceGraph_MGC_paths.gfa` | 4,580,346,040 | 4.3 GiB |
| `AzucenaRS1.fna` | 386,343,438 | 368 MiB |

Sizes of `RiceGraph_MGC.gfa` and the rest were not given. The dataset description says the
`_paths` file was made from `RiceGraph_MGC.gfa` by converting walks into paths, which suggests
`RiceGraph_MGC.gfa` has `W` lines. Still UNVERIFIED until we run `grep` on the real file.
The reference used to build the graph is Nipponbare (IRGSP-1.0).
EOT

bash scripts/checkpoint.sh cp-1 "GrAnnoT assessment and checkpoint plan"
