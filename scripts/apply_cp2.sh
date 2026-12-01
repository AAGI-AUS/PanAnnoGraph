#!/usr/bin/env bash
# Author: Kristina Gagalova
# Date: 2026-11-30
# Apply checkpoint CP-2 to an existing PanAnnoGraph clone (needs cp-1 applied first).
set -euo pipefail
cd "$(dirname "$0")/.."
git rev-parse -q --verify refs/tags/cp-1 >/dev/null || { echo "Apply cp1_patch.zip first (tag cp-1 not found)." >&2; exit 1; }
chmod +x scripts/*.sh scripts/make_toy_fixture.py data/download_data.py

# let the toy fixture through the data ignore rules
grep -q "tests/fixtures" .gitignore || cat >> .gitignore <<'EOT'

# Toy test fixtures are small and committed on purpose
!tests/fixtures/
!tests/fixtures/**
EOT

grep -q "(CP-2)" docs/PROGRESS.md || cat >> docs/PROGRESS.md <<'EOT'

### 2026-11-30 (CP-2)
- Added `data/download_data.py` (stdlib; list / profiles / resume / checksum / disk guard / manifest) and
  `data/README.md`. Tested against a mock Dataverse server (12 tests). NOT yet run on dataverse.ird.fr.
- Added the toy test set `tests/fixtures/toy/` (GFA 1.1 + GFF3 + `expected_variants.tsv`, 15 hand-labelled
  variants, 6 haplotypes incl. a reverse-stored one) and `scripts/make_toy_fixture.py`.
- Studied GrAnnoT docs: decided to write our own parser; GrAnnoT is GPLv3, so we do not copy its code.
- Next: CP-3, you run the VM steps in `docs/CHECKPOINTS.md`.
EOT

grep -q "D-009" docs/DECISIONS.md || cat >> docs/DECISIONS.md <<'EOT'

## D-009: Toy test set with hand-labelled truth comes before real data
- Date: 2026-11-30
- Status: Accepted
- Decision: Develop the parser and classifier against `tests/fixtures/toy/`, whose expected consequences are
  written by hand (and checked in the generator against an independent translation). Real rice data comes second.
- Reason: The real graph is large and its names are not yet verified; a small truth table lets us find our own bugs.

## D-010: We write our own parser, mirroring GrAnnoT's conventions
- Date: 2026-11-30
- Status: Accepted
- Decision: Sample = `W` field 2; explicit haplotype handling; cache of node start/stop per walk.
- Reason: Comparable outputs without copying GPL code. Supersedes the "reuse the parser" idea in D-006.

## D-007 update
- GrAnnoT's paper states GPLv3 (final article and preprints); the README "MIT" line looks stale. Treat as GPLv3.

## D-011: Download script design
- Date: 2026-11-30
- Status: Accepted
- Decision: Standard library only, lists before downloading, resumable, checksum-verified, `MANIFEST.tsv`,
  files saved flat unless `--keep-dirs`, `--yes` required above 1 GiB.
- Open: Dataverse JSON layout not yet confirmed against the live server.
EOT

grep -q "download_data.py" docs/DATA_SOURCES.md || cat >> docs/DATA_SOURCES.md <<'EOT'

## Downloading (CP-2)

Use `data/download_data.py` (see `data/README.md`). Always run `--list` first and compare with the names above.
After a download, paste the contents of `data/raw/rice/MANIFEST.tsv` into the table in "How to download".
Also unverified: names and locations of GrAnnoT's published outputs in doi:10.23708/RRSKRA.
EOT

bash scripts/checkpoint.sh cp-2 "Toy test set, download script, tests"
