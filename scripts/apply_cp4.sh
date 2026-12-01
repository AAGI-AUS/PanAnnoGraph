#!/usr/bin/env bash
# Author: Kristina Gagalova
# Date: 2026-11-30
# Apply checkpoint CP-4 to an existing PanAnnoGraph clone (needs cp-2 applied first).
set -euo pipefail
cd "$(dirname "$0")/.."
git rev-parse -q --verify refs/tags/cp-2 >/dev/null || { echo "Apply cp2_patch.zip first (tag cp-2 not found)." >&2; exit 1; }
chmod +x scripts/*.sh scripts/make_toy_fixture.py data/download_data.py

grep -q "(CP-4)" docs/PROGRESS.md || cat >> docs/PROGRESS.md <<'EOT'

### 2026-11-30 (CP-4)
- `data/download_data.py --list` ran on the real server: 24 files, 19.8 GiB. Profiles rewritten to the real names;
  E. coli and human data are NOT used (plants only). `rice` profile is about 4.5 GiB.
- Parser prototype in `src/panannograph/`: `gfa.py`, `coords.py`, `gff3.py`, `region.py`, `fasta.py`, `cli.py`.
  Commands: `inspect`, `overlap`, `subset` (see `docs/PARSER_NOTES.md`). 49 tests pass in the sandbox.
- `subset` cuts a small plant test set out of the real rice graph, because the dataset has no small plant graph.
- Found and fixed by tests: `inspect --gff` returned exit code 0 even when GFF3 seqids were missing from the walks.
- Next: CP-3 (you): `df -h`, download `--profile rice`. Then CP-5: `inspect` on the real graph.
EOT

grep -q "D-012" docs/DECISIONS.md || cat >> docs/DECISIONS.md <<'EOT'

## D-012: Plants only for test data
- Date: 2026-11-30
- Status: Accepted
- Decision: No bacterial or human data. Real tests use rice; the toy set imitates a plant gene (introns, UTRs, both strands).
- Reason: The goal is plant gene models; bacterial genes have no introns, so they would not exercise the exon logic.

## D-013: The plant test set is cut from the rice graph with `subset`
- Date: 2026-11-30
- Status: Accepted
- Decision: Download the 4.1 GiB graph once, cut a few genes (+/- 1 kb) into `tests/fixtures/rice_mini/`, commit those.
- Reason: No small plant graph exists in the dataset; committed pieces keep tests fast and independent of the big file.

## D-014: Sequence-name matching never guesses
- Date: 2026-11-30
- Status: Accepted
- Decision: Exact match first; otherwise a normalised match (`Chr01` = `chr1`) only if it is unique, and it is reported.
  Ambiguous or missing names are an error that `inspect --gff` shows up front.
- Reason: Silent name mismatches produce empty results that look like biology.

## D-015: `subset` takes the densest cluster of hits as a haplotype's piece
- Date: 2026-11-30
- Status: Accepted (prototype)
- Decision: Locate a haplotype's piece as the first-to-last hit of the densest cluster on the reference region's segments;
  warn when a walk hits in several far-apart places.
- Reason: Simple and checkable; duplications and rearrangements need review rather than a silent choice.
EOT

grep -q "Verified file list" docs/DATA_SOURCES.md || cat >> docs/DATA_SOURCES.md <<'EOT'

## Verified file list (`--list` on dataverse.ird.fr, 2026-11-30; 24 files, 19.8 GiB)

Rice files (the ones we use):

| File | Bytes | md5 starts | Use |
|---|---|---|---|
| `rice/RiceGraph_MGC.gfa` | 4,382,078,794 | 17cccb331973 | main graph (dataset text says the `_paths` file was made from it by converting walks to paths) |
| `rice/RiceGraph_MGC_paths.gfa` | 4,580,346,040 | f541072bfc36 | same graph with P lines |
| `rice/RiceGraph_MGC_refOs127652RS1.gfa` | 4,974,545,869 | e58d668a5ea6 | graph built on a different reference (not used yet) |
| `rice/annotation_files/nb_allFeatures.gff3` | 81,498,659 | 4a8e0be436e7 | annotation we overlay |
| `rice/IRGSP_nipponbare.fasta` | 381,348,023 | e923ca38bac7 | Nipponbare genome: checks graph coordinates |
| `rice/IRGSP_nipponbare.genome` | 539 | 562caffe1163 | chromosome sizes |
| `rice/AzucenaRS1.fna` | 386,343,438 | d621f8e18ef4 | Azucena genome (validation of transferred genes) |
| `rice/refpath_odgi`, `rice/refpath_vg` | 663, 687 | 52f6a241090f, f46438fd1982 | small; probably show the reference path name used |
| `rice/annotation_files/nb_allFeatures.fa`, `..._renamed_filter.bed`, `..._renamepath_annotate.gff3` | 656,970,790; 96,957,045; 96,957,063 | | GrAnnoT intermediates, not needed |
| `ReadMe.txt`, `readme_data.txt` | 488; 5,534 | | dataset notes (read them: they may name the samples) |

Other files in the dataset (`ecoli/`, `human/`) are not used: plants only.

Still UNVERIFIED: whether `RiceGraph_MGC.gfa` has W lines, the sample names, and the sequence names in both graph and GFF3.
`grannot_analysis_command_lines.txt` is not in this dataset (it belongs to the results dataset doi:10.23708/RRSKRA).
EOT

bash scripts/checkpoint.sh cp-4 "Parser prototype (inspect / overlap / subset), plants-only data policy"
