#!/usr/bin/env bash
# Author: Kristina Gagalova
# Date: 2026-12-01
# Apply checkpoint CP-9 (protein consequences) to an existing PanAnnoGraph clone. Needs cp-8 first.
set -euo pipefail
cd "$(dirname "$0")/.."
git rev-parse -q --verify refs/tags/cp-8 >/dev/null || { echo "cp-8 tag not found: finish the cp-8 step first." >&2; exit 1; }
chmod +x scripts/*.sh
PAG_REF_SAMPLE="${PAG_REF_SAMPLE:-IRGSP}"
PAG_REF_FASTA="${PAG_REF_FASTA:-data/raw/rice/IRGSP_nipponbare.fasta}"
MINI=tests/fixtures/rice_mini
mkdir -p results

echo "== 1. test suite"
python -m pytest -q 2>&1 | tail -25

echo; echo "== 2. protein consequences on the real rice pieces (full output saved in results/, please send me those files)"
found=0; problem=0
if [ -d "$MINI" ]; then
  for d in "$MINI"/*/; do
    g=$(basename "$d"); found=1
    args=(variants "$d/mini.gfa" "$d/mini.gff3" --feature "$g" --ref-sample "$PAG_REF_SAMPLE" --flank 500
          --out "results/variants_$g.tsv" --effects "results/effects_$g.tsv" --haplotypes "results/haplotypes_$g.tsv"
          --genotypes "results/genotypes_$g.tsv" --show 80 --quiet)
    [ -f "$PAG_REF_FASTA" ] && args+=(--ref-fasta "$PAG_REF_FASTA")
    if ! python -m panannograph "${args[@]}" > "results/variants_$g.txt" 2>&1; then
      echo "  FAILED $g -- see results/variants_$g.txt"; exit 1
    fi
    echo "  $g"
    sed -n '/^Reference proteins/,/^Wrote/p' "results/variants_$g.txt" | grep -v '^Wrote' | sed 's/^/    /'
    grep -m1 '^Effect' "results/variants_$g.txt" | sed 's/^/    /'
    grep -q "PROBLEM" "results/variants_$g.txt" && problem=1
  done
fi
[ "$found" = 1 ] || echo "  (no $MINI yet; skipped)"
[ "$problem" = 0 ] || { echo "A reference protein is flagged PROBLEM: not tagging cp-9. Send me results/variants_*.txt" >&2; exit 1; }

grep -q "(CP-9)" docs/PROGRESS.md || cat >> docs/PROGRESS.md <<'EOT'

### 2026-12-01 (CP-9)
- New: `consequence.py` (classifier), splice terms and reading frame in `models.py`, `--effects` and `--haplotypes` outputs, consequence and
  protein columns, "Reference proteins" block, `docs/READING_CONSEQUENCES.md`.
- Truth table corrected: the 1 bp deletion was labelled `p.Gly6fs`; the first changed residue is 7, so `p.Phe7Serfs` (HGVS). The fixture generator now
  re-derives every protein label from plain translation, so no hand label can be wrong unnoticed.
- Tests: 15 toy truth variants; 3,600 random multi-exon genes on both strands against a naive rebuild; 3,000 random substitutions against a whole-frame
  classifier; splice sites on both strands; two separate variants in one codon (Lys: Gln + Asn alone, His together).
- Bugs found by the random tests and fixed: a crash when random sequence had an internal stop in frame; a hand-made Transcript had no position map.
- Real pieces: output in `results/`. Expected: proteins of 355 and 332 (LOC_Os01g01050) and 407 amino acids (LOC_Os01g01130), all `ok`.
- Next: CP-10, a visual page per gene (exons, segments, variants, one lane per haplotype).
EOT

grep -q "D-022" docs/DECISIONS.md || cat >> docs/DECISIONS.md <<'EOT'

## D-022: Frameshifts are named from the first changed amino acid; one truth label corrected
- Date: 2026-12-01
- Status: Accepted
- Decision: `p.Phe7Serfs`, not `p.Gly6fs`. The deleted base lies in codon 6 (GGA>GGT, still Gly); the first residue that changes is 7.
- Reason: HGVS names a frameshift from the first changed residue. The earlier hand label used the codon containing the deletion. The fixture
  generator now re-derives every protein label from plain translation.

## D-023: A variant is a haplotype of one; haplotypes are read together
- Date: 2026-12-01
- Status: Accepted
- Decision: One function classifies any set of variants on a transcript. Per-variant answers come from one-variant sets; per-haplotype answers
  from everything a piece carries. Isoforms are reported per transcript, combined as `tx:value;tx:value` only when they disagree.
- Reason: two non-adjacent changes in one codon can give a residue neither gives alone (AAA Lys: Gln + Asn alone, His together).

## D-024: Consequence terms and what is not distinguished
- Date: 2026-12-01
- Status: Accepted
- Decision: Sequence Ontology terms in the order of the Ensembl VEP ranking. Splice donor/acceptor = first/last 2 intron bases in the direction
  of transcription; splice region = 3 exon bases or intron bases 3-8. Upstream and downstream are not told apart from `intergenic_variant`.
  A stop_lost does not work out how far the protein extends. A variant crossing the CDS edge is `coding_sequence_variant` with protein `?`.
- Reason: keep every call checkable; say "not worked out" rather than guess.

## D-025: Bad annotations must not crash the classifier
- Date: 2026-12-01
- Status: Accepted
- Decision: A transcript whose reference CDS has no start, an internal stop or a length not divisible by 3 is flagged `PROBLEM` in the report and
  still classified; an edit after the first stop of the reference reading frame is `coding_sequence_variant`.
- Reason: found by random testing on sequence with stops in frame; real annotations contain pseudogenes.
EOT

git add -A
big=$(git diff --cached --name-only --diff-filter=AM -z | xargs -0 -r ls -l 2>/dev/null | awk '$5>1000000 {print $9" ("$5" bytes)"}')
[ -z "$big" ] || { echo "Refusing: staged files over 1 MB:"; echo "$big"; exit 1; }
if git diff --cached --quiet; then echo "Nothing new to commit."; else git commit -q -m "Checkpoint cp-9: protein consequences per transcript and per haplotype"; fi
git rev-parse -q --verify refs/tags/cp-9 >/dev/null || git tag -a cp-9 -m "Protein consequences"
echo; echo "tag cp-9 ok. Publish with: git push --follow-tags"
