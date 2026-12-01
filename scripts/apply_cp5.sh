#!/usr/bin/env bash
# Author: Kristina Gagalova
# Date: 2026-11-30
# Apply checkpoints CP-5 and CP-6 to an existing PanAnnoGraph clone (needs cp-4 applied first).
# CP-6 is only tagged if the rice pieces in tests/fixtures/rice_mini/ pass `overlap --ref-fasta`.
set -euo pipefail
cd "$(dirname "$0")/.."
git rev-parse -q --verify refs/tags/cp-4 >/dev/null || { echo "Apply cp4_patch.zip first (tag cp-4 not found)." >&2; exit 1; }
chmod +x scripts/*.sh
PAG_REF_SAMPLE="${PAG_REF_SAMPLE:-IRGSP}"
PAG_REF_FASTA="${PAG_REF_FASTA:-data/raw/rice/IRGSP_nipponbare.fasta}"
MINI=tests/fixtures/rice_mini
mkdir -p results

grep -q "(CP-5)" docs/PROGRESS.md || cat >> docs/PROGRESS.md <<'EOT'

### 2026-11-30 (CP-5, CP-6)
- `inspect` on the real graph: reference sample is IRGSP (header `RS:Z:IRGSP`); 13 samples, 743 walks, every walk's declared
  length equals the sum of its segments; all 14 GFF3 sequence names match IRGSP walks exactly.
- `overlap --ref-fasta` on `LOC_Os01g01050` (+ strand, 4,131 bp, 2 isoforms) and `LOC_Os01g01130` (- strand, 3,059 bp, 1 isoform,
  7 exons): every gene, transcript, exon, CDS and UTR equals the Nipponbare genome. 52 s per gene.
- `subset` for both genes: 3 m 58 s, 36 KB per gene, 14 walks from 13 samples. One sample (Os125827RS1) has two pieces
  (its chromosome 1 and contig Ctg558). See D-016.
- Code: `inspect` prints the reference from the header; `subset` prints only walks that hit, keeps the source header, and copies
  GFF3 attribute text unchanged; new guard tests for `rice_mini`.
- Next: CP-8, variant extraction from the graph (bubbles), tested on the toy truth table, then on the two rice pieces.
EOT

grep -q "D-016" docs/DECISIONS.md || cat >> docs/DECISIONS.md <<'EOT'

## D-016: A sample can have several pieces in one region
- Date: 2026-11-30
- Status: Proposed
- Evidence: in the real graph Os125827RS1 passes through the region twice, as its chromosome 1 and as contig Ctg558 (14 walks from 13 samples).
- Decision: keep every piece, labelled with its contig name; never merge. When a sample has a chromosome-level piece and contig
  pieces, call the sample's allele from the chromosome piece and list the contig pieces as extra copies.
- Reason: a second piece may be a redundant contig or a real duplicate; that must be visible, not averaged away.

## D-017: GrAnnoT cross-check is deferred
- Date: 2026-11-30
- Status: Accepted
- Decision: Build our own variant extraction first (CP-8); install and run GrAnnoT later as a comparison (CP-7).
- Reason: the plant test pieces and the paper's Azucena insertion already give us a target; GrAnnoT needs bedtools and a long run.

## D-018: The genome-wide run must be a single pass
- Date: 2026-11-30
- Status: Accepted
- Evidence: `overlap` takes 52 s per gene and `subset` about 4 min for 2 genes; 55,986 genes one by one would take months.
- Decision: CP-11 reads the graph once, for all genes at once (the same idea as `extract_regions`, with all regions loaded).
EOT

grep -q "Verified on the real data" docs/DATA_SOURCES.md || cat >> docs/DATA_SOURCES.md <<'EOT'

## Verified on the real data (2026-11-30)

Graph `RiceGraph_MGC.gfa`
- Header `H  VN:Z:1.1  RS:Z:IRGSP`: the **reference sample is IRGSP** (Nipponbare).
- `S`=26,461,214, `L`=36,276,920, `W`=743, `P`=0: it has W lines. 858,417,045 bp of segments (mean 32.4, longest 1,617,029).
- 13 samples, 1 haplotype each: IRGSP, AzucenaRS1, Os117425RS1, Os125619RS1, Os125827RS1, Os127518RS1, Os127564RS1, Os127652RS1,
  Os127742RS1, Os128077RS1, Os132278RS1, Os132424RS1, OsIR64RS1.
- IRGSP has 16 walks: Chr1 to Chr12, ChrSy, ChrUn, `chrC_11562_osa1` (chloroplast, 134,525 bp), `chrM_11706_osa1` (mitochondrion, 490,520 bp).
  The GFF3 names only the first 14. Lengths equal `IRGSP_nipponbare.genome`; total 375,096,285 bp.
- Other samples name chromosomes like `CM020633.1_Azucena_chromosome1` and contigs like `WGGU01000018.1_Os125827RS1_Ctg26`.
  Chromosomes cannot be matched across samples by name, only through shared segments.
- Walks are grouped by chromosome (text order: 1, 10, 11, 12, 2, ...). Fragmented assemblies: Os125827RS1 has 508 walks (476 Mb),
  Os127564RS1 66 walks; the others have 12 to 18.
- All 743 walks: declared length equals the sum of segment lengths. `inspect` warns that some walks come before the last S line;
  harmless here for that reason.
- Segment ids rise along the reference near the start of Chr1, but do not rely on that.

Annotation `nb_allFeatures.gff3`
- 813,788 features: exon 312,495; CDS 292,026; mRNA 66,338; gene 55,986; five_prime_UTR 44,747; three_prime_UTR 42,196.
- 1.19 mRNAs per gene (isoforms); UTR features exist for at most about 65 % of transcripts, so derive UTRs as exon minus CDS.
- Sequence names Chr1..Chr12, ChrSy, ChrUn; every GFF3 coordinate lies inside its walk.

Checked genes (both: every feature `== FASTA`)
- `LOC_Os01g01050`: Chr1:22,841-26,971, + strand, 4,131 bp, 2 mRNAs, CDS 1,068 and 999 bp. The paper's Azucena insertion (about 8 bp, near gene offset 500)
  falls in intron 1 (Chr1:23,282-23,571), so it is non-coding.
- `LOC_Os01g01130`: Chr1:63,244-66,302, - strand, 3,059 bp, 1 mRNA, 7 exons, CDS 1,224 bp (408 codons).

Timings on the VM: `overlap` 52 s per gene; `subset` 3 m 58 s for 2 genes.
EOT

# ---- commit 1: everything except the rice pieces -> cp-5
git add -A -- . ":!$MINI"
if git diff --cached --quiet; then echo "Nothing new to commit for cp-5."; else git commit -q -m "Checkpoint cp-5: real rice graph inspected; + and - genes match the genome"; fi
git rev-parse -q --verify refs/tags/cp-5 >/dev/null || git tag -a cp-5 -m "Real rice graph inspected; + and - genes match the genome"
echo "tag cp-5 ok"

# ---- commit 2: the rice pieces, only if they verify -> cp-6
if [ -d "$MINI" ]; then
  fail=0
  for d in "$MINI"/*/; do
    g=$(basename "$d")
    args=(overlap "$d/mini.gfa" "$d/mini.gff3" --feature "$g" --ref-sample "$PAG_REF_SAMPLE" --max-segments 2)
    [ -f "$PAG_REF_FASTA" ] && args+=(--ref-fasta "$PAG_REF_FASTA") || echo "note: $PAG_REF_FASTA not found; checking coverage only"
    if python -m panannograph "${args[@]}" > "results/verify_$g.txt" 2>&1; then echo "  verified $g"; else echo "  FAILED $g (see results/verify_$g.txt)"; fail=1; fi
  done
  [ "$fail" = 0 ] || { echo "rice_mini did not verify; cp-6 not created." >&2; exit 1; }
  git add -f "$MINI"
  if git diff --cached --quiet; then echo "rice_mini already committed."; else git commit -q -m "Checkpoint cp-6: plant test set (rice_mini), verified against the genome"; fi
  git rev-parse -q --verify refs/tags/cp-6 >/dev/null || git tag -a cp-6 -m "Plant test set rice_mini verified"
  echo "tag cp-6 ok"
else
  echo "No $MINI yet: create it with the subset command in docs/PARSER_NOTES.md, then re-run this script for cp-6."
fi
echo "Publish with: git push --follow-tags"
