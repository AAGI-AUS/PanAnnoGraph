# Parser notes (CP-4)

Built from the GFA 1.1 and GFF3 specifications, tested against the toy set. Not derived from GrAnnoT's source (GPLv3).

## Commands

```bash
source .venv/bin/activate
python -m panannograph inspect  GRAPH.gfa [--gff ANNOT.gff3] [--fast] [--max-walks N]
python -m panannograph overlap  GRAPH.gfa ANNOT.gff3 --feature GENE_ID --ref-sample SAMPLE [--ref-fasta GENOME.fa]
python -m panannograph subset   GRAPH.gfa ANNOT.gff3 --ref-sample SAMPLE --feature GENE_ID [--feature ...] --flank 1000 --outdir DIR
```

Exit code 0 = all checks passed, 2 = a problem was found (so they can be used in scripts).

| Command | Answers | Typical problem it reveals |
|---|---|---|
| `inspect` | What is in this graph? Which sample is the reference? Do the GFF3 sequence names match the walks? | Names differ (`Chr1` vs `chr01`), no W/P lines, declared walk length differs from the sum of segment lengths |
| `overlap` | Which segments does each exon, CDS and UTR cover? Does the graph spell the same sequence as the genome FASTA? | Coordinates off by a constant (wrong reference walk or 0/1-based slip), only some genes wrong (strand), feature runs off the walk |
| `subset` | A small graph plus GFF3 around chosen genes, with every haplotype's path through them | Walks that hit the region in several far-apart places (reported as warnings) |

## Plant test set from the rice graph (CP-5, CP-6)

There is no small plant graph in the dataset, so we cut one out of the real rice graph and commit it.

```bash
# 1. data (about 4.5 GiB; check `df -h /mnt` first)
python3 data/download_data.py --profile rice --dry-run
python3 data/download_data.py --profile rice --yes

# 2. look at the graph; note the reference sample name and any name mismatch
python -m panannograph inspect data/raw/rice/RiceGraph_MGC.gfa --gff data/raw/rice/nb_allFeatures.gff3 \
    --max-walks 300 | tee results/inspect_rice.txt

# 3. check a gene against the real Nipponbare genome (use the sample name from step 2)
python -m panannograph overlap data/raw/rice/RiceGraph_MGC.gfa data/raw/rice/nb_allFeatures.gff3 \
    --feature LOC_Os01g01050 --ref-sample <SAMPLE> --ref-fasta data/raw/rice/IRGSP_nipponbare.fasta

# 4. cut the test set (a few genes: one with a known Azucena insertion, plus a minus-strand gene and a multi-exon gene)
python -m panannograph subset data/raw/rice/RiceGraph_MGC.gfa data/raw/rice/nb_allFeatures.gff3 \
    --ref-sample <SAMPLE> --feature LOC_Os01g01050 --feature <GENE2> --feature <GENE3> \
    --flank 1000 --outdir tests/fixtures/rice_mini
```

To choose GENE2/GENE3, list genes by strand (column 7) and look at their size:
`awk -F'\t' '$3=="gene" && $7=="-"' data/raw/rice/nb_allFeatures.gff3 | head`

## What is verified and what is not

Verified (toy set, 49 tests): S/L/W/P reading, `*` fields, non-numeric and sparse segment ids, forward and reverse-stored walks
(any window of any walk spells the right sequence), 0/1-based conversion, strand handling against a FASTA, GFF3 trees with
children before parents, `subset` output re-readable by `overlap`, error exit codes.

Not yet verified on real data: the sample and sequence names in the rice graph, whether `RiceGraph_MGC.gfa` really has W lines
(the dataset description implies it), whether `nb_allFeatures.gff3` uses `gene`/`mRNA`/`exon`/`CDS` the way we assume, and the
timings below.

## Performance (measured on a synthetic graph, NOT on rice)

Synthetic: 1.5 M segments, 6 walks of 1.5 M steps, 161 MB. `inspect` 8 s (2.6 s with `--fast`, 72 MB RAM); `overlap` 3.6 s
(176 MB); `subset` 12.8 s (452 MB). Scaling to a 4.1 GiB file by size suggests minutes, not hours, and memory dominated by the
longest walk (a Python list of steps, roughly 300 bytes per step). If a real chromosome walk has about 3 M steps, expect around 1 GB
for `overlap`/`subset`. Treat these as estimates until we run on rice.

## Known limits

- `subset` finds each haplotype's piece as the densest cluster of hits on the region's segments. A walk that passes through the region
  twice (duplication) or in pieces gets a warning, not a guess. Rearranged regions need a human look.
- Walk steps are held as Python lists for the one walk being processed; an array-based version is possible if memory becomes a problem.
- Variants are not extracted yet (CP-8); `overlap` shows where the reference runs, not where haplotypes differ.


## Variants (CP-8)

```bash
python -m panannograph variants GRAPH.gfa ANNOT.gff3 --feature GENE --ref-sample IRGSP \
    [--flank 1000] [--report-flank 0] [--sample SAMPLE] --out FILE.tsv --genotypes FILE.tsv [--ref-fasta GENOME.fa]
```
How to read it: `docs/READING_VARIANTS.md`. Code: `src/panannograph/variants.py` (bubbles to variants) and `models.py` (where a
variant falls: CDS, intron, UTR).

Method in one paragraph: read each haplotype piece in the reference's direction; take segments that occur exactly once in both
as anchors and keep the longest run in the same order; the stretch between two consecutive anchors is a bubble; equal-length
bubbles are split at the bases that agree, others are trimmed and an insertion or deletion is moved to its left-most equivalent
position; identical variants from different haplotypes are merged.

Verified: the toy truth table exactly (15 variants); on 23,000 random graphs (about 80,000 haplotypes, 220,000 variants) every
haplotype was rebuilt exactly from its called variants; a 161 MB synthetic graph in 12 s (450 MB). **Not yet verified on rice**:
`apply_cp8.sh` runs it on the two real pieces, and the paper's `+8 bp` Azucena result is the check.

Limits: a variant needs a shared segment on both sides; rearranged segments are ignored with a note; equal-length bubbles over
500 bp are not split; haplotype combinations (several variants in one codon) are handled in CP-9, not here; per-gene runs
re-read the whole graph (about 4 min on rice), so the genome-wide run needs the single-pass design (D-018).


## Protein consequences (CP-9)

```bash
python -m panannograph variants GRAPH.gfa ANNOT.gff3 --feature GENE --ref-sample IRGSP \
    --out FILE.tsv --effects FILE_effects.tsv --haplotypes FILE_haplotypes.tsv
```
Reading guide: `docs/READING_CONSEQUENCES.md`. Code: `src/panannograph/consequence.py` (classifier) and `models.py` (transcripts, splice sites).

Method in one paragraph: rebuild each transcript's coding sequence from the reference, apply a set of variants (substitutions first, then
insertions and deletions), reverse-complement for a minus-strand gene, translate both and compare the proteins. A single variant is a
haplotype of one, so the same code gives per-variant and per-haplotype answers, and two changes in one codon are read together.

Verified: all 15 toy truth variants (the truth's protein labels are re-derived from plain translation by the fixture generator); 3,600 random
multi-exon genes on both strands against a naive "edit the genome, move the exon boundaries" rebuild; 3,000 random substitutions against a
whole-frame classifier; edge cases (splice sites on both strands, stop retained and lost, frame offset, edits past the CDS edge or past a stop).
Bugs found by those tests and fixed: a crash on sequences with an internal stop in frame; a hand-made transcript had no position map.

Not verified on rice until `apply_cp9.sh` runs: reference proteins of the two real genes, and the hand-computed codon positions.
