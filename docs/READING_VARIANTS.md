# Reading the `variants` output

Every example is **real output on the toy set** (`tests/fixtures/toy/`), except where it says otherwise. Rice output has the same layout.
The toy set has one reference sample (`REF`) and five other haplotypes (`ALT1` to `ALT5`).

```bash
python -m panannograph variants GRAPH.gfa ANNOT.gff3 --feature GENE --ref-sample REF --ref-fasta GENOME.fa \
    --out results/GENE.tsv --genotypes results/GENE_genotypes.tsv
```

```text
Feature   TOY_gA  gene  chr1:31-118  strand +  (88 bp)  1 transcript(s): TOY_gA.1
Pieces    5 other haplotype piece(s) from 5 sample(s), next to the reference piece REF (0-223); variants reported in 31-118
Reference spelled by the graph over 31-118: == FASTA

Variants  11   DEL 2  INS 1  SNV 8
Where     CDS 8  5UTR 1  intron 1  3UTR 1

Net length change inside the gene body, per haplotype piece (carried insertions minus deletions):
  piece    net bp variants  gene is overlapping entirely on segment
  ALT1          0        5  yes
  ALT2          0        1  yes
  ALT3          0        3  yes
  ALT4          0        2  yes
  ALT5         -1        1  yes

  Variants
  id          start1 kind   ref  alt   gene_pos  location  carriers
  V0001           36 SNV    G    T            6  5UTR      ALT1
  V0002           52 SNV    T    C           22  CDS       ALT3
  V0003           57 INS    -    AAC         27  CDS       ALT3
  V0004           59 SNV    A    G           29  CDS       ALT1,ALT4
  ... 7 more (use --show N or --out FILE)

  Counts per variant. Every piece is exactly one of: carrying it / reference there / another allele there / not covered.
  A sample can have several pieces (e.g. a chromosome and a contig), so pieces and samples are counted separately.
             carrying   carrying  reference    other      not   total   check
  id         (pieces)  (samples)   (pieces)   allele  covered  pieces
  V0001             1          1          4        0        0       5   ok
  V0002             1          1          4        0        0       5   ok
  V0003             1          1          4        0        0       5   ok
  V0004             2          2          3        0        0       5   ok
  (totals: 5 pieces from 5 samples)
```

## 1. The header lines

**Feature / Pieces.** The gene, its transcripts, and how many other haplotype **pieces** were found, and from how many **samples**.
A piece is one genome's stretch of sequence through the gene. A sample can have several pieces: in rice, `Os125827RS1` has its
chromosome 1 and the contig `Ctg558`. So "13 pieces from 12 samples" is normal there.
`== FASTA` confirms the graph spells the same reference as your genome file over the gene.

**Variants / Where.** Totals by type (`SNV` one base, `MNV` several adjacent bases, `INS` insertion, `DEL` deletion, `DELINS` a
replacement of a different length) and by place: `CDS`, `5UTR`, `3UTR`, `intron`, `exon` (a non-coding transcript), `outside`.
`intron+CDS` means the variant crosses a boundary. If isoforms disagree: `LOC_x.1:CDS;LOC_x.2:intron`.

## 2. Net length change, and the coverage column

For each piece, the sum of carried insertions minus deletions inside the gene body. `LOC_Os01g01050` is 4,131 bp in Nipponbare and
4,139 bp in Azucena, so Azucena shows `+8`.

The last column, **`gene is overlapping entirely on segment`**, says whether this piece spans the gene from end to end:
`yes` = every base of the gene was compared; `NO (partial or none)` = the piece starts or stops inside the gene, so its numbers
are lower bounds. A piece that does not cover a variant is never counted as having the reference allele there.

Long contig names are shortened on screen (`Os125827RS1:Ctg558`); a legend gives the full name, and the files keep full names
(`--full-names` prints them on screen too).

## 3. The variant table

| Column | Meaning |
|---|---|
| `start1` | Position on the chromosome, one whole number (no thousands comma), counted from 1 like the GFF3. It is the first reference base the variant touches; for an insertion, the base **after** the insertion point |
| `kind`, `ref`, `alt` | The change on the **plus strand**. `-` means empty. Alleles over 50 bases are shortened with their length |
| `gene_pos` | Position inside the gene, counted **in the direction of transcription** from the gene's start (see section 5) |
| `location` | Where it falls in the gene model |
| `consequence`, `protein` | What it does to the protein, per transcript (see `docs/READING_CONSEQUENCES.md`) |
| `carriers` | Which pieces carry it, never cut off |

## 4. Counts per variant: pieces and samples

A second table gives the counts. **Every piece is exactly one of four things**, so the four numbers add up to the total, and
the `check` column says `ok` when they do:

| Column | Meaning |
|---|---|
| `carrying (pieces)` | pieces that carry this variant |
| `carrying (samples)` | distinct samples among those pieces. It is lower than the piece count when one sample's chromosome **and** contig both carry the variant |
| `reference (pieces)` | pieces that cover the site and carry **no** variant there: really the reference allele |
| `other allele` | pieces that cover the site but carry a **different** variant there (another allele of a repeat, say) |
| `not covered` | pieces that do not reach the site at all |

Example with two pieces for one sample (`S`, a chromosome and a contig, both carrying the variant; made-up graph, real output):

```text
Pieces    4 other haplotype piece(s) from 3 sample(s), next to the reference piece REF (0-2400); variants reported in 1001-2000
  Variants
  id          start1 kind   ref  alt   gene_pos  location  carriers
  V0001         1501 SNV    C    A          501  exon      S:chromosome1,S:Ctg558,U

  Counts per variant. Every piece is exactly one of: carrying it / reference there / another allele there / not covered.
  A sample can have several pieces (e.g. a chromosome and a contig), so pieces and samples are counted separately.
             carrying   carrying  reference    other      not   total   check
  id         (pieces)  (samples)   (pieces)   allele  covered  pieces
  V0001             3          2          1        0        0       4   ok
  (totals: 4 pieces from 3 samples)
```
Three pieces carry it, but only two samples (`S` counts once). Four pieces in total, from three samples.

The saved `.tsv` has the same numbers: `n_carrier_pieces n_carrier_samples n_ref n_other n_missing n_pieces n_samples`, plus
`carriers` (piece names) and `carrier_samples` (sample names).

## 5. Genes on the minus strand

The graph and the GFF3 use plus-strand coordinates, so for a minus-strand gene three things are turned round:

- `ref` / `alt` stay on the plus strand. **`ref_tx` / `alt_tx`** give the same alleles as the transcript reads them (the complement).
- **`gene_pos`** counts from the transcription start, which is the **high-coordinate** end of the gene.
- Rows are listed **in transcript order**, so `start1` falls down the table. `--plus-order` lists them by plus-strand position instead.

```text
Feature   TOY_gB  gene  chr1:155-201  strand -  (47 bp)  1 transcript(s): TOY_gB.1
Pieces    5 other haplotype piece(s) from 5 sample(s), next to the reference piece REF (0-223); variants reported in 155-201
Strand    minus: ref/alt are plus-strand alleles; ref_tx/alt_tx are the same alleles as the transcript reads them; gene_pos counts from the transcription start (the high-coordinate end).
          Rows are listed in transcript order, so start1 DEcreases down the table (use --plus-order for the other order).
Wrote     3 variants to results/dB.tsv

Variants  3   SNV 3
Where     CDS 3

Net length change inside the gene body, per haplotype piece (carried insertions minus deletions):
  piece    net bp variants  gene is overlapping entirely on segment
  ALT1          0        2  yes
  ALT2          0        1  yes
  ALT3          0        0  yes
  ALT4          0        0  yes
  ALT5          0        0  yes

  Variants
  id          start1 kind   ref  alt  ref_tx  alt_tx   gene_pos  location  carriers
  V0015          181 SNV    T    G    A       C              21  CDS       ALT1
  V0014          179 SNV    C    T    G       A              23  CDS       ALT2
  V0013          175 SNV    C    T    G       A              27  CDS       ALT1

  Counts per variant. Every piece is exactly one of: carrying it / reference there / another allele there / not covered.
  A sample can have several pieces (e.g. a chromosome and a contig), so pieces and samples are counted separately.
             carrying   carrying  reference    other      not   total   check
  id         (pieces)  (samples)   (pieces)   allele  covered  pieces
  V0015             1          1          4        0        0       5   ok
  V0014             1          1          4        0        0       5   ok
  V0013             1          1          4        0        0       5   ok
  (totals: 5 pieces from 5 samples)
```
The TSV for the same gene (`strand`, `gene_pos`, `ref_tx`, `alt_tx` always present, for plus-strand genes too):

```text
id  start1  ref  alt  strand  gene_pos  ref_tx  alt_tx
V0015  181  T  G  -  21  A  C
V0014  179  C  T  -  23  G  A
V0013  175  C  T  -  27  G  A
```
Check against the toy's hand-written truth: the first row is `AAA>AAC` (`p.Lys2Asn`), at gene position 21. Plus-strand `T>G` reads as `A>C`
in the transcript.

Two cautions. **Where an indel in a repeat is reported:** we place it at its left-most position on the plus strand. For a **minus**-strand gene
that is the 3'-most position in the transcript, which is also where HGVS protein notation puts it. For a **plus**-strand gene HGVS would put it at the
right-most position instead, so a protein notation written by HGVS rules may put such an indel further right. The sequence is identical;
only the reported coordinate differs. **For an insertion,** `gene_pos` is the base after the insertion point *in the transcript's direction*.

## 6. Sites with several alleles (repeats)

A repeat gives several rows at the same position, one per allele. Toy example: a `TATC` repeat where `A` has one extra unit, `B` two extra,
`C` is like the reference and `D` has one unit fewer. Counts table, then the genotype matrix (`1` carries it, `0` reference, `2` another
allele at that site, `.` not covered):

```text
  Counts per variant. Every piece is exactly one of: carrying it / reference there / another allele there / not covered.
  A sample can have several pieces (e.g. a chromosome and a contig), so pieces and samples are counted separately.
             carrying   carrying  reference    other      not   total   check
  id         (pieces)  (samples)   (pieces)   allele  covered  pieces
  V0001             1          1          1        2        0       4   ok
  V0002             1          1          1        2        0       4   ok
  V0003             1          1          1        2        0       4   ok
  (totals: 4 pieces from 4 samples)
```
```text
id	start0	ref	alt	A	B	C	D
V0001	3	-	TATC	1	2	0	2
V0002	3	-	TATCTATC	2	1	0	2
V0003	3	TATC	-	2	2	0	1
```
A haplotype carries only one allele of such a site, so do not add the rows up.

## 7. The saved files

`--out`: `id chrom start1 start0 kind ref alt ref_len alt_len strand gene_pos ref_tx alt_tx carriers carrier_samples n_carrier_pieces n_carrier_samples n_ref n_other n_missing n_pieces n_samples location`.
`--genotypes`: one row per variant, one column per piece, codes as above. `--sample ALT3` keeps only the variants that sample carries.

## 8. When to be careful

- **Not covered.** A haplotype that does not span a variant is `not covered`, never counted as reference.
- **Several pieces for one sample** are kept separate and counted separately from samples (section 4).
- **A note under the net-change table** (`some indels could not be left-aligned...`) means two variants sit so close that an indel could not be
  moved to its canonical position without crossing its neighbour. Both are still correct; the same event may then appear under slightly
  different coordinates in different haplotypes.
- **Equal-length bubbles longer than 500 bp** are not split into SNVs; they stay one `MNV`/`DELINS` record.
- **Rearranged haplotypes.** Segments in a different order from the reference are ignored (with a note), not guessed at.
- A variant needs a shared segment on **both** sides to be called; at the very edge of a piece the last difference cannot be seen.
