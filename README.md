# 🌿 PanAnnoGraph

![PanAnnoLogo](img/panannograph_logo_final.svg)

**Graph-guided calling of gene variants and protein consequences across many assemblies, with a confidence label for every high-impact variant**

PanAnnoGraph reads every gene of a reference annotation through a pangenome graph and reports, for each assembly in the graph, the variants it carries inside that gene, what those variants do to the protein of every transcript, and how much independent support each high-impact call has. It works directly from standard [Minigraph-Cactus](https://github.com/ComparativeGenomicsToolkit/cactus) output (GFA 1.1 with `W` lines) and a GFF3 annotation, without remapping reads or assemblies.

> **Status: checkpoint `cp-12`.** On the rice pangenome graph (13 accessions) the pipeline analyses all 55,986 genes in 2 min 13 s on 32 cores, calls 2,597,175 variants, and checks itself against the genome: 66,325 of the 66,338 annotated transcripts (99.98%) translate cleanly from the graph's own reference sequence. `cp-12` adds the evidence layer: every high-impact variant gets a confidence tier, variants that reflect the reference rather than the other accessions are labelled, and a gene × sample table summarises the result. Details are in [Results on the rice graph](#results-on-the-rice-graph-cp-12).

---

## Background

### Pangenome graphs and walks

A pangenome graph built with Minigraph-Cactus encodes the sequence and structural variation of many assemblies in a single structure (GFA format). Each assembly's chromosomes are described as **walks** through shared sequence segments. Three line types matter here:

| Line | Meaning |
|------|---------|
| `S` | Segment: an id and its sequence |
| `L` | Link between two oriented segments |
| `W` | Walk: sample, haplotype, sequence name, start, end, and the oriented list of segments it passes through |

The header names the reference sample (`RS:Z:IRGSP` in the rice graph). The reference walk carries the coordinates the GFF3 uses, so a gene's position on the reference tells us which segments to look at. On the rice graph:

```
26,461,214 segments    36,276,920 links    743 walks    13 samples (IRGSP + 12)
858,417,045 bp of segment sequence    198,266,503 walk steps in total
```

### From walks to variants

For a gene, the reference walk gives the segments in order. Each other assembly's walk through the same region is a **piece**. (A sample can have several pieces, for example a chromosome and a few contigs.) Segments that a piece shares with the reference walk, in the same order, act as **anchors**. Between two anchors, the segments a piece takes instead of the reference's form a **bubble**. Its sequence is compared with the reference sequence, trimmed, and left-aligned, which gives SNVs, multi-base substitutions and indels in plain reference coordinates, with the list of pieces that carry each one.

Every piece is rebuilt from its variants and compared with its walk as a check: this holds on 23,000 random graphs in the test suite.

### Why this approach differs from GrAnnoT

[GrAnnoT](https://forge.ird.fr/diade/dynadiv/grannot/-/blob/main/GrAnnoT/grannot_help.md) takes one reference annotation and transfers it onto the other assemblies through the graph. PanAnnoGraph keeps the reference annotation fixed and reads each assembly's own spelling of every gene from the graph, then reports the differences and their effect on the protein.

```
GrAnnoT:       reference annotation → graph → coordinates in each target assembly
PanAnnoGraph:  reference annotation → graph → variants carried by each assembly → protein effect
```

The code was written from scratch. GrAnnoT is GPLv3 and none of its code is used. Its published data is the starting dataset, and one of its results was reproduced as a check: in `LOC_Os01g01050` the Azucena accession carries an 8 bp insertion in a TATC repeat, which takes the gene from 4,131 to 4,139 bp, as in the paper.

The earlier PanAnnoGraph approach, projecting each assembly's own annotation to reference coordinates and merging them into a core/accessory classification, lives in [PanAnnoGraph-genes-scaf](https://github.com/KristinaGagalova/PanAnnoGraph-genes-scaf).

---

## Pipeline overview

```
GFA 1.1 (Minigraph-Cactus, W lines)  +  GFF3 annotation
        │
        ▼
┌─────────────────────────────────────┐
│  STEP 1: INDEX_GRAPH                │  runs once
│  gfaidx index_gfa                   │
│  gfaidx index_coordinates           │
│  → indexed graph + coordinate index │
└─────────────────────────────────────┘
        │
        ▼
┌─────────────────────────────────────┐
│  STEP 2: READ_ANNOTATION            │  runs once
│  GFF3 → gene models, one pass       │
│  gene → transcripts → exons / CDS   │
└─────────────────────────────────────┘
        │
        ▼  (per gene, parallel)
┌─────────────────────────────────────┐
│  STEP 3: FETCH_REGION               │
│  gfaidx get_region, gene ± 1 kb     │
│  → every haplotype's walk through   │
│    the gene (--haplotype_gap 10kb)  │
└─────────────────────────────────────┘
        │
        ▼  (per gene, parallel)
┌─────────────────────────────────────┐
│  STEP 4: CALL_VARIANTS              │
│  reference path = anchors,          │
│  bubbles → SNV / MNV / INS / DEL    │
│  → which pieces carry which allele  │
└─────────────────────────────────────┘
        │
        ▼  (per gene, parallel)
┌─────────────────────────────────────┐
│  STEP 5: CLASSIFY                   │
│  consequence per transcript         │
│  protein change per haplotype       │
│  → variants / effects / haplotypes  │
└─────────────────────────────────────┘
        │
        ▼  (per gene, parallel)
┌─────────────────────────────────────┐
│  STEP 6: QUALITY_FLAGS              │
│  reference protein check, piece     │
│  size, coverage, FASTA match        │
│  → genes.tsv                        │
└─────────────────────────────────────┘
        │
        ▼  (all genes, once)
┌─────────────────────────────────────┐
│  STEP 7: CONFIDENCE_TIERS           │
│  per-sample quality, tier of each   │
│  high-impact variant, gene × sample │
│  → high_impact_tiers.tsv            │
│  → gene_lof_matrix.tsv              │
└─────────────────────────────────────┘
```

Steps 3 to 6 run inside one command, `panannograph genome`, with one worker process per core. Step 7 is `scripts/confidence_tiers.py`, run on the output of the genome command.

---

## Installation

### Dependencies

| Tool | Version | Purpose |
|------|---------|---------|
| Python 3 | >= 3.10 | All code (standard library only) |
| [gfaidx](https://github.com/fawaz-dabbaghieh/gfaidx) | 2.3.2 tested | Index of the graph; fetches a gene's region in about 65 ms (MIT licence; Linux and macOS) |
| pytest | any | Tests only (`pip install -e ".[dev]"`) |

### Clone and set up

```bash
git clone https://github.com/AAGI-AUS/PanAnnoGraph.git
cd PanAnnoGraph
python3 -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
python -m pytest -q          # the gfaidx tests are skipped if gfaidx is not on PATH
```

No other Python packages are needed. The static `gfaidx` binary needs no compiler; the install commands are in [`docs/GFAIDX.md`](docs/GFAIDX.md).

The code is in `src/panannograph/`:

```
src/panannograph/
├── gfa.py           <- GFA 1.1 reader: S / L / W / P lines, walk lengths
├── gff3.py          <- GFF3 reader (percent-decoding, parent links)
├── fasta.py         <- FASTA sequence reader
├── dna.py           <- reverse complement and sequence helpers
├── coords.py        <- walk coordinates: base pair <-> position in a walk
├── region.py        <- cutting a gene's region out of a graph (used by `subset`)
├── models.py        <- gene -> transcripts -> exons / CDS; where a variant falls in a gene
├── variants.py      <- pieces -> anchors and bubbles -> variants and carriers
├── consequence.py   <- protein consequence of variants (SO terms, HGVS-style names)
├── analysis.py      <- one gene, analysed; shared by `variants` and `genome`
├── genome.py        <- every gene in parallel, quality flags
└── cli.py           <- commands: inspect, overlap, subset, variants, genome

scripts/
├── gene.sh               <- one gene in seconds, from the gfaidx index
├── rice_test.sh          <- a few genes on both strands, end to end
├── confidence_tiers.py   <- STEP 7: sample quality, tiers, gene x sample table
├── indel_context.py      <- homopolymer context of 1-bp indels
├── private_indels.py     <- private indels per sample, and how clustered they are
├── make_toy_fixture.py   <- generator of the toy test graph
└── apply_cp*.sh          <- checkpoint helpers (test, document, tag)

LICENSE  CODE_OF_CONDUCT.md  CHANGELOG.md  AAGI_COMPLIANCE.md   <- licence, conduct, version history, checklist against the AAGI guidelines

tests/                <- more than 1,000 tests; toy graph with hand-labelled variants; random chromosomes
docs/                 <- decisions, progress, how to read each output
data/download_data.py <- downloads the rice dataset (resumable, checksum-verified)
```

---

## Input files

### 1. GFA file

Standard Minigraph-Cactus output in GFA 1.1:

```
RiceGraph_MGC.gfa      <- 4.4 GB, 13 accessions
```

Must contain:
- `W` lines describing each assembly's walk through the graph
- a header with `RS:Z:<reference sample>`, which gfaidx uses to pick the reference walks

### 2. GFF3 annotation

Standard GFF3 with a `gene -> mRNA -> exon / CDS` hierarchy, in the coordinates of the reference sample. The sequence names must match the reference walk's names in the GFA (`Chr1`, `Chr2`, ... in the rice data). UTRs are derived as exon minus CDS, so they do not have to be annotated.

### 3. Reference FASTA (optional, recommended)

With `--ref-fasta`, every gene's reference sequence from the graph is compared with the genome sequence; a difference sets the flag `ref_mismatch`.

### Getting the rice data

```bash
python data/download_data.py --profile rice --dry-run     # look first: names, sizes, checksums
python data/download_data.py --profile rice --yes         # about 4.5 GiB into data/raw/rice/
```

The data are the GrAnnoT paper's rice dataset (DataSuds, [doi:10.23708/DO1RTF](https://doi.org/10.23708/DO1RTF)).

---

## Usage

### Index the graph (once)

```bash
GFAIDX_TMP=/path/with/enough/free/space      # the index step writes and sorts large temporary files
mkdir -p data/indexed "$GFAIDX_TMP"
gfaidx index_gfa data/raw/rice/RiceGraph_MGC.gfa data/indexed/rice.indexed.gfa.gz --tmp_dir "$GFAIDX_TMP"
gfaidx index_coordinates data/indexed/rice.indexed.gfa.gz data/indexed/rice.indexed.gfa.gz.cdx --reference IRGSP
gfaidx get_region data/indexed/rice.indexed.gfa.gz --list_coordinates | head     # the sequence names to query
```

On the rice graph this took 8 min 29 s and 2.5 GB of index files.

### Basic run: every gene

```bash
python -m panannograph genome data/raw/rice/nb_allFeatures.gff3 \
    --index      data/indexed/rice.indexed.gfa.gz \
    --ref-sample IRGSP \
    --ref-fasta  data/raw/rice/IRGSP_nipponbare.fasta \
    --outdir     results/genome \
    --jobs       32
```

### Confidence tiers

```bash
python scripts/confidence_tiers.py results/genome/variants.tsv --outdir results/genome
```

### One gene, in seconds

```bash
bash scripts/gene.sh LOC_Os01g01130          # fetches the region from the index and prints the variant and protein tables
```

The settings of `gene.sh` are `GENE_*` environment variables (see the script header).

### Small graphs and tests

```bash
python -m panannograph genome tests/fixtures/toy/toy.gff3 --gfa tests/fixtures/toy/toy.gfa \
    --ref-sample REF --ref-fasta tests/fixtures/toy/toy_ref.fa --outdir results/toy
```

`--gfa` reads a small graph whole; every gene sees all of it. A real graph needs `--index`.

### All options of `genome`

```
Required:
  gff3                  GFF3 annotation
  --ref-sample STR      Reference sample (the one whose coordinates the GFF3 uses)
  --outdir PATH         Output directory
  --index PATH          gfaidx index (.gfa.gz made by `gfaidx index_gfa`, .cdx beside it)
                        or --gfa PATH for a small graph read whole (give exactly one)

Optional:
  --jobs INT            Worker processes (default: 1)
  --ref-fasta PATH      Genome FASTA; each gene's reference is checked against it
  --pad INT             Bases fetched on each side of a gene (default: 1000)
  --gap STR             gfaidx --haplotype_gap; 'none' turns it off (default: 10kb)
  --gfaidx PATH         The gfaidx program (default: on PATH)
  --tmpdir PATH         Where gfaidx writes its temporary pieces (default: /dev/shm)
  --types STR           Feature types that count as genes (default: gene)
  --chroms STR          Only these sequences, comma separated (e.g. Chr1,Chr2)
  --genes FILE          One gene ID per line
  --limit INT           Stop after this many genes
  --max-ratio FLOAT     Flag broad_piece above this ratio of a piece to the reference (default: 2.0)
  --large-segments INT  Flag large_piece above this many segments (default: 5000)
  --quiet               No progress messages
```

A gene that fails is recorded in `genes.tsv` (flag `failed`, reason in `error`) and the run continues. Files are written in annotation order, so the result does not depend on `--jobs`.

---

## Steps in detail

### Step 1: INDEX_GRAPH, `gfaidx`

[gfaidx](https://github.com/fawaz-dabbaghieh/gfaidx) (Dabbaghie and Steinegger) splits the graph into chunks and writes sidecar indexes, so any reference interval can be fetched without reading the 4.4 GB file. The reference walks are taken from the header's `RS:Z:`. On the rice graph the index covered 743 of 743 paths and 198,266,503 steps, and 16 IRGSP tracks with 14,568,740 reference steps, the same figures `panannograph inspect` gives.

### Step 2: READ_ANNOTATION

One pass over the GFF3 (813,788 features in about 6.5 s) builds every gene's transcripts with their exons and CDS. The CDS pieces are read in transcription order, and the reading frame starts from the GFF3 phase of the first piece (0 when it is missing).

### Step 3: FETCH_REGION

For each gene, `gfaidx get_region` returns the sub-graph under the gene plus 1 kb on each side, with every haplotype's walk through it. One fetch takes about 65 ms, and 1,999 genes spread over the genome took 2.2 s with 32 parallel calls (about 56 KB per piece).

`--haplotype_gap 10kb` is needed. Without it gfaidx keeps everything between a haplotype's first and last matching segment: on two rice genes that was 424 kb and 290 kb for loci of 6.7 kb and 4.5 kb, with 18,339 and 13,610 segments instead of 74 and 568. With the option the stretches match the reference to within a few bases, and the pieces equal those cut by the project's own extractor.

### Step 4: CALL_VARIANTS

| Kind | Meaning |
|------|---------|
| `SNV` | Single-base substitution |
| `MNV` | Substitution of 2 or more bases |
| `INS` | Insertion |
| `DEL` | Deletion |
| `DELINS` | Deletion and insertion together |

Positions are given in 1-based (`start1`) and 0-based (`start0`) reference coordinates. For a gene on the minus strand, `ref` and `alt` are plus-strand alleles, `ref_tx` and `alt_tx` the same alleles as the transcript reads them, and `gene_pos` counts from the transcription start.

For every variant, each piece falls in one of four classes: it carries the variant, it has the reference allele there, it has another allele at the site, or it does not cover the site. The counts are in `n_ref`, `n_other` and `n_missing`; the one-gene command `variants --genotypes FILE` also writes the full variant × piece matrix (`1` carries, `0` reference, `2` other allele, `.` not covered).

### Step 5: CLASSIFY

The coding sequence of every transcript is rebuilt from the graph's reference sequence and translated; each variant is then classified per transcript with Sequence Ontology terms, ranked as the Ensembl VEP ranks them:

| Class | Terms (most severe first) |
|-------|---------------------------|
| High impact | `splice_acceptor_variant`, `splice_donor_variant`, `stop_gained`, `frameshift_variant`, `stop_lost`, `start_lost` |
| Protein-changing | `inframe_insertion`, `inframe_deletion`, `protein_altering_variant`, `missense_variant`, `coding_sequence_variant` |
| Other | `splice_region_variant`, `stop_retained_variant`, `synonymous_variant`, `5_prime_UTR_variant`, `3_prime_UTR_variant`, `non_coding_transcript_exon_variant`, `intron_variant`, `intergenic_variant` |

Protein changes use HGVS-style names: `p.Pro200Leu`, `p.His47=`, `p.Ala2_Glu3insAsn`, `p.Arg8del`, `p.Phe7Serfs` (a frameshift is named from the first changed residue). A variant with the same effect in every isoform is reported once; otherwise as `transcript:value;transcript:value`.

`haplotypes.tsv` gives each piece's protein for each coding transcript with **all of that piece's variants read together**: two separate changes in one codon give one answer (for AAA, Lys, the two changes give Gln and Asn alone and His together). Not distinguished: upstream and downstream variants (both `intergenic_variant`); how far a `stop_lost` protein extends.

### Step 6: QUALITY_FLAGS

One record per gene, in `genes.tsv`, with flags for the cases where the variant table alone could mislead:

| Flag | Meaning |
|------|---------|
| `reference_only` | No assembly besides the reference passes through the gene: zero variants means unknown, not conserved |
| `broad_piece` | A piece's stretch is more than `--max-ratio` times the reference's |
| `large_piece` | More than `--large-segments` segments in the region |
| `ref_mismatch` | The graph's reference differs from the FASTA over the gene |
| `protein_problem` | A coding transcript has no start, an internal stop, or a length not divisible by 3 (the reason is in `protein_problems`) |
| `no_transcript_model` | The gene has no exons: variants are listed without consequences |
| `cds_outside_region` | A CDS lies outside the fetched region (raise `--pad`) |
| `partial_coverage` | A piece does not span the whole gene |
| `multi_piece_sample` | A sample has several pieces (chromosome plus contigs) |
| `rearranged` | Shared segments appear in a different order on a haplotype |
| `fallback_alignment` | An indel could not be left-aligned past a neighbouring variant; its position may differ by a few bases |
| `failed` | The fetch or the analysis raised an error |

`n_high_impact` counts variants whose worst consequence is high impact; `n_high_single_piece` counts the ones carried by a single piece.

### Step 7: CONFIDENCE_TIERS, `scripts/confidence_tiers.py` (cp-12)

A variant carried by two or more samples is not the error of one assembly. A variant carried by only one is judged against its own sample. Per sample, two numbers are compared with the cohort median:

| Sample flag | Definition (more than 2 x the cohort median) |
|-------------|-----------------------------------------------|
| `indel_excess` | Private 1-bp intron indels per private SNV |
| `snv_excess` | Number of private SNVs |

| Tier | Definition |
|------|------------|
| `high` | Carried by 2 or more samples |
| `medium` | Private to one sample, and not an indel in an `indel_excess` sample; the sample's flags are in `sample_flags` |
| `low` | A private indel in an `indel_excess` sample |

`snv_excess` does not lower the tier: it also marks an accession with no close relative in the sample set, whose private SNVs and indels grow together. Only an excess of indels over SNVs points at indel errors. `--strict` restores the first version of the rule, in which `snv_excess` also lowers every private variant.

A shared variant carried by all but one of the other samples is labelled `reference_like`: the reference carries the unusual allele, and the others share the other one. Such a variant is not loss of function in the other accessions.

`gene_lof_matrix.tsv` has one row per gene with a high-impact variant and one column per sample. Each cell shows the best evidence that sample has, first of this list:

| Code | Meaning |
|------|---------|
| `H` | A high-tier variant carried by 2 or more samples (not reference-like) |
| `R` | Only reference-like variants |
| `M` | A private variant, sample ordinary |
| `L` | A private indel in an `indel_excess` sample |
| `.` | None |

Nothing is removed: the tier is a label, and the choice of filter is the analysis's. "Low" means "made by a sample with an unusual indel profile", not "wrong". The evidence behind the rule is in [`docs/CONFIDENCE.md`](docs/CONFIDENCE.md).

---

## Output structure

```
results/genome/
├── genes.tsv               <- one quality record per gene
├── variants.tsv            <- one row per variant (gene first)
├── effects.tsv             <- one row per variant and transcript
├── haplotypes.tsv          <- protein of each piece in each coding transcript
├── summary.txt             <- the totals printed at the end of the run
├── sample_quality.tsv      <- (confidence_tiers.py) one row per sample
├── high_impact_tiers.tsv   <- (confidence_tiers.py) tier and reference_like of each high-impact variant
└── gene_lof_matrix.tsv     <- (confidence_tiers.py) gene x sample evidence codes
```

`variants.tsv` columns: `gene id chrom start1 start0 kind ref alt ref_len alt_len strand gene_pos ref_tx alt_tx carriers carrier_samples n_carrier_pieces n_carrier_samples n_ref n_other n_missing n_pieces n_samples location consequence protein`. The variant key is `(gene, chrom, start1, ref, alt)`; the `id` is numbered by position inside the gene. All columns are described in [`docs/READING_GENOME.md`](docs/READING_GENOME.md); the protein columns in [`docs/READING_CONSEQUENCES.md`](docs/READING_CONSEQUENCES.md).

---

## Thresholds

| Setting | Default | Effect |
|---------|---------|--------|
| `--pad` | 1000 | Flank fetched around each gene |
| `--gap` | 10kb | Clustering of a haplotype's matches (see Step 3) |
| `--max-ratio` | 2.0 | `broad_piece` flag |
| `--large-segments` | 5000 | `large_piece` flag |
| `--factor` (confidence_tiers.py) | 2 | How many times the cohort median counts as an excess |
| `--reference-like-min` (confidence_tiers.py) | all samples but one | Samples that must carry a variant for it to be `reference_like` |

---

## Downstream applications

### Which genes have a loss-of-function candidate, and in which accessions

```python
import pandas as pd

m = pd.read_csv("results/genome/gene_lof_matrix.tsv", sep="\t", index_col=0)

n_shared = (m == "H").sum(axis=1)            # samples with a variant shared by 2 or more samples, per gene
print(n_shared[n_shared > 0].sort_values(ascending=False).head())

genes_in_one_accession = m.index[m["OsIR64RS1"] == "H"]     # genes where IR64 has a shared candidate
```

### The reliable set of variants

```python
t = pd.read_csv("results/genome/high_impact_tiers.tsv", sep="\t")

# shared by 2 or more samples, and not an allele of the reference itself
reliable = t[(t.tier == "high") & (t.reference_like == "no")]
print(reliable.groupby("consequence").size())

# a more permissive set: also private variants, except indels in samples with an excess of private indels
permissive = t[t.tier.isin(["high", "medium"])]
```

Which set to use is a choice for the analysis: the tiers only say how much independent support a variant has. Genes where the whole sample set carries the same unusual allele (`R` in the matrix) are differences of the reference, not of the other accessions.

---

## Results on the rice graph (cp-12)

**Run.** 55,986 genes in 125 s (2 min 13 s wall time, 448 genes/s) on 32 cores, with no failed gene.

| | |
|---|---|
| Variants | 2,597,175: 1,933,115 SNVs (74.4%), 559,243 indels (21.5%), 104,817 multi-base substitutions (4.0%) |
| Coding variants | 1,041,501: 543,605 missense, 318,736 synonymous (ratio 1.71), 179,160 other |
| High-impact variants | 157,428 (6.1%): 110,204 frameshift, 29,612 stop gained, 8,039 splice acceptor, 5,368 splice donor, 2,375 stop lost, 1,830 start lost |
| Reference proteins | 66,325 of 66,338 transcripts translate cleanly; the 13 others have a CDS length that is not a multiple of 3 in the GFF3 itself |
| Reference sequence | the graph matches the genome FASTA on every gene |
| Genes without any flag | 28,844 (51.5%) |

**Flags.** `multi_piece_sample` 12,160 genes, `fallback_alignment` 11,467, `partial_coverage` 10,209, `broad_piece` 2,881 (by an approximate estimate of the excess length: 1,000 genes under 5 kb, 1,877 between 5 and 20 kb, 4 between 20 and 100 kb, none over 100 kb), `reference_only` 1,743 (mostly in blocks of consecutive genes, for example 94 genes over 587 kb on Chr12), `protein_problem` 13, `large_piece` 1.

**Confidence tiers.** Of the 157,428 high-impact variants:

| Tier | Variants | Share |
|------|----------|-------|
| `high` (2 or more samples) | 44,802 | 28.5% |
| `medium` | 64,468 | 40.9% |
| `low` (private indel in an `indel_excess` sample) | 48,158 | 30.6% |

2,204 of the 44,802 `high` variants are `reference_like`. Two samples have an excess of private indels per private SNV (Os125827RS1 at 51.9 per 100, Os125619RS1 at 19.0, against a median of 8.7); one has an excess of private SNVs (Os127652RS1, 160,088 against a median of 37,878) with an ordinary indel balance, which fits a distinct lineage.

**Gene table.** 30,976 genes have a high-impact variant in at least one sample; 16,948 have a clade-level variant shared by 2 or more samples (`H`). The number of samples sharing a variant has a second peak at 8, and the number of high-tier variants per sample splits the accessions into two groups of 8 and 4, the same split as in their total variant counts.

**Sanity checks against the patterns the GrAnnoT paper reports.** Substitutions fall most often on codon position 3 (31.2%, 27.4% and 41.3% on positions 1, 2 and 3), and indels in the CDS are in frame more often than intron indels (22.4% against 14.6% are multiples of 3).

---

## Validation

The test suite has more than 1,000 tests. They cover:

- a toy graph with 15 hand-labelled variants (positions, alleles, carriers, consequences and protein changes), every protein label re-derived from plain translation;
- 3,600 random multi-exon genes on both strands against a naive rebuild of the protein, and 3,000 random substitutions against a naive whole-frame classifier;
- every haplotype rebuilt from its variants on 23,000 random graphs;
- seven random chromosomes (280 genes, both strands, sparse and dense indels): fetching each gene's region through gfaidx gives exactly the tables of analysing the whole chromosome, with one or several workers;
- eight rice genes on four chromosomes and both strands: the gfaidx pieces equal the project's own extraction in variants, consequences and number of segments.

---

## Limitations

- **The tiers are labels built from the graph alone.** They say how much independent support a variant has, not whether it is real. Why two samples have an excess of private indels (assembly error, alignment error or biology) cannot be settled from the graph; the reads or the assembly methods would show it. "Private" is relative to the 12 samples, so the tiers depend on the sample set.
- **Gene counts cover all 55,986 loci, which include transposon-related genes.** RGAP lists 16,941 of them as TE-related. A keyword match on the gene notes (15,848 genes, not validated against RGAP's list) put about 60% of the high-impact variants in them. Quote loss-of-function gene counts for the non-TE genes only after separating the two classes with RGAP's own list (`osa1_r7.te_related_models.pep.fa.gz`).
- **`reference_only` genes (3.1%) have no comparison.** Zero variants there means unknown.
- **`fallback_alignment` genes (20.5%).** Some indels could not be left-aligned past a neighbour; their alleles are right but their position may differ by a few bases.
- **Variants carried by 11 or 12 of the 12 other samples** (`reference_like`) describe the reference, not the other accessions.
- Only the rice graph has been run end to end. The reference sample must be named in the GFA header. gfaidx runs on Linux and macOS only.
- Not done: the visual page per gene (CP-10) and the cross-check against GrAnnoT's own output (CP-7).

---

## Checkpoints

The project advances in tagged checkpoints (`git tag`); each one is tested, documented in `docs/` and pushed.

This repository starts at version 0.12.1. The tags `cp-0` to `cp-12` and the commits behind them stay in the development repository; the checkpoint scripts in `scripts/` need those tags and do not run here.

| Tag | What it added |
|-----|---------------|
| `cp-0` | Scaffold |
| `cp-1` | GrAnnoT assessment and checkpoint plan |
| `cp-2` | Toy test set with hand-labelled truth, download script |
| `cp-4` | Parser prototype: `inspect`, `overlap`, `subset` |
| `cp-5` | Real rice graph inspected; a `+` and a `-` gene match the genome FASTA |
| `cp-6` | Plant test set cut from the rice graph and committed |
| `cp-8` | `variants`: bubbles to variants, with location in the gene |
| `cp-9` | Protein consequences per transcript and per haplotype |
| `cp-11` | Genome-wide `genome` command on a gfaidx index, with per-gene quality flags |
| **`cp-12`** | **Confidence tiers, reference-like label, gene x sample table** |

---

## Contributing

Bug reports, questions and pull requests are welcome; please read the [Code of Conduct](CODE_OF_CONDUCT.md) first.

1. Open an issue describing the problem or the change.
2. Fork the repository and make a branch from `main`.
3. `pip install -e ".[dev]"` and make `python -m pytest -q` pass. New behaviour needs a test; a result that is compared with the genome or with an
   independent method is worth more than one compared with itself.
4. Add a line under `[Unreleased]` in [CHANGELOG.md](CHANGELOG.md).
5. Keep everything portable: no absolute local paths, user or host names, or credentials in code, scripts, docs or tests
   (`tests/test_portability.py` checks this). Defaults are relative to the repository root; settings that come from the environment carry a
   project prefix (`GENE_*`, `RICETEST_*`, `PAG_*`).

[AAGI_COMPLIANCE.md](AAGI_COMPLIANCE.md) records how the repository stands against the AAGI-AUS repository guidelines, including what is still open.

---

## License

PanAnnoGraph is released under the [BSD 3-Clause License](LICENSE). Copyright (c) 2026, Kristina Gagalova.

The licence covers the code and documentation. The two small rice test pieces in `tests/fixtures/rice_mini/` are cut from the GrAnnoT rice dataset
and keep its terms (CC BY 4.0, attribution in [tests/fixtures/rice_mini/NOTICE.md](tests/fixtures/rice_mini/NOTICE.md)). gfaidx (MIT licence) is used as
an external program and is not bundled. No code from GrAnnoT (GPLv3) is used.

---

## Citation

If you use PanAnnoGraph in your work, please cite:

Please also cite the data and the tools it builds on:

- GrAnnoT: Marthe N, Zytnicki M, Sabot F (2025) GrAnnoT, a tool for efficient and reliable annotation transfer through pangenome graph. *PEER Community Journal* 5: e133
- The rice graph and annotation: Marthe N, Sabot F (2025) *Data used for the analysis described in GrAnnoT paper*. DataSuds, V6, [doi:10.23708/DO1RTF](https://doi.org/10.23708/DO1RTF) (CC BY 4.0)
- gfaidx: Dabbaghie & Steinegger, *Efficient genome graphs indexing, querying and visualization with gfaidx and gfaidx-viz*, bioRxiv 2026, [doi:10.64898/2026.11.15.766357](https://doi.org/10.64898/2026.11.15.766357)
- Minigraph-Cactus: [github.com/ComparativeGenomicsToolkit/cactus](https://github.com/ComparativeGenomicsToolkit/cactus)

---

## Authors

Kristina K. Gagalova, Mark Derbyshire
Research Fellow, School of Molecular and Life Sciences, Curtin University
kristina.gagalova@curtin.edu.au
