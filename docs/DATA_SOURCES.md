# Data sources

## GrAnnoT rice dataset

- Repository: DataSuds (IRD). Dataset: "Data used for the analysis described in GrAnnoT paper"
- DOI: https://doi.org/10.23708/DO1RTF
- Browse: https://dataverse.ird.fr/dataverse/grannotdata
- Paper: Marthe N., Zytnicki M., Sabot F. (2025) GrAnnoT. PEER Community Journal 5: e133.
  https://doi.org/10.24072/pcjournal.651
- Tool repo: https://forge.ird.fr/diade/dynadiv/grannot

### Listed in the dataset's rice folder (from the dataset's own description)

- `RiceGraph_MGC.gfa`
- `RiceGraph_MGC_paths.gfa`
- `RiceGraph_MGC_refOs127652RS1.gfa`
- `nb_allFeatures.gff3` (annotation, from the Rice Genome Annotation Project, https://rice.uga.edu/)
- `nb_allFeatures.fa`, `nb_allFeatures_renamed_filter.bed`, `nb_allFeatures_renamepath_annotate.gff3`
- `GCA_009830595.1_AzucenaRS1_genomic.fna`, `TIGRv7_ok.fasta`, `TIGRv7_ok.genome`
- `refpath_odgi`, `refpath_vg`
- `grannot_analysis_command_lines.txt` (top level; exact commands used in the paper)

The graph was built from 12 Asian rice genomes plus the Nipponbare reference. The 12 genome
sequences themselves are **not** in the dataset (see Zhou et al. 2020, doi:10.1038/s41597-020-0438-2).

### GrAnnoT input requirements (from its README / paper)

- GFA 1.1, nodes without overlap
- `W` or `P` lines present (use `-gfa full` with Minigraph-Cactus)
- For `P` lines, names like `IRGSP#0#Chr1` (genome#haplotype#chromosome)
- GFF sequence names (column 1) must match the walk sequence names

### UNVERIFIED (check before relying on any of this)

- [ ] File sizes of each GFA
- [ ] Which GFA has `W` lines vs `P` lines vs neither
- [ ] Whether the graph is whole-genome or a subset
- [ ] Whether `nb_allFeatures.gff3` is genome-wide or a subset
- [ ] Exact sample / sequence naming in the walks
- [ ] Licence / terms of reuse for the dataset

## How to download

Download via the dataset page (DOI above) into `data/raw/rice/`. Record what you got
(filenames, sizes, checksums) in the table below.

| File | Size | md5 | Date downloaded | Notes |
|---|---|---|---|---|
| | | | | |

## File sizes (from the dataset page JSON, V6, 2025-10-29)

| File | Bytes | About |
|---|---|---|
| `RiceGraph_MGC_paths.gfa` | 4,580,346,040 | 4.3 GiB |
| `AzucenaRS1.fna` | 386,343,438 | 368 MiB |

Sizes of `RiceGraph_MGC.gfa` and the rest were not given. The dataset description says the
`_paths` file was made from `RiceGraph_MGC.gfa` by converting walks into paths, which suggests
`RiceGraph_MGC.gfa` has `W` lines. Still UNVERIFIED until we run `grep` on the real file.
The reference used to build the graph is Nipponbare (IRGSP-1.0).

## Downloading (CP-2)

Use `data/download_data.py` (see `data/README.md`). Always run `--list` first and compare with the names above.
After a download, paste the contents of `data/raw/rice/MANIFEST.tsv` into the table in "How to download".
Also unverified: names and locations of GrAnnoT's published outputs in doi:10.23708/RRSKRA.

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
