# GrAnnoT assessment

_Updated 2026-11-30 (CP-2). Sources read: GrAnnoT README and `grannot_help.md` (forge.ird.fr), the paper
(Marthe, Zytnicki & Sabot 2025, PCJ 5:e133, doi:10.24072/pcjournal.651), and the DataSuds dataset pages
(doi:10.23708/DO1RTF data, doi:10.23708/RRSKRA outputs, doi:10.23708/TW3KYV source archive)._

**What we have NOT done:** read GrAnnoT's Python source. Only its documentation and paper. The source is
archived at doi:10.23708/TW3KYV (files such as `add_features_to_graph.py`, `alignment.py`, `argparser.py`).

## What it is

A Python command-line tool that projects a GFF3 annotation of one genome embedded in a pangenome graph onto
the graph (GAF), and then onto the other embedded genomes (one GFF3 per target). It uses graph structure only.

## How it works (paper)

1. Follow each genome's path and write each node's start/stop on that genome to BED files
   (one per contig per genome).
2. `bedtools intersect` the source genome's node BEDs with its annotation to get each feature's node path (GAF).
3. For a target genome, find the feature's nodes in the target path, group them into copies, and take the first
   and last nodes as the feature ends. Everything between them (including inserted nodes) is part of the feature.
4. Filter by coverage and identity (default 80 % each). A failed gene is dropped with its exons, CDS and UTRs.

## Command line (from `grannot_help.md`)

`grannot graph.gfa annotation.gff source_genome [options]`

- **Source genome name** = the sample field of the `W` line (second column of the line), or the first
  `#`-separated part of a `P` line name. We should use the same convention.
- `-ht` / `--haplotype`: by default the haplotype field is ignored; with `-ht` haplotypes are treated separately.
  `-sh` picks the source haplotype (needs `-ht`).
- `-gaf` graph annotation as GAF; `-gff` graph annotation as GFF (README says not recommended).
- `-ann` transfer to genomes; `-t` target genomes (default: all).
- `-var` variation details, `-aln` alignments, `-pav` presence/absence matrix.
- `-cov`, `-id` thresholds (default 80).
- `-coord DIR` reuse a `seg_coord/` directory from an earlier run (BED per walk, plus `segments.txt` and `walks.txt`).
- `-o` output directory.

Requirements: GFA 1.1 with `W` or `P` lines and no overlaps; a **full** graph (`-gfa full` in Minigraph-Cactus);
Python 3.10, `bedtools`, `tqdm`. PGGB graphs are not supported.

## Fit against our goals

| Our goal | GrAnnoT | Verdict |
|---|---|---|
| Parse `S`/`W`, node coordinates on the reference | Done internally, no library API | **We write our own** (decided) |
| Overlap GFF3 with graph, split by exon | Yes | Use as cross-check |
| Variants inside a gene | Node-level insertion / deletion / substitution (`-var`) and alignments (`-aln`) | Cross-check; format unverified |
| Synonymous / missense / stop / frameshift | Not provided | **We build** |
| Troubleshoot and visualise | Text files only | **We build** |

## Licence

The paper states GPLv3, in the final article and in the preprint versions we read ("all the codes are under the
GNU GPLv3 license"). The README tail we saw said "MIT License", which looks stale. **Treat it as GPLv3.**
Consequences: run it as a separate program; do not copy or translate its code into this repo. Our parser is
written from the GFA specification and the toy fixture, not from GrAnnoT's source.

## Conventions we will mirror so outputs are comparable

- sample = `W` field 2; haplotype handled explicitly (an option, as with `-ht`)
- a cache of node start/stop per walk (their `seg_coord/`), so reruns are fast
- our variant table keyed by the same feature IDs as the GFF3

## Known limits (paper)

- Minigraph-Cactus graphs are built per chromosome: no inter-chromosomal events.
- Transposable elements and other non-syntenic sequences often cannot be transferred.
- Not transferred does not mean the gene is absent. About 14 % of rice features were not transferred to Azucena,
  mostly TEs.

## Ground truth we can get without running GrAnnoT

The results dataset (doi:10.23708/RRSKRA) appears to hold GrAnnoT's own outputs for rice (a GAF, `segments.txt`,
per-genome GFFs such as for AzucenaRS1). UNVERIFIED names and sizes; see `data/README.md`. If present they let us
check our coordinates before we install anything.

## Validation case

Paper Fig. S1: in `LOC_Os01g01050`, cv Azucena has an insertion inside the gene (about 8 bp near position 512; the
transferred gene is 4139 bp against 4131 bp in Nipponbare). Our variant caller must find it.

## Running it on the VM (later, CP-6)

```bash
sudo apt-get install -y bedtools
python3 -m venv .venv-grannot && source .venv-grannot/bin/activate
pip install tqdm
git clone https://forge.ird.fr/diade/dynadiv/grannot.git ../grannot    # URL to verify
pip install ../grannot
grannot --help
# grannot RiceGraph_MGC.gfa nb_allFeatures.gff3 <SOURCE_SAMPLE> -ann -var -aln -t AzucenaRS1 -o out/grannot
```
`<SOURCE_SAMPLE>` must be read from our `inspect` output, not guessed.
