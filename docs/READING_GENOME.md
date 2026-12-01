# Reading the genome-wide output (CP-11)

```bash
python -m panannograph genome data/raw/rice/nb_allFeatures.gff3 --index data/indexed/rice.indexed.gfa.gz \
    --ref-sample IRGSP --ref-fasta data/raw/rice/IRGSP_nipponbare.fasta --outdir results/genome --jobs 32
```

Every `gene` in the annotation is fetched from the index (gene body plus `--pad` 1,000 bases), analysed, and written. Genes are independent: one that
fails is recorded in `genes.tsv` (flag `failed`, reason in `error`) and the run goes on. Small graphs can be given whole with `--gfa` instead of `--index`.
Useful selectors: `--chroms Chr1,Chr2`, `--genes FILE` (one ID per line), `--limit N`, `--types gene`.

## Files

| File | One row per | Same columns as |
|---|---|---|
| `genes.tsv` | gene (quality record, below) | |
| `variants.tsv` | variant inside a gene | `variants --out`, plus `gene` first |
| `effects.tsv` | variant and transcript | `variants --effects`, plus `gene` |
| `haplotypes.tsv` | haplotype piece and coding transcript | `variants --haplotypes`, plus `gene` |
| `summary.txt` | the totals printed at the end | |

The variant key is `(gene, chrom, start1, ref, alt)`. The `id` (V0001, ...) is numbered by position inside the gene, so it does not depend on the
flank. Genes are listed in annotation order, whatever the number of workers (tested: 1 and 4 workers give identical files).

## `genes.tsv`

`gene chrom start1 end1 strand n_transcripts n_coding_transcripts proteins_ok proteins_problem protein_problems n_pieces n_samples n_segments span_ratio
n_variants n_snv n_indel n_coding_variants n_missense n_synonymous n_high_impact n_high_single_piece n_partial_pieces flags fetch_ms analysis_ms error`

- `n_pieces` counts haplotype pieces other than the reference (a sample with a chromosome and contigs has several). `0` means nothing else passes through.
- `span_ratio`: the longest other piece, in bases, divided by the reference piece. Near 1 is normal; gfaidx's broad-stretch problem showed as 63.
- `n_high_impact`: variants whose worst consequence is frameshift, stop gained, stop lost, start lost, or a splice donor or acceptor.
  `n_high_single_piece`: of those, the ones carried by exactly one piece. These are the first to doubt: a single contig with a 1 bp insertion in an A-run
  can be an assembly error rather than variation.
- A variant's consequence is the worst across the gene's transcripts.

## Flags

| Flag | Meaning | What to do |
|---|---|---|
| `reference_only` | no haplotype but the reference passes through | zero variants means unknown, not conserved |
| `broad_piece` | `span_ratio` above `--max-ratio` (default 2) | one haplotype's stretch is far longer than the gene; the calls there may be wrong |
| `large_piece` | more than `--large-segments` (default 5,000) segments | complex locus, or a broad stretch |
| `ref_mismatch` | graph reference differs from the FASTA over the gene | do not trust the gene; tell me |
| `fasta_missing` | the FASTA has no sequence of that name | |
| `protein_problem` | a coding transcript: no start, internal stop, or length not divisible by 3 (`protein_problems` says which) | pseudogene or annotation fault |
| `no_transcript_model` | no exons, so variants are listed without consequences | transposon "genes" |
| `cds_outside_region` | CDS lies outside the fetched region | raise `--pad` |
| `partial_coverage` | some piece does not span the whole gene | |
| `multi_piece_sample` | a sample has several pieces | normal for fragmented assemblies |
| `rearranged` | shared segments appear in a different order on a haplotype | inversion, duplication or translocation |
| `fallback_alignment` | an indel could not be left-aligned past a neighbour | position may differ by a few bases |
| `failed` | fetch or analysis raised an error | see `error` |

## Quick questions (shell)

```bash
# genes whose reference protein does not translate cleanly
awk -F'\t' 'NR>1 && $9>0 {print $1, $10}' results/genome/genes.tsv | head
# how many genes carry each flag
cut -f24 results/genome/genes.tsv | tail -n +2 | tr ';' '\n' | sort | uniq -c | sort -rn
# frameshifts, stop gains/losses carried by a single piece (check these before believing them)
awk -F'\t' 'NR>1 && $22>0 {print $1, $22}' results/genome/genes.tsv | head
```
