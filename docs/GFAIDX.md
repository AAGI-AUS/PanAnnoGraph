# gfaidx: fetching a gene's piece of the graph

`gfaidx` (Dabbaghie and Steinegger, bioRxiv 2026; MIT licence; https://github.com/fawaz-dabbaghieh/gfaidx) indexes a GFA once and then
returns the sub-graph under any reference interval, with every haplotype's walk through it. We use it instead of cutting regions
ourselves: it replaced a 4-minute pass over the 4.4 GB rice graph by a fetch of about 65 ms.

## Install (Linux, no compiler needed)

```bash
# the binary can go anywhere on your PATH; $HOME/.local/bin is a common choice
mkdir -p "$HOME/.local/bin" && cd "$(mktemp -d)"
B=https://github.com/fawaz-dabbaghieh/gfaidx/releases/download/v2.3.2
curl -sLO $B/gfaidx-v2.3.2-linux-x86_64.tar.gz && curl -sLO $B/SHA256SUMS
sha256sum -c SHA256SUMS --ignore-missing
tar xzf gfaidx-v2.3.2-linux-x86_64.tar.gz && cp gfaidx-v2.3.2-linux-x86_64/gfaidx "$HOME/.local/bin/"
export PATH="$HOME/.local/bin:$PATH" && gfaidx --version
```

## Index the rice graph (once; measured 8 min 29 s, 2.5 GB of index files, in `data/indexed/`, which is git-ignored)

```bash
GFAIDX_TMP=/path/with/enough/free/space     # the index step writes and sorts large temporary files
mkdir -p data/indexed "$GFAIDX_TMP"
gfaidx index_gfa data/raw/rice/RiceGraph_MGC.gfa data/indexed/rice.indexed.gfa.gz --tmp_dir "$GFAIDX_TMP"
gfaidx index_coordinates data/indexed/rice.indexed.gfa.gz data/indexed/rice.indexed.gfa.gz.cdx --reference IRGSP
gfaidx get_region data/indexed/rice.indexed.gfa.gz --list_coordinates | head     # the sequence names to query (Chr1, ...)
```

The reference walks are chosen from the header's `RS:Z:IRGSP`. Checks that held: 743 of 743 paths, 198,266,503 steps, 16 IRGSP tracks with
14,568,740 reference steps (the figures `inspect` gave).

If gfaidx is not on `PATH`, the scripts and tests that need it say so (the gfaidx tests are skipped); the checkpoint apply scripts accept
`GFAIDX_DIR=<directory containing gfaidx>`.

## Use

One gene, in seconds: `bash scripts/gene.sh LOC_Os01g01130` (settings are `GENE_*` environment variables, see the script header).
Every gene: `python -m panannograph genome ... --index data/indexed/rice.indexed.gfa.gz` (see `docs/READING_GENOME.md`).

## What we learned (and why the defaults are what they are)

- **`--haplotype_gap 10kb` is needed.** Without it gfaidx takes everything between a haplotype's first and last matching segment. On two rice genes
  that was 424 kb and 290 kb for loci of 6.7 kb and 4.5 kb (63 to 64 times the reference), 18,339 and 13,610 segments instead of 74 and 568. With the
  option the stretches match the reference to within a few bases (ratio 1.0).
- **With the option, gfaidx's pieces equal our own.** Eight rice genes on four chromosomes and both strands: same variants, same consequences, the same
  number of graph segments in every piece (362, 114, 247, 177, 287, 16, 123, 116). `LOC_Os01g01130`: identical to our extraction (24 variants).
- **Speed.** 66 ms for one gene; 1,999 genes spread over the genome in 2.2 s with 32 parallel calls, none failed; about 56 KB per piece.
- **Random chromosomes.** Seven random chromosomes (280 genes, both strands, sparse and dense indels, 8 haplotypes): fetching each gene through
  gfaidx gives exactly the tables of analysing the whole chromosome (`tests/test_genome_stress.py`).
- **Not tested:** the default broad stretches were seen on two genes; we do not know how many of the 56k genes have a repeat that the 10 kb gap still
  merges. The `span_ratio` column and the `broad_piece` flag in `genes.tsv` exist to find them.
- Genes on `ChrSy` and `ChrUn` have one segment (ChrSy) or nine steps (ChrUn) and only IRGSP: they are flagged `reference_only`.
- `gfaidx` is Linux and macOS only. Node lookup uses 64-bit and 32-bit hashes (collisions are possible in principle); the identical results above are
  the evidence that it does not matter here.
