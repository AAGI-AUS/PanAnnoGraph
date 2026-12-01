# Progress

_Last updated: 2026-12-01_

## Current status

Checkpoint cp-12 (version 0.12.1). The pipeline runs on the whole rice graph: 55,986 genes in 2 min 13 s on 32 cores, 2,597,175 variants,
protein consequences per transcript and per haplotype, quality flags per gene and a confidence tier for every high-impact variant. See
`README.md` (results and limitations), `docs/CHECKPOINTS.md` (plan and log) and `docs/CONFIDENCE.md` (evidence behind the tiers).
Open: the visual page per gene (CP-10), the cross-check against GrAnnoT (CP-7), and the items in `AAGI_COMPLIANCE.md`.

## Milestones

Superseded by the checkpoint plan in `docs/CHECKPOINTS.md` (the milestone table of the first day, M0 to M6, is in the git history).

## Next steps

1. CP-10: a visual page per gene (exons, segments, variants, one lane per haplotype).
2. Separate transposon-related genes before quoting gene counts (see "Limitations" in the README).
3. Close the open items in `AAGI_COMPLIANCE.md` (docstrings, continuous integration, visibility, the named AAGI project).

## Session log

### 2026-11-30
- Searched for a plant Minigraph-Cactus GFA 1.1 example with annotation. Chose the GrAnnoT
  rice dataset (DOI 10.23708/DO1RTF).
- Created repo scaffold and agent files.
- Nothing from the dataset has been downloaded or inspected yet.

## Blockers / open questions

None from the first day remain open; the open items are in `AAGI_COMPLIANCE.md` and `docs/CHECKPOINTS.md`.

### 2026-11-30 (CP-1)
- Assessed GrAnnoT: use it as an external tool for annotation projection and cross-checking;
  we write our own parser, variant extraction and consequence classifier. Details in
  `docs/GRANNOT_ASSESSMENT.md`. Checkpoint plan is in `docs/CHECKPOINTS.md`.
- Dataset page lists `RiceGraph_MGC_paths.gfa` at 4,580,346,040 bytes (about 4.3 GiB), so the
  rice graph is large. Check disk and RAM on the VM before downloading (CP-2).

### 2026-11-30 (CP-4)
- `data/download_data.py --list` ran on the real server: 24 files, 19.8 GiB. Profiles rewritten to the real names;
  E. coli and human data are NOT used (plants only). `rice` profile is about 4.5 GiB.
- Parser prototype in `src/panannograph/`: `gfa.py`, `coords.py`, `gff3.py`, `region.py`, `fasta.py`, `cli.py`.
  Commands: `inspect`, `overlap`, `subset` (see `docs/PARSER_NOTES.md`). 49 tests pass in the sandbox.
- `subset` cuts a small plant test set out of the real rice graph, because the dataset has no small plant graph.
- Found and fixed by tests: `inspect --gff` returned exit code 0 even when GFF3 seqids were missing from the walks.
- Next: CP-3 (you): `df -h`, download `--profile rice`. Then CP-5: `inspect` on the real graph.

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

### 2026-11-30 (CP-8)
- New: `variants` command (`variants.py`, `models.py`), `docs/READING_VARIANTS.md`, test helpers (`graphbuilder.py`).
- Toy truth table reproduced exactly (15 variants). Random graphs: every haplotype rebuilt exactly from its called variants
  (about 80,000 haplotypes over 23,000 graphs). 389 tests.
- Bugs found by the random tests and fixed: a left-aligned insertion could slide across a base changed by the same haplotype;
  two insertions could land on one coordinate and lose their order. Both now fall back to a safe alignment (about 2 % of haplotypes
  in dense random graphs; noted in the output).
- Real pieces: output in `results/variants_<gene>.txt`; the paper's Azucena +8 bp over `LOC_Os01g01050` is the check.
- Next: CP-9, the consequence classifier (synonymous / missense / stop / frameshift), per isoform and haplotype-aware.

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

### 2026-12-01 (CP-11)
- New: `gfaidx` as the way to fetch a gene's piece (docs/GFAIDX.md; index of the 4.4 GB rice graph built in 8 min 29 s; one fetch about 65 ms);
  `analysis.py` (the per-gene analysis shared by `variants` and `genome`); `genome.py` and the `genome` command; `scripts/gene.sh`;
  `docs/READING_GENOME.md`.
- Found by checking an independent tool against ours: gfaidx's default piece selection took 63 to 64 times too long a stretch of one haplotype on
  two rice genes; `--haplotype_gap 10kb` fixes it and is now the default. With it, eight rice genes gave the same variants and the same number of
  segments as our own extraction.
- Stress test: seven random chromosomes (280 genes, both strands, sparse and dense indels): region-by-region through gfaidx equals analysing the
  whole chromosome (tests/test_genome_stress.py). One and several workers give identical files.
- A script of mine read generic environment variables (OUT, IDX) and wrote to the wrong directory when the shell still had them from an earlier
  block; settings are now `GENE_*`.
- Quality record per gene (`genes.tsv`) with flags: reference_only, broad_piece, large_piece, ref_mismatch, protein_problem, ...
- Next: run it on all 55,986 genes, read the flag counts, then decide the filters for single-piece frameshifts; CP-10 (visual page) is still open.

### 2026-12-01 (governance, version 0.12.1)
- Added LICENSE (BSD 3-Clause), CODE_OF_CONDUCT.md, CHANGELOG.md and AAGI_COMPLIANCE.md; README in the structure of PanAnnoGraph-genes-scaf.
- Audit of local paths, hard-coded variables and credentials: findings and fixes are in `AAGI_COMPLIANCE.md`; `tests/test_portability.py` keeps it clean.
