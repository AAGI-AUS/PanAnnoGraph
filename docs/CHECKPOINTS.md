# Checkpoints

A checkpoint is a git commit plus an annotated tag (`cp-N`) with an acceptance test.

```bash
scripts/checkpoint.sh cp-8 "Variants from the graph match the toy truth table"
git push --follow-tags
```

Resume from any checkpoint with `git checkout cp-N`. Day-to-day notes are in `docs/PROGRESS.md`.
**Test data policy: plants only (rice). No bacterial data.** The toy set is synthetic but built like a plant gene (introns, UTRs, both strands).

| ID | Goal | Done when | Status |
|---|---|---|---|
| CP-0 | Scaffold, agent files, GitHub repo | Pushed; `pytest` passes on the VM | **Done** |
| CP-1 | Decide how to use GrAnnoT | `docs/GRANNOT_ASSESSMENT.md`; D-006, D-007 | **Done** |
| CP-2 | Toy test set and download tooling | Toy fixture with hand-labelled truth; `data/download_data.py`; tests pass | **Done** |
| CP-3 | VM check and real rice data | Rice profile downloaded; `inspect` ran on the real graph | **Done** |
| CP-4 | Parser prototype | `inspect`, `overlap`, `subset` work on the toy set | **Done** |
| CP-5 | Real rice graph inspected and checked | Reference sample known (`IRGSP`, from the header); GFF3 names match; `overlap --ref-fasta` says `== FASTA` for a `+` gene (`LOC_Os01g01050`) and a `-` gene (`LOC_Os01g01130`) | **Done** (2026-11-30) |
| CP-6 | Plant test set committed | `tests/fixtures/rice_mini/` holds the two genes; `overlap --ref-fasta` still passes on the pieces; `pytest` guards them. A third gene is added later, once the variant extractor finds one with a coding variant | **Done when `apply_cp5.sh` tags it** |
| CP-7 | GrAnnoT cross-check (optional, deferred) | GAF and a per-genome GFF3 for Azucena; compare with our output after CP-8 | Deferred |
| CP-8 | Gene-region variants from the graph | Toy: reproduces `expected_variants.tsv` exactly (15 variants, positions, alleles, carriers); every haplotype rebuilt from its variants on 23,000 random graphs; runs on the two rice pieces. The Azucena +8 bp check is reported, not required | **Built and tested on toy; rice pieces run by `apply_cp8.sh`** |
| CP-9 | Consequence classifier | Toy: all 15 consequences and protein changes match the truth table; per isoform; haplotype-aware; reference CDS of both rice genes translate cleanly (355, 332 and 407 amino acids); 6 coding SNVs of `LOC_Os01g01130` land at codon positions 3,3,3,3,3,2 | **Built and tested on toy; rice pieces run by `apply_cp9.sh`** |
| CP-10 | Visualisation | One HTML page per gene: exons, segments, variants, one lane per haplotype (the pieces come from gfaidx; `gfaidx-viz` and Bandage-NG may cover the graph part) | **Open** |
| CP-11 | Genome-wide run | `genome` command: every gene fetched from a gfaidx index (about 65 ms each, 32 in parallel), analysed in-process, one table per kind plus a one-line quality record per gene; on the toy set it reproduces the 14 labelled variants; on 7 random chromosomes (280 genes) the region-by-region run equals the whole-chromosome run; on rice it reproduces the 10 genes already verified | **Built and tested; rice check run by `apply_cp11.sh`** |

## Sanity checks to build in

- Translate every reference CDS: it should start with `M`, end at a stop, with no internal stop. Report the failing fraction.
- The reference allele from the graph must equal the base in the reference walk (and the FASTA) at that position.
- Substitutions in CDS should fall more often on codon position 3 (paper, Fig. 9); frameshift share among indels should be lowest in CDS (Fig. 8).
- Coding length of every transcript is a multiple of 3 (true for both rice genes checked so far).

## Checkpoint log

| Date | Tag | Note |
|---|---|---|
| 2026-11-30 | cp-0 | Scaffold pushed |
| 2026-11-30 | cp-1 | GrAnnoT assessment and checkpoint plan |
| 2026-11-30 | cp-2 | Toy test set, download script, tests |
| 2026-11-30 | cp-4 | Parser prototype (inspect / overlap / subset), plants-only data policy |
| 2026-11-30 | cp-5 | Real rice graph inspected; `+` and `-` genes match the genome FASTA |
| 2026-11-30 | cp-6 | Plant test set `rice_mini` (2 genes) committed and verified |
| 2026-11-30 | cp-8 | `variants` command: bubbles to variants, with location; 389 tests |
| 2026-12-01 | cp-9 | Consequence classifier: protein effect per transcript and per haplotype; about 1,030 tests |
| 2026-12-01 | cp-11 | Genome-wide `genome` command on a gfaidx index; quality flags; about 1,050 tests |
| 2026-12-01 | cp-12 | Confidence tiers v2, reference-like label, gene-by-sample table (D-030, D-031, D-032) |
