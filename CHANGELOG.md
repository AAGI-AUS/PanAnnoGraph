# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

Until 1.0.0 the minor version follows the checkpoints: version `0.N.0` is the git tag `cp-N` (`cp-0` is `0.0.1`).
A patch version (`0.N.P`) carries changes made after a checkpoint that do not add a checkpoint.
Checkpoints 3, 7 and 10 have no entry: 3 was a check on the VM, 7 (cross-check against GrAnnoT) was deferred, and 10 (visual page) is not built.

## [Unreleased]

## [0.12.1] - 2026-12-01

### Added
- `LICENSE` (BSD 3-Clause), `CODE_OF_CONDUCT.md` (Contributor Covenant 2.0), this changelog and `AAGI_COMPLIANCE.md`, a checklist
  against the AAGI-AUS repository guidelines that states the gaps as well as the items met.
- README rewritten in the structure of PanAnnoGraph-genes-scaf, with the logo, a Contributing section and a License section.
- `tests/test_portability.py`: fails if a tracked text file contains an absolute local path, a user or host name, or a credential.
- Author and date lines at the top of every script; attribution for the test pieces cut from the GrAnnoT rice dataset
  (`tests/fixtures/rice_mini/NOTICE.md`).
- A rule against local paths and credentials in `AGENTS.md`; `.env`, key files and `.venv-*/` in `.gitignore`.

### Changed
- The environment variables that the scripts read now carry a project prefix (`RICETEST_*`, `PAG_*`) so they cannot collide with a
  user's own variables; the defaults are unchanged.
- The apply scripts no longer put a fixed directory on `PATH`: set `GFAIDX_DIR` if gfaidx is not already on `PATH`.
- `docs/GFAIDX.md`, `docs/READING_VARIANTS.md` and `docs/GRANNOT_ASSESSMENT.md` no longer use paths from the author's machines.
- `docs/DECISIONS.md` no longer names the login and host of the test VM.
- `docs/PROGRESS.md` and `AGENTS.md` brought up to date (they still said that no code had been written and that the goal was not fixed).
- `pyproject.toml`: version, description, license and author.
- The `--jobs` help text no longer names a particular machine.

### Fixed
- `scripts/apply_cp5.sh` wrote its check output to the shared temporary directory; it now writes under `results/`.

### Removed
- `setup_repo.ps1`, a one-time scaffold script whose header named a path on a Windows machine.

## [0.12.0] - 2026-12-01 (cp-12)

### Added
- `scripts/confidence_tiers.py`: per-sample quality (`sample_quality.tsv`), a confidence tier for every high-impact variant
  (`high_impact_tiers.tsv`), a `reference_like` label for variants that describe the reference rather than the other accessions, and a
  gene x sample table (`gene_lof_matrix.tsv`).
- `scripts/indel_context.py` and `scripts/private_indels.py`: checks on private 1-bp indels (homopolymer context, clustering).
- `docs/CONFIDENCE.md`: the evidence behind the tiers.

### Changed
- Tier rule version 2: an excess of private SNVs no longer lowers a variant's tier; only an excess of private indels over private
  SNVs does (D-031). `--strict` restores the first version.

### Fixed
- The first tier analysis compared frameshifts, which are indels, with all variants; the baseline is now matched (D-031).

## [0.11.0] - 2026-12-01 (cp-11)

### Added
- `genome` command: every gene of a GFF3, in parallel, from a gfaidx index (or from a small GFA with `--gfa`). Writes `genes.tsv`,
  `variants.tsv`, `effects.tsv`, `haplotypes.tsv` and `summary.txt`, with a quality record and flags per gene.
- `analysis.py`: the per-gene analysis shared by `variants` and `genome`.
- gfaidx as the region source (`docs/GFAIDX.md`) and `scripts/gene.sh` for one gene in seconds.
- Tests: seven random chromosomes compared region by region with the whole-chromosome analysis (`tests/test_genome_stress.py`),
  the toy truth table through the genome command, and one and several workers giving identical files.
- `docs/READING_GENOME.md`.

### Changed
- The `variants` command uses the shared analysis (its output is unchanged).
- `--haplotype_gap 10kb` is the default: without it two rice genes got stretches 63 to 64 times too long.

### Fixed
- `scripts/gene.sh` read generic environment variables (`OUT`, `IDX`) and could write to the wrong directory; its settings are now `GENE_*`.
- Variant ids in the genome output are numbered by position inside the gene, so they do not depend on the flank fetched.

## [0.9.0] - 2026-12-01 (cp-9)

### Added
- Protein consequence classifier (`consequence.py`) with splice terms and the reading frame (`models.py`): per transcript and per haplotype.
- `--effects` and `--haplotypes` outputs, consequence and protein columns, a "Reference proteins" check, `docs/READING_CONSEQUENCES.md`.
- Tests: 15 toy truth variants, 3,600 random multi-exon genes on both strands, 3,000 random substitutions.

### Fixed
- Toy truth label of the 1 bp deletion: `p.Gly6fs` is `p.Phe7Serfs` (a frameshift is named from the first changed residue).
- A crash on random sequence with an internal stop in frame; a hand-made transcript had no position map.

## [0.8.0] - 2026-11-30 (cp-8)

### Added
- `variants` command (`variants.py`, `models.py`): variants from the graph's bubbles, with their place in the gene; `docs/READING_VARIANTS.md`.
- Tests: the toy truth table reproduced exactly; every haplotype rebuilt from its called variants on about 23,000 random graphs.

### Fixed
- A left-aligned insertion could slide across a base changed by the same haplotype; two insertions could land on one coordinate and lose their
  order. Both now fall back to a safe alignment.

## [0.6.0] - 2026-11-30 (cp-6)

### Added
- `tests/fixtures/rice_mini`: two rice genes cut from the real graph (36 KB each), with guard tests.

## [0.5.0] - 2026-11-30 (cp-5)

### Added
- Checks on the real rice graph: reference sample read from the header (`IRGSP`), 13 samples and 743 walks, every walk's length equal to
  the sum of its segments; a `+` and a `-` gene equal the genome FASTA.

### Changed
- `inspect` prints the reference from the header; `subset` prints only the walks that hit and keeps the source header.

## [0.4.0] - 2026-11-30 (cp-4)

### Added
- Parser prototype (`gfa.py`, `coords.py`, `gff3.py`, `region.py`, `fasta.py`, `cli.py`) with `inspect`, `overlap` and `subset`.

### Fixed
- `inspect --gff` returned exit code 0 even when GFF3 sequence names were missing from the walks.

## [0.2.0] - 2026-11-30 (cp-2)

### Added
- Toy test set with hand-labelled truth, `data/download_data.py` (resumable, checksum-verified) and its tests.

## [0.1.0] - 2026-11-30 (cp-1)

### Added
- Assessment of GrAnnoT (used as an external tool; our own code is written from scratch) and the checkpoint plan.

## [0.0.1] - 2026-11-30 (cp-0)

### Added
- Scaffold: agent files, docs and project layout.

---

## How to Maintain This Changelog

1. **Add entries** under `[Unreleased]` as you develop features.
2. **Before a release**, move them under a new version heading with the date.
3. **Use these categories:** Added, Changed, Fixed, Deprecated, Removed, Security.
4. **Version numbers** follow Semantic Versioning: MAJOR for incompatible changes, MINOR for added functionality, PATCH for fixes.
   While the version is below 1.0.0 a new checkpoint raises the minor version.
5. Update `version` in `pyproject.toml` and tag the release (`git tag -a v0.12.1 -m "..."`).

**Previous versions:** this repository starts at 0.12.1. Versions 0.0.1 to 0.12.0 (tags `cp-0` to `cp-12`) are described above; their commits stay in the development repository. Releases from 0.12.1 on are tagged `vX.Y.Z`.
