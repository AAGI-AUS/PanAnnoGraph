# Decision log

Format: ID, date, status, decision, reason.

## D-001: Implementation language
- Date: 2026-11-30
- Status: **Proposed, needs confirmation**
- Decision: Python 3.10+.
- Reason: GrAnnoT (the tool the dataset comes from) is Python; pangenome ecosystem has good Python support.
- Open: the user has not yet stated a language preference.

## D-002: End goal of the project
- Date: 2026-11-30
- Status: **Open**
- Candidates: (a) parse graph + annotate nodes, (b) reproduce/extend GrAnnoT-style annotation transfer
  between embedded genomes, (c) visualisation, (d) presence/absence analysis of genes.
- Needs: user to say what the downstream use of the annotation is.

## D-003: Dataset choice
- Date: 2026-11-30
- Status: Accepted
- Decision: Use the GrAnnoT rice data (DataSuds, DOI 10.23708/DO1RTF).
- Reason: Minigraph-Cactus-built plant graph with a GFF3 annotation in the same dataset.
- Alternative rejected: Arabidopsis 93-assembly graph (built with PGGB, not Minigraph-Cactus).

## D-004: Data not committed to git
- Date: 2026-11-30
- Status: Accepted
- Decision: Data is git-ignored; obtained via instructions in `docs/DATA_SOURCES.md`.
- Reason: Graphs are large; keeps the repo small and avoids redistributing data.

## D-005: Minimum Python version
- Date: 2026-11-30
- Status: Accepted
- Decision: Python 3.10+ (was 3.11+).
- Reason: The Nectar test VM ships Python 3.10.12, and nothing in the project needs 3.11 features.

## D-006: GrAnnoT is an external tool, not a dependency we copy from
- Date: 2026-11-30
- Status: Accepted
- Decision: Run GrAnnoT as a separate program for annotation projection and cross-checks. Write our
  own S/W parser, bubble-based variant extraction and consequence classifier.
- Reason: GrAnnoT reports node-level variants, not synonymous/missense/stop classes, and has no
  documented library API. See `docs/GRANNOT_ASSESSMENT.md`.

## D-007: No GrAnnoT code copied until licence is confirmed
- Date: 2026-11-30
- Status: Accepted
- Reason: The paper says GPLv3; the README tail we read says MIT. Check `LICENSE` in the GrAnnoT repo.

## D-008: Take reference sequence from the graph
- Date: 2026-11-30
- Status: Proposed
- Decision: Build reference CDS sequences from the reference walk and `S` lines, so no separate
  Nipponbare FASTA is needed. Verify with the CDS translation sanity check in `docs/CHECKPOINTS.md`.

## D-009: Toy test set with hand-labelled truth comes before real data
- Date: 2026-11-30
- Status: Accepted
- Decision: Develop the parser and classifier against `tests/fixtures/toy/`, whose expected consequences are
  written by hand (and checked in the generator against an independent translation). Real rice data comes second.
- Reason: The real graph is large and its names are not yet verified; a small truth table lets us find our own bugs.

## D-010: We write our own parser, mirroring GrAnnoT's conventions
- Date: 2026-11-30
- Status: Accepted
- Decision: Sample = `W` field 2; explicit haplotype handling; cache of node start/stop per walk.
- Reason: Comparable outputs without copying GPL code. Supersedes the "reuse the parser" idea in D-006.

## D-007 update
- GrAnnoT's paper states GPLv3 (final article and preprints); the README "MIT" line looks stale. Treat as GPLv3.

## D-011: Download script design
- Date: 2026-11-30
- Status: Accepted
- Decision: Standard library only, lists before downloading, resumable, checksum-verified, `MANIFEST.tsv`,
  files saved flat unless `--keep-dirs`, `--yes` required above 1 GiB.
- Open: Dataverse JSON layout not yet confirmed against the live server.

## D-012: Plants only for test data
- Date: 2026-11-30
- Status: Accepted
- Decision: No bacterial or human data. Real tests use rice; the toy set imitates a plant gene (introns, UTRs, both strands).
- Reason: The goal is plant gene models; bacterial genes have no introns, so they would not exercise the exon logic.

## D-013: The plant test set is cut from the rice graph with `subset`
- Date: 2026-11-30
- Status: Accepted
- Decision: Download the 4.1 GiB graph once, cut a few genes (+/- 1 kb) into `tests/fixtures/rice_mini/`, commit those.
- Reason: No small plant graph exists in the dataset; committed pieces keep tests fast and independent of the big file.

## D-014: Sequence-name matching never guesses
- Date: 2026-11-30
- Status: Accepted
- Decision: Exact match first; otherwise a normalised match (`Chr01` = `chr1`) only if it is unique, and it is reported.
  Ambiguous or missing names are an error that `inspect --gff` shows up front.
- Reason: Silent name mismatches produce empty results that look like biology.

## D-015: `subset` takes the densest cluster of hits as a haplotype's piece
- Date: 2026-11-30
- Status: Accepted (prototype)
- Decision: Locate a haplotype's piece as the first-to-last hit of the densest cluster on the reference region's segments;
  warn when a walk hits in several far-apart places.
- Reason: Simple and checkable; duplications and rearrangements need review rather than a silent choice.

## D-016: A sample can have several pieces in one region
- Date: 2026-11-30
- Status: Proposed
- Evidence: in the real graph Os125827RS1 passes through the region twice, as its chromosome 1 and as contig Ctg558 (14 walks from 13 samples).
- Decision: keep every piece, labelled with its contig name; never merge. When a sample has a chromosome-level piece and contig
  pieces, call the sample's allele from the chromosome piece and list the contig pieces as extra copies.
- Reason: a second piece may be a redundant contig or a real duplicate; that must be visible, not averaged away.

## D-017: GrAnnoT cross-check is deferred
- Date: 2026-11-30
- Status: Accepted
- Decision: Build our own variant extraction first (CP-8); install and run GrAnnoT later as a comparison (CP-7).
- Reason: the plant test pieces and the paper's Azucena insertion already give us a target; GrAnnoT needs bedtools and a long run.

## D-018: The genome-wide run must be a single pass
- Date: 2026-11-30
- Status: Accepted
- Evidence: `overlap` takes 52 s per gene and `subset` about 4 min for 2 genes; 55,986 genes one by one would take months.
- Decision: CP-11 reads the graph once, for all genes at once (the same idea as `extract_regions`, with all regions loaded).

## D-019: Variants come from anchors and bubbles, normalised against the reference only
- Date: 2026-11-30
- Status: Accepted
- Decision: Anchors are oriented segments unique in both walks; keep the longest same-order run; each stretch between anchors is a
  bubble; equal-length bubbles are split at matching bases; other bubbles are trimmed and indels left-aligned on the reference.
- Reason: the same event then has the same coordinates in every haplotype, so carriers merge. Verified on random graphs.

## D-020: Fallback alignment when left-aligning would cross a neighbour
- Date: 2026-11-30
- Status: Accepted
- Decision: If a left-aligned indel would start before the end of an earlier variant of the same haplotype, or land on the same
  coordinate as an earlier insertion, use a local alignment for that haplotype and record a note.
- Reason: found by random testing (insertions sliding over a changed base, and same-point insertions losing their order).
  The result is always correct for that haplotype; only the representation can differ between haplotypes.

## D-021: Location is derived from exons and CDS, per transcript
- Date: 2026-11-30
- Status: Accepted
- Decision: UTR = exon minus CDS (5' or 3' by strand); intron = gap between exons; when isoforms disagree the table shows
  `transcript:class` for each. UTR features in the file are not trusted (only about two thirds of transcripts have them).
- Reason: rice annotation facts in `docs/DATA_SOURCES.md`; checked base by base against the toy's explicit UTR features.

## D-022: Frameshifts are named from the first changed amino acid; one truth label corrected
- Date: 2026-12-01
- Status: Accepted
- Decision: `p.Phe7Serfs`, not `p.Gly6fs`. The deleted base lies in codon 6 (GGA>GGT, still Gly); the first residue that changes is 7.
- Reason: HGVS names a frameshift from the first changed residue. The earlier hand label used the codon containing the deletion. The fixture
  generator now re-derives every protein label from plain translation.

## D-023: A variant is a haplotype of one; haplotypes are read together
- Date: 2026-12-01
- Status: Accepted
- Decision: One function classifies any set of variants on a transcript. Per-variant answers come from one-variant sets; per-haplotype answers
  from everything a piece carries. Isoforms are reported per transcript, combined as `tx:value;tx:value` only when they disagree.
- Reason: two non-adjacent changes in one codon can give a residue neither gives alone (AAA Lys: Gln + Asn alone, His together).

## D-024: Consequence terms and what is not distinguished
- Date: 2026-12-01
- Status: Accepted
- Decision: Sequence Ontology terms in the order of the Ensembl VEP ranking. Splice donor/acceptor = first/last 2 intron bases in the direction
  of transcription; splice region = 3 exon bases or intron bases 3-8. Upstream and downstream are not told apart from `intergenic_variant`.
  A stop_lost does not work out how far the protein extends. A variant crossing the CDS edge is `coding_sequence_variant` with protein `?`.
- Reason: keep every call checkable; say "not worked out" rather than guess.

## D-025: Bad annotations must not crash the classifier
- Date: 2026-12-01
- Status: Accepted
- Decision: A transcript whose reference CDS has no start, an internal stop or a length not divisible by 3 is flagged `PROBLEM` in the report and
  still classified; an edit after the first stop of the reference reading frame is `coding_sequence_variant`.
- Reason: found by random testing on sequence with stops in frame; real annotations contain pseudogenes.

## D-026: Genes are fetched from a gfaidx index, not cut by our own pass over the graph
- Date: 2026-12-01
- Status: Accepted
- Decision: `gfaidx get_region` supplies each gene's piece (MIT licence, static Linux binary). Our own `subset` stays for making small test pieces.
- Reason: 66 ms per gene against 3 min 52 s; 1,999 genes in 2.2 s on 32 cores; an independent tool agreed with our own extraction on 8 rice genes, on the
  toy graph and on random chromosomes. Cost: an 8.5 minute, 2.5 GB index, once.

## D-027: gfaidx runs with `--haplotype_gap 10kb`
- Date: 2026-12-01
- Status: Accepted
- Decision: the default is 10kb (`--gap`); `none` turns it off. Every gene gets a `span_ratio` and a `broad_piece` flag above 2.
- Reason: without it two rice genes had a haplotype stretch 63 to 64 times the reference (424 kb for a 6.7 kb locus). With it the ratio was 1.0.
  One gene (LOC_Os04g16200) stays at 2.8 with the option, probably a real 16 kb insertion; the flag exists to surface such cases.

## D-028: The genome-wide run is gene by gene, in parallel, not one streaming pass
- Date: 2026-12-01
- Status: Accepted (supersedes the streaming plan of D-018; D-018's reason still holds and is met by indexing the graph once)
- Decision: read the annotation once, then fetch and analyse each gene in a worker process; results are written in annotation order, so the files do
  not depend on the number of workers. A gene that fails is recorded and skipped.
- Reason: simpler, restartable, and the same code as the one-gene path. Measured: the fetch is not the bottleneck.

## D-029: Missing evidence is flagged, not reported as "no variants"
- Date: 2026-12-01
- Status: Accepted
- Decision: a gene with no haplotype besides the reference (ChrSy, ChrUn) is `reference_only`; a transposon-like gene with no exons is
  `no_transcript_model`; variants carried by a single piece are counted separately for high-impact classes.
- Reason: zero variants must not be read as conservation when nothing was compared; single-piece frameshifts are the likeliest assembly errors.

## D-030: High-impact variants are labelled by confidence, not removed
- Date: 2026-12-01
- Status: Accepted
- Decision: tier `high` = carried by two or more samples; `low` = private to one sample that has an excess of private indels per private SNV (for
  indels) or of private SNVs (any variant), judged against the cohort median; `medium` = other private variants. See docs/CONFIDENCE.md.
- Reason: 72% of high-impact variants are carried by one piece (37.5% of all variants), 68% of them come from three of twelve samples, and the
  indel-to-SNV balance of private variants differs 12-fold between samples. Homopolymer context and clustering did not explain it, so the rule is
  built on sharing and on per-sample measures. The graph cannot show whether those variants are errors; reads would.

## D-031: An excess of private SNVs no longer lowers a variant's tier
- Date: 2026-12-01
- Status: Accepted (revises D-030; `--strict` keeps the old rule)
- Decision: `low` = a private indel in a sample with an excess of private indels per private SNV. Every other private variant is `medium` and carries its
  sample's flags in `sample_flags`. High-impact variants carried by 11 or 12 of the 12 other samples are probably features of the reference.
- Reason: the shared set splits the samples into two clades (about 8 and 4); Os127652RS1 has four times the private SNVs but an ordinary indel balance and
  shares fewer of its clade's variants, which fits a distinct lineage and not a noisy assembly. Isolation inflates SNVs and indels together. The comparison
  that said private loss-of-function variants were twice as common as expected used the wrong baseline: with matched baselines the enrichment is 1.3 to 1.6
  times in every class, which selection can explain.

## D-032: Reference-like variants are labelled; the gene-by-sample table is the end product
- Date: 2026-12-01
- Status: Accepted
- Decision: a shared variant carried by all but one of the other samples is `reference_like`; `gene_lof_matrix.tsv` shows, per gene and sample, the best evidence
  (H shared, R reference-like only, M private ordinary, L private in an indel_excess sample).
- Reason: 2,204 of the 44,802 shared high-impact variants (4.9%) are carried by 11 or 12 of the 12 samples; they say the reference differs, not that the other
  accessions lost a function. A per-gene, per-sample table with its evidence level is what an analysis needs.

## D-034: BSD 3-Clause licence, governance files, and no local details in the repository
- Date: 2026-12-01
- Status: Accepted
- Decision: the code is released under the BSD 3-Clause License (the text used by AAGI-AUS/3dmol-viewer-ccdm). The repository carries CODE_OF_CONDUCT.md
  (Contributor Covenant 2.0), CHANGELOG.md (Keep a Changelog and Semantic Versioning: version 0.N.0 is the tag cp-N) and AAGI_COMPLIANCE.md, which states
  the gaps as well as the items met. Code, scripts, docs and tests contain no absolute local paths, host or user names or credentials; defaults are relative
  to the repository root and settings read from the environment carry a project prefix (GENE_*, RICETEST_*, PAG_*). tests/test_portability.py enforces it.
- Reason: the AAGI-AUS repository guidelines; examples with a user's own directories do not work for anyone else; a generic variable name (OUT, IDX) already
  made a script write to the wrong directory; the rice test pieces come from a CC BY 4.0 dataset and need attribution.
