# How far to trust the high-impact calls (rice run of 2026-12-01)

The genome-wide run gave 2,597,175 variants in 55,986 genes. 155,053 of them are frameshift, stop gained, start lost or splice donor/acceptor (157,428 with
stop lost). Most are carried by one assembly. This note records what was measured about that, what it does and does not show, and the tier rule built from it.
Scripts: `scripts/indel_context.py`, `scripts/private_indels.py`, `scripts/confidence_tiers.py`.

## What was measured

| Measurement | Result |
|---|---|
| carried by one piece: all variants / missense and synonymous / high impact | 37.5% / 33.3% / **72.2%** |
| the three samples Os125827RS1, Os127652RS1, Os125619RS1 | carry **68%** of the high-impact singletons (76,507 of 111,999) |
| high-impact singletons per 1,000 of a sample's variants | 1.7 (OsIR64RS1) to 25.9 (Os125827RS1), 16-fold |
| CDS frameshift indels, 1 bp long: carried by several pieces / by one piece | 50.0% / 75.4% (intron indels, the neutral control: 50.4%) |
| private 1-bp indels in a run of 4 or longer, intron: several / one piece | 60.3% / 40.6% |
| same, CDS frameshift | 32.8% / 19.7% |
| private CDS frameshifts divided by private intron indels, per sample | 0.19 (Azucena), 0.20 (IR64) ... 0.98 (Os127652RS1), 1.40 (Os125619RS1) |
| private intron 1-bp indels per 100 private SNVs, per sample | median 8.7; **53.1 (Os125827RS1)**, **19.0 (Os125619RS1)**, the other ten 4.4 to 12.4 |
| private SNVs per sample | median 37,752; **160,082 (Os127652RS1)**, the other eleven 25,424 to 65,965 |
| a private variant with another variant of the same sample within 10 bp, CDS frameshift minus private SNV baseline | between -21 and +2 points: no excess clustering |

## What it shows, and what it does not

- Independent assemblies do not share errors, so a variant carried by two or more samples is not the error of one assembly.
- The excess of private high-impact variants is not spread evenly. Two samples (Os125827RS1, Os125619RS1) have far more private indels per private SNV than the
  rest, so their problem is specific to indels; Os127652RS1 has about four times the private SNVs of the median sample with an ordinary indel balance
  (a more divergent accession, or a noisier assembly; the data cannot say which).
- **Homopolymer errors do not explain it.** Private indels sit in long runs less often than shared ones, and the three samples have the lowest shares.
  A rule "private 1-bp indel in a homopolymer" would flag the wrong variants.
- **Misalignment clusters do not explain it either**: private frameshifts are not more clustered than private SNVs (a small excess at 50 bp for two samples).
- In the cleanest samples (IR64, Azucena, Os127518RS1, Os117425RS1) private CDS frameshifts are rare relative to intron indels, as selection predicts. In the
  others they are not depleted, which real variation would show. This points to artefacts in those samples; it is not proof.
- It cannot be settled from the graph. Mapping long reads of the suspect accessions to their own assemblies, or looking at the assembly method and contig
  counts, would. Until then the tiers are labels, not verdicts.

## What the shared set shows (first tier run)

Version 1 of the rule gave: high 44,802 (28%), medium 38,081 (24%), low 74,545 (47%) of 157,428 high-impact variants; frameshifts were 88% of the low tier.

- **Matched baselines, not the 72% against 33% I first quoted.** Indels are private more often than SNVs even in introns (52.4%). Against the right baselines the
  private share of loss-of-function classes is 1.3 to 1.6 times higher than the baseline in every class (frameshift 82.8% against 52.4%; stop gained 48.3%, splice
  acceptor 46.5%, splice donor 44.2% against 33.3%). Selection can explain that. What it cannot explain is the difference between samples.
- **Two groups of samples.** The number of samples carrying each shared variant falls from 2 to 6 samples, then rises to a second peak at 8 (22.8%, 14.3%, 10.1%,
  9.1%, 8.8%, 9.1%, 11.0% at 2 to 8 samples). The reliable set per sample is 20,233 to 26,660 in eight samples and 7,789 to 12,588 in four, the same split as the
  total variants per sample. IR64 (indica) is in the large group and Azucena (tropical japonica, close to Nipponbare) in the small one.
- **Variants carried by 11 or 12 of the 12 other samples: 2,204 (4.9% of the shared set)**, most likely features of the reference IRGSP, since the others share the
  other allele. Their share of each class: stop lost 11.9%, start lost 9.2%, splice donor 6.6%, splice acceptor 6.1%, frameshift 5.3%, stop gained 2.6%. Most
  stop_lost and start_lost variants are NOT reference-specific; they are shared by a clade.
- **Genes:** 17,573 (31.4%) have a shared high-impact variant in at least one sample, 15,395 in three or more, 11,496 in six or more.
- **Os127652RS1** has four times the median of private SNVs, an ordinary indel balance, and a reliable set 18% below the other seven large-group samples.
  A noisy assembly of the same clade would share the clade's variants; this one shares fewer. It looks like a distinct lineage with no close relative in the set.

## The tier rule (version 2)

`scripts/confidence_tiers.py results/genome/variants.tsv --outdir results/genome` writes `sample_quality.tsv` and `high_impact_tiers.tsv`.

- **high**: carried by two or more samples.
- **low**: a private indel in a sample with `indel_excess`.
- **medium**: every other private variant; the `sample_flags` column says if its sample has `snv_excess` or `indel_excess`.
- `indel_excess`: private 1-bp intron indels per private SNV above 2 times the cohort median. `snv_excess`: private SNVs above 2 times the cohort median.
  Factor 2 is `--factor`; with 12 samples the median is a rough yardstick.
- `--strict` is version 1: `snv_excess` also lowers every private variant to low.

Why `snv_excess` no longer lowers the tier: isolation (no close relative among the samples) inflates private SNVs and private indels together, so it does not
change the indel balance; only an indel excess over the SNV count points at indel errors. More private SNVs alone is weak evidence of error.

Nothing is removed. A filter such as "tier high or medium" is a choice for the analysis, not for the pipeline. "Low" means "made by a sample with an unusual
indel profile", not "wrong".

## Result with version 2 (rice, 12 samples besides IRGSP)

High 44,802 (28.5%), medium 64,468 (40.9%), low 48,158 (30.6%) of 157,428 high-impact variants. The low tier is two samples: Os125827RS1 (29,155) and
Os125619RS1 (19,003); 93% of it is frameshifts. The move from version 1 is exactly Os127652RS1's 26,387 private high-impact variants (low to medium).

Private high-impact variants per 100 private SNVs, by sample: Os125827RS1 55.5, Os125619RS1 39.8; Os132424RS1 17.6, Os127652RS1 16.5, Os127742RS1 16.1,
Os127564RS1 14.3, Os128077RS1 11.6, Os132278RS1 11.3, Os127518RS1 7.6, Os117425RS1 6.8, AzucenaRS1 5.7, OsIR64RS1 5.1. Os127652RS1 is inside the range of its
clade peers: its private variants scale with its private SNVs, as a distinct lineage would, and unlike the two indel-excess samples.

Usable sets: the conservative one is tier high (44,802). High plus medium is 109,270 (69%). Tier low is unverified, not wrong.

## Reference-like variants and the gene table

- `reference_like` = carried by all but one of the other samples (11 of 12 here). Most likely a feature of IRGSP: the others share the other allele. 2,204 of the 44,802
  shared variants are reference-like. They are not loss of function "in the other accessions".
- `gene_lof_matrix.tsv`: one row per gene with a high-impact variant, one column per sample. Cell codes, best evidence first: **H** a high-tier variant carried by two or more
  samples (not reference-like); **R** only reference-like variants; **M** a private variant in an ordinary sample; **L** a private indel in an indel_excess sample; **.** none.

## Still open

- Whether the indel excess in Os125827RS1 and Os125619RS1 is assembly error, alignment error or biology: mapping long reads to those assemblies would show; so would the assembly
  method and polishing described in the source publication of the accessions.
- The tiers are labels built from the graph alone. They say how much independent support a variant has, not whether it is real.
