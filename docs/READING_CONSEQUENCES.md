# Reading the protein consequences

What a variant does to the protein, per transcript, and what each haplotype's protein looks like when all of its variants are read together.
Every example is **real output on the toy set** (`tests/fixtures/toy/`, a made-up gene built like a plant gene), except where it says otherwise.

```bash
python -m panannograph variants GRAPH.gfa ANNOT.gff3 --feature GENE --ref-sample IRGSP \
    --out results/GENE.tsv --effects results/GENE_effects.tsv --haplotypes results/GENE_haplotypes.tsv
```

## 1. Reference proteins: the first thing to look at

```text
Reference proteins (rebuilt from the graph's reference sequence)
  TOY_gA.1  strand +  33 bp of CDS  10 amino acids  ok: starts with M, one stop at the end
```
The coding sequence of every transcript is rebuilt from the graph's reference sequence and translated. **`ok` means it starts with M, has one stop
codon at the end and nothing else.** Anything else is printed as `PROBLEM: ...` (no start codon, internal stop, length not a multiple of 3).
That is a sign the annotation or the coordinates are wrong (or the gene is a pseudogene), and every protein result for that transcript should be
treated with care. For the two rice genes we checked: `LOC_Os01g01050` gives proteins of 355 and 332 amino acids, `LOC_Os01g01130` one of 407.

## 2. The variant table gains two columns

```text
  Variants
  id          start1 kind   ref  alt   gene_pos  location  consequence          protein            carriers
  V0001           36 SNV    G    T            6  5UTR      5_prime_UTR_variant  -                  ALT1
  V0002           52 SNV    T    C           22  CDS       start_lost           p.Met1Thr          ALT3
  V0003           57 INS    -    AAC         27  CDS       inframe_insertion    p.Ala2_Glu3insAsn  ALT3
  V0004           59 SNV    A    G           29  CDS       synonymous_variant   p.Glu3=            ALT1,ALT4
  V0005           61 SNV    T    C           31  CDS       missense_variant     p.Phe4Ser          ALT1
  V0006           74 SNV    C    T           44  intron    intron_variant       -                  ALT1
  V0007           88 DEL    A    -           58  CDS       frameshift_variant   p.Phe7Serfs        ALT5
  V0008           92 DEL    CGG  -           62  CDS       inframe_deletion     p.Arg8del          ALT3
  V0009           99 SNV    G    A           69  CDS       stop_gained          p.Trp10Ter         ALT2
  V0010          101 SNV    T    C           71  CDS       stop_lost            p.Ter11Gln         ALT4
  V0011          108 SNV    A    T           78  3UTR      3_prime_UTR_variant  -                  ALT1
```
| Column | Meaning |
|---|---|
| `consequence` | What the variant does, as a Sequence Ontology term (section 3) |
| `protein` | The change to the protein in HGVS style (section 4); `-` when the protein is not affected |

If the gene has several isoforms and they disagree, both columns show `transcript:value;transcript:value` (section 8).

## 3. The consequence terms, from most to least severe

When a variant has several effects the most severe is the main `consequence`; all of them are listed in `all_terms` in the effects file.

| Term | Meaning |
|---|---|
| `splice_acceptor_variant`, `splice_donor_variant` | the last or first 2 bases of an intron are changed: splicing is probably broken |
| `stop_gained` | an amino acid becomes a stop: the protein is cut short |
| `frameshift_variant` | bases added or lost, not a multiple of 3: everything after is read in the wrong frame |
| `stop_lost` | the stop codon is changed: the protein runs on |
| `start_lost` | the start codon (ATG) is changed |
| `inframe_insertion`, `inframe_deletion` | whole amino acids added or lost, the rest is in frame |
| `protein_altering_variant` | the protein changes in a way that is none of the above (for example a replacement of a different length) |
| `missense_variant` | one amino acid becomes another |
| `coding_sequence_variant` | it touches the coding sequence but is not translated (it runs over the CDS edge, or lies after a stop in the reference frame) |
| `splice_region_variant` | within 3 bases of an exon edge or 3 to 8 bases into an intron: may weaken splicing (added to another term, never the main one except on its own) |
| `stop_retained_variant` | the stop codon changes to another stop codon |
| `synonymous_variant` | the codon changes but the amino acid does not |
| `5_prime_UTR_variant`, `3_prime_UTR_variant` | in an untranslated region |
| `non_coding_transcript_exon_variant` | in an exon of a transcript that has no CDS |
| `intron_variant` | in an intron, away from the splice sites |
| `intergenic_variant` | outside the transcript (upstream and downstream are not told apart) |

## 4. How the protein change is written

| You see | It means |
|---|---|
| `p.Phe4Ser` | amino acid 4 changed from Phe to Ser |
| `p.Glu3=` | the codon of amino acid 3 changed but it is still Glu (synonymous) |
| `p.Trp10Ter` | amino acid 10 became a stop |
| `p.Ter11Gln` | the stop codon (the 11th position) became Gln: the protein is extended |
| `p.Met1Thr` | the start codon changed |
| `p.Ala2_Glu3insAsn` | an Asn was inserted between amino acids 2 and 3 |
| `p.Arg8del` | amino acid 8 was lost (`p.Arg8_Lys9del` for two) |
| `p.Glu2_Glu3delinsAlaGln` | amino acids 2 and 3 were replaced by Ala-Gln |
| `p.Phe7Serfs` | a frameshift; **the first amino acid that actually changes** is 7 (Phe to Ser) |
| `p.[Met1Thr;Ala2_Glu3insAsn;Arg8del]` | several separate changes in one protein (haplotype table only) |
| `?` | the variant runs past the edge of the CDS, so it was not translated |

A frameshift is named from the first amino acid that changes, not from the codon where the bases were lost. In the toy, the deleted base is in
codon 6 (`GGA` to `GGT`), which is still Gly, so the frameshift is `p.Phe7Serfs`. The effects file gives details such as where a new stop appears.

## 5. The effects file: one row per variant and transcript

```text
id  |  transcript  |  consequence  |  protein  |  cds_change  |  codon_no  |  codon_pos  |  codon_ref  |  codon_alt
V0001  |  TOY_gA.1  |  5_prime_UTR_variant  |  -  |  -  |  -  |  -  |  -  |  -
V0002  |  TOY_gA.1  |  start_lost  |  p.Met1Thr  |  c.2T>C  |  1  |  2  |  ATG  |  ACG
V0003  |  TOY_gA.1  |  inframe_insertion  |  p.Ala2_Glu3insAsn  |  -  |  3  |  1  |  -  |  -
V0004  |  TOY_gA.1  |  synonymous_variant  |  p.Glu3=  |  c.9A>G  |  3  |  3  |  GAA  |  GAG
V0005  |  TOY_gA.1  |  missense_variant  |  p.Phe4Ser  |  c.11T>C  |  4  |  2  |  TTC  |  TCC
V0006  |  TOY_gA.1  |  intron_variant  |  -  |  -  |  -  |  -  |  -  |  -
```
```text
id  |  ref  |  alt  |  ref_tx  |  alt_tx  |  consequence  |  protein  |  cds_change  |  codon_ref  |  codon_alt
V0013  |  C  |  T  |  G  |  A  |  synonymous_variant  |  p.Gly4=  |  c.12G>A  |  GGG  |  GGA
V0014  |  C  |  T  |  G  |  A  |  stop_gained  |  p.Trp3Ter  |  c.8G>A  |  TGG  |  TAG
V0015  |  T  |  G  |  A  |  C  |  missense_variant  |  p.Lys2Asn  |  c.6A>C  |  AAA  |  AAC
```
| Column | Meaning |
|---|---|
| `ref`, `alt` | the change on the plus strand |
| `ref_tx`, `alt_tx` | the same change as the transcript reads it (the complement for a minus-strand gene) |
| `cds_change` | position in the coding sequence and the base change, counted from the A of ATG (`c.9A>G`); substitutions only |
| `codon_no`, `codon_pos` | the codon number and the position in the codon (1, 2 or 3) of the first base touched |
| `codon_ref`, `codon_alt` | the codon before and after, as the transcript reads it; `-` for insertions and deletions |
| `all_terms` | every term that applies, most severe first, joined with `&` |
| `detail` | extra facts, for example where a frameshift first changes the protein and whether it ends in a stop |

The second example is the minus-strand gene: plus-strand `T>G` is `A>C` in the transcript, and the codon is `AAA>AAC` (Lys to Asn).

## 6. The haplotype table: all of a piece's variants read together

```text
  Protein effect per haplotype piece. All of a piece's variants in the coding sequence are read together, so two
  changes in one codon give one answer. 0 of 5 piece/transcript combinations have the reference protein.
  piece  transcript   CDS variants  consequence         protein
  ALT1   TOY_gA.1                2  missense_variant    p.Phe4Ser
  ALT2   TOY_gA.1                1  stop_gained         p.Trp10Ter
  ALT3   TOY_gA.1                3  start_lost          p.[Met1Thr;Ala2_Glu3insAsn;Arg8del]
  ALT4   TOY_gA.1                2  stop_lost           p.Ter11Gln
  ALT5   TOY_gA.1                1  frameshift_variant  p.Phe7Serfs
```
```text
piece  |  transcript  |  n_cds_variants  |  consequence  |  protein
ALT1  |  TOY_gA.1  |  2  |  missense_variant  |  p.Phe4Ser
ALT2  |  TOY_gA.1  |  1  |  stop_gained  |  p.Trp10Ter
ALT3  |  TOY_gA.1  |  3  |  start_lost  |  p.[Met1Thr;Ala2_Glu3insAsn;Arg8del]
ALT4  |  TOY_gA.1  |  2  |  stop_lost  |  p.Ter11Gln
ALT5  |  TOY_gA.1  |  1  |  frameshift_variant  |  p.Phe7Serfs
```
A sample can carry several variants in one protein. They are applied **together** and the protein is compared once. `ALT3` carries a lost start
codon, an inserted Asn and a lost Arg; the table shows all three as one protein. A piece with no coding change gives `none` in the file.
Variants are not summed up one by one, because they can interact. Worked example (made-up gene with the codon `AAA`, Lys):

```text
  Variants
  id          start1 kind   ref  alt   gene_pos  location  consequence       protein    carriers
  V0001           14 SNV    A    C            4  CDS       missense_variant  p.Lys2Gln  S,T
  V0002           16 SNV    A    C            6  CDS       missense_variant  p.Lys2Asn  S,U

  Protein effect per haplotype piece. All of a piece's variants in the coding sequence are read together, so two
  changes in one codon give one answer. 0 of 3 piece/transcript combinations have the reference protein.
  piecetranscript CDS variants  consequence       protein
  S  G.1              2  missense_variant  p.Lys2His
  T  G.1              1  missense_variant  p.Lys2Gln
  U  G.1              1  missense_variant  p.Lys2Asn
```
The first base alone gives Gln, the third alone gives Asn, both together give **His**, which neither variant predicts alone. Reading the
variant table row by row would say sample `S` carries "Gln" and "Asn"; the haplotype table says its protein has His.
(Two *adjacent* changes in one codon are already one record, an `MNV`, from the variant caller.)

## 7. Minus-strand genes

The classifier builds the coding sequence in the direction of transcription, so codons are read correctly: the toy minus-strand gene above has
`ref_tx`/`alt_tx` and codon changes that match its hand-written truth. `cds_change` counts from the A of the ATG, which for a minus-strand gene
is at the **high-coordinate** end.

## 8. Genes with several isoforms

Different isoforms can treat the same variant differently. Made-up gene `G` with two isoforms, the second starting at a later ATG, so a
variant near the start is in the coding sequence of isoform 1 but in the 5' UTR of isoform 2:

```text
  Variants
  id          start1 kind   ref  alt   gene_pos  location          consequence                                   protein              carriers
  V0001           15 SNV    C    A            5  G.1:CDS;G.2:5UTR  G.1:missense_variant;G.2:5_prime_UTR_variant  G.1:p.Ala2Asp;G.2:-  S
```
`G.1:missense_variant;G.2:5_prime_UTR_variant`: when the isoforms agree you see one word, when they differ you see each. The effects file has one
row per transcript, so you can filter on one isoform. The haplotype file also has one row per piece and transcript.

## 9. What was checked, and what the limits are

- **Truth table:** all 15 toy variants (every class above) match the hand-written consequence and protein change. The protein labels in that
  truth table are themselves re-derived by the fixture generator from plain translation, so they do not depend on this classifier.
  (One label was corrected while building this: the 1 bp deletion was `p.Gly6fs`; the first changed residue is 7, so `p.Phe7Serfs`.)
- **Random genes:** 3,600 random multi-exon genes on both strands, with substitutions and insertions and deletions inside exons, were rebuilt a
  second, naive way (edit the genome, move the exon boundaries, cut the exons out). The coding sequences were identical in every case.
- **3,000 random substitutions** agreed with a simple whole-frame classifier on all six coding classes.
- **Limits:** the extension of a lost stop is not worked out; insertions and deletions in repeats are described at the position the variant
  caller left-aligned them, not at HGVS's 3'-most protein position, so a protein notation may differ in a repeat although the protein is the
  same; upstream and downstream gene variants are not told apart from `intergenic_variant`; a variant that crosses the CDS edge is
  `coding_sequence_variant` with `?`; splice terms use fixed distances (2 and 3 and 8 bases) and do not judge whether splicing really fails;
  a haplotype's effect assumes its variants are on one chromosome copy.
- **A caution about the data:** a consequence says what a change does to the protein *if the change is real*. In rice, two assemblies carry
  many 1 to 2 bp insertions in A-runs that may be assembly errors; a `frameshift_variant` from only such a piece needs a second look.
