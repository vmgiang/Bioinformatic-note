---
title: "11. Liftover and k-mer methods"
linkTitle: "11. Liftover & k-mers"
weight: 11
math: true
---

Moving coordinates between assemblies, and the k-mer methods that count, compare and evaluate sequence without alignment.

## 1. Beginner

### 1.1 How liftover works

{{< figure src="images/guide/g11_chain.png" caption="**Fig. 11.1 | How a chain file maps coordinates between assemblies.** Aligned blocks link the old build (top) to the new build (bottom). Inside a block, liftover adds a constant offset: position 3,000 in block 1 (1,000–4,999) maps to 4,300 (offset +1,300). A position in a gap (5,030) has no target; a position in a block duplicated in the new build (dup) has two targets and is ambiguous; sequence present only in the new build (ins) has no source position. Schematic." >}}

A **chain file** lists aligned blocks between two assemblies: "positions 1,000–4,999 on build A correspond to 2,300–6,299 on build B", then a gap, then the next block. Liftover maps a position through the block that contains it, by adding that block's offset.

> **Worked example.** Block 1 runs 1,000–4,999 on the old build and 2,300–6,299 on the new one, so the offset is $2300 - 1000 = +1300$ and position 3,000 lifts to 4,300. Position 5,030 falls in the gap between blocks and fails. A position inside a region duplicated in the new build maps to two places, and a strict tool drops it rather than choose.

Every liftover therefore loses records, and the loss is not random: it concentrates in segmental duplications, centromeres and regions that differ between builds — exactly the regions where [T2T and pangenome references](../t2t-pangenome/) changed the most. Reporting an overall "99% lifted" hides that the missing 1% is systematically the hard part of the genome.

Two further traps:

- **Strand flips.** A block can map in reverse orientation; alleles then need reverse-complementing. For a VCF, REF and ALT must be re-checked against the new reference.
- **REF/ALT swaps.** If the new assembly carries what used to be the ALT allele, a naive lift produces a record whose REF does not match the FASTA. BCFtools `+liftover` handles this by swapping the alleles and flipping the allele frequency and genotypes.

### 1.2 k-mers

A **k-mer** is a substring of length $k$. `ACGTAC` with $k = 3$ has the k-mers `ACG`, `CGT`, `GTA`, `TAC` — a sequence of length $L$ has $L - k + 1$ of them. Because DNA has two strands, tools usually count **canonical** k-mers: the lexicographically smaller of a k-mer and its reverse complement.

**Choosing k.** The number of possible k-mers is $4^k$. For a genome of $3 \times 10^9$ bases, a random sequence would need $4^k \gg 3 \times 10^9$ for k-mers to be mostly unique; $4^{16} = 4.3 \times 10^9$ is already comparable, and $k = 21$ ($4.4 \times 10^{12}$) leaves a wide margin, which is why 21 and 31 are the usual choices. Smaller $k$ is more tolerant of errors and divergence (useful for distant species); larger $k$ is more specific but more sensitive to sequencing errors.

### 1.3 Worked example: Mash distance

Mash ([Ondov et al. 2016](https://doi.org/10.1186/s13059-016-0997-x)) estimates the Jaccard index $j$ between two k-mer sets from small sketches (MinHash), then converts it into an approximate mutation rate:

$$
D = -\frac{1}{k}\ln\frac{2j}{1+j}.
$$

For $j = 0.5$ and $k = 21$: $2j/(1+j) = 0.667$, $\ln 0.667 = -0.405$, so $D = 0.405/21 = 0.019$, about 1.9% sequence divergence. The logic: a single substitution destroys up to $k$ k-mers, so a small divergence removes many shared k-mers.

{{< figure src="images/guide/g11_kmer.png" caption="**Fig. 11.2 | *k*-mer spectra and Mash distance.** **a**, Count histogram of 21-mers from reads of a diploid genome at 30× *k*-mer coverage. Error *k*-mers accumulate at low counts (off scale), heterozygous *k*-mers peak near half coverage (15×), homozygous *k*-mers at full coverage (30×) and two-copy repeats near 60×. **b**, Mash distance *D* = −(1/*k*) ln[2*j*/(1 + *j*)] as a function of the Jaccard index *j* for *k* = 15, 21 and 31; the point marks the worked example (*j* = 0.5, *k* = 21, *D* = 1.9%). Data in **a** are simulated." >}}

### 1.4 Worked example: reading a k-mer spectrum

In Fig. 11.2a the homozygous peak sits at coverage 30 and the heterozygous peak at 15. From such a histogram GenomeScope reads off:

- **Genome size**: total k-mers in the reads, excluding the error peak, divided by the homozygous coverage. With $6 \times 10^{10}$ non-error k-mers and coverage 30, the estimate is $2 \times 10^9$ bases.
- **Heterozygosity**: from the area of the heterozygous peak relative to the homozygous one.
- **Repeats**: the shoulder near twice the homozygous coverage, here at 60, holds two-copy sequence.

This is how genome size and heterozygosity are estimated before any assembly is attempted, and why an unexpected second peak is the first sign of contamination or of an unexpected ploidy.

## 2. Intermediate: liftover tools

| Data | Tools | Notes |
|---|---|---|
| Intervals, BED, BAM | UCSC liftOver, CrossMap ([Zhao et al. 2014](https://doi.org/10.1093/bioinformatics/btt730)) | CrossMap is actively maintained |
| VCF (SNVs, indels) | **BCFtools +liftover** ([Genovese et al. 2024](https://doi.org/10.1093/bioinformatics/btae038)), Picard LiftoverVcf | BCFtools had the lowest drop rate and was fastest; it swaps REF/ALT when the new reference carries the old ALT allele |
| Annotations (GFF/GTF) | Liftoff ([Shumate and Salzberg 2021](https://doi.org/10.1093/bioinformatics/btaa1016)) | Aligns genes, not coordinates |
| Reads | Re-align | Faster than it sounds, and exact |
| Chromatin contacts | HiCLift ([Wang and Yue 2023](https://doi.org/10.1093/bioinformatics/btad389)) | For pairs and matrices |
| Epigenomic data | Benchmark: [Luu et al. 2020](https://doi.org/10.1093/nargab/lqaa054) | Six tools on CpG sites and WGBS |

**Rules of thumb.** Re-align raw data whenever possible; use liftover for summary statistics and legacy call sets. Report how many records failed, and where. For GRCh38 → CHM13, use the UCSC `hg38ToHs1` chain. After lifting a VCF, re-check REF alleles against the new FASTA and normalise indels (`bcftools norm -f ref.fa -m -any`).

**Lifting GWAS summary statistics** deserves its own care: positions move, but so can strand and the identity of the effect allele. Carry the effect allele explicitly, flip the sign of the effect when alleles are swapped, and drop palindromic (A/T, C/G) variants whose strand cannot be resolved from the alleles alone.

### 2.1 GRCh38 → T2T-CHM13: what fails and why

Lifting to [T2T-CHM13](../t2t-pangenome/) is harder than the usual GRCh37 → GRCh38 step, because the new assembly is not a patched version of the old one. [Aganezov et al. 2022](https://doi.org/10.1126/science.abl3533) describe CHM13 as adding nearly 200 Mb of sequence and correcting thousands of structural errors, and [Yang et al. 2023](https://doi.org/10.1186/s13059-023-02995-w) found 67 additional large discrepant regions (about 21.6 Mb, excluding telomeres and centromeres) beyond the previously reported non-syntenic regions. Failures fall into five groups.

| Failure | Mechanism | What you see | What to do |
|---|---|---|---|
| Newly resolved sequence | CHM13 has bases (centromeric satellites, acrocentric short arms, some SDs) with no GRCh38 counterpart | Nothing lifts *into* these regions; lifting CHM13 → GRCh38 fails there | Call variants natively on CHM13 if you need them; never infer absence of variants from a failed lift |
| Modelled GRCh38 sequence | GRCh38 centromeres are sequence-based models ([Schneider et al. 2017](https://doi.org/10.1101/gr.213611.116)), not the real arrays | Variants called inside the model lift to arbitrary satellite positions or fail | Mask GRCh38 centromere models before lifting |
| False duplication in GRCh38 | Two GRCh38 loci correspond to one true locus (for example parts of chr21 including *CBS* and *KCNE1*, see [chapter 2](../t2t-pangenome/)) | Two records collapse onto one CHM13 position (many-to-one); duplicated or conflicting rows after the lift | Detect duplicate CHROM/POS/REF/ALT after lifting and merge or drop on purpose |
| Collapsed repeat in GRCh38 | One GRCh38 locus corresponds to two or more CHM13 copies | One record maps to several targets (one-to-many); strict tools discard it | Re-align reads; do not guess a copy |
| Allele or strand differences | Block lies on the opposite strand, or CHM13 carries the old ALT allele | REF does not match the new FASTA | Complement alleles on a flip, swap REF and ALT when ALT matches, update AC, AF and genotypes |

**Coordinate-dependent annotations** do not move with a variant. Gene models should be re-derived with Liftoff (gene alignment), not by lifting exons one base at a time. Frequency and interpretation resources keyed to GRCh38 coordinates (gnomAD, ClinVar, GWAS Catalog, dbSNP, ENCODE peaks, mappability and blacklist tracks, PRS weight files, LD reference panels) either need a coordinate-matched version or a lift with the failures counted. A resource keyed only to rsID survives better than one keyed to position, but an rsID can map to more than one CHM13 locus after a duplication is resolved.

> **Worked example: one VCF record with a strand flip and a REF/ALT swap.** A chain block maps GRCh38 `chr1:10,000–12,000` to CHM13 `chr1:48,000–50,000` on the **minus** strand. The record is `chr1 10500 . A G`, with `AC=6;AN=20;AF=0.30` and ten samples (five 0/0, four 0/1, one 1/1).
> 1. *Coordinate.* On a minus-strand block the offset runs backwards: new position = 50,000 − (10,500 − 10,000) = **49,500**.
> 2. *Strand.* Complement the alleles: A → T, G → C, so the record reads REF T, ALT C.
> 3. *Check against the new FASTA.* Suppose CHM13 has `C` at chr1:49,500. REF `T` does not match, but `C` matches the (complemented) ALT. The new assembly carries what was the ALT allele, so this is a REF/ALT swap: REF = C, ALT = T.
> 4. *Update fields.* Allele counts swap: AC' = AN − AC = 20 − 6 = 14, AF' = 14/20 = 0.70. Genotype indices swap: 0/0 → 1/1 (five samples), 0/1 → 0/1 (four), 1/1 → 0/0 (one). Check: AC' = 5×2 + 4×1 + 0 = 14.
> 5. *If the base were neither C nor T*, the record is dropped: the assemblies disagree at that site beyond a simple swap.
>
> A palindromic SNP (A/T or C/G) shows why strand matters: after complementing, A/T is still A/T, so the genome cannot say whether the strand flipped or the alleles swapped. With AF near 0.5 the two cases are indistinguishable from frequencies, which is why GWAS lifting drops palindromic variants with ambiguous frequency.

> **Worked example: why "98% lifted" is not enough.** Hypothetical audit of 100,000 variants. Of these, 5,000 lie in segmental duplications and 95,000 do not; 2,000 variants fail to lift. If 600 failures fall in the 5,000 SD variants, the SD failure rate is 600/5,000 = 12.0%, versus 1,400/95,000 = 1.47% elsewhere, an 8.1-fold enrichment, even though the overall rate looks like a harmless 2.0%. Always stratify the failure rate by region class (SD, centromere, low mappability, gene of interest).

## 3. Advanced: k-mer methods

| Task | Tools |
|---|---|
| Counting | Jellyfish ([Marçais and Kingsford 2011](https://doi.org/10.1093/bioinformatics/btr011)), KMC3 ([Kokot et al. 2017](https://doi.org/10.1093/bioinformatics/btx304)), Meryl |
| Sketching and genome distance | Mash, sourmash ([Brown and Irber 2016](https://doi.org/10.21105/joss.00027)), skani ([Shaw and Yu 2023](https://doi.org/10.1038/s41592-023-02018-3)) |
| Genome profiling from reads | GenomeScope 2.0 ([Ranallo-Benavidez et al. 2020](https://doi.org/10.1038/s41467-020-14998-3)): genome size, heterozygosity, repeat content |
| Assembly evaluation | Merqury ([Rhie et al. 2020](https://doi.org/10.1186/s13059-020-02134-9)) |
| Taxonomic classification | Kraken2, Bracken: k-mer to lowest common ancestor |
| Genotyping from a pangenome | PanGenie ([Ebler et al. 2022](https://doi.org/10.1038/s41588-022-01043-w)) |
| Association without variant calling | k-mer GWAS ([Voichek and Weigel 2020](https://doi.org/10.1038/s41588-020-0612-7)) |

> **Worked example: Merqury QV.** Count k-mers in the assembly that never occur in the reads; each is assumed to contain an error. If $K_{\text{asm-only}} = 1{,}000$ of $K_{\text{total}} = 3 \times 10^9$ assembly k-mers and $k = 21$:
> $$ P(\text{k-mer correct}) = 1 - \frac{1000}{3\times 10^9} = 1 - 3.33\times10^{-7}, $$
> $$ E = 1 - \big(1 - 3.33\times10^{-7}\big)^{1/21} \approx \frac{3.33\times10^{-7}}{21} = 1.59 \times 10^{-8}, $$
> $$ \mathrm{QV} = -10 \log_{10} E \approx 78 . $$
> A QV of 78 means about one error per 60 Mb; T2T-quality assemblies report QVs in this range. Merqury's second number, **completeness**, is the fraction of reliable read k-mers found in the assembly, and it catches missing sequence that QV cannot.

k-mer GWAS tests presence or absence of each k-mer across samples. It captures SVs and sequence absent from the reference, at the cost of many correlated tests and harder interpretation: a significant k-mer must be assembled and placed before it means anything. It has been most useful in plants and bacteria, where reference genomes miss much of the variation.

**Why k-mers scale.** Comparing two bacterial genomes by alignment is seconds; comparing 500,000 of them pairwise is not. A MinHash sketch of a few thousand hashes makes each comparison a set intersection, and skani extends the idea to accurate average nucleotide identity on fragmented metagenome-assembled genomes.

### 3.1 Canonical k-mers, hashing, minimizers and syncmers

Take the sequence `ACGTTGCATG` and $k = 4$. It has $10 - 4 + 1 = 7$ k-mers. For each, the canonical form is the smaller of the k-mer and its reverse complement:

| Position | k-mer | Reverse complement | Canonical |
|---|---|---|---|
| 0 | ACGT | ACGT | ACGT |
| 1 | CGTT | AACG | AACG |
| 2 | GTTG | CAAC | CAAC |
| 3 | TTGC | GCAA | GCAA |
| 4 | TGCA | TGCA | TGCA |
| 5 | GCAT | ATGC | ATGC |
| 6 | CATG | CATG | CATG |

Three of the seven (ACGT, TGCA and CATG) are **palindromic**: each equals its own reverse complement, so its strand of origin cannot be told. This can only happen when $k$ is even, which is one reason odd $k$ (21, 31) is standard.

Real tools do not compare strings; they compute a numeric **hash** with a rolling update (each new k-mer reuses the previous hash in $O(1)$) and keep the smaller of the forward and reverse-complement hashes. Hashing also avoids a bias of lexicographic order, which would always prefer low-complexity k-mers such as `AAAA`.

**Minimizers** ([Roberts et al. 2004](https://doi.org/10.1093/bioinformatics/bth408); the same idea as winnowing in [Schleimer et al. 2003](https://doi.org/10.1145/872757.872770)) reduce the number of k-mers stored: in every window of $w$ consecutive k-mers, keep the smallest. With $w = 3$ on the table above (canonical k-mers, lexicographic order for clarity) the five windows select AACG (position 1) twice, CAAC (position 2) once, and ATGC (position 5) twice. That is 3 distinct minimizers for 7 k-mers; two sequences sharing a window share its minimizer, so matching minimizers act as seeds. For a random ordering the expected density is $2/(w+1)$ (here 0.5; the toy gives 3/7 = 0.43).

**Syncmers** ([Edgar 2021](https://doi.org/10.7717/peerj.10805)) select a k-mer by its own content: an *open syncmer* is a k-mer whose smallest $s$-mer sits at a fixed offset $t$ inside it. For $s = 2$ and $t = 1$ (forward strand, lexicographic order), only `CATG` qualifies in the table above (its $s$-mers are CA, AT, TG, and the smallest, AT, is at offset 1). Because selection does not depend on neighbouring k-mers, a mutation elsewhere cannot change whether a given k-mer is chosen, so syncmers are more conserved between related sequences than minimizers at the same density ([Edgar 2021](https://doi.org/10.7717/peerj.10805)).

### 3.2 Bloom filters and k-mer counting

A **Bloom filter** is a bit array of $m$ bits with $h$ hash functions. Adding a k-mer sets $h$ bits; a query says "present" if all $h$ bits are set. It never gives a false negative, but it gives false positives at rate

$$
\mathrm{FPR} \approx \left(1 - e^{-hn/m}\right)^h ,
$$

where $n$ is the number of stored k-mers. The best $h$ is $(m/n)\ln 2$.

> **Worked example: memory for a human k-mer set.** Store $n = 3\times10^9$ distinct canonical k-mers with 10 bits per k-mer ($m = 3\times10^{10}$ bits). The best $h = 10 \ln 2 = 6.93$, so $h = 7$, giving FPR $= (1 - e^{-0.7})^7 = 0.0082$ (0.82%) and memory $3\times10^{10}/8 = 3.75$ GB. With 8 bits per k-mer and $h = 5$ the memory falls to 3.0 GB and FPR rises to 2.17%. A Bloom filter holds presence only, never counts.

Why counting is not trivial: with a per-base error rate of 1%, the probability that a 21-mer from a read is error-free is $0.99^{21} = 0.81$, so about 19% of all read k-mers contain an error, and most of those occur once. A hash table holding all of them wastes memory. Counters respond differently: Jellyfish keeps one concurrent hash table; KMC3 splits k-mers into disk bins by their minimizer and counts each bin separately, trading disk for RAM; BFCounter ([Melsted and Pritchard 2011](https://doi.org/10.1186/1471-2105-12-333)) inserts a k-mer into the exact table only when a Bloom filter says it has been seen once before, so singletons (mostly errors) never enter the table. Count-min sketches give approximate counts in fixed memory when exact counts are not needed.

### 3.3 Choosing k for assembly evaluation

Merqury's `best_k.sh` follows [Fofanov et al. 2004](https://doi.org/10.1093/bioinformatics/bth266): choose $k$ so that a random k-mer collides with a true genome k-mer with probability at most $\epsilon$:

$$
k = \log_4\!\left(\frac{G\,(1-\epsilon)}{\epsilon}\right),
$$

where $G$ is the genome size and the script's default tolerable collision rate is $\epsilon = 0.001$ (in homopolymer-compressed mode the base 4 becomes 3). Round up.

| Genome | $G$ | $k$ at $\epsilon = 0.001$ | Choice | Collision rate $G/4^k$ |
|---|---|---|---|---|
| Human | $3.1\times10^9$ | 20.75 | 21 | $7.0\times10^{-4}$ |
| Bacterium | $5\times10^6$ | 16.11 | 17 | $5\times10^6/4^{17}=2.9\times10^{-4}$ |
| 120 Mb genome | $1.2\times10^8$ | 18.40 | 19 | $4.4\times10^{-4}$ |

Why the choice matters for QV: a larger $k$ lowers chance matches (the assembly error is more often detected), but each error destroys $k$ k-mers, so errors closer together than $k$ are counted as fewer independent events and QV is slightly over-estimated; a smaller $k$ lets erroneous k-mers match elsewhere by chance and over-estimates QV. Use the same $k$ when comparing assemblies, and prefer the Merqury recommendation to a default.

### 3.4 k-mer-based sample QC

k-mer profiles of raw reads give reference-free QC before any alignment.

- **Contamination.** Assign read k-mers with Kraken2 ([Wood et al. 2019](https://doi.org/10.1186/s13059-019-1891-0)) and look for a second organism; or compute containment of the reads in candidate genomes with Mash Screen ([Ondov et al. 2019](https://doi.org/10.1186/s13059-019-1841-x)). In the spectrum, extra peaks away from the homozygous and heterozygous coverage that do not fit a repeat series suggest contamination.
- **Sample identity and relatedness.** A Mash distance between two sequencing runs of the same person should be near the sequencing-error floor; a large value flags a swap.
- **Sex check.** Count k-mers that occur once in the reference and lie only on X or only on Y (not the pseudo-autosomal regions), take median counts, and divide by the median count of autosomal single-copy k-mers.

> **Worked example: sex check from k-mer counts.** Median count of autosomal unique k-mers = 30. A sample shows X-unique median 15.5 and Y-unique median 14. Ratios: X/auto = 15.5/30 = 0.52, Y/auto = 14/30 = 0.47. Expected values: XY ≈ (0.5, 0.5), XX ≈ (1.0, ~0), X0 (Turner) ≈ (0.5, ~0), XXY ≈ (1.0, 0.5). This sample is XY. Thresholds should be calibrated on your own cohort (mapping noise gives XX samples a small non-zero Y ratio); a sample falling between classes (for example X/auto of 0.75) suggests mosaicism or contamination by a sample of the other sex.

> **Worked example: expected k-mer coverage.** Reads of length $L = 150$ at 30× coverage give each genome position a k-mer coverage $\lambda_k = 30\times(150-21+1)/150 = 26.0$, because a read contributes $L-k+1$ k-mers per $L$ bases. This is the position of the homozygous peak, not 30. If counts are Poisson with mean 26.0, the chance a given single-copy k-mer is never sequenced is $e^{-26} = 5.1\times10^{-12}$, so for a 3 Gb genome essentially none are missed by chance; real gaps come from GC bias or mapping-like biases, not sampling.

### 3.5 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| MinHash / Jaccard estimator | The $s$ smallest hashes of the union are a uniform sample, so the shared fraction estimates $j$ with standard error $\sqrt{j(1-j)/s}$ | Genome distance, clustering | Mash ([Ondov et al. 2016](https://doi.org/10.1186/s13059-016-0997-x)), sourmash | Biased when sets differ greatly in size; the Mash distance formula assumes random sequence and a simple mutation model, and saturates at high divergence |
| Containment (fractional MinHash) | The fraction of A's hashes found in B estimates $\lvert A\cap B\rvert/\lvert A\rvert$ | Is genome A inside metagenome B? contamination | Mash Screen, sourmash | Depends on sketch scale; sequencing errors in B lower it |
| Poisson / overdispersed k-mer coverage mixture | k-mers of copy number $c$ have counts around $c\lambda$; heterozygous and polyploid structure add peaks at fractions of $\lambda$ | Genome size, heterozygosity, ploidy | GenomeScope ([Vurture et al. 2017](https://doi.org/10.1093/bioinformatics/btx153)), GenomeScope 2.0, Smudgeplot | Uniform coverage assumed; GC bias, contamination and high error distort the fit |
| Merqury QV | Assembly-only k-mers are errors; errors are independent and isolated | Reference-free assembly accuracy | Merqury | Capped by the error rate of the read k-mer set; sensitive to $k$ and to low-coverage regions |
| k-mer lowest-common-ancestor (LCA) | Each k-mer maps to the LCA of the genomes containing it; a read gets the best root-to-leaf path | Taxonomy, contamination screening | Kraken2, Bracken | Database-limited; low-abundance hits can be false positives |
| k-mer presence/absence association | Presence of a k-mer is a proxy for a variant; test with regression plus kinship control | Association without a reference | k-mer GWAS ([Voichek and Weigel 2020](https://doi.org/10.1038/s41588-020-0612-7)) | Many correlated tests; significant k-mers must be assembled and placed |

**Which to use.** Jaccard (Mash) for many similar-size genomes; containment when one set is much smaller than the other (a genome in a metagenome); the coverage mixture before assembly to decide sequencing depth and expected heterozygosity; Merqury after assembly, with $k$ from section 3.3.

> **Worked example: Jaccard versus containment.** A 4.0 M k-mer genome A and a 1.0 M k-mer plasmid B share 0.9 M k-mers. Jaccard $j = 0.9/(4.0+1.0-0.9) = 0.220$, which looks like distant relatives (Mash $D = -\ln(2\times0.220/1.220)/21 = 0.049$, about 4.9%). Containment of B in A is $0.9/1.0 = 0.90$ and of A in B is $0.9/4.0 = 0.225$. The high containment shows B is almost entirely inside A; Jaccard hides it because the sets differ in size. A sketch of $s = 1000$ hashes has standard error $\sqrt{0.5\times0.5/1000} = 0.016$ at $j = 0.5$, and 0.005 at $s = 10{,}000$.

## 4. Future directions (2024–2026)

- Pangenome coordinate systems that make pairwise chain files unnecessary.
- k-mer-based genotyping of known variants at biobank scale (as in PanGenie).
- Compressed k-mer indexes (spectrum-preserving string sets) for searching whole sequence archives.

### 4.1 Research directions

- **Pangenome coordinates replace chain files.** HPRC Release 2 defines pangenome coordinate systems for variants without a position on a linear reference ([Lucas et al. 2026](https://doi.org/10.64898/2026.07.21.739710), *preprint*); the open problem is for annotation databases to adopt them.
- **Liftover that reports where it fails.** Region-stratified failure rates, and a standard way to flag one-to-many and many-to-one lifts, are not yet standard output.
- **Strand- and allele-aware lifting of summary statistics**, including allele frequencies and effect signs.
- **Biobank-scale k-mer genotyping and compressed k-mer indexes** that search whole sequence archives.

### 4.2 Applications

- **Clinical re-analysis on CHM13.** Aganezov et al. found that CHM13 reduces false positives in 269 medically relevant genes by up to a factor of 12 ([Aganezov et al. 2022](https://doi.org/10.1126/science.abl3533)); re-calling on CHM13 and lifting back to GRCh38 for annotation is a practical route.
- **Structural differences between builds.** The 67 additional discrepant regions of [Yang et al. 2023](https://doi.org/10.1186/s13059-023-02995-w), including the *KLRC* cluster, are the places where a lifted GRCh38 call is most likely to be wrong.
- **Quality control of sequencing cohorts.** k-mer sex checks, contamination screens and Merqury QV can be run on raw reads and assemblies before any reference is chosen.
- **Population assemblies.** A Kinh Vietnamese hybrid assembly (VHG1.2, QV 48; [Le et al. 2025](https://doi.org/10.3390/genes16050536)) is a further coordinate system; moving results between it, GRCh38 and CHM13 needs chains whose failures are counted by region.

## 5. Exercises

<details>
<summary>1. A chain block maps old 10,000–12,000 to new 25,500–27,500. Where does old position 11,200 land?</summary>

Offset $= 25{,}500 - 10{,}000 = +15{,}500$, so 11,200 → 26,700.
</details>

<details>
<summary>2. Two bacterial genomes share a Jaccard index of 0.2 at k = 21. What is the Mash distance?</summary>

$2j/(1+j) = 0.4/1.2 = 0.333$; $-\ln(0.333)/21 = 1.099/21 = 0.052$, about 5.2% divergence.
</details>

<details>
<summary>3. A k-mer spectrum from one sample shows two extra peaks at very low coverage. What would you check?</summary>

Contamination (another organism's k-mers at a different coverage), or adapter and error k-mers if the peaks sit at counts 1–3. Classify a sample of reads taxonomically before assembling.
</details>

<details>
<summary>4. Why is re-aligning reads preferable to lifting a BAM file?</summary>

Liftover moves coordinates but cannot re-evaluate the alignment, so reads that would now map elsewhere (or not at all) keep a stale position, and regions that changed between builds keep their old, wrong mappings.
</details>

<details>
<summary>5. GRCh38 `chr2:20,300 C>T` lies in a chain block mapping 20,000–22,000 to CHM13 5,000–7,000 on the minus strand. CHM13 has `A` at the lifted position, and the record has AF = 0.20. Give the lifted record.</summary>

Position: 7,000 − (20,300 − 20,000) = 6,700. Complement alleles: C → G, T → A, so REF G, ALT A. CHM13 has `A`, which equals the ALT allele, so swap: REF A, ALT G, and AF becomes 1 − 0.20 = 0.80 (genotype indices swap as well).
</details>

<details>
<summary>6. Choose k for a 120 Mb genome with the Merqury formula at ε = 0.001, and give the collision rate at that k.</summary>

$k = \log_4(1.2\times10^8\times0.999/0.001) = 18.40$, rounded up to 19. Collision rate $G/4^{19} = 1.2\times10^8/2.75\times10^{11} = 4.4\times10^{-4}$, below 0.001.
</details>

<details>
<summary>7. You store 10⁹ canonical k-mers in a Bloom filter with 8 bits per k-mer and 5 hash functions. How much memory is needed and what is the false-positive rate?</summary>

Memory: $10^9\times8/8 = 1.0$ GB. FPR $=(1-e^{-5/8})^5 = 0.0217$, about 2.2%. A 2% false-positive rate is acceptable for filtering singletons but would inflate "present" calls in a membership test; raise bits per k-mer to lower it.
</details>
