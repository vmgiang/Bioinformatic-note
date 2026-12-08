---
title: "11. Liftover and k-mer methods"
linkTitle: "11. Liftover & k-mers"
weight: 11
math: true
---

Moving coordinates between assemblies, and the k-mer methods that count, compare and evaluate sequence without alignment.

## 1. Beginner

### 1.1 How liftover works

A **chain file** lists aligned blocks between two assemblies: "positions 1,000–5,000 on build A correspond to 2,300–6,300 on build B", then a gap, then the next block. Liftover maps a position through the block that contains it. A position in a gap, or in a block that maps to several places, fails. Every liftover therefore loses records, and the loss is not random: it concentrates in segmental duplications, centromeres and regions that differ between builds.

### 1.2 k-mers

A **k-mer** is a substring of length $k$. `ACGTAC` with $k = 3$ has the k-mers `ACG`, `CGT`, `GTA`, `TAC`. Because DNA has two strands, tools usually count **canonical** k-mers: the lexicographically smaller of a k-mer and its reverse complement (`ACG` and its reverse complement `CGT` both count as `ACG`). With $k = 21$ or 31, almost every k-mer in a human genome is unique, so k-mer sets work as fingerprints.

### 1.3 Worked example: Mash distance

Mash ([Ondov et al. 2016](https://doi.org/10.1186/s13059-016-0997-x)) estimates the Jaccard index $j$ between two k-mer sets from small sketches (MinHash), then converts it into an approximate mutation rate:

$$
D = -\frac{1}{k}\ln\frac{2j}{1+j}.
$$

For $j = 0.5$ and $k = 21$: $2j/(1+j) = 0.667$, $\ln 0.667 = -0.405$, so $D = 0.405/21 = 0.019$, about 1.9% sequence divergence. The logic: a single substitution destroys up to $k$ k-mers, so a small divergence removes many shared k-mers.

## 2. Intermediate: liftover tools

| Data | Tools | Notes |
|---|---|---|
| Intervals, BED, BAM | UCSC liftOver, CrossMap ([Zhao et al. 2014](https://doi.org/10.1093/bioinformatics/btt730)) | CrossMap is actively maintained |
| VCF (SNVs, indels) | **BCFtools +liftover** ([Genovese et al. 2024](https://doi.org/10.1093/bioinformatics/btae038)), Picard LiftoverVcf | BCFtools had the lowest drop rate and was fastest; it swaps REF/ALT when the new reference carries the old ALT allele |
| Annotations (GFF/GTF) | Liftoff ([Shumate and Salzberg 2021](https://doi.org/10.1093/bioinformatics/btaa1016)) | Aligns genes, not coordinates |
| Reads | Re-align | Faster than it sounds, and exact |
| Chromatin contacts | HiCLift ([Wang and Yue 2023](https://doi.org/10.1093/bioinformatics/btad389)) | For pairs and matrices |
| Epigenomic data | Benchmark: [Luu et al. 2020](https://doi.org/10.1093/nargab/lqaa054) | Six tools on CpG sites and WGBS |

**Rules of thumb.** Re-align raw data whenever possible; use liftover for summary statistics and legacy call sets. Report how many records failed. For GRCh38 → CHM13, use the UCSC `hg38ToHs1` chain. After lifting a VCF, re-check REF alleles against the new FASTA and normalise indels (`bcftools norm`).

## 3. Advanced: k-mer methods

| Task | Tools |
|---|---|
| Counting | Jellyfish ([Marçais and Kingsford 2011](https://doi.org/10.1093/bioinformatics/btr011)), KMC3 ([Kokot et al. 2017](https://doi.org/10.1093/bioinformatics/btx304)), Meryl |
| Sketching and genome distance | Mash, sourmash ([Brown and Irber 2016](https://doi.org/10.21105/joss.00027)), skani ([Shaw and Yu 2023](https://doi.org/10.1038/s41592-023-02018-3)) |
| Genome profiling from reads | GenomeScope 2.0 ([Ranallo-Benavidez et al. 2020](https://doi.org/10.1038/s41467-020-14998-3)): genome size, heterozygosity, repeat content |
| Assembly evaluation | Merqury ([Rhie et al. 2020](https://doi.org/10.1186/s13059-020-02134-9)) |
| Association without variant calling | k-mer GWAS ([Voichek and Weigel 2020](https://doi.org/10.1038/s41588-020-0612-7)) |

> **Worked example: Merqury QV.** Count k-mers in the assembly that never occur in the reads; each is assumed to contain an error. If $K_{\text{asm-only}} = 1{,}000$ of $K_{\text{total}} = 3 \times 10^9$ assembly k-mers and $k = 21$:
> $$ P(\text{k-mer correct}) = 1 - \frac{1000}{3\times 10^9} = 1 - 3.33\times10^{-7}, $$
> $$ E = 1 - \big(1 - 3.33\times10^{-7}\big)^{1/21} \approx \frac{3.33\times10^{-7}}{21} = 1.59 \times 10^{-8}, $$
> $$ \mathrm{QV} = -10 \log_{10} E \approx 78 . $$
> A QV of 78 means about one error per 60 Mb; T2T-quality assemblies report QVs in this range.

k-mer GWAS tests presence or absence of each k-mer across samples. It captures SVs and sequence absent from the reference, at the cost of many correlated tests and harder interpretation; it has been most useful in plants and bacteria, where reference genomes miss much of the variation.

## 4. Future directions (2024–2026)

- Pangenome coordinate systems that make pairwise chain files unnecessary.
- k-mer-based genotyping of known variants at biobank scale (as in PanGenie).
- Compressed k-mer indexes (spectrum-preserving string sets) for searching whole sequence archives.
