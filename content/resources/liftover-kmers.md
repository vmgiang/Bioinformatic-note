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

## 4. Future directions (2024–2026)

- Pangenome coordinate systems that make pairwise chain files unnecessary.
- k-mer-based genotyping of known variants at biobank scale (as in PanGenie).
- Compressed k-mer indexes (spectrum-preserving string sets) for searching whole sequence archives.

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
