---
title: "7. DNA methylation"
linkTitle: "7. DNA methylation"
weight: 7
math: true
---

Arrays, bisulfite and enzymatic sequencing, and native calling from long reads; then differentially methylated regions, clocks, deconvolution and methylation QTLs.

## 1. Beginner

### 1.1 What is measured

In mammals, methylation is mostly 5-methylcytosine (5mC) at CpG dinucleotides. About 70–80% of the genome's CpGs are methylated; the exceptions are CpG islands at promoters, which are usually unmethylated in active genes. Methylation is stable, cell-type-specific and easy to measure in blood, which is why it is used for cell composition, ageing, imprinting and cancer detection.

| Method | Principle | Coverage |
|---|---|---|
| Infinium arrays (EPIC v2) | Bisulfite conversion, then probes for the converted and unconverted versions | >935,000 chosen CpGs |
| WGBS | Bisulfite converts unmethylated C to U (read as T); 5mC stays C | All CpGs; DNA damage, GC bias |
| EM-seq ([Vaisvila et al. 2021](https://doi.org/10.1101/gr.266551.120)) | TET2 and APOBEC3A do the same conversion enzymatically | All CpGs; gentler, more uniform, works from low input |
| Nanopore, PacBio | 5mC changes the electrical signal or polymerase kinetics; called natively | All CpGs, phased, with SVs in the same read |

### 1.2 Worked example: reading a bisulfite read

{{< figure src="images/guide/g7_conversion.png" caption="**Fig. 7.1 | Reading methylation after bisulfite or enzymatic conversion.** One strand of the sequence ACGTTCGACATCG, with methylated cytosines (mC) at the first and third CpG. Conversion leaves mC unchanged and turns unmethylated C into U, which reads as T after PCR. Comparing the read with the reference at each C gives the call: C, methylated; T, unmethylated. The non-CpG C at position 9, expected to be unmethylated, measures the conversion rate. Bisulfite sequencing and EM-seq give the same read; they differ in chemistry and DNA damage, and neither distinguishes 5mC from 5hmC. Schematic." >}}

Three consequences follow from Fig. 7.1:

- The aligner must allow C/T mismatches (and G/A on the other strand), so it aligns to in-silico converted genomes (Bismark, bwa-meth). The reduced alphabet makes reads less unique.
- A C/T SNP looks exactly like an unmethylated CpG. Known SNPs must be masked, and the masks depend on ancestry.
- Incomplete conversion makes unmethylated C look methylated.

> **Worked example: conversion rate.** Across all non-CpG cytosines, 995 of 1,000 read as T: conversion = 99.5%. Unconverted C then adds about 0.5 percentage points of false methylation at every truly unmethylated CpG. Below 99%, discard or flag the library.

### 1.3 Worked example: β and M values

On an Infinium array, each CpG has a methylated intensity $M$ and an unmethylated intensity $U$. With $M = 9000$ and $U = 1000$:

$$
\beta = \frac{M}{M + U + 100} = \frac{9000}{10100} = 0.891,
\qquad
M\text{-value} = \log_2\frac{M}{U} = \log_2 9 = 3.17 .
$$

(The offset of 100 stabilises β when both intensities are low; the M-value computed from β itself is $\log_2(0.891/0.109) = 3.03$.)

{{< figure src="images/guide/g7_beta_m.png" caption="**Fig. 7.2 | β and M values.** **a**, The logit transformation *M* = log₂[β/(1 − β)] stretches values near 0 and 1, where the variance of β is compressed; the point marks the worked example (β = 0.891, *M* = 3.03). **b**, Distribution of β across 50,000 CpGs: bimodal, with CpG islands near 0 and most other CpGs highly methylated. Data in **b** are simulated." >}}

β is the intuitive fraction methylated (0 to 1), but its variance shrinks near 0 and 1, so linear models behave better on M-values. Report β for interpretation and test on M ([Du et al. 2010](https://doi.org/10.1186/1471-2105-11-587)).

In sequencing data the equivalent is a count: a CpG covered by 18 reads showing C and 2 showing T has methylation level $18/20 = 0.90$, with a binomial uncertainty that depends on depth. At 10× coverage a single CpG estimate has a standard error of about $\sqrt{0.9 \times 0.1 / 10} = 0.095$, which is why DMR methods pool neighbouring CpGs.

### 1.4 Worked example: cell-type deconvolution

Blood is a mixture. Suppose at one CpG neutrophils are 0.90 methylated and lymphocytes 0.10, and a sample measures 0.66. With only these two cell types,

$$
0.66 = f \times 0.90 + (1 - f) \times 0.10 \;\Rightarrow\; f = \frac{0.66 - 0.10}{0.90 - 0.10} = 0.70 .
$$

Real methods ([Houseman et al. 2012](https://doi.org/10.1186/1471-2105-13-86); EpiDISH, [Teschendorff et al. 2017](https://doi.org/10.1186/s12859-017-1511-5)) solve the same equation over hundreds of reference CpGs with constrained least squares.

## 2. Intermediate: workflows by platform

{{< figure src="images/guide/g7_platforms.png" caption="**Fig. 7.3 | Processing routes for four methylation platforms.** EPIC v2 arrays (IDAT intensities; SeSAMe or minfi with pOOBAH detection and dye-bias correction; β and M values per probe); WGBS and EM-seq (Bismark or bwa-meth on in silico converted genomes; M-bias trimming; CpG calls from C/T counts); Oxford Nanopore (POD5 signal; Dorado with a modified-base model to modBAM; modkit pileup); and PacBio HiFi (polymerase kinetics in HiFi BAM; Jasmine for 5mC, 5hmC and 6mA; MethBat, which replaces pb-CpG-tools). All converge on differentially methylated regions, cell-type deconvolution, epigenetic clocks, mQTL mapping and epigenome-wide association studies. Schematic." >}}

| Platform | Pipeline | QC |
|---|---|---|
| EPIC v2 array | SeSAMe ([Zhou et al. 2018](https://doi.org/10.1093/nar/gky691)), minfi ([Aryee et al. 2014](https://doi.org/10.1093/bioinformatics/btu049)) | Detection p-value (pOOBAH) < 0.05; sample call rate; sex and SNP-probe genotype checks |
| WGBS / EM-seq | Bismark ([Krueger and Andrews 2011](https://doi.org/10.1093/bioinformatics/btr167)), bwa-meth; nf-core/methylseq | Conversion > 99%; trim positions with methylation bias (M-bias plots) |
| Nanopore | Dorado with a modified-base model → modBAM (`MM`/`ML` tags) → modkit pileup | Read-level probability thresholds |
| PacBio HiFi | Jasmine → **MethBat** | pb-CpG-tools is deprecated in favour of MethBat |

[Kaur et al. 2023](https://doi.org/10.1186/s43682-023-00021-5) evaluated EPIC v2: new probes are enriched in enhancers, some CpG-island probes were removed, a set of probes targets known somatic mutations, and some CpGs are measured by replicate probes, which must be collapsed before analysis.

**Pitfalls.** Probes overlapping common SNPs read genotype as methylation, and the SNPs differ by ancestry: use a population-aware mask for East Asian samples. Cross-reactive probes map to several places. Batch (chip, row) effects are strong; randomise samples across chips.

### 2.1 Differentially methylated regions

Single CpGs are noisy and correlated with their neighbours, so most analyses test regions:

- **DSS** ([Feng et al. 2014](https://doi.org/10.1093/nar/gku154)) models counts with a beta-binomial and smooths across neighbouring CpGs.
- **methylKit** ([Akalin et al. 2012](https://doi.org/10.1186/gb-2012-13-10-r87)) tests CpGs or tiles with logistic regression.
- **dmrseq** ([Korthauer et al. 2019](https://doi.org/10.1093/biostatistics/kxy007)) finds candidate regions and assesses them by permutation, controlling FDR at the region level.
- For arrays, DMRcate and bumphunter play the same role.

## 3. Advanced

### 3.1 Platform comparisons

- SEQC2 EpiQC ([Foox et al. 2021](https://doi.org/10.1186/s13059-021-02529-2)) compared bisulfite, enzymatic and array methods on the same reference samples.
- [Sigurpálsdóttir et al. 2024](https://doi.org/10.1186/s13059-024-03207-9) compared methylation calling from nanopore sequencing of 7,179 Icelandic blood genomes with oxidative bisulfite data: concordance was high and the long reads covered a few percent more CpGs.

Differences between platforms are small per CpG but can change which regions a differential test calls, so do not mix platforms within one comparison without a bridging design.

### 3.2 Haplotype-resolved methylation

Long reads carry both the sequence variants and the methylation of the same molecule. Phasing reads with heterozygous SNPs (WhatsHap, HiPhase) then gives methylation per haplotype, which reveals imprinted regions (one parental allele methylated), X inactivation in females, and allele-specific methylation driven by a nearby variant: a methylation QTL observed within a single person.

### 3.3 Epigenetic clocks

A clock is a penalised regression of age (or a health outcome) on β values:

$$
\widehat{\text{age}} = b_0 + \sum_i w_i \beta_i .
$$

| Clock | Trained on | Reference |
|---|---|---|
| Horvath | Chronological age, many tissues | [Horvath 2013](https://doi.org/10.1186/gb-2013-14-10-r115) |
| Hannum | Chronological age, blood | [Hannum et al. 2013](https://doi.org/10.1016/j.molcel.2012.10.016) |
| PhenoAge | Phenotypic (clinical) age | [Levine et al. 2018](https://doi.org/10.18632/aging.101414) |
| GrimAge | Mortality via plasma protein and smoking surrogates | [Lu et al. 2019](https://doi.org/10.18632/aging.101684) |
| DunedinPACE | Pace of ageing from repeated measures | [Belsky et al. 2022](https://doi.org/10.7554/eLife.73420) |

Single-CpG noise makes clocks unreliable between technical replicates; principal-component versions ([Higgins-Chen et al. 2022](https://doi.org/10.1038/s43587-022-00248-2)) fix much of this. "Age acceleration" is the residual of predicted on chronological age and is confounded by cell composition, so adjust for estimated cell fractions.

### 3.4 Reference atlases and cfDNA

The WGBS atlas of 39 purified cell types ([Loyfer et al. 2023](https://doi.org/10.1038/s41586-022-05580-6)) gives cell-type-specific markers. The same markers let cell-free DNA methylation in plasma reveal which tissues are releasing DNA, the basis of methylation-based cancer detection (see [cancer genomics](../cancer-genomics/#34-liquid-biopsy)).

## 4. Future directions (2024–2026)

- Haplotype-resolved methylomes at biobank scale from long reads, with methylation QTLs and imprinting read directly from phased reads.
- Methylation of sequence absent from the reference, mapped on pangenomes (HPRC Release 2, *preprint*).
- Routine 5hmC and 6mA calling from PacBio and nanopore data (PacBio's Jasmine now calls both).
- Long-read Vietnamese methylation references from VN1K.

## 5. Bridge to statistical genetics

Methylation QTLs are abundant and often colocalise with GWAS loci; GoDMC ([Min et al. 2021](https://doi.org/10.1038/s41588-021-00923-x)) mapped them in about 32,000 people. An epigenome-wide association study must adjust for cell composition and genetic ancestry, and should check whether a hit is driven by an mQTL before calling it an environmental effect.

## 6. Exercises

<details>
<summary>1. A CpG has 12 C and 28 T reads. What is its methylation level, and roughly its standard error?</summary>

12/40 = 0.30; SE ≈ $\sqrt{0.3 \times 0.7 / 40} = 0.072$.
</details>

<details>
<summary>2. A sample is a mixture of two cell types with methylation 0.8 and 0.2 at a marker CpG; the sample measures 0.35. What fraction is the first cell type?</summary>

$(0.35 - 0.2)/(0.8 - 0.2) = 0.25$.
</details>

<details>
<summary>3. Why can a C/T SNP at a CpG fake a methylation difference between two populations?</summary>

The T allele reads as T after conversion regardless of methylation, so carriers look unmethylated. If the SNP's frequency differs between populations, so does the apparent methylation. Mask SNPs, using an ancestry-matched variant list.
</details>
