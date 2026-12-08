---
title: "7. DNA methylation"
linkTitle: "7. DNA methylation"
weight: 7
math: true
---

Arrays, bisulfite and enzymatic sequencing, and native calling from long reads; then clocks, deconvolution and methylation QTLs.

## 1. Beginner

### 1.1 What is measured

In mammals, methylation is mostly 5-methylcytosine (5mC) at CpG dinucleotides. It is stable, cell-type-specific and easy to measure in blood, which is why it is used for cell composition, ageing and cancer detection.

| Method | Principle | Coverage |
|---|---|---|
| Infinium arrays (EPIC v2) | Bisulfite conversion, then probes for the C and T versions | >935,000 chosen CpGs |
| WGBS | Bisulfite converts unmethylated C to U (read as T); 5mC stays C | All CpGs; DNA damage, GC bias |
| EM-seq ([Vaisvila et al. 2021](https://doi.org/10.1101/gr.266551.120)) | Enzymes (TET2 and APOBEC3A) do the same conversion | All CpGs; gentler, more uniform, works from low input |
| Nanopore, PacBio | 5mC changes the electrical signal or polymerase kinetics; called natively | All CpGs, phased, with SVs in the same read |

Bisulfite and EM-seq cannot tell 5mC from 5hmC; native long-read calling can, with dedicated models.

### 1.2 Worked example: β and M values

On an Infinium array, each CpG has a methylated intensity $M$ and an unmethylated intensity $U$. With $M = 9000$ and $U = 1000$:

$$
\beta = \frac{M}{M + U + 100} = \frac{9000}{10100} = 0.891,
\qquad
M\text{-value} = \log_2\frac{M}{U} = \log_2 9 = 3.17 .
$$

β is the intuitive fraction methylated (0 to 1). Its variance shrinks near 0 and 1, so linear models behave better on M-values; report β for interpretation and test on M ([Du et al. 2010](https://doi.org/10.1186/1471-2105-11-587)).

In sequencing data the equivalent is a count: a CpG covered by 18 reads showing C and 2 showing T has methylation level $18/20 = 0.90$, with a binomial uncertainty that depends on depth.

### 1.3 Worked example: cell-type deconvolution

Blood is a mixture. Suppose at one CpG neutrophils are 0.90 methylated and lymphocytes 0.10, and a sample measures 0.66. With only these two cell types,

$$
0.66 = f \times 0.90 + (1 - f) \times 0.10 \;\Rightarrow\; f = \frac{0.66 - 0.10}{0.90 - 0.10} = 0.70 .
$$

Real methods ([Houseman et al. 2012](https://doi.org/10.1186/1471-2105-13-86); EpiDISH, [Teschendorff et al. 2017](https://doi.org/10.1186/s12859-017-1511-5)) solve the same equation over hundreds of reference CpGs with constrained least squares.

## 2. Intermediate: workflows by platform

| Platform | Pipeline | QC |
|---|---|---|
| EPIC v2 array | SeSAMe ([Zhou et al. 2018](https://doi.org/10.1093/nar/gky691)), minfi ([Aryee et al. 2014](https://doi.org/10.1093/bioinformatics/btu049)) | Detection p-value (pOOBAH) < 0.05; sample call rate; sex and SNP-probe genotype checks |
| WGBS / EM-seq | Bismark ([Krueger and Andrews 2011](https://doi.org/10.1093/bioinformatics/btr167)), bwa-meth; nf-core/methylseq | Conversion rate from non-CpG C > 99%; trim positions with methylation bias (M-bias plots) |
| Nanopore | Dorado basecalling with modification models → modkit pileup | Read-level modification probability thresholds |
| PacBio HiFi | Jasmine → **MethBat** | pb-CpG-tools is deprecated in favour of MethBat for new analyses |

[Kaur et al. 2023](https://doi.org/10.1186/s43682-023-00021-5) evaluated EPIC v2: the new probes are enriched in enhancers, some CpG island probes were removed, a set of probes targets known somatic mutations, and some CpGs are measured by replicate probes, which must be collapsed before analysis.

**Pitfalls.** Probes overlapping common SNPs read genotype as methylation, and the SNPs differ by ancestry: use a population-aware mask for East Asian samples. Cross-reactive probes map to several places. Batch (chip, row) effects are strong; randomise samples across chips.

## 3. Advanced

### 3.1 Platform comparisons

- SEQC2 EpiQC ([Foox et al. 2021](https://doi.org/10.1186/s13059-021-02529-2)) compared bisulfite, enzymatic and array methods on the same reference samples.
- [Sigurpálsdóttir et al. 2024](https://doi.org/10.1186/s13059-024-03207-9) compared methylation calling from nanopore sequencing of 7,179 Icelandic blood genomes with oxidative bisulfite data: concordance was high and the long reads covered a few percent more CpGs.

Differences between platforms are small per CpG but can change which regions a differential-methylation test calls, so do not mix platforms within one comparison without a bridging design.

### 3.2 Epigenetic clocks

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

### 3.3 Reference atlases and cfDNA

The WGBS atlas of 39 purified cell types ([Loyfer et al. 2023](https://doi.org/10.1038/s41586-022-05580-6)) gives cell-type-specific markers. The same markers let cell-free DNA methylation in plasma reveal which tissues are releasing DNA, the basis of methylation-based cancer detection (see [cancer genomics](../cancer-genomics/#34-liquid-biopsy)).

## 4. Future directions (2024–2026)

- Haplotype-resolved methylomes at biobank scale from long reads, with methylation QTLs and imprinting read directly from phased reads.
- Methylation of sequence absent from the reference, mapped on pangenomes (HPRC Release 2, *preprint*).
- Routine 5hmC and 6mA calling from PacBio and nanopore data (PacBio's Jasmine now calls both).
- Long-read Vietnamese methylation references from VN1K.

## 5. Bridge to statistical genetics

Methylation QTLs are abundant and often colocalise with GWAS loci; GoDMC ([Min et al. 2021](https://doi.org/10.1038/s41588-021-00923-x)) mapped them in about 32,000 people. An epigenome-wide association study must adjust for cell composition and genetic ancestry, and should check whether a hit is driven by an mQTL before calling it an environmental effect.
