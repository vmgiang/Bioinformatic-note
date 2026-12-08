---
title: "1. Beginner"
linkTitle: "Beginner"
weight: 1
math: true
---

## 1.1 What is measured

In mammals, methylation is mostly 5-methylcytosine (5mC) at CpG dinucleotides. About 70–80% of the genome's CpGs are methylated; the exceptions are CpG islands at promoters, which are usually unmethylated in active genes. Methylation is stable, cell-type-specific and easy to measure in blood, which is why it is used for cell composition, ageing, imprinting and cancer detection.

| Method | Principle | Coverage |
|---|---|---|
| Infinium arrays (EPIC v2) | Bisulfite conversion, then probes for the converted and unconverted versions | >935,000 chosen CpGs |
| WGBS | Bisulfite converts unmethylated C to U (read as T); 5mC stays C | All CpGs; DNA damage, GC bias |
| EM-seq ([Vaisvila et al. 2021](https://doi.org/10.1101/gr.266551.120)) | TET2 and APOBEC3A do the same conversion enzymatically | All CpGs; gentler, more uniform, works from low input |
| Nanopore, PacBio | 5mC changes the electrical signal or polymerase kinetics; called natively | All CpGs, phased, with SVs in the same read |

## 1.2 Worked example: reading a bisulfite read

{{< figure src="images/guide/g7_conversion.png" caption="**Fig. 7.1 | Reading methylation after bisulfite or enzymatic conversion.** One strand of the sequence ACGTTCGACATCG, with methylated cytosines (mC) at the first and third CpG. Conversion leaves mC unchanged and turns unmethylated C into U, which reads as T after PCR. Comparing the read with the reference at each C gives the call: C, methylated; T, unmethylated. The non-CpG C at position 9, expected to be unmethylated, measures the conversion rate. Bisulfite sequencing and EM-seq give the same read; they differ in chemistry and DNA damage, and neither distinguishes 5mC from 5hmC. Schematic." >}}

Three consequences follow from Fig. 7.1:

- The aligner must allow C/T mismatches (and G/A on the other strand), so it aligns to in-silico converted genomes (Bismark, bwa-meth). The reduced alphabet makes reads less unique.
- A C/T SNP looks exactly like an unmethylated CpG. Known SNPs must be masked, and the masks depend on ancestry.
- Incomplete conversion makes unmethylated C look methylated.

> **Worked example: conversion rate.** Across all non-CpG cytosines, 995 of 1,000 read as T: conversion = 99.5%. Unconverted C then adds about 0.5 percentage points of false methylation at every truly unmethylated CpG. Below 99%, discard or flag the library.

## 1.3 Worked example: β and M values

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

## 1.4 Worked example: cell-type deconvolution

Blood is a mixture. Suppose at one CpG neutrophils are 0.90 methylated and lymphocytes 0.10, and a sample measures 0.66. With only these two cell types,

$$
0.66 = f \times 0.90 + (1 - f) \times 0.10 \;\Rightarrow\; f = \frac{0.66 - 0.10}{0.90 - 0.10} = 0.70 .
$$

Real methods ([Houseman et al. 2012](https://doi.org/10.1186/1471-2105-13-86); EpiDISH, [Teschendorff et al. 2017](https://doi.org/10.1186/s12859-017-1511-5)) solve the same equation over hundreds of reference CpGs with constrained least squares.

## 1.5 Public datasets to practise on

Every dataset below is public. Sizes are the download sizes reported by the host at the time of checking (December 2026).

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| minfiData | Bioconductor package `minfiData` 0.60.0 | Six Illumina 450K arrays in two groups, with IDATs shipped inside the package | 78 MB tarball | First minfi run, QC plots, normalisation comparisons |
| FlowSorted.Blood.EPIC | [GSE110554](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE110554) | 49 EPIC v1 arrays: sorted neutrophils, monocytes, B, CD4 T, CD8 T and NK cells plus 12 artificial mixtures; IDATs and sample sheet fields (cell type, sex, age) | 892 MB `RAW.tar` (98 IDAT files) | minfi or SeSAMe from raw IDATs, cell-type signal, sex check, deconvolution references |
| Hannum blood 450K | [GSE40279](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE40279) | 656 whole-blood 450K profiles across a wide age range; processed β values, not IDATs | 1.1 GB (`average_beta.txt.gz`; also four split files of about 300 MB) | Clocks, age EWAS, β matrix handling |
| Cord blood CD4 T WGBS | [PRJNA690532](https://www.ebi.ac.uk/ena/browser/view/PRJNA690532), run SRR13377240 | Human whole-genome bisulfite, NextSeq 500, 36.3 M read pairs of 51 bp | 2.1 GB FASTQ (1.1 + 1.0 GB) | Bismark or bwa-meth to MethylDackel, M-bias, conversion QC |
| Lambda conversion control | [SRR389222](https://www.ebi.ac.uk/ena/browser/view/SRR389222) | Bisulfite reads from unmethylated lambda phage DNA (1.08 M reads), deposited with a Drosophila methylome study | 27 MB FASTQ | Measuring bisulfite non-conversion in minutes |
| HG002 nanopore 5mC and 5hmC | `s3://ont-open-data/giab_2025.01/` (public bucket, `--no-sign-request`) | Modified-base calls from the "sup" basecalling set for HG002 (flow cell PAW70337), as modkit bedMethyl files; the same folder holds a 99 GB haplotagged CRAM | 265 MB (`SAMPLE.wf_mods.ungrouped.bedmethyl.gz`) | modkit output format, genome-wide 5mC versus 5hmC, long-read versus array comparisons |
