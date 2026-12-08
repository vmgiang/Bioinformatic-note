---
title: "3. Bulk RNA-seq"
linkTitle: "3. Bulk RNA-seq"
weight: 3
math: true
---

Counting transcripts across samples and asking which genes change between conditions.

## 1. Beginner

### 1.1 What is measured

RNA is selected (poly-A capture for mRNA, or rRNA depletion to keep non-polyadenylated RNA), fragmented, reverse-transcribed to cDNA and sequenced. The number of reads from a gene is proportional to

$$
\text{reads} \propto \text{expression} \times \text{transcript length} \times \text{library depth}.
$$

Normalisation removes the last two factors so that samples and genes can be compared.

### 1.2 Files

FASTQ → BAM/CRAM (alignment) *or* an equivalence-class table (pseudoalignment) → a **count matrix** (genes × samples) → results table. A **GTF/GFF3** annotation defines genes and transcripts; the annotation version (GENCODE or Ensembl release) belongs in the methods.

### 1.3 Units you will meet

| Unit | Formula | Use |
|---|---|---|
| CPM | count / total counts × 10⁶ | Within-gene comparison across samples |
| TPM | (count / length) / Σ(count / length) × 10⁶ | Within-sample comparison across genes |
| Raw counts | — | Input to DESeq2, edgeR, limma-voom |

Never feed TPM or FPKM into a count-based differential expression model.

### 1.4 Worked example: DESeq2 size factors

Three genes in two samples:

| Gene | Sample 1 | Sample 2 | Geometric mean |
|---|---|---|---|
| A | 10 | 20 | $\sqrt{10 \times 20} = 14.14$ |
| B | 100 | 200 | 141.4 |
| C | 50 | 60 | 54.77 |

Step 1. Divide each count by the gene's geometric mean.
Sample 1: 10/14.14 = 0.707, 100/141.4 = 0.707, 50/54.77 = 0.913.
Sample 2: 1.414, 1.414, 1.095.

Step 2. The size factor is the median of each column: $s_1 = 0.707$, $s_2 = 1.414$.

Step 3. Divide counts by the size factor. Genes A and B become identical across samples (A: 14.1 and 14.1). Gene C becomes 70.7 versus 42.4: it is the gene that changes.

The method assumes that **most genes do not change**. If a treatment raises total transcription globally, every gene appears unchanged after normalisation; spike-in controls are then needed.

### 1.5 Worked example: TMM in one line

edgeR's TMM compares each sample with a reference sample through log-ratios $M_g = \log_2\!\big[(x_{g1}/N_1)/(x_{g2}/N_2)\big]$ and average log-expression $A_g$. It trims the 30% most extreme $M$ values and the 5% most extreme $A$ values, and takes a weighted mean of the remaining $M_g$ as the log scaling factor. Same assumption, different robust estimator.

## 2. Intermediate: the standard workflow

| Step | Tools | Notes |
|---|---|---|
| Read QC, trimming | FastQC, fastp | Adapter content, base quality |
| Alignment | STAR ([Dobin et al. 2013](https://doi.org/10.1093/bioinformatics/bts635)) | Gives BAMs for QC, splicing and variant calling |
| Quantification | Salmon ([Patro et al. 2017](https://doi.org/10.1038/nmeth.4197)), kallisto ([Bray et al. 2016](https://doi.org/10.1038/nbt.3519)) | Models reads that map to several isoforms |
| Import | tximport | Sums transcript estimates to genes with an offset for length |
| Differential expression | DESeq2 ([Love et al. 2014](https://doi.org/10.1186/s13059-014-0550-8)), edgeR ([Robinson and Oshlack 2010](https://doi.org/10.1186/gb-2010-11-3-r25)), limma-voom ([Law et al. 2014](https://doi.org/10.1186/gb-2014-15-2-r29)) | See below |
| Pipeline | nf-core/rnaseq | Runs STAR and Salmon together; the sensible default |

**QC to look at:** mapping rate, rRNA fraction, 3′ bias along gene bodies (RSeQC, Qualimap), inferred strandedness, duplication rate, and a PCA of samples coloured by condition *and* by batch.

**Replicates.** [Schurch et al. 2016](https://doi.org/10.1261/rna.053959.115) sequenced 48 replicates per condition in yeast and recommended at least six biological replicates per group, and at least twelve when changes of every size matter. Three replicates detect only large fold changes.

**Pitfalls.**

- Batch confounded with condition (all controls sequenced in one run). No statistical method can separate them afterwards.
- Treating technical replicates as biological replicates.
- Filtering genes with a rule that depends on the condition labels.

## 3. Advanced

### 3.1 The models

DESeq2 and edgeR model counts as negative binomial with mean $\mu_{gj} = s_j q_{gj}$ and variance $\mu + \alpha_g \mu^2$, where $\alpha_g$ is a gene-specific dispersion shrunk towards a trend across genes. Shrinking dispersion is what makes three replicates usable at all. DESeq2 also shrinks log fold changes (apeglm), which gives better rankings than raw estimates.

limma-voom models log-CPM with precision weights from the mean–variance trend. It handles complex designs, random effects (via `duplicateCorrelation` or dream) and large samples well.

### 3.2 Large population samples

[Li et al. 2022](https://doi.org/10.1186/s13059-022-02648-4) permuted labels in population-scale datasets (GTEx, TCGA, hundreds of samples) and found that DESeq2 and edgeR declared many genes significant under the null, because a few outliers violate the negative binomial assumption. The Wilcoxon rank-sum test controlled the false discovery rate. For n in the hundreds, use a rank test or limma-voom and check calibration with permutations.

### 3.3 Batch effects

Put batch in the design matrix (`~ batch + condition`) rather than correcting first and testing second. If batch is unknown, estimate hidden factors with RUVSeq ([Risso et al. 2014](https://doi.org/10.1038/nbt.2931)) or surrogate variables. For visualisation or clustering only, ComBat-seq ([Zhang et al. 2020](https://doi.org/10.1093/nargab/lqaa078)) adjusts counts directly.

### 3.4 Isoforms and splicing

Differential transcript usage (DRIMSeq, DEXSeq on Salmon output) and event-level splicing with rMATS ([Shen et al. 2014](https://doi.org/10.1073/pnas.1419161111)) answer different questions from gene-level DE. Long-read RNA-seq identifies full-length isoforms directly. The LRGASP consortium ([Pardo-Palacios et al. 2024](https://doi.org/10.1038/s41592-024-02298-3)) found that longer, more accurate reads identify transcripts better, while quantification was still more accurate from greater read depth, which short reads provide more cheaply.

## 4. Future directions (2024–2026)

- Long-read isoform atlases per sample, and direct RNA sequencing that calls modifications (m6A, pseudouridine) in the same read.
- Pantranscriptomes matched to pangenome haplotypes (HPRC Release 2, *preprint*), which reduce reference bias in allele-specific expression.
- Read-level allele-specific expression on personal or graph genomes.

## 5. Bridge to statistical genetics

Expression is the classic molecular trait for QTL mapping. GTEx v8 ([GTEx Consortium 2020](https://doi.org/10.1126/science.aaz1776)) maps eQTLs across 49 tissues. **Colocalisation** ([coloc; Giambartolomei et al. 2014](https://doi.org/10.1371/journal.pgen.1004383)) asks whether a GWAS signal and an eQTL share one causal variant, giving posterior probabilities for five hypotheses (no association, GWAS only, eQTL only, two distinct variants, one shared variant). Most eQTL resources are of European ancestry, so colocalisation in East and Southeast Asian GWAS is often underpowered; ancestry-matched eQTL data are one of the clearest gaps.
