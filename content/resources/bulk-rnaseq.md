---
title: "3. Bulk RNA-seq"
linkTitle: "3. Bulk RNA-seq"
weight: 3
math: true
---

Counting transcripts across samples and asking which genes change between conditions.

{{< figure src="images/guide/g3_library.jpg" caption="**Fig. 3.1 | Bulk RNA-seq library preparation.** Total RNA is enriched for mRNA by poly(A) selection or depleted of ribosomal RNA, fragmented and reverse-transcribed; incorporating dUTP in the second strand preserves strand information. After adapter ligation, PCR amplification and sequencing, reads are aligned to a gene model and counted per gene and sample. Created in BioRender." >}}

## 1. Beginner

### 1.1 What is measured

Ribosomal RNA is 80–90% of total RNA, so it must be removed or the library is wasted on it. Two strategies:

| Strategy | Keeps | Loses | Use |
|---|---|---|---|
| Poly(A) selection (oligo-dT beads) | Mature mRNA, polyadenylated lncRNA | Histone mRNA, most non-coding RNA, degraded RNA | Good-quality RNA, gene expression |
| rRNA depletion | mRNA, pre-mRNA (intronic reads), non-polyadenylated RNA | rRNA only | Degraded or FFPE RNA, total transcriptome |

The RNA is fragmented, converted to cDNA and sequenced. The number of reads from a gene is proportional to

$$
\text{reads} \propto \text{expression} \times \text{transcript length} \times \text{library depth}.
$$

Normalisation removes the last two factors so that samples and genes can be compared.

**Strandedness.** In the common dUTP protocol, the second cDNA strand contains uracil and is not amplified, so every read keeps the information of which strand the RNA came from. This separates overlapping genes on opposite strands and antisense transcription. Set strandedness correctly in the quantifier (Salmon infers it with `-l A`; RSeQC `infer_experiment.py` checks a BAM): a wrong setting silently discards half the reads.

### 1.2 Files

FASTQ → BAM/CRAM (alignment) *or* an equivalence-class table (pseudoalignment) → a **count matrix** (genes × samples) → results table. A **GTF/GFF3** annotation defines genes and transcripts; the annotation version (GENCODE or Ensembl release) belongs in the methods.

### 1.3 Units you will meet

| Unit | Formula | Use |
|---|---|---|
| CPM | count / total counts × 10⁶ | Within-gene comparison across samples |
| TPM | (count / length) / Σ(count / length) × 10⁶ | Within-sample comparison across genes |
| Raw counts | — | Input to DESeq2, edgeR, limma-voom |

> **Worked example: TPM.** Gene A is 1 kb long with 100 reads; gene B is 4 kb with 200 reads. Reads per kilobase: A = 100, B = 50; their sum is 150. TPM: A = 100/150 × 10⁶ = 666,667; B = 333,333. Gene B has more reads but half the transcripts of A, because each B transcript yields four times as many fragments.

Never feed TPM or FPKM into a count-based differential expression model: they discard the information about how many reads, and therefore how much certainty, each number rests on.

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

Step 3. Divide counts by the size factor. Genes A and B become identical across samples (14.1 and 14.1). Gene C becomes 70.7 versus 42.4: it is the gene that changes.

The method assumes that **most genes do not change**. If a treatment raises total transcription globally, every gene appears unchanged after normalisation; spike-in controls (ERCC) are then needed.

### 1.5 TMM in one line

edgeR's TMM compares each sample with a reference sample through log-ratios $M_g = \log_2\!\big[(x_{g1}/N_1)/(x_{g2}/N_2)\big]$ and average log-expression $A_g$. It trims the 30% most extreme $M$ values and the 5% most extreme $A$ values, and takes a weighted mean of the remaining $M_g$ as the log scaling factor. Same assumption, different robust estimator.

## 2. Intermediate: the standard workflow

{{< figure src="images/guide/g3_workflow.png" caption="**Fig. 3.2 | A standard bulk RNA-seq workflow.** After trimming and quality control (fastp, FastQC), reads are either aligned with STAR, giving BAM files for quality control (RSeQC, Qualimap) and for splicing, variant and allele-specific analyses, or quantified directly with Salmon. Transcript estimates are summarised to genes with tximport, modelled with DESeq2, edgeR or limma-voom, and followed by MA and volcano plots with shrunken fold changes and gene-set analysis. nf-core/rnaseq runs STAR and Salmon together and collects all quality control in one MultiQC report. Schematic." >}}

| Step | Tools | Notes |
|---|---|---|
| Read QC, trimming | FastQC, fastp | Adapter content, base quality |
| Alignment | STAR ([Dobin et al. 2013](https://doi.org/10.1093/bioinformatics/bts635)) | Spliced alignment; BAMs for QC, splicing and variant calling |
| Quantification | Salmon ([Patro et al. 2017](https://doi.org/10.1038/nmeth.4197)), kallisto ([Bray et al. 2016](https://doi.org/10.1038/nbt.3519)) | Models reads that map to several isoforms |
| Import | tximport | Sums transcript estimates to genes with an offset for length |
| Differential expression | DESeq2 ([Love et al. 2014](https://doi.org/10.1186/s13059-014-0550-8)), edgeR ([Robinson and Oshlack 2010](https://doi.org/10.1186/gb-2010-11-3-r25)), limma-voom ([Law et al. 2014](https://doi.org/10.1186/gb-2014-15-2-r29)) | Section 3 |
| Pipeline | nf-core/rnaseq | Runs STAR and Salmon together; the sensible default |

### 2.1 Quality control

| Metric | Typical good value (human, poly(A)) | A bad value suggests |
|---|---|---|
| Uniquely mapped reads | > 70–80% | Contamination, wrong species, degraded RNA |
| rRNA fraction | < 5% | Failed selection or depletion |
| Exonic fraction | > 60% for poly(A); lower for total RNA | Genomic DNA contamination, pre-mRNA |
| Gene-body coverage | even from 5′ to 3′ | Strong 3′ bias = degraded RNA (low RIN) |
| Strandedness | > 90% of reads on the expected strand | Wrong kit setting or unstranded library |
| Sample PCA | groups by condition | Groups by batch or RIN: confounding |

Duplication is high in RNA-seq for a good reason (highly expressed genes); do not remove duplicates without UMIs.

### 2.2 Design

{{< figure src="images/guide/g3_design.png" caption="**Fig. 3.3 | Batch must not coincide with condition.** **a**, A confounded design: all six control samples are in batch 1 and all six treated samples in batch 2, so batch and condition are the same variable and no model can separate them. **b**, A balanced design with three samples of each condition in each batch; a model of the form ~ batch + condition estimates both effects. Schematic." >}}

**Replicates.** [Schurch et al. 2016](https://doi.org/10.1261/rna.053959.115) sequenced 48 replicates per condition in yeast and recommended at least six biological replicates per group, and at least twelve when changes of every size matter. Three replicates detect only large fold changes. Depth beyond 20–30 million reads per sample adds less than another replicate.

**Pitfalls.**

- Batch confounded with condition (all controls sequenced in one run).
- Treating technical replicates as biological replicates.
- Filtering genes with a rule that depends on the condition labels.

## 3. Advanced

### 3.1 The negative binomial model

Counts of one gene across biological replicates vary more than Poisson sampling allows, because the true expression itself varies between people or cultures. DESeq2 and edgeR model counts as negative binomial:

$$
K_{gj} \sim \mathrm{NB}(\mu_{gj}, \alpha_g), \qquad \mu_{gj} = s_j\, q_{gj}, \qquad \log_2 q_{gj} = x_j^\top \beta_g, \qquad \mathrm{Var}(K_{gj}) = \mu_{gj} + \alpha_g \mu_{gj}^2 .
$$

{{< figure src="images/guide/g3_meanvar.png" caption="**Fig. 3.4 | RNA-seq counts are overdispersed, and dispersion estimates benefit from shrinkage.** Simulated counts for 5,000 genes in 6 replicates. **a**, Per-gene variance against mean. The variance grows faster than the mean, as the negative binomial predicts (orange; variance = mean + α·mean²) and the Poisson does not (blue). **b**, Per-gene dispersion estimates (grey) scatter widely around the true trend (black); shrinking them towards the trend (orange) removes most of the noise. The shrinkage shown is a simple empirical-Bayes weight on the log scale that illustrates the principle; it is not the DESeq2 estimator. Data are simulated." >}}

The dispersion $\alpha_g$ is the key quantity. With three to six replicates, a gene's own estimate is very noisy (Fig. 3.4b), so both tools **shrink** it towards a trend fitted across all genes. Shrinking dispersion is what makes small experiments usable at all. DESeq2 also shrinks log fold changes (apeglm), which gives better rankings than raw estimates, particularly for low counts.

> **Worked example: a Wald test.** A gene has $\widehat{\mathrm{LFC}} = 1.2$ with standard error 0.35. Then $z = 1.2/0.35 = 3.43$ and $p = 2\Phi(-3.43) = 6 \times 10^{-4}$. Whether that survives depends on how many genes were tested (next section).

limma-voom takes a different route: it transforms counts to log-CPM, estimates how the variance depends on the mean, and gives each observation a precision weight. It then uses limma's linear models with empirical-Bayes moderated variances. It handles complex designs, random effects (via `duplicateCorrelation` or dream) and large samples well.

### 3.2 Multiple testing

With 20,000 genes, 5% of them (1,000) would pass $p < 0.05$ by chance. The **Benjamini–Hochberg** procedure controls the false discovery rate (FDR): the expected fraction of false positives among the genes called.

> **Worked example: BH.** Eight sorted p-values: 0.001, 0.008, 0.039, 0.041, 0.042, 0.060, 0.074, 0.205. Compute $p_{(i)} \cdot m / i$ with $m = 8$: 0.008, 0.032, 0.104, 0.082, 0.067, 0.080, 0.085, 0.205. Then take the running minimum from the bottom up: q = 0.008, 0.032, 0.067, 0.067, 0.067, 0.080, 0.085, 0.205. At FDR 5%, only the first two genes are called.

DESeq2 also applies **independent filtering**: genes with counts too low to ever reach significance are removed before the correction, which increases power without breaking FDR control.

{{< figure src="images/guide/g3_ma_volcano.png" caption="**Fig. 3.5 | MA and volcano plots of a differential-expression test.** Simulated experiment with 10,000 genes, 4 versus 4 samples and 10% of genes truly changed. **a**, Log₂ fold change (M) against mean log₂ normalised count (A). **b**, −log₁₀*P* against log₂ fold change. Orange, false discovery rate < 5% (197 genes). For illustration, the test is a Welch *t*-test on log₂ normalised counts with Benjamini–Hochberg correction; a negative binomial model with shrunken dispersions has more power at this sample size. Data are simulated." >}}

### 3.3 Large population samples

[Li et al. 2022](https://doi.org/10.1186/s13059-022-02648-4) permuted labels in population-scale datasets (GTEx, TCGA, hundreds of samples) and found that DESeq2 and edgeR declared many genes significant under the null, because a few outliers violate the negative binomial assumption. The Wilcoxon rank-sum test controlled the false discovery rate. For n in the hundreds, use a rank test or limma-voom and check calibration with permutations.

### 3.4 Batch effects

Put batch in the design matrix (`~ batch + condition`) rather than correcting first and testing second, which underestimates uncertainty. If batch is unknown, estimate hidden factors with RUVSeq ([Risso et al. 2014](https://doi.org/10.1038/nbt.2931)) or surrogate variables. For visualisation or clustering only, ComBat-seq ([Zhang et al. 2020](https://doi.org/10.1093/nargab/lqaa078)) adjusts counts directly.

### 3.5 Gene sets

Two families of tests ask whether a pathway, not a gene, responds:

- **Over-representation** (ORA) takes the list of significant genes and asks whether a pathway is over-represented, using the hypergeometric distribution.
- **Rank-based** tests (GSEA, fgsea) use all genes ranked by a statistic and ask whether the pathway's genes sit near the top or bottom. No threshold needed.

> **Worked example: ORA.** 20,000 genes tested; 1,000 called; a pathway has 200 genes, 25 of them called. Expected by chance: $1000 \times 200 / 20000 = 10$, so the enrichment is 2.5-fold. The hypergeometric probability of 25 or more is $2.3 \times 10^{-5}$. Use the genes that were actually tested as the background, not the whole genome: genes never expressed in the tissue cannot be called and inflate the apparent enrichment.

### 3.6 Isoforms and splicing

Differential transcript usage (DRIMSeq, DEXSeq on Salmon output) and event-level splicing with rMATS ([Shen et al. 2014](https://doi.org/10.1073/pnas.1419161111)) answer different questions from gene-level DE: a gene can keep its total output while switching isoform. Long-read RNA-seq identifies full-length isoforms directly. The LRGASP consortium ([Pardo-Palacios et al. 2024](https://doi.org/10.1038/s41592-024-02298-3)) found that longer, more accurate reads identify transcripts better, while quantification was still more accurate from greater read depth, which short reads provide more cheaply.

## 4. Future directions (2024–2026)

- Long-read isoform atlases per sample, and direct RNA sequencing that calls modifications (m6A, pseudouridine) in the same read.
- Pantranscriptomes matched to pangenome haplotypes (HPRC Release 2, *preprint*), which reduce reference bias in allele-specific expression.
- Read-level allele-specific expression on personal or graph genomes.

## 5. Bridge to statistical genetics

Expression is the classic molecular trait for QTL mapping. GTEx v8 ([GTEx Consortium 2020](https://doi.org/10.1126/science.aaz1776)) maps eQTLs across 49 tissues. **Colocalisation** ([coloc; Giambartolomei et al. 2014](https://doi.org/10.1371/journal.pgen.1004383)) asks whether a GWAS signal and an eQTL share one causal variant, giving posterior probabilities for five hypotheses: H0 no association, H1 GWAS only, H2 eQTL only, H3 two distinct causal variants, H4 one shared variant. A PP.H4 above 0.8 is the usual evidence of a shared signal. Most eQTL resources are of European ancestry, so colocalisation in East and Southeast Asian GWAS is often underpowered; ancestry-matched eQTL data are one of the clearest gaps.

## 6. Exercises

<details>
<summary>1. Gene X: 2 kb, 300 reads. Gene Y: 0.5 kb, 150 reads. Which has the higher TPM in this sample?</summary>

RPK: X = 150, Y = 300. Y has twice the TPM of X despite half the reads.
</details>

<details>
<summary>2. Counts for one gene: sample 1 = 40, sample 2 = 90; size factors 0.8 and 1.5. What are the normalised counts?</summary>

40/0.8 = 50 and 90/1.5 = 60: a fold change of 1.2, not the raw 2.25.
</details>

<details>
<summary>3. Five p-values: 0.002, 0.010, 0.020, 0.300, 0.800. Which pass BH at 5%?</summary>

$p \cdot 5/i$: 0.010, 0.025, 0.033, 0.375, 0.800. The running minimum leaves the first three below 0.05.
</details>

<details>
<summary>4. All controls were extracted in March and all treated samples in June. What can you conclude?</summary>

Nothing about treatment alone: extraction date and condition are confounded. Report it as a limitation, or re-run with a balanced design.
</details>
