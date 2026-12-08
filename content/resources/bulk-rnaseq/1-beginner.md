---
title: "1. Beginner"
linkTitle: "Beginner"
weight: 1
math: true
---

## 1.1 What is measured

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

## 1.2 Files

FASTQ → BAM/CRAM (alignment) *or* an equivalence-class table (pseudoalignment) → a **count matrix** (genes × samples) → results table. A **GTF/GFF3** annotation defines genes and transcripts; the annotation version (GENCODE or Ensembl release) belongs in the methods.

## 1.3 Units you will meet

| Unit | Formula | Use |
|---|---|---|
| CPM | count / total counts × 10⁶ | Within-gene comparison across samples |
| TPM | (count / length) / Σ(count / length) × 10⁶ | Within-sample comparison across genes |
| Raw counts | — | Input to DESeq2, edgeR, limma-voom |

> **Worked example: TPM.** Gene A is 1 kb long with 100 reads; gene B is 4 kb with 200 reads. Reads per kilobase: A = 100, B = 50; their sum is 150. TPM: A = 100/150 × 10⁶ = 666,667; B = 333,333. Gene B has more reads but half the transcripts of A, because each B transcript yields four times as many fragments.

Never feed TPM or FPKM into a count-based differential expression model: they discard the information about how many reads, and therefore how much certainty, each number rests on.

## 1.4 Worked example: DESeq2 size factors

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

## 1.5 TMM in one line

edgeR's TMM compares each sample with a reference sample through log-ratios $M_g = \log_2\!\big[(x_{g1}/N_1)/(x_{g2}/N_2)\big]$ and average log-expression $A_g$. It trims the 30% most extreme $M$ values and the 5% most extreme $A$ values, and takes a weighted mean of the remaining $M_g$ as the log scaling factor. Same assumption, different robust estimator.

## 1.6 Public datasets to practise on

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| airway ([Himes et al. 2014](https://doi.org/10.1371/journal.pone.0099625)) | GEO GSE52778; SRA SRP033351; Bioconductor package `airway` | Human airway smooth muscle cells from 4 donors, each untreated or treated with dexamethasone, albuterol or both; 16 paired-end HiSeq 2000 runs | 31.9 GB of FASTQ for all 16 runs (about 2 GB per run); the Bioconductor package holds a ready count table for the 8 untreated and dexamethasone samples | A paired design (`~ cell + dex`), a first DESeq2 and fgsea run, and a strong positive control (glucocorticoid-responsive genes) |
| Yeast, 48 replicates ([Schurch et al. 2016](https://doi.org/10.1261/rna.053959.115)) | ENA ERP004763 (PRJEB5348) | *S. cerevisiae* wild type against a *snf2* knockout, 48 biological replicates per condition, each sequenced in 7 lanes (672 runs) | 54.7 GB of FASTQ in 672 runs, about 80 MB per run | Replicate number and power, calibration of tests, with a genome small enough for a laptop |
| GEUVADIS ([Lappalainen et al. 2013](https://doi.org/10.1038/nature12531)) | ArrayExpress E-GEUV-1; ENA ERP001942 (PRJEB3366) | mRNA-seq of lymphoblastoid cell lines from 1000 Genomes individuals (465 samples, 667 runs) | 1.27 TB of FASTQ in total; use a handful of runs, or the processed files listed on the ArrayExpress page | Many samples and population structure; expression QTL and sample-size questions (Section 3.3) |
| recount3 ([Wilks et al. 2021](https://doi.org/10.1186/s13059-021-02533-6)) | Bioconductor package `recount3`; project IDs such as SRP009615 | Public human and mouse RNA-seq re-quantified with one pipeline and served as `RangedSummarizedExperiment` objects, with GTEx among its sources | Downloaded per study, so the size depends on the study | Starting from counts for any published study without running alignment |
| ARCHS4 ([Lachmann et al. 2018](https://doi.org/10.1038/s41467-018-03751-6)) | `human_gene_v2.5.h5` from the ARCHS4 download page | Gene-level counts for public human RNA-seq samples, quantified with kallisto and stored as one HDF5 file | 47.9 GB for the human gene file | Pulling a gene's expression across thousands of public samples; too large for a first exercise |
