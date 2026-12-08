---
title: "5. Chromatin accessibility: ATAC-seq and scATAC-seq"
linkTitle: "5. Chromatin accessibility"
weight: 5
math: true
---

Where the genome is open, and therefore where transcription factors can bind.

## 1. Beginner

### 1.1 What is measured

ATAC-seq ([Buenrostro et al. 2013](https://doi.org/10.1038/nmeth.2688)) uses the Tn5 transposase, loaded with sequencing adapters, to cut and tag DNA in one step. Tn5 inserts preferentially where DNA is not wrapped around nucleosomes, so read density marks open chromatin: promoters, enhancers and insulators.

The fragment-length distribution is the assay's fingerprint: a peak below 100 bp (nucleosome-free), then peaks near 200, 400 and 600 bp (one, two and three nucleosomes). A library without this ladder is usually degraded or over-digested.

### 1.2 Files

BAM → (single cell) `fragments.tsv.gz`, one line per fragment with its cell barcode → peaks (BED or narrowPeak) → bigWig coverage tracks → a peak × sample (or peak × cell) count matrix.

### 1.3 Worked example: the two QC numbers

**TSS enrichment.** Pile up Tn5 insertions around every transcription start site. If the mean depth at the TSS centre is 50 and the mean depth in the flanks (about ±2 kb) is 5,

$$
\text{TSS enrichment} = 50 / 5 = 10.
$$

**FRiP** (fraction of reads in peaks). With 6 million of 20 million usable reads in peaks,

$$
\text{FRiP} = 6 / 20 = 0.30.
$$

ENCODE's ATAC-seq standards treat FRiP above 0.3 as ideal (above 0.2 acceptable) and, for the GRCh38 RefSeq TSS annotation, TSS enrichment above 7 as ideal. The cut-offs depend on the annotation used, so compare like with like.

## 2. Intermediate: the bulk workflow

| Step | Tools | Notes |
|---|---|---|
| Trim, align | Trim Galore or fastp; Bowtie2 or BWA-MEM2 | Paired-end |
| Filter | Remove mitochondrial reads, duplicates, ENCODE blacklist regions ([Amemiya et al. 2019](https://doi.org/10.1038/s41598-019-45839-z)) | Mito reads can be half the library |
| Tn5 shift | +4 bp on the + strand, −5 bp on the − strand | Centres the insertion site |
| Peak calling | MACS3 (successor of MACS2), Genrich | Call on pooled and per-replicate data |
| Reproducibility | IDR or consensus peaks | See the [ChIP-seq chapter](../chip-seq/) |
| Differential accessibility | DiffBind, DESeq2/edgeR on peak counts | Same count models as RNA-seq |
| Pipeline | nf-core/atacseq | — |

## 3. Advanced

### 3.1 Single-cell ATAC

scATAC data are extremely sparse: a cell may have a few thousand fragments over a hundred thousand peaks, most counts are 0 or 1. Dimensionality reduction therefore uses latent semantic indexing (TF-IDF then SVD) or spectral embedding rather than PCA on log counts.

| Tool | Strength | Reference |
|---|---|---|
| ArchR | Memory-efficient, arrow files, full workflow in R | [Granja et al. 2021](https://doi.org/10.1038/s41588-021-00790-6) |
| Signac | Seurat integration, multiome | [Stuart et al. 2021](https://doi.org/10.1038/s41592-021-01282-5) |
| SnapATAC2 | Fast spectral embedding, Python, scales to millions of cells | [Zhang et al. 2024](https://doi.org/10.1038/s41592-023-02139-9) |

Benchmarks: [Luo et al. 2024](https://doi.org/10.1186/s13059-024-03356-x) found SnapATAC/SnapATAC2 best at separating complex cell-type structure; LSI-based pipelines showed a library-size bias; SnapATAC2 was fastest and ArchR used least memory. [De Rop et al. 2024](https://doi.org/10.1038/s41587-023-01881-x) compared eight scATAC protocols across 47 experiments on the same sample, and showed that data quality differs more by protocol than by analysis method.

### 3.2 Motifs and sequence models

> **Worked example: chromVAR deviation.** For one cell and one motif, count fragments in all peaks that contain the motif: observed 120. From the cell's total fragments and each peak's average accessibility across cells, the expected count is 100. The raw deviation is $(120 - 100)/100 = 0.20$. chromVAR ([Schep et al. 2017](https://doi.org/10.1038/nmeth.4401)) repeats this for background peak sets matched on GC content and accessibility, and reports a z-score: how unusual 0.20 is for this cell.

Sequence-to-function models predict accessibility or binding from DNA sequence alone, then score a variant by predicting both alleles: BPNet ([Avsec et al. 2021](https://doi.org/10.1038/s41588-021-00782-6)) at base resolution for transcription factor binding, and Enformer ([Avsec et al. 2021](https://doi.org/10.1038/s41592-021-01252-x)) over long windows for expression and chromatin.

## 4. Future directions (2024–2026)

- Joint scATAC + RNA atlases across tissues and ancestries.
- Large multimodal sequence models such as AlphaGenome ([Avsec et al. 2026](https://doi.org/10.1038/s41586-025-10014-0)) that predict accessibility, expression and splicing together; useful for prioritising non-coding variants, but they still need validation on your population.
- Single-molecule long-read accessibility (Fiber-seq), which reads accessibility, methylation and sequence on the same molecule and is haplotype-resolved; HPRC Release 2 includes such a map *(preprint)*.

## 5. Bridge to statistical genetics

**Chromatin accessibility QTLs (caQTLs)** often explain GWAS loci that eQTLs miss, because a variant can change accessibility in a cell type or state that bulk expression data do not capture. In peripheral blood cells, [Mu et al. 2025](https://doi.org/10.1016/j.xgen.2025.101061) found that adding caQTLs to eQTLs substantially increased the fraction of GWAS loci with a colocalising molecular trait.

Cell-type-specific peaks also define annotations for **stratified LD score regression** ([Finucane et al. 2015](https://doi.org/10.1038/ng.3404)), which tests whether a trait's heritability is enriched in a cell type's open chromatin.
