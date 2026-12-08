---
title: "4. Single-cell and multiome"
linkTitle: "4. Single-cell & multiome"
weight: 4
math: true
---

The [single-cell and spatial theory chapter](../../sc-spatial/) already covers instruments, count statistics and the analysis from FASTQ to annotated clusters. This chapter adds what it does not: multi-modal assays, perturbation screens, the tool landscape with benchmarks, single-cell QTLs and foundation models.

## 1. Beginner: what multiome adds

| Assay | Second modality per barcode | What it answers |
|---|---|---|
| 10x Multiome | ATAC from the same nucleus | Which regulatory regions are open in a cell state |
| CITE-seq | Surface proteins via barcoded antibodies | Protein markers that RNA misses |
| Perturb-seq ([Replogle et al. 2022](https://doi.org/10.1016/j.cell.2022.05.013)) | CRISPR guide identity | Each cell is an experiment: the effect of knocking down a gene |
| scTCR/BCR-seq | Immune receptor sequence | Clonotype plus cell state (see [immunogenomics](../immunogenomics/)) |

### Worked example: why pseudobulk

Three donors, two conditions, 500 T cells per sample: 3,000 cells.

*Wrong:* run a test on 1,500 versus 1,500 cells. The test treats cells as independent replicates, but cells from one donor share that donor's genotype, age and sample handling. Standard errors shrink by about $\sqrt{500}$ and p-values become tiny.

*Right:* sum counts per donor and condition, giving 6 "bulk" libraries, and run DESeq2 or edgeR with donor as the unit of replication (paired design `~ donor + condition`). [Squair et al. 2021](https://doi.org/10.1038/s41467-021-25960-2) showed that single-cell methods that ignore this flag hundreds of false genes; pseudobulk methods do not.

## 2. Intermediate: tool landscape

| Task | Recommended | Benchmark or reference |
|---|---|---|
| Ambient RNA | SoupX, CellBender | — |
| Doublets | scDblFinder | — |
| Framework (R) | Seurat v5 ([Hao et al. 2023](https://doi.org/10.1038/s41587-023-01767-y)) | — |
| Framework (Python) | Scanpy ([Wolf et al. 2018](https://doi.org/10.1186/s13059-017-1382-0)) | — |
| Probabilistic models | scvi-tools ([Gayoso et al. 2022](https://doi.org/10.1038/s41587-021-01206-w)) | — |
| Integration | scVI, scANVI, Scanorama for complex tasks; Harmony for simple ones | scIB ([Luecken et al. 2022](https://doi.org/10.1038/s41592-021-01336-8)) |
| Differential expression | Pseudobulk + DESeq2/edgeR | [Squair et al. 2021](https://doi.org/10.1038/s41467-021-25960-2) |
| Preprocessing pipeline | nf-core/scrnaseq (Cell Ranger, STARsolo, alevin-fry, kallisto\|bustools) | — |

The best single reference is [Heumos et al. 2023](https://doi.org/10.1038/s41576-023-00586-w), *Best practices for single-cell analysis across modalities*. It recommends data-driven QC thresholds (cells more than about five median absolute deviations from the median) instead of fixed cut-offs that do not transfer between tissues.

## 3. Advanced

### 3.1 Multi-modal integration

- **Weighted nearest neighbours** (Seurat) learns, per cell, how much to trust RNA versus ATAC or protein.
- **MultiVI / totalVI** (scvi-tools) model both modalities jointly and handle cells with only one.
- **MOFA+** finds shared and modality-specific factors.

### 3.2 Single-cell eQTLs

OneK1K ([Yazar et al. 2022](https://doi.org/10.1126/science.abf3041)) sequenced peripheral blood cells from 982 donors and mapped eQTLs in 14 immune cell types; many were specific to one cell type and invisible in bulk blood. This is the most direct bridge between single-cell data and GWAS: colocalise a locus with the eQTL in the right cell type, not with a bulk-tissue average.

### 3.3 Scale

Atlases now exceed tens of millions of cells. Use the CZ CELLxGENE Census for public data and on-disk (backed) AnnData or TileDB formats so that analyses do not need the whole matrix in memory.

## 4. Future directions (2024–2026)

**Foundation models.** scGPT ([Cui et al. 2024](https://doi.org/10.1038/s41592-024-02201-0)) and Geneformer ([Theodoris et al. 2023](https://doi.org/10.1038/s41586-023-06139-9)) are transformers pre-trained on millions of cells. Peer-reviewed evaluations are sobering:

- [Kedzierska et al. 2025](https://doi.org/10.1186/s13059-025-03574-x) found that zero-shot embeddings often did worse than highly variable genes or scVI for clustering and batch integration.
- [Ahlmann-Eltze, Huber and Anders 2025](https://doi.org/10.1038/s41592-025-02772-6) found that none of the five foundation models and two other deep-learning models they tested beat simple linear or additive baselines at predicting the effect of genetic perturbations.

A reasonable position: use foundation models as embedding and annotation tools, and require any perturbation-prediction claim to beat a linear baseline. Large Perturb-seq atlases and open "virtual cell" benchmarks are where this is being tested.

Other directions: single-cell long-read isoforms, joint spatial and single-cell atlases, and population-scale single-cell cohorts for cell-type QTLs in diverse ancestries.
