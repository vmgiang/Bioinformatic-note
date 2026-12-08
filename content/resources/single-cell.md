---
title: "4. Single-cell and multiome"
linkTitle: "4. Single-cell & multiome"
weight: 4
math: true
---

The [single-cell and spatial theory chapter](../../sc-spatial/) covers instruments, count statistics and the analysis from FASTQ to annotated clusters. This chapter adds what it does not: multi-modal assays, pooled designs, statistics at the level of donors, the tool landscape with benchmarks, single-cell QTLs and foundation models.

{{< figure src="images/guide/g4_assays.jpg" caption="**Fig. 4.1 | Three multimodal single-cell assays.** **a**, 10x Multiome reads mRNA and open-chromatin fragments from the same nucleus in one droplet. **b**, CITE-seq reads mRNA together with surface proteins tagged by DNA-barcoded antibodies. **c**, Perturb-seq reads the CRISPR guide RNA of each cell together with its transcriptome, linking the perturbation to its knockdown effect. Created in BioRender." >}}

## 1. Beginner

### 1.1 What multiome adds

| Assay | Second modality per barcode | What it answers |
|---|---|---|
| 10x Multiome | ATAC from the same nucleus | Which regulatory regions are open in a cell state; links enhancers to genes |
| CITE-seq | Surface proteins via barcoded antibodies | Protein markers that RNA misses (CD4 vs CD8 T cells, for example) |
| Perturb-seq ([Replogle et al. 2022](https://doi.org/10.1016/j.cell.2022.05.013)) | CRISPR guide identity | Each cell is an experiment: the effect of knocking down one gene |
| scTCR/BCR-seq | Immune receptor sequence | Clonotype plus cell state (see [immunogenomics](../immunogenomics/)) |

### 1.2 Pooling samples and the doublet problem

A droplet sometimes captures two cells. On the original 10x Chromium chips the multiplet rate grows roughly linearly with load, about 0.8% per 1,000 recovered cells:

> **Worked example.** Loading for 10,000 recovered cells gives about $10 \times 0.8\% = 8\%$ doublets, 800 barcodes that look like hybrid cell types. Loading for 20,000 cells gives about 16%.

Pooling several donors in one channel and assigning each cell back to its donor lets you load more cells per channel and detect doublets at the same time. Two ways:

- **Cell hashing**: label each sample with a barcoded antibody or lipid before pooling.
- **Genotype demultiplexing**: use the donors' own SNPs in the reads. Demuxlet ([Kang et al. 2018](https://doi.org/10.1038/nbt.4042)) needs donor genotypes; souporcell ([Heaton et al. 2020](https://doi.org/10.1038/s41592-020-0820-1)) and Vireo ([Huang et al. 2019](https://doi.org/10.1186/s13059-019-1865-2)) cluster cells by genotype without them. A cell whose reads carry alleles from two donors is a doublet.

Genotype demultiplexing is the natural entry point for anyone from population genetics: it is a mixture model over genotype likelihoods, applied per cell.

### 1.3 Worked example: why pseudobulk

{{< figure src="images/guide/g4_pseudobulk.png" caption="**Fig. 4.2 | Pseudobulk aggregation makes donors, not cells, the unit of replication.** Counts from all cells of one type in one sample (about 500 cells each) are summed, giving one library per donor and condition (3 donors × 2 conditions = 6 libraries), which are tested with DESeq2 or edgeR under a ~ donor + condition design. Testing 1,500 versus 1,500 cells instead treats cells as independent replicates and makes *P* values far too small. Schematic." >}}

Three donors, two conditions, 500 T cells per sample: 3,000 cells.

*Wrong:* run a test on 1,500 versus 1,500 cells. The test treats cells as independent replicates, but cells from one sample share that donor's genotype, age and handling. Standard errors shrink by about $\sqrt{500}$ and p-values become tiny.

*Right:* sum counts per donor and condition, giving 6 "bulk" libraries, and run DESeq2 or edgeR with donor as the unit of replication (paired design `~ donor + condition`). [Squair et al. 2021](https://doi.org/10.1038/s41467-021-25960-2) showed that methods treating cells as replicates flag hundreds of genes with no true change, and pseudobulk methods do not.

{{< figure src="images/guide/g4_pseudobulk_null.png" caption="**Fig. 4.3 | Treating cells as replicates inflates false positives.** *P*-value distributions for 1,000 simulated genes with no effect of condition but with donor and sample variation. **a**, A Wilcoxon test with cells as replicates (1,500 versus 1,500 cells) calls 69% of genes at *P* < 0.05. **b**, A paired test on pseudobulk counts calls 5%, as expected under the null. Dashed lines, the uniform distribution expected under the null. Data are simulated." >}}

## 2. Intermediate: tool landscape

| Task | Recommended | Benchmark or reference |
|---|---|---|
| Ambient RNA | SoupX, CellBender | — |
| Doublets | scDblFinder; genotype demultiplexing for pooled samples | — |
| Framework (R) | Seurat v5 ([Hao et al. 2023](https://doi.org/10.1038/s41587-023-01767-y)) | — |
| Framework (Python) | Scanpy ([Wolf et al. 2018](https://doi.org/10.1186/s13059-017-1382-0)) | — |
| Probabilistic models | scvi-tools ([Gayoso et al. 2022](https://doi.org/10.1038/s41587-021-01206-w)) | — |
| Integration | See Fig. 4.4 | scIB ([Luecken et al. 2022](https://doi.org/10.1038/s41592-021-01336-8)) |
| Differential expression | Pseudobulk + DESeq2/edgeR | [Squair et al. 2021](https://doi.org/10.1038/s41467-021-25960-2) |
| Differential abundance | propeller ([Phipson et al. 2022](https://doi.org/10.1093/bioinformatics/btac582)), Milo ([Dann et al. 2022](https://doi.org/10.1038/s41587-021-01033-z)) | — |
| Preprocessing pipeline | nf-core/scrnaseq (Cell Ranger, STARsolo, alevin-fry, kallisto\|bustools) | — |

The best single reference is [Heumos et al. 2023](https://doi.org/10.1038/s41576-023-00586-w), *Best practices for single-cell analysis across modalities*. It recommends data-driven QC thresholds (cells more than about five median absolute deviations from the median) rather than fixed cut-offs that do not transfer between tissues.

{{< figure src="images/guide/g4_integration.png" caption="**Fig. 4.4 | Choosing an integration method by the problem.** Few batches with similar cell types (Harmony, Seurat RPCA); atlases with many studies and nested batches (scVI, or scANVI when labels exist); mapping new data onto an existing reference (scArches, scANVI query mapping); and two modalities per cell (WNN, MultiVI, totalVI, MOFA+). In the scIB benchmark, scANVI, Scanorama and scVI performed best on complex integration tasks. Every result should be checked for both batch mixing and conservation of biological variation, because over-correction erases real differences. Schematic." >}}

**Differential abundance.** A change in the proportion of a cell type between conditions is not a change in expression and needs its own test. Cell-type proportions are compositional (they sum to one), so a rise in one type forces others to fall. propeller tests proportions with a linear model on transformed fractions; Milo tests abundance in overlapping neighbourhoods of the k-nearest-neighbour graph, without requiring clusters.

## 3. Advanced

### 3.1 Multi-modal integration

- **Weighted nearest neighbours** (Seurat) learns, per cell, how much to trust RNA versus ATAC or protein.
- **MultiVI / totalVI** (scvi-tools) model both modalities jointly and handle cells with only one.
- **MOFA+** finds factors shared across modalities and factors specific to one.

### 3.2 Single-cell eQTLs

OneK1K ([Yazar et al. 2022](https://doi.org/10.1126/science.abf3041)) profiled peripheral blood cells from 982 donors and mapped eQTLs in 14 immune cell types; many were specific to one cell type and invisible in bulk blood. The design is pooled: 1.27 million cells from many donors per lane, demultiplexed by genotype. Analysis is pseudobulk per donor and cell type, then a standard eQTL model. Colocalise a GWAS locus with the eQTL in the right cell type, not with a bulk-tissue average.

### 3.3 Scale

Atlases now exceed tens of millions of cells. Use the CZ CELLxGENE Census for public data and on-disk (backed) AnnData or TileDB formats, so that analyses do not need the whole matrix in memory.

## 4. Future directions (2024–2026)

**Foundation models.** scGPT ([Cui et al. 2024](https://doi.org/10.1038/s41592-024-02201-0)) and Geneformer ([Theodoris et al. 2023](https://doi.org/10.1038/s41586-023-06139-9)) are transformers pre-trained on millions of cells. Peer-reviewed evaluations are sobering:

- [Kedzierska et al. 2025](https://doi.org/10.1186/s13059-025-03574-x) found that zero-shot embeddings often did worse than highly variable genes or scVI for clustering and batch integration.
- [Ahlmann-Eltze, Huber and Anders 2025](https://doi.org/10.1038/s41592-025-02772-6) found that none of the five foundation models and two other deep-learning models they tested beat simple linear or additive baselines at predicting the effect of genetic perturbations.

A reasonable position: use foundation models as embedding and annotation tools, and require any perturbation-prediction claim to beat a linear baseline. Large Perturb-seq atlases and open "virtual cell" benchmarks are where this is being tested.

Other directions: single-cell long-read isoforms, joint spatial and single-cell atlases, and population-scale single-cell cohorts for cell-type QTLs in diverse ancestries.

## 5. Exercises

<details>
<summary>1. You load a 10x channel for 15,000 recovered cells (original chips). About how many doublets?</summary>

About $15 \times 0.8\% = 12\%$, roughly 1,800 barcodes.
</details>

<details>
<summary>2. Two conditions, 4 donors each, 2,000 cells per donor. How many replicates does a pseudobulk test have per group?</summary>

Four: donors, not cells, are the replicates.
</details>

<details>
<summary>3. B cells rise from 10% to 20% of PBMCs after treatment, while their gene expression is unchanged. What does a pseudobulk DE test on all PBMCs show?</summary>

B-cell markers appear "up-regulated" in the bulk of PBMCs. The change is in composition, not expression; test DE within cell types and abundance separately.
</details>
