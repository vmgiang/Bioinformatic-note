---
title: "1. Why measure single cells, and why keep their location"
linkTitle: "1. Why single cells and space"
weight: 1
math: true
next: /sc-spatial/02-single-cell-technology
---

## 1.1 Three ways to look at the same tissue

A piece of tissue is a mixture of many cell types, each in many states, arranged in a specific spatial architecture. Three technologies see this mixture differently (Fig. 1).

{{< figure src="images/sc-spatial/bulk-sc-spatial.jpg" caption="**Fig. 1 | What bulk, single-cell and spatial transcriptomics keep and lose.** **a**, Bulk RNA-seq homogenises a tissue of epithelial, immune and fibroblast cells and reports one averaged profile, losing both cell identity and location. **b**, Single-cell RNA-seq gives one profile per cell, which can be clustered, but loses location. **c**, Spatial transcriptomics measures expression on a tissue section and keeps expression and location together. Created in BioRender." >}}

**Bulk RNA-seq** measures one averaged profile per sample. If a sample contains $K$ cell types in proportions $\pi_k$, and cell type $k$ expresses gene $g$ at mean level $\mu_{kg}$, the bulk measurement of gene $g$ is

$$
\bar{x}_g = \sum_{k=1}^{K} \pi_k\, \mu_{kg}, \qquad \sum_k \pi_k = 1. \tag{1}
$$

For each gene, the right-hand side of equation (1) holds $K$ unknown proportions and $K$ unknown expression levels; the left-hand side is a single measured number. A change in $\bar{x}_g$ between two conditions can come from a change in expression ($\mu_{kg}$) or from a change in composition ($\pi_k$), and bulk data alone cannot tell them apart.

**Single-cell RNA-seq (scRNA-seq)** breaks the tissue into individual cells and measures each one, so both $\pi_k$ and $\mu_{kg}$ become observable. The price is that the tissue is dissociated: we know which cells exist but not where they were.

**Spatial transcriptomics** measures expression in a tissue section without dissociating it, so each measurement keeps its coordinates. Depending on the platform, the unit of measurement is a spot containing several cells, a square smaller than a cell, or a single RNA molecule.

> [!NOTE] Worked example: bulk changes although no cell changes
>
> A tissue contains cell types A and B. Gene $g$ is expressed at 10 counts per cell in type A and 1 in type B, identically in healthy and diseased tissue. Healthy tissue is 20% A; diseased tissue is 60% A. From equation (1):
>
> $$\bar{x}^{\text{healthy}} = 0.2 \times 10 + 0.8 \times 1 = 2.8, \qquad \bar{x}^{\text{disease}} = 0.6 \times 10 + 0.4 \times 1 = 6.4 .$$
>
> Bulk RNA-seq reports gene $g$ as up 2.3-fold in disease, a textbook "differentially expressed gene", although no cell changed its expression (Fig. 2). Single-cell data separate the two explanations: $\mu_{kg}$ is unchanged and $\pi_A$ tripled. This is the reason composition-aware analysis (deconvolution, differential abundance) appears throughout this chapter.

{{< figure src="images/sc-spatial/composition.png" caption="**Fig. 2 | A change in composition alone can change bulk expression.** **a**, Mean expression per cell type is identical in control (grey) and disease (red). **b**, The fraction of cell type A triples, from 20% to 60%. **c**, The bulk average rises 2.3-fold, from 2.8 to 6.4. Values computed from equation (1) with the numbers of the worked example." >}}

## 1.2 What a single-cell dataset looks like

After processing, an scRNA-seq experiment becomes a count matrix $X$ of $n$ cells by $G$ genes, where $x_{ig}$ is the number of distinct mRNA molecules of gene $g$ detected in cell $i$. Three properties shape every method that follows.

- **It is wide.** $n$ ranges from thousands to millions of cells; $G$ is about 20,000 to 30,000 genes.
- **It is very sparse.** With droplet methods, often more than 90% of entries are zero. A typical cell yields a few thousand detected molecules out of the hundreds of thousands of mRNA molecules it contains, so a gene with a modest expression level is often simply not sampled (Section [8]({{< relref "/sc-spatial/08-count-statistics.md" >}})).
- **Its replicate is hierarchical.** Cells are nested within samples, samples within donors, and donors within conditions. Ten thousand cells from one patient are still one patient.

Two terms need to be kept apart from the start. A **cell type** is a relatively stable identity linked to developmental origin (hepatocyte, T cell, fibroblast). A **cell state** is a condition that can change within one type: cycling, activated, stressed, hypoxic. The same cluster in a dataset can be a type or a state, and much of the interpretive work is deciding which.

> [!TIP] Bridge from statistical genetics: the same objects under different names
>
> | Population genomics | Single-cell and spatial |
> |---|---|
> | Sample × variant genotype matrix (0/1/2) | Cell × gene count matrix (counts, mostly zero) |
> | PCA reveals ancestry structure | PCA followed by a kNN graph reveals cell types and states |
> | Population stratification confounds association | Batch effects confound comparisons between conditions |
> | Reference panel and imputation | Reference atlas and label transfer; deconvolution |
> | LD: nearby variants are correlated | Spatial autocorrelation: nearby spots and cells are correlated |
> | Relatedness: related individuals are not independent | Pseudoreplication: cells from one donor are not independent |
> | eQTL in bulk tissue | Single-cell eQTL by cell type and state |

## 1.3 More than RNA from one cell

The same cell can be measured at several molecular layers (Fig. 3). Some assays measure one layer per cell (scATAC-seq for chromatin accessibility); multi-omic assays measure two or more layers in the same cell (10x Multiome for RNA plus ATAC; CITE-seq for RNA plus surface proteins). Section [2.5]({{< relref "/sc-spatial/02-single-cell-technology.md#25-modalities-beyond-rna" >}}) describes the common ones.

{{< figure src="images/sc-spatial/modalities.jpg" caption="**Fig. 3 | Molecular layers that can be measured in single cells.** Genome (scDNA-seq; copy number and SNVs), chromatin accessibility (scATAC-seq), DNA methylation (snmC-seq, scBS-seq), transcriptome (scRNA-seq, snRNA-seq), surface proteins (CITE-seq; antibody-derived tags), immune receptors (scTCR-seq and scBCR-seq; V(D)J) and perturbations (Perturb-seq; CRISPR guide RNA plus scRNA-seq). Created in BioRender." >}}

## 1.4 A short history

Figure 4 places the key technologies on a timeline. Three periods stand out.

{{< figure src="images/sc-spatial/timeline.png" caption="**Fig. 4 | Milestones in single-cell and spatial transcriptomics, 2009–2026.** Years are those of first publication (paper or preprint, online date) or commercial launch. The three bands mark the birth of scRNA-seq (2009–2014), high throughput and the arrival of spatial methods (2015–2019), and high resolution and AI (2020–2026). Some items are covered later in the chapter; others are given for context only." >}}

**Birth of scRNA-seq (2009–2014).** Tang and colleagues sequenced the transcriptome of a single mouse blastomere in 2009 ([Tang et al. 2009](https://doi.org/10.1038/nmeth.1315)). Plate-based protocols such as Smart-seq2 ([Picelli et al. 2013](https://doi.org/10.1038/nmeth.2639)) and CEL-seq ([Hashimshony et al. 2012](https://doi.org/10.1016/j.celrep.2012.08.003)) made the method reproducible, and MARS-seq ([Jaitin et al. 2014](https://doi.org/10.1126/science.1247651)) began to scale it. In parallel, in situ sequencing with padlock probes and rolling circle amplification ([Ke et al. 2013](https://doi.org/10.1038/nmeth.2563)) laid the chemical foundation that Xenium uses today.

**High throughput and the arrival of spatial (2015–2019).** Drop-seq ([Macosko et al. 2015](https://doi.org/10.1016/j.cell.2015.05.002)) and inDrop ([Klein et al. 2015](https://doi.org/10.1016/j.cell.2015.04.044)) put cells into droplets with barcoded beads and raised throughput to thousands of cells per run; 10x Genomics commercialised the approach as Chromium ([Zheng et al. 2017](https://doi.org/10.1038/ncomms14049)). Combinatorial indexing (sci-RNA-seq ([Cao et al. 2017](https://doi.org/10.1126/science.aam8940)), SPLiT-seq ([Rosenberg et al. 2018](https://doi.org/10.1126/science.aam8999))) removed the need for physical isolation altogether. CITE-seq ([Stoeckius et al. 2017](https://doi.org/10.1038/nmeth.4380)) added surface proteins. On the spatial side, MERFISH ([Chen et al. 2015](https://doi.org/10.1126/science.aaa6090)) showed that error-robust barcodes could image hundreds of genes, Ståhl and colleagues captured RNA on a barcoded slide ([Ståhl et al. 2016](https://doi.org/10.1126/science.aaf2403)) (the ancestor of Visium), and Slide-seq ([Rodriques et al. 2019](https://doi.org/10.1126/science.aaw1219)) and seqFISH+ ([Eng et al. 2019](https://doi.org/10.1038/s41586-019-1049-y)) pushed resolution and gene number.

**High resolution and AI (2020–2026).** Nature Methods named spatially resolved transcriptomics its Method of the Year 2020 ([Marx 2021](https://doi.org/10.1038/s41592-020-01033-y)). Stereo-seq ([Chen et al. 2022](https://doi.org/10.1016/j.cell.2022.04.003)), CosMx ([He et al. 2022b](https://doi.org/10.1038/s41587-022-01483-z)) and Xenium ([Janesick et al. 2023](https://doi.org/10.1038/s41467-023-43458-x)) brought subcellular resolution at scale; Visium HD moved the sequencing-based approach to a continuous 2 µm grid ([Oliveira et al. 2025](https://doi.org/10.1038/s41588-025-02193-3)); and between 2025 and 2026 10x added Visium HD 3' (poly(A) capture independent of species), Xenium Protein (RNA and protein in the same cells) and the whole-transcriptome imaging platform Atera ([10x Genomics: Atera](https://www.10xgenomics.com/platforms/atera)). On the analysis side, the field moved from count models and graph clustering to deep generative models and, more recently, foundation models trained on tens of millions of cells.
