---
title: "1. Beginner"
linkTitle: "Beginner"
weight: 1
math: true
---

## 1.1 What multiome adds

| Assay | Second modality per barcode | What it answers |
|---|---|---|
| 10x Multiome | ATAC from the same nucleus | Which regulatory regions are open in a cell state; links enhancers to genes |
| CITE-seq | Surface proteins via barcoded antibodies | Protein markers that RNA misses (CD4 vs CD8 T cells, for example) |
| Perturb-seq ([Replogle et al. 2022](https://doi.org/10.1016/j.cell.2022.05.013)) | CRISPR guide identity | Each cell is an experiment: the effect of knocking down one gene |
| scTCR/BCR-seq | Immune receptor sequence | Clonotype plus cell state (see [immunogenomics](../../immunogenomics/)) |

## 1.2 Pooling samples and the doublet problem

A droplet sometimes captures two cells. On the original 10x Chromium chips the multiplet rate grows roughly linearly with load, about 0.8% per 1,000 recovered cells:

> **Worked example.** Loading for 10,000 recovered cells gives about $10 \times 0.8\% = 8\%$ doublets, 800 barcodes that look like hybrid cell types. Loading for 20,000 cells gives about 16%.

Pooling several donors in one channel and assigning each cell back to its donor lets you load more cells per channel and detect doublets at the same time. Two ways:

- **Cell hashing**: label each sample with a barcoded antibody or lipid before pooling.
- **Genotype demultiplexing**: use the donors' own SNPs in the reads. Demuxlet ([Kang et al. 2018](https://doi.org/10.1038/nbt.4042)) needs donor genotypes; souporcell ([Heaton et al. 2020](https://doi.org/10.1038/s41592-020-0820-1)) and Vireo ([Huang et al. 2019](https://doi.org/10.1186/s13059-019-1865-2)) cluster cells by genotype without them. A cell whose reads carry alleles from two donors is a doublet.

Genotype demultiplexing is the natural entry point for anyone from population genetics: it is a mixture model over genotype likelihoods, applied per cell.

## 1.3 Worked example: why pseudobulk

{{< figure src="images/guide/g4_pseudobulk.png" caption="**Fig. 4.2 | Pseudobulk aggregation makes donors, not cells, the unit of replication.** Counts from all cells of one type in one sample (about 500 cells each) are summed, giving one library per donor and condition (3 donors × 2 conditions = 6 libraries), which are tested with DESeq2 or edgeR under a ~ donor + condition design. Testing 1,500 versus 1,500 cells instead treats cells as independent replicates and makes *P* values far too small. Schematic." >}}

Three donors, two conditions, 500 T cells per sample: 3,000 cells.

*Wrong:* run a test on 1,500 versus 1,500 cells. The test treats cells as independent replicates, but cells from one sample share that donor's genotype, age and handling. Standard errors shrink by about $\sqrt{500}$ and p-values become tiny.

*Right:* sum counts per donor and condition, giving 6 "bulk" libraries, and run DESeq2 or edgeR with donor as the unit of replication (paired design `~ donor + condition`). [Squair et al. 2021](https://doi.org/10.1038/s41467-021-25960-2) showed that methods treating cells as replicates flag hundreds of genes with no true change, and pseudobulk methods do not.

{{< figure src="images/guide/g4_pseudobulk_null.png" caption="**Fig. 4.3 | Treating cells as replicates inflates false positives.** *P*-value distributions for 1,000 simulated genes with no effect of condition but with donor and sample variation. **a**, A Wilcoxon test with cells as replicates (1,500 versus 1,500 cells) calls 69% of genes at *P* < 0.05. **b**, A paired test on pseudobulk counts calls 5%, as expected under the null. Dashed lines, the uniform distribution expected under the null. Data are simulated." >}}

## 1.4 Public datasets to practise on

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| PBMC 3k (10x Genomics) | `pbmc3k_filtered_gene_bc_matrices.tar.gz` on cf.10xgenomics.com | Peripheral blood mononuclear cells (PBMCs) from one healthy donor, hg19 gene annotation: 2,700 cells, 32,738 genes | 7.6 MB | The first Scanpy or Seurat run; seven or eight clear immune clusters |
| PBMC 10k multiome (10x Genomics) | `pbmc_granulocyte_sorted_10k` (Chromium Next GEM Single Cell Multiome ATAC + Gene Expression) | One-nucleus RNA and ATAC from a healthy donor; the filtered matrix has 11,898 cells, 36,601 genes and 143,887 peaks | 192 MB filtered matrix; 2.4 GB ATAC fragment file | Multi-modal QC and integration (Section 3.1) |
| IFN-β PBMCs ([Kang et al. 2018](https://doi.org/10.1038/nbt.4042)) | GEO GSE96583 | Pooled PBMCs from lupus patients and controls, demultiplexed by genotype, with and without interferon-β stimulation (about 15,000 cells in the interferon experiment) | 76 MB raw archive | Pseudobulk testing with donors as replicates (Section 1.3), and batch integration |
| Combinatorial Perturb-seq ([Norman et al. 2019](https://doi.org/10.1126/science.aax4438)) | GEO GSE133344 | CRISPRa screen in K562 cells of single and paired gene activations; 111,445 cell barcodes in the guide-identity table, 290 guide combinations, 8 lanes | 1.1 GB filtered matrix; 10.8 GB raw archive; 2 MB guide-identity table | Guide assignment, double perturbations, additive baselines |
| Genome-scale Perturb-seq ([Replogle et al. 2022](https://doi.org/10.1016/j.cell.2022.05.013)) | figshare.plus 20029387 (DOI 10.25452/figshare.plus.20029387.v1) | K562 and RPE1 CRISPRi screens as single-cell and pseudobulk AnnData files; the K562 essential-gene pseudobulk file has 2,285 perturbation populations and 8,563 genes | 80 MB (K562 essential, pseudobulk); 10.7 GB single-cell version; 65.8 GB genome-wide single-cell version | Knockdown efficiency and perturbation effects without handling millions of cells |
| Mouse ES cell CRISPR knockout screen ([Koike-Yusa et al. 2014](https://doi.org/10.1038/nbt.2800)) | ENA ERP003292 (PRJEB4038); runs ERR376998 and ERR376999 | Pooled genome-wide knockout screen read out by guide counts (no single-cell step): plasmid library against embryonic stem cells | 573 MB for the two runs (10.1 and 10.3 million reads) | MAGeCK from FASTQ to gene ranks (Section 3.6) |
