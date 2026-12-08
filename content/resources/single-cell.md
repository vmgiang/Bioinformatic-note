---
title: "4. Single-cell and multiome"
linkTitle: "4. Single-cell & multiome"
weight: 4
math: true
---

The [single-cell and spatial theory chapter](../../sc-spatial/) covers instruments, count statistics and the analysis from FASTQ to annotated clusters. This chapter adds what it does not: multi-modal assays, pooled designs, statistics at the level of donors, the tool landscape with benchmarks, single-cell QTLs and foundation models.

{{< figure src="images/guide/g4_assays.jpg" caption="**Fig. 4.1 | Three multimodal single-cell assays.** **a**, 10x Multiome reads mRNA and open-chromatin fragments from the same nucleus in one droplet. **b**, CITE-seq reads mRNA together with surface proteins tagged by DNA-barcoded antibodies. **c**, Perturb-seq reads the CRISPR guide RNA of each cell together with its transcriptome, linking the perturbation to its knockdown effect." >}}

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

### 1.4 Public datasets to practise on

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| PBMC 3k (10x Genomics) | `pbmc3k_filtered_gene_bc_matrices.tar.gz` on cf.10xgenomics.com | Peripheral blood mononuclear cells (PBMCs) from one healthy donor, hg19 gene annotation: 2,700 cells, 32,738 genes | 7.6 MB | The first Scanpy or Seurat run; seven or eight clear immune clusters |
| PBMC 10k multiome (10x Genomics) | `pbmc_granulocyte_sorted_10k` (Chromium Next GEM Single Cell Multiome ATAC + Gene Expression) | One-nucleus RNA and ATAC from a healthy donor; the filtered matrix has 11,898 cells, 36,601 genes and 143,887 peaks | 192 MB filtered matrix; 2.4 GB ATAC fragment file | Multi-modal QC and integration (Section 3.1) |
| IFN-β PBMCs ([Kang et al. 2018](https://doi.org/10.1038/nbt.4042)) | GEO GSE96583 | Pooled PBMCs from lupus patients and controls, demultiplexed by genotype, with and without interferon-β stimulation (about 15,000 cells in the interferon experiment) | 76 MB raw archive | Pseudobulk testing with donors as replicates (Section 1.3), and batch integration |
| Combinatorial Perturb-seq ([Norman et al. 2019](https://doi.org/10.1126/science.aax4438)) | GEO GSE133344 | CRISPRa screen in K562 cells of single and paired gene activations; 111,445 cell barcodes in the guide-identity table, 290 guide combinations, 8 lanes | 1.1 GB filtered matrix; 10.8 GB raw archive; 2 MB guide-identity table | Guide assignment, double perturbations, additive baselines |
| Genome-scale Perturb-seq ([Replogle et al. 2022](https://doi.org/10.1016/j.cell.2022.05.013)) | figshare.plus 20029387 (DOI 10.25452/figshare.plus.20029387.v1) | K562 and RPE1 CRISPRi screens as single-cell and pseudobulk AnnData files; the K562 essential-gene pseudobulk file has 2,285 perturbation populations and 8,563 genes | 80 MB (K562 essential, pseudobulk); 10.7 GB single-cell version; 65.8 GB genome-wide single-cell version | Knockdown efficiency and perturbation effects without handling millions of cells |
| Mouse ES cell CRISPR knockout screen ([Koike-Yusa et al. 2014](https://doi.org/10.1038/nbt.2800)) | ENA ERP003292 (PRJEB4038); runs ERR376998 and ERR376999 | Pooled genome-wide knockout screen read out by guide counts (no single-cell step): plasmid library against embryonic stem cells | 573 MB for the two runs (10.1 and 10.3 million reads) | MAGeCK from FASTQ to gene ranks (Section 3.6) |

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

### 2.1 Try it on real data

**Dataset.** The 10x Genomics "3k PBMCs from a healthy donor" matrix, `pbmc3k_filtered_gene_bc_matrices.tar.gz` (7.6 MB; 2,700 cells, 32,738 genes, hg19 annotation). It is small enough to run on a laptop and is the dataset behind the standard Scanpy and Seurat tutorials, so published cluster counts and markers can be compared with yours. The steps below were executed with Scanpy 1.13.0 and AnnData 0.14.0 on Python 3.13 (a shared 2-core container with 7 GB RAM took about 12 minutes including the Wilcoxon marker test; an unloaded 4-core laptop should need a few minutes).

**Step 1. Download.**

```bash
mkdir -p pbmc3k && cd pbmc3k
wget -q https://cf.10xgenomics.com/samples/cell/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz
tar xzf pbmc3k_filtered_gene_bc_matrices.tar.gz     # filtered_gene_bc_matrices/hg19/{matrix.mtx,genes.tsv,barcodes.tsv}
python -m pip install scanpy igraph
```

**Step 2. QC, normalisation, clustering and markers with Scanpy.**

```python
import scanpy as sc
adata = sc.read_10x_mtx("filtered_gene_bc_matrices/hg19", var_names="gene_symbols")
adata.var_names_make_unique()
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)
adata = adata[(adata.obs.n_genes_by_counts < 2500) & (adata.obs.pct_counts_mt < 5)].copy()
adata.layers["counts"] = adata.X.copy()                  # keep raw counts for scVI or pseudobulk
sc.pp.normalize_total(adata, target_sum=1e4); sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=2000, flavor="seurat")
sc.pp.pca(adata, n_comps=30)                             # uses the highly variable genes by default
sc.pp.neighbors(adata, n_neighbors=15, n_pcs=20)
sc.tl.leiden(adata, resolution=0.5, flavor="igraph", n_iterations=2, directed=False)
sc.tl.umap(adata)
sc.tl.rank_genes_groups(adata, "leiden", method="wilcoxon")
adata.write_h5ad("pbmc3k_processed.h5ad")
```

**Step 3. The same chain in Seurat** (not executed here; the function names follow the Seurat PBMC 3k tutorial).

```r
library(Seurat)
counts <- Read10X("filtered_gene_bc_matrices/hg19/")
pbmc <- CreateSeuratObject(counts, min.cells = 3, min.features = 200)
pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")
pbmc <- subset(pbmc, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5)
pbmc <- NormalizeData(pbmc) |> FindVariableFeatures(nfeatures = 2000) |> ScaleData() |> RunPCA()
pbmc <- FindNeighbors(pbmc, dims = 1:10) |> FindClusters(resolution = 0.5) |> RunUMAP(dims = 1:10)
markers <- FindAllMarkers(pbmc, only.pos = TRUE)
```

**Step 4. A multi-modal file.** The 10k multiome matrix holds RNA and ATAC peaks in one `.h5`, distinguished by the `feature_types` column. Reading and splitting it needs several GB of RAM (executed here only as far as printing the shapes; the QC and clustering of this file ran out of memory on the 7 GB test container).

```python
url = "https://cf.10xgenomics.com/samples/cell-arc/2.0.0/pbmc_granulocyte_sorted_10k/pbmc_granulocyte_sorted_10k_filtered_feature_bc_matrix.h5"
# wget -q <url>   (192 MB)
mdata = sc.read_10x_h5("pbmc_granulocyte_sorted_10k_filtered_feature_bc_matrix.h5", gex_only=False)
print(mdata.shape, mdata.var["feature_types"].value_counts().to_dict())
# (11898, 180488) {'Peaks': 143887, 'Gene Expression': 36601}
rna  = mdata[:, mdata.var["feature_types"] == "Gene Expression"].copy()
atac = mdata[:, mdata.var["feature_types"] == "Peaks"].copy()
```

**Step 5. A perturbation file.** The pseudobulk K562 essential-gene screen of [Replogle et al. 2022](https://doi.org/10.1016/j.cell.2022.05.013) is 80 MB and gives the "target gene expression falls" control of Section 3.5 without loading a million cells (executed here).

```python
# wget -O K562_essential_raw_bulk_01.h5ad https://ndownloader.figshare.com/files/35773070
import anndata as ad
a = ad.read_h5ad("K562_essential_raw_bulk_01.h5ad")
print(a.shape)                                            # (2285, 8563): perturbation populations x genes
is_nt = a.obs.index.str.contains("non-targeting")
t = a.obs.loc[~is_nt, "fold_expr"].dropna()
print(is_nt.sum(), len(t), round(t.median(), 3), round((t < 0.5).mean(), 3))
# 109 non-targeting populations, 2134 targeting populations with a value, 0.173, 0.887
```

**Sanity checks.** After Step 2 the object has 2,638 cells and 13,714 genes (the same numbers as the Seurat tutorial, because the filters are the same), from 2,700 cells and 32,738 genes at the start. Before filtering the median cell has 817 genes, 2,197 UMIs and 2.0% mitochondrial reads. With the settings above the Leiden step gave seven clusters of 365, 1,084, 345, 524, 149, 159 and 12 cells; counts shift slightly between Scanpy and igraph versions, so expect seven or eight clusters rather than these exact sizes. The top Wilcoxon markers should identify the cell types: CCL5, NKG7 and IL32 (cytotoxic T cells); LDHB and RPS12 (naive and memory CD4 T cells); CD74, CD79A and HLA-DRA (B cells); LYZ, S100A9 and CST3 (CD14 monocytes); LST1, FCER1G and FCGR3A (FCGR3A-positive monocytes); NKG7, GNLY and GZMB (natural killer cells); and a 12-cell cluster of platelets (GNG11, SDPR). If the cluster count is far from this, check that `adata.X` was log-normalised before `highly_variable_genes` and that mitochondrial genes were found (`adata.var["mt"].sum()` is 13 in this annotation).

## 3. Advanced

### 3.1 Multi-modal integration

- **Weighted nearest neighbours** (Seurat) learns, per cell, how much to trust RNA versus ATAC or protein.
- **MultiVI / totalVI** (scvi-tools) model both modalities jointly and handle cells with only one.
- **MOFA+** finds factors shared across modalities and factors specific to one.

A minimal scVI integration of two PBMC datasets from different chemistries, using the calls of the scvi-tools harmonisation tutorial (scvi-tools needs raw counts in a layer and a batch column; not executed here, the container had no GPU stack installed).

```python
import anndata as ad, scanpy as sc, scvi
a1 = sc.read_10x_mtx("filtered_gene_bc_matrices/hg19", var_names="gene_symbols"); a1.var_names_make_unique()                # PBMC 3k
a2 = sc.read_10x_h5("pbmc_10k_v3_filtered_feature_bc_matrix.h5"); a2.var_names_make_unique()         # PBMC 10k v3
adata = ad.concat([a1, a2], label="batch", keys=["pbmc3k", "pbmc10k_v3"], join="inner")             # shared gene symbols
adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata); sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key="batch", subset=True, flavor="seurat")
scvi.model.SCVI.setup_anndata(adata, layer="counts", batch_key="batch")
model = scvi.model.SCVI(adata, n_layers=2, n_latent=30, gene_likelihood="nb")
model.train()
adata.obsm["X_scVI"] = model.get_latent_representation()
sc.pp.neighbors(adata, use_rep="X_scVI"); sc.tl.umap(adata)
```

The 10k v3 file is `https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_10k_v3/pbmc_10k_v3_filtered_feature_bc_matrix.h5` (37.5 MB). Check the result by colouring the UMAP by `batch` (the two should overlap within each cell type) and by a marker such as `CD3E` or `MS4A1` (the cell types should still be separate); both checks are needed, as Fig. 4.4 warns. With labels in `adata.obs["cell_type"]` and a placeholder category `"Unknown"` for unlabeled cells, `scvi.model.SCANVI.from_scvi_model(model, adata=adata, labels_key="cell_type", unlabeled_category="Unknown")` followed by `.train(max_epochs=20, n_samples_per_label=100)` gives the label-aware version.

### 3.2 Single-cell eQTLs

OneK1K ([Yazar et al. 2022](https://doi.org/10.1126/science.abf3041)) profiled peripheral blood cells from 982 donors and mapped eQTLs in 14 immune cell types; many were specific to one cell type and invisible in bulk blood. The design is pooled: 1.27 million cells from many donors per lane, demultiplexed by genotype. Analysis is pseudobulk per donor and cell type, then a standard eQTL model. Colocalise a GWAS locus with the eQTL in the right cell type, not with a bulk-tissue average.

Pseudobulk aggregation is one call in Scanpy, followed by the donor-aware model from Section 1.3 in DESeq2. The aggregation call and the DESeq2 model were executed on PBMC 3k with random donor and condition labels (a null, so the test found 0 genes at an adjusted *P* below 0.05, as it should); replace the labels by the real sample columns of a multi-donor dataset such as GSE96583.

```python
import scanpy as sc
# adata.layers["counts"] holds raw counts; adata.obs has "donor", "condition" and "cell_type"
sub = adata[adata.obs["cell_type"] == "CD4 T"]
pb = sc.get.aggregate(sub, by=["donor", "condition"], func="sum", layer="counts")
pb.to_df(layer="sum").T.to_csv("pb_counts.csv")        # genes x pseudobulk samples
pb.obs.to_csv("pb_coldata.csv")                        # donor, condition, n_obs_aggregated
```

```r
library(DESeq2)
cts <- read.csv("pb_counts.csv", row.names = 1); cd <- read.csv("pb_coldata.csv", row.names = 1)
cd$donor <- factor(cd$donor); cd$condition <- relevel(factor(cd$condition), ref = "ctrl")
dds <- DESeqDataSetFromMatrix(round(as.matrix(cts)), colData = cd, design = ~ donor + condition)
dds <- dds[rowSums(counts(dds) >= 10) >= 3, ]
dds <- DESeq(dds)
results(dds, contrast = c("condition", "stim", "ctrl"))
```

### 3.3 Scale

Atlases now exceed tens of millions of cells. Use the CZ CELLxGENE Census for public data and on-disk (backed) AnnData or TileDB formats, so that analyses do not need the whole matrix in memory.

### 3.4 Population single-cell eQTL designs and power

**Design in one paragraph.** A single-cell eQTL study (sc-eQTL) is a bulk cis-eQTL study run separately inside each cell type, with donors as the unit. Early proofs of concept ([van der Wijst et al. 2018](https://doi.org/10.1038/s41588-018-0089-9)) were followed by larger blood cohorts: OneK1K above, the 1M-scBloodNL study ([Oelen et al. 2022](https://doi.org/10.1038/s41467-022-30893-5)), which included stimulated conditions, and a lupus case-control cohort ([Perez et al. 2022](https://doi.org/10.1126/science.abf1970)). The practical recipe is:

1. **Pool by genotype.** Mix 8 to 16 donors per 10x lane (more with superloading), sequence, then assign each cell to a donor with demuxlet, souporcell or Vireo (section 1.2). Spread cases and controls, sexes and ages across lanes so that lane (batch) is not confounded with phenotype.
2. **Annotate cells and drop doublets** (including cross-donor doublets flagged by the demultiplexer), then label cell types with a reference-based method so that labels are consistent across lanes.
3. **Aggregate to pseudobulk** per donor and cell type (sum, or mean of log-normalised counts), keep donor-cell-type pairs with a minimum number of cells (a threshold of about 5 to 10 cells is common but should be checked against your data), and normalise (TMM or similar) and log-transform.
4. **Regress out nuisance covariates**: genotype PCs (ancestry), expression PCs or PEER factors, sex, age, lane, and the number of cells contributing to each pseudobulk sample.
5. **Test** each SNP-gene pair within 1 Mb of the transcription start site with a linear model (tensorQTL, MatrixEQTL), correct for the number of genes and SNPs tested (permutation-based per-gene FDR), and then fine-map and colocalise with GWAS per cell type.

**Why power is different from bulk.** The effective sample size is the number of donors, but the *noise* of each donor's pseudobulk value depends on how many cells of that type were captured. For a rare type with few cells, technical variance (dominated by Poisson sampling of low counts) inflates the residual variance and weakens the regression. Two levers exist: more donors, or more cells per donor. They do not trade off equally.

> **Worked example: donors versus cells.** Assume a variant with minor allele frequency $p = 0.2$ and an effect of $\beta = 0.1$ log-expression units per allele. Genotype variance is $2p(1-p) = 0.32$, so the variance explained by genotype is $0.32 \times 0.1^2 = 0.0032$. Suppose the residual between-donor variance is $\sigma_b^2 = 0.25$ and the technical variance of one cell is $\sigma_c^2 = 4$, so a pseudobulk of $m$ cells adds $4/m$.
>
> - $m = 100$ cells: technical variance $4/100 = 0.04$; observed $R^2 = 0.0032 / (0.0032 + 0.25 + 0.04) = 0.0109$.
> - $m = 1000$ cells: technical variance $0.004$; $R^2 = 0.0124$.
> - $m = \infty$ (no technical noise): $R^2 = 0.0126$.
>
> For $n$ donors the F-test has non-centrality $\lambda = n R^2 / (1 - R^2)$. At a significance level of $\alpha = 10^{-5}$ (a stand-in for a multiple-testing-adjusted threshold), the power is:
>
> | Cells per pseudobulk | $n = 200$ | $n = 982$ | $n = 3000$ |
> |---|---|---|---|
> | 20 | 0.001 | 0.037 | 0.577 |
> | 100 | 0.002 | 0.127 | 0.908 |
> | 1000 | 0.002 | 0.179 | 0.957 |
> | unlimited | 0.002 | 0.187 | 0.962 |
>
> Going from 100 to 1,000 cells per donor at $n = 982$ raises the power from 0.127 to 0.179. Going from 982 to 3,000 donors at 100 cells raises it to 0.908. Once cells per pseudobulk exceed the point where technical variance is small compared with $\sigma_b^2 = 0.25$, extra cells give diminishing returns; donors keep paying. The numbers are illustrative (real genes differ widely in $\sigma_b^2$ and $\sigma_c^2$), but the pattern is why sc-eQTL cohorts prioritise donor number and why rare cell types need pooled or meta-analysed cohorts.

**Other design points.** (i) Use a mixed model or a donor-level covariate when a donor contributes several samples (conditions, time points); (ii) dynamic or response eQTLs need the stimulus condition as an interaction term, which costs power; (iii) ancestry matters: eQTL effect sizes and allele frequencies differ across populations (see the cell-type-specific eQTLs in fibroblasts and reprogrammed iPSCs of [Neavin et al. 2021](https://doi.org/10.1186/s13059-021-02293-3)), so reference panels and cohorts from underrepresented populations (including Vietnamese and other Southeast Asian cohorts) are needed before cell-type eQTL colocalisation can be used outside European-ancestry data; (iv) at single-cell level, allele-specific expression can be tested within donors, which sidesteps between-donor confounding but requires heterozygous donors and phased data.

### 3.5 Perturb-seq and single-cell CRISPR screens

**Idea.** In Perturb-seq ([Dixit et al. 2016](https://doi.org/10.1016/j.cell.2016.11.038); [Adamson et al. 2016](https://doi.org/10.1016/j.cell.2016.11.048)) a pool of cells receives a library of guide RNAs (gRNAs), each cell takes up a few guides, and the guide identity is read out together with the transcriptome. Direct guide capture ([Replogle et al. 2020](https://doi.org/10.1038/s41587-020-0470-y)) makes the guide itself a sequenced feature rather than inferring it from a barcode. The unit of observation is the cell, but the unit of inference is the *perturbation*, and the genome-scale Perturb-seq of [Replogle et al. 2022](https://doi.org/10.1016/j.cell.2022.05.013) shows how far the design scales. Fig. 4.5 sets this design beside a pooled screen that is read out by guide counts alone (Section 3.6).

{{< figure src="images/guide/g4_screens.png" caption="**Fig. 4.5 | Pooled CRISPR screens with a bulk or a single-cell readout.** A pooled guide library (4–10 guides per gene plus non-targeting controls) is delivered by lentivirus at low multiplicity of infection. **a**, Bulk readout: cells are selected (growth, drug or sorting), guides are amplified and counted before and after selection, and MAGeCK ranks genes whose guides are depleted or enriched. **b**, Single-cell readout (Perturb-seq): each cell's transcriptome and guide are captured together, guides are assigned to cells, cells that escaped the edit are removed (Mixscape), and perturbed cells are compared with non-targeting controls by calibrated differential expression or energy distance. Schematic." >}}

**Multiplicity of infection (MOI).** Lentiviral delivery is roughly Poisson: if the mean number of guides per cell is $\lambda$, then $P(k) = e^{-\lambda} \lambda^k / k!$. A low MOI (about 0.3 to 1) gives mostly one guide per cell and a simple analysis; a high MOI (5 or more) puts many guides in each cell, which saves cells per perturbation but needs a model that separates the guides' effects ([Hill et al. 2018](https://doi.org/10.1038/nmeth.4604) discuss the design trade-offs).

> **Worked example: MOI.** At $\lambda = 0.3$: $P(0) = e^{-0.3} = 0.741$, $P(1) = 0.3 \times 0.741 = 0.222$, $P(\ge 2) = 1 - 0.741 - 0.222 = 0.037$. Of the cells that carry any guide ($1 - 0.741 = 0.259$), a fraction $0.222 / 0.259 = 0.857$ have exactly one and $0.037 / 0.259 = 0.143$ have two or more. At $\lambda = 1$: $P(0) = 0.368$, $P(1) = 0.368$, $P(\ge 2) = 0.264$; of infected cells 58.2% have one guide and 41.8% have several. Low MOI wastes cells (74% carry no guide at $\lambda = 0.3$) but gives clean single-guide cells.

**Guide assignment.** Each cell has a vector of guide UMI counts. Ambient guide RNA from lysed cells means that a non-targeted cell shows low non-zero counts. Three common ways to call "this cell has guide $g$":

1. *Fixed threshold*, for example at least 5 UMIs, optionally also at least a fraction of the cell's total guide UMIs. Simple, but the right threshold varies with sequencing depth and library.
2. *Per-guide mixture model*: fit a two-component model, background (low counts) and signal (high counts), to the counts of guide $g$ across all cells, and assign a cell to the signal component when its posterior probability is high (for example above 0.9).
3. *Cell-level checks*: remove cells assigned to several guides (when MOI is low), and remove cells whose guide counts are inconsistent between guides of one gene.

> **Worked example: two-component Poisson mixture.** For one guide, suppose the fitted model is background mean $\lambda_0 = 1.5$ UMIs, signal mean $\lambda_1 = 12$ UMIs, and a prior of $\pi = 0.3$ that a cell carries the guide. A cell shows $c = 6$ UMIs.
>
> - Signal: $0.3 \times \text{Pois}(6; 12) = 0.3 \times e^{-12} 12^6 / 6! = 0.3 \times 0.02548 = 0.007644$.
> - Background: $0.7 \times \text{Pois}(6; 1.5) = 0.7 \times 0.003530 = 0.002471$.
> - Posterior: $0.007644 / (0.007644 + 0.002471) = 0.756$.
>
> The same model gives posteriors of 0.0008 for 2 UMIs, 0.046 for 4, 0.279 for 5, 0.756 for 6, 0.995 for 8 and 0.9994 for 9. With a 0.9 cut-off the call switches between 6 and 7 UMIs; a hard threshold of 5 would call the 5-UMI cell (posterior 0.279) a carrier and contaminate the perturbed group. In practice, use negative binomial components when counts are over-dispersed and fit them on the guide's own count distribution.

The posterior of the worked example, and an EM fit of the same two-component Poisson mixture to simulated guide counts, in Python (executed here with NumPy and SciPy).

```python
import numpy as np
from scipy.stats import poisson

def guide_posterior(c, lam0=1.5, lam1=12.0, pi=0.3):
    s = pi * poisson.pmf(c, lam1); b = (1 - pi) * poisson.pmf(c, lam0)
    return s / (s + b)
print({c: round(float(guide_posterior(c)), 4) for c in [2, 4, 5, 6, 7, 8, 9]})
# {2: 0.0008, 4: 0.0461, 5: 0.2789, 6: 0.7557, 7: 0.9612, 8: 0.995, 9: 0.9994}

rng = np.random.default_rng(1)                                  # simulate 5000 cells, 30% carrying the guide
carrier = rng.random(5000) < 0.3
x = np.where(carrier, rng.poisson(12, 5000), rng.poisson(1.5, 5000))
pi, l0, l1 = 0.5, 0.5, 5.0                                      # EM: E step, then M step
for _ in range(200):
    r = pi * poisson.pmf(x, l1) / (pi * poisson.pmf(x, l1) + (1 - pi) * poisson.pmf(x, l0))
    pi, l1, l0 = r.mean(), (r * x).sum() / r.sum(), ((1 - r) * x).sum() / (1 - r).sum()
print(round(pi, 3), round(l0, 2), round(l1, 2))                 # 0.304 1.52 12.0
print(int((r > 0.9).sum()), int(carrier.sum()), int(((r > 0.9) & ~carrier).sum()))   # 1453 called, 1519 true, 5 false
```

At a posterior cut-off of 0.9 the fit recovers the simulated parameters and calls 1,453 of the 1,519 true carriers with 5 false calls: the cut-off trades a few missed carriers for clean perturbed groups.

**Escaping cells and Mixscape.** Even with a correct guide call, not every cell shows a phenotype: the edit may be in-frame, the target may be expressed at a low level, or the protein may persist. Averaging such "escapers" with true knockouts dilutes the signal. Mixscape ([Papalexi et al. 2021](https://doi.org/10.1038/s41588-021-00778-2)) computes a perturbation signature per cell (the difference from its nearest non-targeting neighbours), fits a mixture of "perturbed" and "non-perturbed" to the signature scores, and labels each guide-carrying cell as knockout (KO) or non-perturbed (NP). Differential expression and downstream analyses are then run on KO cells only. Check that the non-targeting guides themselves are not assigned a KO fraction, and that the KO fraction rises with the expected knockdown strength.

**Testing the effect.** Four common approaches:

- *Differential expression* of each gene between cells with the guide and the controls. This is simple but cells are not independent replicates: in low-MOI screens, [Barry et al. 2024](https://doi.org/10.1186/s13059-024-03254-2) showed that standard methods produce excess false positives and proposed a resampling method (SCEPTRE) that improves calibration. Always inspect the P-value distribution of non-targeting guides: it should be near uniform.
- *Energy distance (E-distance)* tests whether the whole expression distribution of the perturbed cells differs from controls ([Peidli et al. 2024](https://doi.org/10.1038/s41592-023-02144-y) use it in scPerturb). For samples $X$ and $Y$: $D(X, Y) = 2 E\lVert X - Y \rVert - E\lVert X - X' \rVert - E\lVert Y - Y' \rVert$, where $X'$ and $Y'$ are independent copies. It is zero only if the distributions are equal, and significance is assessed by permuting labels.
- *Linear models of perturbation effects*: model expression as $y = \mu + \sum_p \beta_p z_p + \varepsilon$ with $z_p$ the indicator of perturbation $p$ (including interactions for combinations). They are the baseline against which every deep model should be judged (section 4.1).
- *Deep generative models* (CPA, [Lotfollahi et al. 2023](https://doi.org/10.15252/msb.202211517); GEARS, [Roohani et al. 2024](https://doi.org/10.1038/s41587-023-01905-6)) that extrapolate to unseen combinations. The double-perturbation dataset of [Norman et al. 2019](https://doi.org/10.1126/science.aax4438) is the standard test.

> **Worked example: energy distance in one dimension.** Let $X = \{1, 2, 3\}$ (control expression) and $Y = \{3, 4, 5\}$ (perturbed). The 9 cross pairs have absolute differences $\{2,3,4,1,2,3,0,1,2\}$, sum 18, so $E\lVert X - Y \rVert = 18/9 = 2$. Within $X$, the 9 pairs (including self-pairs) have differences $\{0,1,2,1,0,1,2,1,0\}$, sum 8, so $E\lVert X - X' \rVert = 8/9 = 0.889$; the same holds for $Y$. Then $D = 2 \times 2 - 0.889 - 0.889 = 2.222$. A permutation test shuffles the six labels and recomputes $D$; if only a small fraction of shuffles reach 2.222, the perturbation changed the distribution.

Energy distance with a permutation test takes a few lines of SciPy (executed here; the one-dimensional example above returns 2.222).

```python
import numpy as np
from scipy.spatial.distance import cdist

def edist(X, Y):                                      # D(X, Y) = 2E|X-Y| - E|X-X'| - E|Y-Y'|
    return 2 * cdist(X, Y).mean() - cdist(X, X).mean() - cdist(Y, Y).mean()

def edist_test(X, Y, n_perm=999, seed=0):             # X, Y: cells x PCs (perturbed, control)
    rng = np.random.default_rng(seed); Z = np.vstack([X, Y]); n = len(X)
    obs = edist(X, Y)
    null = [edist(Z[p[:n]], Z[p[n:]]) for p in (rng.permutation(len(Z)) for _ in range(n_perm))]
    return obs, (1 + sum(v >= obs for v in null)) / (n_perm + 1)

print(round(edist(np.array([[1.], [2.], [3.]]), np.array([[3.], [4.], [5.]])), 3))   # 2.222
```

**Pitfalls.** Guide-level variation (a weak guide gives a weak knockdown) is invisible if you pool guides blindly; check at least two guides per gene. Confounding by lane, cell-cycle state, and the number of guide UMIs per cell inflates false positives. For CRISPRi screens, verify that the target gene's own expression falls, which is the built-in positive control.

### 3.6 Pooled CRISPR screens with a bulk readout (MAGeCK)

Pooled screens without single-cell readout use guide *abundance* as the phenotype. A library with about 4 to 10 guides per gene is delivered at low MOI, cells are grown (or sorted, or drug-treated), and guide counts are read by sequencing before and after selection. Genes whose guides drop out are essential in that condition; genes whose guides rise are growth-suppressing.

**MAGeCK** ([Li et al. 2014](https://doi.org/10.1186/s13059-014-0554-4); the quality-control extension MAGeCK-VISPR, [Li et al. 2015](https://doi.org/10.1186/s13059-015-0843-6); downstream integration with [MAGeCKFlute, Wang et al. 2019](https://doi.org/10.1038/s41596-018-0113-7)) works in three steps:

1. **Count and normalise**: map reads to guides, normalise library size (median normalisation by default), and compute a guide-level log-fold change (LFC) of treatment against control.
2. **Guide-level model**: the read counts of each guide are modelled by a negative binomial whose variance is estimated from the data (the mean-variance relationship is shared across guides), giving a P-value per guide.
3. **Gene-level aggregation**: *RRA* (robust rank aggregation) ranks all guides by their P-values, asks whether the guides of a gene are ranked higher than expected under a uniform null, and returns the best-scoring prefix; *MLE* fits a maximum-likelihood model with a design matrix, and gives a $\beta$ score per gene per condition. Use RRA for a simple treatment-versus-control comparison and MLE for multiple conditions, time courses or covariates.

> **Worked example: LFC and RRA for one gene.** Library sizes: 1,200,000 reads (day 0) and 900,000 reads (day 14). Four guides of one gene (raw counts day 0 / day 14): 420/60, 510/410, 380/35, 95/90. Normalise to counts per million: $420/1.2 = 350.0$ and $60/0.9 = 66.7$ for guide 1; guide 2: 425.0 and 455.6; guide 3: 316.7 and 38.9; guide 4: 79.2 and 100.0. With a pseudocount of 1, $\mathrm{LFC}_1 = \log_2 \frac{66.7 + 1}{350.0 + 1} = -2.375$; the others are $+0.100$, $-2.993$ and $+0.333$.
>
> Now rank all 1,000 guides in the library by P-value (depleted first) and suppose these four guides sit at ranks 12, 40, 95 and 610, i.e. normalised ranks $u = 0.012, 0.040, 0.095, 0.610$. For the $k$-th smallest of $n = 4$ uniform values, the probability of being at most $u_{(k)}$ is the beta CDF $\rho_k = I_{u_{(k)}}(k, n - k + 1)$. This gives $\rho_1 = 0.0471$, $\rho_2 = 0.0091$, $\rho_3 = 0.0032$ and $\rho_4 = 0.1385$. The RRA score is the minimum, $0.0032$, from the top three guides. MAGeCK then compares this score against a permutation null to give the reported P-value and FDR. Note that one outlier guide (guide 2) did not spoil the gene call: this is why RRA is robust to a few ineffective guides.

**Library quality control.** Before testing, check:

- **Zero-count guides**: the fraction of guides with no reads in the *control* sample. A few percent is typical; much more means poor library representation or low coverage.
- **Gini index** of the guide count distribution: $G = \frac{2 \sum_i i\, x_{(i)}}{n \sum_i x_{(i)}} - \frac{n + 1}{n}$ for counts sorted ascending. $G = 0$ means every guide has equal counts and $G \to 1$ means a few guides dominate. For counts $\{0, 0, 10, 20, 30, 40, 50, 100, 250, 500\}$ the Gini index is 0.68 and 20% of guides are zero; a library of ten guides with 100 reads each has $G = 0$. A high Gini in the plasmid or day-0 sample warns of skewed representation; in the late sample it can reflect genuine selection or a bottleneck.
- **Coverage**: aim for several hundred cells per guide at transduction and at every passage, otherwise random loss ("genetic drift") mimics dropout.
- **Positive and negative controls**: core-essential genes should deplete and non-targeting guides should not; the area under the ROC curve of essential versus non-essential genes is a standard quality metric. For CRISPR-Cas9, copy-number-amplified regions deplete guides through multiple cuts, so correct for copy number in cancer lines.

A complete MAGeCK run from FASTQ on public data (executed here with MAGeCK 0.5.9.5 on Python 3.13). The data are the mouse embryonic stem cell knockout screen of [Koike-Yusa et al. 2014](https://doi.org/10.1038/nbt.2800), ENA study ERP003292: ERR376998 is the plasmid library (10.1 million reads) and ERR376999 the cells after selection (10.3 million reads), 573 MB of FASTQ in total. The library file `yusa_library.csv` (87,437 guides) comes from the MAGeCK library collection (`yusa_library.csv.zip`, https://sourceforge.net/projects/mageck/files/libraries/).

```bash
wget -q https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR376/ERR376998/ERR376998.fastq.gz \
        https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR376/ERR376999/ERR376999.fastq.gz
gunzip ERR376998.fastq.gz ERR376999.fastq.gz
unzip yusa_library.csv.zip
mageck count -l yusa_library.csv -n escneg --sample-label "plasmid,ESC1" \
    --fastq ERR376998.fastq ERR376999.fastq           # guide counts: escneg.count.txt, escneg.countsummary.txt
mageck test -k escneg.count.txt -t ESC1 -c plasmid -n esccp   # RRA: esccp.gene_summary.txt, esccp.sgrna_summary.txt
head -6 esccp.gene_summary.txt | cut -f1,2,5,6,7,8      # id, guides, neg|fdr, neg|rank, neg|goodsgrna, neg|lfc
sort -t$'\t' -k12,12n esccp.gene_summary.txt | head -3 | cut -f1,11,12   # most positively selected (pos|fdr, pos|rank)
```

Library quality control (`escneg.countsummary.txt`) gave 85.4% of plasmid reads and 82.3% of cell reads mapped to the 87,437 guides, zero-count guides of 210 (plasmid) and 4,590 (cells), and Gini indices of 0.117 and 0.201. The Gini index rises after selection, as expected when depleted guides drop out. The test, which took about 2 minutes on the shared test container, called 212 of 19,148 genes as negatively selected at an FDR below 0.05. The top five by rank were GTF2B, RPS5, KIF18B, RPL19 and PSMD3 (neg|fdr 0.00035), core transcription, ribosome and mitosis genes that should be essential in any proliferating cell, which is the positive control. In the positive direction two genes passed FDR 0.05, ZFP945 and TRP53 (the mouse p53 gene; losing it favours growth), each with pos|fdr 0.037. The `count` step, including decompression, took about 10 minutes on the same container; the column order of columns in `gene_summary.txt` differs between MAGeCK versions, so select columns by header name in scripts.

### 3.7 Long-read single-cell and lineage tracing

**Isoforms per cell.** Standard 10x data capture only 3' (or 5') ends, so isoform usage is invisible. Long-read single-cell protocols sequence the full-length cDNA after barcoding: ScISOr-Seq ([Gupta et al. 2018](https://doi.org/10.1038/nbt.4259)) used PacBio on cerebellar cells, and Nanopore-based protocols with short-read barcode assistance ([Lebrigand et al. 2020](https://doi.org/10.1038/s41467-020-17800-6)) raised throughput. The workflow is to attach the cell barcode and UMI from the long read (or from a matched short-read library), collapse reads to isoforms, and then count isoforms per cell type. The analysis questions are cell-type-specific splicing, alternative promoters and polyadenylation, and allele-specific isoforms. Limits: throughput is lower than short reads (so cell types with few cells have sparse isoform counts), error rates matter when assigning barcodes, and full-length coverage depends on cDNA integrity.

**Lineage tracing.** Lineage tracing reconstructs which cells descend from which. Two heritable marks are in routine use:

- *CRISPR scars* (GESTALT, [McKenna et al. 2016](https://doi.org/10.1126/science.aaf7907); scGESTALT, which reads the scars with the transcriptome, [Raj et al. 2018](https://doi.org/10.1038/nbt.4103)): a Cas9 target array accumulates random insertions and deletions during development, and cells sharing scars share ancestry. Limits: a scar is lost if the whole array is deleted, and scars can recur by chance (homoplasy).
- *Mitochondrial DNA (mtDNA) variants* ([Ludwig et al. 2019](https://doi.org/10.1016/j.cell.2019.01.022)): natural somatic mtDNA mutations that are readable in scRNA-seq or scATAC-seq data and work in humans without engineering. Heteroplasmy (a mixture of mutant and wild-type mtDNA in one cell) and the low number of informative variants limit resolution. [Weng et al. 2024](https://doi.org/10.1038/s41586-024-07066-z) combined mtDNA variants with single-cell data to follow human haematopoiesis.

From a population-genomics view the mtDNA approach is a clone-calling problem on variant allele fractions, the same logic as somatic variant calling with low-fraction alleles: set a minimum coverage per cell, require the variant to be present at a consistent fraction within a clone, and filter variants that also occur at low level in unrelated cells (sequencing error or contamination).

### 3.8 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Pseudobulk negative-binomial GLM | Counts per donor and cell type are NB with a mean-variance trend; donors are independent | DE between conditions; sc-eQTL aggregation | DESeq2, edgeR, limma-voom | Needs enough cells per donor and enough donors; discards within-donor cell variation |
| Mixed models on pseudobulk or cells | Donor effects are random and normally distributed | Repeated measures, many donors, within-donor variance | dreamlet ([Hoffman et al. 2026](https://doi.org/10.1038/s41467-026-75680-8)), NEBULA ([He et al. 2021](https://doi.org/10.1038/s42003-021-02146-6)), muscat ([Crowell et al. 2020](https://doi.org/10.1038/s41467-020-19894-4)) | Slower; convergence issues for low-count genes; cell-level models are still sensitive to misspecification |
| Variational autoencoders (scVI family) | Counts follow ZINB/NB given a low-dimensional latent variable; batch is a covariate | Integration, denoising, probabilistic DE, reference mapping | scvi-tools | Latent space is not interpretable by default; over-correction erases real variation; DE needs care about replicates |
| Mixture models for guide calling | Guide counts are a mixture of ambient background and signal | Perturb-seq guide assignment, genotype demultiplexing | Cell Ranger CRISPR, Mixscape, demuxlet, Vireo | Wrong component distributions give wrong calls; assumes homogeneous guide efficiency |
| Energy distance and permutation tests | Distributions can be compared without parametric form | Detecting any shift in perturbed cells; perturbation clustering | scPerturb, pertpy | Gives no direction or gene-level effect; needs enough cells; sensitive to batch |
| Linear perturbation models | Effects are additive (or low-order interactions) on a suitable scale | Baselines and interpretable effects for single and double perturbations | lm, glmGamPoi, scGen-style shifts | Cannot capture strong non-additive epistasis; the baseline to beat |
| Rank-aggregation and NB models for pooled screens | Guides of one gene are exchangeable; NB counts | Gene-level hits in bulk CRISPR screens | MAGeCK (RRA, MLE), BAGEL2 | Depends on guide quality and coverage; copy-number and off-target biases |
| Transformers (foundation models) | Large pre-training transfers to new data | Zero-shot embedding, annotation, perturbation prediction | scGPT, Geneformer, scFoundation | Do not consistently beat simple baselines (section 4.1); expensive; hard to interpret |

**Which to choose.** Start from the question and the replicate. If the claim is about *donors or conditions*, aggregate to pseudobulk and use an NB GLM; move to a mixed model when donors contribute repeated measures or when you need to model many donors cheaply. Use a VAE when the aim is integration or a shared latent space, not for final P-values without a replicate-aware step. For screens, a mixture model for assignment, a robust test for effects, and a linear model as the baseline cover most needs. Reach for a transformer only when you have shown that it beats a PCA-plus-linear or HVG-plus-scVI baseline on your own task.

## 4. Future directions (2024–2026)

**Foundation models.** scGPT ([Cui et al. 2024](https://doi.org/10.1038/s41592-024-02201-0)) and Geneformer ([Theodoris et al. 2023](https://doi.org/10.1038/s41586-023-06139-9)) are transformers pre-trained on millions of cells. Peer-reviewed evaluations are sobering:

- [Kedzierska et al. 2025](https://doi.org/10.1186/s13059-025-03574-x) found that zero-shot embeddings often did worse than highly variable genes or scVI for clustering and batch integration.
- [Ahlmann-Eltze, Huber and Anders 2025](https://doi.org/10.1038/s41592-025-02772-6) found that none of the five foundation models and two other deep-learning models they tested beat simple linear or additive baselines at predicting the effect of genetic perturbations.

A reasonable position: use foundation models as embedding and annotation tools, and require any perturbation-prediction claim to beat a linear baseline. Large Perturb-seq atlases and open "virtual cell" benchmarks are where this is being tested.

Other directions: single-cell long-read isoforms, joint spatial and single-cell atlases, and population-scale single-cell cohorts for cell-type QTLs in diverse ancestries.

### 4.1 Research directions

**Always compare to a simple baseline: the foundation-model lesson.** Two peer-reviewed evaluations give the same message from different angles.

- *Embeddings.* [Kedzierska et al. 2025](https://doi.org/10.1186/s13059-025-03574-x) ("Zero-shot evaluation reveals limitations of single-cell foundation models", Genome Biology) tested Geneformer and scGPT without any fine-tuning, which is the setting that matters in discovery work where labels are unknown. They compared cell-type clustering and batch integration against HVG selection, scVI and Harmony, and reported that in some cases the foundation models were outperformed by these simpler methods; they were not consistently better.
- *Perturbation prediction.* [Ahlmann-Eltze, Huber and Anders 2025](https://doi.org/10.1038/s41592-025-02772-6) (Nature Methods) compared five foundation models and two other deep-learning models against deliberately simple baselines for predicting transcriptome changes after single or double perturbations; none outperformed the baselines. In their setting the baselines were an additive model (the double-perturbation effect equals the sum of the two single effects) and a mean of the training perturbations. [Csendes et al. 2025](https://doi.org/10.1186/s12864-025-11600-2) reached a similar conclusion for scGPT and scFoundation: even taking the mean of training examples was competitive, and the benchmark datasets have low perturbation-specific variance, so they cannot easily separate good from bad models.

*The lesson, as a checklist:* (1) before trusting a model, run the cheapest method that could answer the question (HVG + PCA, scVI, Harmony, an additive or mean predictor); (2) evaluate on a held-out perturbation, donor or study, not on random cells; (3) report the baseline next to the model in the same table; (4) check whether the dataset has enough signal for a metric to distinguish models at all. This is the same discipline as comparing a deep imputation method with a standard reference-panel imputer, or a new polygenic score with a simple clumping-and-thresholding score.

**Other research directions.** Larger and more diverse Perturb-seq atlases and open benchmarks; combined perturbation and lineage readouts (barcoded edits that record both); full-length isoform atlases per cell type; sc-eQTL cohorts across ancestries, including Southeast Asian populations, where cell-type-specific regulation of GWAS loci is largely unmeasured; joint use of sc-eQTLs and pooled screens to test candidate causal genes at GWAS loci.

### 4.2 Applications

- **Translating GWAS loci.** A cell-type sc-eQTL colocalised with a GWAS signal nominates the cell type and gene; a CRISPRi/CRISPRa screen or a Perturb-seq of the candidate enhancers ([Gasperini et al. 2019](https://doi.org/10.1016/j.cell.2018.11.029) mapped enhancer-gene links at scale) then tests it directly.
- **Immune-disease genetics.** The lupus cohort of [Perez et al. 2022](https://doi.org/10.1126/science.abf1970) combined single-cell data with genotypes to link disease associations to cell types, a template for clinical immunology cohorts.
- **Target discovery.** Genome-wide screens (bulk MAGeCK-style or Perturb-seq) identify dependencies and resistance mechanisms in cancer, and Perturb-seq shows which transcriptional programmes a hit controls.
- **Asia and Vietnam.** No Vietnam-specific single-cell eQTL or Perturb-seq study could be verified; no such published dataset was confirmed. This is a gap that population-genomics groups with local cohorts could fill, and it should be tested as an open question, not claimed.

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

<details>
<summary>4. A Perturb-seq screen uses mean MOI λ = 1. What fraction of cells carry no guide, and what fraction of guide-carrying cells carry exactly one?</summary>

$P(0) = e^{-1} = 0.368$, so 36.8% carry no guide. $P(1) = 0.368$, $P(\ge 2) = 1 - 0.368 - 0.368 = 0.264$. Among carriers ($1 - 0.368 = 0.632$), $0.368 / 0.632 = 58.2\%$ have exactly one guide. A lower MOI would give cleaner single-guide cells at the cost of more empty cells.
</details>

<details>
<summary>5. A gene has three guides at normalised ranks 0.005, 0.02 and 0.30 in a pooled screen. Compute the RRA score.</summary>

With $n = 3$, $\rho_k = I_{u_{(k)}}(k, n - k + 1)$: $\rho_1 = 1 - (1 - 0.005)^3 = 0.0149$; $\rho_2 = 0.0012$; $\rho_3 = 0.30^3 = 0.0270$. The RRA score is the minimum, $0.0012$, driven by the two strongest guides; the weak third guide does not change it.
</details>

<details>
<summary>6. Using the power table in section 3.4, which gives more power for a modest eQTL at 982 donors: raising cells per pseudobulk from 100 to 1000, or tripling donors to about 3000 at 100 cells?</summary>

Raising cells from 100 to 1000 moves the power from 0.127 to 0.179. Going to 3000 donors at 100 cells gives 0.908. Donors matter far more once the technical variance ($4/m$) is small compared with the between-donor variance of 0.25; extra cells only help while $4/m$ is comparable to that.
</details>
