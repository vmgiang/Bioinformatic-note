---
title: "2. Intermediate: tool landscape"
linkTitle: "Intermediate"
weight: 2
math: true
---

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

## 2.1 Try it on real data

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
