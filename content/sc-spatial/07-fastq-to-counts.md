---
title: "7. From FASTQ to a clean count matrix"
linkTitle: "7. From FASTQ to counts"
weight: 7
math: true
prev: /sc-spatial/06-other-platforms
next: /sc-spatial/08-count-statistics
---

The rest of the chapter presents the classical analysis in the order of a real analysis (Fig. 18). This section covers the first row of the diagram: turning reads into a count matrix and removing every column that is not a single healthy cell. Errors here propagate into every later step, so it is worth going slowly and checking by eye.

{{< figure src="images/sc-spatial/sc-pipeline.png" caption="**Fig. 18 | The classical scRNA-seq workflow.** (1) From reads to a clean matrix: alignment and UMI counting, cell calling, removal of ambient RNA and doublets, and cell filtering (Section 7). (2) A low-dimensional representation: normalisation, selection of highly variable genes, PCA, integration if there are batches, and a nearest-neighbour graph; together with Leiden clustering, this is Section 8 (integration is treated in Section 9.4). (3) Biological interpretation: UMAP visualisation, annotation, differential expression between conditions by pseudobulk per donor, differential abundance, and trajectory, gene-regulatory-network and cell–cell communication analyses (Section 9). The order follows published best-practice guides. Schematic." >}}

Two ecosystems implement this workflow with the same logic: **Scanpy** ([Wolf et al. 2018](https://doi.org/10.1186/s13059-017-1382-0)) and the scverse family ([Virshup et al. 2023](https://doi.org/10.1038/s41587-023-01733-8)) in Python, and **Seurat** ([Hao et al. 2024](https://doi.org/10.1038/s41587-023-01767-y)) with Bioconductor ([Amezquita et al. 2020](https://doi.org/10.1038/s41592-019-0654-x)) in R. The best-practice reviews of Luecken and Theis ([Luecken & Theis 2019](https://doi.org/10.15252/msb.20188746)) and Heumos and colleagues ([Heumos et al. 2023](https://doi.org/10.1038/s41576-023-00586-w)) are the standard references for the defaults used below.

## 7.1 Alignment and counting

Four common tools do the same job with different trade-offs. **Cell Ranger** is the official 10x pipeline and aligns Read 2 to the genome with STAR. **STARsolo**, built into STAR, gives results almost identical to Cell Ranger and runs faster. **alevin-fry** ([He et al. 2022a](https://doi.org/10.1038/s41592-022-01408-3)) and **kallisto | bustools** ([Melsted et al. 2021](https://doi.org/10.1038/s41587-021-00870-2)) pseudoalign to the transcriptome and are much faster and lighter. Whatever the tool, the logical steps are the same:

1. Extract the cell barcode and UMI from Read 1; correct barcodes one base away from the whitelist.
2. Determine which gene Read 2 comes from. For nuclei, reads in introns must be counted; Cell Ranger counts introns by default for all samples since version 7.
3. Collapse UMIs for each (barcode, gene) pair, as in the example of Section [2.4]({{< relref "/sc-spatial/02-single-cell-technology.md#24-library-structure-barcodes-and-umis" >}}).
4. Write the barcode × gene matrix. At this point the matrix still contains every barcode observed, including empty droplets.

The matrix is stored in sparse form. Common formats are the MEX directory (`matrix.mtx`, `barcodes.tsv`, `features.tsv`), the 10x HDF5 file (`.h5`), AnnData's `.h5ad` (Python), Seurat or SingleCellExperiment objects (R), and Zarr for very large or spatial data.

## 7.2 Cell calling: which barcodes are cells?

A droplet run produces hundreds of thousands of barcodes, most of them from empty droplets that contain only ambient RNA. The classical view is the **knee plot**: barcodes ranked by total UMIs in decreasing order on log–log axes (Fig. 19). Cell-containing barcodes form a high plateau, empty droplets a low one, with a steep drop between.

{{< figure src="images/sc-spatial/knee.png" caption="**Fig. 19 | Knee plot of a droplet run.** Total UMIs per barcode against barcode rank on log–log axes for a simulated run with 5,000 cell-containing barcodes and 80,000 empty droplets that contain only ambient RNA. The sharp drop (the knee) separates the two populations; in real data the identity of each barcode is unknown and has to be inferred. Data are simulated." >}}

A hard threshold at the "knee" misses small, RNA-poor cells (resting lymphocytes, platelets) whose total UMIs resemble those of empty droplets. **EmptyDrops** ([Lun et al. 2019](https://doi.org/10.1186/s13059-019-1662-y)) solves this with a test: estimate the ambient profile from barcodes with very low totals (certainly empty), then test whether each remaining barcode's gene profile differs significantly from ambient, with FDR control. A barcode with few UMIs but a composition clearly different from ambient is kept as a cell. Cell Ranger now uses a variant of this idea.

## 7.3 Ambient RNA

Cells that break during sample preparation release RNA into the suspension; this free RNA enters every droplet, including those with cells. As a result, every cell carries a few transcripts of the genes most highly expressed in the sample (haemoglobin in samples with red cells, pancreatic enzyme genes, markers of the dominant type). Untreated, these genes appear as false markers in cell types that do not express them.

> [!NOTE] Worked example: estimating ambient contamination the SoupX way
>
> In the ambient profile (estimated from empty droplets), 5% of UMIs belong to *HBB*. T cells do not express *HBB*, so every *HBB* molecule seen in T cells comes from ambient RNA. A cluster of T cells has 2,000,000 UMIs in total, of which 10,000 are *HBB*, i.e. 0.5%. Let $\rho$ be the fraction of a cell's UMIs that come from ambient RNA: $\rho \times 5\% = 0.5\%$, so $\rho = 10\%$. **SoupX** ([Young & Behjati 2020](https://doi.org/10.1093/gigascience/giaa151)) estimates $\rho$ this way from many genes and subtracts the expected ambient contribution from each cluster's counts.

Three tools are common: **SoupX** (simple; needs a rough clustering), **DecontX** (a Bayesian mixture model) and **CellBender** ([Fleming et al. 2023](https://doi.org/10.1038/s41592-023-01943-7)) (a deep generative model that learns the ambient profile and the contamination fraction jointly, and also calls cells; needs a GPU). Nuclei preparations are usually more contaminated than whole-cell preparations.

## 7.4 Doublets

Section [2.3]({{< relref "/sc-spatial/02-single-cell-technology.md#23-platform-families" >}}) showed that the doublet rate is about $\lambda / 2$. Doublet detectors share one trick: create **artificial doublets** by summing the counts of randomly chosen pairs of cells, embed real cells and artificial doublets in the same PCA space, and score each real cell by the fraction of artificial doublets among its nearest neighbours. **Scrublet** ([Wolock et al. 2019](https://doi.org/10.1016/j.cels.2018.11.005)), **DoubletFinder** ([McGinnis et al. 2019](https://doi.org/10.1016/j.cels.2019.03.003)) and **scDblFinder** ([Germain et al. 2021](https://doi.org/10.12688/f1000research.73600.2)) differ in the details of the classifier. Two limitations: homotypic doublets are nearly invisible to this approach, and the score threshold depends on the expected doublet rate supplied by the user. When the experiment is multiplexed by hashtags or genotypes, between-sample doublets are identified directly and make a good benchmark for the tools.

## 7.5 Per-cell QC

Three standard metrics per barcode are the total UMIs, the number of detected genes and the fraction of UMIs from mitochondrial genes (%mt). A cell with a damaged membrane loses cytoplasmic mRNA but keeps its mitochondria, so it has few UMIs, few genes and high %mt. Doublets show the opposite: unusually many UMIs and genes.

Rather than copying hard thresholds from other papers, the recommended practice is adaptive thresholds based on the **median absolute deviation** (MAD) within each sample ([Heumos et al. 2023](https://doi.org/10.1038/s41576-023-00586-w)):

$$
\mathrm{MAD} = \operatorname{median}_i \left| x_i - \operatorname{median}(x) \right|,
$$

with cells more than $k$ MADs from the median treated as outliers, $k$ usually 3 to 5, computed on the log scale for total UMIs and gene counts.

> [!NOTE] Worked example: a MAD threshold
>
> Seven cells have $\log_{10}$ total UMIs of 3.5, 3.6, 3.7, 3.7, 3.8, 3.9 and 2.4. The median is 3.7. Absolute deviations from the median: 0.2, 0.1, 0, 0, 0.1, 0.2, 1.3; sorted: 0, 0, 0.1, 0.1, 0.2, 0.2, 1.3; their median is $\mathrm{MAD} = 0.1$. With $k = 5$, the lower threshold is $3.7 - 5 \times 0.1 = 3.2$, about 1,600 UMIs. The cell with $\log_{10}$ UMIs of 2.4 (about 250 UMIs) is removed; the other six are kept. (Some packages multiply the MAD by 1.4826 so that it matches the standard deviation under a normal distribution; thresholds are then correspondingly wider.)

> [!WARNING] Caution: QC can delete biology
>
> A %mt threshold of 5% or 10% is not a law of nature. Cardiomyocytes, kidney tubule cells and hepatocytes have physiologically high mitochondrial content; neutrophils have very little RNA. Filtering everything with one threshold removes exactly these populations. Set thresholds per sample, look at the distributions before cutting, and check whether the removed cells are concentrated in one cell type.

```python
import numpy as np, scanpy as sc
from scipy.stats import median_abs_deviation as mad

adata = sc.read_10x_h5("filtered_feature_bc_matrix.h5")
adata.var_names_make_unique()
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], log1p=True, inplace=True)

def outlier(x, k=5):
    return np.abs(x - np.median(x)) > k * mad(x)

adata.obs["qc_fail"] = (outlier(adata.obs["log1p_total_counts"])
                        | outlier(adata.obs["log1p_n_genes_by_counts"])
                        | outlier(adata.obs["pct_counts_mt"], k=3))
sc.pp.scrublet(adata, batch_key="sample")      # adds doublet_score, predicted_doublet
adata = adata[~adata.obs["qc_fail"] & ~adata.obs["predicted_doublet"]].copy()
```

> [!TIP] Bridge from statistical genetics: sample QC in GWAS and cell QC
>
> The steps of this section map almost one-to-one onto sample QC in GWAS. Cell calling resembles filtering on call rate: remove "samples" with too little data. Doublet detection resembles detecting cross-contaminated samples from abnormal heterozygosity. Ambient RNA estimation resembles estimating foreign-DNA contamination from allele fractions. One important difference: in single-cell data an "outlier" may be a genuine rare population, so always ask whether it is a technical or a biological outlier before removing it.
