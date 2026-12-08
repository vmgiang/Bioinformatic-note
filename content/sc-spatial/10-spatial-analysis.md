---
title: "10. Analysis of spatial data"
linkTitle: "10. Spatial data analysis"
weight: 10
math: true
prev: /sc-spatial/09-downstream
next: /sc-spatial/11-common-mistakes
---

Spatial data inherit all the tools of scRNA-seq and add three new things: coordinates, images and boundaries. This section follows Fig. 22: the upper part differs by platform (how to obtain clean measurement units with cell-type labels), the lower part is shared (spatially variable genes, tissue domains, neighbourhoods, cell–cell communication).

{{< figure src="images/sc-spatial/spatial-pipeline.png" caption="**Fig. 22 | Analysis workflows for three kinds of spatial data.** Visium (55-µm spots of several cells): Space Ranger alignment and tissue detection, spot quality control, normalisation and deconvolution with scRNA-seq. Visium HD (continuous 2-µm grid): Space Ranger v4 bins or segmented cells, choice of unit (8-µm bins or cells), quality control and label transfer. Xenium (coordinates of each transcript): onboard decoding and segmentation, quality control, optional resegmentation, normalisation, clustering and label transfer. Once units are clean and labelled, analyses are shared: spatially variable genes, spatial domains and niches, neighbourhoods and cell–cell communication, and comparison of conditions by pseudobulk per sample. Schematic." >}}

## 10.1 Data structures

A spatial experiment consists of several kinds of object in one coordinate system: **images** (H&E, DAPI, fluorescence channels, at several resolutions), raster **labels** (each pixel carries a cell label), **points** (single transcripts with coordinates and gene names), **shapes** (cell polygons, spot circles, grid squares) and **tables** (the unit × gene matrix as AnnData, with annotations). **SpatialData** ([Marconato et al. 2025](https://doi.org/10.1038/s41592-024-02212-x)) from scverse holds all five in one on-disk Zarr object with the coordinate transformations between them, and has readers for most platforms. **Squidpy** ([Palla et al. 2022](https://doi.org/10.1038/s41592-021-01358-2)) provides analyses on the spatial graph. In R, Seurat, Giotto and SpatialExperiment play the same roles.

The central concept of every analysis is the **spatial graph**: each unit is a node connected to the units near it in the tissue. For Visium these are the 6 adjacent spots on the hexagonal lattice; for cell-level data, the usual choices are Delaunay triangulation, the $k$ nearest neighbours, or all cells within a radius. This graph differs from the kNN graph of Section [8.5]({{< relref "/sc-spatial/08-count-statistics.md#85-the-nearest-neighbour-graph" >}}): there, neighbours are cells with similar expression; here, cells close in position. Many spatial methods are, in essence, ways of combining the two graphs.

## 10.2 QC and normalisation specific to spatial data

**Visium.** Keep spots under tissue; remove spots with too few UMIs or genes (MAD thresholds as in Section [7.5]({{< relref "/sc-spatial/07-fastq-to-counts.md#75-per-cell-qc" >}})); look at the distribution of total UMIs on the image to find detached or folded tissue. A specific artefact is **spot swapping**: lateral RNA diffusion makes spots outside the tissue receive counts, and very highly expressed genes "bleed" into neighbouring regions; **SpotClean** ([Ni et al. 2022](https://doi.org/10.1038/s41467-022-30587-y)) models and corrects it.

**Xenium and imaging data in general.** Check the fraction of transcripts with $Q \ge 20$, the counts on negative controls, the fraction of transcripts not assigned to any cell, and the distributions of transcripts per cell and of cell area. Remove "cells" with too few transcripts (the threshold depends on panel and tissue) or abnormal area (debris or merged cells), and map these metrics on the tissue to detect errors tied to individual fields of view.

**Normalisation.** In scRNA-seq, dividing by total counts is reasonable because the total mostly reflects technical factors. In spatial data this is less certain. The total count of a Visium spot depends on how many cells lie under it. The total count of a Xenium cell depends on whether the panel contains many genes of that cell's type, and on how much of the cell's volume lies in the section. The two common choices are normalisation by total counts (convenient for clustering) and by cell area; there is no consensus. The practical advice: use total-count normalisation for clustering and labelling, and when comparing expression between cell types or regions, check that the conclusion holds under both.

## 10.3 Cell segmentation

**Image-based.** The classical approach thresholds the nuclear channel, splits touching nuclei by watershed, and expands the boundaries. Deep-learning models have replaced this: **Cellpose** ([Stringer et al. 2021](https://doi.org/10.1038/s41592-020-01018-x)) predicts a vector field pointing to cell centres and groups pixels by following the flow, and generalises well across image types; **StarDist** represents each nucleus as a star-convex polygon; **Mesmer** ([Greenwald et al. 2022](https://doi.org/10.1038/s41587-021-01094-0)) was trained on the TissueNet collection of tissue images. Newer versions build on the Segment Anything foundation model.

**Using the transcripts themselves.** Images are not the only source of information: transcripts from one cell lie close together and have a consistent gene composition. **Baysor** ([Petukhov et al. 2022](https://doi.org/10.1038/s41587-021-01044-w)) models each cell as a component of a mixture model over (position, gene), optionally with the image as a prior. **ProSeg** and **BIDCell** follow similar ideas with other models. These methods usually reduce misassigned transcripts clearly compared with plain nuclear expansion.

**No segmentation.** Another route skips cells and analyses transcript density directly on a fine pixel grid (SSAM, FICTURE), useful when cell boundaries cannot be determined reliably.

> [!NOTE] Worked example: measuring misassignment with mutually exclusive markers
>
> *PTPRC* (CD45) is expressed only in immune cells and *EPCAM* only in epithelial cells. In a tumour sample, take the cells labelled as T cells and count: 20,000 T cells, of which 2,400 have at least 2 *EPCAM* transcripts. This 12% is not biology; it measures how many transcripts of adjacent epithelial cells were assigned to T cells. Rerunning with another segmentation method and seeing the fraction fall to 3% is direct evidence that segmentation improved. This measurement needs no ground truth and should be done for every imaging dataset. (The numbers are made up for illustration.)

## 10.4 Spatially variable genes

A **spatially variable gene** (SVG) is a gene whose expression is not randomly distributed across the tissue. The classical statistic is Moran's $I$:

$$
I = \frac{N}{W} \cdot \frac{\sum_i \sum_j w_{ij} z_i z_j}{\sum_i z_i^2}, \qquad z_i = x_i - \bar{x}, \quad W = \sum_i \sum_j w_{ij}, \tag{6}
$$

with $w_{ij} = 1$ if $i$ and $j$ are neighbours on the spatial graph and 0 otherwise. $I$ is a correlation between the value at a location and the values at its neighbours: positive when similar values cluster together, negative when high and low alternate, and approximately $-1/(N - 1)$ when there is no structure.

> [!NOTE] Worked example: Moran's I on a 3 × 3 grid
>
> On a 3 × 3 grid, the left column has value 1 and the other two columns 0; neighbours share an edge. $N = 9$, $\bar{x} = 3/9 = 1/3$. So $z = 2/3$ in the three left cells and $z = -1/3$ in the other six; $\sum z_i^2 = 3 \times \frac{4}{9} + 6 \times \frac{1}{9} = 2$.
>
> The grid has 12 edges (6 vertical, 6 horizontal), each counted in both directions, so $W = 24$. Products $z_i z_j$ by group of edges:
>
> - 2 vertical edges in the left column: $\frac{2}{3} \cdot \frac{2}{3} = \frac{4}{9}$ each, total $\frac{8}{9}$;
> - 4 vertical edges in the other two columns: $\frac{1}{9}$ each, total $\frac{4}{9}$;
> - 3 horizontal edges between the left and middle columns: $\frac{2}{3} \cdot (-\frac{1}{3}) = -\frac{2}{9}$ each, total $-\frac{6}{9}$;
> - 3 horizontal edges between the middle and right columns: $\frac{1}{9}$ each, total $\frac{3}{9}$.
>
> The sum over the 12 edges is $\frac{8 + 4 - 6 + 3}{9} = 1$; counting both directions gives 2. So $I = \frac{9}{24} \times \frac{2}{2} = 0.375$, well above the value expected without structure, $-1/8 = -0.125$: the gene has positive spatial autocorrelation. Figure 23 shows three more patterns.

{{< figure src="images/sc-spatial/moran.png" caption="**Fig. 23 | Moran's *I* for four spatial patterns.** Binary patterns on a grid with edge-sharing neighbours. **a**, The 3 × 3 worked example in the text (*I* = 0.375). **b**, Two blocks give a large positive *I* (0.600). **c**, A checkerboard gives *I* = −1. **d**, A random pattern gives *I* close to the expected value −1/(*N* − 1). *I* computed with equation (6)." >}}

The significance of $I$ is usually assessed by permutation: shuffle the values across locations many times and see where the observed $I$ falls in the resulting distribution. Model-based methods go further. **SpatialDE** ([Svensson et al. 2018](https://doi.org/10.1038/nmeth.4636)) models a gene's expression with a Gaussian process, $y \sim \mathcal{N}(\mu \mathbf{1}, \sigma_s^2 K + \sigma_n^2 I)$, where $K$ is a kernel matrix computed from distances between locations; a gene is an SVG if the spatial component $\sigma_s^2$ is significantly non-zero. **SPARK** ([Sun et al. 2020](https://doi.org/10.1038/s41592-019-0701-7)) works directly on counts with several kernels; **SPARK-X** is a non-parametric version that scales to hundreds of thousands of locations; **nnSVG** ([Weber et al. 2023](https://doi.org/10.1038/s41467-023-39748-z)) uses nearest-neighbour Gaussian processes to keep the model while remaining scalable.

> [!WARNING] Caution: SVGs are often just cell-type markers
>
> If T cells cluster in one region, every T-cell marker is an SVG. A raw SVG list therefore largely repeats the marker list. The more valuable question is: *within one cell type*, which genes change with position? That requires testing SVGs within each type, or including cell-type composition in the model. SVG benchmarks also disagree on the best method, so for an important question run two methods and take the intersection.

> [!TIP] Bridge from statistical genetics: spatial autocorrelation and LD
>
> Nearby spots are correlated, just as nearby variants are in LD. The consequences are the same too: the effective number of independent observations is smaller than the number of spots, and a test that treats spots as independent gives p-values that are too small. When two tissue regions are compared within one section, thousands of spots are not thousands of replicates; the replicate is still the section from a different patient.

## 10.5 Tissue domains and niches

Clustering by expression groups units with similar profiles wherever they are. A **spatial domain** is a contiguous tissue region with consistent composition and expression (cortical layers, tumour, stroma); a **niche** is a recurring microenvironment around a cell. Domain-finding methods add positional information to clustering in four ways:

- **A spatial prior.** **BayesSpace** ([Zhao et al. 2021](https://doi.org/10.1038/s41587-021-00935-2)) places a Potts-type prior that encourages adjacent spots to share a label, and can split each Visium spot into sub-spots to increase resolution.
- **Graph neural networks.** **SpaGCN**, **STAGATE** ([Dong & Zhang 2022](https://doi.org/10.1038/s41467-022-29439-6)) and **GraphST** learn a representation of each spot by passing messages along the spatial graph.
- **Neighbourhood-augmented features.** **BANKSY** ([Singhal et al. 2024](https://doi.org/10.1038/s41588-024-01664-3)) appends the mean expression of each cell's neighbours to its own expression vector with a weight $\lambda$: small $\lambda$ (about 0.2) gives results close to cell typing, large $\lambda$ (about 0.8) gives domains. PCA and Leiden then run as usual. **CellCharter** ([Varrone et al. 2024](https://doi.org/10.1038/s41588-023-01588-4)) aggregates features over several rings of neighbours and clusters with a Gaussian mixture model, scaling to millions of cells.
- **By cell composition.** With cell-type labels, describe each cell by the proportions of cell types in its neighbourhood and cluster these vectors; this is the most direct definition of a niche.

With cell-type labels and a spatial graph, neighbourhood measures are easy to compute. **Neighbourhood enrichment** counts edges between type A and type B and compares the count with its distribution under label permutation, giving a z-score: positive means the two types are adjacent more often than chance. **Co-occurrence** and Ripley's functions measure the same thing as a function of distance.

```python
import squidpy as sq

# Cell-level data: Delaunay triangulation. Visium: coord_type="grid", n_neighs=6
sq.gr.spatial_neighbors(adata, coord_type="generic", delaunay=True)

sq.gr.spatial_autocorr(adata, mode="moran", n_perms=100)   # results in adata.uns["moranI"]
sq.gr.nhood_enrichment(adata, cluster_key="cell_type")     # z-scores between type pairs
sq.gr.co_occurrence(adata, cluster_key="cell_type")
sq.pl.nhood_enrichment(adata, cluster_key="cell_type")
```

## 10.6 Deconvolution of spot-based data

Each Visium spot is a small bulk sample. Equation (1) becomes the model of the problem: the expected count of gene $g$ at spot $s$ is a non-negative linear combination of reference profiles,

$$
\mathbb{E}[y_{sg}] = m_s \sum_k \beta_{sk} \mu_{kg}, \qquad \beta_{sk} \ge 0, \tag{7}
$$

with $\mu_{kg}$ the profile of cell type $k$ learned from scRNA-seq, $\beta_{sk}$ the contribution of type $k$ at spot $s$ (the unknown), and $m_s$ a spot-specific scale factor. Figure 24 illustrates the idea.

{{< figure src="images/sc-spatial/deconvolution.jpg" caption="**Fig. 24 | Cell-type deconvolution of spatial spots.** **a**, Reference signatures (mean expression per cell type: T cell, B cell, fibroblast) from scRNA-seq. **b**, The expression observed at a spot is a mixture of the cells it covers, modelled as a weighted sum of the reference signatures. **c**, Estimated cell-type proportions per spot. Created in BioRender." >}}

> [!NOTE] Worked example: deconvolution with two cell types and two genes
>
> Reference profiles (expected counts per cell) for two genes: T cell $= (10, 1)$, B cell $= (1, 10)$. A spot has observed counts $(6, 5)$. Find $a, b \ge 0$ with $a(10, 1) + b(1, 10) = (6, 5)$:
>
> $$10a + b = 6, \qquad a + 10b = 5.$$
>
> From the first equation $b = 6 - 10a$; substituting into the second, $a + 60 - 100a = 5$, so $a = 55/99 = 0.556$ and $b = 0.444$. Normalised to sum to 1, the spot is about 56% T cells and 44% B cells. With 20,000 genes and dozens of cell types, the problem becomes an overdetermined non-negative regression, and the methods differ in the noise model placed on top of it.

- **RCTD** ([Cable et al. 2022b](https://doi.org/10.1038/s41587-021-00830-w)): a Poisson likelihood with log-normal noise and a per-gene term absorbing differences between the spatial platform and the reference platform. Its "doublet" mode restricts each unit to one or two types, which suits small units.
- **cell2location** ([Kleshchevnikov et al. 2022](https://doi.org/10.1038/s41587-021-01139-4)): a hierarchical Bayesian model with an NB likelihood that estimates absolute cell numbers of each type per spot, sharing information across spots and sections.
- **CARD** ([Ma & Zhou 2022](https://doi.org/10.1038/s41587-022-01273-7)): adds a conditional autoregressive prior so that adjacent spots have similar compositions.
- **Tangram** ([Biancalani et al. 2021](https://doi.org/10.1038/s41592-021-01264-7)): instead of estimating proportions, learns a mapping of each scRNA-seq cell to locations such that the reconstructed expression matches the measured expression.
- **STdeconvolve**: reference-free, uses a topic model (LDA) to find "topics" corresponding to cell types.
- **DestVI**: a deep generative model estimating both proportions and continuous states within each type.

In the benchmark of Li and colleagues across many datasets, cell2location, SpatialDWLS and RCTD were in the top group for estimating composition, whereas Tangram, gimVI and SpaGE were in the top group for predicting the spatial distribution of transcripts ([Li et al. 2022](https://doi.org/10.1038/s41592-022-01480-9)). More important than the choice of method is the quality of the reference: it must come from the same tissue, contain every cell type present in the section, and be annotated at the level of detail the spatial data can resolve. A type missing from the reference does not disappear; its signal is wrongly distributed among the types that are present.

```r
library(spacexr)
ref   <- Reference(sc_counts, cell_types, nUMI_sc)     # scRNA-seq reference
query <- SpatialRNA(coords, st_counts, nUMI_st)        # spot x gene + coordinates
rctd  <- create.RCTD(query, ref, max_cores = 8)
rctd  <- run.RCTD(rctd, doublet_mode = "full")         # "doublet" for small units
weights <- normalize_weights(rctd@results$weights)     # spot x cell type, rows sum to 1
```

## 10.7 Integration with scRNA-seq and alignment of sections

**Labelling cell-level data.** For Xenium or segmented Visium HD, each unit is a cell, so label transfer as in Section [9.3]({{< relref "/sc-spatial/09-downstream.md#93-annotation-naming-clusters" >}}) works, with the reference restricted to panel genes. Because each cell has few transcripts, label at a coarse level first; and because segmentation is imperfect, methods that allow a unit to carry two types (RCTD doublet mode) often give cleaner results.

**Predicting genes not in the panel.** Tangram, gimVI or SpaGE can "fill in" unmeasured genes by borrowing from scRNA-seq. The result is a model prediction carrying the correlation structure of the reference, not of the tissue at hand; it should not be used as measured data to test hypotheses.

**Aligning sections.** To compare two adjacent sections or two platforms, they must be brought into one coordinate system. **PASTE** ([Zeira et al. 2022](https://doi.org/10.1038/s41592-022-01459-6)) uses optimal transport combining expression similarity and spatial distance; **STalign** ([Clifton et al. 2023](https://doi.org/10.1038/s41467-023-43915-7)) aligns by smooth deformation of density images and handles non-linear stretching of tissue. Aligning many consecutive sections is the first step towards 3D models.

## 10.8 Spatially constrained communication and comparisons between conditions

With coordinates, ligand–receptor analysis can require sender and receiver cells to be close enough. **COMMOT** ([Cang et al. 2023](https://doi.org/10.1038/s41592-022-01728-4)) uses optimal transport with a distance limit to distribute signal from where the ligand is to where the receptor is, accounting for competition between pairs. Other approaches model the receiving cell's expression as a function of its neighbourhood composition (NCEM, MISTy).

When the question is a difference between conditions, every principle of Section [9]({{< relref "/sc-spatial/09-downstream.md" >}}) still holds, with one more layer: comparisons should be made within the same cell type and the same kind of tissue region. **C-SIDE** ([Cable et al. 2022a](https://doi.org/10.1038/s41592-022-01575-3)) tests cell-type-specific differential expression in spot-based data while accounting for mixing; a more general approach is pseudobulk by (sample, region, cell type) followed by bulk tools. In every case, the replicate is the patient or the section, never the spot or the cell.
