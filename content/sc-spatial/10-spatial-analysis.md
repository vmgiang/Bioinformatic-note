---
title: "10. Analysis of spatial data"
linkTitle: "10. Spatial data analysis"
weight: 10
math: true
prev: /sc-spatial/09-downstream
next: /sc-spatial/11-common-mistakes
---

Spatial data inherit all the tools of scRNA-seq and add three new things: coordinates, images and boundaries. This section follows Fig. 24: the upper part differs by platform (how to obtain clean measurement units with cell-type labels), the lower part is shared (spatially variable genes, tissue domains, neighbourhoods, cell–cell communication).

{{< figure src="images/sc-spatial/spatial-pipeline.png" caption="**Fig. 24 | Analysis workflows for three kinds of spatial data.** Visium (55-µm spots of several cells): Space Ranger alignment and tissue detection, spot quality control, normalisation and deconvolution with scRNA-seq. Visium HD (continuous 2-µm grid): Space Ranger v4 bins or segmented cells, choice of unit (8-µm bins or cells), quality control and label transfer. Xenium (coordinates of each transcript): onboard decoding and segmentation, quality control, optional resegmentation, normalisation, clustering and label transfer. Once units are clean and labelled, analyses are shared: spatially variable genes, spatial domains and niches, neighbourhoods and cell–cell communication, and comparison of conditions by pseudobulk per sample. Schematic." >}}

## 10.1 Data structures

A spatial experiment consists of several kinds of object in one coordinate system: **images** (H&E, DAPI, fluorescence channels, at several resolutions), raster **labels** (each pixel carries a cell label), **points** (single transcripts with coordinates and gene names), **shapes** (cell polygons, spot circles, grid squares) and **tables** (the unit × gene matrix as AnnData, with annotations). **SpatialData** ([Marconato et al. 2025](https://doi.org/10.1038/s41592-024-02212-x)) from scverse holds all five in one on-disk Zarr object with the coordinate transformations between them, and has readers for most platforms. **Squidpy** ([Palla et al. 2022](https://doi.org/10.1038/s41592-021-01358-2)) provides analyses on the spatial graph. In R, Seurat, Giotto and SpatialExperiment play the same roles.

**Why a new container is needed.** An AnnData or SingleCellExperiment object is a rectangle: rows are units, columns are genes. That is enough for Visium (one spot, one row, one coordinate pair) but not for Xenium, where the raw data are tens to hundreds of millions of individual transcripts that you may want to re-assign to cells after a better segmentation. SpatialData therefore keeps the five element types separate and links them through named **coordinate systems**: an image in pixels, a cell polygon in micrometres and a transcript table in micrometres can each carry an affine transformation into one shared system (for example "global"), so that a query such as "all transcripts inside this polygon" is a geometric operation, not a table join on a fragile index. Objects are written to Zarr, which is chunked on disk, so a whole-slide Xenium or Visium HD image can be opened lazily and cropped without loading it into memory.

```python
import spatialdata as sd
import spatialdata_io as sdio                       # platform readers

sdata = sdio.xenium("xenium_output/")               # images, labels, points, shapes, tables
sdata.write("sample01.zarr")                        # on-disk Zarr; reopen with sd.read_zarr
sdata = sd.read_zarr("sample01.zarr")

adata = sdata.tables["table"]                       # AnnData: cell x gene + annotations
sub   = sd.bounding_box_query(                      # crop every element to one region
    sdata, axes=("x", "y"), min_coordinate=[2000, 3000],
    max_coordinate=[4000, 5000], target_coordinate_system="global")
```

**SpatialExperiment** ([Righelli et al. 2022](https://doi.org/10.1093/bioinformatics/btac299)) is the Bioconductor counterpart. It extends SingleCellExperiment with `spatialCoords()` (a numeric matrix of coordinates), `imgData()` (images with a scale factor to the coordinates) and a flag marking spots as in or out of tissue, so that every Bioconductor method written for SingleCellExperiment (scran, scuttle, muscat, edgeR) still works. The practical rule: use SpatialData when transcript- or image-level work is needed (resegmentation, cropping, alignment) and a plain AnnData or SpatialExperiment for the cell × gene analyses downstream. Store the coordinate unit (µm or pixels) in the object metadata; mixing the two gives neighbourhood radii that are wrong by several-fold, because image pixels are a fraction of a micrometre.

The central concept of every analysis is the **spatial graph**: each unit is a node connected to the units near it in the tissue. For Visium these are the 6 adjacent spots on the hexagonal lattice; for cell-level data, the usual choices are Delaunay triangulation, the $k$ nearest neighbours, or all cells within a radius. This graph differs from the kNN graph of Section [8.5]({{< relref "/sc-spatial/08-count-statistics.md#85-the-nearest-neighbour-graph" >}}): there, neighbours are cells with similar expression; here, cells close in position. Many spatial methods are, in essence, ways of combining the two graphs.

## 10.2 QC and normalisation specific to spatial data

**Visium.** Keep spots under tissue; remove spots with too few UMIs or genes (MAD thresholds as in Section [7.5]({{< relref "/sc-spatial/07-fastq-to-counts.md#75-per-cell-qc" >}})); look at the distribution of total UMIs on the image to find detached or folded tissue. A specific artefact is **spot swapping**: lateral RNA diffusion makes spots outside the tissue receive counts, and very highly expressed genes "bleed" into neighbouring regions; **SpotClean** ([Ni et al. 2022](https://doi.org/10.1038/s41467-022-30587-y)) models and corrects it.

**Xenium and imaging data in general.** Check the fraction of transcripts with $Q \ge 20$, the counts on negative controls, the fraction of transcripts not assigned to any cell, and the distributions of transcripts per cell and of cell area. Remove "cells" with too few transcripts (the threshold depends on panel and tissue) or abnormal area (debris or merged cells), and map these metrics on the tissue to detect errors tied to individual fields of view.

**Normalisation.** In scRNA-seq, dividing by total counts is reasonable because the total mostly reflects technical factors. In spatial data this is less certain. The total count of a Visium spot depends on how many cells lie under it. The total count of a Xenium cell depends on whether the panel contains many genes of that cell's type, and on how much of the cell's volume lies in the section. The two common choices are normalisation by total counts (convenient for clustering) and by cell area; there is no consensus. The practical advice: use total-count normalisation for clustering and labelling, and when comparing expression between cell types or regions, check that the conclusion holds under both.

## 10.3 Cell segmentation

**Image-based.** The classical approach thresholds the nuclear channel, splits touching nuclei by watershed, and expands the boundaries. Deep-learning models have replaced this: **Cellpose** ([Stringer et al. 2021](https://doi.org/10.1038/s41592-020-01018-x)) predicts a vector field pointing to cell centres and groups pixels by following the flow, and generalises well across image types; **StarDist** represents each nucleus as a star-convex polygon; **Mesmer** ([Greenwald et al. 2022](https://doi.org/10.1038/s41587-021-01094-0)) was trained on the TissueNet collection of tissue images. Newer versions build on the Segment Anything foundation model.

**Using the transcripts themselves.** Images are not the only source of information: transcripts from one cell lie close together and have a consistent gene composition. **Baysor** ([Petukhov et al. 2022](https://doi.org/10.1038/s41587-021-01044-w)) models each cell as a component of a mixture model over (position, gene), optionally with the image as a prior. **ProSeg** and **BIDCell** follow similar ideas with other models. These methods usually reduce misassigned transcripts clearly compared with plain nuclear expansion.

**No segmentation.** Another route skips cells and analyses transcript density directly on a fine pixel grid (SSAM, FICTURE), useful when cell boundaries cannot be determined reliably.

**The tools in more detail.**

- **Cellpose.** The user-facing parameters that matter are the expected cell *diameter* (in pixels; the model rescales the image to it), the model (nuclei, cytoplasm or a custom retrained model) and the flow and cell-probability thresholds. With DAPI only, the usual practice is to segment nuclei and then expand each by a fixed distance (several µm); that is simple, but it assumes every cell has a nucleus in the section plane and a roughly round shape. Cellpose3 ([Stringer & Pachitariu 2025](https://doi.org/10.1038/s41592-025-02595-5)) adds restoration models that denoise, deblur and upsample before segmentation, which the authors show improves segmentation of noisy, blurred or undersampled images.
- **Baysor.** A mixture model in which each cell has a position distribution and a gene-composition distribution. Its key parameters are the expected cell radius (*scale*), the minimum number of molecules per cell, and the confidence given to a prior segmentation (from DAPI or a Cellpose output). It can rescue cells that the image misses, but it is expected to work best when neighbouring cell types have clearly different gene programmes, and it needs the scale to be set sensibly for the tissue.
- **ProSeg.** Starts from a prior segmentation and uses methods borrowed from *ab initio* cell simulation to infer morphologically plausible boundaries and reassign transcripts probabilistically ([Jones et al. 2025](https://doi.org/10.1038/s41592-025-02697-0)). In the authors' benchmark on datasets from three commercial platforms it performed better and faster than the methods compared, and better delineation of tumour-infiltrating T cells and neutrophils followed from it.
- **BIDCell.** A self-supervised network with losses informed by cell type and morphology, using a scRNA-seq reference ([Fu et al. 2024](https://doi.org/10.1038/s41467-023-44560-w)).

No single tool wins everywhere. A 2026 benchmark of 11 image-based, transcript-based and multimodal methods on 15 datasets from 5 technologies and 12 tissue types found large variation across datasets, technologies and evaluation criteria, with trade-offs between segmentation completeness, transcriptomic fidelity and interpretability, and showed that the choice of method changes cell-type specificity, transcript contamination and even ligand–receptor results ([Martinez-de-Morentin et al. 2026](https://doi.org/10.1038/s41592-026-03272-x)). The practical decision rule: segment with two methods on a pilot region, compare them with the mutually-exclusive-marker test below, and keep the one that is purer for *your* tissue.

| Error mode | Symptom in the data | How to detect it | Typical fix |
|---|---|---|---|
| Over-expansion (cell too large) | Transcripts of a neighbour inside the cell; T cells that express epithelial markers | Mutually exclusive marker fraction; cell area far above the type's typical area | Smaller expansion distance; transcript-aware method (Baysor, ProSeg) |
| Under-expansion (cell too small) | Few transcripts per cell; many unassigned transcripts; cytoplasmic genes missing | Fraction of transcripts assigned to a cell; transcripts per cell by type | Larger expansion; membrane or cell-boundary stain; resegmentation |
| Merged cells | Doublet-like profiles, two types of marker in one cell, very large area | Area distribution with a second mode at about twice the median | Smaller Cellpose diameter; split by watershed on the transcript density |
| Split cells | Two small neighbouring "cells" with the same type and half the counts | Pairs of adjacent cells of one type with low counts | Larger diameter; merge cells that share a boundary and a profile |
| Wrong section plane | A nucleus cut through its edge gives a cell with few transcripts although the cell is large | Transcripts per cell correlated with nucleus area | Filter on a minimum transcript count; treat low-count cells as unlabelled |
| Spurious cells | "Cells" built from scattered background transcripts, no nucleus | Cells without a nucleus overlap; high negative-control rate | Require a nucleus or a minimum count; remove before clustering |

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
> The sum over the 12 edges is $\frac{8 + 4 - 6 + 3}{9} = 1$; counting both directions gives 2. So $I = \frac{9}{24} \times \frac{2}{2} = 0.375$, well above the value expected without structure, $-1/8 = -0.125$: the gene has positive spatial autocorrelation. Figure 25 shows three more patterns.

{{< figure src="images/sc-spatial/moran.png" caption="**Fig. 25 | Moran's *I* for four spatial patterns.** Binary patterns on a grid with edge-sharing neighbours. **a**, The 3 × 3 worked example in the text (*I* = 0.375). **b**, Two blocks give a large positive *I* (0.600). **c**, A checkerboard gives *I* = −1. **d**, A random pattern gives *I* close to the expected value −1/(*N* − 1). *I* computed with equation (6)." >}}

The significance of $I$ is usually assessed by permutation: shuffle the values across locations many times and see where the observed $I$ falls in the resulting distribution. Model-based methods go further. **SpatialDE** ([Svensson et al. 2018](https://doi.org/10.1038/nmeth.4636)) models a gene's expression with a Gaussian process, $y \sim \mathcal{N}(\mu \mathbf{1}, \sigma_s^2 K + \sigma_n^2 I)$, where $K$ is a kernel matrix computed from distances between locations; a gene is an SVG if the spatial component $\sigma_s^2$ is significantly non-zero. **SPARK** ([Sun et al. 2020](https://doi.org/10.1038/s41592-019-0701-7)) works directly on counts with several kernels; **SPARK-X** is a non-parametric version that scales to hundreds of thousands of locations; **nnSVG** ([Weber et al. 2023](https://doi.org/10.1038/s41467-023-39748-z)) uses nearest-neighbour Gaussian processes to keep the model while remaining scalable.

**What the Gaussian-process models assume.** The vector $y$ of one gene over $N$ locations is treated as one draw from a multivariate normal distribution. The kernel gives the covariance between two locations as a decreasing function of their distance $d$. SpatialDE uses the squared-exponential (Gaussian) kernel,

$$
k(d) = \exp\left(-\frac{d^2}{2\ell^2}\right), \tag{6a}
$$

where $\ell$ is the **length scale**: the distance over which expression stays correlated. SpatialDE tests a grid of length scales and keeps the best; its output includes the fraction of variance that is spatial, $\mathrm{FSV} = \sigma_s^2 / (\sigma_s^2 + \sigma_n^2)$. nnSVG uses an exponential kernel, estimates $\ell$ per gene, and approximates the full $N \times N$ covariance by conditioning each location only on its $m$ nearest neighbours already visited (a nearest-neighbour Gaussian process, NNGP), which brings the cost from cubic in $N$ to roughly linear. It then tests the spatial model against a non-spatial one with a likelihood-ratio test and reports the proportion of spatial variance, a useful effect size for ranking genes.

> [!NOTE] Worked example: the squared-exponential kernel
>
> Take $\ell = 100$ µm, about the centre-to-centre distance of Visium spots. The correlation between two locations at distance $d$ is $k(d) = \exp(-d^2 / (2 \times 100^2))$:
>
> | $d$ (µm) | $d^2 / (2\ell^2)$ | $k(d)$ |
> |---|---|---|
> | 0 | 0 | 1.0000 |
> | 50 | 0.125 | 0.8825 |
> | 100 | 0.500 | 0.6065 |
> | 200 | 2.000 | 0.1353 |
> | 300 | 4.500 | 0.0111 |
>
> For three locations on a line at 0, 100 and 300 µm the kernel matrix is
>
> $$K = \begin{pmatrix} 1 & 0.6065 & 0.0111 \\ 0.6065 & 1 & 0.1353 \\ 0.0111 & 0.1353 & 1 \end{pmatrix}$$
>
> (the distance between the 2nd and 3rd locations is 200 µm, giving 0.1353). If $\sigma_s^2 = 0.6$ and $\sigma_n^2 = 0.4$, the covariance matrix of $y$ is $0.6K + 0.4I$, the variance at each location is $1.0$, and $\mathrm{FSV} = 0.6 / (0.6 + 0.4) = 0.6$: 60% of the variation of this gene is spatially structured, and two adjacent spots have a correlation of $0.6 \times 0.6065 = 0.36$. A gene with a small $\ell$ (a few cells) is a boundary or niche gene; a gene with $\ell$ comparable to the whole section is a gradient.

**Benchmarks agree on one point: the methods disagree.** An early comparison of 6 packages on 9 public and 5 simulated datasets found large discrepancies between their SVG lists ([Charitakis et al. 2023](https://doi.org/10.1186/s13059-023-03045-1)); a second evaluation, covering several technologies and resolutions, again highlighted the discrepancy in significant calls and examined calibration, accuracy, robustness and downstream clustering ([Chen et al. 2024](https://doi.org/10.1186/s13059-023-03145-y)). A later, larger evaluation covered 14 methods on 96 datasets with 6 metrics, and concluded that SPARK-X performed best overall, that Moran's $I$ was competitive and is a strong baseline, and that most methods were poorly calibrated ([Li et al. 2025](https://doi.org/10.1186/s13059-025-03731-2)). SPARK-X itself is described in [Zhu et al. 2021](https://doi.org/10.1186/s13059-021-02404-0).

Decision rules that follow: (i) always compute Moran's $I$ as a baseline, because it is cheap and competitive; (ii) for very large datasets (Xenium, Visium HD) use SPARK-X or Moran's $I$ first; (iii) when you want a model-based effect size for fewer than a few tens of thousands of locations, use nnSVG; (iv) because most methods are poorly calibrated, treat p-values as a ranking device and look at the top genes on the tissue image before believing the list.

SVGs are not one thing. A review of 34 methods separates *overall* SVGs, *cell-type-specific* SVGs and *spatial-domain-marker* SVGs, and argues that each category should be benchmarked on its own ([Yan et al. 2025](https://doi.org/10.1038/s41467-025-56080-w)); a benchmark of six cell-type-specific methods has since appeared ([Yao et al. 2026](https://doi.org/10.1093/bib/bbag190)). Choose the category from the question before choosing the tool.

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

**What the benchmarks say.** A benchmark of 13 domain-finding methods on 34 datasets (from 7 sources) judged accuracy, spatial continuity, marker-gene detection, scalability and robustness, and found the methods complementary rather than ranked in one order; it also found that non-contiguous domains and very large datasets were still hard ([Yuan et al. 2024](https://doi.org/10.1038/s41592-024-02215-8)). A later benchmark of 19 methods on 30 real and 27 synthetic datasets looked at domains and domain-specific SVGs together ([Kang et al. 2025](https://doi.org/10.1093/nar/gkaf303)). Practical consequences: (i) most benchmarks score against manual annotations (cortical layers, tumour regions), which are themselves a judgement and are best for tissues with smooth, layered anatomy, so a high score does not transfer to a tumour; (ii) the number of domains $k$ is a user choice that changes every result, so report the value of $k$ and check that the domains are stable across random seeds and agree with histology; (iii) for Visium, graph-based networks (STAGATE, GraphST) and BayesSpace are the usual first choices, and for cell-level data with $10^5$–$10^6$ cells, BANKSY and CellCharter are designed to scale. GraphST is described in [Long et al. 2023](https://doi.org/10.1038/s41467-023-36796-3) and SpaGCN in [Hu et al. 2021](https://doi.org/10.1038/s41592-021-01255-8). A domain that exists only at one value of $\lambda$ in BANKSY, or one value of $k$, is a parameter artefact, not tissue structure.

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

#### Point-pattern statistics for cell coordinates

A set of cell positions is a **point pattern**, and spatial statistics has a vocabulary for it that predates sequencing. The reference model is **complete spatial randomness** (CSR): points fall independently and uniformly in the window, with no attraction or repulsion. Every statistic below asks "how far is the observed pattern from CSR?" and, because the CSR distribution is awkward to derive for real tissue shapes, usually answers by simulation.

**Ripley's $K$** ([Ripley 1977](https://doi.org/10.1111/j.2517-6161.1977.tb01615.x)) counts, for a distance $r$, how many other points lie within $r$ of a typical point, scaled by density:

$$
\hat{K}(r) = \frac{A}{n(n-1)} \sum_{i \ne j} \mathbf{1}\left(d_{ij} \le r\right), \tag{6b}
$$

where $A$ is the area of the window, $n$ the number of points and $d_{ij}$ the distance between points $i$ and $j$. Under CSR in two dimensions, $K(r) = \pi r^2$. The variance-stabilised form $L(r) = \sqrt{K(r)/\pi}$ is therefore $r$ under CSR, and $L(r) - r$ is positive when points are **clustered** at scale $r$ and negative when they are **dispersed** (regularly spaced). The cross-type version counts points of type B around type A and tests attraction or avoidance between two cell types. Squidpy computes the $L$ form with `sq.gr.ripley(adata, cluster_key="cell_type", mode="L")`. The edge of the section matters: points near the border have fewer neighbours inside the window, which biases $K$ downwards unless an edge correction is used, and a tissue with holes (lumens, folds) or a non-convex outline violates the "uniform in the window" assumption, so use the actual tissue area for $A$ and simulate the CSR envelope inside the tissue mask.

> [!NOTE] Worked example: Ripley's K on six cells
>
> Six cells lie in a $10 \times 10$ µm window ($A = 100$ µm²), in two groups of three: $(1,1), (2,1), (1,2)$ and $(8,8), (9,8), (8,9)$. Within each group the distances are 1, 1 and $\sqrt{2} = 1.414$; the smallest distance between groups is 9.22. Take $r = 2$.
>
> 1. Pairs with $d \le 2$: 3 per group, 6 unordered pairs, so 12 ordered pairs $(i, j)$ with $i \ne j$.
> 2. $\hat{K}(2) = \dfrac{100}{6 \times 5} \times 12 = 40.0$ µm².
> 3. Under CSR, $K(2) = \pi \times 2^2 = 12.57$ µm². The observed value is 3.2 times larger.
> 4. $L(2) = \sqrt{40.0/\pi} = 3.568$, so $L(2) - r = 3.568 - 2 = 1.57 \gt 0$: clustered at 2 µm.
> 5. To assess significance, throw 6 points uniformly into the window 999 times and compute $\hat{K}(2)$ for each. In one such run of 999 simulations the mean was 10.35 (below 12.57 because no edge correction was applied) and 10 simulations gave $\hat{K}(2) \ge 40$, so $p = (10 + 1)/(999 + 1) = 0.011$.
>
> Note also what happens at larger distances: $\hat{K}(4) = \hat{K}(8) = 40$ stays flat (no new pairs until $r \ge 9.22$), while $\pi r^2$ keeps growing, so $L(8) - 8 = -4.43$. $K$ is cumulative: a pattern clustered at 2 µm can look dispersed at 8 µm, so always plot $L(r) - r$ against $r$ with a simulated CSR envelope and read the scale at which the curve leaves the envelope. (Positions are made up for illustration; the simulation seed is arbitrary.)

Fig. 26 shows $L(r) - r$ for simulated random, clustered and regular patterns, with an envelope from random simulations.

{{< figure src="images/sc-spatial/ripley.png" caption="**Fig. 26 | Ripley's *L* function separates clustered, random and regular arrangements of cells.** **a**, Three simulated patterns of 300 cells in a 1 × 1 mm window: complete spatial randomness (Poisson), clustered (Thomas process; 30 parent points, s.d. 25 µm) and regular (hard-core process; minimum distance 35 µm). **b**, *L*(*r*) − *r* for each pattern, estimated without edge correction; grey band, 2.5th–97.5th percentiles over 99 random patterns. Clustering lifts the curve above the band and regularity pushes it below at short distances; the slight downward drift of the random curve and the band at large *r* is the edge effect of the uncorrected estimator. Data are simulated." >}}

**Neighbourhood enrichment** is the same idea at the level of graph edges instead of distances. Take the spatial graph and cell-type labels; count the edges between type A and type B; shuffle the labels over the cells many times (keeping the graph fixed) and recompute; then the z-score is $z = (O - \bar{E}) / s_E$, where $O$ is the observed count, and $\bar{E}$ and $s_E$ are the mean and standard deviation over permutations. Permuting the labels keeps cell-type frequencies and the graph structure fixed, so only the arrangement is tested.

> [!NOTE] Worked example: a permutation z-score
>
> A tumour section has $N = 1000$ cells and a graph with 3,000 edges. There are 200 cells of type A and 300 of type B.
>
> 1. Under random labelling, an edge joins one A and one B with probability $2 \times \frac{200}{1000} \times \frac{300}{999} = 0.1201$.
> 2. Expected A–B edges: $3000 \times 0.1201 = 360.4$.
> 3. Observed: 450 A–B edges.
> 4. In 1,000 label permutations on a random graph of this size, the mean was 360.1 and the standard deviation 18.69 (the standard deviation depends on the graph, so it must come from permutations on *your* graph).
> 5. $z = (450 - 360.1)/18.69 = 4.81$: A and B are adjacent more often than expected by chance.
>
> A positive z-score is a statement about arrangement, not about interaction: two cell types that both prefer the same region (for instance both lie in the tumour core) will be "enriched" without touching biologically. Compare the result within the same domain, or include the domain label in the permutation scheme (permute only within domains).

**Co-occurrence** (Squidpy) is the distance-resolved version: for each distance interval it computes the ratio $P(\text{type } B \mid \text{type } A \text{ within } d) / P(\text{type } B)$, which is 1 under independence. It is the right tool when the interaction range matters (paracrine signalling over 50 µm versus contact over 10 µm); neighbourhood enrichment is the right tool when you care only about direct neighbours. All three statistics give p-values that are correct only for the question "is the arrangement non-random given the labels"; they do not account for several samples, which is the subject of Section 10.8.

## 10.6 Deconvolution of spot-based data

Each Visium spot is a small bulk sample. Equation (1) becomes the model of the problem: the expected count of gene $g$ at spot $s$ is a non-negative linear combination of reference profiles,

$$
\mathbb{E}[y_{sg}] = m_s \sum_k \beta_{sk} \mu_{kg}, \qquad \beta_{sk} \ge 0, \tag{7}
$$

with $\mu_{kg}$ the profile of cell type $k$ learned from scRNA-seq, $\beta_{sk}$ the contribution of type $k$ at spot $s$ (the unknown), and $m_s$ a spot-specific scale factor. Figure 27 illustrates the idea.

{{< figure src="images/sc-spatial/deconvolution.jpg" caption="**Fig. 27 | Cell-type deconvolution of spatial spots.** **a**, Reference signatures (mean expression per cell type: T cell, B cell, fibroblast) from scRNA-seq. **b**, The expression observed at a spot is a mixture of the cells it covers, modelled as a weighted sum of the reference signatures. **c**, Estimated cell-type proportions per spot." >}}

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


#### Replicate-level inference across samples and conditions

The unit of replication is the biological sample (patient, animal, or independent section from a different individual). Cells and spots within one sample are correlated through shared genotype, treatment, handling and, in spatial data, through proximity as well. Treating them as independent is **pseudoreplication**, and it inflates significance dramatically ([Zimmerman et al. 2021](https://doi.org/10.1038/s41467-021-21038-1); [Squair et al. 2021](https://doi.org/10.1038/s41467-021-25960-2)). The standard remedy is **pseudobulk**: sum the counts of all cells of one type, in one region, in one sample, and test with a bulk count model (edgeR, DESeq2, limma-voom); [muscat](https://doi.org/10.1038/s41467-020-19894-4) implements this for multi-sample, multi-condition single-cell data and the same logic applies to spatial data once the pseudobulk is defined by (sample, cell type, region or niche).

```python
# adata.obs has: patient, condition, region (domain or niche), cell_type
keep = adata[(adata.obs.cell_type == "T cell") & (adata.obs.region == "tumour_edge")]
pb = (keep.to_df().groupby([keep.obs.patient, keep.obs.condition], observed=True).sum())
# drop pseudobulks built from very few cells (the minimum is a judgement; 10-50 is typical,
# there is no universal value); then edgeR/DESeq2 on `pb` with
# design ~ condition (add ~ batch + condition when samples span several batches)
```

If one patient contributes several sections or regions, add a patient random effect (a mixed model such as limma `duplicateCorrelation` or dreamlet) rather than treating each section as an independent replicate.

> [!NOTE] Worked example: spot-level versus patient-level testing
>
> Gene $g$ is measured in T cells at the tumour edge in 3 patients with condition A and 3 with condition B, 500 cells per patient (3,000 cells in total). The mean log-normalised expression per patient is A: 1.0, 1.4, 1.2 and B: 1.3, 1.7, 1.5; the cell-to-cell standard deviation within a patient is 1.0.
>
> **Cell-level test (wrong).** The group means are 1.2 and 1.5, a difference of 0.3. Treating 1,500 cells per group as independent gives $\mathrm{SE} = \sqrt{1^2/1500 + 1^2/1500} = 0.0365$, so $z = 0.3/0.0365 = 8.22$ and $p \approx 2 \times 10^{-16}$.
>
> **Patient-level test (right).** Within each group, the patient means have a standard deviation of 0.20, so $\mathrm{SE} = \sqrt{0.2^2/3 + 0.2^2/3} = 0.163$ and $t = 0.3/0.163 = 1.84$ on 4 degrees of freedom, $p = 0.14$.
>
> **Why the two differ.** The variance of the patient means (0.04) is mostly between-patient: removing the part due to cell sampling ($1/500 = 0.002$) leaves a between-patient variance of $0.038$. The intra-class correlation is $0.038/(0.038 + 1) = 0.0366$, and the design effect for 500 cells per patient is $1 + (500 - 1) \times 0.0366 = 19.3$. The 1,500 cells of one group therefore carry the information of $1500/19.3 = 78$ independent cells, and even that overstates the case for a group comparison, because the group difference is limited by the 3 patients per arm. A within-patient correlation as small as 0.04 is enough to turn a non-significant difference into $p \approx 10^{-16}$. (Values are invented for illustration.)

Spatial data add a second level. Two regions of one section (tumour edge versus core) are compared *within* a patient, so the patient is a blocking factor: the design is paired, `~ patient + region`, and the replicate is the patient. Never compare regions by testing spots of one section against each other and then call the result a finding about the disease; it is a description of that section. For small studies (3 versus 3), report effect sizes with intervals, accept that power is limited, and treat the result as hypothesis-generating.


## 10.9 Analysis models

Almost every spatial method is one of a few statistical models combined with a spatial graph or kernel. Knowing which one a tool uses tells you what it assumes and where it fails.

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Spatial autocorrelation (Moran's $I$, Geary's $C$) | Stationarity: the same neighbour relation and mean everywhere; a fixed neighbour graph | Fast SVG screening; checking a feature for any spatial structure | Squidpy, Seurat, Voyager | Sensitive to the choice of graph; p-values by permutation ignore cell-type composition; no effect size on a natural scale |
| Point-process statistics (Ripley's $K$/$L$, nearest-neighbour distances) | CSR as the null; a known window and an intensity that is constant | Clustering or avoidance of cells or of one type around another, as a function of distance | Squidpy, spatstat (R) | Edge effects; holes and anatomy violate CSR; cumulative in $r$ |
| Label-permutation tests (neighbourhood enrichment) | Labels exchangeable over cells given the graph | Which cell types are adjacent more than chance | Squidpy, Giotto, CellCharter | Confounded by shared region; no uncertainty across samples |
| Gaussian process (SpatialDE, nnSVG) | Expression is a smooth random field with a stationary kernel plus independent noise | SVG detection with effect size (fraction of spatial variance); length scale per gene | SpatialDE, nnSVG | Normalised, roughly Gaussian response; stationarity; cost cubic in $N$ unless approximated (NNGP) |
| Count GLMM with spatial random effect (SPARK) | Poisson (or NB) counts; a spatial random effect with several kernels | SVG detection directly on counts | SPARK | Slower than score-based tests; kernel choice |
| Kernel-covariance score test (SPARK-X) | Covariance of expression with spatial projection kernels is non-zero under SVG | SVG detection on very large data | SPARK-X | Detects pattern, not scale; calibration varies between datasets |
| Hidden Markov random field / Potts prior (BayesSpace) | Neighbouring units tend to share a domain; each domain has a mean profile | Domain clustering and sub-spot enhancement of Visium | BayesSpace | Smoothness strength is a parameter; $k$ fixed in advance; MCMC cost |
| Graph neural network autoencoder (STAGATE, GraphST, SpaGCN) | Neighbour expression is informative about a unit's latent state | Domain embeddings; denoising | STAGATE, GraphST, SpaGCN | Hyperparameters, seeds; opaque; risk of over-smoothing boundaries |
| Neighbourhood-augmented features + clustering (BANKSY, CellCharter) | A cell is described by its own profile plus an aggregate of its neighbours | Domains and niches from cell-level data at scale | BANKSY, CellCharter | Choice of neighbourhood size or $\lambda$; $k$ for Gaussian mixture |
| Mixture / simulation segmentation (Baysor, ProSeg) | Transcripts of one cell are close in space and share a gene programme | Transcript-to-cell assignment | Baysor, ProSeg | Priors (scale); error propagates to every later step |
| Regression deconvolution (RCTD, cell2location, CARD) | Spot expression is a non-negative mixture of reference profiles; Poisson or NB noise | Cell-type proportions in spots | RCTD, cell2location, CARD | Reference must contain all types; platform effects |
| Optimal transport (PASTE, COMMOT, Tangram, STalign) | A transport plan with a cost combining expression and geometry | Section alignment; communication; mapping scRNA-seq to space | PASTE, COMMOT, Tangram, STalign | Convexity of cost; balanced-mass assumption; size |
| Pseudobulk NB GLM / mixed model | Samples independent, counts negative binomial per sample | Differential expression between conditions with correct replicates | edgeR, DESeq2, limma, muscat, dreamlet | Needs enough samples; small groups have little power |

**Which model when.** For a first look at any gene, use Moran's $I$. When you need an effect size or a length scale, use a Gaussian-process model, and use the NNGP approximation (nnSVG) once there are more than a few thousand locations; use SPARK-X when the data have hundreds of thousands. For domains, start with a method matched to the data type: a Potts prior or a graph network for Visium, and neighbourhood-augmented clustering for cell-level data. For cell–cell arrangement, point-process and permutation statistics answer different questions: use $L(r)$ for the scale of clustering and neighbourhood enrichment for adjacency, and restrict both to one domain if the cell types follow anatomy. Whenever the question concerns difference between conditions, switch to the pseudobulk model, whatever method found the region or cell type, because none of the spatial models above knows about the patient.

## 10.10 Research directions and applications

### 10.10.1 Research directions

- **Calibrated SVG and neighbourhood tests.** Most SVG methods are poorly calibrated ([Li et al. 2025](https://doi.org/10.1186/s13059-025-03731-2)), and neighbourhood enrichment ignores between-sample variation. Models that combine spatial random effects with sample-level random effects, so that p-values are valid across a cohort, are the main open problem.
- **Cell-type-specific spatial variation.** Genes that change with position inside one cell type (a state gradient from tumour edge to core) are more informative than marker lists, and the field has only begun to benchmark them ([Yan et al. 2025](https://doi.org/10.1038/s41467-025-56080-w); [Yao et al. 2026](https://doi.org/10.1093/bib/bbag190)).
- **Segmentation as a modelled quantity.** Rather than one hard boundary, probabilistic methods such as ProSeg ([Jones et al. 2025](https://doi.org/10.1038/s41592-025-02697-0)) provide transcript assignment with uncertainty, and benchmarks show that the choice matters downstream ([Martinez-de-Morentin et al. 2026](https://doi.org/10.1038/s41592-026-03272-x)). Propagating segmentation uncertainty into clustering and testing is still rare.
- **Foundation models with spatial context.** Nicheformer, a transformer pretrained on about 57 million dissociated and 53 million spatially resolved cells, learns representations that capture spatial context and can predict the niche of dissociated cells ([Tejada-Lapuerta et al. 2025](https://doi.org/10.1038/s41592-025-02814-z)). Apply the baseline rule of Section 11 (mistake 10): compare against PCA plus a neighbourhood-composition vector before trusting any embedding.
- **Many sections and three dimensions.** Alignment (PASTE, STalign), whole-organism atlases with array-based sequencing at cellular resolution (for example the Stereo-seq atlas of mouse organogenesis, [Chen et al. 2022](https://doi.org/10.1016/j.cell.2022.04.003)) and cohort-scale designs make the sample-level replicate statistics above essential.

### 10.10.2 Applications

- **Tumour microenvironment mapping.** Cellular neighbourhoods defined from multiplexed protein imaging in colorectal cancer were associated with coordinated antitumour immunity at the invasive front ([Schürch et al. 2020](https://doi.org/10.1016/j.cell.2020.07.005)). A study that integrated single-cell, spatial and in situ (Xenium) data mapped the breast-cancer microenvironment at high resolution ([Janesick et al. 2023](https://doi.org/10.1038/s41467-023-43458-x)). With better segmentation, CXCL13-expressing CD8 T cells in renal cell carcinoma were shown to lie closer to tumour cells than CXCL13-negative T cells ([Jones et al. 2025](https://doi.org/10.1038/s41592-025-02697-0)).
- **Predicting immunotherapy response from tissue architecture.** Tertiary lymphoid structures and B-cell-rich regions have been associated with better survival and checkpoint-inhibitor response in melanoma and sarcoma ([Cabrita et al. 2020](https://doi.org/10.1038/s41586-019-1914-8); [Petitprez et al. 2020](https://doi.org/10.1038/s41586-019-1906-8)). These are the kind of spatial features (presence, size and composition of a niche) that neighbourhood and domain methods can quantify in cohorts, but each has to be validated in a prospective setting before clinical use.
- **Tissue injury and repair.** A spatial multi-omic map of human myocardial infarction integrated single-nucleus and spatial data to chart tissue zones after injury ([Kuppe et al. 2022](https://doi.org/10.1038/s41586-022-05060-x)).
- **Asia and Southeast Asia.** No verified spatial-transcriptomics cohort from Vietnam was found (December 2026), and none is claimed here. The relevance for Vietnamese populations is indirect but real: deconvolution and label transfer depend on a reference from the same tissue, and a reference from a different population may not represent the cell states present; locally generated references are therefore a prerequisite for applying the methods of this chapter to Vietnamese cohorts.

## 10.11 Exercises

1. A gene has a squared-exponential covariance with $\ell = 150$ µm, $\sigma_s^2 = 0.8$ and $\sigma_n^2 = 0.2$. What are the FSV and the correlation between two spots 150 µm apart?
<details><summary>Answer</summary>

$\mathrm{FSV} = 0.8/(0.8 + 0.2) = 0.8$. At $d = \ell = 150$: $k = \exp(-150^2/(2 \times 150^2)) = \exp(-0.5) = 0.6065$. The covariance is $0.8 \times 0.6065 = 0.485$ and the variance of each spot is $1.0$, so the correlation is 0.485. At $d = 300$ (twice the length scale), $k = \exp(-2) = 0.135$ and the correlation is $0.8 \times 0.135 = 0.108$.
</details>

2. Four cells lie at $(0,0)$, $(1,0)$, $(0,1)$ and $(9,9)$ in a window of area $A = 100$. Compute $\hat{K}(2)$ and compare it with CSR. Which direction does the edge effect push it?
<details><summary>Answer</summary>

Pairs within 2: $(0,0)$–$(1,0)$ (1), $(0,0)$–$(0,1)$ (1), $(1,0)$–$(0,1)$ ($\sqrt{2} = 1.41$): 3 unordered pairs, 6 ordered. $n(n-1) = 12$. $\hat{K}(2) = (100/12) \times 6 = 50$. CSR gives $\pi \times 4 = 12.57$: the pattern is clustered at 2 units ($L(2) = \sqrt{50/\pi} = 3.99$, so $L - r = 1.99$). Points near the border of the window have part of their disc outside it, so uncorrected $\hat{K}$ is biased downwards; the corrected value would be somewhat higher.
</details>

3. A neighbourhood-enrichment test between cell types A and B returns $z = 5$ in a section where both cell types are found only in the tumour core. A colleague concludes that A and B interact. What would you check, and what analysis would you run next?
<details><summary>Answer</summary>

Both types occupy the same region, so adjacency follows from the region and is not evidence of interaction. First confirm this by mapping the two types and the domain labels. Then repeat the permutation test *within* the core only (permute labels among the cells of the domain) and see whether $z$ remains clearly positive; use co-occurrence versus distance to see whether the attraction is at contact range (below about 20 µm) or at tissue scale. To make a claim about a disease, the result must be summarised per patient (for instance the z-score or the co-occurrence ratio at 20 µm per section) and compared across patients as in Section 10.8, not across cells.
</details>

4. In the pseudobulk example of Section 10.8, suppose each patient had 2,000 cells instead of 500, with the same between-patient variance (0.038) and within-patient SD of 1.0. Compute the new patient-mean variance, the t statistic if the means are unchanged, and say whether more cells per patient help.
<details><summary>Answer</summary>

The variance of a patient mean is $0.038 + 1/2000 = 0.0385$; the SD is about 0.196, close to the 0.20 before, so with the same observed means $t$ is essentially unchanged (about 1.8, $p \approx 0.14$). Adding cells per patient reduces only the cell-sampling part (0.002 to 0.0005) and cannot shrink the between-patient variance; only more patients can. Sequencing or segmenting more cells is useful for resolving rare types, not for gaining power in a group comparison.
</details>
