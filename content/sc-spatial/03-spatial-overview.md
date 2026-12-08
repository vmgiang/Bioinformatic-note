---
title: "3. Spatial transcriptomics: three families and sample preparation"
linkTitle: "3. Spatial families and samples"
weight: 3
math: true
prev: /sc-spatial/02-single-cell-technology
next: /sc-spatial/04-visium
---

Spatial transcriptomics answers the question that scRNA-seq leaves open: which cell sits next to which, and how does expression change with position in the tissue? There are dozens of platforms, but all belong to three families with three kinds of trade-off. Once these are clear, the specification sheet of any new product is quick to read.

## 3.1 Three families

{{< figure src="images/sc-spatial/taxonomy.png" caption="**Fig. 10 | The three families of spatial transcriptomics.** Sequencing-based methods (spot or bead arrays, high-density grids, microfluidic barcoding) measure the whole transcriptome with no panel to choose, but their unit, a spot or bin, is not a cell. Imaging-based methods (direct hybridisation, padlock probes with rolling-circle amplification, whole-transcriptome imaging) give coordinates for each RNA molecule but are panel-bound, except CosMx WTx and Atera, and need cell segmentation. Region-of-interest methods (GeoMx DSP, laser capture microdissection) give one deep profile per region without cell-level resolution. Spot sizes and pitches follow vendor documentation and the original papers. Schematic." >}}

**Sequencing-based (sST).** The slide is covered with oligos carrying a **spatial barcode**: each position on the slide has a barcode of known coordinates. RNA (or probes hybridised to RNA) from the tissue section is captured in place and tagged with the barcode of that position, and everything is then sequenced as an ordinary library. Coordinates are recovered by looking up the barcode. The great advantage is that the whole transcriptome is measured with no gene preselection. The drawback is that the measurement unit is set by the slide and does not follow cell boundaries: a Visium spot covers several cells, while a 2 µm square in Visium HD is a fragment of one cell.

**Imaging-based (iST).** RNA never leaves the tissue. Fluorescent probes hybridise to target RNAs in the section, a microscope images many rounds, and each gene is recognised by an optical code across the rounds. The result is the coordinates of each RNA molecule with sub-micrometre precision. The traditional limits are a preselected gene panel (hundreds to a few thousand genes) and the need to draw cell boundaries on the image (**cell segmentation**) to obtain a cell × gene matrix, a step with errors of its own. In 2025–2026, CosMx WTx and Atera extended this family to the whole transcriptome.

**ROI-based.** The user selects a few regions of interest on the section and each region yields a deep profile, like a small bulk sample with an address. GeoMx DSP is the main example. It suits questions in which the regions to compare are already known (tumour core versus margin) but gives no continuous map.

Four quantities always trade off against each other: the number of genes measured, the spatial resolution, the sensitivity (the fraction of real molecules detected) and the tissue area measured per run. No platform maximises all four.

## 3.2 Real sizes: spots, grid squares and cells

A typical mammalian cell is about 10 µm across (lymphocytes are smaller, hepatocytes and neurons larger). Figure 11 draws three kinds of measurement on the same simulated tissue, to scale.

{{< figure src="images/sc-spatial/scale-geometry.png" caption="**Fig. 11 | Three spatial technologies measuring the same tissue, drawn to scale.** Simulated tissue of 10-µm cells of three types. **a**, Visium spots of 55 µm diameter on a hexagonal lattice with 100-µm centre spacing, over a 500 × 430 µm area; the red box is enlarged in **b** and **c**. **b**, The Visium HD grid of 2-µm squares (thin lines) and 8-µm bins (bold lines). **c**, Xenium-like data: single transcripts (dots, coloured by gene) inside cell boundaries. Cell and transcript positions are simulated; spot size, pitch and grid follow vendor specifications." >}}

> [!NOTE] Worked example: how much of the tissue does Visium measure?
>
> Spots sit on a hexagonal lattice with centre spacing $d = 100$ µm. Each spot "owns" a hexagonal cell of area $\frac{\sqrt{3}}{2} d^2 = 0.866 \times 10{,}000 = 8{,}660$ µm². The spot itself is a circle of diameter 55 µm, area $\pi \times 27.5^2 \approx 2{,}376$ µm². Coverage is $2{,}376 / 8{,}660 \approx 27\%$, so about 73% of the tissue lies between spots and is not measured. Visium HD removes the gaps with a continuous grid of squares.

**Code: check the lattice arithmetic on a real slide.** The block reads the spot table of a public Visium section (Section 3.10) and recomputes the area figures above; it ran in seconds with pandas 3.0.

```python
import numpy as np, pandas as pd

pos = pd.read_csv("data/ln/spatial/tissue_positions_list.csv", header=None,
                  names=["barcode", "in_tissue", "array_row", "array_col", "px_row", "px_col"])
cell = np.sqrt(3) / 2 * 100**2                    # um^2 owned by one spot (100 um pitch)
spot = np.pi * 27.5**2                            # um^2 inside one 55-um spot
print(len(pos), int(pos.in_tissue.sum()))         # spots on the slide, spots under tissue
print(round(len(pos) * cell / 1e6, 1), "mm^2 lattice;", round(spot / cell, 3), "fraction measured")
```

For the human lymph node section the output is `4992 4035`, then `43.2 mm^2 lattice; 0.274 fraction measured`. The lattice of 4,992 spots covers 43.2 mm², close to the 6.5 × 6.5 mm = 42.25 mm² capture area, and the measured fraction of 27.4% matches the 27% above. The 4,035 spots under tissue own 34.9 mm² of tissue footprint but measure only 9.6 mm² of it.


> [!NOTE] Worked example: how many Visium HD squares make one cell?
>
> A 10 µm cell has a cross-section of $\pi \times 5^2 \approx 78.5$ µm². A 2 µm square has an area of 4 µm², so the cell covers about $78.5 / 4 \approx 20$ squares. An 8 µm bin has an area of 64 µm², roughly one cell, but the grid is not aligned to cells: a bin usually contains parts of two or three neighbouring cells. The 8 µm bin is therefore a convenient unit for a first look; cell-level data require grouping the 2 µm squares by cell boundaries (Sections [4.3]({{< relref "/sc-spatial/04-visium.md#43-visium-hd" >}}) and [10.3]({{< relref "/sc-spatial/10-spatial-analysis.md#103-cell-segmentation" >}})).

## 3.3 Sample preparation for spatial assays

A spatial sample is a thin tissue section on a glass slide. There are two ways to preserve tissue, and the choice decides which chemistry can be used.

**Fresh frozen (FF).** Fresh tissue is snap-frozen, embedded in OCT and cut on a cryostat, usually at 10 µm. RNA is relatively intact, so poly(A)-capture chemistry works. RNA quality is checked by the RNA integrity number (RIN); a common recommendation for poly(A) chemistry is a RIN of 7 or higher.

**FFPE.** Tissue is fixed in formalin and embedded in paraffin, cut at about 5 µm, then deparaffinised and **decrosslinked** before the assay. FFPE is the standard archival format in hospitals, which opens very large retrospective clinical cohorts. RNA in FFPE is fragmented, so quality is measured by DV200, the percentage of RNA fragments longer than 200 nucleotides; a commonly used threshold is above about 30%. Because the RNA is fragmented, FFPE assays use short probes that hybridise directly to the RNA instead of capturing poly(A) tails.

Several practical points directly affect analysis.

- **Histology images.** The section is usually stained (H&E or fluorescence) and imaged before or after the assay. The image is used to register coordinates, for pathologist annotation, and increasingly to segment nuclei or to train models that predict expression from morphology.
- **Tissue microarrays (TMAs).** Many small tissue cores from many patients are arrayed on one slide. This is how sample numbers are increased on platforms priced per slide, and a natural way to spread comparison groups across one run.
- **Adjacent sections.** Two sections 5–10 µm apart cover almost the same tissue region but not the same cells. Running different platforms on adjacent sections (Visium HD next to Xenium, for example) is a common cross-validation design; aligning the two sections is discussed in Section [10.7]({{< relref "/sc-spatial/10-spatial-analysis.md#107-integration-with-scrna-seq-and-alignment-of-sections" >}}).
- **A section is a 2D cut through 3D tissue.** A 5 µm section cuts through only part of each cell; one cell's nucleus can sit on top of another cell's cytoplasm. Every assignment of transcripts to cells is limited by this geometry.

> [!WARNING] Caution: a slide is a batch
>
> Each slide and each instrument run is a batch. Putting all disease samples on slide A and all controls on slide B recreates exactly the confounded design of Fig. 6. Spatial data add one more layer: position on the slide. Edge effects in the capture area, folded tissue and detached regions should be recorded at the bench so they can be excluded during analysis.


## 3.4 Spatial proteomics: CODEX, imaging mass cytometry and MIBI

The three families above all read RNA. A fourth kind of spatial assay reads **protein**, with antibodies, and it is often the better choice when the question is about cell phenotype rather than transcription. The principle is always the same: antibodies carrying a detectable tag bind their targets in the section, the tag is read at every pixel, and the result is an image stack with one channel per protein. Cells are then segmented on the image and the channel intensities are summed per cell, giving a cell × protein table, which is analysed much like flow or mass cytometry data but with coordinates.

| Method | Tag and readout | Typical plex | Lateral resolution | Notes |
|---|---|---|---|---|
| CODEX / PhenoCycler ([Goltsev et al. 2018](https://doi.org/10.1016/j.cell.2018.07.010)) | Antibodies carry DNA barcodes; fluorescent reporter oligos are hybridised, imaged and removed in cycles | Tens of markers (commonly 40–60); about 3 markers per cycle plus a nuclear stain | Optical, set by the objective and camera (a few tenths of a micrometre per pixel) | Fluorescence microscope, whole-slide areas, fast per cycle; repeated cycles can damage fragile tissue |
| Imaging mass cytometry, IMC ([Giesen et al. 2014](https://doi.org/10.1038/nmeth.2869)) | Antibodies carry metal isotopes; a UV laser ablates the section pixel by pixel and the plume goes to a time-of-flight mass spectrometer | About 40 channels in common practice | About 1 µm (the laser spot) | No spectral overlap, no autofluorescence; slow, destructive, small regions of interest |
| MIBI ([Angelo et al. 2014](https://doi.org/10.1038/nm.3488)) | Metal-tagged antibodies; a primary ion beam releases secondary ions that are read by a time-of-flight analyser | Tens of markers, similar to IMC | Sub-micrometre to about 1 µm depending on beam settings | Beam scanning, FFPE-compatible; small fields of view |

**Why cyclic imaging and mass-based imaging both exist.** Fluorescence has a hard limit of about four to five colours per round because emission spectra overlap, so CODEX gets its plex by repeating rounds. With $m$ markers and $r$ reporter colours per cycle (the nuclear stain takes one channel in every cycle), the number of cycles is $\lceil m / r \rceil$. Mass-tag methods avoid the problem because isotope masses are well separated, but they pay with acquisition time and tissue destruction.

> [!NOTE] Worked example: cycles for CODEX and acquisition time for IMC
>
> *CODEX.* A 40-marker panel with 3 reporter colours per cycle needs $\lceil 40/3 \rceil = 14$ cycles; a 50-marker panel needs 17; a 60-marker panel needs 20. Each cycle is a full hybridise–image–strip round, so panel size converts directly into days of instrument time and into cumulative tissue stress.
>
> *IMC.* Take a 1 mm × 1 mm region at 1 µm per pixel: $1000 \times 1000 = 10^6$ pixels. If the laser fires at an assumed 200 pixels per second, acquisition takes $10^6 / 200 = 5{,}000$ s $\approx 83$ min. A 500 µm × 500 µm region ($2.5 \times 10^5$ pixels) takes about 21 min. The slow rate is why IMC is used on selected regions of interest, and why tissue microarrays of many small cores are popular in IMC studies.

**Protein or RNA? A decision rule.** Choose a protein panel when (i) the cell types of interest are defined by surface or nuclear markers that RNA captures poorly (CD3, CD8, PD-1 and other immune checkpoints, phospho-epitopes), (ii) you have a defined list of 40–60 targets and good validated antibodies, (iii) you need whole-slide cell maps with a robust, mature segmentation workflow, or (iv) the readout of interest is protein-level, such as a therapeutic target. Choose RNA when (i) the question is discovery (unknown programmes, rare states), (ii) the genes of interest have no good antibody, (iii) you need isoform- or variant-level information, or (iv) you want to integrate with an scRNA-seq atlas. mRNA and protein levels correlate only moderately across genes, so a missing transcript does not imply a missing protein and vice versa; the two readouts are complementary rather than interchangeable. In practice, many studies run a protein panel and an RNA assay on adjacent sections (Section 3.3) or use a method that reads both on one section (Section 3.5).

**Pitfalls.** Antibody validation per tissue and per fixation is the main source of error: a clone that works for flow cytometry may fail on FFPE. Segmentation errors cause lateral spillover, where a bright marker from one cell appears to be expressed in its neighbour; the standard defence is to examine marker co-occurrence that is biologically impossible (for example CD3 and an epithelial cytokeratin on one cell) and to use the nuclear compartment for nuclear markers. Batch effects across slides and runs are as strong as in any other assay (the caution in Section 3.3 applies).

## 3.5 Spatial multi-omics: chromatin, histones, protein and RNA on one section

Spatial multi-omics measures a second layer on the same section, so the layers share exact coordinates and no alignment between sections is needed.

- **Spatial ATAC-seq.** The tissue section is treated with Tn5 transposase loaded with adaptors, and the accessible chromatin fragments are tagged with barcodes of known position. [Deng et al. 2022](https://doi.org/10.1038/s41586-022-05094-1) used microfluidic barcoding to map chromatin accessibility in mouse and human tissues, and [Llorens-Bobadilla et al. 2023](https://doi.org/10.1038/s41587-022-01603-9) captured open chromatin on a slide with spot-array chemistry (the "solid-phase" spatial ATAC approach). Each pixel yields far fewer fragments than an RNA pixel yields UMIs, so the data are extremely sparse and analysis is done on peaks or on co-accessibility summaries.
- **Spatial CUT&Tag and CUT&Tag–RNA.** Antibodies against a histone modification (H3K27me3, H3K27ac, H3K4me3) guide Tn5 to the modified nucleosomes in the tissue, so the readout is the epigenetic state at each pixel ([Deng et al. 2022](https://doi.org/10.1126/science.abg7216)). [Zhang et al. 2023](https://doi.org/10.1038/s41586-023-05795-1) co-profiled chromatin (ATAC-seq or CUT&Tag) and the transcriptome on the same section, which lets one ask whether a region that gains an active mark also gains expression.
- **DBiT-seq and its variants.** Deterministic barcoding in tissue (DBiT-seq; [Liu et al. 2020](https://doi.org/10.1016/j.cell.2020.10.026)) lays two sets of parallel microfluidic channels across the section at right angles; each channel delivers a different barcode. A pixel is the crossing of channel $i$ of the first set and channel $j$ of the second, so its address is the barcode pair $(A_i, B_j)$, and two layers (mRNA and a panel of antibody-derived tags) can be barcoded in the same flow. Spatial-CITE-seq extends this to protein: [Liu et al. 2023](https://doi.org/10.1038/s41587-023-01676-0) mapped high-plex protein together with the whole transcriptome at cellular resolution.

> [!NOTE] Worked example: pixels and area of a microfluidic barcoding grid
>
> With $n$ channels per direction of width $w$, the grid has $n^2$ pixels and covers $(n w)^2$. For $n = 50$ and $w = 50$ µm: 2,500 pixels over a $2.5 \times 2.5$ mm area (6.25 mm²), i.e. 2,500 barcode pairs for a pixel of 50 µm, similar to a Visium spot (diameter 55 µm, area $\pi \times 27.5^2 \approx 2{,}376$ µm²). For $n = 100$ and $w = 10$ µm: 10,000 pixels over $1.0 \times 1.0$ mm, a 10 µm pixel of about cell size but covering only 1 mm². Resolution and field of view therefore trade off directly through the number of channels the chip can carry.

**Choosing a multi-omic method.** Use a chromatin method when the question is regulatory (which enhancers are active in a tissue domain), and an RNA-plus-protein method when phenotype and function are the question. Expect lower sensitivity per pixel than single-modality assays and plan sequencing accordingly. Most of these methods are specialised protocols, not commercial kits, so reproducibility across labs is still being established.

## 3.6 Analysis models

The statistical and machine-learning models used for spatial data fall into a few families. Later chapters give each in detail; this table is a map.

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Negative binomial GLM | Counts are overdispersed Poisson, mean depends on covariates (cell or spot size, condition) | Differential expression, spatial regression | glmGamPoi, DESeq2 on pseudobulk, scvi-tools | Ignores spatial correlation unless coordinates are modelled |
| Gaussian process | Expression varies smoothly in space with a chosen kernel | Spatially variable genes | SpatialDE, SPARK | Cost grows with the number of units; kernel choice matters |
| Moran's I / Geary's C | Spatial autocorrelation on a neighbour graph | Fast screening of spatially variable genes | Squidpy, Giotto | Depends on graph definition; no model of noise |
| Markov random field / hidden Markov | A unit's domain label is likely to equal its neighbours' | Spatial domain detection | BayesSpace, Giotto HMRF | Fixed number of domains; assumes homogeneous smoothing |
| Graph neural network or graph autoencoder | Local neighbourhood structure carries signal | Domain detection, imputation, integration | STAGATE, SpaGCN | Sensitive to hyperparameters; hard to interpret |
| Deconvolution (NNLS, NB regression, hierarchical Bayes) | A unit is a non-negative mixture of reference cell-type profiles | Spot-based data (Visium) | RCTD, cell2location, SPOTlight | Needs a matched reference; reference mismatch biases proportions |
| Cell segmentation network (CNN, transformer) | Nuclei or membranes are visible in an image channel | Imaging-based RNA, protein, H&E | Cellpose, StarDist, Mesmer | Errors propagate to every downstream result |
| Marker-based or unsupervised clustering of cell × protein tables | Arcsinh-transformed intensities separate phenotypes | Spatial proteomics | FlowSOM, PhenoGraph | Spillover from neighbours creates false double-positives |
| Joint latent-variable models | Shared factors explain several modalities | Spatial multi-omics integration | MultiVI, totalVI, MOFA+ | Different noise structures per modality; sparse ATAC layers |

**Which model when.** Start with a count model (negative binomial) for any testing problem and add spatial structure only if the question is spatial; use Gaussian processes or Moran's I to ask which genes are spatially structured; use MRF or graph models to cut a section into domains; use deconvolution only for units larger than a cell; and use image-based segmentation plus per-cell tables for imaging data of any modality. Never cluster a protein table on raw intensities: transform first.

**Code: spatially variable genes with Moran's I.** Build a neighbour graph from the spot grid, then compute Moran's I for each gene with squidpy 1.8 (permutation $p$-values, Benjamini-Hochberg correction). The block ran on the 500 most variable genes of the lymph-node section of Section 3.10 (4,035 spots) in about 2 minutes on 2 cores, with `n_perms=100`; use more permutations and all genes for a real analysis.

```python
import scanpy as sc, squidpy as sq

adata = sq.read.visium("data/ln", counts_file="V1_Human_Lymph_Node_filtered_feature_bc_matrix.h5")
adata.var_names_make_unique()
sc.pp.normalize_total(adata, target_sum=1e4); sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=500)
sq.gr.spatial_neighbors(adata, coord_type="grid", n_neighs=6)       # hexagonal lattice: 6 neighbours
genes = adata.var_names[adata.var["highly_variable"]]
sq.gr.spatial_autocorr(adata, mode="moran", genes=genes, n_perms=100, n_jobs=1, seed=0)
print(adata.uns["moranI"].head(5)[["I", "pval_norm_fdr_bh"]])
```

The top five genes were `IGHG2` ($I = 0.66$), `CR2` (0.60), `MT-CO3` (0.58), `IGLC1` (0.54) and `CXCL13` (0.54), all with adjusted $p$ near 0. Immunoglobulin genes and the follicle-associated `CR2` and `CXCL13` mark B-cell zones, which is the structure expected in a lymph node; a mitochondrial gene in the list is a reminder that Moran's I also detects spatial gradients of capture efficiency or cell density, not only gene-specific programmes.

**Code: neighbourhood enrichment on an imaging dataset.** For imaging data the unit is a cell with coordinates and a cluster label. Squidpy ships a MIBI-TOF dataset (3,309 cells, 36 protein markers; already processed, so the intensities are scaled and need no further transform):

```python
import squidpy as sq

adata = sq.datasets.mibitof()                                       # downloads 20 MB on first call
sq.gr.spatial_neighbors(adata, coord_type="generic", n_neighs=10)   # kNN graph on cell centroids
sq.gr.nhood_enrichment(adata, cluster_key="Cluster", n_perms=200, seed=0)
z = adata.uns["Cluster_nhood_enrichment"]["zscore"]                 # cluster x cluster z-scores
```

On this dataset the object has 8 clusters; the diagonal of the $z$-score matrix (a cluster next to cells of its own kind) was largest for `Epithelial` (30.5), `Imm_other` (20.3), `Tcell_CD4` (14.0) and `Tcell_CD8` (12.8), and smallest for `Myeloid_CD11c` (8.2) and `Myeloid_CD68` (7.0), run with 200 permutations (the first call compiles numba code and took several minutes on 2 cores). Positive diagonal values mean that cells of a type cluster together more than expected under random label permutation.


## 3.7 Research directions and applications

### 3.7.1 Research directions

- **Whole-transcriptome imaging and subcellular maps.** CosMx WTx and Atera (Section 3.1) remove the panel limit of imaging methods; the open question is how sensitivity per gene compares with sequencing methods and how well the data support cell-level inference.
- **Same-section multi-omics at scale.** Protein plus RNA, and chromatin plus RNA, on one section (Section 3.5) turn the problem of aligning adjacent sections into a data-integration problem with known coordinates.
- **Benchmarks on adjacent sections.** Running several platforms on serial sections of the same block (Section 3.3) is becoming the standard way to compare sensitivity and specificity, for example Xenium 5K against Visium HD ([Long et al. 2025](https://doi.org/10.1186/s13046-025-03479-4)).
- **Segmentation-free analysis.** Methods that model submicron data directly, such as FICTURE ([Si et al. 2024](https://doi.org/10.1038/s41592-024-02415-2)), sidestep cell boundaries.

### 3.7.2 Applications

- **Tumour microenvironment.** Protein panels map immune checkpoint expression and the spatial relationship of T cells to tumour cells, which is the clinical question behind most CODEX and IMC studies; RNA assays map tumour programmes and stromal states.
- **FFPE archives.** The ability to use hospital FFPE blocks (Section 3.3) with probe-based sequencing or protein imaging opens retrospective cohorts with outcome data; this is the translational route to biomarker discovery.
- **Regulatory biology of tissues.** Spatial chromatin methods are used on developing tissues, where domains change faster than a cell atlas can resolve.
- **Asia and Vietnam.** No verified Vietnam-specific spatial-proteomics or spatial multi-omics dataset is cited here, because none could be confirmed at the time of writing.

## 3.8 Exercises

<details>
<summary>Exercise 3.1. A CODEX panel has 48 markers and 4 reporter colours per cycle, one of which is always the nuclear stain. How many cycles?</summary>

Three markers per cycle are available (4 colours minus the nuclear stain). Cycles $= \lceil 48/3 \rceil = 16$. If the nuclear stain is not counted against the reporters, it would be $\lceil 48/4 \rceil = 12$; the first reading is the one used in Section 3.4.
</details>

<details>
<summary>Exercise 3.2. An IMC region is 700 µm × 400 µm at 1 µm per pixel and 200 pixels per second. How long does acquisition take?</summary>

Pixels $= 700 \times 400 = 280{,}000$. Time $= 280{,}000 / 200 = 1{,}400$ s, which is about 23 min.
</details>

<details>
<summary>Exercise 3.3. You want to know whether PD-1-positive T cells sit next to tumour cells in FFPE archive samples, and also whether tumour cells share a transcriptional programme. Which assays do you pick, and why?</summary>

A protein panel (CODEX or IMC) answers the first question: PD-1, CD3 and a tumour marker are well-validated antibody targets and the readout is a cell map. For the second question, an RNA assay is needed: Visium HD (probe-based, FFPE) or an imaging panel. Run them on adjacent sections (Section 3.3), or choose a co-profiling method, and register the sections before comparing.
</details>


## 3.9 Public datasets for spatial data

The squidpy loaders download a pre-processed copy from `exampledata.scverse.org` on first use; file sizes are those of the servers' headers (December 2026).

| Dataset | Accession or loader | What it is | Size | Good for |
|---|---|---|---|---|
| Visium human lymph node | 10x Genomics `V1_Human_Lymph_Node`; `sq.datasets.visium("V1_Human_Lymph_Node")` | Visium v1 section: 4,992 spots, 4,035 under tissue | 31 MB matrix + 8 MB spatial archive | Spot-level QC, deconvolution, spatially variable genes (Section 3.10) |
| Visium mouse brain, H&E | `sq.datasets.visium_hne_adata()` | Pre-processed coronal brain section, 2,688 spots × 18,078 genes | 329 MB | Spatial domains with strong anatomy |
| MERFISH hypothalamic preoptic region | `sq.datasets.merfish()`; [Moffitt et al. 2018](https://doi.org/10.1126/science.aau5324) | 73,655 cells × 161 genes with coordinates | 52 MB | Imaging-based RNA at cell resolution; neighbourhood statistics |
| MIBI-TOF | `sq.datasets.mibitof()` | 3,309 cells × 36 protein markers, with cluster labels (Hartmann et al., cited in the squidpy documentation) | 20 MB | Spatial proteomics; neighbourhood enrichment |
| Imaging mass cytometry, breast cancer | `sq.datasets.imc()`; [Jackson et al. 2020](https://doi.org/10.1038/s41586-019-1876-x) | Subset of 4,668 cells × 34 markers | 1.6 MB | Smallest working example of cell × marker data |
| Slide-seqV2 | `sq.datasets.slideseqv2()`; [Stickels et al. 2021](https://doi.org/10.1038/s41587-020-0739-1) | 41,786 beads × 4,000 genes | 264 MB | Near-cellular bead arrays; sparsity at 10 µm |

Visium CytAssist and Visium HD datasets are listed in Section 4.13.

## 3.10 Try it on real data

**Question.** Does a public Visium section follow the geometry of Section 3.2, and which genes are spatially structured? This is the workflow of Sections 3.2 and 3.6 on one slide.

**Dataset.** 10x Genomics Visium v1, human lymph node (`V1_Human_Lymph_Node`, Space Ranger 1.1.0 release): 4,992 spots on the slide, 4,035 under tissue. Downloads: 31 MB filtered matrix and 8 MB spatial archive (the 100+ MB tissue image is not needed).

```bash
B=https://cf.10xgenomics.com/samples/spatial-exp/1.1.0/V1_Human_Lymph_Node
mkdir -p data/ln && cd data/ln
wget $B/V1_Human_Lymph_Node_filtered_feature_bc_matrix.h5 $B/V1_Human_Lymph_Node_spatial.tar.gz
tar xzf V1_Human_Lymph_Node_spatial.tar.gz && cd ../..   # creates spatial/ with tissue_positions_list.csv
```

**Environment.** Python 3.13, scanpy 1.13, squidpy 1.8.4 (`pip install scanpy squidpy`). The first import of scanpy is slow on a fresh machine (compilation of numba functions); measured runs here took about 1 minute for the geometry block and about 2 minutes for Moran's I on 2 shared cores.

**Step 1: geometry.** Run the block of Section 3.2. Expected: `4992 4035` and `43.2 mm^2 lattice; 0.274 fraction measured`.

**Step 2: depth and spatial structure.** Run the Moran's I block of Section 3.6. To report per-spot depth as well, insert these two lines right after `adata.var_names_make_unique()`, before normalisation:

```python
sc.pp.calculate_qc_metrics(adata, inplace=True)       # on raw counts
print(adata.obs[["total_counts", "n_genes_by_counts"]].median())
```

**Sanity check.** The median spot had 20,239 UMIs and 5,999 genes: far deeper than a single droplet cell (6,628 UMIs in the PBMC example of Section 2.10), because a spot pools several cells. The top Moran's I values were 0.54 to 0.66 for immunoglobulin genes, `CR2` and `CXCL13`; values near 0 would indicate no spatial structure.
