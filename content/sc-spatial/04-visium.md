---
title: "4. Visium and Visium HD"
linkTitle: "4. Visium and Visium HD"
weight: 4
math: true
prev: /sc-spatial/03-spatial-overview
next: /sc-spatial/05-xenium
---

Visium from 10x Genomics is the most widely used sequencing-based spatial platform, and the data type for which most classical spatial methods were written. This section covers the standard version (55 µm spots), the HD version (2 µm grid), the Space Ranger pipeline and the limitations to keep in mind.

## 4.1 Principle: an oligo array with known coordinates

The original idea of Ståhl and colleagues ([Ståhl et al. 2016](https://doi.org/10.1126/science.aaf2403)) was to print on a glass slide an array of spots, each coated with oligos carrying a unique barcode of known position. A tissue section is placed on top; RNA diffuses down vertically and is captured by the oligos directly beneath. After sequencing, the barcode tells which spot each read came from. Figure 12 shows the Visium slide and the CytAssist workflow.

{{< figure src="images/sc-spatial/visium.jpg" caption="**Fig. 12 | The Visium platform.** **a**, A 6.5 × 6.5-mm capture area of 55-µm spots (100 µm centre to centre), each covering about 1–10 cells; each spot carries oligonucleotides with a Read 1 adapter, a 16-nt spatial barcode, a 12-nt UMI and poly(dT). **b**, The probe-based CytAssist workflow for FFPE tissue: H&E imaging, probe hybridisation and ligation, transfer of the probes to the Visium slide, library preparation and sequencing, and mapping of reads back to spot positions. Specifications from 10x Genomics documentation." >}}

## 4.2 Standard Visium

**Spot geometry.** A 6.5 × 6.5 mm capture area holds 4,992 spots (usually rounded to 5,000) on a hexagonal lattice, with a spot diameter of 55 µm and a centre spacing of 100 µm. The 11 × 11 mm capture area holds 14,336 spots ([10x Genomics: Visium sequencing](https://www.10xgenomics.com/support/cytassist-spatial-gene-expression/documentation/steps/sequencing/sequencing-requirements-for-visium-cyt-assist-spatial-gene-expression-for-ffpe)). Depending on cell density, a spot lies under one to more than ten cells. The consequence for analysis is that a spot profile is a mixture of several cells, possibly of different types, and the central problem of Visium data is **deconvolution** (Section [10.6]({{< relref "/sc-spatial/10-spatial-analysis.md#106-deconvolution-of-spot-based-data" >}})).

**Two chemistries.** *Direct poly(A) capture* is the original form, for fresh frozen tissue. The section is placed directly on the Visium slide, the tissue is permeabilised so that mRNA escapes and binds the poly(dT) on the spots, and cDNA is synthesised on the slide. Permeabilisation time must be optimised for each tissue: too short captures little RNA, too long lets RNA diffuse sideways into neighbouring spots.

*Probe-based capture with the CytAssist instrument* is the current workflow for FFPE and also works on frozen tissue. The section sits on an ordinary glass slide. Pairs of probes (one or a few pairs per gene) hybridise to adjacent positions on the target RNA and are joined by a ligase; only pairs that hybridise side by side are ligated, which increases specificity. CytAssist then places the tissue slide face to face with the Visium slide, releases the ligated probes and lets them transfer onto the spot oligos. What is sequenced is the probe, not the transcript's cDNA (Fig. 9c). Three consequences follow: only genes in the probe set are measured (the human and mouse probe sets cover nearly all protein-coding genes); isoforms and variants outside the probe region are invisible; and in exchange, fragmented RNA works and a good tissue region can be chosen on an ordinary slide before transfer.

**Images, fiducial frame and tissue detection.** Each capture area is surrounded by a frame of **fiducial** markers. Space Ranger finds this frame on the image to know exactly which spot lies at which pixel, separates tissue from background, and flags each spot as `in_tissue`. When automatic detection fails (pale tissue, bubbles, tissue covering the fiducials), alignment is done manually in Loupe Browser and fed back to the pipeline. Checking `aligned_fiducials.jpg` and `detected_tissue_image.jpg` is the first thing to do with every sample.

**Sequencing depth.** The vendor recommendation is expressed per tissue-covered spot: at least 25,000 read pairs per spot for the probe-based CytAssist workflow and 50,000 for direct poly(A) capture ([10x Genomics: Visium sequencing](https://www.10xgenomics.com/support/cytassist-spatial-gene-expression/documentation/steps/sequencing/sequencing-requirements-for-visium-cyt-assist-spatial-gene-expression-for-ffpe)). Read 1 is 28 nt (barcode and UMI); Read 2 is 50 nt for probe libraries.

> [!NOTE] Worked example: reads needed for one Visium FFPE sample
>
> Tissue covers about 60% of a 6.5 mm capture area. Tissue-covered spots ≈ $0.6 \times 5{,}000 = 3{,}000$. Minimum read pairs $= 3{,}000 \times 25{,}000 = 75$ million. Four samples on one slide need about 300 million read pairs.

## 4.3 Visium HD

**From separate spots to a continuous grid.** Visium HD replaces the spot array with a continuous grid of 2 × 2 µm squares with no gaps. Each slide has two 6.5 × 6.5 mm capture areas; each holds $3{,}250 \times 3{,}250 \approx 10.6$ million squares (often rounded to 11 million), compared with about 5,000 spots in standard Visium ([Oliveira et al. 2025](https://doi.org/10.1038/s41588-025-02193-3)). The original version uses probes and CytAssist and measures the whole transcriptome of human and mouse on FFPE or frozen tissue. In 2025 the vendor added Visium HD 3', which captures poly(A) and is therefore species-independent, for frozen tissue ([SciLifeLab NGI: Visium HD 3'](https://ngisweden.scilifelab.se/methods/visium-hd-3-poly-a-based/)).

A single 2 µm square captures very few molecules, so the matrix at native resolution is extremely sparse. Space Ranger therefore aggregates squares into larger **bins**: 8 µm (4 × 4 = 16 squares, the recommended starting point) and 16 µm (64 squares). As computed in Section [3.2]({{< relref "/sc-spatial/03-spatial-overview.md#32-real-sizes-spots-grid-squares-and-cells" >}}), an 8 µm bin is about the size of a cell but is not aligned to cells.

**From bins to cells.** Since Space Ranger v4.0 (mid-2025), when an H&E image is provided the pipeline segments nuclei on the image, expands each nucleus by a margin to approximate the cell boundary, and sums the counts of the 2 µm squares inside each mask into a cell × gene matrix ([10x Genomics: HD segmentation](https://www.10xgenomics.com/analysis-guides/segmentation-visium-hd)). The results are in `segmented_outputs`; the file `barcode_mappings.parquet` states which bin, nucleus and cell each 2 µm square belongs to. The area of a cell is estimated as 4 µm² times the number of squares in its mask ([OSTA book](https://bioconductor.org/books/release/OSTA/pages/seq-workflow-visium-hd-seg.html)). Community tools such as Bin2cell and ENACT do similar work with alternative segmentation models.

Three limitations of cell-level Visium HD data should be kept in mind. Segmentation is based on H&E-stained nuclei, so the cytoplasm is inferred. RNA or probes can diffuse sideways by a few micrometres before capture, so some counts of one cell land in its neighbour. And the H&E image and the grid must be registered very precisely: an offset of 2–3 µm at this scale is half a nucleus.

**Sequencing depth.** Because there are many more units, HD needs many more reads. The recommendation for FFPE is about 275 million read pairs times the fraction of the capture area covered by tissue ([Oliveira et al. 2025](https://doi.org/10.1038/s41588-025-02193-3)); for HD 3' the minimum is 550 million read pairs for a fully covered capture area ([SciLifeLab NGI: Visium HD 3'](https://ngisweden.scilifelab.se/methods/visium-hd-3-poly-a-based/)). One HD sample therefore consumes about as many reads as an scRNA-seq experiment of tens of thousands of cells.

## 4.4 Space Ranger: inputs, steps, outputs

Space Ranger takes FASTQ files, the tissue image (and the CytAssist image if any), the slide serial number and capture area, the reference genome and the probe set. The main steps are: extract barcode and UMI from Read 1; align Read 2 to the probe set (or to the genome with STAR for poly(A) libraries); align the fiducial frame and detect tissue on the image; count UMIs for each (spatial barcode, gene) pair; for HD, bin and segment; and finally run a quick primary analysis (PCA, clustering, DE).

```text
outs/
  web_summary.html                 # QC report: read this first
  metrics_summary.csv
  filtered_feature_bc_matrix.h5    # tissue-covered spots x genes
  raw_feature_bc_matrix.h5         # all spots x genes
  molecule_info.h5
  spatial/
    tissue_positions.csv           # barcode, in_tissue, array_row/col, pixel row/col
    scalefactors_json.json         # pixel scale factors between images
    tissue_hires_image.png, tissue_lowres_image.png
    aligned_fiducials.jpg, detected_tissue_image.jpg
  analysis/                        # primary PCA, clustering, DE
  cloupe.cloupe                    # open in Loupe Browser
  # ---- Visium HD only ----
  binned_outputs/
    square_002um/  square_008um/  square_016um/   # matrix + spatial/ at each level
  segmented_outputs/               # cell and nucleus segmentations (GeoJSON), cell x gene matrix
  barcode_mappings.parquet         # 2 um square -> bin, nucleus, cell
```

```python
# Python: standard Visium
import squidpy as sq
adata = sq.read.visium("sample/outs")          # AnnData: spots x genes, coordinates, images
adata.var_names_make_unique()
adata = adata[adata.obs["in_tissue"] == 1].copy()

# Python: Visium HD through SpatialData (8 um bins + images + polygons)
import spatialdata_io as sdio
sdata = sdio.visium_hd("sample_hd/outs", bin_size=8)

# R: Seurat v5
# obj <- Load10X_Spatial("sample/outs")                           # Visium
# hd  <- Load10X_Spatial("sample_hd/outs", bin.size = c(8, 16))   # Visium HD
```

**Space Ranger command lines (not executed here).** A CytAssist FFPE run needs the probe set, the microscope image and the CytAssist image; the slide serial number and capture area (`<slide>` and `<area>`; the area is one of the capture areas of the slide, such as `A1`) are given on each dataset's page and are not repeated here. The reference is the 11.4 GB `refdata-gex-GRCh38-2020-A` archive from `cf.10xgenomics.com/supp/spatial-exp/`, and the probe set is `Visium_Human_Transcriptome_Probe_Set_v2.0_GRCh38-2020-A.csv` from `cf.10xgenomics.com/supp/spatial-exp/probeset/`. Both URLs responded in December 2026; the flags are those documented for Space Ranger 3.x and later, and were not run here because the FASTQ archive of this dataset is 17 GB.

```bash
# not executed here
spaceranger count --id=ffpe_breast \
    --transcriptome=refdata-gex-GRCh38-2020-A \
    --probe-set=Visium_Human_Transcriptome_Probe_Set_v2.0_GRCh38-2020-A.csv \
    --fastqs=CytAssist_FFPE_Human_Breast_Cancer_fastqs \
    --image=CytAssist_FFPE_Human_Breast_Cancer_tissue_image.tif \
    --cytaimage=CytAssist_FFPE_Human_Breast_Cancer_image.tif \
    --slide=<slide> --area=<area> \
    --create-bam=false --localcores=16 --localmem=64
```

Visium HD uses the same kind of command with the HD slide serial, the dataset's own probe set and the HD FASTQs; Space Ranger then writes the `binned_outputs/` and `segmented_outputs/` folders listed above.

**Reading a standard Visium section with SpatialData (executed).** `spatialdata_io.visium` (spatialdata-io 0.7) reads a Space Ranger 1.x or later output folder, including the older `tissue_positions_list.csv` layout of the lymph-node section of Section 4.14. It returned an object with the hires and lowres images and 4,035 spot shapes:

```python
import spatialdata_io as sdio

sdata = sdio.visium("data/ln", counts_file="V1_Human_Lymph_Node_filtered_feature_bc_matrix.h5",
                    dataset_id="V1_Human_Lymph_Node")
print(sdata)          # Images: hires and lowres; Shapes: 4,035 spots; Tables: spot x gene counts
```


## 4.5 Standard Visium and Visium HD compared

| | Visium (v2, CytAssist) | Visium HD |
|---|---|---|
| Unit | 55 µm spot, 100 µm centre spacing | Contiguous 2 µm squares; 8 and 16 µm bins |
| Units per 6.5 mm capture area | 4,992 spots | About 10.6 million squares (about 660,000 8 µm bins) |
| Tissue area measured | About 27% (under spots) | The whole capture area |
| Genes | Whole transcriptome by probes (human, mouse); poly(A) version for FF | Probes (human, mouse); HD 3': poly(A), any species, FF only |
| Minimum reads | 25,000 read pairs per tissue-covered spot | About 275 million × tissue fraction (FFPE) |
| Cells per unit | 1 to more than 10 | An 8 µm bin ≈ one cell in size, not aligned to cells |
| Central analysis problem | Deconvolution | Choice of unit (bin or cell), labelling, sparsity |

> [!WARNING] Caution: three common misreadings of Visium data
>
> - **Treating a spot as a cell.** A cluster of Visium spots is a kind of *mixture* of cells, not a cell type. Two regions with the same cell types in different proportions split into two clusters.
> - **Forgetting the unmeasured tissue.** In standard Visium, 73% of the area lies between spots. A structure smaller than 100 µm (a small lymphoid follicle, a gland duct) can fall between spots.
> - **Comparing raw counts between regions of different cell density.** A dense tumour region has more cells under each spot than loose stroma, so total UMIs are higher for biological reasons. Normalising by total counts removes this signal, which is why normalisation of spatial data is still debated (Section [10.2]({{< relref "/sc-spatial/10-spatial-analysis.md#102-qc-and-normalisation-specific-to-spatial-data" >}})).


## 4.6 Choosing a Visium HD bin size

**Why bins exist.** A 2 µm square has an area of 4 µm², a small fraction of a cell, and the sequencing budget is shared over millions of them, so most squares contain zero or a handful of UMIs. A bin sums the counts of $k \times k$ squares: $k = 4$ gives an 8 µm bin (16 squares), $k = 8$ gives a 16 µm bin (64 squares). Summing trades spatial resolution for counts: expected counts grow linearly with area, while the relative Poisson noise of a count $\lambda$ falls as $1/\sqrt{\lambda}$.

> [!NOTE] Worked example: expected UMIs per bin
>
> One capture area has $3{,}250 \times 3{,}250 = 10{,}562{,}500$ squares, i.e. $812 \times 812 = 659{,}344$ bins of 8 µm and $406 \times 406 = 164{,}836$ bins of 16 µm. Suppose tissue covers 60% of the area and the sample receives the FFPE recommendation, $275 \times 10^6 \times 0.6 = 165 \times 10^6$ read pairs. Assume (for illustration) a sequencing saturation of 50%, so that unique UMIs are half of the read pairs: $82.5 \times 10^6$ UMIs.
>
> 1. Tissue squares: $0.6 \times 10{,}562{,}500 = 6{,}337{,}500$.
> 2. UMIs per 2 µm square: $82.5 \times 10^6 / 6.3375 \times 10^6 = 13.0$.
> 3. UMIs per 8 µm bin: $16 \times 13.0 = 208$. Per 16 µm bin: $64 \times 13.0 = 833$.
> 4. A moderately expressed gene that makes up $10^{-4}$ of all UMIs has an expected count of $0.0013$ per square, $0.0208$ per 8 µm bin and $0.0833$ per 16 µm bin. The probability of seeing at least one UMI (Poisson, $1 - e^{-\lambda}$) is 0.13%, 2.06% and 7.99%.
>
> The mean of 13 UMIs per square hides large heterogeneity (a nucleus-rich area is far above the mean, a collagen-rich area far below), and real counts are overdispersed relative to Poisson, so treat these as order-of-magnitude figures. The point is the scaling: a lowly expressed gene is almost never detected in a single bin, so spatial patterns for such genes only appear after pooling over many bins or cells.

**Decision rule.**

- **2 µm:** only for the segmentation step, or for features smaller than a cell (nuclear versus cytoplasmic transcripts). Not for clustering or DE.
- **8 µm:** the default for exploration; fine enough to see layers and glands, with a few hundred UMIs per bin in a well-sequenced sample. Expect mixed profiles because bins are not aligned to cells (Section 3.2).
- **16 µm:** for shallow sequencing, for rare or low-expressed genes, and for large-scale domains (tumour versus stroma). Each bin spans about two cell diameters, so cell-type resolution is lost.
- **Cell level (Section 4.7):** when the question is about cell types, cell–cell neighbourhoods or per-cell DE, provided H&E registration and nuclear segmentation are good.

A practical check is to cluster at two bin sizes and compare: if the same domains appear at 8 and 16 µm, the 16 µm result is more robust; if 8 µm shows structures missing at 16 µm, they are real but small.

**Code: read the bin-level metrics of a real run.** Every Visium HD run ships a `metrics_summary.csv` with counts per bin size. Download it with `wget` (the vendor's server refuses some Python user agents) and read it with pandas; it ran in seconds on the public colon-cancer dataset of Section 4.14.

```python
import pandas as pd

# wget https://cf.10xgenomics.com/samples/spatial-exp/3.0.0/Visium_HD_Human_Colon_Cancer/Visium_HD_Human_Colon_Cancer_metrics_summary.csv
m = pd.read_csv("Visium_HD_Human_Colon_Cancer_metrics_summary.csv").iloc[0]
for size in ("2 µm", "8 µm", "16 µm"):
    n = m[f"Number of {'Squares' if size == '2 µm' else 'Bins'} Under Tissue {size}"]
    u = m[f"Mean UMIs Under Tissue per {'Square' if size == '2 µm' else 'Bin'} {size}"]
    print(size, int(n), round(u, 1))
```

The output is `2 µm 8731400 30.5`, `8 µm 545913 488.4`, `16 µm 137051 1945.9`: 16 two-micron squares per 8 µm bin (8,731,400 / 545,913 = 15.99) and 4 eight-micron bins per 16 µm bin, with the mean UMIs per unit growing about 16-fold and 4-fold, as the geometry demands. At 30.5 UMIs per 2 µm square the data are too sparse to analyse at that level, which is why binning or segmentation is needed.

## 4.7 From bins to cells: segmentation and assignment

Two approaches to assign 2 µm squares to cells are in common use.

**Space Ranger's built-in segmentation** (v4.0 onward, Section 4.3) uses nuclei detected on the H&E image. The 10x analysis guide, written for earlier versions, shows the underlying logic with a StarDist nuclear model: squares falling within a nucleus polygon are assigned to it, squares within overlapping nuclei are dropped, and UMIs are summed per nucleus ([10x Genomics: HD segmentation](https://www.10xgenomics.com/analysis-guides/segmentation-visium-hd)). Its caveats apply to any nucleus-based method: only nuclear information is used, so cytoplasmic transcripts are not assigned; it works best when nuclei are large and well defined; and the guide recommends inspecting masks on several regions, plotting nuclear area and total UMI histograms and applying cut-offs (it uses 100 UMIs for its example), then validating clusters with markers.

**Bin2cell** ([Polański et al. 2024](https://doi.org/10.1093/bioinformatics/btae546)) works from the 2 µm data in the Python ecosystem (scanpy, AnnData). It segments nuclei on the H&E image with StarDist and also uses a gene-expression-based segmentation, expands the labels, and aggregates the 2 µm squares into cell-level objects. Its advantage is the combination of image and expression; its limit is that results depend on image quality and on parameters for label expansion. **ENACT** ([Kamel et al. 2025](https://doi.org/10.1093/bioinformatics/btaf094)) is an end-to-end pipeline that takes Visium HD data through cell segmentation, assignment of bins to cells and cell-type annotation, with several choices for each step.

**Segmentation-free** alternatives avoid cell boundaries altogether: FICTURE ([Si et al. 2024](https://doi.org/10.1038/s41592-024-02415-2)) learns latent factors directly from the submicron transcript coordinates, and STHD ([Sun et al. 2025](https://doi.org/10.1186/s13059-025-03608-4)) assigns probabilistic cell types to single high-definition spots. Use them when nuclei are hard to segment (dense lymphoid tissue, overlapping nuclei).

**Quality checks.** Report the fraction of squares assigned to a cell (the rest are cytoplasm, matrix or lost); compare cell areas with expectations (a cell area from 4 µm² times its squares, Section 4.3); check that cell-type marker genes are not shared between neighbouring cells beyond what the biology allows; and compare with an scRNA-seq reference (Section 10.7).

**Code: bin2cell on Visium HD (not executed here).** The calls below follow the bin2cell package (version 0.3.5; the API was checked by inspecting the installed signatures: `read_visium`, `scaled_he_image`, `destripe`, `stardist`, `insert_labels`, `expand_labels`, `bin_to_cell`). They need the 2 µm bins of the Visium HD colon-cancer run (inside the 15.9 GB `binned_outputs` archive), the 11 GB full-resolution tissue image, and `pip install bin2cell stardist tensorflow`. Expect a GPU or several hours of CPU time for StarDist on a full section.

```python
import scanpy as sc, bin2cell as b2c

adata = b2c.read_visium("binned_outputs/square_002um",
                        source_image_path="Visium_HD_Human_Colon_Cancer_tissue_image.btf")
adata.var_names_make_unique()
sc.pp.filter_genes(adata, min_cells=3); sc.pp.filter_cells(adata, min_counts=1)

b2c.scaled_he_image(adata, mpp=0.5, save_path="stardist/he.tiff")          # H&E at 0.5 um per pixel
b2c.destripe(adata)                                                        # correct row/column capture bias
b2c.stardist(image_path="stardist/he.tiff", labels_npz_path="stardist/he.npz",
             stardist_model="2D_versatile_he", prob_thresh=0.01)           # nuclei on the H&E
b2c.insert_labels(adata, labels_npz_path="stardist/he.npz", basis="spatial",
                  spatial_key="spatial_cropped_150_buffer", mpp=0.5, labels_key="labels_he")
b2c.expand_labels(adata, labels_key="labels_he", expanded_labels_key="labels_he_expanded")
cdata = b2c.bin_to_cell(adata, labels_key="labels_he_expanded",
                        spatial_keys=["spatial", "spatial_cropped_150_buffer"])   # cell x gene AnnData
print(cdata.n_obs, cdata.obs["bin_count"].median())
```

The key `spatial_cropped_150_buffer` is the default name that `scaled_he_image` gives to the cropped coordinates (buffer 150). Check that `cdata.obs["bin_count"]` (number of 2 µm squares per cell) is of the order of the 20 squares per cell expected from Section 3.2, and inspect the masks on several regions, as the quality checks above advise.

## 4.8 Visium HD 3' and CytAssist details

**CytAssist workflow.** The tissue section is cut on a standard glass slide, stained (H&E) and imaged. For the probe-based assay the section is then hybridised with the probe pairs and ligated. In the CytAssist instrument the tissue slide and the Visium HD slide are aligned face to face; the instrument images the pair, so that Space Ranger can register the microscope image to the capture area from the **CytAssist image**, and then permeabilises the tissue to release the ligated probes onto the capture oligos. Because the section stays on its own glass slide, the tissue can be imaged and a good region selected before the transfer, and only probes (not the tissue) are placed onto the 6.5 × 6.5 mm capture area. Alignment between the microscope image and the CytAssist image is a source of error: check the overlay in Loupe Browser before relying on any cell-level result.

**Visium HD 3'.** This version captures poly(A) mRNA from fresh frozen tissue with the same 2 µm grid and uses the CytAssist to transfer mRNA ([SciLifeLab NGI: Visium HD 3'](https://ngisweden.scilifelab.se/methods/visium-hd-3-poly-a-based/)). The differences from the probe-based assay, which the NGI page documents or implies, are:

| | Probe-based Visium HD | Visium HD 3' |
|---|---|---|
| Capture | Ligated probe pairs | Poly(A) tails of mRNA |
| Sample | FFPE or fresh frozen, human and mouse | Fresh frozen; recommended thickness 10 µm; any eukaryote |
| Quality criterion | DV200 for FFPE | RIN above 7 |
| Read 2 maps to | The probe set | The genome (3' end of transcripts) |
| Sequencing | About 275 million read pairs times tissue fraction | At least 550 million read pairs per fully covered capture area |
| Consequence | Only probed genes; insensitive to RNA fragmentation | Whole transcriptome of any species; sensitive to RNA degradation; reads cluster at 3' ends |

The 3' version trades the convenience of FFPE for species independence and unbiased capture of non-coding polyadenylated transcripts. Slides should be stored at −80 °C and library preparation begun within 4 weeks of sectioning (NGI guidance). For a new species, the quality of the 3' UTR annotation in the reference limits sensitivity, because reads falling outside annotated genes are not counted.

## 4.9 Lateral diffusion and spot swapping

**What it is.** RNA or probes do not stay exactly above the spot where they are captured. During permeabilisation (or probe release) a molecule can move sideways before it is captured, so a UMI is assigned to a neighbouring spot or bin. This **spot swapping** (also called bleeding or lateral diffusion) mixes the signal of adjacent units and is worst at sharp boundaries between very different tissues and for highly expressed genes.

> [!NOTE] Worked example: how much leaks out of a bin?
>
> Model lateral displacement of a captured molecule as a Gaussian with standard deviation $\sigma$ in one dimension. For a molecule released at the centre of an 8 µm bin, it is captured outside the bin if the displacement exceeds $\pm 4$ µm. For $\sigma = 2$ µm: $2\,[1 - \Phi(4/2)] = 4.6\%$. For $\sigma = 4$ µm: $2\,[1 - \Phi(1)] = 31.7\%$. $\Phi$ is the standard normal cumulative distribution function and the values of $\sigma$ are illustrative, not measured vendor figures. The same diffusion matters less for a 16 µm bin (half-width 8 µm) and much more for a 2 µm square (half-width 1 µm), which is why diffusion limits the useful resolution of the 2 µm grid.

**How to detect it.**

1. *Counts outside tissue.* Spots or bins that the tissue detection marks `in_tissue = 0` but with non-trivial UMI counts (and especially with tissue-specific marker genes) indicate diffusion or ambient RNA.
2. *Impossible co-expression.* Highly specific markers of unrelated cell types (for example a neuronal marker in a vascular spot, or a sex-specific gene such as Xist in a male tissue region) appearing at low levels across the boundary of the expressing region.
3. *Decay curve.* Take mutually exclusive markers of a sharp boundary and plot expression versus distance from it: a steep step suggests little diffusion, a long tail suggests leakage.
4. *Model-based estimation.* SpotClean ([Ni et al. 2022](https://doi.org/10.1038/s41467-022-30587-y)) models observed spot counts as true counts plus contamination from other spots and from background, and estimates the contamination rate per sample. Comparing the estimate across samples shows whether a permeabilisation condition is worse than others.

**What to do.** Optimise permeabilisation for standard Visium; avoid analyses that rely on a few lowly expressed genes at the edge of a structure; correct with a model such as SpotClean where applicable; and, in HD data, remember that cell-level counts can contain material from the neighbour. Both statements are practical rather than guaranteed: leak rates vary by tissue, so measure them in your own data.

## 4.10 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Negative binomial or Poisson regression | Counts at a bin are overdispersed Poisson; library size varies with cell density | DE between regions, spatially variable genes | glmGamPoi, scvi-tools, DESeq2 on pseudobulk | Spatially correlated errors give anti-conservative p-values unless samples, not bins, are replicates |
| Mixture/deconvolution (RCTD, cell2location) | A spot is a non-negative mixture of reference profiles | Standard Visium; 16 µm HD bins | RCTD (spacexr), cell2location, SPOTlight | Needs a matched reference; sensitive to platform effects |
| Spatial domain models (MRF, graph neural networks) | Neighbouring units tend to share a domain | Segmenting a section into domains | BayesSpace, STAGATE, SpaGCN | Number of domains is a choice |
| Contamination models | Observed = true + leakage from neighbours | Correcting spot swapping | SpotClean | Assumes a smooth leakage kernel |
| Nuclear segmentation (StarDist) + aggregation | Nuclei visible on H&E | Cell-level HD | Space Ranger v4, bin2cell, ENACT | Cytoplasm inferred; registration errors |
| Latent-factor models on transcript coordinates | Programmes are spatially coherent at submicron scale | Segmentation-free HD analysis | FICTURE | Factors need interpretation |
| Probabilistic cell typing per spot | A single high-definition spot belongs to one type | HD cell typing | STHD | Depends on reference and sparsity |

**Which model when.** For standard Visium, deconvolve against a reference. For HD at 16 µm, deconvolution is still appropriate; at 8 µm it is a judgement call (a bin is cell-sized but mixed); at cell level, treat objects as single cells but keep segmentation quality as a covariate. Always treat the tissue section or patient as the unit of replication in DE, not the bin: a single sample contains hundreds of thousands of correlated bins.

## 4.11 Research directions and applications

### 4.11.1 Research directions

- Better segmentation of cytoplasm-poor and densely packed cells, combining H&E, expression and, where available, protein stains.
- Quantifying and correcting lateral diffusion at 2 µm, ideally with a reference such as an adjacent-section imaging assay.
- Cross-platform benchmarks of Visium HD against Xenium on identical slides ([Long et al. 2025](https://doi.org/10.1186/s13046-025-03479-4)).
- Compute: a single HD sample has hundreds of thousands of bins and millions of squares, so out-of-core tools such as SpatialData are becoming essential.

### 4.11.2 Applications

- **Tumour microenvironment.** HD at 8 µm or cell level maps tumour, stromal and immune domains and their boundaries on FFPE archive blocks ([Oliveira et al. 2025](https://doi.org/10.1038/s41588-025-02193-3)), which links spatial features to clinical outcome in retrospective cohorts.
- **Developing and non-model organisms.** HD 3' (Section 4.8) enables whole-transcriptome spatial maps in species without a probe set.
- **Pathology.** Whole-slide H&E combined with transcript maps is the basis for models that predict expression from morphology.
- **Asia and Vietnam.** No verified Vietnam-specific Visium HD dataset is cited here; none could be confirmed at the time of writing.

## 4.12 Exercises

<details>
<summary>Exercise 4.1. Repeat the worked example in Section 4.6 with a sequencing saturation of 70% and 40% tissue coverage (FFPE recommendation, 275 million × tissue fraction read pairs). How many UMIs per 8 µm and 16 µm bin?</summary>

Read pairs $= 275 \times 10^6 \times 0.4 = 110 \times 10^6$. UMIs $= 0.7 \times 110 \times 10^6 = 77 \times 10^6$. Tissue squares $= 0.4 \times 10{,}562{,}500 = 4{,}225{,}000$. UMIs per square $= 77 \times 10^6 / 4.225 \times 10^6 = 18.2$. Per 8 µm bin: $16 \times 18.2 = 291.6 \approx 292$. Per 16 µm bin: $64 \times 18.2 = 1{,}166$. Because the recommendation scales with tissue fraction, the per-bin numbers depend only on saturation: higher saturation, more UMIs per square.
</details>

<details>
<summary>Exercise 4.2. A gene makes up 5 × 10<sup>−5</sup> of all UMIs in the sample of Section 4.6 (13.0 UMIs per square). What is the probability of at least one UMI in an 8 µm bin, and what does it imply for choosing a bin size?</summary>

Expected count in a bin $= 5 \times 10^{-5} \times 208.3 = 0.0104$. Probability of at least one UMI $= 1 - e^{-0.0104} \approx 1.0\%$. The gene is detected in only about one bin in a hundred even if it is truly expressed there, so DE or spatial tests on this gene at 8 µm have almost no power; pool to 16 µm (about 4%), to cells, or to regions, and test at the sample level.
</details>

<details>
<summary>Exercise 4.3. You see Xist reads in 6% of the bins of a male-derived tissue block, concentrated within 20 µm of the edge of one structure. Name two explanations and one test to tell them apart.</summary>

Possible causes: (i) lateral diffusion or spot swapping from nearby Xist-expressing material (for example a female-derived section on the same slide or a contaminating cell), (ii) probe mis-assignment or a real, rare cell population. If Xist signal decays with distance from the edge and the same pattern appears for other highly expressed genes of that structure, diffusion is likely. A test: plot Xist counts against distance from the boundary and compare with a gene of similar abundance whose cells are not nearby; or estimate contamination with SpotClean (Section 4.9).
</details>


## 4.13 Public Visium datasets

All files below responded on `cf.10xgenomics.com` in December 2026; sizes are from the servers' headers. The 10x dataset pages also list slide serial numbers, image sizes and the Space Ranger version used.

| Dataset | Accession (file prefix) | What it is | Size | Good for |
|---|---|---|---|---|
| Visium v1, human lymph node | `V1_Human_Lymph_Node` (Space Ranger 1.1.0) | 4,992 spots, 4,035 under tissue; median 20,239 UMIs and 5,999 genes per spot | 31 MB matrix + 8 MB spatial archive | Fast tests of any spot-level workflow; Section 4.14 |
| Visium CytAssist, FFPE human breast cancer | `CytAssist_FFPE_Human_Breast_Cancer` (Space Ranger 2.0.0) | 4,992 spots, 199.7 million reads, median 5,712 genes and 13,532 UMIs per spot, probe-based | 33 MB matrix; 17 GB FASTQ; 1.3 GB tissue image | FFPE probe chemistry; rerunning Space Ranger with a CytAssist image |
| Visium HD, human colon cancer | `Visium_HD_Human_Colon_Cancer` (Space Ranger 3.0.0) | 721 million reads; 8,731,400 2 µm squares, 545,913 8 µm bins and 137,051 16 µm bins under tissue | 15.9 GB binned outputs; 62 MB spatial archive; 0.8 GB feature slice; 11 GB image | Bin-size choice and segmentation (Sections 4.6 and 4.7) |
| Visium mouse brain, H&E (squidpy) | `sq.datasets.visium_hne_adata()` | 2,688 spots × 18,078 genes, processed | 329 MB | Domain detection on strongly layered tissue |

Space Ranger-ready references are the `refdata-gex-GRCh38-2020-A` archive (11.4 GB) and, for probe chemistry, the probe-set CSV of the dataset itself (6.1 MB for the colon and breast datasets).

## 4.14 Try it on real data

**Question.** What does a Space Ranger output look like once loaded, and do the spot numbers match the geometry of Section 4.1? Rerunning Space Ranger is shown in Section 4.4 but not required: the public run already provides its `filtered_feature_bc_matrix.h5` and `spatial/` folder.

**Dataset.** `V1_Human_Lymph_Node` from Section 4.13 (31 MB + 8 MB). The same download as in Section 3.10:

```bash
B=https://cf.10xgenomics.com/samples/spatial-exp/1.1.0/V1_Human_Lymph_Node
mkdir -p data/ln && cd data/ln
wget $B/V1_Human_Lymph_Node_filtered_feature_bc_matrix.h5 $B/V1_Human_Lymph_Node_spatial.tar.gz
tar xzf V1_Human_Lymph_Node_spatial.tar.gz && cd ../..
```

**Steps.** Python 3.13, scanpy 1.13, squidpy 1.8.4; about 1 minute on 2 cores after the first import. Load the section with squidpy and print its structure and depth:

```python
import scanpy as sc, squidpy as sq

adata = sq.read.visium("data/ln", counts_file="V1_Human_Lymph_Node_filtered_feature_bc_matrix.h5")
adata.var_names_make_unique()
print(adata.shape, adata.obs.columns.tolist(), list(adata.uns["spatial"]))
sc.pp.calculate_qc_metrics(adata, inplace=True)
print(adata.obs[["total_counts", "n_genes_by_counts"]].median().to_dict())
```

**Sanity check.** Expected output: `(4035, 36601)`, the columns `['in_tissue', 'array_row', 'array_col']`, the library id `V1_Human_Lymph_Node`, and median 20,239 total counts and 5,999 genes per spot. The 36,601 features are the genes of the GRCh38-2020-A reference. Only the 4,035 under-tissue spots are loaded, out of the 4,992 positions in `spatial/tissue_positions_list.csv`. The next step is the spatially variable gene screen of Section 3.6 or the deconvolution of Section 10.7.
