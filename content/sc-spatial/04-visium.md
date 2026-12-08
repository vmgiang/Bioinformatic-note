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

{{< figure src="images/sc-spatial/visium.jpg" caption="**Fig. 12 | The Visium platform.** **a**, A 6.5 × 6.5-mm capture area of 55-µm spots (100 µm centre to centre), each covering about 1–10 cells; each spot carries oligonucleotides with a Read 1 adapter, a 16-nt spatial barcode, a 12-nt UMI and poly(dT). **b**, The probe-based CytAssist workflow for FFPE tissue: H&E imaging, probe hybridisation and ligation, transfer of the probes to the Visium slide, library preparation and sequencing, and mapping of reads back to spot positions. Created in BioRender; specifications from 10x Genomics documentation." >}}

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
