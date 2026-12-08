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
