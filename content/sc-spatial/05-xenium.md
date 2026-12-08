---
title: "5. Xenium"
linkTitle: "5. Xenium"
weight: 5
math: true
prev: /sc-spatial/04-visium
next: /sc-spatial/06-other-platforms
---

Xenium is the imaging platform of 10x Genomics. Instead of extracting RNA from the tissue for sequencing, Xenium labels each target RNA molecule inside the section, amplifies the signal in place and reads the gene identity through many rounds of fluorescence imaging. The native output is not a matrix but a table: each row is one transcript with coordinates $(x, y, z)$, a gene name and a quality score.

## 5.1 Chemistry: padlock probes, RCA and cyclic decoding

{{< figure src="images/sc-spatial/xenium.jpg" caption="**Fig. 13 | The Xenium workflow from tissue section to cell × gene matrix.** (1) An FFPE or fresh-frozen section is placed on a Xenium slide. (2) Padlock probes hybridise to target RNA and (3) are ligated into circles. (4) Rolling-circle amplification (RCA) makes many copies of each gene barcode. (5) Cyclic imaging reads the barcodes over 15 rounds, and (6) the colour sequence is decoded into gene identity (quality score ≥ 20). (7) Cell segmentation assigns transcripts to cells, giving a cell × gene matrix and *x*, *y* coordinates for every transcript. The 15 rounds are those reported for the v1 chemistry; other panels may use a different number. Created in BioRender; steps after Janesick et al. and 10x Genomics documentation." >}}

Figure 13 summarises seven steps. Four ideas need to be understood in detail.

**Padlock probes.** Each probe is a single-stranded DNA molecule with two "arms" at its ends, designed to hybridise to two adjacent stretches of the target RNA. When both arms hybridise correctly, the two probe ends lie side by side and are joined by a ligase, turning the probe into a closed circle around the RNA. The body of the probe carries a gene-specific barcode sequence. Requiring both arms to bind correctly before ligation is the source of the method's specificity, the same logic as the probe pairs of Visium FFPE. The chemistry descends from the in situ sequencing of Ke and colleagues ([Ke et al. 2013](https://doi.org/10.1038/nmeth.2563)).

**Rolling circle amplification (RCA).** A polymerase runs around the closed probe and synthesises a long DNA strand of hundreds of tandem copies of the probe, which coils into a sub-micrometre "ball" sitting exactly where the original RNA was. One RNA molecule thus becomes a spot bright enough for the microscope.

**Cyclic decoding.** The instrument performs many rounds: fluorescent probes that bind the barcodes on the RCA products are flowed in, the tissue is imaged, and the probes are stripped. In each round a given RCA product is bright in one colour channel or dark. The bright/dark sequence across rounds forms a **codeword**, and each gene in the panel is assigned its own codeword. In the breast cancer study of Janesick and colleagues the process comprised 15 rounds of hybridisation and imaging ([Janesick et al. 2023](https://doi.org/10.1038/s41467-023-43458-x)). The number of distinguishable genes grows exponentially with the number of rounds, so a few dozen rounds suffice for thousands of genes.

**Q-score.** Each decoded transcript receives a Phred-like quality score:

$$
Q = -10 \log_{10} P(\text{decoding error}).
$$

$Q = 20$ corresponds to a 1% error probability and $Q = 30$ to 0.1%. The cell × gene matrix produced by the instrument counts only transcripts with $Q \ge 20$. Anyone used to base quality and mapping quality will recognise the same scale, applied to optical decoding.

## 5.2 Instrument and specifications

The Xenium Analyzer integrates fluidics, a fluorescence microscope and an analysis computer; the onboard software is Xenium Onboard Analysis (XOA).

| Item | Specification |
|---|---|
| Sample | FFPE (sections of about 5 µm) or fresh frozen (about 10 µm) on a Xenium slide |
| Slide area | Sample area 10.45 × 22.45 mm; maximum imageable area 12 × 24 mm |
| Slides per run | Up to 2 |
| Run time | From about 2 days with v1 panels; under 6 days with Prime 5K (vendor figures) |
| Predesigned v1 panels | 247–380 genes depending on panel (e.g. Human Breast 280, Human Multi-Tissue and Cancer 377, Mouse Brain 247); up to 100 add-on genes; fully custom panels up to 480 genes |
| Xenium Prime 5K | About 5,000 genes for human or mouse, plus up to 100 add-on genes |
| Xenium Protein | RNA and protein in the same cells and section, in one run (launched August 2025) |
| Negative controls in v1 panels | 40 negative-control codewords and 20 negative-control probes |

Sources: vendor documentation at the time of writing ([Xenium specifications](https://biotech.illinois.edu/wp-content/uploads/2025/03/Xenium-Specifications.pdf); [10x Genomics: Prime 5K](https://www.10xgenomics.com/products/xenium-5k-panel); [10x Genomics: Xenium Protein](https://www.prnewswire.com/news-releases/10x-genomics-launches-xenium-protein-advancing-spatial-biology-by-enabling-same-cell-rna-and-protein-analysis-302532774.html)).

After the run the section remains intact on the slide and can be stained with H&E or immunofluorescence and imaged again; this image registers to the transcript data because it is the same section. The vendor has also published a workflow running Visium HD on a section previously run on Xenium ([10x Genomics datasets](https://www.10xgenomics.com/datasets)).

## 5.3 Gene panels and negative controls

Because only panel genes are measured, panel design is part of study design. Three principles apply.

- **Enough markers to separate the cell types of interest.** The standard approach is to take an scRNA-seq dataset of the same tissue, find markers for each type, and check that the panel can distinguish those types.
- **Avoid extremely highly expressed genes.** When too many RCA products overlap in one region, the microscope cannot resolve individual spots (**optical crowding**), and decoding of other genes in that region also suffers.
- **Leave room for your own question.** Add-on genes are used for ligands, receptors, drug targets or genes specific to the study.

Panels include **negative controls**: a **negative-control probe** targets a sequence absent from the sample (measuring non-specific binding), and a **negative-control codeword** is a valid codeword assigned to no gene (measuring misdecoding). In the data they appear as "genes" named `NegControlProbe_…`, `NegControlCodeword_…` or `UnassignedCodeword_…`.

> [!NOTE] Worked example: estimating the false-detection rate from negative controls
>
> Suppose a run with a 300-gene panel yields 12 million transcripts with $Q \ge 20$, of which 120 fall on the 40 negative-control codewords. Each negative codeword receives on average $120 / 40 = 3$ counts, whereas each real gene receives on average $12{,}000{,}000 / 300 = 40{,}000$ counts. If each gene also receives about 3 false counts from misdecoding, the average false fraction per gene is $3 / 40{,}000 = 0.0075\%$. This average hides lowly expressed genes: for a gene with only 30 counts, 3 false counts are 10%. Compare each gene's count with the distribution of control counts rather than looking only at the global rate. For reference, Janesick and colleagues reported decoding controls at 0.01–0.026% of counts with $Q \ge 20$ ([Janesick et al. 2023](https://doi.org/10.1038/s41467-023-43458-x)). The numbers in this example are made up to show the calculation.

> [!WARNING] Caution: off-target probes
>
> Negative controls do not catch every error. A probe can hybridise to a related gene with a similar sequence. Hallinan and colleagues screened the Xenium v1 Human Breast panel and reported that at least 14 of 313 genes are likely affected by off-target binding; for example, the signal reported as *TUBB2B* also includes *TUBB2A* ([Hallinan et al. 2025](https://doi.org/10.7554/eLife.107070)). For genes in families with highly conserved sequences, check the probe sequences before interpreting the signal.

## 5.4 Cell segmentation

To turn the transcript table into a cell × gene matrix, each transcript must be assigned to a cell. XOA draws cell boundaries on the morphology image and assigns each transcript to the polygon that contains it.

In the first versions, boundaries were derived from nuclei: nuclei were segmented on the DAPI channel and expanded by a fixed distance or until they touched a neighbour. The Multimodal Cell Segmentation kit adds staining channels and uses them in the priority order of Fig. 14: a membrane signal (antibodies against ATP1A1, E-cadherin and CD45) where available; otherwise an interior signal (18S rRNA); and only as a last resort a 5 µm nuclear expansion ([10x Genomics: Xenium segmentation](https://www.10xgenomics.com/support/software/xenium-onboard-analysis/latest/algorithms-overview/segmentation)).

{{< figure src="images/sc-spatial/xenium-segmentation.png" caption="**Fig. 14 | How Xenium assigns transcripts to cells.** Morphology images (DAPI plus antibody or probe stains) are used in order of priority, a later step only where the earlier one has no signal: (1) a boundary stain (ATP1A1, E-cadherin, CD45) outlines the cell membrane; (2) an interior stain (18S rRNA) marks the cell body; (3) the nucleus is expanded by a fixed distance as a last resort. Decoded transcripts (quality score ≥ 20) are then assigned to the cell that contains them. Typical error: transcripts of a neighbouring cell are misassigned, so that one cell appears to co-express mutually exclusive markers (for example, EPCAM with PTPRC). The default nuclear expansion is 5 µm (15 µm before XOA 2.0); see the 10x Genomics algorithm description for the exact rules. Schematic." >}}

Segmentation is the largest source of error in imaging data. Boundaries that are too wide pull in transcripts of neighbouring cells; boundaries that are too narrow miss cytoplasmic transcripts. A section is a 2D cut through 3D tissue, so two cells stacked along $z$ can be called one. Typical symptoms in the data are "cells" that co-express mutually exclusive markers and "hybrid" clusters lying exactly at the boundary between two tissue regions. When in doubt, segmentation can be rerun with Xenium Ranger (`resegment`) or replaced by the output of external tools such as Cellpose, Baysor or ProSeg (`import-segmentation`); these methods are discussed in Section [10.3]({{< relref "/sc-spatial/10-spatial-analysis.md#103-cell-segmentation" >}}).

## 5.5 Xenium outputs

```text
xenium_bundle/
  experiment.xenium           # metadata; open in Xenium Explorer
  analysis_summary.html       # QC report: read this first
  metrics_summary.csv
  gene_panel.json
  transcripts.parquet         # one row per transcript: feature_name, x/y/z_location,
                              # qv, cell_id, overlaps_nucleus, fov_name, ...
  cells.parquet               # one row per cell: centroid, transcript_counts,
                              # control_probe_counts, cell_area, nucleus_area, ...
  cell_boundaries.parquet     # cell boundary polygons
  nucleus_boundaries.parquet  # nucleus boundary polygons
  cell_feature_matrix.h5      # cell x gene (only transcripts with Q >= 20)
  morphology.ome.tif          # morphology images (DAPI, stains)
  morphology_focus/
  analysis/                   # primary clustering, DE, PCA, UMAP
```

```python
import pandas as pd
import spatialdata_io as sdio

sdata = sdio.xenium("xenium_bundle/")       # images + polygons + transcripts + table
adata = sdata.tables["table"]               # AnnData: cells x genes

tx = pd.read_parquet("xenium_bundle/transcripts.parquet")
print("Fraction of transcripts with Q >= 20:", (tx["qv"] >= 20).mean())

good = tx[tx["qv"] >= 20]
is_ctrl = good["feature_name"].str.startswith(
    ("NegControlProbe_", "NegControlCodeword_", "UnassignedCodeword_"))
print("Fraction of counts on controls:", is_ctrl.mean())
print("Fraction of transcripts outside any cell:",
      (good["cell_id"] == "UNASSIGNED").mean())
# R: obj <- Seurat::LoadXenium("xenium_bundle/", fov = "fov")
```

Transcripts per cell in Xenium are far fewer than UMIs per cell in scRNA-seq, because only panel genes are counted. In a public 10x dataset of FFPE lung cancer, the median was 58 transcripts per cell with a v1 panel and 242 with Prime 5K ([10x Genomics datasets](https://www.10xgenomics.com/datasets)). Each cell therefore carries less information than an scRNA-seq cell, but the number of cells is very large (hundreds of thousands to millions per slide) and every cell has an address.

## 5.6 Xenium compared with scRNA-seq and other platforms

Three sources, with different degrees of independence:

- **The developers' paper.** Janesick and colleagues ran Xenium, Visium and Chromium on adjacent sections of the same FFPE breast tumour and reported Xenium sensitivity on shared genes about 1.4 times that of scFFPE-seq and about 8.4 times that of Visium, by per-gene medians ([Janesick et al. 2023](https://doi.org/10.1038/s41467-023-43458-x)). These are vendor data on one tissue.
- **An FFPE imaging benchmark.** Wang and colleagues compared Xenium, CosMx and MERSCOPE on TMAs of many tumour and normal tissues: on shared genes, Xenium gave the most transcripts per gene without loss of specificity; CosMx with its 2024 chemistry came close and gave more total transcripts thanks to a broader panel; MERSCOPE was the most sensitive to sample quality ([Wang et al. 2025](https://doi.org/10.1038/s41467-025-64990-y)).
- **SPATCH.** Ren and colleagues compared Stereo-seq, Visium HD FFPE, CosMx 6K and Xenium 5K on three cancer types, using CODEX and scRNA-seq as references. Xenium 5K was more sensitive than CosMx 6K in liver cancer but less so in ovarian cancer ([Ren et al. 2025](https://doi.org/10.1038/s41467-025-64292-3)).

The general lesson: rankings between platforms depend on the tissue, the chemistry version and the normalisation. A figure such as "platform A is X times more sensitive than B" should not be used outside the study that produced it.
