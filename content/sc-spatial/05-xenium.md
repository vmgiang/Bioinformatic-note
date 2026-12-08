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

{{< figure src="images/sc-spatial/xenium.jpg" caption="**Fig. 13 | The Xenium workflow from tissue section to cell × gene matrix.** (1) An FFPE or fresh-frozen section is placed on a Xenium slide. (2) Padlock probes hybridise to target RNA and (3) are ligated into circles. (4) Rolling-circle amplification (RCA) makes many copies of each gene barcode. (5) Cyclic imaging reads the barcodes over 15 rounds, and (6) the colour sequence is decoded into gene identity (quality score ≥ 20). (7) Cell segmentation assigns transcripts to cells, giving a cell × gene matrix and *x*, *y* coordinates for every transcript. The 15 rounds are those reported for the v1 chemistry; other panels may use a different number. Steps after Janesick et al. and 10x Genomics documentation." >}}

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

## 5.7 Multimodal segmentation in detail, and how it fails

The 10x documentation describes a fixed cascade, applied after nuclei have been detected on DAPI ([10x Genomics: Xenium segmentation](https://www.10xgenomics.com/support/software/xenium-onboard-analysis/latest/algorithms-overview/segmentation)). It only applies to tissue stained with the Multi-Tissue Stain Mix of the Cell Segmentation Staining workflow; the models are custom deep-learning models trained on Xenium data from several tissues, fresh frozen and FFPE; and from XOA 4.0 segmentation runs on the deconvolved global focus images.

1. **Boundary stain (ATP1A1, E-cadherin, CD45).** The most accurate route, because the outline follows the membrane. It can split two nuclei that were merged, define cells with no nucleus in the plane of the section, and recognise multinucleate cells; nuclei that overlap an anucleate cell are assigned to it.
2. **Interior stain (18S rRNA) plus DAPI.** A deep-learning model and a nuclear-expansion step extend each nucleus to the edge of the 18S signal. The alphaSMA/vimentin interior protein stain is not used by the algorithm.
3. **Nuclear expansion.** For cells with neither stain, the nucleus is grown by 5 µm in $x$–$y$, or until it meets another cell; overlaps are resolved by a Voronoi-like rule. The default was 15 µm in XOA 1.0–1.9.

`analysis_summary.html` and `metrics_summary.csv` report the fraction of cells segmented by each of the three routes. **Read this first**: a sample in which most cells fall through to route 3 is effectively a nucleus-expansion dataset, whatever the pipeline version says.

**Error modes and how to detect them.**

- *Over-expansion (spillover).* Transcripts of a neighbour are assigned to the wrong cell. Symptom: cells co-expressing markers that should not co-occur (for example *EPCAM* with *PTPRC*, or *CD3E* with *EPCAM*); a cluster sitting exactly on the border between two tissue regions. Test: for 2–3 mutually exclusive marker pairs, count the cells positive for both. Wang and colleagues used this logic (*CD3E*/*EPCAM*, *CD4*/*CD8A*, *PPARG*/*CD68*) as a segmentation read-out ([Wang et al. 2025](https://doi.org/10.1038/s41467-025-64990-y)). Bilous and colleagues showed on more than 40 breast and lung sections that spillover can be quantified against snRNA-seq of the same tissue and corrected with SPLIT ([Bilous et al. 2026](https://doi.org/10.1038/s41592-026-03089-8)).
- *Under-segmentation.* Boundaries too tight; cytoplasmic transcripts fall outside any cell. Symptom: a high fraction of transcripts with `cell_id == "UNASSIGNED"` (the check in Section 5.5) and low transcripts per cell relative to neighbouring runs.
- *2D flattening.* The final mask is flattened to 2D, so a transcript is assigned from its $(x, y)$ only and the $z$ coordinate is ignored. In a 5 µm section, two cells stacked in $z$ can be merged, and a transcript from a cell above the nucleus plane lands in whichever cell is below it.
- *Irregular interior-stain outlines* in dense tissue, where interiors of adjacent cells touch.
- *Stain dependence.* Antibody stains vary with fixation and tissue; where boundary staining is weak the algorithm silently falls back to route 2 or 3.

**A spillover check you can run (executed).** The test above reduces to counting cells that are positive for two markers that should not co-occur. The code below uses the 10x test bundle `Xenium_V1_Human_Ovary_tiny` introduced in Section 5.14 (632 cells, three small patches). Its documentation states that such test datasets show the file format and are not meant for biological conclusions, so the numbers only illustrate the arithmetic.

```python
import scanpy as sc

adata = sc.read_10x_h5("xenium_bundle/cell_feature_matrix.h5")   # cells x panel genes
markers = ["EPCAM", "PTPRC", "CD3E", "CD68"]
pos = dict(zip(markers, (adata[:, markers].X > 0).toarray().T))   # boolean per cell
for a, b in [("EPCAM", "PTPRC"), ("EPCAM", "CD3E"), ("CD68", "CD3E")]:
    both = (pos[a] & pos[b]).sum()
    print(f"{a}+ {b}+ cells: {both} of {adata.n_obs} ({both / adata.n_obs:.1%})")
# EPCAM+ PTPRC+ cells: 102 of 632 (16.1%)
# EPCAM+ CD3E+ cells: 17 of 632 (2.7%)
# CD68+ CD3E+ cells: 6 of 632 (0.9%)
```

A positive call here means at least one transcript, so the figure is an upper bound that mixes true spillover with chance co-detection. Run the same count after resegmentation and compare the two values: a better segmentation lowers the epithelial-immune fraction without changing the marker genes.

**Replacing the segmentation (not executed here).** The three external tools read different inputs. Cellpose works on the DAPI image and returns a label mask; Baysor and ProSeg work on the transcript table. Xenium Ranger `import-segmentation` rebuilds the cell-by-gene matrix from any of them. The Cellpose-SAM weights are a 1.15 GB download on first use, and a CPU run on a 7 GB machine was killed for lack of memory; use a GPU or at least 16 GB.

```python
import numpy as np, tifffile
from cellpose import models                      # Cellpose 4.x

img = tifffile.imread("xenium_bundle/morphology_focus/ch0000_dapi.ome.tif")  # XOA 4.0 layout
model = models.CellposeModel(gpu=True)
masks, flows, styles = model.eval(img, batch_size=8)   # 0 = background, 1..N = nuclei
np.save("nuclei.npy", masks.astype("uint32"))
```

```bash
# Cellpose masks -> new matrix; nuclei are grown by 5 um to approximate cells
xeniumranger import-segmentation --id=seg_cellpose --xenium-bundle=xenium_bundle \
    --nuclei=nuclei.npy --expansion-distance=5 --localcores=8 --localmem=32

# Baysor: transcript-based segmentation (columns are those of transcripts.parquet)
python -c "import pandas as pd; t = pd.read_parquet('xenium_bundle/transcripts.parquet'); \
t = t[(t.qv >= 20) & t.is_gene]; \
t[['x_location','y_location','z_location','feature_name']].to_csv('molecules.csv', index=False)"
baysor run -x x_location -y y_location -z z_location -g feature_name \
    -m 20 -s 8 -p -o baysor_out molecules.csv
xeniumranger import-segmentation --id=seg_baysor --xenium-bundle=xenium_bundle \
    --transcript-assignment=baysor_out/segmentation.csv \
    --viz-polygons=baysor_out/segmentation_polygons_2d.json --units=microns

# ProSeg: reads the transcript table directly and writes a SpatialData store
proseg --xenium xenium_bundle/transcripts.parquet --output-spatialdata proseg.zarr --nthreads 8
```

In the Baysor call `-m` is the minimum number of molecules per cell and `-s` the expected cell radius in the units of the coordinates (micrometres for Xenium); both need tuning per tissue. The output file names `segmentation.csv` and `segmentation_polygons_2d.json` follow the Baysor and Xenium Ranger documentation, but the Baysor and ProSeg commands above were not run here; check them against the versions installed.

> [!NOTE] Worked example: how much area does nuclear expansion add?
>
> Take a nucleus of radius 4 µm (area $\pi \cdot 4^2 = 50.3$ µm²; illustrative value). Expanding by 5 µm gives a radius of 9 µm, so the cell area is $\pi \cdot 9^2 = 254.5$ µm², i.e. $(9/4)^2 = 5.06$ times the nucleus area. Expanding by 15 µm (the pre-2.0 default) gives radius 19 µm, area 1,134.1 µm² and a ratio of $(19/4)^2 = 22.56$. At 5 µm, the part of the cell outside the nucleus is $1 - 16/81 = 80.2\%$ of the area; at 15 µm it is $1 - 16/361 = 95.6\%$. So a 15 µm expansion draws almost the whole cell area from outside the nucleus, in tissue where neighbouring nuclei are often closer than 30 µm apart; the area then overlaps neighbours, and the overlap rule, not biology, decides who owns the border transcripts. In real tissue the expansion stops where it meets another cell, which bounds the contamination, but the arithmetic shows why route 3 is the least trustworthy and why the default was reduced to 5 µm in XOA 2.0.

## 5.8 Estimating the false-discovery rate of transcript calls

Two kinds of control exist in a Xenium v1 panel: **negative-control probes** (probes against sequences absent from the sample, 20 per panel; they report non-specific probe binding plus decoding errors), **negative-control codewords** (valid codewords assigned to no probe, 40 per panel; they report only decoding errors, because no probe exists; the output also contains `UnassignedCodeword_` features). Because the controls are sampled as if they were genes, the number of false calls per gene can be extrapolated from them. Wang and colleagues used the following definition for blank barcodes and, in the same way, for negative probes ([Wang et al. 2025](https://doi.org/10.1038/s41467-025-64990-y)):

$$
\mathrm{FDR}(\%) = \frac{\text{blank-barcode calls}}{\text{total calls}} \times \frac{\text{number of panel genes}}{\text{number of blank barcodes}} \times 100 .
$$

The first factor is the fraction of all calls that are blank; the second scales it from the number of blank codewords to the number of real genes, so that the estimate does not depend on how many controls the panel contains. They also counted a gene as "detected above noise" when its count exceeded the mean of the negative controls by two standard deviations.

> [!NOTE] Worked example: FDR and per-gene noise threshold
>
> A run with a 300-gene panel gives 8,000,000 calls with $Q \ge 20$ (all categories, controls included). Of these, 96 fall on the 40 negative-control codewords and 70 on the 20 negative-control probes (invented numbers).
>
> 1. Codeword FDR: $96 / 8{,}000{,}000 = 1.2 \times 10^{-5}$; times $300 / 40 = 7.5$ gives $9 \times 10^{-5}$; times 100 gives **0.009%**.
> 2. Probe FDR: $70 / 8{,}000{,}000 = 8.75 \times 10^{-6}$; times $300 / 20 = 15$ gives $1.3125 \times 10^{-4}$; times 100 gives **0.013%**. The probe-based figure is higher because probes also capture non-specific binding. Use the larger of the two as the working estimate.
> 3. Expected false calls per gene, from probes: $70 / 20 = 3.5$ (codewords: $96 / 40 = 2.4$). Over the whole panel: $3.5 \times 300 = 1{,}050$ false calls, i.e. 0.013% of 8,000,000.
> 4. Noise threshold for a single gene, treating control counts as Poisson with mean 3.5 (sd $= \sqrt{3.5} = 1.87$): mean + 2 sd = $3.5 + 3.74 = 7.24$, so a gene needs at least 8 counts in the region of interest to count as detected. The Poisson probability of seeing 8 or more counts from noise alone is 0.027.
> 5. Per-gene false fraction: a gene with 25 counts has $3.5 / 25 = 14\%$ of its counts expected to be noise; a gene with 40,000 counts has 0.009%.
>
> The global FDR is tiny, but the per-gene fraction is not. Reporting only the global figure hides exactly the lowly expressed genes that are most often interpreted as rare-cell markers.

**The same FDR from the transcript table (executed).** The formula above needs only the `codeword_category` column of `transcripts.parquet`, which labels each call as a gene, a negative-control probe, a negative-control codeword and so on.

```python
import pandas as pd

tx = pd.read_parquet("xenium_bundle/transcripts.parquet",
                     columns=["feature_name", "qv", "codeword_category"])
tx = tx[tx["qv"] >= 20]
cat = tx["codeword_category"].astype(str)
n_total = len(tx)
panel = tx.loc[cat.isin(["predesigned_gene", "custom_gene"]), "feature_name"].nunique()
for kind in ["negative_control_codeword", "negative_control_probe"]:
    n_calls = (cat == kind).sum()
    n_feat = tx.loc[cat == kind, "feature_name"].nunique()
    fdr = n_calls / n_total * panel / n_feat * 100
    print(f"{kind}: {n_calls} calls on {n_feat} controls -> FDR {fdr:.3f}%")
# negative_control_codeword: 15 calls on 10 controls -> FDR 0.344%
# negative_control_probe: 4 calls on 3 controls -> FDR 0.306%
```

On the ovary test bundle (174,633 calls with $Q \ge 20$; 401 panel genes) this gives about 0.3%. Only 10 control codewords and 3 control probes were observed in the three patches, so the estimate rests on 15 and 4 calls and is very noisy; a full slide, where every control is seen many times, gives a far more stable estimate. Use the number of controls that are actually present in `gene_panel.json` rather than the nominal 40 and 20 if a custom panel changed them.

Two limits. First, controls measure only error types they can reproduce: probe cross-hybridisation to a related gene is invisible to them (see the off-target warning in Section 5.3). Second, the noise is not uniform in space: spillover from highly expressed neighbours (Section 5.7) puts false counts of a gene into cells that do not express it, and negative controls average over the whole slide. Count negative-control calls per cell (`control_probe_counts` in `cells.parquet`) and map them; a region with high control density is a failed or damaged region, not a biological one.

## 5.9 Custom panel design

A custom or add-on panel is designed in the Xenium Panel Designer from a list of genes and a reference expression dataset. Rules that follow from the chemistry and from the design tool's documentation:

- **Start from the question, not from the gene list.** Rank candidate genes in priority order (the tool expects target genes submitted from most to least important). A typical split for a few-hundred-gene panel is cell-type markers (several per type, chosen from scRNA-seq of the same tissue) first, then pathway or state genes (proliferation, hypoxia, interferon response, exhaustion), then ligand–receptor pairs or drug targets; there is no vendor rule for the proportions.
- **Use a matched reference.** The designer predicts which genes are so abundant that they will crowd the image, from a reference scRNA-seq dataset; the closer the reference is to your tissue, the better the prediction. Genes missing from the reference are imputed at the 90th percentile of the cell types in which they are missing ([10x Genomics: Panel Designer summary](https://www.10xgenomics.com/support/software/xenium-panel-designer/latest/analysis/xenium-panel-designer/interpret-xenium-panel-design-summary)).
- **Respect the optical budget.** The design summary expresses expression load in transcripts per 10,000 (TP10K). For Xenium v1 custom panels the recommended ceiling is 400 TP10K for a cell type, and a gene above 120 TP10K lies in the red zone; yellow means optimisation is suggested and red means it is strongly recommended. The thresholds rise with the number of imaging cycles (15 for v1, 36 for Prime), so a limit that is red for a v1 panel is not automatically red for Prime. If a marker such as *KRT19* or a collagen exceeds the limit, replace it with a lower-expressed marker of the same type rather than keeping it.
- **Probe sets set sensitivity.** The designer builds probe sets over as many isoforms as possible from GENCODE BASIC; v1 genes have up to 8 probe sets, Prime pre-designed panels default to 3 and custom Prime panels to 5. A gene with fewer than 3 probe sets risks not being detected, and halving the probe sets from 8 to 4 lowers detection efficiency by about 50% ([10x Genomics: panel design concepts](https://www.10xgenomics.com/support/software/xenium-panel-designer/latest/analysis/introduction/xenium-panel-design-concepts-terms)). Short genes and genes with few unique exons get few probe sets: weigh their selection accordingly.
- **Read the off-target score** (0 = perfect BLAST match to another gene, 1 = no alignment; mismatches near the ligation junction raise the score). Close paralogues (tubulins, HLA genes, histones, keratins) are the usual failures ([Hallinan et al. 2025](https://doi.org/10.7554/eLife.107070)).
- **Add-on versus stand-alone.** Add-on panels (up to 100 genes) share the optical budget of the base panel: a few strongly expressed add-ons can crowd the whole panel. A design cannot be changed after it is finalised.

## 5.10 Xenium Prime 5K and the protein option

Facts confirmed on the 10x product page ([10x Genomics: Prime 5K](https://www.10xgenomics.com/products/xenium-5k-panel)): predesigned Human and Mouse Pan Tissue & Pathways panels of 5,006 genes, plus up to 100 custom add-on genes; FFPE, fresh frozen and tissue microarrays; two slides per run (up to 472 mm² of tissue); run time under 6 days; same-section protein detection by immunofluorescence listed as a capability. The product page gives no detail on probe design or amplification. The design documentation adds that Prime uses 36 imaging cycles, against 15 for v1, with four colour channels. Practical consequences: more genes per cell are detectable (the 10x lung dataset above: median 58 transcripts per cell with v1, 242 with Prime 5K), vendor run times go from about 2 days (v1) to under 6 days, and more transcripts per cell mean larger transcript tables, which is why columnar formats such as Parquet matter (Section 5.5). Details of the protein workflow (antibody panel, number of targets) were not verifiable from the vendor pages consulted and are not given here.

## 5.11 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Phred-style decoding score ($Q$) | Probability of misdecoding can be estimated per transcript from image quality and codeword distance | Filtering transcripts at $Q \ge 20$ | Xenium Onboard Analysis | Calibrated on controls; blind to probe cross-hybridisation |
| Poisson model of control counts | False calls arrive independently at equal rate per control | FDR and per-gene detection thresholds (Section 5.8) | Custom code on `transcripts.parquet` | Over-dispersion in space; controls do not sample spillover |
| Nucleus expansion (Voronoi-like) | Cytoplasm is within a fixed distance of the nucleus | Fallback segmentation | XOA, Xenium Ranger | Wrong in large, elongated or multinucleate cells |
| Deep-learning cell segmentation | Morphology stains show boundaries | Primary segmentation | XOA multimodal; Cellpose ([Stringer et al. 2021](https://doi.org/10.1038/s41592-020-01018-x)) | Needs stain; generalises only to trained tissue types |
| Transcript-composition models | Neighbouring transcripts of the same cell type are more likely to come from the same cell | Segmentation that uses RNA itself | Baysor ([Petukhov et al. 2022](https://doi.org/10.1038/s41587-021-01044-w)) | Needs a cell-size prior; compute-heavy on large tables |
| Cell-simulation segmentation | Cell shapes fit a generative model of transcript positions | Segmentation without a prior mask | ProSeg ([Jones et al. 2025](https://doi.org/10.1038/s41592-025-02697-0)) | Newer; check on your own tissue |
| Reference-based decomposition | Each observed profile is a mixture of reference cell-type profiles | Spillover correction, per-cell purification | SPLIT ([Bilous et al. 2026](https://doi.org/10.1038/s41592-026-03089-8)); RCTD ([Cable et al. 2022](https://doi.org/10.1038/s41587-021-00830-w)) | Needs a matched snRNA-seq or scRNA-seq reference |

Choice. Use the vendor cascade when stains worked and the report shows that most cells were segmented by routes 1 and 2. Rerun with a transcript-aware method (Baysor, ProSeg) or a membrane-stain model (Cellpose) when the marker-pair test of Section 5.7 flags hybrid cells. Use reference-based decomposition when the question depends on rare populations (for example exhausted T cells inside tumour), because contamination from abundant neighbours is of the same size as the signal.

## 5.12 Research directions and applications

### 5.12.1 Research directions

- **Contamination as a first-class quantity.** Spillover is now measured against matched nuclei profiles and corrected, rather than ignored ([Bilous et al. 2026](https://doi.org/10.1038/s41592-026-03089-8)); expect segmentation-free or contamination-aware methods to be standard in pipelines.
- **Probe-level QC.** Systematic off-target screening of commercial panels ([Hallinan et al. 2025](https://doi.org/10.7554/eLife.107070)) argues for per-gene reliability flags released with each panel.
- **Prime 5K and protein-plus-RNA.** The shift from 300-gene panels to about 5,000 genes brings Xenium closer to scRNA-seq depth; same-section protein would help validate cell types where RNA markers are weak.
- **Independent benchmarks that follow chemistry.** Chemistry updates move the numbers (Section 6.8), so benchmark time-stamping and reporting of software versions become part of good practice.

### 5.12.2 Applications

- **Tumour microenvironment in FFPE archives.** Janesick and colleagues resolved DCIS and invasive tumour regions in breast cancer by combining Xenium with Visium and Chromium Flex ([Janesick et al. 2023](https://doi.org/10.1038/s41467-023-43458-x)). The same design transfers to archival FFPE blocks.
- **Translational biomarkers.** Spatial signatures can link tumour-cell state to immune context at defined disease stages. A Japanese study of lung adenocarcinoma, for example, profiled 30 patients across non-invasive and invasive stages with spatial transcriptome sequencing plus in situ RNA profiling ([Takano et al. 2024](https://doi.org/10.1038/s41467-024-54671-7)).
- **Southeast Asia.** No peer-reviewed Xenium study on a Vietnamese cohort was found (OpenAlex, December 2026); this is an open niche for Vietnamese FFPE tumour archives, where panel design should use scRNA-seq references from the same population.

## 5.13 Exercises

<details>
<summary><strong>Exercise 5.1.</strong> A 250-gene run gives 5,000,000 calls with Q ≥ 20, of which 50 are on the 40 negative-control codewords. Compute the codeword FDR, the expected false calls per gene, and the fraction of false counts in a gene with 10 counts.</summary>

$50 / 5{,}000{,}000 = 1 \times 10^{-5}$; times $250 / 40 = 6.25$ gives $6.25 \times 10^{-5}$; times 100 gives FDR = **0.00625%**. Expected false calls per gene: $50 / 40 = 1.25$. For a gene with 10 counts the noise share is $1.25 / 10 = 12.5\%$. Check: $1.25 \times 250 = 312.5$ false calls overall, equal to $5{,}000{,}000 \times 0.0000625$.
</details>

<details>
<summary><strong>Exercise 5.2.</strong> A nucleus has radius 5 µm. By what factor does its area grow with a 5 µm and with a 15 µm expansion? What does that say about the XOA 2.0 change in default?</summary>

Radius 10 µm: area ratio $(10/5)^2 = 4$. Radius 20 µm: $(20/5)^2 = 16$. A 15 µm expansion multiplies the area by 16, so in dense tissue neighbouring expanded nuclei overlap heavily and the border transcripts are assigned by the overlap rule rather than by biology; 5 µm limits the area to 4 times the nucleus and reduces the chance of capturing neighbours' transcripts. The ratio grows with the square of the expansion, so a 3-fold increase of distance is more than a 3-fold increase of area.
</details>

<details>
<summary><strong>Exercise 5.3.</strong> In the Xenium v1 designer summary, a custom gene is at 150 TP10K and a cell type totals 450 TP10K. Which thresholds are crossed and what do you do?</summary>

The per-gene red threshold is 120 TP10K for v1, so the gene is in the red zone; the cell-type ceiling is 400 TP10K, so the cell type is in the yellow zone (optimisation suggested). Replace the gene with a lower-expressed marker of the same cell type; this also lowers the cell-type total. Check that the reference matches your tissue, since both numbers are predicted from the reference, not measured.
</details>

## 5.14 Try it on real data

**Dataset.** `Xenium_V1_Human_Ovary_tiny` from the 10x Genomics Xenium example-data page ([Xenium example data](https://www.10xgenomics.com/support/software/xenium-onboard-analysis/latest/resources/xenium-example-data)): a human ovary section run with a Xenium v1 panel, trimmed to three 640-pixel patches across two fields of view. The zip is 27 MB (28.3 MB on disk), unpacks to the standard bundle of Section 5.5 and holds 632 cells and 228,126 transcripts. It is a format test: use it to check that the code runs, not to draw biology. For a real tissue at full scale, the same code applies to `Xenium_FFPE_Human_Breast_Cancer_Rep1` (Xenium v1, 313 genes, 167,780 cells, `_outs.zip` of 9.9 GB), the dataset of [Janesick et al. 2023](https://doi.org/10.1038/s41467-023-43458-x) (GEO series [GSE243280](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243280)); its matrix alone is only 12 MB and can be fetched without the images.

```bash
# download and unpack (27 MB)
mkdir -p xenium && cd xenium
wget https://cf.10xgenomics.com/samples/xenium/4.0.0/Xenium_V1_Human_Ovary_tiny/Xenium_V1_Human_Ovary_tiny_outs.zip
unzip -q Xenium_V1_Human_Ovary_tiny_outs.zip -d xenium_bundle

# full-scale alternative: matrix and cell table only (12 MB + 3.5 MB)
B=https://cf.10xgenomics.com/samples/xenium/1.0.1/Xenium_FFPE_Human_Breast_Cancer_Rep1
wget $B/Xenium_FFPE_Human_Breast_Cancer_Rep1_cell_feature_matrix.h5
wget $B/Xenium_FFPE_Human_Breast_Cancer_Rep1_cells.parquet
```

**Environment (assumed).** Python 3.13, `scanpy` 1.13, `spatialdata-io` 0.7, `pandas`, `leidenalg`/`python-igraph` (for `flavor="igraph"`); `pip install scanpy spatialdata-io python-igraph`. The run below took about 95 s on 2 shared cores (memory was not measured; the images dominate it).

```python
import scanpy as sc
import spatialdata_io as sdio

sdata = sdio.xenium("xenium_bundle/")              # images, labels, points, shapes, table
adata = sdata.tables["table"]                      # control features are already removed
print(adata.shape)                                 # (632, 403)

sc.pp.calculate_qc_metrics(adata, percent_top=None, inplace=True)   # panel < 500 genes
print(adata.obs["total_counts"].median(), adata.obs["n_genes_by_counts"].median())
print(adata.obs[["cell_area", "nucleus_area"]].median())

adata = adata[adata.obs["total_counts"] >= 10].copy()
sc.pp.normalize_total(adata); sc.pp.log1p(adata)
sc.pp.pca(adata, n_comps=20); sc.pp.neighbors(adata, n_pcs=15)
sc.tl.leiden(adata, resolution=0.8, flavor="igraph", n_iterations=2, directed=False)
sc.pl.embedding(adata, basis="spatial", color="leiden")           # clusters in tissue space
```

**What you should see.** `sdio.xenium` prints a SpatialData object with an image (`morphology_focus`), two label layers, `transcripts` (228,126 points), `cell_boundaries` and `nucleus_boundaries` (632 shapes each) and one table of shape (632, 403). Median transcripts per cell 255.5, median genes per cell 83, median cell area 70.2 µm² and nucleus area 28.1 µm² (a cell about 2.5 times its nucleus, consistent with the 5 µm expansion of Section 5.7); 8 Leiden clusters at resolution 0.8. The fraction of calls with $Q \ge 20$ is 76.6% on this test bundle, and 1.8% of those calls have `cell_id == "UNASSIGNED"` (the checks of Section 5.5). The embedding plot should show clusters occupying contiguous patches of tissue; salt-and-pepper clusters would point to a segmentation problem. The Cellpose, Baysor and ProSeg commands of Section 5.7 were not run on this bundle.
