---
title: "11. Ten common mistakes"
linkTitle: "11. Ten common mistakes"
weight: 11
math: true
prev: /sc-spatial/10-spatial-analysis
next: /sc-spatial/12-exercises
---

Each entry gives the **symptom** (what you will see), the **reason** it happens, and the **fix**. Use the list as a pre-submission checklist: for each item, be able to say what you did.

## The ten core mistakes

1. **Batch confounded with condition.**
   - *Symptom:* the top principal component or the integration result separates exactly by condition and by processing day, and the "disease signature" is also a "run 2 signature".
   - *Why:* if all cases were prepared in one batch and all controls in another, batch and biology are the same variable; no model can separate them afterwards.
   - *Fix:* decide at design time. Put cases and controls in every batch (blocking), randomise slide and lane positions, record batch variables, and check the design table before sequencing. If the damage is done, say so and treat the result as hypothesis-generating.

2. **Pseudoreplication.**
   - *Symptom:* thousands of "significant" genes with p-values of $10^{-50}$ from a comparison of 3 patients against 3, and very small p-values for genes with tiny effects.
   - *Why:* cells or spots from one patient are correlated (shared genotype, handling, and in spatial data, proximity), so the effective sample size is closer to the number of patients than the number of cells ([Zimmerman et al. 2021](https://doi.org/10.1038/s41467-021-21038-1); [Squair et al. 2021](https://doi.org/10.1038/s41467-021-25960-2)).
   - *Fix:* aggregate to pseudobulk per sample (per cell type, and per region in spatial data) and use edgeR, DESeq2 or limma; or use a mixed model with a sample random effect. Worked example in Section 10.8.

3. **Double dipping.**
   - *Symptom:* cluster markers with extreme p-values; "differentially expressed" genes between clusters that were defined from the same genes.
   - *Why:* clusters were chosen because the cells differ on these genes, so testing the same genes for a difference is circular and the null distribution is wrong ([Neufeld et al. 2022](https://doi.org/10.1093/biostatistics/kxac047)).
   - *Fix:* use marker p-values only to rank genes, not as evidence; confirm in an independent sample or by orthogonal measurement; or use count splitting, which divides the counts into two independent parts, one for clustering and one for testing.

4. **Reading UMAP as data.**
   - *Symptom:* statements such as "cluster A is more similar to B than to C because they are closer", or conclusions from the size of an island.
   - *Why:* UMAP and t-SNE preserve local neighbourhoods but not global distances or densities, and the layout changes with parameters and seed ([Chari & Pachter 2023](https://doi.org/10.1371/journal.pcbi.1011288)).
   - *Fix:* use the 2D map for display only; measure relationships in PCA space or on the kNN graph, and show that a conclusion holds under different seeds and parameters.

5. **Over-correction.**
   - *Symptom:* after integration, a rare cell type or a real condition difference has vanished; cells of different types are mixed.
   - *Why:* the method treats biological variation that correlates with batch as batch effect; strong correction pulls unrelated populations together. Benchmarks show that methods trade removal of batch effects against conservation of biology ([Luecken et al. 2022](https://doi.org/10.1038/s41592-021-01336-8)).
   - *Fix:* start with the weakest method that works (PCA plus Harmony, [Korsunsky et al. 2019](https://doi.org/10.1038/s41592-019-0619-0)); score both batch mixing and conservation of known labels; and run differential expression on the raw counts with batch as a covariate, never on the corrected values.

6. **Ignoring ambient RNA and doublets.**
   - *Symptom:* a marker of one cell type (haemoglobin, insulin, immunoglobulin genes) in every cluster; clusters with markers of two lineages and about twice the median UMIs.
   - *Why:* free RNA in the suspension is captured by all droplets; two cells in one droplet give a hybrid profile.
   - *Fix:* estimate contamination with SoupX ([Young & Behjati 2020](https://doi.org/10.1093/gigascience/giaa151)) or CellBender ([Fleming et al. 2023](https://doi.org/10.1038/s41592-023-01943-7)); call doublets with a method chosen after a benchmark ([Xi & Li 2021](https://doi.org/10.1016/j.cels.2020.11.008)) and remove them before clustering; do not name a cluster without checking that its defining genes are not ambient.

7. **Copying QC thresholds.**
   - *Symptom:* a cell type is missing after filtering: cardiomyocytes, neurons or neutrophils with physiologically high %mt or low RNA content.
   - *Why:* a fixed threshold (for instance "mt greater than 5%") comes from another tissue or protocol.
   - *Fix:* use MAD-based thresholds per sample (Section 7.5), look at the filtered cells' markers, and keep a "low-quality" flag rather than deleting cells until you know what they are.

8. **Treating a Visium spot as a cell.**
   - *Symptom:* a "cell type" label for a spot; per-spot expression compared as if it were per-cell.
   - *Why:* a 55-µm spot holds several cells, and with 100-µm spacing about 73% of the tissue is not measured at all.
   - *Fix:* deconvolve (Section 10.6) and report proportions; describe results at the spot level; use Visium HD or imaging data when single cells are required.

9. **Not checking segmentation.**
   - *Symptom:* cells carrying markers that should be mutually exclusive (*PTPRC* with *EPCAM*); clusters that are "doublets" of neighbouring types; unusually large cells.
   - *Why:* nuclear expansion assigns the transcripts of a neighbour to the wrong cell.
   - *Fix:* compute the exclusive-marker fraction (Section 10.3), compare two segmentation methods, and map low-quality cells on the tissue.

10. **No baseline.**
    - *Symptom:* a new method or foundation model is reported without a simple comparison; gains disappear when PCA plus Harmony, or a linear model, is run with the same inputs.
    - *Why:* sophisticated methods are tuned on the authors' benchmark; simple methods are often tied or better in new data.
    - *Fix:* always run the baseline with identical preprocessing, report both, and prefer the simpler method if the difference is within noise.

## Further pitfalls

11. **SVG lists that only repeat the markers.**
    - *Symptom:* spatially variable genes are the marker genes of the cell types that occupy different regions.
    - *Why:* composition varies in space, so every marker of a regional cell type is spatially variable.
    - *Fix:* test within one cell type, or include composition in the model (Section 10.4); state which category of SVG you mean.

12. **Treating spatial p-values as calibrated.**
    - *Symptom:* thousands of SVGs at tiny p-values, a list that differs strongly between two methods, and top genes that look patchy or noisy on the map.
    - *Why:* most SVG methods are poorly calibrated and their lists differ ([Li et al. 2025](https://doi.org/10.1186/s13059-025-03731-2)).
    - *Fix:* run Moran's $I$ plus one model-based method; rank by effect size; inspect the top genes on the tissue.

13. **Deconvolution with the wrong reference.**
    - *Symptom:* proportions of a cell type that is physiologically impossible in a region; a type "appearing" in a region where it cannot be.
    - *Why:* a cell type absent from the reference is redistributed among the types present.
    - *Fix:* use a reference from the same tissue, annotate at the level the spots can resolve, and validate on a marker not used in the model.

14. **Mixing coordinate units or the wrong neighbourhood.**
    - *Symptom:* neighbourhood radii that give 2 or 200 neighbours; Visium and Xenium results that cannot be compared.
    - *Why:* pixels and micrometres are mixed, or one graph (6 hexagonal neighbours) is applied to data with a different geometry.
    - *Fix:* store the coordinate unit in the object, choose the graph by data type (Section 10.1), and report $k$ or the radius.

15. **Calling enrichment an interaction.**
    - *Symptom:* a high neighbourhood-enrichment z-score is reported as cell–cell communication.
    - *Why:* two cell types that share a region are adjacent without interacting; enrichment is about arrangement only.
    - *Fix:* permute within domains, add distance-resolved co-occurrence and support interaction with ligand–receptor expression and an orthogonal assay (Section 10.5).

16. **Domains that depend on one parameter.**
    - *Symptom:* tissue domains that change with $k$, with the weight $\lambda$ in BANKSY, or with the random seed.
    - *Why:* clustering imposes the number of groups; benchmarks show that the methods are complementary, not interchangeable ([Yuan et al. 2024](https://doi.org/10.1038/s41592-024-02215-8)).
    - *Fix:* show several values of the parameter, check agreement with histology and between two methods, and report the choice.

## A one-page checklist

- Is each condition represented in every batch, and is the design table in the supplement?
- Is the replicate the patient (or the independent section), with pseudobulk or a random effect used for tests?
- Were ambient RNA and doublets estimated and removed before clustering?
- Do QC thresholds come from the data (MADs per sample) and not from another paper?
- Are marker p-values used for ranking only, and is the annotation supported by a second source?
- For imaging data: has segmentation been checked with exclusive markers on the tissue?
- For spot data: are results stated as mixtures and the unmeasured fraction acknowledged?
- Does every sophisticated result beat PCA plus Harmony, or a linear model, with identical inputs?
- Are $k$, $\lambda$, radii and random seeds reported, and does the conclusion survive changing them?

For the best-practice workflow behind these checks, see [Heumos et al. 2023](https://doi.org/10.1038/s41576-023-00586-w).
