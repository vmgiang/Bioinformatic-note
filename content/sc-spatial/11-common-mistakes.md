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

## How to check each of these

Each mistake above can be tested in a few lines on a public dataset. The blocks below follow the numbering of the lists above. The datasets are those of Sections [9.12]({{< relref "/sc-spatial/09-downstream.md#912-try-it-on-real-data" >}}) and [10.12]({{< relref "/sc-spatial/10-spatial-analysis.md#1012-try-it-on-real-data" >}}): the Kang et al. 2018 PBMC data (GEO GSE96583; `kang.h5ad` is built in Section 9.12, step A1), the scvi-tools heart cell atlas subsample, the 10x Genomics Visium mouse brain section `V1_Adult_Mouse_Brain` and the Moffitt et al. 2018 MERFISH data, both as packaged by Squidpy. All blocks were run in those environments in December 2026. A check that comes back clean is as informative as one that fails: it says that the data can bear the analysis planned. Mistakes 2, 5 and 10 are tested by comparisons that are already worked out in Section 9.12 and are only summarised here.

**1. Batch confounded with condition: tabulate the design first.** A cell type missing from a source cannot be corrected for that source.

```python
# Mistake 1. Dataset: heart cell atlas subsample (scvi-tools, 4 sources, 14 donors). Is the batch variable nested in the biology?
import scvi, pandas as pd
adata = scvi.data.heart_cell_atlas_subsampled()
print(pd.crosstab(adata.obs.cell_type, adata.obs.cell_source).iloc[:6])       # cell types missing from a source cannot be corrected for it
print(pd.crosstab(adata.obs.donor, adata.obs.cell_source).gt(0).sum(axis=1).value_counts())  # in how many sources does each donor appear?
```

Result: adipocytes occur only in the two nuclei sources (85 and 60 cells), mesothelial cells in 3 whole cells and 14 nuclei, and of the 14 donors 7 appear in only one source, 4 in two and 3 in three. The second line prints the number of sources (index) and the number of donors (count).

**2. Pseudoreplication: run a comparison in which nothing differs.** Step A3 of Section 9.12 splits 8 unstimulated donors 4 against 4 and tests CD14+ monocytes: the cell-level Wilcoxon test calls 75 genes at FDR 5%, the pseudobulk PyDESeq2 model calls 0 of 4,201.

**3. Double dipping: cluster on one half of the counts, test on the other.** Binomial thinning gives two count matrices that are independent under a Poisson model (overdispersed counts need the negative binomial version in the `countsplit` package, so the numbers below are an approximation).

```python
# Mistake 3. Dataset: Kang 2018 PBMC (GSE96583), control CD4 T cells. Same cells, same genes: cluster and test on all counts vs on split counts.
import numpy as np, scanpy as sc
from sklearn.cluster import KMeans
adata = sc.read_h5ad("kang.h5ad"); adata = adata[(adata.obs.condition == "ctrl") & (adata.obs.cell_type == "CD4 T cells")].copy()
rng = np.random.default_rng(0)
X = adata.layers["counts"].tocsr(); X1 = X.copy(); X1.data = rng.binomial(X.data.astype(int), 0.5).astype("float32"); X2 = X - X1   # binomial thinning (Poisson assumption)
def cluster_then_test(Xc, Xt):
    a = sc.AnnData(Xc.copy()); sc.pp.normalize_total(a); sc.pp.log1p(a); sc.pp.highly_variable_genes(a, n_top_genes=2000, subset=True)
    sc.pp.pca(a, n_comps=20); a.obs["cl"] = KMeans(2, n_init=10, random_state=0).fit_predict(a.obsm["X_pca"]).astype(str)   # two groups, as if two sub-clusters
    t = sc.AnnData(Xt.copy()); t.obs["cl"] = a.obs["cl"].values; sc.pp.normalize_total(t); sc.pp.log1p(t)
    sc.tl.rank_genes_groups(t, "cl", groups=["0"], reference="1", method="wilcoxon", n_genes=t.n_vars)
    return int((sc.get.rank_genes_groups_df(t, "0").pvals_adj < 0.05).sum())
print("same counts for clustering and testing :", cluster_then_test(X, X))
print("count splitting (cluster X1, test X2)  :", cluster_then_test(X1, X2))
```

Result: for the same control CD4 T cells divided into two groups, testing on the counts that defined the groups gives 662 genes at FDR 5%; clustering on one half and testing on the other gives 293. Both numbers are above zero because CD4 T cells really are heterogeneous (naive and memory states), so the check shows how much of the first number is circularity (more than half here), not that there is no signal.

**4. UMAP as data: does the geometry between clusters survive a change of seed?** Compare the distances between cell-type centroids in PCA space with those in each UMAP.

```python
# Mistake 4. Dataset: Kang 2018 PBMC (GSE96583), control cells. Do inter-cluster relationships survive a change of UMAP seed?
import numpy as np, scanpy as sc
from scipy.spatial.distance import pdist
from scipy.stats import spearmanr
adata = sc.read_h5ad("kang.h5ad"); adata = adata[adata.obs.condition == "ctrl"].copy()
sc.pp.normalize_total(adata); sc.pp.log1p(adata); sc.pp.highly_variable_genes(adata, n_top_genes=2000, subset=True); sc.pp.pca(adata, n_comps=30); sc.pp.neighbors(adata)
cent = lambda emb: np.vstack([emb[(adata.obs.cell_type == c).values].mean(0) for c in adata.obs.cell_type.cat.categories if c in set(adata.obs.cell_type)])
adata.obs["cell_type"] = adata.obs.cell_type.astype("category")
d_pca = pdist(cent(adata.obsm["X_pca"]))
for seed in (0, 1, 2):
    sc.tl.umap(adata, random_state=seed); print(f"seed {seed}: Spearman(PCA centroid distances, UMAP centroid distances) = {spearmanr(d_pca, pdist(cent(adata.obsm['X_umap'])))[0]:.2f}")
```

Result: Spearman correlations of 0.66, 0.62 and 0.70 between the PCA and UMAP centroid distances for three seeds: the UMAP preserves the ranking of distances only partly, and differently for each seed, so "closer on the map" is not a measurement.

**5. Over-correction:** score batch mixing and conservation of labels together, as in step B of Section 9.12 (PCA, Harmony, Scanorama, scVI and scANVI on the heart atlas). A method that raises the batch entropy while lowering the ARI with the annotated types is erasing biology; in that run Scanorama mixed sources (0.359 against 0.227 for PCA) without improving the ARI (0.589 against 0.600).

**6. Ambient RNA: look for a gene that a cell type cannot express.**

```python
# Mistake 6. Dataset: Kang 2018 PBMC (GSE96583), control cells. Does a haemoglobin gene appear in cells that cannot make it?
import numpy as np, scanpy as sc
adata = sc.read_h5ad("kang.h5ad"); adata = adata[adata.obs.condition == "ctrl"].copy()
adata.obs["hb_counts"] = adata[:, ["HBB", "HBA1", "HBA2"]].layers["counts"].toarray().sum(axis=1)
adata.obs["umis"] = np.asarray(adata.layers["counts"].sum(axis=1)).ravel()
print(adata.obs.groupby("cell_type", observed=True).agg(cells=("umis", "size"), median_umis=("umis", "median"), frac_hb_positive=("hb_counts", lambda v: (v > 0).mean())).round(3))
```

Result: haemoglobin transcripts (*HBB*, *HBA1*, *HBA2*) are detected in 8% to 18% of T, B, NK and monocyte cells and in 30% of megakaryocytes (122 cells), none of which makes haemoglobin: the signature of free RNA in the droplets. The fraction is highest in the cell types with the lowest RNA content, which is also what makes them sensitive to a subtraction method. Estimate and remove it with SoupX or CellBender (neither is run here).

**7. Copied QC thresholds: apply MAD thresholds per donor and see who is removed.**

```python
# Mistake 7. Dataset: Kang 2018 PBMC (GSE96583), control cells. MAD-based QC per sample, then who is removed?
import numpy as np, scanpy as sc
from scipy.stats import median_abs_deviation
adata = sc.read_h5ad("kang.h5ad"); adata = adata[adata.obs.condition == "ctrl"].copy()
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True, log1p=True)
def mad_outlier(x, nmads):
    return (x < np.median(x) - nmads * median_abs_deviation(x)) | (x > np.median(x) + nmads * median_abs_deviation(x))
bad = np.zeros(adata.n_obs, bool)
for _, idx in adata.obs.groupby("donor", observed=True).indices.items():     # thresholds per donor, not global
    o = adata.obs.iloc[idx]
    bad[idx] = mad_outlier(o.log1p_total_counts, 5) | mad_outlier(o.log1p_n_genes_by_counts, 5) | mad_outlier(o.pct_counts_mt, 3)
adata.obs["qc_fail"] = bad
print(adata.obs.groupby("cell_type", observed=True).qc_fail.mean().round(3).sort_values())   # a type with a high fraction is a warning sign
```

Result: the same rule removes 0.2% to 0.5% of T and NK cells but 25% of megakaryocytes (122 control cells) and 30% of dendritic cells (203), small or low-RNA cell types. A threshold that is right for T cells deletes these types, so look at the types behind the removed cells before filtering.

**8. Visium spot as a cell: how much tissue does a spot measure?**

```python
# Mistake 8. Dataset: 10x Visium V1_Adult_Mouse_Brain (squidpy copy). How much tissue does a spot cover? (pure geometry, 55 um spots on a 100 um pitch)
import numpy as np, squidpy as sq
from scipy.spatial import cKDTree
adata = sq.datasets.visium_hne_adata()
xy = adata.obsm["spatial"]; nn = cKDTree(xy).query(xy, k=2)[0][:, 1]
print("median nearest-neighbour distance (spatial units, pixels):", np.median(nn).round(1))
spot_area = np.pi * 27.5 ** 2; cell_area = np.sqrt(3) / 2 * 100 ** 2           # hexagonal lattice, 100 um centre-to-centre
print(f"fraction of tissue under a spot: {spot_area / cell_area:.2f}")
```

Result: the 55-µm spots on a 100-µm lattice cover 27% of the tissue area, so 73% of it is not measured; a spot is a small bulk sample.

**9. Segmentation: exclusive-marker fraction.** The function below is the check of Section 10.3 applied to a dissociated dataset, where the only source of mixing is ambient RNA and doublets; for Xenium or Visium HD, apply it to the segmented cells with *PTPRC* and *EPCAM*.

```python
# Mistake 9 (principle). Dataset: Kang 2018 PBMC (GSE96583), control cells. Exclusive-marker fraction: cells of one type with >=2 counts of a marker of another lineage.
import scanpy as sc
adata = sc.read_h5ad("kang.h5ad"); adata = adata[adata.obs.condition == "ctrl"].copy()
def exclusive_fraction(adata, cell_type, own_marker, foreign_marker, min_counts=2):
    sub = adata[adata.obs.cell_type == cell_type]
    own = sub[:, own_marker].layers["counts"].toarray().ravel() > 0
    foreign = sub[:, foreign_marker].layers["counts"].toarray().ravel() >= min_counts
    return foreign[own].mean()
for ct, own, foreign in [("CD4 T cells", "CD3E", "MS4A1"), ("CD8 T cells", "CD3E", "MS4A1"), ("B cells", "MS4A1", "CD3E"), ("CD14+ Monocytes", "LYZ", "CD3E")]:
    print(f"{ct:16s} {own}+ cells with >=2 {foreign} counts: {exclusive_fraction(adata, ct, own, foreign):.4f}")
```

Result: no CD3E+ T cell carries two or more *MS4A1* counts, and 0.3% to 0.5% of B cells and monocytes carry two or more *CD3E* counts: the singlet-filtered Kang data are clean on this measure. A segmentation with 12% mixing, as in the worked example of Section 10.3, would stand out.

**10. No baseline:** run the simple method with identical inputs. In step B of Section 9.12, PCA plus Harmony reached an ARI of 0.742 against 0.736 for scVI trained for 20 epochs, with better batch mixing (0.387 against 0.287); a deep model has to beat that, within the run-to-run noise of about 0.05, before it earns its cost.

**11 and 12. SVG lists that repeat the markers, and uncalibrated p-values.**

```python
# Mistakes 11-12. Dataset: 10x Visium V1_Adult_Mouse_Brain (squidpy copy, 2,688 spots, 15 annotated clusters). Is the SVG list just the marker list?
import scanpy as sc, squidpy as sq
adata = sq.datasets.visium_hne_adata()
sq.gr.spatial_neighbors(adata, coord_type="grid", n_neighs=6)
genes = adata.var_names[adata.var.highly_variable].values[:1000]
sq.gr.spatial_autocorr(adata, mode="moran", genes=genes, n_perms=100, n_jobs=1)
svg = set(adata.uns["moranI"].sort_values("I", ascending=False).index[:100])               # top 100 by Moran's I
markers = set()
for g in adata.uns["rank_genes_groups"]["names"].dtype.names:           # the dataset ships with per-cluster marker tests
    markers |= set(sc.get.rank_genes_groups_df(adata, group=g).names.head(20))
print("top-100 Moran genes that are also top-20 markers of some cluster:", len(svg & markers), "of", len(svg))
```

Result: 32 of the 100 genes with the highest Moran's $I$ are also among the top 20 markers of an annotated region, and 887 of 1,000 genes have FDR below 0.05 (Section 10.12): rank by effect size, and treat the overlap with the marker list as the starting point of the analysis, not the finding.

**13. Deconvolution with the wrong reference** has no one-line test, but one validation always applies: compare the abundance of a cell type with the expression of a marker that was not used to define it. A sketch for the lymph node example of Section 10.6, not executed here:

```python
# not executed here. Dataset: 10x Visium V1_Human_Lymph_Node after cell2location (Section 10.6); B-cell abundance against MS4A1, a gene not used to define the signature
from scipy.stats import spearmanr
abundance = adata_vis.obsm["q05_cell_abundance_w_sf"]["q05cell_abundance_w_sf_B_naive"]      # column name carries the model prefix
ms4a1 = adata_vis[:, adata_vis.var["SYMBOL"] == "MS4A1"].X.toarray().ravel()
print(spearmanr(abundance, ms4a1))        # a low or negative correlation points to a wrong or incomplete reference
```

**14. Coordinate units: measure the nearest-neighbour distance before choosing a radius.**

```python
# Mistake 14. Datasets: 10x Visium V1_Adult_Mouse_Brain and the Moffitt MERFISH hypothalamus data (both squidpy copies). What unit are the coordinates in? Check, never assume.
import numpy as np, squidpy as sq
from scipy.spatial import cKDTree
def median_nn(xy): return float(np.median(cKDTree(xy).query(xy, k=2)[0][:, 1]))
hne = sq.datasets.visium_hne_adata(); mf = sq.datasets.merfish(); mf = mf[mf.obs.Bregma == -9.0]
print("Visium  x range:", hne.obsm["spatial"][:, 0].min().round(0), "-", hne.obsm["spatial"][:, 0].max().round(0), "| median nearest-neighbour distance:", round(median_nn(hne.obsm["spatial"]), 1), "(pixels; neighbouring spots are 100 um apart)")
print("MERFISH x range:", mf.obsm["spatial"][:, 0].min().round(2), "-", mf.obsm["spatial"][:, 0].max().round(2), "| median nearest-neighbour distance:", round(median_nn(mf.obsm["spatial"]), 4), "(the squidpy copy is rescaled to a unit square: no micrometres at all)")
sq.gr.spatial_neighbors(hne, coord_type="grid", n_neighs=6)
print("neighbours per spot, 6-nearest grid graph:", int(hne.obsp["spatial_connectivities"].sum(1).A1.mean().round()))
```

Result: the Visium coordinates are in pixels (neighbouring spots 137 pixels apart, 100 µm in reality) and the Squidpy copy of the MERFISH data is rescaled to a unit square (neighbouring cells 0.007 apart), so a radius of 50 is meaningful for neither and a radius of 0.05 for only one.

**15. Enrichment is not interaction: permute labels within a coarse domain.** The $z$ of Squidpy's neighbourhood enrichment shuffles labels over the whole section; shuffling only within the domain that both types share asks whether the two types touch more than expected given that they live in the same region.

```python
# Mistake 15. Dataset: 10x Visium V1_Adult_Mouse_Brain (squidpy copy). Does Cortex_4 / Cortex_5 adjacency survive permuting labels within a coarse domain?
import numpy as np, squidpy as sq
adata = sq.datasets.visium_hne_adata()
sq.gr.spatial_neighbors(adata, coord_type="grid", n_neighs=6)
A = adata.obsp["spatial_connectivities"].tocoo()
lab = adata.obs.cluster.astype(str).values; dom = np.array([l.split("_")[0] for l in lab])     # 'Cortex_4' -> domain 'Cortex'
def z_score(a, b, strata=None, n=500, seed=0):
    rng = np.random.default_rng(seed); count = lambda l: int(((l[A.row] == a) & (l[A.col] == b)).sum()); null = []
    for _ in range(n):
        l = lab.copy()
        for g in (np.unique(strata) if strata is not None else [None]):
            idx = np.where(strata == g)[0] if strata is not None else np.arange(len(l))
            l[idx] = rng.permutation(l[idx])
        null.append(count(l))
    return count(lab), round(float(np.mean(null)), 1), round(float((count(lab) - np.mean(null)) / np.std(null)), 1)
print("edges, null mean, z | labels shuffled over the whole section  :", z_score("Cortex_4", "Cortex_5"))
print("edges, null mean, z | labels shuffled within the cortex domain :", z_score("Cortex_4", "Cortex_5", strata=dom))
```

Result: Cortex_4 and Cortex_5 are adjacent far more often than a whole-section shuffle predicts ($z = 14.3$, in line with the 14.5 that Squidpy reports), but within the cortex the same adjacency is $z = 3.6$: most of the enrichment is the layered arrangement of the cortex. Cortical layers are expected to touch, so this is a check of the method and not a negative biological finding.

**16. Domains that depend on one parameter: compare resolutions and seeds.**

```python
# Mistake 16. Dataset: 10x Visium V1_Adult_Mouse_Brain (squidpy copy). How much do 'domains' move with resolution and seed?
import scanpy as sc, squidpy as sq
from sklearn.metrics import adjusted_rand_score as ari
adata = sq.datasets.visium_hne_adata()          # contains a precomputed PCA and kNN graph
labels = {}
for res in (0.3, 0.6, 1.0):
    for seed in (0, 1):
        sc.tl.leiden(adata, resolution=res, random_state=seed, key_added=f"l_{res}_{seed}", flavor="igraph", n_iterations=2, directed=False)
        labels[(res, seed)] = adata.obs[f"l_{res}_{seed}"]
print({k: v.nunique() for k, v in labels.items()})
print("same resolution, different seed (0.6):", round(ari(labels[(0.6, 0)], labels[(0.6, 1)]), 2))
print("0.6 vs 1.0 (seed 0)                  :", round(ari(labels[(0.6, 0)], labels[(1.0, 0)]), 2))
print("0.6 vs the curated 'cluster' column  :", round(ari(labels[(0.6, 0)], adata.obs.cluster), 2))
```

Result: Leiden gives 10, 15 or 16, and 20 or 22 clusters at resolutions 0.3, 0.6 and 1.0, with an ARI of 0.91 between two seeds at 0.6 and 0.86 between resolutions 0.6 and 1.0, and 0.94 between the 0.6 solution and the curated regions. The number of domains is set by the resolution (a parameter), but their boundaries are stable here because the tissue has strong anatomy; the same check is much less forgiving on a weakly structured section.
