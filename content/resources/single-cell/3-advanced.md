---
title: "3. Advanced"
linkTitle: "Advanced"
weight: 3
math: true
---

## 3.1 Multi-modal integration

- **Weighted nearest neighbours** (Seurat) learns, per cell, how much to trust RNA versus ATAC or protein.
- **MultiVI / totalVI** (scvi-tools) model both modalities jointly and handle cells with only one.
- **MOFA+** finds factors shared across modalities and factors specific to one.

A minimal scVI integration of two PBMC datasets from different chemistries, using the calls of the scvi-tools harmonisation tutorial (scvi-tools needs raw counts in a layer and a batch column; not executed here, the container had no GPU stack installed).

```python
import anndata as ad, scanpy as sc, scvi
a1 = sc.read_10x_mtx("filtered_gene_bc_matrices/hg19", var_names="gene_symbols"); a1.var_names_make_unique()                # PBMC 3k
a2 = sc.read_10x_h5("pbmc_10k_v3_filtered_feature_bc_matrix.h5"); a2.var_names_make_unique()         # PBMC 10k v3
adata = ad.concat([a1, a2], label="batch", keys=["pbmc3k", "pbmc10k_v3"], join="inner")             # shared gene symbols
adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata); sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key="batch", subset=True, flavor="seurat")
scvi.model.SCVI.setup_anndata(adata, layer="counts", batch_key="batch")
model = scvi.model.SCVI(adata, n_layers=2, n_latent=30, gene_likelihood="nb")
model.train()
adata.obsm["X_scVI"] = model.get_latent_representation()
sc.pp.neighbors(adata, use_rep="X_scVI"); sc.tl.umap(adata)
```

The 10k v3 file is `https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_10k_v3/pbmc_10k_v3_filtered_feature_bc_matrix.h5` (37.5 MB). Check the result by colouring the UMAP by `batch` (the two should overlap within each cell type) and by a marker such as `CD3E` or `MS4A1` (the cell types should still be separate); both checks are needed, as Fig. 4.4 warns. With labels in `adata.obs["cell_type"]` and a placeholder category `"Unknown"` for unlabeled cells, `scvi.model.SCANVI.from_scvi_model(model, adata=adata, labels_key="cell_type", unlabeled_category="Unknown")` followed by `.train(max_epochs=20, n_samples_per_label=100)` gives the label-aware version.

## 3.2 Single-cell eQTLs

OneK1K ([Yazar et al. 2022](https://doi.org/10.1126/science.abf3041)) profiled peripheral blood cells from 982 donors and mapped eQTLs in 14 immune cell types; many were specific to one cell type and invisible in bulk blood. The design is pooled: 1.27 million cells from many donors per lane, demultiplexed by genotype. Analysis is pseudobulk per donor and cell type, then a standard eQTL model. Colocalise a GWAS locus with the eQTL in the right cell type, not with a bulk-tissue average.

Pseudobulk aggregation is one call in Scanpy, followed by the donor-aware model from Section 1.3 in DESeq2. The aggregation call and the DESeq2 model were executed on PBMC 3k with random donor and condition labels (a null, so the test found 0 genes at an adjusted *P* below 0.05, as it should); replace the labels by the real sample columns of a multi-donor dataset such as GSE96583.

```python
import scanpy as sc
# adata.layers["counts"] holds raw counts; adata.obs has "donor", "condition" and "cell_type"
sub = adata[adata.obs["cell_type"] == "CD4 T"]
pb = sc.get.aggregate(sub, by=["donor", "condition"], func="sum", layer="counts")
pb.to_df(layer="sum").T.to_csv("pb_counts.csv")        # genes x pseudobulk samples
pb.obs.to_csv("pb_coldata.csv")                        # donor, condition, n_obs_aggregated
```

```r
library(DESeq2)
cts <- read.csv("pb_counts.csv", row.names = 1); cd <- read.csv("pb_coldata.csv", row.names = 1)
cd$donor <- factor(cd$donor); cd$condition <- relevel(factor(cd$condition), ref = "ctrl")
dds <- DESeqDataSetFromMatrix(round(as.matrix(cts)), colData = cd, design = ~ donor + condition)
dds <- dds[rowSums(counts(dds) >= 10) >= 3, ]
dds <- DESeq(dds)
results(dds, contrast = c("condition", "stim", "ctrl"))
```

## 3.3 Scale

Atlases now exceed tens of millions of cells. Use the CZ CELLxGENE Census for public data and on-disk (backed) AnnData or TileDB formats, so that analyses do not need the whole matrix in memory.

## 3.4 Population single-cell eQTL designs and power

**Design in one paragraph.** A single-cell eQTL study (sc-eQTL) is a bulk cis-eQTL study run separately inside each cell type, with donors as the unit. Early proofs of concept ([van der Wijst et al. 2018](https://doi.org/10.1038/s41588-018-0089-9)) were followed by larger blood cohorts: OneK1K above, the 1M-scBloodNL study ([Oelen et al. 2022](https://doi.org/10.1038/s41467-022-30893-5)), which included stimulated conditions, and a lupus case-control cohort ([Perez et al. 2022](https://doi.org/10.1126/science.abf1970)). The practical recipe is:

{{< figure src="images/guide/g4_sceqtl_design.png" caption="**Fig. 4.5 | A population single-cell eQTL design.** **1**, Donors are genotyped (array plus imputation, or sequencing). **2**, Peripheral blood mononuclear cells from 8 to 16 donors are pooled into one droplet lane, so that lane is not confounded with donor or with phenotype. **3**, The natural genetic variants carried by the RNA reads assign each cell back to its donor (demuxlet, souporcell or Vireo), and the cross-donor doublets this reveals are discarded. **4**, Cells are labelled by type against a reference and summed into one pseudobulk profile per donor and cell type. **5**, Each gene is tested against nearby variants separately inside each cell type, so that an effect present in one cell type and absent in another is visible rather than averaged away. Schematic; the UMAP, heatmap and genotype panels are illustrative and not measured data. Created in BioRender.com." >}}

1. **Pool by genotype.** Mix 8 to 16 donors per 10x lane (more with superloading), sequence, then assign each cell to a donor with demuxlet, souporcell or Vireo (section 1.2). Spread cases and controls, sexes and ages across lanes so that lane (batch) is not confounded with phenotype.
2. **Annotate cells and drop doublets** (including cross-donor doublets flagged by the demultiplexer), then label cell types with a reference-based method so that labels are consistent across lanes.
3. **Aggregate to pseudobulk** per donor and cell type (sum, or mean of log-normalised counts), keep donor-cell-type pairs with a minimum number of cells (a threshold of about 5 to 10 cells is common but should be checked against your data), and normalise (TMM or similar) and log-transform.
4. **Regress out nuisance covariates**: genotype PCs (ancestry), expression PCs or PEER factors, sex, age, lane, and the number of cells contributing to each pseudobulk sample.
5. **Test** each SNP-gene pair within 1 Mb of the transcription start site with a linear model (tensorQTL, MatrixEQTL), correct for the number of genes and SNPs tested (permutation-based per-gene FDR), and then fine-map and colocalise with GWAS per cell type.

**Why power is different from bulk.** The effective sample size is the number of donors, but the *noise* of each donor's pseudobulk value depends on how many cells of that type were captured. For a rare type with few cells, technical variance (dominated by Poisson sampling of low counts) inflates the residual variance and weakens the regression. Two levers exist: more donors, or more cells per donor. They do not trade off equally.

> **Worked example: donors versus cells.** Assume a variant with minor allele frequency $p = 0.2$ and an effect of $\beta = 0.1$ log-expression units per allele. Genotype variance is $2p(1-p) = 0.32$, so the variance explained by genotype is $0.32 \times 0.1^2 = 0.0032$. Suppose the residual between-donor variance is $\sigma_b^2 = 0.25$ and the technical variance of one cell is $\sigma_c^2 = 4$, so a pseudobulk of $m$ cells adds $4/m$.
>
> - $m = 100$ cells: technical variance $4/100 = 0.04$; observed $R^2 = 0.0032 / (0.0032 + 0.25 + 0.04) = 0.0109$.
> - $m = 1000$ cells: technical variance $0.004$; $R^2 = 0.0124$.
> - $m = \infty$ (no technical noise): $R^2 = 0.0126$.
>
> For $n$ donors the F-test has non-centrality $\lambda = n R^2 / (1 - R^2)$. At a significance level of $\alpha = 10^{-5}$ (a stand-in for a multiple-testing-adjusted threshold), the power is:
>
> | Cells per pseudobulk | $n = 200$ | $n = 982$ | $n = 3000$ |
> |---|---|---|---|
> | 20 | 0.001 | 0.037 | 0.577 |
> | 100 | 0.002 | 0.127 | 0.908 |
> | 1000 | 0.002 | 0.179 | 0.957 |
> | unlimited | 0.002 | 0.187 | 0.962 |
>
> Going from 100 to 1,000 cells per donor at $n = 982$ raises the power from 0.127 to 0.179. Going from 982 to 3,000 donors at 100 cells raises it to 0.908. Once cells per pseudobulk exceed the point where technical variance is small compared with $\sigma_b^2 = 0.25$, extra cells give diminishing returns; donors keep paying. The numbers are illustrative (real genes differ widely in $\sigma_b^2$ and $\sigma_c^2$), but the pattern is why sc-eQTL cohorts prioritise donor number and why rare cell types need pooled or meta-analysed cohorts.

**Other design points.** (i) Use a mixed model or a donor-level covariate when a donor contributes several samples (conditions, time points); (ii) dynamic or response eQTLs need the stimulus condition as an interaction term, which costs power; (iii) ancestry matters: eQTL effect sizes and allele frequencies differ across populations (see the cell-type-specific eQTLs in fibroblasts and reprogrammed iPSCs of [Neavin et al. 2021](https://doi.org/10.1186/s13059-021-02293-3)), so reference panels and cohorts from underrepresented populations (including Vietnamese and other Southeast Asian cohorts) are needed before cell-type eQTL colocalisation can be used outside European-ancestry data; (iv) at single-cell level, allele-specific expression can be tested within donors, which sidesteps between-donor confounding but requires heterozygous donors and phased data.

## 3.5 Perturb-seq and single-cell CRISPR screens

**Idea.** In Perturb-seq ([Dixit et al. 2016](https://doi.org/10.1016/j.cell.2016.11.038); [Adamson et al. 2016](https://doi.org/10.1016/j.cell.2016.11.048)) a pool of cells receives a library of guide RNAs (gRNAs), each cell takes up a few guides, and the guide identity is read out together with the transcriptome. Direct guide capture ([Replogle et al. 2020](https://doi.org/10.1038/s41587-020-0470-y)) makes the guide itself a sequenced feature rather than inferring it from a barcode. The unit of observation is the cell, but the unit of inference is the *perturbation*, and the genome-scale Perturb-seq of [Replogle et al. 2022](https://doi.org/10.1016/j.cell.2022.05.013) shows how far the design scales. Fig. 4.6 follows the design step by step, and Fig. 4.7 sets it beside a pooled screen that shares the same front end but is read out by guide counts alone (Section 3.6).

{{< figure src="images/guide/g4_perturbseq_workflow.png" caption="**Fig. 4.6 | Perturb-seq: a pooled CRISPR screen with a single-cell readout.** **1**, A pooled sgRNA library carries several targeting guides per gene plus non-targeting control guides. **2**, Lentiviral transduction at low multiplicity of infection (about 0.3) leaves most transduced cells carrying a single guide. **3**, Cells are cultured for several days, long enough for the knockdown to take effect. **4**, Droplet encapsulation captures the transcriptome and the guide of the same cell together, so that the perturbation is read out with the phenotype rather than inferred from it. **5**, Guides are assigned to cells, cells with none and cells with two or more are filtered out, and the remaining perturbed cells are compared with the non-targeting controls by calibrated differential expression. Schematic; the volcano plot is illustrative and not measured data. Created in BioRender.com." >}}

**Multiplicity of infection (MOI).** Lentiviral delivery is roughly Poisson: if the mean number of guides per cell is $\lambda$, then $P(k) = e^{-\lambda} \lambda^k / k!$. A low MOI (about 0.3 to 1) gives mostly one guide per cell and a simple analysis; a high MOI (5 or more) puts many guides in each cell, which saves cells per perturbation but needs a model that separates the guides' effects ([Hill et al. 2018](https://doi.org/10.1038/nmeth.4604) discuss the design trade-offs).

> **Worked example: MOI.** At $\lambda = 0.3$: $P(0) = e^{-0.3} = 0.741$, $P(1) = 0.3 \times 0.741 = 0.222$, $P(\ge 2) = 1 - 0.741 - 0.222 = 0.037$. Of the cells that carry any guide ($1 - 0.741 = 0.259$), a fraction $0.222 / 0.259 = 0.857$ have exactly one and $0.037 / 0.259 = 0.143$ have two or more. At $\lambda = 1$: $P(0) = 0.368$, $P(1) = 0.368$, $P(\ge 2) = 0.264$; of infected cells 58.2% have one guide and 41.8% have several. Low MOI wastes cells (74% carry no guide at $\lambda = 0.3$) but gives clean single-guide cells.

**Guide assignment.** Each cell has a vector of guide UMI counts. Ambient guide RNA from lysed cells means that a non-targeted cell shows low non-zero counts. Three common ways to call "this cell has guide $g$":

1. *Fixed threshold*, for example at least 5 UMIs, optionally also at least a fraction of the cell's total guide UMIs. Simple, but the right threshold varies with sequencing depth and library.
2. *Per-guide mixture model*: fit a two-component model, background (low counts) and signal (high counts), to the counts of guide $g$ across all cells, and assign a cell to the signal component when its posterior probability is high (for example above 0.9).
3. *Cell-level checks*: remove cells assigned to several guides (when MOI is low), and remove cells whose guide counts are inconsistent between guides of one gene.

> **Worked example: two-component Poisson mixture.** For one guide, suppose the fitted model is background mean $\lambda_0 = 1.5$ UMIs, signal mean $\lambda_1 = 12$ UMIs, and a prior of $\pi = 0.3$ that a cell carries the guide. A cell shows $c = 6$ UMIs.
>
> - Signal: $0.3 \times \text{Pois}(6; 12) = 0.3 \times e^{-12} 12^6 / 6! = 0.3 \times 0.02548 = 0.007644$.
> - Background: $0.7 \times \text{Pois}(6; 1.5) = 0.7 \times 0.003530 = 0.002471$.
> - Posterior: $0.007644 / (0.007644 + 0.002471) = 0.756$.
>
> The same model gives posteriors of 0.0008 for 2 UMIs, 0.046 for 4, 0.279 for 5, 0.756 for 6, 0.995 for 8 and 0.9994 for 9. With a 0.9 cut-off the call switches between 6 and 7 UMIs; a hard threshold of 5 would call the 5-UMI cell (posterior 0.279) a carrier and contaminate the perturbed group. In practice, use negative binomial components when counts are over-dispersed and fit them on the guide's own count distribution.

The posterior of the worked example, and an EM fit of the same two-component Poisson mixture to simulated guide counts, in Python (executed here with NumPy and SciPy).

```python
import numpy as np
from scipy.stats import poisson

def guide_posterior(c, lam0=1.5, lam1=12.0, pi=0.3):
    s = pi * poisson.pmf(c, lam1); b = (1 - pi) * poisson.pmf(c, lam0)
    return s / (s + b)
print({c: round(float(guide_posterior(c)), 4) for c in [2, 4, 5, 6, 7, 8, 9]})
# {2: 0.0008, 4: 0.0461, 5: 0.2789, 6: 0.7557, 7: 0.9612, 8: 0.995, 9: 0.9994}

rng = np.random.default_rng(1)                                  # simulate 5000 cells, 30% carrying the guide
carrier = rng.random(5000) < 0.3
x = np.where(carrier, rng.poisson(12, 5000), rng.poisson(1.5, 5000))
pi, l0, l1 = 0.5, 0.5, 5.0                                      # EM: E step, then M step
for _ in range(200):
    r = pi * poisson.pmf(x, l1) / (pi * poisson.pmf(x, l1) + (1 - pi) * poisson.pmf(x, l0))
    pi, l1, l0 = r.mean(), (r * x).sum() / r.sum(), ((1 - r) * x).sum() / (1 - r).sum()
print(round(pi, 3), round(l0, 2), round(l1, 2))                 # 0.304 1.52 12.0
print(int((r > 0.9).sum()), int(carrier.sum()), int(((r > 0.9) & ~carrier).sum()))   # 1453 called, 1519 true, 5 false
```

At a posterior cut-off of 0.9 the fit recovers the simulated parameters and calls 1,453 of the 1,519 true carriers with 5 false calls: the cut-off trades a few missed carriers for clean perturbed groups.

**Escaping cells and Mixscape.** Even with a correct guide call, not every cell shows a phenotype: the edit may be in-frame, the target may be expressed at a low level, or the protein may persist. Averaging such "escapers" with true knockouts dilutes the signal. Mixscape ([Papalexi et al. 2021](https://doi.org/10.1038/s41588-021-00778-2)) computes a perturbation signature per cell (the difference from its nearest non-targeting neighbours), fits a mixture of "perturbed" and "non-perturbed" to the signature scores, and labels each guide-carrying cell as knockout (KO) or non-perturbed (NP). Differential expression and downstream analyses are then run on KO cells only. Check that the non-targeting guides themselves are not assigned a KO fraction, and that the KO fraction rises with the expected knockdown strength.

**Testing the effect.** Four common approaches:

- *Differential expression* of each gene between cells with the guide and the controls. This is simple but cells are not independent replicates: in low-MOI screens, [Barry et al. 2024](https://doi.org/10.1186/s13059-024-03254-2) showed that standard methods produce excess false positives and proposed a resampling method (SCEPTRE) that improves calibration. Always inspect the P-value distribution of non-targeting guides: it should be near uniform.
- *Energy distance (E-distance)* tests whether the whole expression distribution of the perturbed cells differs from controls ([Peidli et al. 2024](https://doi.org/10.1038/s41592-023-02144-y) use it in scPerturb). For samples $X$ and $Y$: $D(X, Y) = 2 E\lVert X - Y \rVert - E\lVert X - X' \rVert - E\lVert Y - Y' \rVert$, where $X'$ and $Y'$ are independent copies. It is zero only if the distributions are equal, and significance is assessed by permuting labels.
- *Linear models of perturbation effects*: model expression as $y = \mu + \sum_p \beta_p z_p + \varepsilon$ with $z_p$ the indicator of perturbation $p$ (including interactions for combinations). They are the baseline against which every deep model should be judged (section 4.1).
- *Deep generative models* (CPA, [Lotfollahi et al. 2023](https://doi.org/10.15252/msb.202211517); GEARS, [Roohani et al. 2024](https://doi.org/10.1038/s41587-023-01905-6)) that extrapolate to unseen combinations. The double-perturbation dataset of [Norman et al. 2019](https://doi.org/10.1126/science.aax4438) is the standard test.

> **Worked example: energy distance in one dimension.** Let $X = \{1, 2, 3\}$ (control expression) and $Y = \{3, 4, 5\}$ (perturbed). The 9 cross pairs have absolute differences $\{2,3,4,1,2,3,0,1,2\}$, sum 18, so $E\lVert X - Y \rVert = 18/9 = 2$. Within $X$, the 9 pairs (including self-pairs) have differences $\{0,1,2,1,0,1,2,1,0\}$, sum 8, so $E\lVert X - X' \rVert = 8/9 = 0.889$; the same holds for $Y$. Then $D = 2 \times 2 - 0.889 - 0.889 = 2.222$. A permutation test shuffles the six labels and recomputes $D$; if only a small fraction of shuffles reach 2.222, the perturbation changed the distribution.

Energy distance with a permutation test takes a few lines of SciPy (executed here; the one-dimensional example above returns 2.222).

```python
import numpy as np
from scipy.spatial.distance import cdist

def edist(X, Y):                                      # D(X, Y) = 2E|X-Y| - E|X-X'| - E|Y-Y'|
    return 2 * cdist(X, Y).mean() - cdist(X, X).mean() - cdist(Y, Y).mean()

def edist_test(X, Y, n_perm=999, seed=0):             # X, Y: cells x PCs (perturbed, control)
    rng = np.random.default_rng(seed); Z = np.vstack([X, Y]); n = len(X)
    obs = edist(X, Y)
    null = [edist(Z[p[:n]], Z[p[n:]]) for p in (rng.permutation(len(Z)) for _ in range(n_perm))]
    return obs, (1 + sum(v >= obs for v in null)) / (n_perm + 1)

print(round(edist(np.array([[1.], [2.], [3.]]), np.array([[3.], [4.], [5.]])), 3))   # 2.222
```

**Pitfalls.** Guide-level variation (a weak guide gives a weak knockdown) is invisible if you pool guides blindly; check at least two guides per gene. Confounding by lane, cell-cycle state, and the number of guide UMIs per cell inflates false positives. For CRISPRi screens, verify that the target gene's own expression falls, which is the built-in positive control.

## 3.6 Pooled CRISPR screens with a bulk readout (MAGeCK)

Pooled screens without single-cell readout use guide *abundance* as the phenotype. A library with about 4 to 10 guides per gene is delivered at low MOI, cells are grown (or sorted, or drug-treated), and guide counts are read by sequencing before and after selection. Genes whose guides drop out are essential in that condition; genes whose guides rise are growth-suppressing.

{{< figure src="images/guide/g4_pooled_screen.png" caption="**Fig. 4.7 | A pooled CRISPR screen read out by guide counts alone.** **Step 1**, An oligo array is cloned into a pooled plasmid library with 4 to 10 guides per gene plus non-targeting controls. **Step 2**, The library is packaged into lentivirus and transduced at low multiplicity of infection, at a coverage of hundreds of cells per guide so that drift does not swamp the signal. **Step 3**, Cells are sampled once before selection and again after growth, drug treatment or sorting. **Step 4**, Genomic DNA is extracted from both samples, the guide cassette is amplified by PCR and sequenced. **Step 5**, MAGeCK compares the guide counts of the two samples and ranks genes whose guides are depleted (essential) or enriched (resistance). The readout is the guide count, so a gene gets one number and no transcriptome. Schematic; the volcano and ranking plots are illustrative and not measured data. Created in BioRender.com." >}}

**MAGeCK** ([Li et al. 2014](https://doi.org/10.1186/s13059-014-0554-4); the quality-control extension MAGeCK-VISPR, [Li et al. 2015](https://doi.org/10.1186/s13059-015-0843-6); downstream integration with [MAGeCKFlute, Wang et al. 2019](https://doi.org/10.1038/s41596-018-0113-7)) works in three steps:

1. **Count and normalise**: map reads to guides, normalise library size (median normalisation by default), and compute a guide-level log-fold change (LFC) of treatment against control.
2. **Guide-level model**: the read counts of each guide are modelled by a negative binomial whose variance is estimated from the data (the mean-variance relationship is shared across guides), giving a P-value per guide.
3. **Gene-level aggregation**: *RRA* (robust rank aggregation) ranks all guides by their P-values, asks whether the guides of a gene are ranked higher than expected under a uniform null, and returns the best-scoring prefix; *MLE* fits a maximum-likelihood model with a design matrix, and gives a $\beta$ score per gene per condition. Use RRA for a simple treatment-versus-control comparison and MLE for multiple conditions, time courses or covariates.

> **Worked example: LFC and RRA for one gene.** Library sizes: 1,200,000 reads (day 0) and 900,000 reads (day 14). Four guides of one gene (raw counts day 0 / day 14): 420/60, 510/410, 380/35, 95/90. Normalise to counts per million: $420/1.2 = 350.0$ and $60/0.9 = 66.7$ for guide 1; guide 2: 425.0 and 455.6; guide 3: 316.7 and 38.9; guide 4: 79.2 and 100.0. With a pseudocount of 1, $\mathrm{LFC}_1 = \log_2 \frac{66.7 + 1}{350.0 + 1} = -2.375$; the others are $+0.100$, $-2.993$ and $+0.333$.
>
> Now rank all 1,000 guides in the library by P-value (depleted first) and suppose these four guides sit at ranks 12, 40, 95 and 610, i.e. normalised ranks $u = 0.012, 0.040, 0.095, 0.610$. For the $k$-th smallest of $n = 4$ uniform values, the probability of being at most $u_{(k)}$ is the beta CDF $\rho_k = I_{u_{(k)}}(k, n - k + 1)$. This gives $\rho_1 = 0.0471$, $\rho_2 = 0.0091$, $\rho_3 = 0.0032$ and $\rho_4 = 0.1385$. The RRA score is the minimum, $0.0032$, from the top three guides. MAGeCK then compares this score against a permutation null to give the reported P-value and FDR. Note that one outlier guide (guide 2) did not spoil the gene call: this is why RRA is robust to a few ineffective guides.

**Library quality control.** Before testing, check:

- **Zero-count guides**: the fraction of guides with no reads in the *control* sample. A few percent is typical; much more means poor library representation or low coverage.
- **Gini index** of the guide count distribution: $G = \frac{2 \sum_i i\, x_{(i)}}{n \sum_i x_{(i)}} - \frac{n + 1}{n}$ for counts sorted ascending. $G = 0$ means every guide has equal counts and $G \to 1$ means a few guides dominate. For counts $\{0, 0, 10, 20, 30, 40, 50, 100, 250, 500\}$ the Gini index is 0.68 and 20% of guides are zero; a library of ten guides with 100 reads each has $G = 0$. A high Gini in the plasmid or day-0 sample warns of skewed representation; in the late sample it can reflect genuine selection or a bottleneck.
- **Coverage**: aim for several hundred cells per guide at transduction and at every passage, otherwise random loss ("genetic drift") mimics dropout.
- **Positive and negative controls**: core-essential genes should deplete and non-targeting guides should not; the area under the ROC curve of essential versus non-essential genes is a standard quality metric. For CRISPR-Cas9, copy-number-amplified regions deplete guides through multiple cuts, so correct for copy number in cancer lines.

A complete MAGeCK run from FASTQ on public data (executed here with MAGeCK 0.5.9.5 on Python 3.13). The data are the mouse embryonic stem cell knockout screen of [Koike-Yusa et al. 2014](https://doi.org/10.1038/nbt.2800), ENA study ERP003292: ERR376998 is the plasmid library (10.1 million reads) and ERR376999 the cells after selection (10.3 million reads), 573 MB of FASTQ in total. The library file `yusa_library.csv` (87,437 guides) comes from the MAGeCK library collection (`yusa_library.csv.zip`, https://sourceforge.net/projects/mageck/files/libraries/).

```bash
wget -q https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR376/ERR376998/ERR376998.fastq.gz \
        https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR376/ERR376999/ERR376999.fastq.gz
gunzip ERR376998.fastq.gz ERR376999.fastq.gz
unzip yusa_library.csv.zip
mageck count -l yusa_library.csv -n escneg --sample-label "plasmid,ESC1" \
    --fastq ERR376998.fastq ERR376999.fastq           # guide counts: escneg.count.txt, escneg.countsummary.txt
mageck test -k escneg.count.txt -t ESC1 -c plasmid -n esccp   # RRA: esccp.gene_summary.txt, esccp.sgrna_summary.txt
head -6 esccp.gene_summary.txt | cut -f1,2,5,6,7,8      # id, guides, neg|fdr, neg|rank, neg|goodsgrna, neg|lfc
sort -t$'\t' -k12,12n esccp.gene_summary.txt | head -3 | cut -f1,11,12   # most positively selected (pos|fdr, pos|rank)
```

Library quality control (`escneg.countsummary.txt`) gave 85.4% of plasmid reads and 82.3% of cell reads mapped to the 87,437 guides, zero-count guides of 210 (plasmid) and 4,590 (cells), and Gini indices of 0.117 and 0.201. The Gini index rises after selection, as expected when depleted guides drop out. The test, which took about 2 minutes on the shared test container, called 212 of 19,148 genes as negatively selected at an FDR below 0.05. The top five by rank were GTF2B, RPS5, KIF18B, RPL19 and PSMD3 (neg|fdr 0.00035), core transcription, ribosome and mitosis genes that should be essential in any proliferating cell, which is the positive control. In the positive direction two genes passed FDR 0.05, ZFP945 and TRP53 (the mouse p53 gene; losing it favours growth), each with pos|fdr 0.037. The `count` step, including decompression, took about 10 minutes on the same container; the column order of columns in `gene_summary.txt` differs between MAGeCK versions, so select columns by header name in scripts.

## 3.7 Long-read single-cell and lineage tracing

**Isoforms per cell.** Standard 10x data capture only 3' (or 5') ends, so isoform usage is invisible. Long-read single-cell protocols sequence the full-length cDNA after barcoding: ScISOr-Seq ([Gupta et al. 2018](https://doi.org/10.1038/nbt.4259)) used PacBio on cerebellar cells, and Nanopore-based protocols with short-read barcode assistance ([Lebrigand et al. 2020](https://doi.org/10.1038/s41467-020-17800-6)) raised throughput. The workflow is to attach the cell barcode and UMI from the long read (or from a matched short-read library), collapse reads to isoforms, and then count isoforms per cell type. The analysis questions are cell-type-specific splicing, alternative promoters and polyadenylation, and allele-specific isoforms. Limits: throughput is lower than short reads (so cell types with few cells have sparse isoform counts), error rates matter when assigning barcodes, and full-length coverage depends on cDNA integrity.

**Lineage tracing.** Lineage tracing reconstructs which cells descend from which. Two heritable marks are in routine use:

- *CRISPR scars* (GESTALT, [McKenna et al. 2016](https://doi.org/10.1126/science.aaf7907); scGESTALT, which reads the scars with the transcriptome, [Raj et al. 2018](https://doi.org/10.1038/nbt.4103)): a Cas9 target array accumulates random insertions and deletions during development, and cells sharing scars share ancestry. Limits: a scar is lost if the whole array is deleted, and scars can recur by chance (homoplasy).
- *Mitochondrial DNA (mtDNA) variants* ([Ludwig et al. 2019](https://doi.org/10.1016/j.cell.2019.01.022)): natural somatic mtDNA mutations that are readable in scRNA-seq or scATAC-seq data and work in humans without engineering. Heteroplasmy (a mixture of mutant and wild-type mtDNA in one cell) and the low number of informative variants limit resolution. [Weng et al. 2024](https://doi.org/10.1038/s41586-024-07066-z) combined mtDNA variants with single-cell data to follow human haematopoiesis.

From a population-genomics view the mtDNA approach is a clone-calling problem on variant allele fractions, the same logic as somatic variant calling with low-fraction alleles: set a minimum coverage per cell, require the variant to be present at a consistent fraction within a clone, and filter variants that also occur at low level in unrelated cells (sequencing error or contamination).

## 3.8 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Pseudobulk negative-binomial GLM | Counts per donor and cell type are NB with a mean-variance trend; donors are independent | DE between conditions; sc-eQTL aggregation | DESeq2, edgeR, limma-voom | Needs enough cells per donor and enough donors; discards within-donor cell variation |
| Mixed models on pseudobulk or cells | Donor effects are random and normally distributed | Repeated measures, many donors, within-donor variance | dreamlet ([Hoffman et al. 2026](https://doi.org/10.1038/s41467-026-75680-8)), NEBULA ([He et al. 2021](https://doi.org/10.1038/s42003-021-02146-6)), muscat ([Crowell et al. 2020](https://doi.org/10.1038/s41467-020-19894-4)) | Slower; convergence issues for low-count genes; cell-level models are still sensitive to misspecification |
| Variational autoencoders (scVI family) | Counts follow ZINB/NB given a low-dimensional latent variable; batch is a covariate | Integration, denoising, probabilistic DE, reference mapping | scvi-tools | Latent space is not interpretable by default; over-correction erases real variation; DE needs care about replicates |
| Mixture models for guide calling | Guide counts are a mixture of ambient background and signal | Perturb-seq guide assignment, genotype demultiplexing | Cell Ranger CRISPR, Mixscape, demuxlet, Vireo | Wrong component distributions give wrong calls; assumes homogeneous guide efficiency |
| Energy distance and permutation tests | Distributions can be compared without parametric form | Detecting any shift in perturbed cells; perturbation clustering | scPerturb, pertpy | Gives no direction or gene-level effect; needs enough cells; sensitive to batch |
| Linear perturbation models | Effects are additive (or low-order interactions) on a suitable scale | Baselines and interpretable effects for single and double perturbations | lm, glmGamPoi, scGen-style shifts | Cannot capture strong non-additive epistasis; the baseline to beat |
| Rank-aggregation and NB models for pooled screens | Guides of one gene are exchangeable; NB counts | Gene-level hits in bulk CRISPR screens | MAGeCK (RRA, MLE), BAGEL2 | Depends on guide quality and coverage; copy-number and off-target biases |
| Transformers (foundation models) | Large pre-training transfers to new data | Zero-shot embedding, annotation, perturbation prediction | scGPT, Geneformer, scFoundation | Do not consistently beat simple baselines (section 4.1); expensive; hard to interpret |

**Which to choose.** Start from the question and the replicate. If the claim is about *donors or conditions*, aggregate to pseudobulk and use an NB GLM; move to a mixed model when donors contribute repeated measures or when you need to model many donors cheaply. Use a VAE when the aim is integration or a shared latent space, not for final P-values without a replicate-aware step. For screens, a mixture model for assignment, a robust test for effects, and a linear model as the baseline cover most needs. Reach for a transformer only when you have shown that it beats a PCA-plus-linear or HVG-plus-scVI baseline on your own task.
