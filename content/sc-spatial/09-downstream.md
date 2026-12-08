---
title: "9. From clusters to biology"
linkTitle: "9. From clusters to biology"
weight: 9
math: true
prev: /sc-spatial/08-count-statistics
next: /sc-spatial/10-spatial-analysis
---

After Section [8]({{< relref "/sc-spatial/08-count-statistics.md" >}}) we have clusters and a map. This section answers the questions biologists actually ask: what are these cells, which genes differ between disease and control, does composition change, can samples be combined, and where are the cells heading? It is also where most of the field's statistical errors are concentrated.

## 9.1 Two different questions about differential expression

**Cluster markers.** Question: which genes distinguish this cluster from the rest? The usual tool is a Wilcoxon or $t$-test for each gene between cells inside and outside the cluster, and the result is used to name clusters. The p-values here have no strict statistical meaning: the clusters were defined from these genes and are then tested on the same genes (**double dipping**), so p-values are systematically inflated. Treat marker lists as descriptive, rank them by effect size, and for rigorous inference use data-splitting approaches such as count splitting ([Neufeld et al. 2024](https://doi.org/10.1093/biostatistics/kxac047)).

**Differential expression between conditions within a cell type.** Question: within T cells, which genes differ between patients and healthy donors? This is a population-level inference, and the replicate is the donor.

### Pseudoreplication

If each cell enters the test as an independent observation, the sample size is inflated thousands of times. Cells from one person resemble each other more than cells from two different people (same genetic background, same environment, same processing batch): they are correlated within donor.

> [!NOTE] Worked example: the effective sample size
>
> Each group has 3 donors with 1,000 T cells each, $N = 6{,}000$ cells in total. Let $\rho$ be the within-donor correlation of a gene's expression and $m$ the number of cells per donor. From the design effect of cluster sampling, the effective sample size is
>
> $$N_{\text{eff}} = \frac{N}{1 + (m - 1)\rho}.$$
>
> With $\rho = 0.05$: $N_{\text{eff}} = 6{,}000 / (1 + 999 \times 0.05) = 6{,}000 / 50.95 \approx 118$. With $\rho = 0.5$: $N_{\text{eff}} \approx 12$. Either way, this is far from the 6,000 that a cell-level Wilcoxon test implicitly assumes, and the real number of donors is only 6. The result is thousands of falsely "significant" genes.

Squair and colleagues showed on real data that cell-level methods produce many false discoveries and favour highly expressed genes, whereas **pseudobulk** methods come much closer to the truth ([Squair et al. 2021](https://doi.org/10.1038/s41467-021-25960-2)). Pseudobulk is simple: for each cell type, sum the counts of all cells from the same donor into one column, giving a gene × donor matrix, and analyse it with familiar bulk RNA-seq tools (edgeR ([Robinson et al. 2010](https://doi.org/10.1093/bioinformatics/btp616)), DESeq2 ([Love et al. 2014](https://doi.org/10.1186/s13059-014-0550-8)), limma-voom) with a design that includes covariates. The alternative is a mixed model with a random effect for donor (MAST with random effects, NEBULA), which keeps cell-level information at a higher computational cost ([Zimmerman et al. 2021](https://doi.org/10.1038/s41467-021-21038-1)).

```python
import scanpy as sc
pb = sc.get.aggregate(adata, by=["donor", "cell_type"], func="sum", layer="counts")
# pb.layers["sum"]: one row per (donor, cell_type); export one cell type at a time to R

# R, for one cell type: counts = gene x donor matrix, meta = donor table
# y <- edgeR::DGEList(counts, group = meta$condition)
# y <- y[edgeR::filterByExpr(y), , keep.lib.sizes = FALSE]
# y <- edgeR::calcNormFactors(y)
# design <- model.matrix(~ batch + sex + condition, meta)
# fit <- edgeR::glmQLFit(edgeR::estimateDisp(y, design), design)
# res <- edgeR::topTags(edgeR::glmQLFTest(fit, coef = "conditiondisease"), n = Inf)
```

The same test in pure Python uses PyDESeq2 ([Muzellec et al. 2023](https://doi.org/10.1093/bioinformatics/btad547)), a port of the DESeq2 negative binomial model. The example uses CD14+ monocytes from the interferon-β stimulation experiment of [Kang et al. 2018](https://doi.org/10.1038/nbt.4042) (GEO GSE96583, 8 donors, each with an unstimulated and a stimulated sample; `adata` is built in Section 9.12, step A1). Because every donor contributes both conditions, donor enters the design as a blocking factor: this is the paired analysis.

```python
# Dataset: Kang et al. 2018 PBMC +/- IFN-beta, GEO GSE96583 batch 2 (adata from Section 9.12 step A1), CD14+ monocytes only
import pandas as pd, scanpy as sc
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

sub = adata[adata.obs.cell_type == "CD14+ Monocytes"]
pb = sc.get.aggregate(sub, by=["donor", "condition"], func="sum", layer="counts")       # 16 pseudobulks = 8 donors x 2 conditions
counts = pd.DataFrame(pb.layers["sum"], index=pb.obs_names, columns=pb.var_names).round().astype(int)
counts = counts.loc[:, (counts >= 10).sum(axis=0) >= 4]                                   # keep genes with >= 10 counts in >= 4 samples
dds = DeseqDataSet(counts=counts, metadata=pb.obs[["donor", "condition"]], design="~ donor + condition")
dds.deseq2()
ds = DeseqStats(dds, contrast=["condition", "stim", "ctrl"]); ds.summary()
res = ds.results_df.sort_values("padj")
print((res.padj < 0.05).sum(), "of", len(res), "genes at FDR 5%")
```

In the run described in Section 9.12 this gave 2,841 genes of 4,914 tested at FDR 5% (the interferon response is strong and affects most expressed genes), with *CCL8*, *ISG20* and *IL1RN* among the most significant. The point of the method shows when there is no true difference: the null experiment in Section 9.12 (step A3) gives 75 false positives for the cell-level Wilcoxon test and none for the pseudobulk model.


> [!TIP] Bridge from statistical genetics: the same mistake under another name
>
> Pseudoreplication is a sibling of ignoring relatedness in GWAS: treating correlated observations as independent underestimates the variance of estimates and inflates test statistics. The two remedies are also parallel: aggregate to the independent unit (pseudobulk, like family-level analysis) or model the correlation with a random effect (a mixed model, like an LMM with a kinship matrix). And as in GWAS, after testing thousands of genes across many cell types, correct for multiple testing across all of them.

## 9.2 Differential abundance

Question: does the proportion of a cell type change between two groups? The trap is that the data are **compositional**: proportions sum to 1, so when one type increases, the others must decrease in proportion.

> [!NOTE] Worked example: a proportional decrease without a numerical decrease
>
> A control sample has 500 type A cells and 500 type B cells (50% : 50%). In the disease sample, type A proliferates to 1,500 while type B stays at 500 (75% : 25%). The proportion of B "halves" although its absolute number is unchanged. scRNA-seq measures only proportions, because the number of cells captured per sample is set by the experiment.

**scCODA** ([Büttner et al. 2021](https://doi.org/10.1038/s41467-021-27150-6)) models this structure directly with a Bayesian Dirichlet-multinomial model and requires a reference cell type assumed to be unchanged. **Milo** ([Dann et al. 2022](https://doi.org/10.1038/s41587-021-01033-z)) avoids dependence on cluster boundaries: it defines overlapping neighbourhoods on the kNN graph, counts the cells of each sample in each neighbourhood, and tests with an NB model in which the donor is the replicate. Both need enough donors per group; with three donors per group only very large changes are detectable.

**Why compositional models are needed: a three-type example.** The two-type example above hides a second problem: with more types, the *unchanged* types look like they change in different directions. Take three types with these counts:

| | A | B | C | Total |
|---|---|---|---|---|
| Control | 500 | 300 | 200 | 1,000 |
| Disease | 1,500 | 300 | 200 | 2,000 |

Proportions: control 0.50 / 0.30 / 0.20; disease 0.75 / 0.15 / 0.10. A naive per-type test on proportions reports B and C as "halved" (0.30 to 0.15 and 0.20 to 0.10) although their cell numbers did not change; only A truly expanded (500 to 1,500, a 3-fold increase). Two quantities help:

1. The **log-ratio between two types** cancels the shared denominator: $\ln(B/C) = \ln(300/200) = 0.405$ in both groups, so B and C are correctly seen as unchanged relative to each other. $\ln(A/B)$ rises from $\ln(500/300) = 0.511$ to $\ln(1500/300) = 1.609$.
2. The **centred log-ratio** (CLR) divides each count by the geometric mean of all types before taking logs. For B it moves from $-0.035$ to $-0.401$ even though B is unchanged, because the geometric mean now includes the expanded A. CLR values are therefore not absolute changes either: they are changes *relative to the average type*.

Consequence: a compositional test can only say "A increased relative to B and C", and a claim about an absolute change needs an anchor (a reference type assumed stable, as in scCODA; a spike-in; or an independent count such as flow cytometry or total cell counts per tissue mass). If many types change, choosing the wrong reference reverses conclusions. Fig. 21 shows both effects.

{{< figure src="images/sc-spatial/composition-logratio.png" caption="**Fig. 21 | A change in one cell type shifts the proportions of all the others.** Worked example from this section: cell type A expands from 500 to 1,500 cells while B (300) and C (200) do not change. **a**, Proportions per sample: B and C appear to halve. **b**, Log-ratios computed from the counts: ln(B/C) is unchanged, ln(A/B) rises, and the centred log-ratio (CLR) of B falls although B is unchanged, because the geometric mean now includes the expanded type A. Values are computed from the example counts." >}}

**Choosing a tool.**

- **propeller** ([Phipson et al. 2022](https://doi.org/10.1093/bioinformatics/btac582)): transforms per-donor proportions (arcsine-square-root or logit) and applies limma moderated tests with donors as replicates. Fast, handles covariates and many groups; assumes enough cells per donor that proportions are well estimated.
- **scCODA**: Dirichlet-multinomial model with a reference type; reports credible effects with a false-discovery control; slower on many types, and sensitive to the reference choice (try several and check that conclusions agree).
- **Milo**: use when the change is *within* a cluster (for example only the activated tail of a T-cell cluster expands) or when cluster boundaries are arbitrary. Neighbourhood tests are corrected with a spatial FDR that accounts for overlap.
- Always show per-donor proportions as points, not only the model output. A significant result driven by one donor is a donor effect, not a condition effect.

Both a propeller-style test and scCODA take a few lines. The example again uses the Kang et al. 2018 PBMC data (8 donors, control and stimulated; Section 9.12, step A1). Interferon stimulation is not expected to change cell-type composition much, so this is a realistic negative control: a good method should report little.

```python
# Dataset: Kang et al. 2018 PBMC +/- IFN-beta (GEO GSE96583 batch 2); adata from Section 9.12 step A1; 16 samples = 8 donors x 2 conditions
import numpy as np, pandas as pd, pertpy as pt
from scipy import stats
adata.obs["sample"] = adata.obs.donor.astype(str) + "_" + adata.obs.condition.astype(str)

# (a) propeller-style: logit of per-sample proportions, paired t-test across donors
cnt = pd.crosstab(adata.obs["sample"], adata.obs.cell_type)
prop = cnt.div(cnt.sum(axis=1), axis=0); eps = 0.5 / cnt.sum(axis=1).values[:, None]
logit = np.log((prop + eps) / (1 - prop + eps))
donors = sorted(adata.obs.donor.unique())
for ct in logit.columns:
    t = stats.ttest_rel(logit.loc[[f"{d}_stim" for d in donors], ct], logit.loc[[f"{d}_ctrl" for d in donors], ct])
    print(f"{ct:18s} paired p = {t.pvalue:.3f}")

# (b) scCODA through pertpy (Dirichlet-multinomial, reference cell type chosen automatically, NUTS sampling)
sccoda = pt.tl.Sccoda()
mdata = sccoda.load(adata, type="cell_level", generate_sample_level=True, cell_type_identifier="cell_type",
                    sample_identifier="sample", covariate_obs=["condition"])
mdata = sccoda.prepare(mdata, formula="condition", reference_cell_type="automatic")
sccoda.run_nuts(mdata, rng_key=0)
print(sccoda.credible_effects(mdata))
```

The R equivalent of (a) is the `propeller()` function of the speckle package (`propeller(clusters = cell_type, sample = sample, group = condition)`, with the three vectors taken from the cell metadata; not executed here, and a paired analysis needs a design that includes donor). In the run of Section 9.12 the mean proportion of CD8 T cells fell from 8.5% to 7.7% (paired $p = 0.016$) and that of CD14+ monocytes from 24.5% to 22.5% ($p = 0.036$); neither survives a correction for the 8 tests, and scCODA reported no credible effect for any cell type, with Dendritic cells chosen as the reference. Note that scCODA's reference selection and its sampling are stochastic: fix `rng_key`, and repeat with another reference before believing either a positive or a negative result.

## 9.3 Annotation: naming clusters

Three approaches, usually combined:

- **Manually by markers.** Compare each cluster's markers with known biology (*CD3E* for T cells, *MS4A1* for B cells, *COL1A1* for fibroblasts). Slow, but the final check.
- **Reference-based.** Transfer labels from an annotated atlas to the new data. **SingleR** ([Aran et al. 2019](https://doi.org/10.1038/s41590-018-0276-y)) correlates each cell's profile with reference profiles; **Azimuth** and Seurat label transfer find "anchors" between datasets; **CellTypist** ([Domínguez Conde et al. 2022](https://doi.org/10.1126/science.abl5197)) uses pretrained logistic regression models; **scANVI** does this within a deep generative model (Section [9.5]({{< relref "/sc-spatial/09-downstream.md#95-deep-generative-models-scvi-and-its-family" >}})). The result is only as good as the reference: a cell type missing from the reference is forced into the nearest type.
- **With a language model.** Give a cluster's marker list to an LLM and ask for the cell type; Hou and Ji reported high agreement with manual annotation across many tissues ([Hou & Ji 2024](https://doi.org/10.1038/s41592-024-02235-4)). Use it as a quick suggestion and always check against markers.

Annotate hierarchically (major lineages first, subtypes second), use Cell Ontology names where possible, and accept an "unresolved" label rather than forcing a name.

**Reference-based versus marker-based: when to use which.**

| | Marker-based (manual or marker-score tools) | Reference-based (CellTypist, Azimuth, SingleR, scANVI) |
|---|---|---|
| Needs | Prior knowledge of markers | An annotated atlas of the same tissue and similar chemistry |
| Strength | Transparent; works for novel tissues and rare states | Fast, reproducible, consistent label names across studies |
| Weakness | Subjective; dropout makes single markers unreliable | Inherits the reference's errors, resolution and missing types; batch differences between query and reference |
| Typical failure | Merging two lineages that share a marker | Forcing an unseen cell type into the nearest known one |

Use a reference when a good one exists for the tissue, then check each label against two or three canonical markers on a dot plot. Use markers first when working on a tissue or disease state with no reference (tumour microenvironment, developing tissue). Azimuth ([Hao et al. 2021](https://doi.org/10.1016/j.cell.2021.04.048)) projects the query onto a curated reference and reports a mapping score; scANVI ([Xu et al. 2021](https://doi.org/10.15252/msb.20209620)) is semi-supervised, so it uses labelled reference cells to shape a latent space shared with unlabelled query cells and also gives per-cell label probabilities.

**Confidence and unassigned cells.** Every reference method produces a score per cell; use it. Reference-based labels are not facts but predictions with a probability.

> [!NOTE] Worked example: a low-margin call
>
> A query cell receives classifier probabilities of 0.46 (CD4 T cell), 0.41 (CD8 T cell) and 0.13 (NK cell). The top label wins, but the margin between the first and second is $0.46 - 0.41 = 0.05$, and the top probability is below 0.5. A rule of "call a label only if top probability is at least 0.5, otherwise mark Unassigned" (a common default in CellTypist's probability-match mode; check the current documentation of your tool version) leaves this cell Unassigned. Another cell with 0.91 / 0.06 / 0.03 has margin $0.91 - 0.06 = 0.85$ and is called CD4 T cell. If 15% of cells in one cluster are Unassigned and they cluster together, that is a hint of a state or cell type absent from the reference, not noise: re-cluster those cells and annotate by markers.

Practical rules: report the fraction unassigned per cluster; compare predicted labels to cluster structure (a cluster that is 55% label X and 45% label Y is probably two populations, or an ambiguous reference boundary, and a majority-vote smoothing step would hide this); and do not use LLM-derived or reference-derived labels as ground truth for evaluating another annotation method.

## 9.4 Integration and batch correction

When several samples are combined, cells often separate by sample or batch instead of by cell type. Integration finds a shared representation in which cells of the same type from different batches lie together. Classical methods:

- **Mutual nearest neighbours (MNN)** ([Haghverdi et al. 2018](https://doi.org/10.1038/nbt.4091)): find pairs of cells in two batches that are each other's nearest neighbours, treat each pair as the same biological state, and use their differences as correction vectors.
- **Seurat anchors** (CCA or RPCA) ([Stuart et al. 2019](https://doi.org/10.1016/j.cell.2019.05.031)): extend the MNN idea in a shared space and score the reliability of each anchor.
- **Harmony** ([Korsunsky et al. 2019](https://doi.org/10.1038/s41592-019-0619-0)): works entirely in PCA space and iterates two steps. Step one soft-clusters the cells (each cell belongs to several clusters with weights), with a penalty that makes each cluster contain cells from every batch. Step two, within each cluster, estimates each batch's offset from the cluster centre and subtracts it from the cells' coordinates in proportion to their membership weights. The steps repeat until convergence. It is fast, has few parameters, and is a sensible default.
- **LIGER** (non-negative matrix factorisation with shared and dataset-specific factors), **Scanorama**, and **BBKNN** (which corrects only the kNN graph).

Harmony and Scanorama are one call each in scanpy, starting from a PCA of the batch-pooled data. Both write a new embedding to `obsm`, so the uncorrected PCA and the corrected one can be compared side by side. The example uses the heart cell atlas subsample distributed with scvi-tools (18,641 cells from 14 donors, collected as four sources: nuclei from two centres, CD45-sorted cells and whole cells; [Litviňuková et al. 2020](https://doi.org/10.1038/s41586-020-2797-4)); the full script with scores is in Section 9.12, step B.

```python
# Dataset: heart cell atlas subsample via scvi.data.heart_cell_atlas_subsampled() (Litvinukova et al. 2020; 18,641 cells, batch = adata.obs["cell_source"])
import numpy as np, scanpy as sc
adata = adata[np.argsort(adata.obs.cell_source.astype(str).values, kind="stable")].copy()   # Scanorama needs the batches contiguous
sc.pp.pca(adata, n_comps=30)
sc.external.pp.harmony_integrate(adata, "cell_source", basis="X_pca", adjusted_basis="X_harmony")
sc.external.pp.scanorama_integrate(adata, "cell_source", basis="X_pca", adjusted_basis="X_scanorama")
sc.pp.neighbors(adata, use_rep="X_harmony")        # then sc.tl.leiden / sc.tl.umap on the corrected graph
```

Evaluating integration requires two opposing groups of metrics: batch mixing and conservation of biology. The scIB benchmark used both ([Luecken et al. 2022](https://doi.org/10.1038/s41592-021-01336-8)): the first group includes kBET, iLISI and graph connectivity; the second includes ARI/NMI against cell-type labels, cLISI and trajectory conservation. Its conclusion was that no method wins everywhere: scANVI, Scanorama and scVI did well on complex tasks with many batches, Harmony on simpler ones.

> [!NOTE] Worked example: LISI measures batch mixing
>
> The LISI (local inverse Simpson's index) of a cell is $1 / \sum_b p_b^2$, where $p_b$ is the fraction of its neighbours from batch $b$. With two batches: if the neighbours split 50–50, $\mathrm{LISI} = 1 / (0.25 + 0.25) = 2$, perfect mixing. If 90–10, $\mathrm{LISI} = 1 / (0.81 + 0.01) = 1.22$. If all neighbours share one batch, $\mathrm{LISI} = 1$. Computed over batches it is called iLISI (higher is better); computed over cell-type labels it is cLISI (close to 1 is better).

> [!WARNING] Caution: over-correction, and using corrected values for the wrong purpose
>
> A method can achieve perfect batch mixing by erasing real biological differences, especially when batch partly coincides with condition or when a cell type exists in only one batch. Always check that known cell types remain separate after integration. And the corrected representation is for clustering and visualisation; differential expression must go back to raw counts with batch as a covariate in the model, never be tested on corrected values.

## 9.5 Deep generative models: scVI and its family

The classical pipeline makes separate choices for normalisation, batch correction and dimensionality reduction. **scVI** ([Lopez et al. 2018](https://doi.org/10.1038/s41592-018-0229-2)) replaces them with one probabilistic model, a variational autoencoder (VAE) ([Kingma & Welling 2013](https://doi.org/10.48550/arXiv.1312.6114)) whose likelihood is the negative binomial of Section [8.1]({{< relref "/sc-spatial/08-count-statistics.md#81-where-a-count-comes-from" >}}) (Fig. 22).

{{< figure src="images/sc-spatial/scvi.png" caption="**Fig. 22 | The scVI model.** The encoder maps the count vector *x*<sub>*n*</sub> of cell *n* and its batch *s*<sub>*n*</sub> to a distribution over a low-dimensional latent vector *z* (10–30 dimensions). The decoder maps *z* and the batch to expression fractions ρ<sub>*n*</sub>, so *z* need not encode batch; counts are modelled as negative binomial (optionally zero-inflated) with mean ℓ<sub>*n*</sub>·ρ<sub>*ng*</sub>, where ℓ<sub>*n*</sub> is library size. Training maximises the evidence lower bound (ELBO). After training, *z* is used for integration, clustering and UMAP, and ρ for batch-corrected expression and differential expression. Schematic." >}}

The generative model for cell $n$ and gene $g$ is

$$
z_n \sim \mathcal{N}(0, I), \qquad \rho_n = f_{\text{dec}}(z_n, s_n), \qquad x_{ng} \sim \operatorname{NB}(\ell_n \rho_{ng}, \theta_g),
$$

where $z_n$ is a latent vector of 10–30 dimensions, $s_n$ the batch, $\rho_n$ the fractions of the cell's expression assigned to each gene (summing to 1), and $\ell_n$ the library size. Because the batch enters the decoder, $z$ does not need to encode it: the latent space becomes a batch-corrected representation. Since the posterior $p(z \mid x)$ is intractable, an encoder network $q(z \mid x, s)$ approximates it, and training maximises the evidence lower bound:

$$
\log p(x) \ge \mathbb{E}_{q(z \mid x, s)}\left[ \log p(x \mid z, \ell, s) \right] - \mathrm{KL}\left( q(z \mid x, s) \,\|\, \mathcal{N}(0, I) \right).
$$

The first term rewards reconstructing the counts; the second keeps the encoder's distributions close to the prior so that the latent space stays smooth.

> [!NOTE] Worked example: the KL term in one dimension
>
> For a Gaussian encoder output $\mathcal{N}(\mu, \sigma^2)$ against the prior $\mathcal{N}(0, 1)$, $\mathrm{KL} = \tfrac{1}{2}(\mu^2 + \sigma^2 - 1 - \ln \sigma^2)$. If the encoder outputs $\mu = 0$, $\sigma = 1$, the KL is $\tfrac{1}{2}(0 + 1 - 1 - 0) = 0$: the posterior equals the prior and carries no information about the cell. If $\mu = 1$, $\sigma = 0.5$: $\tfrac{1}{2}(1 + 0.25 - 1 + 1.386) = 0.818$. The KL is the "cost" in nats of storing information about the cell in $z$; the reconstruction term must pay for it.

The same template is extended across tasks in the **scvi-tools** library ([Gayoso et al. 2022](https://doi.org/10.1038/s41587-021-01206-w)): **scANVI** adds cell-type labels for semi-supervised annotation ([Xu et al. 2021](https://doi.org/10.15252/msb.20209620)); **totalVI** models RNA and CITE-seq proteins jointly ([Gayoso et al. 2021](https://doi.org/10.1038/s41592-020-01050-x)); **scArches** maps new data onto a trained reference by fine-tuning only small batch-specific weights ([Lotfollahi et al. 2022](https://doi.org/10.1038/s41587-021-01001-7)); and **DestVI** deconvolves spatial spots. Two cautions remain. Deep models are not automatically better: on simple tasks a well-tuned PCA plus Harmony often matches them. And imputed or "denoised" expression values carry the model's correlation structure, which can create false gene–gene correlations if used as data ([Andrews & Hemberg 2018](https://doi.org/10.12688/f1000research.16613.2)).

In scvi-tools the model above is two lines and the semi-supervised variant adds one. The labels column holds the cell type for the reference cells and the string `"Unknown"` for the cells to be annotated; the layer holds raw counts, because the likelihood is negative binomial. The example hides the labels of one whole source (the 1,753 whole-cell Sanger samples) and asks the model to recover them, which is a direct test of label transfer across a technology shift (cells against nuclei) with ground truth.

```python
# Dataset: heart cell atlas subsample via scvi.data.heart_cell_atlas_subsampled() (Litvinukova et al. 2020); 1,200 highly variable genes, raw counts in adata.layers["counts"]
import scvi
scvi.model.SCVI.setup_anndata(adata, layer="counts", batch_key="cell_source")
vae = scvi.model.SCVI(adata, n_latent=30, n_layers=2)
vae.train(max_epochs=20, batch_size=512)                       # CPU-sized; the scvi-tools default (a few hundred epochs for 20k cells) is better on a GPU
adata.obsm["X_scVI"] = vae.get_latent_representation()         # batch-corrected embedding for neighbours / UMAP

adata.obs["labels_masked"] = adata.obs.cell_type.astype(str)
adata.obs.loc[adata.obs.cell_source == "Sanger-Cells", "labels_masked"] = "Unknown"
lvae = scvi.model.SCANVI.from_scvi_model(vae, labels_key="labels_masked", unlabeled_category="Unknown")
lvae.train(max_epochs=10, n_samples_per_label=100, batch_size=512)
adata.obs["scanvi_pred"] = lvae.predict()                      # lvae.predict(soft=True) gives per-cell label probabilities
```

For differential expression the same model offers `vae.differential_expression(groupby="cell_type", group1="Fibroblast", group2="Endothelial")`, which tests on the decoded expression with batch accounted for; as in the caution above, use it for exploration and use pseudobulk for the inferential claim across donors.

## 9.6 Trajectories and RNA velocity

**Pseudotime.** When cells lie along a continuous process (differentiation, activation), they can be ordered along an axis called pseudotime, which measures progress through the process, not real time. **Monocle** ([Trapnell et al. 2014](https://doi.org/10.1038/nbt.2859)) started this line of work; **Slingshot** fits curves through clusters; **DPT** and **Palantir** use diffusion on the graph; **PAGA** summarises connectivity between clusters. Every method needs the user to specify a root, and every method assumes that similarity of expression reflects developmental relationship, an assumption that does not always hold.

**RNA velocity** ([La Manno et al. 2018](https://doi.org/10.1038/s41586-018-0414-6)) tries to infer direction from a static snapshot, using the ratio of unspliced ($u$) to spliced ($s$) RNA of each gene:

$$
\frac{du}{dt} = \alpha - \beta u, \qquad \frac{ds}{dt} = \beta u - \gamma s,
$$

where $\alpha$ is the transcription rate, $\beta$ the splicing rate and $\gamma$ the degradation rate. At steady state $ds/dt = 0$, so $u = (\gamma / \beta) s$: cells at steady state lie on a line in the $(s, u)$ plane. A cell above the line has more unspliced RNA than equilibrium, so the gene is being switched on; a cell below it is switching the gene off.

> [!NOTE] Worked example: the sign of velocity
>
> Take $\beta = 1$ and $\gamma = 0.5$, estimated from cells at steady state. A cell has $s = 10$, $u = 8$. The equilibrium $u$ is $0.5 \times 10 = 5$. Velocity is $ds/dt = \beta u - \gamma s = 8 - 5 = +3$: mature RNA of this gene is increasing. Another cell with $s = 10$, $u = 2$ has velocity $2 - 5 = -3$: the gene is decreasing.

**scVelo** ([Bergen et al. 2020](https://doi.org/10.1038/s41587-020-0591-3)) drops the steady-state assumption by fitting the full kinetics of each gene; **CellRank** ([Lange et al. 2022](https://doi.org/10.1038/s41592-021-01346-6)) combines velocity with cell–cell similarity into a Markov chain to estimate fate probabilities. With several time points, Waddington-OT connects them by optimal transport ([Schiebinger et al. 2019](https://doi.org/10.1016/j.cell.2019.01.006)).

Velocity is one of the most over-interpreted analyses. Its assumptions (constant rates across cells, both induction and repression phases observed, correct counting of intronic reads) are often violated, and arrows projected on a UMAP inherit all of the UMAP's distortions. Treat velocity as a hypothesis to be checked against known biology, time-course data or lineage tracing.

**Assumptions of each model, and when velocity fails.**

- *Steady-state model* (La Manno): needs a set of cells at steady state at both extremes of the process (so the $u = (\gamma/\beta)s$ line can be fitted from the extreme quantiles), one set of rates per gene shared by all cells, and no change in transcription during the observed window beyond the induction and repression phases being represented.
- *Dynamical model* (scVelo): fits the full induction, plateau, repression and steady-state cycle per gene, with latent time per cell, but still assumes constant $\beta$ and $\gamma$ within a gene across cells and that the gene's kinetics are the same in all lineages. It needs genes with enough unspliced counts and a visible phase curve; fits for genes without one are noise, so the usual practice is to restrict to genes with good fit scores.
- *Failure modes*: multiple lineages in which the same gene has different kinetics (the shared-rate assumption breaks); a process in which transcription rate is not piecewise constant (for example oscillating cell cycle genes are an exception where velocity works, but pulsatile signalling is not); quiescent or terminal cells with no induction phase; low unspliced fraction (typical of 3' droplet data with short intronic capture, and very low in many nuclei-versus-cells comparisons); and technical batch differences in the unspliced fraction that look like biology.

Two critiques are worth reading. [Bergen et al. 2021](https://doi.org/10.15252/msb.202110282) review the sources of error (counting of reads, rate heterogeneity, interpretation of arrows) and propose directions; [Gorin et al. 2022](https://doi.org/10.1371/journal.pcbi.1010492) show that the original formulation rests on mechanistic modelling choices that are not always justified and re-derive it as a stochastic model of transcription, splicing and degradation. A practical test is to ask whether velocity directions agree with known markers of early and late states and, where available, with metabolic labelling or sampling time.

**Trajectory-inference benchmark.** [Saelens et al. 2019](https://doi.org/10.1038/s41587-019-0071-9) compared 45 trajectory-inference methods on real and synthetic data. The findings that matter for practice: method performance depends strongly on the topology of the true trajectory (linear, bifurcating, tree, cycle, graph), no method is best in every setting, and methods that assume a simple topology fail on complex ones while general methods lose accuracy on simple ones. Choose a method by the topology you expect (and verify it by PAGA or the cluster graph first), check robustness by sub-sampling cells, and compare two methods before trusting a branch point. Fig. 23 turns these points into a decision path.

{{< figure src="images/sc-spatial/trajectory-choice.png" caption="**Fig. 23 | Choosing a trajectory analysis.** A decision path built from the assumptions discussed in this section: check that cells form a continuous path, use real time points when they exist, choose a method by the topology seen in the PAGA or cluster graph (performance depends on topology; Saelens et al. 2019), and use RNA velocity to orient the path only when its assumptions plausibly hold. Schematic." >}}

Both tools are available with built-in public data. The example uses the pancreatic endocrinogenesis dataset (mouse E15.5 pancreas, 3,696 cells with spliced and unspliced counts; [Bastidas-Ponce et al. 2019](https://doi.org/10.1242/dev.173849), GEO GSE132188), which `scv.datasets.pancreas()` downloads (52 MB). The dentate gyrus dataset of [Hochgerner et al. 2018](https://doi.org/10.1038/s41593-017-0056-2) (GEO GSE95315; `scv.datasets.dentategyrus()`) has a branching structure and is the harder test.

```python
# Dataset: mouse pancreas endocrinogenesis E15.5, GEO GSE132188, via scvelo.datasets.pancreas() (3,696 cells)
import scvelo as scv, scanpy as sc, cellrank as cr
adata = scv.datasets.pancreas()
scv.pp.filter_and_normalize(adata, min_shared_counts=20)       # scVelo 0.3.4: no n_top_genes argument any more
sc.pp.log1p(adata); sc.pp.highly_variable_genes(adata, n_top_genes=2000, subset=True)
scv.pp.moments(adata, n_pcs=30, n_neighbors=30)
scv.tl.velocity(adata)                                          # steady-state / stochastic model: seconds
scv.tl.velocity_graph(adata)

vk = cr.kernels.VelocityKernel(adata).compute_transition_matrix()      # CellRank: velocity-based transitions ...
ck = cr.kernels.ConnectivityKernel(adata).compute_transition_matrix()  # ... plus transcriptome similarity
g = cr.estimators.GPCCA(0.8 * vk + 0.2 * ck)
g.fit(cluster_key="clusters", n_states=8)
g.predict_terminal_states(); g.compute_fate_probabilities()
```

The dynamical model (`scv.tl.recover_dynamics(adata)` followed by `scv.tl.velocity(adata, mode="dynamical")` and `scv.tl.latent_time(adata)`) is the one recommended above but is much slower: about 29 minutes on one shared CPU core for 2,000 genes (Section 9.12, step C). Fit scores (`adata.var.fit_likelihood`) show how many genes the dynamical model could fit.

## 9.7 Regulatory networks, cell–cell communication and copy number

**Gene regulatory networks.** **SCENIC** ([Aibar et al. 2017](https://doi.org/10.1038/nmeth.4463)) works in three steps: find genes co-expressed with each transcription factor; keep those with the factor's binding motif in their regulatory region (a **regulon**); and score each regulon's activity in each cell. The motif filter is what distinguishes it from a plain correlation analysis. Its successor **SCENIC+** ([González-Blas et al. 2023](https://doi.org/10.1038/s41592-023-01938-4)) requires paired or integrated scRNA-seq and scATAC-seq: it identifies enhancers from accessibility, links them to target genes, and builds enhancer-driven regulons, so the regulon is supported by chromatin evidence in addition to a motif. Pitfalls: motif databases cover only part of the transcription factors and give the same motif to many family members, so a regulon named for one factor may be driven by a paralogue; regulons are inferred by co-expression, so they can reflect cell-type identity rather than regulation; results vary between runs of the stochastic co-expression step, so check stability across seeds.

**Cell–cell communication.** Given a database of ligand–receptor pairs, these tools ask whether cluster A expresses a ligand and cluster B its receptor more than expected by chance. **CellPhoneDB** ([Efremova et al. 2020](https://doi.org/10.1038/s41596-020-0292-x)) uses a permutation test on cluster labels; **CellChat** ([Jin et al. 2021](https://doi.org/10.1038/s41467-021-21246-9)) models the interaction by mass action and aggregates by pathway; **NicheNet** ([Browaeys et al. 2020](https://doi.org/10.1038/s41592-019-0667-5)) goes a step further and asks which ligands best explain the target genes changing in the receiving cells; **LIANA** ([Dimitrov et al. 2022](https://doi.org/10.1038/s41467-022-30755-0)) runs several methods and takes a consensus. **LIANA** wraps CellPhoneDB, CellChat, NATMI, Connectome and others in one interface and combines their rankings into a consensus; use it because different methods give different top interactions on the same data, and an interaction ranked highly by several is more trustworthy. Check (1) that the ligand–receptor resource includes multimeric complexes, (2) the minimum fraction of cells expressing each gene (typically 10%), and (3) that rare cell types are not dropped by a cell-count filter. With multi-sample data, compare conditions on pseudobulk expression per donor rather than treating cells as replicates. Three shared limitations: mRNA is not protein; expression of a ligand and its receptor does not prove signalling; and scRNA-seq does not know whether the two cells are near each other. The last limitation is why spatially constrained methods exist (Section [10.8]({{< relref "/sc-spatial/10-spatial-analysis.md#108-spatially-constrained-communication-and-comparisons-between-conditions" >}})).

LIANA runs a consensus of methods through one call. The example uses the unstimulated PBMCs of the Kang et al. 2018 experiment (Section 9.12, step A1): 8 donors, about 14,000 cells, 8 cell types, with the `consensus` ligand–receptor resource and the 10% expression threshold recommended above. Because this is a single-sample score, it describes the pooled donors; for a condition comparison use per-donor pseudobulk, as noted.

```python
# Dataset: Kang et al. 2018 PBMC, GEO GSE96583 batch 2, control cells only (adata from Section 9.12 step A1)
import scanpy as sc, liana as li
ctrl = adata[adata.obs.condition == "ctrl"].copy()
sc.pp.normalize_total(ctrl, target_sum=1e4); sc.pp.log1p(ctrl)
li.mt.cellphonedb(ctrl, groupby="cell_type", resource_name="consensus", expr_prop=0.1, use_raw=False,
                  n_perms=100, verbose=False, key_added="cpdb_res")            # permutation test, as in CellPhoneDB
li.mt.rank_aggregate(ctrl, groupby="cell_type", resource_name="consensus", expr_prop=0.1, use_raw=False,
                     n_perms=100, verbose=False)                               # consensus of several methods -> ctrl.uns["liana_res"]
top = ctrl.uns["liana_res"].sort_values("specificity_rank").head(5)
print(top[["source", "target", "ligand_complex", "receptor_complex", "magnitude_rank", "specificity_rank"]].to_string(index=False))
```

**Copy number from expression.** In tumours, malignant cells often carry large chromosomal gains or losses. **inferCNV** and **CopyKAT** compute moving averages of expression along chromosomes relative to normal reference cells: a long stretch of uniformly lower expression suggests a deletion. This is the usual way to separate malignant cells from normal epithelium. Assumptions and pitfalls: a set of cells that are truly diploid must be supplied as reference (immune and stromal cells of the same sample are the usual choice; without them the baseline is guessed); expression only reflects dosage for genes that are expressed, so gene-poor regions are blind; segments shorter than a few megabases are not resolved; whole-genome-doubling and balanced copy-neutral changes are invisible to an expression average; and cell-type expression programmes can mimic gains, for example a lineage-specific gene cluster on a chromosome arm. **CopyKAT** ([Gao et al. 2021](https://doi.org/10.1038/s41587-020-00795-2)) selects confident diploid cells automatically and clusters cells into aneuploid and diploid; **inferCNV** needs the user to give the reference group explicitly. Validate with an orthogonal measure, such as allelic imbalance (Numbat below) or bulk or DNA copy number from the same tumour.

> [!TIP] Bridge from statistical genetics: Numbat calls copy number with haplotypes
>
> **Numbat** ([Gao et al. 2023](https://doi.org/10.1038/s41587-022-01468-y)) adds allelic signal to copy-number calling: if a chromosome segment loses one copy, the heterozygous SNPs in that segment become strongly imbalanced towards one haplotype. Because each cell has only a few reads per SNP, Numbat phases SNPs with a population reference panel and sums the signal along haplotypes. Phasing and imputation skills apply directly here.

## 9.8 Perturbation analysis (Perturb-seq downstream)

In Perturb-seq ([Dixit et al. 2016](https://doi.org/10.1016/j.cell.2016.11.038)) cells carry a CRISPR guide, and the guide identity is read out together with the transcriptome. The downstream questions are: which genes change when a target is knocked down, which perturbations have similar effects, and what happens when two are combined.

**Basic workflow.**

1. Assign guides to cells and discard cells with no guide or multiple guides (or model them explicitly). Check that the target gene is actually reduced in cells with its guide (knockdown efficiency per target); a perturbation without knockdown cannot be interpreted.
2. For each perturbation, test differential expression against non-targeting-guide cells. Cells from one pooled experiment share a batch, but use the guide or the lane as a covariate and, where several guides target one gene, treat guides as replicates.
3. Summarise each perturbation as a vector of effects over genes (a perturbation signature) and cluster perturbations; target genes with similar signatures usually share a complex or pathway.
4. For combinations, ask whether the double effect is additive or shows genetic interaction.

> [!NOTE] Worked example: an additive baseline for a double perturbation
>
> Single knockdown of gene X changes four readout genes by log fold changes $(1.2, -0.5, 0.5, 0.0)$ and knockdown of gene Y by $(0.3, 0.0, 0.0, 0.5)$. The additive prediction for the double X+Y is the sum: $(1.5, -0.5, 0.5, 0.5)$. Suppose the observed double effect is $(2.0, -1.0, 0.5, 0.0)$. The root-mean-square error of the additive prediction is $\sqrt{(0.5^2+0.5^2+0^2+0.5^2)/4} = 0.433$. Predicting *no change at all* gives $\sqrt{(2.0^2+1.0^2+0.5^2+0^2)/4} = 1.146$. Genes where the observed value departs from the sum (the first, second and fourth here) are candidate genetic interactions; a model that claims to learn interactions must beat the additive 0.433 to show it has learned anything beyond the singles. (The numbers are illustrative.)

**The benchmark lesson.** Several deep-learning and foundation-model methods (scGen, GEARS and foundation models such as scGPT among them; see [Roohani et al. 2023](https://doi.org/10.1038/s41587-023-01905-6) and [Cui et al. 2024](https://doi.org/10.1038/s41592-024-02201-0)) were proposed to predict the effect of unseen perturbations. [Ahlmann-Eltze, Huber & Anders 2025](https://doi.org/10.1038/s41592-025-02772-6) compared such models with deliberately simple baselines (an additive model for double perturbations and a mean-effect or linear model for unseen single perturbations) and reported that the deep-learning models did not outperform these baselines, as the title of the paper states. Likewise, [Kedzierska et al. 2025](https://doi.org/10.1186/s13059-025-03574-x) evaluated pretrained single-cell foundation models in zero-shot mode and found that their embeddings did not consistently beat simpler approaches (highly variable genes, scVI, Harmony) for clustering and batch integration. Practical rules: always include the additive or mean baseline in any perturbation-prediction evaluation; hold out entire perturbations (not random cells) when testing; and prefer a fine-tuned or simple model over a zero-shot foundation-model embedding unless you have tested it against HVG + PCA on your own data.

## 9.9 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Negative binomial GLM on pseudobulk | Counts per donor are NB with a mean-variance trend; donors independent | Case-control DE per cell type | edgeR, DESeq2, limma-voom | Needs several donors per group; loses cell-level heterogeneity |
| Mixed model with donor random effect | Cell-level counts conditional on donor are independent | DE with donor structure on cell-level data | MAST (random effects), glmmTMB, NEBULA | Slow; convergence problems with rare cell types |
| Dirichlet-multinomial | Cell-type counts per sample are multinomial with Dirichlet-distributed proportions; one reference type stable | Differential abundance | scCODA | Reference choice drives the result |
| Logit or arcsine transform plus linear model | Transformed proportions are roughly Gaussian with moderated variance | Differential abundance with covariates | propeller | Poor when counts per donor are very small |
| NB GLM on kNN neighbourhood counts | Neighbourhood counts per donor are NB; the graph reflects state | Differential abundance without clusters | Milo | Depends on the kNN graph and on batch correction |
| Logistic regression, SVM, kNN classifiers | Query cells resemble reference cells in a shared feature space | Reference-based annotation | CellTypist, SingleR, Azimuth | Closed label set; batch shift |
| Variational autoencoder with NB likelihood | Latent-variable model captures batch-free state | Integration, semi-supervised annotation, imputation | scVI, scANVI, totalVI | Needs tuning; latent space hard to interpret |
| Kinetic ODE for splicing | Piecewise-constant rates shared across cells | RNA velocity | velocyto, scVelo | Fails with lineage-specific kinetics or no unspliced signal |
| Principal graph or diffusion map | Similarity in expression reflects developmental distance | Pseudotime and lineage topology | Slingshot, Monocle, PAGA, Palantir | Needs a root; topology assumed |
| Markov chain on kNN graph | Fate is a random walk over similarity plus velocity | Fate probabilities | CellRank | Sensitive to graph and velocity quality |
| Co-expression plus motif or chromatin filter | A factor's targets are co-expressed and carry its motif or open enhancer | Regulons, gene regulatory networks | SCENIC, SCENIC+ | Motif ambiguity; correlation is not causation |
| Permutation or mass-action ligand–receptor scoring | Expression of ligand and receptor implies potential signalling | Cell–cell communication | CellPhoneDB, CellChat, LIANA | No spatial or protein information |
| Hidden Markov or segmentation of expression | Expression along a chromosome reflects copy number | Tumour copy number | inferCNV, CopyKAT, Numbat | Diploid reference needed; low resolution |

**Choosing among them.** For group comparisons across donors, start from pseudobulk NB models (replicates are donors) and move to mixed models only when you need within-donor cell-level information. For composition, use propeller for designs with covariates and many donors, scCODA when you want an explicit compositional model with a reference type, and Milo when the change is inside a cluster. For annotation, a reference classifier plus marker check is faster than training a deep model; use scANVI when you must also integrate batches. For dynamics, treat pseudotime as the first-line tool and velocity as supporting evidence, never the only one. For regulation and communication, use consensus approaches and validate in perturbation or spatial data.

## 9.10 Research directions and applications

**Research directions.**

- *Benchmarks before models.* The perturbation and zero-shot results in Section 9.8 shifted the field from proposing larger models to testing them against simple baselines; expect future work to centre on held-out-perturbation benchmarks and calibrated uncertainty.
- *Donor-level inference at scale.* Atlases of thousands of donors make donor, not cell, the unit of analysis; mixed and compositional models that scale to this size are an active area.
- *Velocity beyond splicing.* Metabolic labelling, multi-omic velocity and mechanistic stochastic models respond to the critiques in Section 9.6.
- *Regulation from multiomics.* SCENIC+ and related tools combine chromatin and expression; the next step is validating regulons by perturbation.
- *Communication with spatial context.* LIANA+ ([Dimitrov et al. 2024](https://doi.org/10.1038/s41556-024-01469-w)) extends consensus communication analysis to spatial and multicellular settings.

**Applications.**

- *Disease mechanism.* Donor-aware DE and abundance tests identify cell types whose proportion or programme shifts in disease, giving targets for follow-up in tissues of interest.
- *Tumour biology.* Copy-number inference separates malignant from normal cells, and communication analysis suggests tumour–immune signalling, to be tested in spatial or functional data.
- *Reference-based diagnosis support.* Projection of patient samples onto an atlas, with unassigned-cell reporting, flags unexpected cell states.
- *Target discovery.* Perturb-seq screens link genes to cell-state programmes, which is relevant to variant-to-function work after GWAS (connecting to the statistical-genetics chapters of this site).

## 9.11 Exercises

<details>
<summary>Exercise 1. In the three-type example of Section 9.2, disease has A = 1,500, B = 300, C = 200 cells and control has A = 500, B = 300, C = 200. Compute the proportion of C in each group and the ratio B/C in each group. What can and cannot be concluded?</summary>

Control total 1,000, so C = 200/1,000 = 0.20; disease total 2,000, so C = 200/2,000 = 0.10. The proportion of C halves although its count is unchanged. B/C is 300/200 = 1.5 in both groups, so B and C do not change relative to each other. The data support "A expanded relative to B and C" only; saying B and C decreased in number is not supported without an absolute anchor.
</details>

<details>
<summary>Exercise 2. A cell is classified with probabilities 0.46, 0.41 and 0.13 for three labels. Compute the margin and say whether to call a label under a threshold of top probability at least 0.5. What would you do with a cluster where 15% of cells are Unassigned?</summary>

The margin is $0.46 - 0.41 = 0.05$. The top probability 0.46 is below 0.5, so the cell stays Unassigned. For a cluster with many Unassigned cells, subset them, re-cluster and annotate by markers: they may be a state absent from the reference.
</details>

<details>
<summary>Exercise 3. Single knockdowns of X and Y give effects (1.2, -0.5, 0.5, 0.0) and (0.3, 0.0, 0.0, 0.5) on four genes. The observed double knockdown is (2.0, -1.0, 0.5, 0.0). Compute the additive prediction, its RMSE, and the RMSE of a no-change prediction. Which genes suggest interaction?</summary>

Additive prediction: (1.5, -0.5, 0.5, 0.5). Squared errors: 0.25, 0.25, 0, 0.25, mean 0.1875, RMSE $\sqrt{0.1875} = 0.433$. No-change prediction: squared errors 4, 1, 0.25, 0, mean 1.3125, RMSE 1.146. The first, second and fourth genes differ from the additive value and are candidate interactions; gene three agrees with it.
</details>

## 9.12 Try it on real data

Three public datasets cover the main workflows of this section. Every block in Sections 9.1 to 9.7 runs on one of them, and the steps below build the inputs, add the checks, and give the numbers a December 2026 run produced.

**Environment and cost.** Tested on a shared Linux container with 2 CPU cores, 8 GB RAM and no GPU. Datasets A and B ran in Python 3.13 with scanpy 1.13.0, anndata 0.14, pydeseq2 0.7.0, pertpy 1.5.2 (JAX backend), liana 2.1.2, scvi-tools 1.5.3, harmonypy 2.1.0 and scanorama 1.7.4. Dataset C ran in Python 3.12 with scanpy 1.12.6, scvelo 0.3.4, cellrank 2.4.0 and pandas 2.3.3, because scVelo 0.3.4 does not run with pandas 3.

```bash
python3 -m venv sc && . sc/bin/activate
pip install scanpy pydeseq2 "pertpy[jax]" liana scvi-tools harmonypy scanorama igraph leidenalg   # scvi-tools pulls in PyTorch (several GB)
deactivate; python3.12 -m venv vel && . vel/bin/activate
pip install scvelo cellrank "pandas<3"                                                              # separate environment for dataset C
```

### Dataset A: PBMCs with and without interferon-β (Kang et al. 2018)

GEO series **GSE96583**: human PBMCs from 8 donors pooled in one run and assigned back to donors by genotype (demuxlet), half of each sample stimulated with interferon-β for 6 hours ([Kang et al. 2018](https://doi.org/10.1038/nbt.4042)). The batch-2 libraries used here (`GSM2560248` control, `GSM2560249` stimulated) hold 29,065 droplets, of which 24,679 are singlets after the authors' annotation; the download is the 73 MB `GSE96583_RAW.tar` plus two small tables. Eight donors with a paired design make it the smallest dataset on which pseudobulk, differential abundance and communication analysis can all be shown properly.

**Step A1: download and build the AnnData object.**

```bash
mkdir -p kang && cd kang
B=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE96nnn/GSE96583/suppl
curl -O $B/GSE96583_RAW.tar -O $B/GSE96583_batch2.genes.tsv.gz -O $B/GSE96583_batch2.total.tsne.df.tsv.gz
cd ..
```

```python
import tarfile, gzip, io
import pandas as pd, anndata as ad, scipy.io

tar = tarfile.open("kang/GSE96583_RAW.tar")
read = lambda name: gzip.decompress(tar.extractfile(name).read())
genes = pd.read_csv("kang/GSE96583_batch2.genes.tsv.gz", sep="\t", header=None)           # Ensembl ID, symbol
meta = pd.read_csv("kang/GSE96583_batch2.total.tsne.df.tsv.gz", sep="\t")                  # index = barcode; ind = donor, stim, cell, multiplets
parts, seen = [], set()
for gsm, mtx, cond in [("GSM2560248", "GSM2560248_2.1.mtx.gz", "ctrl"), ("GSM2560249", "GSM2560249_2.2.mtx.gz", "stim")]:
    X = scipy.io.mmread(io.BytesIO(read(mtx))).T.tocsr().astype("float32")
    bc = read(f"{gsm}_barcodes.tsv.gz").decode().split()
    bc = [b + "1" if b in seen else b for b in bc]       # the authors' table renames 313 barcodes shared by both libraries: XXX-1 -> XXX-11
    seen.update(bc)
    a = ad.AnnData(X=X, obs=pd.DataFrame(index=bc)); a.var_names = genes[1].values; a.var_names_make_unique()
    parts.append(a)
adata = ad.concat(parts, join="inner")
adata = adata[adata.obs_names.isin(meta.index)].copy()
adata.obs = meta.loc[adata.obs_names, ["ind", "stim", "cell", "multiplets"]].astype(str)
adata.obs.columns = ["donor", "condition", "cell_type", "multiplets"]
adata = adata[adata.obs.multiplets == "singlet"].copy()                                    # drop demuxlet doublets
adata.layers["counts"] = adata.X.copy()
adata.write_h5ad("kang.h5ad"); print(adata.shape)
```

Expected: `(24679, 35635)`; per donor and condition between 461 (donor 1039, control) and 2,738 (donor 1015, control) cells. The cell types are in `cell_type`: CD4 T cells (10,389), CD14+ monocytes (5,385), B cells (2,573), CD8 T cells (2,042), NK cells (1,993), FCGR3A+ monocytes (1,599), dendritic cells (432) and megakaryocytes (260). Without the barcode fix, the 313 repeated barcodes silently receive the control labels, which is a quiet way to put wrong metadata on 1% of cells.

**Step A2: pseudobulk differential expression** is the block of Section 9.1. Runtime: about 2 minutes for 16 pseudobulks and 4,914 genes. Expected: 2,841 genes at FDR 5%, and the cell-level Wilcoxon test on the same cells calls 1,550 genes (of 35,635 tested).

**Step A3: the null experiment.** The decisive test of a differential-expression method is a comparison in which nothing differs. Split the 8 unstimulated donors arbitrarily into two groups of four and test CD14+ monocytes both ways:

```python
import numpy as np, pandas as pd, scanpy as sc
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

sub = adata[(adata.obs.cell_type == "CD14+ Monocytes") & (adata.obs.condition == "ctrl")].copy()
donors = sorted(sub.obs.donor.unique())
sub.obs["fake"] = np.where(sub.obs.donor.isin(donors[::2]), "A", "B")        # arbitrary 4 vs 4 split: no true difference exists
pb = sc.get.aggregate(sub, by=["donor", "fake"], func="sum", layer="counts")   # pseudobulk first (layers["counts"] is untouched below)
sc.pp.normalize_total(sub, target_sum=1e4); sc.pp.log1p(sub)                   # cell-level test on normalised values
sc.tl.rank_genes_groups(sub, "fake", groups=["B"], reference="A", method="wilcoxon")
r = sc.get.rank_genes_groups_df(sub, "B")
print("cell-level Wilcoxon, FDR < 0.05:", (r.pvals_adj < 0.05).sum(), "of", len(r))

counts = pd.DataFrame(pb.layers["sum"], index=pb.obs_names, columns=pb.var_names).round().astype(int)
counts = counts.loc[:, (counts >= 10).sum(axis=0) >= 4]
dds = DeseqDataSet(counts=counts, metadata=pb.obs[["donor", "fake"]], design="~ fake", quiet=True); dds.deseq2()
st = DeseqStats(dds, contrast=["fake", "B", "A"], quiet=True); st.summary()
print("pseudobulk PyDESeq2, FDR < 0.05:", (st.results_df.padj < 0.05).sum(), "of", counts.shape[1])
```

Expected (about 2 minutes): 75 genes called by the cell-level test, 0 of 4,201 by the pseudobulk model. Other splits of the 8 donors give other counts; the cell-level number is never zero because the donor-to-donor variation is treated as cell-to-cell noise. The inflation grows with the number of cells per donor (Section 9.1), so it is larger for abundant cell types and deeper experiments.

**Step A4: differential abundance** is the block of Section 9.2 (about 1.5 minutes including JAX compilation). Expected: no cell type survives correction; scCODA reports no credible effects.

### Dataset B: heart cell atlas subsample (integration and label transfer)

The scvi-tools distribution of a subsample of the Human Heart Cell Atlas ([Litviňuková et al. 2020](https://doi.org/10.1038/s41586-020-2797-4)): 18,641 cells by 26,662 genes, 14 donors, 11 cell types, collected as four sources (`cell_source`: Harvard-Nuclei 6,796 cells, Sanger-Nuclei 6,937, Sanger-CD45 3,155 and Sanger-Cells 1,753). The file is 65 MB and is downloaded by `scvi.data.heart_cell_atlas_subsampled()`. Sources differ in chemistry and in what they enrich for, so batch and biology are partly confounded: some cell types occur in only one source (for example, adipocytes are in the two nuclei sources only, and lymphoid cells are mostly in the CD45-sorted source).

**Step B1: preparation and a scoring function.** The score is a simple stand-in for the scIB metrics (Section 9.4): the normalised entropy of the source labels among each cell's nearest neighbours (higher means better mixed, with 1 as the ceiling for equal-sized sources), and the adjusted Rand index (ARI) between Leiden clusters and the annotated cell types.

```python
import numpy as np, pandas as pd, scanpy as sc, scvi
from sklearn.metrics import adjusted_rand_score

adata = scvi.data.heart_cell_atlas_subsampled()
sc.pp.filter_genes(adata, min_counts=3)
adata.layers["counts"] = adata.X.copy()                                   # raw counts for scVI
sc.pp.normalize_total(adata, target_sum=1e4); sc.pp.log1p(adata); adata.raw = adata
sc.pp.highly_variable_genes(adata, n_top_genes=1200, subset=True, layer="counts", flavor="seurat_v3", batch_key="cell_source")
adata = adata[np.argsort(adata.obs.cell_source.astype(str).values, kind="stable")].copy()     # contiguous batches for Scanorama
sc.pp.pca(adata, n_comps=30)

def score(adata, rep, name):
    sc.pp.neighbors(adata, use_rep=rep, n_neighbors=30, key_added=name)
    sc.tl.leiden(adata, resolution=0.5, neighbors_key=name, key_added="l_" + name, flavor="igraph", n_iterations=2, directed=False)
    nn = adata.obsp[name + "_distances"].tocsr(); b = adata.obs.cell_source.cat.codes.values; K = len(np.unique(b)); ent = []
    for i in range(adata.n_obs):
        idx = nn.indices[nn.indptr[i]:nn.indptr[i + 1]]; p = np.bincount(b[idx], minlength=K) / max(len(idx), 1); p = p[p > 0]; ent.append(-(p * np.log(p)).sum())
    ari = adjusted_rand_score(adata.obs.cell_type, adata.obs["l_" + name])
    print(f"{name:10s} batch-entropy {np.mean(ent) / np.log(K):.3f}  ARI(cell_type) {ari:.3f}")
```

**Step B2: four embeddings.** Run `score(adata, "X_pca", "pca")`, then the Harmony and Scanorama calls of Section 9.4 (each followed by `score(adata, "X_harmony", "harmony")` and `score(adata, "X_scanorama", "scanorama")`), then the scVI and scANVI block of Section 9.5 with `score(adata, "X_scVI", "scvi")` and `score(adata, "X_scANVI", "scanvi")` (the scANVI embedding is `lvae.get_latent_representation()`). Finally the accuracy on the cells whose labels were hidden:

```python
held = adata.obs.cell_source == "Sanger-Cells"
print("scANVI accuracy on the held-out source:", (adata.obs.scanvi_pred[held] == adata.obs.cell_type[held]).mean())
```

Runtime on the 2-core CPU: preparation, PCA, Harmony and Scanorama about 2 minutes; scVI for 20 epochs at batch size 512 about 8 minutes (it was 12 to 45 seconds per epoch depending on load from other jobs); scANVI for 10 epochs about 1 minute. A GPU makes the two deep models take seconds per epoch.

**Expected scores (one run).**

| Embedding | Batch entropy (higher = better mixed) | ARI with cell type |
|---|---|---|
| PCA, no correction | 0.227 | 0.600 |
| Harmony | 0.387 | 0.742 |
| Scanorama | 0.359 | 0.589 |
| scVI (20 epochs) | 0.287 | 0.736 |
| scANVI (labels of one source hidden) | 0.370 | 0.787 |

scANVI classified 96.6% of the 1,753 whole cells whose labels were hidden correctly (the source with the largest technology shift from the nuclei samples). Read the table with three cautions. First, the ARI values move between runs: Harmony gave 0.739, 0.743, 0.742 and 0.781, and uncorrected PCA 0.600 and 0.721, depending on cell order and Leiden's random start, so differences below about 0.05 are not evidence. Second, scVI here was trained for 20 epochs only and mixes the sources less than Harmony, which fits the statement above that a short PCA-plus-Harmony pipeline is a hard baseline to beat. Third, scANVI saw labels for three of the four sources, so its ARI is not a like-for-like comparison with the unsupervised methods; the useful number is the held-out accuracy.

### Dataset C: pancreatic endocrinogenesis (RNA velocity and fate)

GEO series **GSE132188**: mouse embryonic pancreas at E15.5, 10x Genomics, 3,696 cells in the version packaged with scVelo, with spliced and unspliced count layers and annotated clusters from ductal cells through Ngn3-low and Ngn3-high endocrine progenitors, pre-endocrine cells, and the alpha, beta, delta and epsilon fates ([Bastidas-Ponce et al. 2019](https://doi.org/10.1242/dev.173849)). The file is 52 MB.

```bash
# scVelo downloads it from GitHub; if github.com is blocked, fetch the same file from raw.githubusercontent.com:
mkdir -p data/Pancreas
curl -o data/Pancreas/endocrinogenesis_day15.h5ad https://raw.githubusercontent.com/theislab/scvelo_notebooks/master/data/Pancreas/endocrinogenesis_day15.h5ad
```

**Step C1: stochastic velocity and CellRank** is the block of Section 9.6 (about 2 minutes). Expected: CellRank's GPCCA finds three terminal states, *Alpha*, *Beta* and a ductal state (30 cells each); the mean fate probabilities per cluster give Ngn3-high progenitors 0.95 for Beta and the Alpha cluster 0.59 for Alpha. The Delta and Epsilon clusters are not resolved as separate terminal states and are assigned mostly to Beta (0.94) and Alpha/Beta (0.46/0.54): this fast model reaches the main branches but not the rare ones, so it is a check of the pipeline and not a result on pancreas biology.

**Step C2: the dynamical model** (the slow variant):

```python
import scvelo as scv, scanpy as sc
adata = scv.datasets.pancreas()
scv.pp.filter_and_normalize(adata, min_shared_counts=20); sc.pp.log1p(adata); sc.pp.highly_variable_genes(adata, n_top_genes=2000, subset=True)
scv.pp.moments(adata, n_pcs=30, n_neighbors=30)
scv.tl.recover_dynamics(adata, n_jobs=1)             # the slow step: about 29 minutes on one shared core for 2,000 genes
scv.tl.velocity(adata, mode="dynamical"); scv.tl.velocity_graph(adata); scv.tl.latent_time(adata)
print(adata.obs.groupby("clusters").latent_time.median().sort_values().round(2))
print("genes with fit_likelihood > 0.1:", (adata.var.fit_likelihood > 0.1).sum())
```

Expected: median latent time rises from Ductal (0.13) and Ngn3 low EP (0.15) through Ngn3 high EP (0.49) to the endocrine clusters (Epsilon and Delta 0.77, Pre-endocrine 0.80, Beta and Alpha 0.81), the order of known differentiation, and 1,257 of the 2,000 genes pass the fit-likelihood threshold of 0.1. The ordering agreeing with prior knowledge is the sanity check that matters; the absolute values of latent time have no units.

## 9.13 Public datasets for downstream analysis

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| PBMC ± interferon-β (Kang et al. 2018) | GEO [GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583) | Human PBMC, 8 donors, control and stimulated, demultiplexed by genotype | 73 MB (`GSE96583_RAW.tar`) | Pseudobulk DE, differential abundance, communication |
| Heart cell atlas subsample | scvi-tools `heart_cell_atlas_subsampled()`; source [Litviňuková et al. 2020](https://doi.org/10.1038/s41586-020-2797-4) | Human heart, 18,641 cells, 4 sources, 14 donors, 11 cell types | 65 MB | Integration benchmarks, scANVI label transfer |
| Pancreatic endocrinogenesis E15.5 | GEO [GSE132188](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132188); `scv.datasets.pancreas()` | Mouse, 3,696 cells, spliced and unspliced counts | 52 MB | RNA velocity, CellRank, trajectory inference |
| Dentate gyrus neurogenesis | GEO [GSE95315](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE95315); `scv.datasets.dentategyrus()` | Mouse hippocampus, 10x, postnatal day 12 and 35 in the scVelo copy | not downloaded in the December 2026 session | Branching velocity, a harder test than the pancreas |
| Human lymph node Visium and lymphoid scRNA-seq reference | 10x `V1_Human_Lymph_Node`; cell2location paper reference (Section 10.13) | 4,035 spots and a 73,260-cell reference | 38 MB and 552 MB | Cell-type deconvolution and spatially constrained communication |

The dentate gyrus object was not downloaded in the December 2026 session; its description follows the scVelo documentation and GEO series summary (5,454 cells from postnatal days 12, 16, 24 and 35 in the series, of which the scVelo copy uses two time points). The PBMC, heart atlas and pancreas objects were downloaded and run as described in Section 9.12.
