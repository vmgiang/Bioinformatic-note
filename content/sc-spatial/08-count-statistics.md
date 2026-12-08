---
title: "8. Statistics of counts, normalisation, dimensionality reduction and clustering"
linkTitle: "8. Count statistics and clustering"
weight: 8
math: true
prev: /sc-spatial/07-fastq-to-counts
next: /sc-spatial/09-downstream
---

This section is the backbone of the classical analysis. It goes from the probability model of a single count, through normalisation and gene selection, to PCA, neighbour graphs, clustering and 2D maps. Each step rests on an assumption that must be understood to know when it fails.

## 8.1 Where a count comes from

Consider gene $g$ in cell $i$. The cell contains a certain amount of mRNA of this gene; the experiment captures a small random fraction of those molecules. Sampling a small fraction at random from a large set gives approximately a Poisson count:

$$
x_{ig} \sim \operatorname{Poisson}(s_i\, \mu_g), \qquad \mathbb{E}[x_{ig}] = \operatorname{Var}(x_{ig}) = s_i\, \mu_g,
$$

where $\mu_g$ is the relative expression level of the gene and $s_i$ is the cell's **size factor**, which gathers every technical factor that makes this cell counted more or less (capture efficiency, sequencing depth).

The Poisson model describes only sampling noise. Cells of the same type also differ genuinely in expression (transcriptional bursting, cell cycle, cell size). If the true expression level varies around its mean according to a Gamma distribution and is then sampled by a Poisson process, the result is the **negative binomial** (NB) distribution:

$$
x \sim \operatorname{NB}(\mu, \theta): \qquad \mathbb{E}[x] = \mu, \qquad \operatorname{Var}(x) = \mu + \frac{\mu^2}{\theta}. \tag{3}
$$

The parameter $\theta$ measures **overdispersion**: as $\theta \to \infty$ the NB returns to the Poisson, and smaller $\theta$ means larger variance. (Some packages use $\phi = 1/\theta$; check the convention.) The term $\mu$ is sampling noise; the term $\mu^2 / \theta$ is the remaining biological plus technical variation.

> [!NOTE] Worked example: variance and the probability of zero
>
> With $\mu = 5$, $\theta = 10$: $\operatorname{Var} = 5 + 25/10 = 7.5$, larger than the Poisson value of 5. The NB probability of a zero count is $\left(\frac{\theta}{\theta + \mu}\right)^{\theta} = (10/15)^{10} \approx 0.017$, compared with $e^{-5} \approx 0.007$ under the Poisson.
>
> For a lowly expressed gene with $\mu = 0.1$: the Poisson gives $P(0) = e^{-0.1} = 0.905$; the NB with $\theta = 10$ gives $(10/10.1)^{10} \approx 0.905$. More than 90% of cells have a zero count for this gene, and this is fully explained by sampling noise (Fig. 20).

{{< figure src="images/sc-spatial/mean-variance.png" caption="**Fig. 20 | Poisson and negative binomial count models.** **a**, Variance against mean μ under the Poisson and the negative binomial (equation (3)) with θ = 1 and θ = 10; the models agree at small means and diverge at large means (point: μ = 5, θ = 10, variance 7.5). **b**, Probability of a zero count against the mean; for lowly expressed genes most counts are zero under both models. Curves computed from the formulas." >}}

The example touches an old debate. Early methods treated zeros in scRNA-seq as "dropouts", a separate technical phenomenon requiring **zero-inflated** models. Svensson showed that for droplet data with UMIs, the number of zeros matches what the NB predicts; no extra zero-inflation component is needed ([Svensson 2020](https://doi.org/10.1038/s41587-019-0379-5)). Most zeros mean "not sampled", not "gene off" and not "failed experiment". In practice: zeros need not be "filled in" before analysis, and the NB is a sound default for UMI data.

## 8.2 Normalisation

Two cells of the same type can differ several-fold in total UMIs for purely technical reasons. Normalisation removes this difference so that expression levels become comparable.

**Library-size normalisation followed by a log.** The simplest approach divides each cell's counts by a size factor $s_i$ proportional to its total UMIs, then takes $\log(1 + \cdot)$.

> [!NOTE] Worked example: size factors
>
> Two cells have 2,000 and 8,000 total UMIs; the mean is 5,000. The size factors are $s_1 = 2{,}000 / 5{,}000 = 0.4$ and $s_2 = 8{,}000 / 5{,}000 = 1.6$. A gene has a count of 4 in cell 1 and 16 in cell 2. After normalisation: $4 / 0.4 = 10$ and $16 / 1.6 = 10$; the two cells have the same relative expression. Taking logs: $\ln(1 + 10) = 2.40$. (Scanpy scales to a total of 10,000 by default instead of the sample mean; this changes only a multiplicative constant before the log.)

The log does two things: it compresses large values so that a few very highly expressed genes do not dominate distances, and it makes the variance less dependent on the mean. It has two weaknesses: the added 1 (the pseudocount) is arbitrary, and for lowly expressed genes the transformation does not stabilise the variance.

**scran.** Total UMIs are a poor size-factor estimate when RNA composition differs strongly between cells. **scran** ([Lun et al. 2016](https://doi.org/10.1186/s13059-016-0947-7)) pools the counts of groups of cells to avoid zeros, estimates size factors for the pools, and deconvolves them into per-cell size factors.

**Pearson residuals.** Another approach abandons the log: fit an NB model for each gene and use standardised residuals. **sctransform** ([Hafemeister & Satija 2019](https://doi.org/10.1186/s13059-019-1874-1)) regresses $\log \mu_{ig} = \beta_{0g} + \beta_{1g} \log n_i$, where $n_i$ is the cell's total UMIs, smooths the parameters across genes, and computes

$$
r_{ig} = \frac{x_{ig} - \mu_{ig}}{\sqrt{\mu_{ig} + \mu_{ig}^2 / \theta_g}}. \tag{4}
$$

Lause and colleagues showed that the closed-form solution $\mu_{ig} = n_i\, p_g$, with $p_g$ the fraction of all UMIs in the data belonging to gene $g$, and a single shared $\theta$ (for example 100) give almost the same result ([Lause et al. 2021](https://doi.org/10.1186/s13059-021-02451-7)).

> [!NOTE] Worked example: one Pearson residual
>
> A cell has $n_i = 2{,}000$ UMIs. Gene $g$ accounts for $p_g = 0.001$ of all UMIs in the data, so the expected count is $\mu = 2{,}000 \times 0.001 = 2$. The cell has $x = 8$. With $\theta = 100$: expected variance $2 + 4/100 = 2.04$, standard deviation 1.43, residual $r = (8 - 2) / 1.43 \approx 4.2$. The gene is more than four standard deviations above expectation in this cell: a strong signal. If $x = 2$, then $r = 0$, however deeply or shallowly the cell was sequenced.

Which is better? A broad benchmark by Ahlmann-Eltze and Huber concluded that the simple transformation $\log(x/s + 1)$ followed by PCA performs as well as or better than more complex methods on most criteria ([Ahlmann-Eltze & Huber 2023](https://doi.org/10.1038/s41592-023-01814-1)). The practical advice: start with log-normalisation, and try Pearson residuals when sequencing depth seems to drive the structure.

## 8.3 Highly variable genes

Most of the 20,000 genes do not distinguish cell types; keeping them only adds noise to distances. The **highly variable gene** (HVG) step keeps about 2,000–3,000 genes whose variance across cells exceeds what is expected for a gene with the same mean. The comparison must be against the mean-dependent expectation, because, as equation (3) shows, variance grows with the mean even with no biology at all. The `vst` method of Seurat v3 ([Stuart et al. 2019](https://doi.org/10.1016/j.cell.2019.05.031)) fits a smooth curve of log(variance) against log(mean) on raw counts, standardises each gene by the expected variance at its mean, and ranks genes by the standardised variance. With several batches, select HVGs within each batch and keep genes selected in many batches, to avoid choosing genes that only reflect batch.

**Methods compared.** All HVG methods ask the same question (is this gene more variable than a gene of the same mean?) and differ in the scale on which they ask it:

| Method | Input | Idea | Where |
|---|---|---|---|
| Binned dispersion (`seurat`, `cell_ranger` flavours) | log-normalised values | Group genes into bins of mean expression and z-score the dispersion (variance/mean) within each bin; the `cell_ranger` flavour uses medians and MADs in the bins | Scanpy defaults; classic Seurat |
| Variance-stabilising (`seurat_v3`, `vst`) | raw counts | Fit variance against mean on the log scale, standardise counts by the fitted variance, rank by the standardised variance | Seurat v3 and later; Scanpy |
| Trend-based variance of log values (`modelGeneVar`) | log-normalised values | Fit a trend of variance against mean, optionally to Poisson-simulated spike-in-like data (`modelGeneVarByPoisson`), and take the residual biological component | scran |
| Pearson-residual variance | raw counts | Variance of the residuals of equation (4); genes with large residual variance are variable | Scanpy (`flavor="pearson_residuals"`) |
| Deviance | raw counts | Deviance of each gene from a null multinomial model with no cell structure; no clustering needed ([Townes et al. 2019](https://doi.org/10.1186/s13059-019-1861-6)) | scry |
| Dropout-based (M3Drop and relatives) | raw counts | Genes whose zero fraction is higher than expected for their mean | M3Drop |

A comparison of seven HVG methods from six packages (on homogeneous populations of cells) found discrepancies between the methods and that reproducible HVG calls need larger sample sizes than differential-expression analysis ([Yip et al. 2018](https://doi.org/10.1093/bib/bby011)), so treat the HVG list as an approximate feature set, not as a discovery. The choice of features also matters downstream: a benchmark of 68 integration method and preprocessing combinations showed that HVG selection improves the performance of integration methods, whereas scaling pushes methods to prioritise batch removal over the conservation of biological variation ([Luecken et al. 2021](https://doi.org/10.1038/s41592-021-01336-8)). Decision rule: use `seurat_v3`/`vst` or Pearson-residual selection on raw counts when depth varies strongly between cells, binned dispersion on log values for quick looks, and deviance when clustering has not yet been done and you want selection free of any clustering.

Practical points. (i) Use 2,000–3,000 genes as a starting value and check that known markers of the expected cell types are included; if rare-type markers are missing, add them to the list or raise the number, because a rare type contributes little variance. (ii) Remove from the HVG list genes that are technical or unwanted (mitochondrial, ribosomal, sex-chromosome genes, and in some designs cell-cycle genes) before PCA, not after. (iii) With batches, rank the genes by the number of batches in which they are selected, and use the genes selected in most batches.

**Pearson-residual HVGs versus the binned-dispersion default (executed).** In Scanpy 1.13 the residual-based selection lives in `sc.experimental.pp`; it takes raw counts and no normalisation. The code compares its 2,000 genes with those of the `seurat` flavour on 1,222 PBMCs (`pbmc_1k_v3`, Section 8.12).

```python
import scanpy as sc

adata = sc.read_10x_h5("pbmc_1k_v3_filtered_feature_bc_matrix.h5")
adata.var_names_make_unique(); sc.pp.filter_genes(adata, min_cells=3)

sc.experimental.pp.highly_variable_genes(adata, flavor="pearson_residuals", n_top_genes=2000)
hv_residual = adata.var["highly_variable"].copy()          # selection on raw counts

sc.pp.normalize_total(adata, target_sum=1e4); sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=2000, flavor="seurat")   # overwrites the column
print(int((hv_residual & adata.var["highly_variable"]).sum()), "of 2000 genes shared")  # 1137
```

Only 1,137 of 2,000 genes (57%) are shared, in line with the comparison literature cited above: two reasonable HVG methods disagree on almost half the list, and what matters is whether the markers of the expected cell types are on it. Check this before trusting either list, for example with `adata.var.loc[["CD3E", "MS4A1", "LYZ", "NKG7"], "highly_variable"]`.

## 8.4 PCA

After HVG selection and centring each gene to mean 0 (and usually scaling to variance 1), we have a matrix $Z$ of size $n \times p$. PCA finds the orthogonal directions in gene space along which the data vary most, through the decomposition

$$
Z = U \Sigma V^\top,
$$

where the columns of $V$ are the principal directions (gene loadings), $U\Sigma$ holds the cells' coordinates on the components, and $\sigma_k^2 / (n - 1)$ is the variance explained by component $k$.

> [!NOTE] Worked example: PCA on three cells and two genes
>
> Three cells have (gene 1, gene 2) = (0, 0), (1, 1), (2, 2). Subtracting the mean (1, 1): $(-1, -1)$, $(0, 0)$, $(1, 1)$. The covariance matrix (dividing by $n - 1 = 2$) is $\begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix}$, with eigenvalues 2 and 0. The eigenvector for eigenvalue 2 is $(1, 1)/\sqrt{2}$: PC1 is the direction "both genes increase together" and explains 100% of the variance. The cells' coordinates on PC1 are $-\sqrt{2}$, 0 and $\sqrt{2}$. Two perfectly correlated genes are compressed into one axis with no loss of information. In real data, a programme of hundreds of co-varying genes (a cell type, the cell cycle) is compressed into a few PCs in the same way.

Keeping the first 30–50 PCs is a common choice; the elbow of the explained-variance plot can guide it, but keeping a few too many PCs does less harm than keeping too few. PCA plays three roles: it compresses sampling noise (independent noise across genes spreads evenly into the trailing PCs), it makes Euclidean distances more meaningful, and it reduces the computational cost of every later step.

> [!TIP] Bridge from statistical genetics: familiar PCA, different role
>
> In GWAS, PCA on the genotype matrix gives ancestry axes that are used as covariates against stratification. Here PCA on the expression matrix gives axes of cell type and cell state and serves as the space in which distances between cells are measured. Two shared lessons: the first PC captures the largest variation, not necessarily the most interesting one (here PC1 often correlates with total UMIs or the cell cycle), and a batch can occupy a whole PC if left untreated.

#### How many PCs?

Three ways to choose the number of PCs, from the cheapest to the most principled:

1. **Elbow.** Plot the variance of PC $k$ against $k$ and keep the PCs before the curve flattens. It is subjective, but robust to a few PCs too many.
2. **Random-matrix bound (Marchenko–Pastur).** If the $p$ genes were pure noise with unit variance across $n$ cells, the eigenvalues of the covariance matrix would lie below the upper edge $\lambda_+ = (1 + \sqrt{p/n})^2$ (and above $\lambda_- = (1 - \sqrt{p/n})^2$). Eigenvalues above $\lambda_+$ cannot be explained by noise and are kept; this is the basis of random-matrix denoising for single-cell data ([Aparicio et al. 2020](https://doi.org/10.1016/j.patter.2020.100035)). It assumes that the noise is independent across genes with equal variance, which holds only approximately after scaling.
3. **Permutation.** Shuffle each gene independently across cells (this keeps each gene's distribution and destroys the correlation between genes), recompute the eigenvalues, repeat, and keep the PCs of the real data whose eigenvalue exceeds a high quantile (for example 95%) of the shuffled top eigenvalue. Seurat's JackStraw procedure ([Macosko et al. 2015](https://doi.org/10.1016/j.cell.2015.05.002)) is a variant of this idea.

> [!NOTE] Worked example: choosing the number of PCs on simulated data
>
> A simulated matrix has $n = 5{,}000$ cells and $p = 2{,}000$ genes, standardised to variance 1. Four co-expression programmes (150 genes each, of decreasing strength) were added to Gaussian noise. The covariance eigenvalues of the first ten PCs are 58.06, 40.08, 26.18, 14.06, 2.53, 2.50, 2.48, 2.48, 2.47 and 2.46, which explain 2.90%, 2.00%, 1.31%, 0.70%, 0.13%, 0.12%, 0.12%, 0.12%, 0.12% and 0.12% of the total variance.
>
> The elbow is after PC 4. The Marchenko–Pastur edge is $\lambda_+ = (1 + \sqrt{2000/5000})^2 = (1.632)^2 = 2.66$. Four eigenvalues exceed it (58.06, 40.08, 26.18, 14.06) and PC 5 (2.53) does not. Twenty column-wise permutations give a 95th percentile of the top shuffled eigenvalue of 2.68, again 4 PCs. All three methods agree because the programmes are strong. In real data they usually do not agree, because programmes of weak signal (a rare cell type, a subtle state) lie close to the noise edge. Rule: use the statistical bound as a lower limit and keep more PCs (30–50), because an extra PC adds a little noise while a missing PC removes a population.

**The random-matrix bound on a real matrix (executed).** The code z-scores the 2,000 HVGs, takes the eigenvalues of their correlation matrix from a singular-value decomposition and counts those above $\lambda_+ = (1 + \sqrt{p/n})^2$ (`pbmc_1k_v3`, Section 8.12).

```python
import numpy as np, scanpy as sc

# adata: log-normalised, with adata.var["highly_variable"] set (see Section 8.12)
Z = adata[:, adata.var["highly_variable"]].X.toarray()
Z = (Z - Z.mean(0)) / Z.std(0).clip(min=1e-8)          # each gene to mean 0, variance 1
n, p = Z.shape
eig = np.linalg.svd(Z, compute_uv=False) ** 2 / (n - 1)   # eigenvalues of the correlation matrix
edge = (1 + np.sqrt(p / n)) ** 2
print(f"n={n}, p={p}, edge={edge:.2f}, PCs above the edge: {(eig > edge).sum()}")
# n=1222, p=2000, edge=5.20, PCs above the edge: 58
```

Here $p > n$ ($p/n = 1.64$), the edge is 5.20 and 58 eigenvalues exceed it, more than the 50 PCs usually computed. The bound is therefore not a usable cut-off on this matrix: sparse counts violate the equal-variance, independent-noise assumption, and with only 1,222 cells every correlated program (cell type, library size, cell cycle) lifts eigenvalues over the edge. It is a lower limit in the sense of the rule above, not a number to adopt and Section 8.12 uses 30 PCs as a conventional starting value that should be checked against 20 and 40 on a real analysis.

## 8.5 The nearest-neighbour graph

Modern clustering and 2D maps do not work on coordinates directly but on a graph: each cell is a node connected to its $k$ nearest cells in PCA space (the **kNN graph**, $k$ usually 15–30). The graph is often made more robust by weighting edges by shared neighbours (**shared nearest neighbour**, SNN): two cells whose neighbour sets overlap strongly (high Jaccard index) are strongly connected. Why a graph? In many dimensions absolute distances are unreliable, but the ranking of nearest neighbours is more stable; and a sparse graph allows computation on millions of cells.

**Choices that change the graph.**

- **$k$.** Small $k$ (5–10) gives a fragmented graph that follows noise; large $k$ (50 or more) joins neighbouring populations and can swallow small clusters, because a cluster of fewer than $k$ cells cannot have all of its neighbours inside it. Scanpy's default is `n_neighbors=15`, Seurat's `FindNeighbors` default is `k.param=20`. A useful rule: $k$ should be smaller than the size of the smallest population that you want to see. Changing $k$ from 15 to 30 and checking whether the clusters persist is the cheapest stability test.
- **Which space.** The graph is built on PCs, so every decision of Sections 8.2–8.4 (normalisation, HVGs, number of PCs, batch correction) is inherited; the graph is rebuilt on the corrected embedding after integration (Section 9.4), not on the uncorrected one.
- **Edge weights.** Scanpy turns distances into fuzzy-set memberships as in UMAP (`connectivities`), and the same weights feed Leiden and UMAP. Seurat computes the **SNN** Jaccard weight $w_{ij} = |N_i \cap N_j| / |N_i \cup N_j|$ and removes edges with $w_{ij}$ below `prune.SNN` (default $1/15 \approx 0.067$).
- **Distance metric.** Euclidean on PCs is the default; cosine distance is sometimes preferred when depth still drives the PCs.

> [!NOTE] Worked example: an SNN weight
>
> Cells $i$ and $j$ each have a neighbour set of $k = 15$ cells. They share 4 neighbours: $w_{ij} = 4 / (15 + 15 - 4) = 4/26 = 0.154$. That is above the pruning level of 0.067, so the edge is kept. Two cells that share 9 neighbours have $w = 9 / (30 - 9) = 0.429$, nearly three times as strong. Two cells that share one neighbour have $w = 1/29 = 0.034$, and their edge is removed. Because the weight depends on the overlap of neighbourhoods and not on the distance itself, cells in a dense region and cells in a sparse region are treated alike, which is what makes the same resolution work across types of different density.

## 8.6 Graph clustering

The task is to split the nodes into communities whose internal edges are denser than chance. The standard measure is **modularity**:

$$
Q = \frac{1}{2m} \sum_{i,j} \left[ A_{ij} - \gamma \frac{k_i k_j}{2m} \right] \delta(c_i, c_j) = \sum_c \left[ \frac{L_c}{m} - \gamma \left( \frac{d_c}{2m} \right)^2 \right], \tag{5}
$$

where $A_{ij}$ is the edge weight, $k_i$ the degree of node $i$, $m$ the total number of edges, $L_c$ the number of edges inside community $c$, $d_c$ the total degree of the nodes in $c$, and $\gamma$ the **resolution** parameter. The first term is the fraction of edges inside communities; the second is the fraction expected if edges were wired at random according to the degrees.

> [!NOTE] Worked example: the modularity of two triangles
>
> A graph consists of two triangles (nodes 1-2-3 and 4-5-6) joined by the edge 3–4. The total number of edges is $m = 7$. Consider splitting it into two communities, one per triangle. Each community has $L_c = 3$ internal edges and total degree $d_c = 2 + 2 + 3 = 7$. With $\gamma = 1$:
>
> $$Q = 2 \times \left[ \frac{3}{7} - \left( \frac{7}{14} \right)^2 \right] = 2 \times (0.429 - 0.250) = 0.357.$$
>
> Putting all six nodes in one community gives $Q = 7/7 - 1 = 0$. The split into two triangles is better, as intuition says.

Increasing $\gamma$ penalises large communities more and gives more, smaller clusters; decreasing it gives fewer, larger clusters. The **Louvain** algorithm optimises $Q$ by moving nodes to neighbouring communities and then merging communities into super-nodes; **Leiden** ([Traag et al. 2019](https://doi.org/10.1038/s41598-019-41695-z)) adds a refinement step that guarantees every community is connected, fixing a known flaw of Louvain, and is the current default.

> [!WARNING] Caution: there is no "correct" number of clusters
>
> Resolution is a dial, not a parameter estimated from the data. The same dataset can be valid at 8 clusters (major lineages) or 40 (subtypes and states). Three checks are worth doing: are clusters stable when the seed, $k$ and the number of PCs change; does each cluster have clear marker genes; and is any cluster just one donor or one batch? A cluster without markers that appears at only one resolution is a sign of over-splitting.

**Choosing the resolution and checking stability.**

- **Sweep and look at the tree.** Run Leiden at several resolutions (for example 0.2, 0.4, 0.8, 1.2, 2.0) and draw a **clustering tree** that links each cluster to its parents and children at the next resolution ([Zappia & Oshlack 2018](https://doi.org/10.1093/gigascience/giy083), `clustree`). A stable population keeps its identity as the resolution grows; a population that keeps swapping cells between branches reflects noise.
- **Bootstrap.** Resample the cells with replacement, recluster, and measure for each original cluster how well it is recovered (for example the maximum Jaccard index with a bootstrap cluster, or the co-assignment frequency of its pairs of cells; `scran::bootstrapCluster`). Clusters with a recovery below about 0.6–0.75 are fragile. Rerunning with several random seeds of Leiden does the same for the algorithm's own randomness.
- **Silhouette.** For a cell, let $a$ be the mean distance to the other cells of its cluster and $b$ the mean distance to the cells of the nearest other cluster: $s = (b - a)/\max(a, b)$, between $-1$ and 1. A cluster with a mean silhouette near 0 is not separated from its neighbour. Silhouette computed on PCs is only a hint, because it favours compact, round clusters and takes no account of biology.
- **Marker support.** For each pair of adjacent clusters, test for differential expression and merge the pair if no gene reaches a meaningful effect size (for example an AUC above 0.6 or a log fold-change above a stated value) with a good expression fraction. The p-values from this test are over-optimistic because the clusters were chosen by the same data; a test that accounts for the clustering ([Zhang et al. 2019](https://doi.org/10.1016/j.cels.2019.07.012)) or a procedure that tests whether a split is more than noise from the start ([Grabski et al. 2023](https://doi.org/10.1038/s41592-023-01933-9)) is the statistically sound alternative.

> [!NOTE] Worked example: a silhouette value and the effect of $\gamma$
>
> A cell has a mean distance of $a = 1.0$ to its own cluster and $b = 3.0$ to the nearest other cluster: $s = (3.0 - 1.0)/3.0 = 0.667$, a well-assigned cell. A cell with $a = 2.5$ and $b = 2.0$ has $s = (2.0 - 2.5)/2.5 = -0.2$ and is closer to the other cluster than to its own.
>
> For the two-triangle graph of the previous example, compare the split into two triangles and a single community at resolution $\gamma$. The split has $Q = 2\,[3/7 - \gamma/4]$ and the single community has $Q = 1 - \gamma$. The split wins when $6/7 - \gamma/2 > 1 - \gamma$, i.e. when $\gamma > 2/7 \approx 0.29$. At $\gamma = 0.2$ the triangles are merged ($Q = 0.80$ against 0.76); at $\gamma = 1$ they are separate ($0.357$ against 0). The threshold at which two groups of cells split is a property of the graph, which is why a clustering tree shows each split at its own resolution.

**Choosing the resolution with a stability check (executed).** More resolution always gives more clusters, so the count is not a measure of quality. One cheap check is whether the partition survives a change of random seed: run Leiden three times at each resolution and compare the labels with the adjusted Rand index (ARI; 1 means identical partitions).

```python
from sklearn.metrics import adjusted_rand_score as ari

# adata: PCA done; the graph below uses 30 PCs and 15 neighbours
sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30, random_state=0)
for res in [0.2, 0.5, 1.0, 1.5]:
    labs = []
    for seed in range(3):
        sc.tl.leiden(adata, resolution=res, flavor="igraph", n_iterations=2,
                     directed=False, random_state=seed, key_added="tmp")
        labs.append(adata.obs["tmp"].copy())
    print(res, labs[0].nunique(), "clusters; ARI vs seed 1, 2:",
          round(ari(labs[0], labs[1]), 2), round(ari(labs[0], labs[2]), 2))
```

On `pbmc_1k_v3` the output was: resolution 0.2 gives 8 clusters (ARI 0.88 and 0.95), 0.5 gives 12 (0.92, 0.76), 1.0 gives 15 (0.89, 0.86) and 1.5 gives 17 (0.93, 0.80). No resolution is perfectly stable (ARI below 0.9 at every setting for at least one seed pair), because Leiden is stochastic and 1,222 cells give a graph with many borderline nodes. Choose the resolution at which the clusters can be named by marker genes, report the seed, and treat a split that appears at 1.5 but has no marker support as noise (Exercise 8.3 applies the same logic).

## 8.7 2D maps: t-SNE and UMAP

To look at the data, cells must be placed in the plane so that neighbours in PCA space remain neighbours in the picture.

**t-SNE** turns distances in the original space into probabilities "$j$ is a neighbour of $i$" using a Gaussian kernel with a per-point width (controlled by the **perplexity**, roughly the effective number of neighbours, usually about 30), does the same in the plane with a heavy-tailed Student-$t$ kernel, and moves the points to minimise the Kullback–Leibler divergence between the two sets of probabilities, $\mathrm{KL}(P \,\|\, Q) = \sum_{i \ne j} p_{ij} \log \frac{p_{ij}}{q_{ij}}$. This objective heavily penalises placing two nearby points far apart, but barely penalises placing two distant points close together, so local structure is preserved while distances between clusters carry no meaning.

**UMAP** builds a weighted neighbour graph in the original space and finds the 2D layout whose corresponding graph is most similar under cross-entropy. Its two main parameters are `n_neighbors` (small values emphasise local structure, large values keep more global structure) and `min_dist` (how tightly clusters pack in the picture). UMAP is faster and usually preserves global layout slightly better than t-SNE ([Becht et al. 2019](https://doi.org/10.1038/nbt.4314)), which made it the default.

> [!WARNING] Caution: UMAP is an illustration, not data
>
> Chari and Pachter measured the distortion of 2D maps and showed that distances between points and the sizes and densities of clusters on UMAP and t-SNE are heavily distorted relative to the original space ([Chari & Pachter 2023](https://doi.org/10.1371/journal.pcbi.1011288)). Safe rules: do not read the distance between two clusters on a UMAP as biological similarity; do not cluster on UMAP coordinates; do not infer a "trajectory" because two clusters are joined by a band of points in the picture; and check every conclusion with a quantity computed in PCA space or on the expression matrix.

**What exactly is distorted.**

- *Distances between clusters*: t-SNE and UMAP preserve the neighbours of each point, not the distances between neighbourhoods; two clusters that are far apart in the picture may be close in PCA space and the reverse.
- *Cluster size and density*: both methods rescale local density (the per-point kernel width of t-SNE; the local connectivity of UMAP), so a tight, rare population can occupy as much area as a large, diffuse one. Apparent size says nothing about the number of cells or about transcriptional variability.
- *Shapes and bridges*: a continuous band between clusters can be real transitional states, but also a few doublets, ambient RNA or an artefact of `n_neighbors`; test it on the expression matrix. Conversely, a gap in the picture can be artificial where the data are continuous.
- *Parameters and initialisation*: perplexity, `n_neighbors`, `min_dist`, the random seed and the initialisation all change the picture; with a random initialisation t-SNE places clusters arbitrarily relative to each other, whereas PCA-based initialisation preserves more global structure ([Kobak & Berens 2019](https://doi.org/10.1038/s41467-019-13056-x)).
- *Overplotting*: with a million points the last cell type plotted hides the others; plot in random order or by density.

**Quantifying a map.** Measure how many of a cell's $k$ nearest neighbours in PCA space remain among its $k$ nearest neighbours in the 2D map. If a cell has 15 neighbours in each space and 9 are shared, the overlap is $9/15 = 0.60$ (Jaccard index $9/21 = 0.43$). The mean overlap over all cells describes how faithful the local structure of the picture is; values far below 1 mean that the map should be regarded as a decoration. Report $k$, the PCs, the seed and the parameters of the map next to any figure, and use the UMAP only to show results obtained elsewhere.

```python
import scanpy as sc

adata.layers["counts"] = adata.X.copy()            # keep raw counts for DE later
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=2000, flavor="seurat_v3",
                            layer="counts", batch_key="sample")
sc.pp.pca(adata, n_comps=50, mask_var="highly_variable")
sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30)   # kNN graph in PCA space
sc.tl.leiden(adata, resolution=1.0, flavor="igraph", n_iterations=2)
sc.tl.umap(adata)                                  # for looking only
sc.pl.umap(adata, color=["leiden", "sample", "total_counts", "pct_counts_mt"])
```

For millions of cells, the options are on-disk computation (BPCells in Seurat v5), representative subsampling ("sketching") or GPU computation (rapids-singlecell).

## 8.8 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Poisson | Counts are pure sampling of a fixed rate, variance equals mean | Baseline noise; ambient and background estimates | Many | Too narrow for real genes, which are over-dispersed |
| Negative binomial (Gamma–Poisson) | Rate varies across cells according to a Gamma distribution; one dispersion $\theta$ per gene | Counts of UMI data; differential expression; normalisation by Pearson residuals | sctransform, DESeq2/edgeR (pseudobulk), glmGamPoi | Dispersion is hard to estimate for lowly expressed genes; a single mean per gene ignores cell states |
| Zero-inflated NB | An extra process produces excess zeros | Read-count (non-UMI) data and some full-length protocols | scVI (ZINB option), ZINB-WaVE | For UMI data the extra zero component is generally not needed ([Svensson 2020](https://doi.org/10.1038/s41587-019-0379-5)) |
| Log-normalisation plus Gaussian methods | After $\log(x/s + 1)$ the data are approximately homoscedastic | PCA, kNN graphs, clustering | scanpy, Seurat | Variance still depends on the mean for lowly expressed genes; the pseudocount is arbitrary |
| Pearson residuals | NB null with $\mu_{ig} = n_i p_g$ and a shared $\theta$ | Normalisation, HVG selection, PCA | sctransform, scanpy (`experimental`) | Genes with real depth-dependent expression lose information |
| PCA and GLM-PCA | Low-rank structure plus Gaussian (PCA) or multinomial/NB (GLM-PCA) noise | Dimensionality reduction | scanpy, scry | PCA assumes linear structure; GLM-PCA is slower ([Townes et al. 2019](https://doi.org/10.1186/s13059-019-1861-6)) |
| VAE with NB likelihood | Counts come from a low-dimensional latent state through a neural decoder | Joint batch correction, imputation-free embedding, differential expression | scVI ([Lopez et al. 2018](https://doi.org/10.1038/s41592-018-0229-2)) | Needs training, tuning and care with batch labels; latent space is not directly interpretable |
| kNN or SNN graph plus modularity | Cell types are communities of a neighbour graph | Clustering | Leiden/Louvain in scanpy, Seurat | Resolution is not estimated; community sizes depend on $\gamma$ and $k$ |
| Neighbour-embedding (t-SNE, UMAP) | Local neighbourhoods can be preserved in 2D | Visualisation only | openTSNE, umap-learn | Global distances, sizes and densities are distorted ([Chari & Pachter 2023](https://doi.org/10.1371/journal.pcbi.1011288)) |

Choice of model. For routine analysis of UMI data, use log-normalisation, 2,000–3,000 HVGs, 30–50 PCs, a kNN graph and Leiden; switch to Pearson residuals when depth drives PC1 or when rare populations matter, and to a count-based generative model (scVI) when batches must be integrated jointly with a count likelihood. Zero-inflation is not needed for droplet UMI data. Use the Gaussian methods for exploration and the NB-family models whenever a statistical test of counts is made (Section 9).

## 8.9 Research directions and applications

### 8.9.1 Research directions

- **Valid inference after clustering.** Testing for marker genes between clusters defined by the same data is circular; methods that condition on the clustering ([Zhang et al. 2019](https://doi.org/10.1016/j.cels.2019.07.012)) or test whether a split is more than noise ([Grabski et al. 2023](https://doi.org/10.1038/s41592-023-01933-9)) are an active area and are not yet default in the common pipelines.
- **Count-based dimension reduction.** GLM-PCA, deviance-based selection and Pearson-residual PCA treat counts with an appropriate noise model; whether they beat plain log-normalisation depends on the data and the task ([Ahlmann-Eltze & Huber 2023](https://doi.org/10.1038/s41592-023-01814-1)), so benchmarks on new platforms and on low-depth data are still needed.
- **Honest visualisation.** Evaluation of embeddings with neighbour-preservation and distance-correlation measures, and tools that display the uncertainty of an embedding, respond to the distortions documented by [Chari & Pachter 2023](https://doi.org/10.1371/journal.pcbi.1011288).
- **Scaling.** Atlas-scale analysis (millions of cells) depends on on-disk matrices, GPU PCA and kNN, and subsampling that preserves rare populations; the effect of subsampling on rare-cluster recovery and on resolution is rarely reported.

### 8.9.2 Applications

- **Reference atlases of immune cells.** The Asian Immune Diversity Atlas profiled circulating immune cells from 619 donors of 7 population groups in 5 Asian countries, and found that sub-continental diversity, age and sex affected cell populations and gene expression, with genetic variants affecting expression that were under-represented in non-Asian populations ([Kock et al. 2025](https://doi.org/10.1016/j.cell.2025.02.017)). Clustering, annotation and population-aware integration in such a resource follow the workflow of this chapter, and are a template for a Southeast Asian cohort.
- **Clinical profiling.** Stable, marker-supported clusters define cell types whose proportions are compared across disease or treatment; a cluster without marker support or from a single donor should not be reported as a population.
- **Cohort-scale biology.** Because the donor is the unit of replication, the donor-level composition of each cluster, rather than the number of cells, is what enters association tests with genotypes or clinical variables (Section 9).

## 8.10 Exercises

<details>
<summary><strong>Exercise 8.1</strong> A matrix has <i>n</i> = 8,000 cells and <i>p</i> = 2,000 standardised HVGs. What is the Marchenko–Pastur upper edge? The first six covariance eigenvalues are 31.2, 12.5, 4.1, 2.4, 2.1 and 1.9. How many PCs would you keep, and which caveat applies?</summary>

$\lambda_+ = (1 + \sqrt{2000/8000})^2 = (1 + 0.5)^2 = 2.25$. Eigenvalues above 2.25: 31.2, 12.5, 4.1 and 2.4, so four PCs. The fourth (2.4) is only slightly above the edge, so it is marginal; PCs 5 and 6 are inside the noise band. The caveat is that the bound assumes independent noise with equal variance across genes; with real data the noise edge is blurred, so keep a few more PCs than the bound gives (for example 30) because the cost of an extra PC is small.

</details>

<details>
<summary><strong>Exercise 8.2</strong> Two cells have kNN sets of <i>k</i> = 20 cells each. They share 8 neighbours. Compute their SNN weight. If the pruning level is 1/15, is the edge kept? What is the weight if the sets share 2?</summary>

$w = 8/(20 + 20 - 8) = 8/32 = 0.25$, above $1/15 = 0.067$, so the edge is kept. For 2 shared neighbours, $w = 2/(40 - 2) = 2/38 = 0.053$, below the pruning level, so the edge is removed.

</details>

<details>
<summary><strong>Exercise 8.3</strong> A Leiden sweep gives 6 clusters at resolution 0.4, 11 at 0.8 and 19 at 1.5. Cluster 9 at resolution 0.8 splits into clusters 14 and 15 at 1.5, which have no marker gene with an AUC above 0.55, and 14 contains 95% cells from one donor. What do you conclude, and what two checks would you add before choosing a resolution?</summary>

Resolution 1.5 over-splits cluster 9: the two daughters have no marker support, and one is dominated by a donor, which suggests a donor or batch effect rather than a cell type. Resolution 0.8 is a better working choice for this branch. Checks: (i) a bootstrap or seed-resampling recovery of clusters 14 and 15 and of their parent; (ii) a donor-composition table for every cluster at the chosen resolution, with differential expression between the two daughters tested by a method that accounts for the clustering. A silhouette near 0 for 14 and 15 would confirm that they are not separated.

</details>

## 8.11 Public datasets for practising this chapter

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| 1k PBMCs, 3' v3 | 10x name `pbmc_1k_v3` | 1,222 cells (filtered), 33,538 features | filtered matrix 5.4 MB | A complete run in minutes on a laptop; all code of this chapter |
| 10k PBMCs, 3' v3 | 10x name `pbmc_10k_v3` | 11,769 cells (filtered), 33,538 features | filtered matrix 37 MB | HVG, PCA and clustering where 1,000 cells are too few to see the effect of the choices; needs several GB of memory for the dense steps |
| Xenium Human Ovary, tiny | 10x name `Xenium_V1_Human_Ovary_tiny` | 632 cells, 403 panel genes with coordinates | 27 MB | The same chain on imaging data (Section 5.14) |

Files for the PBMC sets are on `cf.10xgenomics.com/samples/cell-exp/3.0.0/<name>/` as `<name>_filtered_feature_bc_matrix.h5`; sizes were read from the server (December 2026).

## 8.12 Try it on real data

**Dataset.** `pbmc_1k_v3` (Section 7.9): filtered matrix of 1,222 PBMCs by 33,538 features, a 5.4 MB file. The same code applies to `pbmc_10k_v3`; the 10k run was killed by the memory limit of the shared 8 GB machine used here, so only the 1k run was executed.

```bash
wget https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_1k_v3/pbmc_1k_v3_filtered_feature_bc_matrix.h5
pip install scanpy python-igraph        # scanpy 1.13, Python 3.13 assumed
```

```python
import scanpy as sc

adata = sc.read_10x_h5("pbmc_1k_v3_filtered_feature_bc_matrix.h5")
adata.var_names_make_unique()
sc.pp.filter_genes(adata, min_cells=3)
adata.layers["counts"] = adata.X.copy()                      # raw counts kept for DE
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=2000, flavor="seurat")
sc.pp.pca(adata, n_comps=50, mask_var="highly_variable", random_state=0)
sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30, random_state=0)
sc.tl.leiden(adata, resolution=0.5, flavor="igraph", n_iterations=2, directed=False, random_state=0)
sc.tl.umap(adata, random_state=0)
sc.tl.rank_genes_groups(adata, "leiden", method="wilcoxon")
print(sc.get.rank_genes_groups_df(adata, group="0").head(3)[["names", "scores"]])
sc.pl.umap(adata, color=["leiden", "CD3E", "MS4A1", "LYZ"])
```

**Runtime.** About 35 s of CPU time on this 1k matrix; wall time was 3.5 min on 2 heavily shared cores. If Numba reports "number of threads must be between 1 and 2" on a machine with fewer cores than it expects, set `sc.settings.n_jobs = 1`.

**What you should see.** `adata.shape` is (1222, 33538) before `filter_genes`, 2,000 HVGs, a first PC that explains 21.7% of the variance of the HVG matrix (ratios of PC1 to PC5: 0.2165, 0.0838, 0.0404, 0.0375, 0.0179), and 12 Leiden clusters at resolution 0.5, the largest two with 353 and 308 cells. The top genes of cluster 0 are *S100A9*, *S100A8* and *VCAN* (Wilcoxon scores 26.3, 26.2, 25.9), the signature of CD14 monocytes; check on the UMAP that *LYZ* marks that cluster and *CD3E* does not (this plot was not rendered here). Cluster numbers and sizes can differ with the Scanpy and igraph versions. The three blocks of Sections 8.3, 8.4 and 8.6 give the HVG overlap (1,137), the Marchenko–Pastur count (58) and the seed-stability table for this same matrix.
