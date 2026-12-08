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

## 8.5 The nearest-neighbour graph

Modern clustering and 2D maps do not work on coordinates directly but on a graph: each cell is a node connected to its $k$ nearest cells in PCA space (the **kNN graph**, $k$ usually 15–30). The graph is often made more robust by weighting edges by shared neighbours (**shared nearest neighbour**, SNN): two cells whose neighbour sets overlap strongly (high Jaccard index) are strongly connected. Why a graph? In many dimensions absolute distances are unreliable, but the ranking of nearest neighbours is more stable; and a sparse graph allows computation on millions of cells.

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

## 8.7 2D maps: t-SNE and UMAP

To look at the data, cells must be placed in the plane so that neighbours in PCA space remain neighbours in the picture.

**t-SNE** turns distances in the original space into probabilities "$j$ is a neighbour of $i$" using a Gaussian kernel with a per-point width (controlled by the **perplexity**, roughly the effective number of neighbours, usually about 30), does the same in the plane with a heavy-tailed Student-$t$ kernel, and moves the points to minimise the Kullback–Leibler divergence between the two sets of probabilities, $\mathrm{KL}(P \,\|\, Q) = \sum_{i \ne j} p_{ij} \log \frac{p_{ij}}{q_{ij}}$. This objective heavily penalises placing two nearby points far apart, but barely penalises placing two distant points close together, so local structure is preserved while distances between clusters carry no meaning.

**UMAP** builds a weighted neighbour graph in the original space and finds the 2D layout whose corresponding graph is most similar under cross-entropy. Its two main parameters are `n_neighbors` (small values emphasise local structure, large values keep more global structure) and `min_dist` (how tightly clusters pack in the picture). UMAP is faster and usually preserves global layout slightly better than t-SNE ([Becht et al. 2019](https://doi.org/10.1038/nbt.4314)), which made it the default.

> [!WARNING] Caution: UMAP is an illustration, not data
>
> Chari and Pachter measured the distortion of 2D maps and showed that distances between points and the sizes and densities of clusters on UMAP and t-SNE are heavily distorted relative to the original space ([Chari & Pachter 2023](https://doi.org/10.1371/journal.pcbi.1011288)). Safe rules: do not read the distance between two clusters on a UMAP as biological similarity; do not cluster on UMAP coordinates; do not infer a "trajectory" because two clusters are joined by a band of points in the picture; and check every conclusion with a quantity computed in PCA space or on the expression matrix.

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
