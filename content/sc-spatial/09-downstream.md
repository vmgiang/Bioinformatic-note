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

> [!TIP] Bridge from statistical genetics: the same mistake under another name
>
> Pseudoreplication is a sibling of ignoring relatedness in GWAS: treating correlated observations as independent underestimates the variance of estimates and inflates test statistics. The two remedies are also parallel: aggregate to the independent unit (pseudobulk, like family-level analysis) or model the correlation with a random effect (a mixed model, like an LMM with a kinship matrix). And as in GWAS, after testing thousands of genes across many cell types, correct for multiple testing across all of them.

## 9.2 Differential abundance

Question: does the proportion of a cell type change between two groups? The trap is that the data are **compositional**: proportions sum to 1, so when one type increases, the others must decrease in proportion.

> [!NOTE] Worked example: a proportional decrease without a numerical decrease
>
> A control sample has 500 type A cells and 500 type B cells (50% : 50%). In the disease sample, type A proliferates to 1,500 while type B stays at 500 (75% : 25%). The proportion of B "halves" although its absolute number is unchanged. scRNA-seq measures only proportions, because the number of cells captured per sample is set by the experiment.

**scCODA** ([Büttner et al. 2021](https://doi.org/10.1038/s41467-021-27150-6)) models this structure directly with a Bayesian Dirichlet-multinomial model and requires a reference cell type assumed to be unchanged. **Milo** ([Dann et al. 2022](https://doi.org/10.1038/s41587-021-01033-z)) avoids dependence on cluster boundaries: it defines overlapping neighbourhoods on the kNN graph, counts the cells of each sample in each neighbourhood, and tests with an NB model in which the donor is the replicate. Both need enough donors per group; with three donors per group only very large changes are detectable.

## 9.3 Annotation: naming clusters

Three approaches, usually combined:

- **Manually by markers.** Compare each cluster's markers with known biology (*CD3E* for T cells, *MS4A1* for B cells, *COL1A1* for fibroblasts). Slow, but the final check.
- **Reference-based.** Transfer labels from an annotated atlas to the new data. **SingleR** ([Aran et al. 2019](https://doi.org/10.1038/s41590-018-0276-y)) correlates each cell's profile with reference profiles; **Azimuth** and Seurat label transfer find "anchors" between datasets; **CellTypist** ([Domínguez Conde et al. 2022](https://doi.org/10.1126/science.abl5197)) uses pretrained logistic regression models; **scANVI** does this within a deep generative model (Section [9.5]({{< relref "/sc-spatial/09-downstream.md#95-deep-generative-models-scvi-and-its-family" >}})). The result is only as good as the reference: a cell type missing from the reference is forced into the nearest type.
- **With a language model.** Give a cluster's marker list to an LLM and ask for the cell type; Hou and Ji reported high agreement with manual annotation across many tissues ([Hou & Ji 2024](https://doi.org/10.1038/s41592-024-02235-4)). Use it as a quick suggestion and always check against markers.

Annotate hierarchically (major lineages first, subtypes second), use Cell Ontology names where possible, and accept an "unresolved" label rather than forcing a name.

## 9.4 Integration and batch correction

When several samples are combined, cells often separate by sample or batch instead of by cell type. Integration finds a shared representation in which cells of the same type from different batches lie together. Classical methods:

- **Mutual nearest neighbours (MNN)** ([Haghverdi et al. 2018](https://doi.org/10.1038/nbt.4091)): find pairs of cells in two batches that are each other's nearest neighbours, treat each pair as the same biological state, and use their differences as correction vectors.
- **Seurat anchors** (CCA or RPCA) ([Stuart et al. 2019](https://doi.org/10.1016/j.cell.2019.05.031)): extend the MNN idea in a shared space and score the reliability of each anchor.
- **Harmony** ([Korsunsky et al. 2019](https://doi.org/10.1038/s41592-019-0619-0)): works entirely in PCA space and iterates two steps. Step one soft-clusters the cells (each cell belongs to several clusters with weights), with a penalty that makes each cluster contain cells from every batch. Step two, within each cluster, estimates each batch's offset from the cluster centre and subtracts it from the cells' coordinates in proportion to their membership weights. The steps repeat until convergence. It is fast, has few parameters, and is a sensible default.
- **LIGER** (non-negative matrix factorisation with shared and dataset-specific factors), **Scanorama**, and **BBKNN** (which corrects only the kNN graph).

Evaluating integration requires two opposing groups of metrics: batch mixing and conservation of biology. The scIB benchmark used both ([Luecken et al. 2022](https://doi.org/10.1038/s41592-021-01336-8)): the first group includes kBET, iLISI and graph connectivity; the second includes ARI/NMI against cell-type labels, cLISI and trajectory conservation. Its conclusion was that no method wins everywhere: scANVI, Scanorama and scVI did well on complex tasks with many batches, Harmony on simpler ones.

> [!NOTE] Worked example: LISI measures batch mixing
>
> The LISI (local inverse Simpson's index) of a cell is $1 / \sum_b p_b^2$, where $p_b$ is the fraction of its neighbours from batch $b$. With two batches: if the neighbours split 50–50, $\mathrm{LISI} = 1 / (0.25 + 0.25) = 2$, perfect mixing. If 90–10, $\mathrm{LISI} = 1 / (0.81 + 0.01) = 1.22$. If all neighbours share one batch, $\mathrm{LISI} = 1$. Computed over batches it is called iLISI (higher is better); computed over cell-type labels it is cLISI (close to 1 is better).

> [!WARNING] Caution: over-correction, and using corrected values for the wrong purpose
>
> A method can achieve perfect batch mixing by erasing real biological differences, especially when batch partly coincides with condition or when a cell type exists in only one batch. Always check that known cell types remain separate after integration. And the corrected representation is for clustering and visualisation; differential expression must go back to raw counts with batch as a covariate in the model, never be tested on corrected values.

## 9.5 Deep generative models: scVI and its family

The classical pipeline makes separate choices for normalisation, batch correction and dimensionality reduction. **scVI** ([Lopez et al. 2018](https://doi.org/10.1038/s41592-018-0229-2)) replaces them with one probabilistic model, a variational autoencoder (VAE) ([Kingma & Welling 2013](https://doi.org/10.48550/arXiv.1312.6114)) whose likelihood is the negative binomial of Section [8.1]({{< relref "/sc-spatial/08-count-statistics.md#81-where-a-count-comes-from" >}}) (Fig. 21).

{{< figure src="images/sc-spatial/scvi.png" caption="**Fig. 21 | The scVI model.** The encoder maps the count vector *x*<sub>*n*</sub> of cell *n* and its batch *s*<sub>*n*</sub> to a distribution over a low-dimensional latent vector *z* (10–30 dimensions). The decoder maps *z* and the batch to expression fractions ρ<sub>*n*</sub>, so *z* need not encode batch; counts are modelled as negative binomial (optionally zero-inflated) with mean ℓ<sub>*n*</sub>·ρ<sub>*ng*</sub>, where ℓ<sub>*n*</sub> is library size. Training maximises the evidence lower bound (ELBO). After training, *z* is used for integration, clustering and UMAP, and ρ for batch-corrected expression and differential expression. Schematic." >}}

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

## 9.7 Regulatory networks, cell–cell communication and copy number

**Gene regulatory networks.** **SCENIC** ([Aibar et al. 2017](https://doi.org/10.1038/nmeth.4463)) works in three steps: find genes co-expressed with each transcription factor; keep those with the factor's binding motif in their regulatory region (a **regulon**); and score each regulon's activity in each cell. The motif filter is what distinguishes it from a plain correlation analysis.

**Cell–cell communication.** Given a database of ligand–receptor pairs, these tools ask whether cluster A expresses a ligand and cluster B its receptor more than expected by chance. **CellPhoneDB** ([Efremova et al. 2020](https://doi.org/10.1038/s41596-020-0292-x)) uses a permutation test on cluster labels; **CellChat** ([Jin et al. 2021](https://doi.org/10.1038/s41467-021-21246-9)) models the interaction by mass action and aggregates by pathway; **NicheNet** ([Browaeys et al. 2020](https://doi.org/10.1038/s41592-019-0667-5)) goes a step further and asks which ligands best explain the target genes changing in the receiving cells; **LIANA** ([Dimitrov et al. 2022](https://doi.org/10.1038/s41467-022-30755-0)) runs several methods and takes a consensus. Three shared limitations: mRNA is not protein; expression of a ligand and its receptor does not prove signalling; and scRNA-seq does not know whether the two cells are near each other. The last limitation is why spatially constrained methods exist (Section [10.8]({{< relref "/sc-spatial/10-spatial-analysis.md#108-spatially-constrained-communication-and-comparisons-between-conditions" >}})).

**Copy number from expression.** In tumours, malignant cells often carry large chromosomal gains or losses. **inferCNV** and **CopyKAT** compute moving averages of expression along chromosomes relative to normal reference cells: a long stretch of uniformly lower expression suggests a deletion. This is the usual way to separate malignant cells from normal epithelium.

> [!TIP] Bridge from statistical genetics: Numbat calls copy number with haplotypes
>
> **Numbat** ([Gao et al. 2023](https://doi.org/10.1038/s41587-022-01468-y)) adds allelic signal to copy-number calling: if a chromosome segment loses one copy, the heterozygous SNPs in that segment become strongly imbalanced towards one haplotype. Because each cell has only a few reads per SNP, Numbat phases SNPs with a population reference panel and sums the signal along haplotypes. Phasing and imputation skills apply directly here.
