---
title: "1. Why measure single cells, and why keep their location"
linkTitle: "1. Why single cells and space"
weight: 1
math: true
next: /sc-spatial/02-single-cell-technology
---

## 1.1 Three ways to look at the same tissue

A piece of tissue is a mixture of many cell types, each in many states, arranged in a specific spatial architecture. Three technologies see this mixture differently (Fig. 1).

> [!IMPORTANT] Fix the statistical unit before anything else
>
> A single-cell dataset has three nested levels: **cells** within **samples** (one library or one tissue section) within **donors** (people, animals, patients), and conditions are assigned to donors. When the question is about a condition (disease versus control, treated versus untreated), the independent unit is the donor, not the cell. The number of cells controls how well each donor is *measured*; the number of donors controls how well the *population* is sampled. Section 1.2 gives a worked example of what goes wrong when the two are confused, and Section 1.5 lists the models that respect the hierarchy. The same logic applies to spatial data, where the unit is the tissue section or donor, not the spot or the cell.

{{< figure src="images/sc-spatial/bulk-sc-spatial.jpg" caption="**Fig. 1 | What bulk, single-cell and spatial transcriptomics keep and lose.** **a**, Bulk RNA-seq homogenises a tissue of epithelial, immune and fibroblast cells and reports one averaged profile, losing both cell identity and location. **b**, Single-cell RNA-seq gives one profile per cell, which can be clustered, but loses location. **c**, Spatial transcriptomics measures expression on a tissue section and keeps expression and location together." >}}

**Bulk RNA-seq** measures one averaged profile per sample. If a sample contains $K$ cell types in proportions $\pi_k$, and cell type $k$ expresses gene $g$ at mean level $\mu_{kg}$, the bulk measurement of gene $g$ is

$$
\bar{x}_g = \sum_{k=1}^{K} \pi_k\, \mu_{kg}, \qquad \sum_k \pi_k = 1. \tag{1}
$$

For each gene, the right-hand side of equation (1) holds $K$ unknown proportions and $K$ unknown expression levels; the left-hand side is a single measured number. A change in $\bar{x}_g$ between two conditions can come from a change in expression ($\mu_{kg}$) or from a change in composition ($\pi_k$), and bulk data alone cannot tell them apart.

**Single-cell RNA-seq (scRNA-seq)** breaks the tissue into individual cells and measures each one, so both $\pi_k$ and $\mu_{kg}$ become observable. The price is that the tissue is dissociated: we know which cells exist but not where they were.

**Spatial transcriptomics** measures expression in a tissue section without dissociating it, so each measurement keeps its coordinates. Depending on the platform, the unit of measurement is a spot containing several cells, a square smaller than a cell, or a single RNA molecule.

> [!NOTE] Worked example: bulk changes although no cell changes
>
> A tissue contains cell types A and B. Gene $g$ is expressed at 10 counts per cell in type A and 1 in type B, identically in healthy and diseased tissue. Healthy tissue is 20% A; diseased tissue is 60% A. From equation (1):
>
> $$\bar{x}^{\text{healthy}} = 0.2 \times 10 + 0.8 \times 1 = 2.8, \qquad \bar{x}^{\text{disease}} = 0.6 \times 10 + 0.4 \times 1 = 6.4 .$$
>
> Bulk RNA-seq reports gene $g$ as up 2.3-fold in disease, a textbook "differentially expressed gene", although no cell changed its expression (Fig. 2). Single-cell data separate the two explanations: $\mu_{kg}$ is unchanged and $\pi_A$ tripled. This is the reason composition-aware analysis (deconvolution, differential abundance) appears throughout this chapter.

{{< figure src="images/sc-spatial/composition.png" caption="**Fig. 2 | A change in composition alone can change bulk expression.** **a**, Mean expression per cell type is identical in control (grey) and disease (red). **b**, The fraction of cell type A triples, from 20% to 60%. **c**, The bulk average rises 2.3-fold, from 2.8 to 6.4. Values computed from equation (1) with the numbers of the worked example." >}}

## 1.2 What a single-cell dataset looks like

After processing, an scRNA-seq experiment becomes a count matrix $X$ of $n$ cells by $G$ genes, where $x_{ig}$ is the number of distinct mRNA molecules of gene $g$ detected in cell $i$. Three properties shape every method that follows.

- **It is wide.** $n$ ranges from thousands to millions of cells; $G$ is about 20,000 to 30,000 genes.
- **It is very sparse.** With droplet methods, often more than 90% of entries are zero. A typical cell yields a few thousand detected molecules out of the hundreds of thousands of mRNA molecules it contains, so a gene with a modest expression level is often simply not sampled (Section [8]({{< relref "/sc-spatial/08-count-statistics.md" >}})).
- **Its replicate is hierarchical.** Cells are nested within samples, samples within donors, and donors within conditions. Ten thousand cells from one patient are still one patient.

Two terms need to be kept apart from the start. A **cell type** is a relatively stable identity linked to developmental origin (hepatocyte, T cell, fibroblast). A **cell state** is a condition that can change within one type: cycling, activated, stressed, hypoxic. The same cluster in a dataset can be a type or a state, and much of the interpretive work is deciding which.

> [!NOTE] Worked example: how many "independent" cells are 10,000 cells?
>
> Take two groups of $k = 5$ donors, with $m = 2{,}000$ cells per donor, and one gene whose true mean is identical in both groups. Cells from the same donor share that donor's baseline, so their expression is correlated. Let the within-donor correlation be $\rho = 0.05$ (the intra-class correlation: the share of total variance that lies between donors). This is a modest value; many genes in real data have more.
>
> **Step 1, design effect.** Correlated observations carry less information than independent ones by the factor
>
> $$
> \text{deff} = 1 + (m - 1)\rho = 1 + 1999 \times 0.05 = 100.95 .
> $$
>
> **Step 2, effective sample size.** One group holds $k m = 10{,}000$ cells, but they are worth $k m / \text{deff} = 10{,}000 / 100.95 \approx 99$ independent observations. The cells in one donor are worth $2{,}000 / 100.95 \approx 19.8$.
>
> **Step 3, variance of a group mean.** With total variance $\sigma^2 = 1$, the correct variance is $\rho\sigma^2 / k + (1-\rho)\sigma^2 / (k m) = 0.05/5 + 0.95/10{,}000 = 0.010095$. A test that treats all cells as independent uses $\sigma^2 / (k m) = 0.0001$. The ratio is 100.95, so the naive standard error is $\sqrt{100.95} \approx 10.05$ times too small.
>
> **Step 4, false positives.** With no true difference, the naive $z$ statistic has standard deviation 10.05 instead of 1, so it exceeds 1.96 in absolute value with probability $2\,[1 - \Phi(1.96 / 10.05)] \approx 84.5\%$ instead of 5%. A simulation of this design (2,000 repetitions, a cell-level $t$-test) gave 84.3% false positives; averaging the cells of each donor first (a pseudobulk $t$-test with 5 versus 5 donors) gave 5.1%. A smaller design (3 donors per group, 500 cells each) gave 70.4% against 5.1%.
>
> Two lessons follow. Adding cells cannot repair the problem: as $m \to \infty$ the group is worth at most $k/\rho = 100$ observations here. And the problem is not a matter of taste: it is the single-cell version of the relatedness problem in GWAS, where treating relatives as independent inflates test statistics. Squair and colleagues ([Squair et al. 2021](https://doi.org/10.1038/s41467-021-25960-2)) benchmark single-cell differential-expression methods and show that those ignoring donor-level variation produce inflated false discoveries; Zimmerman and colleagues ([Zimmerman et al. 2021](https://doi.org/10.1038/s41467-021-21038-1)) propose a mixed-model correction for the same bias.

**Code: the worked example as a simulation.** The block below draws donor baselines and cells with the stated $\rho$, applies no true group difference, and counts how often a cell-level $t$-test and a donor-level $t$-test reject at 0.05. It ran in about a minute on 2 cores (numpy 2, scipy 1.18); one run with seed 1 gave 0.846 and 0.046, matching the 84.5% and 5% above within Monte Carlo error (about 0.8 percentage points for 2,000 repetitions).

```python
import numpy as np
from scipy import stats

rng = np.random.default_rng(1)

def false_positive_rates(k=5, m=2000, rho=0.05, reps=2000):
    fp_cell = fp_pb = 0
    for _ in range(reps):
        donor = rng.normal(0, np.sqrt(rho), size=(2, k, 1))         # donor baselines, same mean in both groups
        x = donor + rng.normal(0, np.sqrt(1 - rho), size=(2, k, m))  # k donors x m cells per group
        fp_cell += stats.ttest_ind(x[0].ravel(), x[1].ravel()).pvalue < 0.05   # every cell is a replicate
        fp_pb += stats.ttest_ind(x[0].mean(1), x[1].mean(1)).pvalue < 0.05     # donor means are the replicates
    return fp_cell / reps, fp_pb / reps

print(false_positive_rates())   # about (0.85, 0.05)
```

> [!TIP] Bridge from statistical genetics: the same objects under different names
>
> | Population genomics | Single-cell and spatial |
> |---|---|
> | Sample × variant genotype matrix (0/1/2) | Cell × gene count matrix (counts, mostly zero) |
> | PCA reveals ancestry structure | PCA followed by a kNN graph reveals cell types and states |
> | Population stratification confounds association | Batch effects confound comparisons between conditions |
> | Reference panel and imputation | Reference atlas and label transfer; deconvolution |
> | LD: nearby variants are correlated | Spatial autocorrelation: nearby spots and cells are correlated |
> | Relatedness: related individuals are not independent | Pseudoreplication: cells from one donor are not independent |
> | eQTL in bulk tissue | Single-cell eQTL by cell type and state |

## 1.3 More than RNA from one cell

The same cell can be measured at several molecular layers (Fig. 3). Some assays measure one layer per cell (scATAC-seq for chromatin accessibility); multi-omic assays measure two or more layers in the same cell (10x Multiome for RNA plus ATAC; CITE-seq for RNA plus surface proteins). Section [2.5]({{< relref "/sc-spatial/02-single-cell-technology.md#25-modalities-beyond-rna" >}}) describes the common ones.

{{< figure src="images/sc-spatial/modalities.jpg" caption="**Fig. 3 | Molecular layers that can be measured in single cells.** Genome (scDNA-seq; copy number and SNVs), chromatin accessibility (scATAC-seq), DNA methylation (snmC-seq, scBS-seq), transcriptome (scRNA-seq, snRNA-seq), surface proteins (CITE-seq; antibody-derived tags), immune receptors (scTCR-seq and scBCR-seq; V(D)J) and perturbations (Perturb-seq; CRISPR guide RNA plus scRNA-seq)." >}}

## 1.4 A short history

Figure 4 places the key technologies on a timeline. Three periods stand out.

{{< figure src="images/sc-spatial/timeline.png" caption="**Fig. 4 | Milestones in single-cell and spatial transcriptomics, 2009–2026.** Years are those of first publication (paper or preprint, online date) or commercial launch. The three bands mark the birth of scRNA-seq (2009–2014), high throughput and the arrival of spatial methods (2015–2019), and high resolution and AI (2020–2026). Some items are covered later in the chapter; others are given for context only." >}}

**Birth of scRNA-seq (2009–2014).** Tang and colleagues sequenced the transcriptome of a single mouse blastomere in 2009 ([Tang et al. 2009](https://doi.org/10.1038/nmeth.1315)). Plate-based protocols such as Smart-seq2 ([Picelli et al. 2013](https://doi.org/10.1038/nmeth.2639)) and CEL-seq ([Hashimshony et al. 2012](https://doi.org/10.1016/j.celrep.2012.08.003)) made the method reproducible, and MARS-seq ([Jaitin et al. 2014](https://doi.org/10.1126/science.1247651)) began to scale it. In parallel, in situ sequencing with padlock probes and rolling circle amplification ([Ke et al. 2013](https://doi.org/10.1038/nmeth.2563)) laid the chemical foundation that Xenium uses today.

**High throughput and the arrival of spatial (2015–2019).** Drop-seq ([Macosko et al. 2015](https://doi.org/10.1016/j.cell.2015.05.002)) and inDrop ([Klein et al. 2015](https://doi.org/10.1016/j.cell.2015.04.044)) put cells into droplets with barcoded beads and raised throughput to thousands of cells per run; 10x Genomics commercialised the approach as Chromium ([Zheng et al. 2017](https://doi.org/10.1038/ncomms14049)). Combinatorial indexing (sci-RNA-seq ([Cao et al. 2017](https://doi.org/10.1126/science.aam8940)), SPLiT-seq ([Rosenberg et al. 2018](https://doi.org/10.1126/science.aam8999))) removed the need for physical isolation altogether. CITE-seq ([Stoeckius et al. 2017](https://doi.org/10.1038/nmeth.4380)) added surface proteins. On the spatial side, MERFISH ([Chen et al. 2015](https://doi.org/10.1126/science.aaa6090)) showed that error-robust barcodes could image hundreds of genes, Ståhl and colleagues captured RNA on a barcoded slide ([Ståhl et al. 2016](https://doi.org/10.1126/science.aaf2403)) (the ancestor of Visium), and Slide-seq ([Rodriques et al. 2019](https://doi.org/10.1126/science.aaw1219)) and seqFISH+ ([Eng et al. 2019](https://doi.org/10.1038/s41586-019-1049-y)) pushed resolution and gene number.

**High resolution and AI (2020–2026).** Nature Methods named spatially resolved transcriptomics its Method of the Year 2020 ([Marx 2021](https://doi.org/10.1038/s41592-020-01033-y)). Stereo-seq ([Chen et al. 2022](https://doi.org/10.1016/j.cell.2022.04.003)), CosMx ([He et al. 2022b](https://doi.org/10.1038/s41587-022-01483-z)) and Xenium ([Janesick et al. 2023](https://doi.org/10.1038/s41467-023-43458-x)) brought subcellular resolution at scale; Visium HD moved the sequencing-based approach to a continuous 2 µm grid ([Oliveira et al. 2025](https://doi.org/10.1038/s41588-025-02193-3)); and between 2025 and 2026 10x added Visium HD 3' (poly(A) capture independent of species), Xenium Protein (RNA and protein in the same cells) and the whole-transcriptome imaging platform Atera ([10x Genomics: Atera](https://www.10xgenomics.com/platforms/atera)). On the analysis side, the field moved from count models and graph clustering to deep generative models and, more recently, foundation models trained on tens of millions of cells.

**Atlases (2017 onwards).** Once thousands of cells per run became routine, the aim shifted from describing one tissue to building reference maps of whole organisms. The Human Cell Atlas was proposed in 2017 as an open, international effort to define all human cell types by their molecular profiles and to link them to location and morphology ([Regev et al. 2017](https://doi.org/10.7554/eLife.27041)). The mouse counterpart Tabula Muris profiled 20 organs ([Tabula Muris Consortium 2018](https://doi.org/10.1038/s41586-018-0590-4)), and Tabula Sapiens followed in humans with nearly 500,000 cells from 24 tissues and organs, many from the same donor ([Tabula Sapiens Consortium 2022](https://doi.org/10.1126/science.abl4896)). Section 1.6 describes what atlases are used for and how to access them.

## 1.5 Analysis models

Almost every model used for single-cell and spatial data is a way of respecting one or more of the three facts of Section 1.2: counts, sparsity and hierarchy. The table lists the model families met in this book; later sections develop each in detail.

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Linear mixture (equation 1), non-negative least squares | Bulk profile is a convex combination of known cell-type profiles | Deconvolution of bulk or spot-level data with a reference | CIBERSORT ([Newman et al. 2015](https://doi.org/10.1038/nmeth.3337)), many later tools | Needs a matching reference; ignores cell-state variation inside a type |
| Negative binomial GLM on pseudobulk | Donors are independent; counts summed per donor and cell type follow a negative binomial | Differential expression between conditions with the donor as replicate | DESeq2 ([Love et al. 2014](https://doi.org/10.1186/s13059-014-0550-8)), edgeR, muscat ([Crowell et al. 2020](https://doi.org/10.1038/s41467-020-19894-4)) | Discards within-donor cell information; unstable with 2 or 3 donors per group |
| Negative binomial mixed model | Donor is a random effect; cells are conditionally independent | Differential expression keeping single-cell resolution; co-expression | NEBULA ([He et al. 2021](https://doi.org/10.1038/s42003-021-02146-6)), glmmTMB, lme4 | Slower; convergence problems for rare cell types and low counts |
| Compositional models | Cell-type counts are multinomial with proportions that sum to one | Differential abundance of cell types between conditions | scCODA ([Büttner et al. 2021](https://doi.org/10.1038/s41467-021-27150-6)) | Needs a reference type that is stable; depends on the annotation |
| Neighbourhood-based abundance models | Local cell density on a kNN graph differs between conditions | Differential abundance without fixed clusters | Milo ([Dann et al. 2022](https://doi.org/10.1038/s41587-021-01033-z)) | Sensitive to the graph and to batch correction |
| Variational autoencoder with count likelihood | Counts are generated from a low-dimensional latent state, with batch as a covariate | Normalisation, integration, denoising, differential expression | scVI ([Lopez et al. 2018](https://doi.org/10.1038/s41592-018-0229-2)) | Latent space is hard to interpret; can remove real biology if batch and condition are confounded |
| Soft clustering of PCA embeddings | Batch shifts are removable by iterative cluster-wise correction | Integration of batches before clustering | Harmony ([Korsunsky et al. 2019](https://doi.org/10.1038/s41592-019-0619-0)) | Corrects the embedding, not the counts; over-correction possible |

**Which to choose.** Start from the question. For "does gene expression differ between conditions in cell type $k$", use pseudobulk with the donor as replicate; move to a mixed model when donors have very unequal cell numbers or when you need the within-donor structure. For "does the proportion of cell type $k$ change", use a compositional or neighbourhood model, never a $t$-test on cell counts, because the proportions sum to one and a rise in one type forces a fall in the others. For "which cells are similar across batches", use an integration model, and accept that its output (a corrected embedding) is for visualisation and clustering, not for testing. If batch and condition coincide (Fig. 6a of Section 2), no model in this table can help.

**Code: pseudobulk with the donor as replicate.** Sum raw counts per donor and condition within one cell type, then fit a negative binomial GLM with PyDESeq2 ([Muzellec et al. 2023](https://doi.org/10.1093/bioinformatics/btad547)). The aggregation (`scanpy.get.aggregate`, scanpy 1.13) and the PyDESeq2 calls (version 0.7) were run on a toy table and, with a hand-written loader, on real donors in Section 1.9; the AnnData in this block is a placeholder for your own object.

```python
import scanpy as sc
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# adata.layers["counts"] holds raw counts; adata.obs has "donor", "condition", "cell_type"
sub = adata[adata.obs["cell_type"] == "CD14+ Monocytes"]
pb = sc.get.aggregate(sub, by=["donor", "condition"], func="sum", layer="counts")
counts = pb.to_df(layer="sum").round().astype(int)          # donor-condition x gene
counts = counts.loc[:, counts.sum(0) >= 10]                 # drop near-empty genes
dds = DeseqDataSet(counts=counts, metadata=pb.obs, design="~ condition", quiet=True)
dds.deseq2()
res = DeseqStats(dds, contrast=["condition", "stim", "ctrl"], quiet=True)
res.summary()
print(res.results_df.sort_values("pvalue").head())
```

For paired designs (the same donor measured in both conditions) use `design="~ donor + condition"`, as in Section 1.9.


## 1.6 Research directions and applications

### 1.6.1 Atlases and what they are used for

An atlas is a curated, harmonised collection of single-cell (or spatial) profiles with consistent cell-type labels, built to serve as a reference. Three kinds of resource are worth distinguishing.

- **Organism-level reference atlases** (Human Cell Atlas, Tabula Sapiens): many tissues, ideally several tissues per donor, with expert annotation ([Regev et al. 2017](https://doi.org/10.7554/eLife.27041); [Tabula Sapiens Consortium 2022](https://doi.org/10.1126/science.abl4896)).
- **Population-scale cohorts**: many donors, one tissue, built to relate genotype or disease to cell-type-specific expression. The OneK1K cohort profiled 1,267,758 peripheral blood mononuclear cells from 982 donors and mapped cis-eQTLs in 14 cell types ([Yazar et al. 2022](https://doi.org/10.1126/science.abf3041)); a lupus study profiled more than 1.2 million cells from 162 cases and 99 controls with multiplexed single-cell sequencing ([Perez et al. 2022](https://doi.org/10.1126/science.abf1970)).
- **Aggregators**: CZ CELLxGENE Discover hosts curated community datasets with standardised metadata, reported as over 93 million unique cells at the time of its publication, and offers a browser portal and programmatic access ([CZI Cell Science Program 2024](https://doi.org/10.1093/nar/gkae1142)).

Atlases are used for five things in practice: (i) **label transfer**, annotating a new dataset by mapping it onto the reference instead of clustering from scratch; (ii) **deconvolution**, supplying the profiles $\mu_{kg}$ of equation (1) for bulk and spot-level spatial data; (iii) **marker and ontology lookup**, checking whether a cluster matches a known type; (iv) **training data** for foundation models, which are trained on aggregated corpora; and (v) **context for disease cohorts**, comparing diseased tissue with a healthy baseline. Their main limits are donor coverage (ancestry, age and sex are unevenly represented), annotation granularity that differs between datasets, and technology mix: a reference built from dissociated fresh cells maps poorly onto nuclei or onto spatial data without care.

### 1.6.2 Research directions

- **Donor-level power.** Studies are moving from tens of donors to hundreds or thousands, using pooled loading with genetic demultiplexing (Section 2.2) so that donor number is no longer limited by the cost of one library per person.
- **Ancestral diversity.** Much reference data comes from donors of European ancestry. The Asian Immune Diversity Atlas profiled 1,265,624 circulating immune cells from 619 donors in 5 Asian countries and reported that sub-continental ancestry, age and sex shaped cell abundance and expression, and that some eQTLs were under-represented in non-Asian cohorts ([Kock et al. 2025](https://doi.org/10.1016/j.cell.2025.02.017)).
- **From association to mechanism.** Single-cell eQTL maps link non-coding GWAS loci to the cell type in which they act, which is the bridge from statistical genetics to this field.
- **Joint use of dissociated and spatial data.** Dissociated data supply cell-type profiles and spatial data supply neighbourhoods; Section 3 onwards describes how they are combined.

### 1.6.3 Applications

- **Translational research.** Tumour ecosystems, immune-cell states in autoimmunity (for example the interferon-stimulated monocyte signature and expanded cytotoxic CD8 T cells reported in lupus ([Perez et al. 2022](https://doi.org/10.1126/science.abf1970))) and cell-type-resolved drug-target expression.
- **Clinical tissue archives.** Fixed-RNA assays make routine pathology blocks usable (Section 2.1), which opens retrospective cohorts with outcome data.
- **Vietnam and Southeast Asia.** Published single-cell work from Vietnamese institutions is still sparse. One verified example is a fixed-RNA profiling (Flex) study of 40,401 cells across four clinical stages of osteosarcoma from a Vietnam–Japan collaboration, which reports a metastasis-enriched malignant subpopulation ([Nguyen et al. 2026](https://doi.org/10.1016/j.jbo.2026.100781)). A Vietnamese population-scale single-cell cohort or reference atlas was not found in a brief literature search for this chapter (December 2026); it would be a natural application of the donor-level designs above.

## 1.7 Exercises

<details>
<summary>Exercise 1.1. Bulk composition (computation)</summary>

Gene $g$ has 10 counts per cell in type A and 1 count per cell in type B, in both groups. Healthy tissue is 30% A and disease tissue is 50% A. (a) What fold change does bulk RNA-seq report? (b) What proportion of A would give a 2-fold change relative to healthy?

**Answer.** (a) Healthy: $0.3 \times 10 + 0.7 \times 1 = 3.7$. Disease: $0.5 \times 10 + 0.5 \times 1 = 5.5$. Fold change $5.5 / 3.7 \approx 1.49$. (b) Need $2 \times 3.7 = 7.4 = 1 + 9\pi$, so $\pi = 6.4 / 9 \approx 0.71$. A shift from 30% to 71% of type A reproduces a 2-fold bulk change with no change in any cell.

</details>

<details>
<summary>Exercise 1.2. Design effect (computation)</summary>

A study compares $k = 6$ donors per group with $m = 500$ cells per donor and $\rho = 0.1$. (a) Compute the design effect. (b) How many independent observations is one group worth? (c) What is the upper limit if $m$ is increased without bound?

**Answer.** (a) $\text{deff} = 1 + 499 \times 0.1 = 50.9$. (b) $6 \times 500 / 50.9 \approx 58.9$ observations, out of 3,000 cells. (c) $k / \rho = 6 / 0.1 = 60$. Doubling the cells per donor therefore buys almost nothing; one more donor per group adds roughly 10 observations, because each donor is worth $1/\rho = 10$ in the limit.

</details>

<details>
<summary>Exercise 1.3. Choosing the replicate (design)</summary>

A lab has 2 patients and 2 controls, with 20,000 cells each, and reports 1,800 "significant" genes from a cell-level Wilcoxon test. What is wrong, and what is the minimum change that would make the result interpretable?

**Answer.** The test treats 40,000 cells per group as independent, but the replicate is the donor: the test has only 2 versus 2 independent units, and the correlation among cells of a donor inflates the statistic (Section 1.2). The minimum change is to aggregate counts per donor and cell type (pseudobulk) and test at donor level, which will usually return far fewer genes and, with 2 versus 2, very little power. The real fix is more donors; the existing data can then serve as hypothesis-generating, and only genes that are consistent in direction across all four donors deserve follow-up.

</details>


## 1.8 Public datasets for this chapter

Every dataset below is public and was checked to resolve in December 2026 (sizes are those of the files named, taken from the servers' headers or directory listings).

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| 10x Genomics 1k PBMCs, v3 chemistry | File `pbmc_1k_v3_filtered_feature_bc_matrix.h5` on `cf.10xgenomics.com` | Human peripheral blood cells from one healthy donor; 1,222 cells called by Cell Ranger | 5.4 MB (matrix); 5.5 GB (FASTQ) | First look at a count matrix: sparsity, library size, QC |
| 10x Genomics 3k PBMCs | File `pbmc3k_filtered_gene_bc_matrices.tar.gz`; scanpy loader `sc.datasets.pbmc3k()` | The classic PBMC tutorial dataset, about 2,700 cells | 7.6 MB | Clustering and annotation tutorials |
| Multiplexed lupus PBMC (Kang et al.) | GEO GSE96583 | PBMCs pooled from several donors and demultiplexed by genotype; in the batch-2 library, 8 donors each with control and interferon-stimulated cells | 73 MB (`GSE96583_RAW.tar`) | Donor-level (pseudobulk) tests, Section 1.9 |
| Cell hashing (Stoeckius et al.) | GEO GSE108313 | Antibody-oligo hashtags used to multiplex eight samples in one droplet run | 60 MB (`GSE108313_RAW.tar`) | Sample multiplexing and multiplet calling (Section 2) |
| Mouse organogenesis, sci-RNA-seq3 (Cao et al.) | GEO GSE119945 | About 2 million cells from 61 mouse embryos, E9.5 to E13.5 | 3.7 GB (`GSE119945_gene_count.txt.gz`) | Million-cell scale; combinatorial indexing |

## 1.9 Try it on real data

**Question.** Does a cell-level test give false positives when the donors are the replicates, and does a donor-level test fix it? This repeats the simulation of Section 1.2 on real cells.

**Dataset.** GEO GSE96583, batch 2 (Kang et al.): PBMCs from 8 donors, one library of control cells (14,619 barcodes) and one of interferon-stimulated cells (14,446 barcodes), with donor, cell type and singlet/doublet labels in a supplementary table. About 73 MB of downloads.

```bash
mkdir -p data/kang && cd data/kang
B=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE96nnn/GSE96583/suppl
wget $B/GSE96583_RAW.tar $B/GSE96583_batch2.total.tsne.df.tsv.gz $B/GSE96583_batch2.genes.tsv.gz
tar xf GSE96583_RAW.tar GSM2560248_2.1.mtx.gz GSM2560248_barcodes.tsv.gz \
                         GSM2560249_2.2.mtx.gz GSM2560249_barcodes.tsv.gz
cd ../..
```

**Environment.** Python 3.13, numpy 2.5, scipy 1.18, pandas 3.0, scanpy 1.13 and pydeseq2 0.7 (`pip install scanpy pydeseq2`). Run on 2 cores with a memory limit of 8 GB shared with other jobs; each of the two scripts below took about 2 minutes. The first version of the script densified the matrix before filtering genes and was killed for memory, so keep the gene filter before `toarray()`.

**Step 1: load one cell type from one library.** The condition is taken from the file, not from the metadata table: 313 barcodes occur in both libraries, and the table lists each only once, so those cells are dropped from the stimulated library.

```python
import itertools, numpy as np, pandas as pd, scipy.io, scipy.sparse
from scipy import stats

D = "data/kang/"
genes = pd.read_csv(D + "GSE96583_batch2.genes.tsv.gz", sep="\t", header=None, names=["id", "symbol"])
meta = pd.read_csv(D + "GSE96583_batch2.total.tsne.df.tsv.gz", sep="\t")   # index = barcode
ctrl_bc = set(pd.read_csv(D + "GSM2560248_barcodes.tsv.gz", header=None)[0])

def load(gsm, cond, cell_type):
    X = scipy.io.mmread(D + gsm + ".mtx.gz").T.tocsr()                      # cells x genes
    bc = pd.read_csv(D + gsm.split("_")[0] + "_barcodes.tsv.gz", header=None)[0].values
    m = meta.reindex(bc)
    ok = ((m["cell"] == cell_type) & (m["multiplets"] == "singlet")).values
    if cond == "stim":
        ok &= ~np.isin(bc, list(ctrl_bc))
    return X[ok], m.loc[ok, "ind"].astype(str).values                       # counts, donor label

def pseudobulk(X, ind):
    donors = sorted(set(ind))
    return donors, np.vstack([np.asarray(X[ind == d].sum(0)).ravel() for d in donors])
```

**Step 2: a null experiment.** Take the 5,161 CD4 T cells of the control library (the 8 donors contribute 158 to 1,182 cells each). No treatment separates them, so any "difference" between two random groups of 4 donors is a false positive. All 35 distinct 4-versus-4 splits are tested on the 2,256 genes detected in more than 5% of cells, once treating cells as replicates (Welch $t$-test on log-normalised values) and once treating donor means as replicates.

```python
X, ind = load("GSM2560248_2.1", "ctrl", "CD4 T cells")
lib = np.asarray(X.sum(1)).ravel()
keep = np.asarray((X > 0).mean(0)).ravel() > 0.05                 # filter genes BEFORE densifying
L = (scipy.sparse.diags(1e4 / lib) @ X)[:, keep].tocsr()
L.data = np.log1p(L.data); L = L.toarray()
donors = sorted(set(ind)); pb = np.vstack([L[ind == d].mean(0) for d in donors])
fp_cell, fp_pb = [], []
for g1 in itertools.combinations(range(8), 4):
    if 0 not in g1: continue                                       # each split once
    g2 = [i for i in range(8) if i not in g1]
    m1 = np.isin(ind, [donors[i] for i in g1])
    fp_cell.append(np.mean(stats.ttest_ind(L[m1], L[~m1], axis=0, equal_var=False).pvalue < 0.05))
    fp_pb.append(np.mean(stats.ttest_ind(pb[list(g1)], pb[g2], axis=0).pvalue < 0.05))
print(len(fp_cell), "splits;", L.shape[1], "genes; cell-level", round(np.mean(fp_cell), 3),
      "pseudobulk", round(np.mean(fp_pb), 3))
```

**Sanity check.** The output was `35 splits; 2256 genes; cell-level 0.234 pseudobulk 0.047`: a nominal 5% test rejects for 23% of genes when cells are the replicates, and for 4.7% when donors are. Splits share donors and genes are correlated, so treat these as descriptive rates, not independent trials. A rate near 5% for the donor-level test is what a valid test must give.

**Step 3: a real effect, tested at donor level.** Interferon stimulation is a large, known effect, so the same pipeline should find many genes. Sum counts per donor and condition in CD14+ monocytes (16 pseudobulk samples) and fit `~ ind + stim`, which pairs each donor's control and stimulated samples.

```python
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

rows, labels = [], []
for gsm, cond in [("GSM2560248_2.1", "ctrl"), ("GSM2560249_2.2", "stim")]:
    X, ind = load(gsm, cond, "CD14+ Monocytes")
    donors, M = pseudobulk(X, ind)
    rows.append(M); labels += [(d, cond) for d in donors]
cnt = pd.DataFrame(np.vstack(rows).astype(int), columns=genes["symbol"],
                   index=[f"{d}_{c}" for d, c in labels])
cnt = cnt.loc[:, ~cnt.columns.duplicated()]
md = pd.DataFrame(labels, columns=["ind", "stim"], index=cnt.index)
cnt = cnt.loc[:, cnt.sum(0) >= 10]
dds = DeseqDataSet(counts=cnt, metadata=md, design="~ind + stim", quiet=True, n_cpus=1); dds.deseq2()
res = DeseqStats(dds, contrast=["stim", "stim", "ctrl"], quiet=True); res.summary()
r = res.results_df.sort_values("pvalue")
print(cnt.shape, r.head(5)[["log2FoldChange", "padj"]], "padj<0.05:", int((r.padj < 0.05).sum()), "of", len(r))
```

**Sanity check.** The table has shape `(16, 9986)`; the top genes were `CCL8`, `DYNLT1`, `ISG20`, `SSB` and `IL1RN` (CCL8, ISG20 and IL1RN are interferon-responsive; log2 fold changes up to 9.8 for CCL8), and 3,353 of 9,986 genes had an adjusted $p$ below 0.05. Many hits are expected here because the effect is a strong, shared response; the null experiment above shows that the method does not manufacture hits when there is none.
