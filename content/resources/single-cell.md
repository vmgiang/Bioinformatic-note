---
title: "4. Single-cell and multiome"
linkTitle: "4. Single-cell & multiome"
weight: 4
math: true
---

The [single-cell and spatial theory chapter](../../sc-spatial/) covers instruments, count statistics and the analysis from FASTQ to annotated clusters. This chapter adds what it does not: multi-modal assays, pooled designs, statistics at the level of donors, the tool landscape with benchmarks, single-cell QTLs and foundation models.

{{< figure src="images/guide/g4_assays.jpg" caption="**Fig. 4.1 | Three multimodal single-cell assays.** **a**, 10x Multiome reads mRNA and open-chromatin fragments from the same nucleus in one droplet. **b**, CITE-seq reads mRNA together with surface proteins tagged by DNA-barcoded antibodies. **c**, Perturb-seq reads the CRISPR guide RNA of each cell together with its transcriptome, linking the perturbation to its knockdown effect." >}}

## 1. Beginner

### 1.1 What multiome adds

| Assay | Second modality per barcode | What it answers |
|---|---|---|
| 10x Multiome | ATAC from the same nucleus | Which regulatory regions are open in a cell state; links enhancers to genes |
| CITE-seq | Surface proteins via barcoded antibodies | Protein markers that RNA misses (CD4 vs CD8 T cells, for example) |
| Perturb-seq ([Replogle et al. 2022](https://doi.org/10.1016/j.cell.2022.05.013)) | CRISPR guide identity | Each cell is an experiment: the effect of knocking down one gene |
| scTCR/BCR-seq | Immune receptor sequence | Clonotype plus cell state (see [immunogenomics](../immunogenomics/)) |

### 1.2 Pooling samples and the doublet problem

A droplet sometimes captures two cells. On the original 10x Chromium chips the multiplet rate grows roughly linearly with load, about 0.8% per 1,000 recovered cells:

> **Worked example.** Loading for 10,000 recovered cells gives about $10 \times 0.8\% = 8\%$ doublets, 800 barcodes that look like hybrid cell types. Loading for 20,000 cells gives about 16%.

Pooling several donors in one channel and assigning each cell back to its donor lets you load more cells per channel and detect doublets at the same time. Two ways:

- **Cell hashing**: label each sample with a barcoded antibody or lipid before pooling.
- **Genotype demultiplexing**: use the donors' own SNPs in the reads. Demuxlet ([Kang et al. 2018](https://doi.org/10.1038/nbt.4042)) needs donor genotypes; souporcell ([Heaton et al. 2020](https://doi.org/10.1038/s41592-020-0820-1)) and Vireo ([Huang et al. 2019](https://doi.org/10.1186/s13059-019-1865-2)) cluster cells by genotype without them. A cell whose reads carry alleles from two donors is a doublet.

Genotype demultiplexing is the natural entry point for anyone from population genetics: it is a mixture model over genotype likelihoods, applied per cell.

### 1.3 Worked example: why pseudobulk

{{< figure src="images/guide/g4_pseudobulk.png" caption="**Fig. 4.2 | Pseudobulk aggregation makes donors, not cells, the unit of replication.** Counts from all cells of one type in one sample (about 500 cells each) are summed, giving one library per donor and condition (3 donors × 2 conditions = 6 libraries), which are tested with DESeq2 or edgeR under a ~ donor + condition design. Testing 1,500 versus 1,500 cells instead treats cells as independent replicates and makes *P* values far too small. Schematic." >}}

Three donors, two conditions, 500 T cells per sample: 3,000 cells.

*Wrong:* run a test on 1,500 versus 1,500 cells. The test treats cells as independent replicates, but cells from one sample share that donor's genotype, age and handling. Standard errors shrink by about $\sqrt{500}$ and p-values become tiny.

*Right:* sum counts per donor and condition, giving 6 "bulk" libraries, and run DESeq2 or edgeR with donor as the unit of replication (paired design `~ donor + condition`). [Squair et al. 2021](https://doi.org/10.1038/s41467-021-25960-2) showed that methods treating cells as replicates flag hundreds of genes with no true change, and pseudobulk methods do not.

{{< figure src="images/guide/g4_pseudobulk_null.png" caption="**Fig. 4.3 | Treating cells as replicates inflates false positives.** *P*-value distributions for 1,000 simulated genes with no effect of condition but with donor and sample variation. **a**, A Wilcoxon test with cells as replicates (1,500 versus 1,500 cells) calls 69% of genes at *P* < 0.05. **b**, A paired test on pseudobulk counts calls 5%, as expected under the null. Dashed lines, the uniform distribution expected under the null. Data are simulated." >}}

## 2. Intermediate: tool landscape

| Task | Recommended | Benchmark or reference |
|---|---|---|
| Ambient RNA | SoupX, CellBender | — |
| Doublets | scDblFinder; genotype demultiplexing for pooled samples | — |
| Framework (R) | Seurat v5 ([Hao et al. 2023](https://doi.org/10.1038/s41587-023-01767-y)) | — |
| Framework (Python) | Scanpy ([Wolf et al. 2018](https://doi.org/10.1186/s13059-017-1382-0)) | — |
| Probabilistic models | scvi-tools ([Gayoso et al. 2022](https://doi.org/10.1038/s41587-021-01206-w)) | — |
| Integration | See Fig. 4.4 | scIB ([Luecken et al. 2022](https://doi.org/10.1038/s41592-021-01336-8)) |
| Differential expression | Pseudobulk + DESeq2/edgeR | [Squair et al. 2021](https://doi.org/10.1038/s41467-021-25960-2) |
| Differential abundance | propeller ([Phipson et al. 2022](https://doi.org/10.1093/bioinformatics/btac582)), Milo ([Dann et al. 2022](https://doi.org/10.1038/s41587-021-01033-z)) | — |
| Preprocessing pipeline | nf-core/scrnaseq (Cell Ranger, STARsolo, alevin-fry, kallisto\|bustools) | — |

The best single reference is [Heumos et al. 2023](https://doi.org/10.1038/s41576-023-00586-w), *Best practices for single-cell analysis across modalities*. It recommends data-driven QC thresholds (cells more than about five median absolute deviations from the median) rather than fixed cut-offs that do not transfer between tissues.

{{< figure src="images/guide/g4_integration.png" caption="**Fig. 4.4 | Choosing an integration method by the problem.** Few batches with similar cell types (Harmony, Seurat RPCA); atlases with many studies and nested batches (scVI, or scANVI when labels exist); mapping new data onto an existing reference (scArches, scANVI query mapping); and two modalities per cell (WNN, MultiVI, totalVI, MOFA+). In the scIB benchmark, scANVI, Scanorama and scVI performed best on complex integration tasks. Every result should be checked for both batch mixing and conservation of biological variation, because over-correction erases real differences. Schematic." >}}

**Differential abundance.** A change in the proportion of a cell type between conditions is not a change in expression and needs its own test. Cell-type proportions are compositional (they sum to one), so a rise in one type forces others to fall. propeller tests proportions with a linear model on transformed fractions; Milo tests abundance in overlapping neighbourhoods of the k-nearest-neighbour graph, without requiring clusters.

## 3. Advanced

### 3.1 Multi-modal integration

- **Weighted nearest neighbours** (Seurat) learns, per cell, how much to trust RNA versus ATAC or protein.
- **MultiVI / totalVI** (scvi-tools) model both modalities jointly and handle cells with only one.
- **MOFA+** finds factors shared across modalities and factors specific to one.

### 3.2 Single-cell eQTLs

OneK1K ([Yazar et al. 2022](https://doi.org/10.1126/science.abf3041)) profiled peripheral blood cells from 982 donors and mapped eQTLs in 14 immune cell types; many were specific to one cell type and invisible in bulk blood. The design is pooled: 1.27 million cells from many donors per lane, demultiplexed by genotype. Analysis is pseudobulk per donor and cell type, then a standard eQTL model. Colocalise a GWAS locus with the eQTL in the right cell type, not with a bulk-tissue average.

### 3.3 Scale

Atlases now exceed tens of millions of cells. Use the CZ CELLxGENE Census for public data and on-disk (backed) AnnData or TileDB formats, so that analyses do not need the whole matrix in memory.

### 3.4 Population single-cell eQTL designs and power

**Design in one paragraph.** A single-cell eQTL study (sc-eQTL) is a bulk cis-eQTL study run separately inside each cell type, with donors as the unit. Early proofs of concept ([van der Wijst et al. 2018](https://doi.org/10.1038/s41588-018-0089-9)) were followed by larger blood cohorts: OneK1K above, the 1M-scBloodNL study ([Oelen et al. 2022](https://doi.org/10.1038/s41467-022-30893-5)), which included stimulated conditions, and a lupus case-control cohort ([Perez et al. 2022](https://doi.org/10.1126/science.abf1970)). The practical recipe is:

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

### 3.5 Perturb-seq and single-cell CRISPR screens

**Idea.** In Perturb-seq ([Dixit et al. 2016](https://doi.org/10.1016/j.cell.2016.11.038); [Adamson et al. 2016](https://doi.org/10.1016/j.cell.2016.11.048)) a pool of cells receives a library of guide RNAs (gRNAs), each cell takes up a few guides, and the guide identity is read out together with the transcriptome. Direct guide capture ([Replogle et al. 2020](https://doi.org/10.1038/s41587-020-0470-y)) makes the guide itself a sequenced feature rather than inferring it from a barcode. The unit of observation is the cell, but the unit of inference is the *perturbation*, and the genome-scale Perturb-seq of [Replogle et al. 2022](https://doi.org/10.1016/j.cell.2022.05.013) shows how far the design scales. Fig. 4.5 sets this design beside a pooled screen that is read out by guide counts alone (Section 3.6).

{{< figure src="images/guide/g4_screens.png" caption="**Fig. 4.5 | Pooled CRISPR screens with a bulk or a single-cell readout.** A pooled guide library (4–10 guides per gene plus non-targeting controls) is delivered by lentivirus at low multiplicity of infection. **a**, Bulk readout: cells are selected (growth, drug or sorting), guides are amplified and counted before and after selection, and MAGeCK ranks genes whose guides are depleted or enriched. **b**, Single-cell readout (Perturb-seq): each cell's transcriptome and guide are captured together, guides are assigned to cells, cells that escaped the edit are removed (Mixscape), and perturbed cells are compared with non-targeting controls by calibrated differential expression or energy distance. Schematic." >}}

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

**Escaping cells and Mixscape.** Even with a correct guide call, not every cell shows a phenotype: the edit may be in-frame, the target may be expressed at a low level, or the protein may persist. Averaging such "escapers" with true knockouts dilutes the signal. Mixscape ([Papalexi et al. 2021](https://doi.org/10.1038/s41588-021-00778-2)) computes a perturbation signature per cell (the difference from its nearest non-targeting neighbours), fits a mixture of "perturbed" and "non-perturbed" to the signature scores, and labels each guide-carrying cell as knockout (KO) or non-perturbed (NP). Differential expression and downstream analyses are then run on KO cells only. Check that the non-targeting guides themselves are not assigned a KO fraction, and that the KO fraction rises with the expected knockdown strength.

**Testing the effect.** Four common approaches:

- *Differential expression* of each gene between cells with the guide and the controls. This is simple but cells are not independent replicates: in low-MOI screens, [Barry et al. 2024](https://doi.org/10.1186/s13059-024-03254-2) showed that standard methods produce excess false positives and proposed a resampling method (SCEPTRE) that improves calibration. Always inspect the P-value distribution of non-targeting guides: it should be near uniform.
- *Energy distance (E-distance)* tests whether the whole expression distribution of the perturbed cells differs from controls ([Peidli et al. 2024](https://doi.org/10.1038/s41592-023-02144-y) use it in scPerturb). For samples $X$ and $Y$: $D(X, Y) = 2 E\lVert X - Y \rVert - E\lVert X - X' \rVert - E\lVert Y - Y' \rVert$, where $X'$ and $Y'$ are independent copies. It is zero only if the distributions are equal, and significance is assessed by permuting labels.
- *Linear models of perturbation effects*: model expression as $y = \mu + \sum_p \beta_p z_p + \varepsilon$ with $z_p$ the indicator of perturbation $p$ (including interactions for combinations). They are the baseline against which every deep model should be judged (section 4.1).
- *Deep generative models* (CPA, [Lotfollahi et al. 2023](https://doi.org/10.15252/msb.202211517); GEARS, [Roohani et al. 2024](https://doi.org/10.1038/s41587-023-01905-6)) that extrapolate to unseen combinations. The double-perturbation dataset of [Norman et al. 2019](https://doi.org/10.1126/science.aax4438) is the standard test.

> **Worked example: energy distance in one dimension.** Let $X = \{1, 2, 3\}$ (control expression) and $Y = \{3, 4, 5\}$ (perturbed). The 9 cross pairs have absolute differences $\{2,3,4,1,2,3,0,1,2\}$, sum 18, so $E\lVert X - Y \rVert = 18/9 = 2$. Within $X$, the 9 pairs (including self-pairs) have differences $\{0,1,2,1,0,1,2,1,0\}$, sum 8, so $E\lVert X - X' \rVert = 8/9 = 0.889$; the same holds for $Y$. Then $D = 2 \times 2 - 0.889 - 0.889 = 2.222$. A permutation test shuffles the six labels and recomputes $D$; if only a small fraction of shuffles reach 2.222, the perturbation changed the distribution.

**Pitfalls.** Guide-level variation (a weak guide gives a weak knockdown) is invisible if you pool guides blindly; check at least two guides per gene. Confounding by lane, cell-cycle state, and the number of guide UMIs per cell inflates false positives. For CRISPRi screens, verify that the target gene's own expression falls, which is the built-in positive control.

### 3.6 Pooled CRISPR screens with a bulk readout (MAGeCK)

Pooled screens without single-cell readout use guide *abundance* as the phenotype. A library with about 4 to 10 guides per gene is delivered at low MOI, cells are grown (or sorted, or drug-treated), and guide counts are read by sequencing before and after selection. Genes whose guides drop out are essential in that condition; genes whose guides rise are growth-suppressing.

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

### 3.7 Long-read single-cell and lineage tracing

**Isoforms per cell.** Standard 10x data capture only 3' (or 5') ends, so isoform usage is invisible. Long-read single-cell protocols sequence the full-length cDNA after barcoding: ScISOr-Seq ([Gupta et al. 2018](https://doi.org/10.1038/nbt.4259)) used PacBio on cerebellar cells, and Nanopore-based protocols with short-read barcode assistance ([Lebrigand et al. 2020](https://doi.org/10.1038/s41467-020-17800-6)) raised throughput. The workflow is to attach the cell barcode and UMI from the long read (or from a matched short-read library), collapse reads to isoforms, and then count isoforms per cell type. The analysis questions are cell-type-specific splicing, alternative promoters and polyadenylation, and allele-specific isoforms. Limits: throughput is lower than short reads (so cell types with few cells have sparse isoform counts), error rates matter when assigning barcodes, and full-length coverage depends on cDNA integrity.

**Lineage tracing.** Lineage tracing reconstructs which cells descend from which. Two heritable marks are in routine use:

- *CRISPR scars* (GESTALT, [McKenna et al. 2016](https://doi.org/10.1126/science.aaf7907); scGESTALT, which reads the scars with the transcriptome, [Raj et al. 2018](https://doi.org/10.1038/nbt.4103)): a Cas9 target array accumulates random insertions and deletions during development, and cells sharing scars share ancestry. Limits: a scar is lost if the whole array is deleted, and scars can recur by chance (homoplasy).
- *Mitochondrial DNA (mtDNA) variants* ([Ludwig et al. 2019](https://doi.org/10.1016/j.cell.2019.01.022)): natural somatic mtDNA mutations that are readable in scRNA-seq or scATAC-seq data and work in humans without engineering. Heteroplasmy (a mixture of mutant and wild-type mtDNA in one cell) and the low number of informative variants limit resolution. [Weng et al. 2024](https://doi.org/10.1038/s41586-024-07066-z) combined mtDNA variants with single-cell data to follow human haematopoiesis.

From a population-genomics view the mtDNA approach is a clone-calling problem on variant allele fractions, the same logic as somatic variant calling with low-fraction alleles: set a minimum coverage per cell, require the variant to be present at a consistent fraction within a clone, and filter variants that also occur at low level in unrelated cells (sequencing error or contamination).

### 3.8 Analysis models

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

## 4. Future directions (2024–2026)

**Foundation models.** scGPT ([Cui et al. 2024](https://doi.org/10.1038/s41592-024-02201-0)) and Geneformer ([Theodoris et al. 2023](https://doi.org/10.1038/s41586-023-06139-9)) are transformers pre-trained on millions of cells. Peer-reviewed evaluations are sobering:

- [Kedzierska et al. 2025](https://doi.org/10.1186/s13059-025-03574-x) found that zero-shot embeddings often did worse than highly variable genes or scVI for clustering and batch integration.
- [Ahlmann-Eltze, Huber and Anders 2025](https://doi.org/10.1038/s41592-025-02772-6) found that none of the five foundation models and two other deep-learning models they tested beat simple linear or additive baselines at predicting the effect of genetic perturbations.

A reasonable position: use foundation models as embedding and annotation tools, and require any perturbation-prediction claim to beat a linear baseline. Large Perturb-seq atlases and open "virtual cell" benchmarks are where this is being tested.

Other directions: single-cell long-read isoforms, joint spatial and single-cell atlases, and population-scale single-cell cohorts for cell-type QTLs in diverse ancestries.

### 4.1 Research directions

**Always compare to a simple baseline: the foundation-model lesson.** Two peer-reviewed evaluations give the same message from different angles.

- *Embeddings.* [Kedzierska et al. 2025](https://doi.org/10.1186/s13059-025-03574-x) ("Zero-shot evaluation reveals limitations of single-cell foundation models", Genome Biology) tested Geneformer and scGPT without any fine-tuning, which is the setting that matters in discovery work where labels are unknown. They compared cell-type clustering and batch integration against HVG selection, scVI and Harmony, and reported that in some cases the foundation models were outperformed by these simpler methods; they were not consistently better.
- *Perturbation prediction.* [Ahlmann-Eltze, Huber and Anders 2025](https://doi.org/10.1038/s41592-025-02772-6) (Nature Methods) compared five foundation models and two other deep-learning models against deliberately simple baselines for predicting transcriptome changes after single or double perturbations; none outperformed the baselines. In their setting the baselines were an additive model (the double-perturbation effect equals the sum of the two single effects) and a mean of the training perturbations. [Csendes et al. 2025](https://doi.org/10.1186/s12864-025-11600-2) reached a similar conclusion for scGPT and scFoundation: even taking the mean of training examples was competitive, and the benchmark datasets have low perturbation-specific variance, so they cannot easily separate good from bad models.

*The lesson, as a checklist:* (1) before trusting a model, run the cheapest method that could answer the question (HVG + PCA, scVI, Harmony, an additive or mean predictor); (2) evaluate on a held-out perturbation, donor or study, not on random cells; (3) report the baseline next to the model in the same table; (4) check whether the dataset has enough signal for a metric to distinguish models at all. This is the same discipline as comparing a deep imputation method with a standard reference-panel imputer, or a new polygenic score with a simple clumping-and-thresholding score.

**Other research directions.** Larger and more diverse Perturb-seq atlases and open benchmarks; combined perturbation and lineage readouts (barcoded edits that record both); full-length isoform atlases per cell type; sc-eQTL cohorts across ancestries, including Southeast Asian populations, where cell-type-specific regulation of GWAS loci is largely unmeasured; joint use of sc-eQTLs and pooled screens to test candidate causal genes at GWAS loci.

### 4.2 Applications

- **Translating GWAS loci.** A cell-type sc-eQTL colocalised with a GWAS signal nominates the cell type and gene; a CRISPRi/CRISPRa screen or a Perturb-seq of the candidate enhancers ([Gasperini et al. 2019](https://doi.org/10.1016/j.cell.2018.11.029) mapped enhancer-gene links at scale) then tests it directly.
- **Immune-disease genetics.** The lupus cohort of [Perez et al. 2022](https://doi.org/10.1126/science.abf1970) combined single-cell data with genotypes to link disease associations to cell types, a template for clinical immunology cohorts.
- **Target discovery.** Genome-wide screens (bulk MAGeCK-style or Perturb-seq) identify dependencies and resistance mechanisms in cancer, and Perturb-seq shows which transcriptional programmes a hit controls.
- **Asia and Vietnam.** No Vietnam-specific single-cell eQTL or Perturb-seq study could be verified; no such published dataset was confirmed. This is a gap that population-genomics groups with local cohorts could fill, and it should be tested as an open question, not claimed.

## 5. Exercises

<details>
<summary>1. You load a 10x channel for 15,000 recovered cells (original chips). About how many doublets?</summary>

About $15 \times 0.8\% = 12\%$, roughly 1,800 barcodes.
</details>

<details>
<summary>2. Two conditions, 4 donors each, 2,000 cells per donor. How many replicates does a pseudobulk test have per group?</summary>

Four: donors, not cells, are the replicates.
</details>

<details>
<summary>3. B cells rise from 10% to 20% of PBMCs after treatment, while their gene expression is unchanged. What does a pseudobulk DE test on all PBMCs show?</summary>

B-cell markers appear "up-regulated" in the bulk of PBMCs. The change is in composition, not expression; test DE within cell types and abundance separately.
</details>

<details>
<summary>4. A Perturb-seq screen uses mean MOI λ = 1. What fraction of cells carry no guide, and what fraction of guide-carrying cells carry exactly one?</summary>

$P(0) = e^{-1} = 0.368$, so 36.8% carry no guide. $P(1) = 0.368$, $P(\ge 2) = 1 - 0.368 - 0.368 = 0.264$. Among carriers ($1 - 0.368 = 0.632$), $0.368 / 0.632 = 58.2\%$ have exactly one guide. A lower MOI would give cleaner single-guide cells at the cost of more empty cells.
</details>

<details>
<summary>5. A gene has three guides at normalised ranks 0.005, 0.02 and 0.30 in a pooled screen. Compute the RRA score.</summary>

With $n = 3$, $\rho_k = I_{u_{(k)}}(k, n - k + 1)$: $\rho_1 = 1 - (1 - 0.005)^3 = 0.0149$; $\rho_2 = 0.0012$; $\rho_3 = 0.30^3 = 0.0270$. The RRA score is the minimum, $0.0012$, driven by the two strongest guides; the weak third guide does not change it.
</details>

<details>
<summary>6. Using the power table in section 3.4, which gives more power for a modest eQTL at 982 donors: raising cells per pseudobulk from 100 to 1000, or tripling donors to about 3000 at 100 cells?</summary>

Raising cells from 100 to 1000 moves the power from 0.127 to 0.179. Going to 3000 donors at 100 cells gives 0.908. Donors matter far more once the technical variance ($4/m$) is small compared with the between-donor variance of 0.25; extra cells only help while $4/m$ is comparable to that.
</details>
