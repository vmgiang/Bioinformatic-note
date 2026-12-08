---
title: "1. Beginner"
linkTitle: "Beginner"
weight: 1
math: true
---

## 1.1 What a molecular QTL is

A **quantitative trait locus** (QTL) is a genomic position where genotype is associated with variation in a quantitative trait. A **molecular QTL** uses a molecular measurement from a cell or fluid as the trait, instead of height or blood pressure. The reason to bother is that most GWAS signals lie in non-coding DNA; a molecular QTL says which molecular phenotype a variant changes, in which tissue or cell type, and by how much.

| QTL | Trait measured | Typical assay | What a hit suggests |
|---|---|---|---|
| eQTL | Gene expression level | Bulk RNA-seq ([Chapter 3](../../bulk-rnaseq/)), arrays | Variant changes transcription or RNA stability |
| sQTL | Splicing, usually intron excision ratio or isoform usage | RNA-seq with LeafCutter or transcript quantification | Variant changes splice-site choice |
| caQTL | Chromatin accessibility of a peak | ATAC-seq, DNase-seq ([chromatin accessibility](../../chromatin-accessibility/)) | Variant alters transcription-factor binding or nucleosome position |
| mQTL | DNA methylation at a CpG | Methylation array, bisulphite sequencing ([DNA methylation](../../dna-methylation/)) | Variant alters binding or local chromatin state |
| pQTL | Protein abundance, usually in plasma | Aptamer (SomaScan), antibody-extension (Olink) or mass spectrometry | Variant changes protein level or, sometimes, the assay's binding |
| sc-eQTL (cell-type eQTL) | Expression within one cell type | Single-cell RNA-seq, aggregated per donor ([single-cell](../../single-cell/)) | Context-specific regulation hidden in bulk tissue |

Other molecular QTLs (histone marks, ribosome occupancy, metabolites, microbiome) follow the same logic. In every case the unit of replication is the **individual**: genotype is a per-person variable, so a study of 500 donors with a million cells each is still a study of 500 samples.

## 1.2 Cis, trans, and vocabulary

A **cis** QTL is a variant near the feature it affects, conventionally within 1 Mb of a gene's transcription start site (TSS) for eQTLs, or a smaller window (for example 100 kb) for methylation or accessibility. A **trans** QTL lies far away (often defined as more than 5 Mb away or on another chromosome) and acts through a diffusible intermediate such as a transcription factor. Cis effects are larger and test fewer hypotheses, so they are well powered; trans effects are small, are tested across the whole genome, and are often confounded by cell-type composition, so they need thousands of samples ([Võsa et al. 2021](https://doi.org/10.1038/s41588-021-00913-z) used 31,684 blood samples).

Vocabulary used throughout:

- **eGene**: a gene with at least one significant cis-eQTL after multiple-testing correction at the gene level. **eVariant** or **lead variant**: the most significant SNP for it.
- **Slope** ($\beta$): the change in the (normalised) trait per copy of the alternative allele.
- **Allelic heterogeneity**: more than one independent signal at the same gene.
- **Credible set**: the smallest set of variants whose posterior probabilities sum to at least a stated level (usually 0.95) of containing the causal variant.
- **Instrument**: in Mendelian randomisation, a variant used as a proxy for an exposure.

## 1.3 Worked example: one cis-eQTL regression by hand

Nine donors, genotype dosage $x \in \{0, 1, 2\}$ at a SNP near gene G, and a normalised expression value $y$ (already a z-score-like quantity). All numbers are illustrative.

| Genotype $x$ | 0 | 0 | 0 | 1 | 1 | 1 | 2 | 2 | 2 |
|---|---|---|---|---|---|---|---|---|---|
| Expression $y$ | −0.8 | −0.3 | −0.5 | 0.1 | −0.2 | 0.4 | 0.6 | 0.9 | 0.5 |

> **Worked example: slope, standard error and p-value.** Means: $\bar{x} = 1$, $\bar{y} = 0.0778$. Then $S_{xx} = \sum (x - \bar{x})^2 = 6$ and $S_{xy} = \sum (x - \bar{x})(y - \bar{y}) = 3.6$, so the slope is
>
> $$\hat\beta = \frac{S_{xy}}{S_{xx}} = \frac{3.6}{6} = 0.60 .$$
>
> The intercept is $0.0778 - 0.60 \times 1 = -0.522$. The residual sum of squares is 0.3956 on $n - 2 = 7$ degrees of freedom, so $\hat\sigma^2 = 0.0565$ and
>
> $$\mathrm{SE}(\hat\beta) = \sqrt{\hat\sigma^2 / S_{xx}} = \sqrt{0.0565/6} = 0.097, \qquad t = \frac{0.60}{0.097} = 6.18 .$$
>
> With 7 degrees of freedom, $P = 4.5 \times 10^{-4}$, and the variance of $y$ explained is $r^2 = 0.845$. Each alternative allele raises expression by 0.6 normalised units. A real study runs this regression for every gene and every SNP in its window, with covariates (section 2), which is why the multiple-testing rules in section 1.4 matter.

**Why expression is normalised first.** Raw counts have a skewed, mean-dependent distribution that a linear model handles badly. The standard recipe scales each sample for library size (TMM or DESeq2 size factors, see [Chapter 3](../../bulk-rnaseq/)), then converts each gene to normal scores across samples by the rank-based inverse-normal transform. For five values 12, 48, 30, 7, 21 the ranks are 2, 5, 4, 1, 3, and $\Phi^{-1}\big((r - 0.5)/n\big)$ gives −0.52, 1.28, 0.52, −1.28 and 0.00. This makes every gene's outliers harmless and makes the slope comparable across genes, at the cost of expressing effects in standard-deviation units rather than log fold-change.

## 1.4 Worked example: a permutation p-value and the beta approximation

A gene has 50 SNPs in its cis window, correlated through LD. Testing 50 SNPs and keeping the best inflates the false-positive rate, and a Bonferroni correction over-corrects because correlated SNPs are not 50 independent tests. The remedy is to ask: *how often does the best SNP of a gene look this good when the genotype–expression link is broken?* Permute the expression values across donors (which preserves LD and the covariate structure of the genotypes), recompute the minimum p-value over the 50 SNPs, and repeat.

> **Worked example: permutation p and beta approximation (simulated).** A simulation with $n = 200$ donors, 50 correlated SNPs and one causal SNP gave an observed minimum nominal p-value of $1.6 \times 10^{-5}$.
>
> **Empirical gene-level p.** In 1,000 permutations, 2 minimum p-values were as small as or smaller than the observed one. The empirical p-value is $(2 + 1)/(1000 + 1) = 0.0030$; the "+1" counts the observed data as one permutation, so the p-value is never zero and its floor is $1/1001 \approx 0.001$. With 1,000 permutations nothing smaller than 0.001 can be reported, which is not enough for genome-wide significance across thousands of genes.
>
> **Beta approximation.** Under the null the minimum of $m_{\text{eff}}$ independent uniform p-values follows $\mathrm{Beta}(1, m_{\text{eff}})$. LD makes the real distribution close to a beta with free shape parameters, so fit $\mathrm{Beta}(a, b)$ to the 1,000 permutation minima and read the p-value off its cumulative distribution. Matching the mean (0.0511) and variance of the minima gives $a = 1.03$ and $b = 18.8$: the shape $a$ is near 1, and $b \approx 19$ behaves like an **effective number of independent tests** out of the 50 SNPs. The beta-approximated gene-level p-value is $F_{\text{Beta}}(1.6 \times 10^{-5}) = 2.4 \times 10^{-4}$; the Bonferroni value $50 \times 1.6 \times 10^{-5} = 8.1 \times 10^{-4}$ is more conservative because it ignores LD. FastQTL ([Ongen et al. 2016](https://doi.org/10.1093/bioinformatics/btv722)) introduced this approach for QTL mapping and tensorQTL ([Taylor-Weiner et al. 2019](https://doi.org/10.1186/s13059-019-1836-7)) reimplements it on GPUs; both fit the shape parameters by maximum likelihood, while moment matching is used here only so that the arithmetic can be repeated by hand.

The beta approximation gives a smooth, extreme p-value from a modest number of permutations (1,000 is typical), which is then fed to a false-discovery-rate procedure across genes (section 2.3).

## 1.5 Data resources

| Resource | What it contains | Note |
|---|---|---|
| GTEx v8 ([GTEx Consortium 2020](https://doi.org/10.1126/science.aaz1776)) | eQTL and sQTL results from 15,201 RNA-seq samples, 49 tissues, 838 post-mortem donors | Mostly European-ancestry donors; tissue sample sizes range from tens to hundreds |
| eQTL Catalogue ([Kerimov et al. 2023](https://doi.org/10.1371/journal.pgen.1010932)) | Uniformly processed eQTL, splicing and transcript-level QTLs; 31 studies in the 2023 release | Fine-mapped credible sets are provided; check the web portal for newer releases |
| eQTLGen ([Võsa et al. 2021](https://doi.org/10.1038/s41588-021-00913-z)) | Cis and trans eQTLs in blood from 31,684 individuals | Largest blood resource; blood only |
| GoDMC ([Min et al. 2021](https://doi.org/10.1038/s41588-021-00923-x)) | Atlas of genetic effects on DNA methylation | mQTL for MR and colocalisation |
| deCODE ([Ferkingstad et al. 2021](https://doi.org/10.1038/s41588-021-00978-w)) | SomaScan on 35,559 Icelanders; 4,907 aptamers; 18,084 pQTL associations | One population; aptamer-based |
| OneK1K ([Yazar et al. 2022](https://doi.org/10.1126/science.abf3041)) | Single-cell RNA-seq from 982 donors, 14 immune cell types; 26,597 independent cis-eQTLs | Cell-type-specific; see the [single-cell chapter](../../single-cell/3-advanced/#34-population-single-cell-eqtl-designs-and-power) |

For Asian populations, verified resources are fewer and smaller; they are listed in section 4.2.

## 1.6 Public datasets to practise on

Every file below was listed or opened in December 2026; the sizes are those the servers report.

| Dataset | Accession or path | What it is | Size | Good for |
|---|---|---|---|---|
| GTEx v8 single-tissue cis-eQTL | `GTEx_Analysis_v8_eQTL.tar` | Per-tissue `*.v8.egenes.txt.gz` (one row per tested gene, with `pval_beta` and `qval`) and `*.v8.signif_variant_gene_pairs.txt.gz`, 49 tissues | 1.56 GB tar | eGene counts, comparing tissues, reading a q-value column |
| GTEx v10 single-tissue cis-eQTL | `GTEx_Analysis_v10_eQTL.tar` | Newer GTEx release in the same bucket under `v10/` | 2.56 GB tar | Checking how eGene counts change with release |
| eQTL Catalogue, Geuvadis LCL gene expression | `QTS000013` / `QTD000110` | 445 lymphoblastoid cell-line samples, uniformly processed gene-level eQTLs; permutation results (release 7 path) and SuSiE credible sets (release 8 path) | `QTD000110.permuted.tsv.gz` 630 KB; `QTD000110.all.tsv.gz` 4.4 GB; release 8 `QTD000110.credible_sets.parquet` 9.7 MB | Gene-level permutation p-values; fine-mapping outputs without running SuSiE |
| Geuvadis chromosome 18 test set (tensorQTL repository) | `example/data/` in `broadinstitute/tensorqtl` | 445 samples, 19,836 genes (301 on chr18), 367,759 chr18 variants (GRCh38), 26 covariates | `.pgen` 24 MB, `.pvar` 28 MB, expression BED 28 MB | Running tensorQTL end to end on a laptop |
| GWAS Catalog `GCST90002232` | fasting glucose, [Chen et al. 2021](https://doi.org/10.1038/s41588-021-00852-9) | GWAS meta-analysis, 200,622 European-ancestry participants, 34,064,007 variants, GRCh37 | 477 MB (`*_buildGRCh37.tsv.gz`) | Outcome side of colocalisation or MR |

Paths. GTEx: `https://storage.googleapis.com/adult-gtex/bulk-qtl/v8/single-tissue-cis-qtl/` (the older `bulk-tissue-expression/v8/...` layout returned HTTP 404). eQTL Catalogue: `https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000013/QTD000110/` (release 7, tabix-indexed) and `https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/susie/QTS000013/QTD000110/` (release 8; the release 8 `r8/sumstats/` files are parquet and can be queried remotely, see the eQTL Catalogue data-access page). GWAS Catalog: `https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90002001-GCST90003000/GCST90002232/`. Raw Geuvadis RNA-seq (465 cell lines) is ArrayExpress `E-GEUV-1` ([Lappalainen et al. 2013](https://doi.org/10.1038/nature12531)). The OpenGWAS API (`api.opengwas.io`) answered its status request, but an unauthenticated study request returned no data, so the OpenGWAS-based `TwoSampleMR` route in section 3.5 is marked not executed.
