---
title: "16. Molecular QTLs and causal inference"
linkTitle: "16. QTLs & causal inference"
weight: 16
math: true
---

Mapping genetic effects on expression, splicing, chromatin, methylation and protein levels, then using them to nominate causal variants, genes and exposures: fine-mapping, colocalisation, SMR, TWAS and Mendelian randomisation.

## 1. Beginner

### 1.1 What a molecular QTL is

A **quantitative trait locus** (QTL) is a genomic position where genotype is associated with variation in a quantitative trait. A **molecular QTL** uses a molecular measurement from a cell or fluid as the trait, instead of height or blood pressure. The reason to bother is that most GWAS signals lie in non-coding DNA; a molecular QTL says which molecular phenotype a variant changes, in which tissue or cell type, and by how much.

| QTL | Trait measured | Typical assay | What a hit suggests |
|---|---|---|---|
| eQTL | Gene expression level | Bulk RNA-seq ([Chapter 3](../bulk-rnaseq/)), arrays | Variant changes transcription or RNA stability |
| sQTL | Splicing, usually intron excision ratio or isoform usage | RNA-seq with LeafCutter or transcript quantification | Variant changes splice-site choice |
| caQTL | Chromatin accessibility of a peak | ATAC-seq, DNase-seq ([chromatin accessibility](../chromatin-accessibility/)) | Variant alters transcription-factor binding or nucleosome position |
| mQTL | DNA methylation at a CpG | Methylation array, bisulphite sequencing ([DNA methylation](../dna-methylation/)) | Variant alters binding or local chromatin state |
| pQTL | Protein abundance, usually in plasma | Aptamer (SomaScan), antibody-extension (Olink) or mass spectrometry | Variant changes protein level or, sometimes, the assay's binding |
| sc-eQTL (cell-type eQTL) | Expression within one cell type | Single-cell RNA-seq, aggregated per donor ([single-cell](../single-cell/)) | Context-specific regulation hidden in bulk tissue |

Other molecular QTLs (histone marks, ribosome occupancy, metabolites, microbiome) follow the same logic. In every case the unit of replication is the **individual**: genotype is a per-person variable, so a study of 500 donors with a million cells each is still a study of 500 samples.

### 1.2 Cis, trans, and vocabulary

A **cis** QTL is a variant near the feature it affects, conventionally within 1 Mb of a gene's transcription start site (TSS) for eQTLs, or a smaller window (for example 100 kb) for methylation or accessibility. A **trans** QTL lies far away (often defined as more than 5 Mb away or on another chromosome) and acts through a diffusible intermediate such as a transcription factor. Cis effects are larger and test fewer hypotheses, so they are well powered; trans effects are small, are tested across the whole genome, and are often confounded by cell-type composition, so they need thousands of samples ([Võsa et al. 2021](https://doi.org/10.1038/s41588-021-00913-z) used 31,684 blood samples).

Vocabulary used throughout:

- **eGene**: a gene with at least one significant cis-eQTL after multiple-testing correction at the gene level. **eVariant** or **lead variant**: the most significant SNP for it.
- **Slope** ($\beta$): the change in the (normalised) trait per copy of the alternative allele.
- **Allelic heterogeneity**: more than one independent signal at the same gene.
- **Credible set**: the smallest set of variants whose posterior probabilities sum to at least a stated level (usually 0.95) of containing the causal variant.
- **Instrument**: in Mendelian randomisation, a variant used as a proxy for an exposure.

### 1.3 Worked example: one cis-eQTL regression by hand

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

**Why expression is normalised first.** Raw counts have a skewed, mean-dependent distribution that a linear model handles badly. The standard recipe scales each sample for library size (TMM or DESeq2 size factors, see [Chapter 3](../bulk-rnaseq/)), then converts each gene to normal scores across samples by the rank-based inverse-normal transform. For five values 12, 48, 30, 7, 21 the ranks are 2, 5, 4, 1, 3, and $\Phi^{-1}\big((r - 0.5)/n\big)$ gives −0.52, 1.28, 0.52, −1.28 and 0.00. This makes every gene's outliers harmless and makes the slope comparable across genes, at the cost of expressing effects in standard-deviation units rather than log fold-change.

### 1.4 Worked example: a permutation p-value and the beta approximation

A gene has 50 SNPs in its cis window, correlated through LD. Testing 50 SNPs and keeping the best inflates the false-positive rate, and a Bonferroni correction over-corrects because correlated SNPs are not 50 independent tests. The remedy is to ask: *how often does the best SNP of a gene look this good when the genotype–expression link is broken?* Permute the expression values across donors (which preserves LD and the covariate structure of the genotypes), recompute the minimum p-value over the 50 SNPs, and repeat.

> **Worked example: permutation p and beta approximation (simulated).** A simulation with $n = 200$ donors, 50 correlated SNPs and one causal SNP gave an observed minimum nominal p-value of $1.6 \times 10^{-5}$.
>
> **Empirical gene-level p.** In 1,000 permutations, 2 minimum p-values were as small as or smaller than the observed one. The empirical p-value is $(2 + 1)/(1000 + 1) = 0.0030$; the "+1" counts the observed data as one permutation, so the p-value is never zero and its floor is $1/1001 \approx 0.001$. With 1,000 permutations nothing smaller than 0.001 can be reported, which is not enough for genome-wide significance across thousands of genes.
>
> **Beta approximation.** Under the null the minimum of $m_{\text{eff}}$ independent uniform p-values follows $\mathrm{Beta}(1, m_{\text{eff}})$. LD makes the real distribution close to a beta with free shape parameters, so fit $\mathrm{Beta}(a, b)$ to the 1,000 permutation minima and read the p-value off its cumulative distribution. Matching the mean (0.0511) and variance of the minima gives $a = 1.03$ and $b = 18.8$: the shape $a$ is near 1, and $b \approx 19$ behaves like an **effective number of independent tests** out of the 50 SNPs. The beta-approximated gene-level p-value is $F_{\text{Beta}}(1.6 \times 10^{-5}) = 2.4 \times 10^{-4}$; the Bonferroni value $50 \times 1.6 \times 10^{-5} = 8.1 \times 10^{-4}$ is more conservative because it ignores LD. FastQTL ([Ongen et al. 2016](https://doi.org/10.1093/bioinformatics/btv722)) introduced this approach for QTL mapping and tensorQTL ([Taylor-Weiner et al. 2019](https://doi.org/10.1186/s13059-019-1836-7)) reimplements it on GPUs; both fit the shape parameters by maximum likelihood, while moment matching is used here only so that the arithmetic can be repeated by hand.

The beta approximation gives a smooth, extreme p-value from a modest number of permutations (1,000 is typical), which is then fed to a false-discovery-rate procedure across genes (section 2.3).

### 1.5 Data resources

| Resource | What it contains | Note |
|---|---|---|
| GTEx v8 ([GTEx Consortium 2020](https://doi.org/10.1126/science.aaz1776)) | eQTL and sQTL results from 15,201 RNA-seq samples, 49 tissues, 838 post-mortem donors | Mostly European-ancestry donors; tissue sample sizes range from tens to hundreds |
| eQTL Catalogue ([Kerimov et al. 2023](https://doi.org/10.1371/journal.pgen.1010932)) | Uniformly processed eQTL, splicing and transcript-level QTLs; 31 studies in the 2023 release | Fine-mapped credible sets are provided; check the web portal for newer releases |
| eQTLGen ([Võsa et al. 2021](https://doi.org/10.1038/s41588-021-00913-z)) | Cis and trans eQTLs in blood from 31,684 individuals | Largest blood resource; blood only |
| GoDMC ([Min et al. 2021](https://doi.org/10.1038/s41588-021-00923-x)) | Atlas of genetic effects on DNA methylation | mQTL for MR and colocalisation |
| deCODE ([Ferkingstad et al. 2021](https://doi.org/10.1038/s41588-021-00978-w)) | SomaScan on 35,559 Icelanders; 4,907 aptamers; 18,084 pQTL associations | One population; aptamer-based |
| OneK1K ([Yazar et al. 2022](https://doi.org/10.1126/science.abf3041)) | Single-cell RNA-seq from 982 donors, 14 immune cell types; 26,597 independent cis-eQTLs | Cell-type-specific; see the [single-cell chapter](../single-cell/#34-population-single-cell-eqtl-designs-and-power) |

For Asian populations, verified resources are fewer and smaller; they are listed in section 4.2.

### 1.6 Public datasets to practise on

Every file below was listed or opened in December 2026; the sizes are those the servers report.

| Dataset | Accession or path | What it is | Size | Good for |
|---|---|---|---|---|
| GTEx v8 single-tissue cis-eQTL | `GTEx_Analysis_v8_eQTL.tar` | Per-tissue `*.v8.egenes.txt.gz` (one row per tested gene, with `pval_beta` and `qval`) and `*.v8.signif_variant_gene_pairs.txt.gz`, 49 tissues | 1.56 GB tar | eGene counts, comparing tissues, reading a q-value column |
| GTEx v10 single-tissue cis-eQTL | `GTEx_Analysis_v10_eQTL.tar` | Newer GTEx release in the same bucket under `v10/` | 2.56 GB tar | Checking how eGene counts change with release |
| eQTL Catalogue, Geuvadis LCL gene expression | `QTS000013` / `QTD000110` | 445 lymphoblastoid cell-line samples, uniformly processed gene-level eQTLs; permutation results (release 7 path) and SuSiE credible sets (release 8 path) | `QTD000110.permuted.tsv.gz` 630 KB; `QTD000110.all.tsv.gz` 4.4 GB; release 8 `QTD000110.credible_sets.parquet` 9.7 MB | Gene-level permutation p-values; fine-mapping outputs without running SuSiE |
| Geuvadis chromosome 18 test set (tensorQTL repository) | `example/data/` in `broadinstitute/tensorqtl` | 445 samples, 19,836 genes (301 on chr18), 367,759 chr18 variants (GRCh38), 26 covariates | `.pgen` 24 MB, `.pvar` 28 MB, expression BED 28 MB | Running tensorQTL end to end on a laptop |
| GWAS Catalog `GCST90002232` | fasting glucose, [Chen et al. 2021](https://doi.org/10.1038/s41588-021-00852-9) | GWAS meta-analysis, 200,622 European-ancestry participants, 34,064,007 variants, GRCh37 | 477 MB (`*_buildGRCh37.tsv.gz`) | Outcome side of colocalisation or MR |

Paths. GTEx: `https://storage.googleapis.com/adult-gtex/bulk-qtl/v8/single-tissue-cis-qtl/` (the older `bulk-tissue-expression/v8/...` layout returned HTTP 404). eQTL Catalogue: `https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000013/QTD000110/` (release 7, tabix-indexed) and `https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/susie/QTS000013/QTD000110/` (release 8; the release 8 `r8/sumstats/` files are parquet and can be queried remotely, see the eQTL Catalogue data-access page). GWAS Catalog: `https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90002001-GCST90003000/GCST90002232/`. Raw Geuvadis RNA-seq (465 cell lines) is ArrayExpress `E-GEUV-1` ([Lappalainen et al. 2013](https://doi.org/10.1038/nature12531)). The OpenGWAS API (`api.opengwas.io`) answered its status request, but an unauthenticated study request returned no data, so the OpenGWAS-based `TwoSampleMR` route in section 3.5 is marked not executed.


## 2. Intermediate: the workflow

### 2.1 Pipeline

| Step | Tool | Why | Pitfall |
|---|---|---|---|
| 1. Genotypes | PLINK2, imputation panel matched to the cohort | Dosages for common variants (MAF at least 1% or a minor-allele-count floor) | Low-MAF variants with few carriers give unstable slopes; tests are dominated by outliers |
| 2. Expression or other phenotype | Salmon/STAR counts, TMM or size-factor scaling, then inverse-normal transform | Stable, comparable scale | Using TPM in a count model; skipping the per-gene rank transform |
| 3. Filter features | Expression thresholds (for example at least 6 reads and 0.1 TPM in at least 20% of samples; thresholds vary by study) | Remove genes with too little signal to test | Different filters make results non-comparable across studies |
| 4. Hidden factors | PEER ([Stegle et al. 2012](https://doi.org/10.1038/nprot.2011.457)) or principal components of expression | Remove batch, cell-composition and technical variation | Too many factors absorb real signal; PEER factors correlated with genotype can remove true eQTLs |
| 5. Known covariates | Genotype PCs (ancestry), sex, genotyping or sequencing batch, age, estimated cell proportions | Control confounding | Cell-type proportions are mediators of some effects; adjusting removes them |
| 6. Cis mapping | tensorQTL, FastQTL, QTLtools ([Delaneau et al. 2017](https://doi.org/10.1038/ncomms15452)) | Fast regression for every gene–SNP pair within 1 Mb of the TSS | Permutation schemes must keep covariates fixed and permute phenotypes only |
| 7. Gene-level significance | Permutation p-value or beta approximation, then Storey q-values | eGene list at FDR 5% | Forgetting the multiple-testing correction across genes, not just across SNPs |
| 8. Independent signals | Forward–backward conditional analysis (tensorQTL `cis_independent`) | Allelic heterogeneity | Each round needs a fresh nominal threshold per gene |
| 9. Fine-mapping | SuSiE (section 3.1) | Credible sets | LD reference must match the QTL sample |
| 10. Integrate with GWAS | coloc, SMR, TWAS, MR (section 3) | Link to disease | Ancestry mismatch, LD confounding |

**Covariates in practice.** GTEx v8 modelled each tissue with genotype principal components, sex, sequencing platform and protocol, and a number of PEER factors that increased with tissue sample size ([GTEx Consortium 2020](https://doi.org/10.1126/science.aaz1776)). As a rule, add factors while the number of eGenes keeps rising, and stop when it plateaus; always include genotype PCs even when the cohort looks homogeneous, because subtle structure creates false eQTLs at variants whose frequency differs by sub-population.

### 2.2 Cis and trans in the pipeline

Cis mapping is run per gene over a window and uses the permutation scheme above. **Trans mapping** tests all variants against all genes; the test count is roughly $10^6 \times 2 \times 10^4 = 2 \times 10^{10}$, so a Bonferroni threshold is about $0.05/(2 \times 10^{10}) = 2.5 \times 10^{-12}$, and trans analyses restrict the variants (for example to GWAS lead variants) to keep power. A trans signal is more believable when it is mediated by a cis-eQTL gene, replicates in single cells, or is not explained by a change in cell proportions ([Võsa et al. 2021](https://doi.org/10.1038/s41588-021-00913-z)).

### 2.3 Worked example: Storey q-values for eGenes

The beta-approximated gene-level p-values (one per gene) are the input. Suppose ten genes give $p = 0.0002, 0.0009, 0.004, 0.012, 0.03, 0.2, 0.35, 0.5, 0.7, 0.9$. Benjamini–Hochberg (BH) assumes every gene is null; Storey's q-value ([Storey & Tibshirani 2003](https://doi.org/10.1073/pnas.1530509100)) first estimates the **null proportion** $\pi_0$ from the flat right-hand part of the p-value histogram:

$$
\hat\pi_0(\lambda) = \frac{\#\{p_i \gt \lambda\}}{m\,(1 - \lambda)} .
$$

> **Worked example: q-values.** With $\lambda = 0.5$, two of the ten p-values (0.7 and 0.9) exceed 0.5, so $\hat\pi_0 = 2/(10 \times 0.5) = 0.4$. The q-value of the $i$-th smallest p-value is $\hat\pi_0\, m\, p_{(i)}/i$, made monotone from the largest p-value downwards:
>
> | Rank $i$ | $p_{(i)}$ | BH adjusted | Storey $q$ ($\hat\pi_0 = 0.4$) |
> |---|---|---|---|
> | 1 | 0.0002 | 0.0020 | 0.0008 |
> | 2 | 0.0009 | 0.0045 | 0.0018 |
> | 3 | 0.004 | 0.0133 | 0.0053 |
> | 4 | 0.012 | 0.030 | 0.012 |
> | 5 | 0.03 | 0.060 | 0.024 |
>
> At FDR 5% BH reports four eGenes and Storey five. The extra gene comes entirely from the estimate $\hat\pi_0 = 0.4$, which says that 40% of tested genes are null; that estimate is itself uncertain with ten genes (the numbers are illustrative), but with 20,000 genes it is stable. GTEx called eGenes at a q-value of at most 0.05, then set a per-gene nominal p-value threshold that corresponds to that FDR for declaring significant variant–gene pairs ([GTEx Consortium 2020](https://doi.org/10.1126/science.aaz1776)).

### 2.4 Conditional and independent signals

Many eGenes have more than one independent cis-eQTL. In the **forward–backward** scheme, the lead variant is added as a covariate, the window is re-scanned against a gene-specific significance threshold, and the next signal is added; a backward step then re-tests each earlier signal conditional on all the others. The signals are called by rank (primary, secondary, ...). Conditional analysis is a heuristic that depends on exact LD; fine-mapping (section 3.1) treats the same question probabilistically. See the [GWAS chapter](../genetic-variation/#31-from-loci-to-independent-signals) for conditional analysis from summary statistics.

### 2.5 QC and decision rules

- **Sample size.** Cis-eQTL discovery rises steadily with sample size and has not plateaued even at tens of thousands of blood samples; a few tens of donors detect only the largest effects. Do not compare eGene counts across tissues without matching sample size.
- **Genomic inflation and calibration.** Plot the QQ plot of nominal p-values; calibrate gene-level p-values with permutations rather than relying on the parametric t-test alone.
- **Sample identity.** Check that genotype and expression belong to the same person (for example with variant calls from RNA-seq); mislabels reduce power silently.
- **Replication.** Replicate in an independent cohort or tissue; check that the effect direction agrees and that $\pi_1$ (the share of discovery eGenes that are real in the replication set) is high.
- **Allelic fold change.** Report effect sizes as allelic fold change (aFC) from the log2 ratio of expression between alleles rather than the slope of a rank-transformed phenotype, when the effect size matters (for example in MR).

### 2.6 Pitfalls

- **LD is not causality.** The lead eQTL may sit in LD with the causal variant; fine-mapping is the step that quantifies this.
- **Tissue and cell-type mismatch.** A QTL in blood may not exist in brain, and a bulk-blood QTL may reflect cell-composition differences.
- **Reference mismatch.** The LD in a European reference does not describe LD in an Asian or African cohort; this matters in every method that uses summary statistics (SuSiE-RSS, coloc-SuSiE, FUSION, SMR).
- **Mapping bias.** Reads carrying the alternative allele map less well and can produce false eQTLs; use WASP-style filtering or an alt-aware reference.
- **Probe and epitope effects.** Variants inside a microarray probe, a CpG probe or a protein's binding region change the measurement without changing the biology (section 3.7).

### 2.7 Try it on real data

Two small exercises: reading a published eGene list (no model fitting), then running a cis-eQTL scan yourself.

**A. GTEx v8 whole blood: how many eGenes?** The tar holds every tissue; extract only the two whole-blood files.

```bash
mkdir -p gtex_v8 && cd gtex_v8
curl -O https://storage.googleapis.com/adult-gtex/bulk-qtl/v8/single-tissue-cis-qtl/GTEx_Analysis_v8_eQTL.tar   # 1.56 GB
tar -xf GTEx_Analysis_v8_eQTL.tar \
  GTEx_Analysis_v8_eQTL/Whole_Blood.v8.egenes.txt.gz \
  GTEx_Analysis_v8_eQTL/Whole_Blood.v8.signif_variant_gene_pairs.txt.gz
python3 -c "
import pandas as pd
eg = pd.read_csv('GTEx_Analysis_v8_eQTL/Whole_Blood.v8.egenes.txt.gz', sep='\t')
print(len(eg), (eg['qval'] < 0.05).sum())"
```

Sanity check: the file has 20,315 tested genes and 12,360 with `qval` below 0.05 (checked December 2026). The download takes minutes on a normal connection; the rest is seconds.

**B. Geuvadis chromosome 18 with tensorQTL.** Dataset: the Geuvadis lymphoblastoid cell-line RNA-seq from 445 individuals with matching genotypes, as repackaged in the tensorQTL repository (the repository states that these files are for testing only, with no QC applied). Raw reads are ArrayExpress `E-GEUV-1`. Download:

```bash
B=https://raw.githubusercontent.com/broadinstitute/tensorqtl/master/example/data
P=GEUVADIS.445_samples.GRCh38.20170504.maf01.filtered.nodup.chr18
mkdir -p geuv && cd geuv
for f in $P.pgen $P.pvar $P.psam GEUVADIS.445_samples.expression.bed.gz GEUVADIS.445_samples.covariates.txt; do
  curl -sLO $B/$f; done                       # about 80 MB in total
```

Environment tested here: Python 3.13, `tensorqtl` 1.0.10, torch 2.15 (CPU build), pandas 2.3.3, numpy 2.2.6, on 2 shared CPU cores and 7 GB of memory, no GPU. Two installation traps were met: `tensorqtl` imports `pandas_plink` at start-up without installing it, and with pandas 3.x its BED reader failed the "positions must be sorted" assertion, so pin pandas below 3.

```bash
python3 -m venv qtl && source qtl/bin/activate
pip install torch --index-url https://download.pytorch.org/whl/cpu
pip install tensorqtl pandas-plink "pandas<3" "numpy<2.3"
```

Cis mapping with permutations on 30 chr18 genes (all 301 genes work the same way; the subset keeps the run short):

```python
import numpy as np, pandas as pd, tensorqtl
from tensorqtl import pgen, cis

P = "GEUVADIS.445_samples.GRCh38.20170504.maf01.filtered.nodup.chr18"
ph, pos = tensorqtl.read_phenotype_bed("GEUVADIS.445_samples.expression.bed.gz")
cov = pd.read_csv("GEUVADIS.445_samples.covariates.txt", sep="\t", index_col=0).T   # samples x covariates
pgr = pgen.PgenReader(P)
gt, var = pgr.load_genotypes(), pgr.variant_df

ids = pos.index[pos["chr"] == "chr18"][:30]            # drop [:30] for all 301 genes
cis_df = cis.map_cis(gt, var, ph.loc[ids], pos.loc[ids],
                     covariates_df=cov, nperm=1000, seed=123456)

# Storey q-values (section 2.3), lambda = 0.85; only meaningful when all genes are tested
p = cis_df["pval_beta"].to_numpy(); m = len(p)
pi0 = min(1.0, (p > 0.85).sum() / (m * 0.15))
o = np.argsort(p); q = np.empty(m)
q[o] = np.minimum(1.0, np.minimum.accumulate((pi0 * m * p[o] / np.arange(1, m + 1))[::-1])[::-1])
cis_df["qval"] = q
print(cis_df.sort_values("pval_nominal").head(3)[["variant_id", "slope", "pval_nominal", "pval_perm", "pval_beta", "qval"]])
```

Run time and memory: the permutation step took 1.8 min for 30 genes at `nperm=1000` (127 s including loading the genotype matrix); all 301 genes would take about 20 min on the same machine (extrapolated, not run), and the default `nperm=10000` roughly ten times longer on CPU. Peak memory was not measured; the run fitted in 7 GB. On a GPU the scan is far faster. tensorQTL's own `post.calculate_qvalues` needs R, the `qvalue` package and `rpy2`, which is why the snippet above computes the same quantity directly.

Sanity checks: `cis_df` has 30 rows and 16 columns; the strongest signal is `ENSG00000263006.6` with `chr18_112535_G_A_b38` (slope 0.73, nominal p = 4e-44); its permutation p-value is 0.000999, which is the floor $1/(1000+1)$ for 1,000 permutations (section 1.4), and the beta-approximated p-value (2e-37) is what resolves it further. In this subset 20 of 30 genes have a beta-approximated p-value below 0.05.

**C. Covariates: principal components instead of PEER.** The test set ships 26 covariates (5 genotype PCs, 20 inferred expression factors, sex). To build your own expression PCs from the same matrix:

```python
import numpy as np, pandas as pd
bed = pd.read_csv("GEUVADIS.445_samples.expression.bed.gz", sep="\t", index_col=3)
expr = bed.drop(columns=["#chr", "start", "end"])                    # genes x samples
Z = expr.sub(expr.mean(axis=1), axis=0).div(expr.std(axis=1), axis=0)
u, s, vt = np.linalg.svd(Z.values, full_matrices=False)
print((s**2 / (s**2).sum())[:5].round(3), ((s**2) / (s**2).sum())[:10].sum().round(3))
pcs = pd.DataFrame(vt[:10].T, index=expr.columns, columns=[f"expPC{i+1}" for i in range(10)])
```

Sanity check: the first five PCs explain 11.5, 8.8, 7.6, 4.8 and 4.4% of the variance and the first ten explain 50.5%; `expPC1` correlates at $|r| = 0.9998$ with the shipped `InferredCov1`, so the shipped factors are essentially expression PCs. Append the first few `pcs` columns to `cov` and re-run section B; stop adding when the eGene count stops rising (section 2.1). PEER itself is distributed as a C++/R package and was not run here.

## 3. Advanced

### 3.1 Fine-mapping a QTL with SuSiE

Fine-mapping assigns each variant in a locus a **posterior inclusion probability** (PIP), the probability that it is causal. Under a single-causal-variant assumption, the PIP is the variant's Bayes factor divided by the sum over the locus. Wakefield's approximate Bayes factor ([Wakefield 2009](https://doi.org/10.1002/gepi.20359)) needs the estimated effect $\hat\beta$, its standard error ($V = \mathrm{SE}^2$, $z = \hat\beta/\mathrm{SE}$) and a prior effect variance $W$:

$$
\mathrm{ABF}_i = \sqrt{\frac{V_i}{V_i + W}}\;\exp\!\left(\frac{z_i^2\,W}{2(V_i + W)}\right), \qquad
\mathrm{PIP}_i = \frac{\mathrm{ABF}_i}{\sum_j \mathrm{ABF}_j}.
$$

The GWAS chapter derives the same formula ([fine-mapping](../genetic-variation/#32-fine-mapping)); here the focus is the eQTL setting.

> **Worked example: single-effect ABF and credible set.** Five SNPs in a cis window, each with $\mathrm{SE} = 0.05$ ($V = 0.0025$) and a prior standard deviation of 0.15 for the effect ($W = 0.0225$), with z-scores 5.2, 5.9, 6.3, 3.1, 2.0.
>
> For SNP 3 ($z = 6.3$): $\sqrt{V/(V+W)} = \sqrt{0.0025/0.025} = 0.316$; the exponent is $39.69 \times 0.0225/(2 \times 0.025) = 17.86$, so $\mathrm{ABF} = 0.316 \times e^{17.86} = 1.81 \times 10^7$. The same steps give $2.01 \times 10^6$ for SNP 2, $6.09 \times 10^4$ for SNP 1, 23.9 for SNP 4 and 1.9 for SNP 5. Because $V$ is the same for all SNPs, the ABF ratio of two SNPs is $\exp\!\big(0.45\,(z_i^2 - z_j^2)\big)$: a z-score difference of only 0.4 (6.3 against 5.9) already means a factor $e^{0.45 \times 4.88} = 9.0$.
>
> The sum is $2.01 \times 10^7$, so PIPs are 0.003, 0.100, 0.897, about $10^{-6}$ and about $10^{-7}$. Sorting by PIP and adding until the total reaches 0.95: SNP 3 gives 0.897, adding SNP 2 gives 0.997. The 95% credible set is {SNP 2, SNP 3}: the lead SNP (SNP 3) has a 90% chance of being the causal one, not 100%.

A single-effect model is wrong whenever a gene has two independent signals. **SuSiE** ([Wang et al. 2020](https://doi.org/10.1111/rssb.12388)) models the trait as a sum of $L$ single effects, each with its own posterior over variants, and so returns up to $L$ credible sets and a combined PIP per variant. Each single effect is fitted in turn by iterative Bayesian stepwise selection. **SuSiE-RSS** ([Zou et al. 2022](https://doi.org/10.1371/journal.pgen.1010299)) takes z-scores and an LD matrix as input, which makes it usable on published summary statistics. Reading a SuSiE output:

- A **credible set** is reported only if its **purity** (the minimum absolute correlation among its variants) is high enough, conventionally at least 0.5; low purity indicates a set of unrelated variants and should be ignored.
- A set with one variant at PIP above 0.9 is a precise result; a set of 50 variants in tight LD cannot be resolved with these data, however significant the locus.
- Run the SuSiE-RSS consistency check between z-scores and the LD matrix before trusting sets; an inconsistent LD panel (wrong ancestry, wrong build, different imputation) produces confident but wrong sets ([GWAS chapter](../genetic-variation/#32-fine-mapping)).

**Run it (R, `susieR` 0.12.35, executed).** The package ships `N3finemapping`, a simulated locus of 574 individuals and 1,001 variants with three causal variants (403, 653, 773). The summary-statistic route is the one used for published QTL and GWAS data:

```r
library(susieR)
data(N3finemapping)
X <- N3finemapping$X; Y <- N3finemapping$Y
ss  <- univariate_regression(X, Y[, 1])          # per-variant beta and s.e.
z   <- ss$betahat / ss$sebetahat
R   <- cor(X)                                    # LD matrix; here from the same sample
fit <- susie_rss(z, R, n = nrow(X), L = 10)
summary(fit)$cs                                  # credible sets with purity (cs_min_r2)
susie_get_cs(fit, Xcorr = R)$purity
cons <- kriging_rss(z, R, n = nrow(X))           # z-score versus LD consistency check
```

Result: three credible sets, {653} (one variant, the causal one), {773, 777} (contains causal 773) and a 30-variant set containing causal 403 (minimum pairwise $r^2$ 0.69); the sets recover all three causal variants and the 30-variant set shows what weak resolution looks like. `kriging_rss` returns a plot and the conditional distribution of each z-score given the others; large outliers there are the usual sign of an LD panel that does not match the data. About 40 s including start-up on a shared 2-core machine.

For a real QTL, the eQTL Catalogue release 8 already provides SuSiE output. Download `https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/susie/QTS000013/QTD000110/QTD000110.credible_sets.parquet` (9.7 MB) and read it (executed):

```python
import pandas as pd
cs = pd.read_parquet("QTD000110.credible_sets.parquet")      # 206,092 rows: one per variant per credible set
sets = cs.drop_duplicates(["molecular_trait_id", "cs_id"])
print(len(sets), sets["molecular_trait_id"].nunique(), (sets["cs_size"] == 1).sum(), sets["cs_size"].median())
# 10,510 credible sets in 7,013 genes; 2,378 sets hold a single variant; median set size 5
```

Columns include `variant`, `rsid`, `pip`, `cs_id`, `cs_size` and `cs_min_r2`.

For eQTL data specifically, [Zhang et al. 2024](https://doi.org/10.1371/journal.pgen.1010929) integrate expression QTLs with SuSiE-based fine-mapping, and a *preprint* (fSuSiE) extends SuSiE to fine-map QTLs from genome-scale molecular profiles ([Denault et al. 2025](https://doi.org/10.1101/2025.08.17.670732), *preprint*). The eQTL Catalogue 2023 release provides 1.7 million fine-mapped associations.

### 3.2 Colocalisation

GWAS and QTL signals at one locus can overlap for two reasons: one causal variant drives both (the exciting case), or two different causal variants sit near each other in LD (a coincidence that gives no mechanistic link). **Colocalisation** distinguishes these. The coloc method ([Giambartolomei et al. 2014](https://doi.org/10.1371/journal.pgen.1004383)) uses the Wakefield ABFs of both traits in the same region and five hypotheses:

| Hypothesis | Meaning |
|---|---|
| H0 | No causal variant for either trait |
| H1 | A causal variant for trait 1 only |
| H2 | A causal variant for trait 2 only |
| H3 | Both traits have causal variants, but **different** ones |
| H4 | Both traits share **one** causal variant |

Three prior probabilities (per variant, in the region) are needed: $p_1$ (the variant is causal for trait 1 only), $p_2$ (trait 2 only), and $p_{12}$ (both). The coloc defaults are $p_1 = p_2 = 10^{-4}$ and $p_{12} = 10^{-5}$: a variant is a priori 10 times less likely to be shared than to affect one trait. With the per-variant ABFs and sums

$$
S_1 = \sum_i \mathrm{ABF}_{1i}, \quad S_2 = \sum_i \mathrm{ABF}_{2i}, \quad S_{12} = \sum_i \mathrm{ABF}_{1i}\,\mathrm{ABF}_{2i},
$$

the (unnormalised) support for each hypothesis, relative to H0 = 1, is

$$
\mathrm{H1} = p_1 S_1, \quad \mathrm{H2} = p_2 S_2, \quad \mathrm{H3} = p_1 p_2\,(S_1 S_2 - S_{12}), \quad \mathrm{H4} = p_{12} S_{12},
$$

and each posterior is the value divided by the sum of all five.

> **Worked example: coloc with five SNPs (illustrative).** Trait 1 is a GWAS ($\mathrm{SE} = 0.05$), trait 2 an eQTL ($\mathrm{SE} = 0.04$), with prior $W = 0.0225$ for both and the default priors. z-scores:
>
> | SNP | 1 | 2 | 3 | 4 | 5 |
> |---|---|---|---|---|---|
> | $z$ GWAS | 5.5 | 6.0 | 6.4 | 3.0 | 2.0 |
> | $z$ eQTL | 4.8 | 5.5 | 5.1 | 2.2 | 1.5 |
> | $\mathrm{ABF}_1$ | $2.6 \times 10^5$ | $3.4 \times 10^6$ | $3.2 \times 10^7$ | 18.2 | 1.9 |
> | $\mathrm{ABF}_2$ | $1.2 \times 10^4$ | $3.5 \times 10^5$ | $4.8 \times 10^4$ | 2.5 | 0.74 |
>
> The sums are $S_1 = 3.57 \times 10^7$, $S_2 = 4.10 \times 10^5$ and $S_{12} = 2.75 \times 10^{12}$ (almost all from SNPs 2 and 3, where both traits are strong). Then H1 $= 10^{-4} \times 3.57 \times 10^7 = 3{,}567$; H2 $= 41$; H3 $= 10^{-8} \times (1.46 \times 10^{13} - 2.75 \times 10^{12}) = 1.19 \times 10^5$; H4 $= 10^{-5} \times 2.75 \times 10^{12} = 2.75 \times 10^7$. With H0 = 1 the total is $2.76 \times 10^7$, and the posteriors are
>
> $$\mathrm{PP.H4} = 0.9956, \quad \mathrm{PP.H3} = 0.0043, \quad \mathrm{PP.H1} = 1.3 \times 10^{-4}, \quad \mathrm{PP.H0} \approx 0 .$$
>
> PP.H4 is well above the usual 0.8 threshold: both traits share a causal variant. **Contrast:** keep the GWAS z-scores but move the eQTL peak to SNP 4 and 5 (eQTL z-scores 1.5, 2.0, 2.2, 4.8, 5.5, so the eQTL is strongest at SNP 5). Now $S_{12}$ falls to $8.6 \times 10^7$ and PP.H3 $= 0.967$, PP.H4 $= 0.006$: two distinct signals, no colocalisation. **Prior sensitivity:** with the same data, lowering $p_{12}$ to $10^{-6}$ gives PP.H4 $= 0.957$, and $p_{12} = 10^{-7}$ gives PP.H4 $= 0.692$ and PP.H3 $= 0.299$. A conclusion that changes with $p_{12}$ is fragile; report PP.H4 across a range of $p_{12}$.

Fig. 16.1 shows the two scenarios and the prior sensitivity side by side.

{{< figure src="images/guide/g16_coloc.png" caption="**Fig. 16.1 | Colocalisation separates a shared causal variant from two nearby ones.** Illustrative five-SNP locus from the worked example: GWAS (s.e. 0.05) and eQTL (s.e. 0.04) *z*-scores, Wakefield approximate Bayes factors with prior variance *W* = 0.0225, coloc priors *p*₁ = *p*₂ = 10⁻⁴. **a**, Both traits peak at SNPs 2 and 3: PP.H4 = 0.996. **b**, Same GWAS, eQTL peak moved to SNP 5: PP.H3 = 0.967, two distinct signals. **c**, Posterior for the data in **a** as the prior *p*₁₂ falls from 10⁻⁵ to 10⁻⁷; dashed line, the usual 0.8 threshold. Values computed from the formulas in the text." >}}

**Conditions and limits.** coloc assumes at most one causal variant per trait per region and that the two datasets are independent samples. Where there are several signals, either condition on the others (conditional and masking approaches) or use **coloc-SuSiE** ([Wallace 2021](https://doi.org/10.1371/journal.pgen.1009440)), which fits SuSiE to each trait, then colocalises every pair of credible sets; this lets two of five signals colocalise while the other three do not. A high PP.H3 means "different causal variants", not "no effect". A low PP.H4 with high PP.H1 can simply mean the QTL data were underpowered or measured in the wrong cell type. Variant-specific priors ([Pullin et al. 2025](https://doi.org/10.1371/journal.pgen.1011697)) and design choices are being examined: a large evaluation of eQTL–GWAS colocalisation found that a "colocalisation gap" persists (roughly 50% of GWAS peaks in Open Targets and 34% in immune-mediated disease GWAS colocalised) and that more than half of colocalisations occurred in only one cell type ([Reales et al. 2026](https://doi.org/10.1371/journal.pgen.1012141)), which argues for cell-type-resolved QTL data.

**Run it (R, `coloc` 5.2.3, executed).** The package ships `coloc_test_data` (four simulated 500-SNP datasets with LD matrices). Single-variant `coloc.abf` on D1 and D2, then SuSiE-based colocalisation on D3 and D4 (two signals per trait):

```r
library(coloc)
data(coloc_test_data); attach(coloc_test_data)
res <- coloc.abf(dataset1 = D1, dataset2 = D2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5)
round(res$summary, 4)            # PP.H4.abf = 0.999: one shared causal variant
S3 <- runsusie(D3); S4 <- runsusie(D4)
coloc.susie(S3, S4)$summary      # one row per pair of credible sets
```

Output: PP.H4 = 0.999 for D1 versus D2. For D3 versus D4 the pair (s105, s105) has PP.H4 = 0.999 and the pair (s89, s105) has PP.H3 = 0.963, so one of the signals is shared and the other is not.

For real data each dataset is a list of per-variant `beta`, `varbeta` (the squared standard error), `snp`, `type` (`"quant"` or `"cc"`), `N` and `MAF`; the helper `check_dataset()` flags missing fields. The GWAS side can be cut out of the Catalog file with `awk`; below is a 400 kb window around *GCK* in fasting glucose (executed: 4,466 variants, lead variant 7:44,255,643 on GRCh37, $p = 2.7 \times 10^{-174}$). The eQTL Catalogue is on GRCh38 and this file has no rsIDs, so lift one side over and match on position and alleles before calling `coloc.abf`; that step was not run here.

```bash
curl -sL https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90002001-GCST90003000/GCST90002232/GCST90002232_buildGRCh37.tsv.gz \
  | zcat | awk -F'\t' 'NR==1 || ($1==7 && $2>=44000000 && $2<=44400000)' > glucose_gck.tsv    # about 2 min
```


### 3.3 SMR and HEIDI

**Summary-data-based Mendelian randomisation** (SMR; [Zhu et al. 2016](https://doi.org/10.1038/ng.3538)) tests whether the effect of a top cis-eQTL on a trait is consistent with being mediated by the gene's expression. It uses the QTL effect of the top cis variant $z$ on expression $x$ ($b_{zx}$) and on the trait $y$ ($b_{zy}$): the SMR effect is the ratio $b_{xy} = b_{zy}/b_{zx}$, and the test statistic combines the two z-scores:

$$
T_{\mathrm{SMR}} = \frac{z_{zx}^2\, z_{zy}^2}{z_{zx}^2 + z_{zy}^2} \sim \chi^2_1 .
$$

> **Worked example: SMR statistic.** The top cis-eQTL has $z_{zx} = 6.0$ for expression and $z_{zy} = 4.5$ for the trait. Then $T_{\mathrm{SMR}} = (36 \times 20.25)/(36 + 20.25) = 729/56.25 = 12.96$, $P = 3.2 \times 10^{-4}$. If the eQTL slope is 0.5 SD per allele and the trait slope is 0.10 (log-odds), the ratio is $b_{xy} = 0.10/0.50 = 0.20$ log-odds per SD of expression. This is only a significant association between a gene's expression and the trait through one SNP; it does not yet separate causality from LD.

**HEIDI** (heterogeneity in dependent instruments) addresses that separation. If the same causal variant drives both traits, then every SNP in the region (weighted by its LD with the top SNP) should give the same ratio $b_{xy}$. HEIDI tests whether the ratios from other SNPs differ from the top SNP's; a small HEIDI p-value (below about 0.05) means the ratios disagree, which suggests two distinct variants in LD (a "linkage" model rather than causality or pleiotropy). Pass criterion: significant $P_{\mathrm{SMR}}$ and non-significant $P_{\mathrm{HEIDI}}$. SMR is a form of colocalisation with strong single-signal assumptions; it is fast and works from public summary data, but it needs an LD reference that matches the data, and it cannot distinguish pleiotropy (one variant, two genes) from causality (variant → gene → trait).

**Run it (SMR, command line, not executed here).** SMR reads PLINK genotypes for LD (`--bfile`), a GWAS file in the `.ma` format (tab-separated header `SNP A1 A2 freq b se p n`) and the eQTL data in SMR's own binary BESD format, which is a set of three files with a common prefix: `.besd` (effects), `.esi` (variant annotation) and `.epi` (gene or probe annotation). Pre-built BESD files for blood and GTEx tissues are used in published SMR analyses and are distributed by the SMR authors (their download page could not be opened while this page was prepared, so check the SMR site for current links); flat-file conversion is done with `--make-besd` (see the SMR manual for the input layouts).

```bash
# not executed here: needs the SMR binary and a BESD prefix (Whole_Blood.besd/.esi/.epi)
smr --beqtl-summary Whole_Blood --query 5.0e-8 --snp rs123                  # look inside a BESD file
smr --bfile ref_EUR --gwas-summary mygwas.ma --beqtl-summary Whole_Blood \
    --out smr_wb --thread-num 8                                            # SMR and HEIDI for every probe
```

The output table (`smr_wb.smr`) reports the SMR p-value and the HEIDI p-value per gene; apply the pass rule from the text (significant SMR after multiple-testing correction, HEIDI p above 0.05). Use an LD reference of the same ancestry as the GWAS.


### 3.4 TWAS: PrediXcan and FUSION

A **transcriptome-wide association study** (TWAS) tests the association between a gene's *genetically predicted* expression and a trait. Two steps: (i) on a reference panel with genotype and expression (GTEx, for example) learn **weights** $w_j$ for the SNPs in a gene's cis window, so that expression is approximately $\sum_j w_j x_j$; (ii) in a GWAS, combine these weights with each SNP's association z-score. PrediXcan ([Gamazon et al. 2015](https://doi.org/10.1038/ng.3367)) uses an elastic-net penalised regression for the weights and individual-level genotypes; FUSION ([Gusev et al. 2016](https://doi.org/10.1038/ng.3506)) works from summary statistics and chooses among several predictors (BLUP, LASSO, elastic net, BSLMM, best single eQTL) by cross-validation; S-PrediXcan ([Barbeira et al. 2018](https://doi.org/10.1038/s41467-018-03621-1)) is the summary-statistic version of PrediXcan across GTEx tissues. The summary-statistics form for a gene is

$$
z_{\mathrm{TWAS}} = \frac{\mathbf{w}^{\top}\mathbf{z}}{\sqrt{\mathbf{w}^{\top} R\, \mathbf{w}}},
$$

where $\mathbf{z}$ holds the GWAS z-scores of the SNPs, and $R$ is their LD (correlation) matrix from a reference panel. The denominator is the standard deviation of $\mathbf{w}^{\top}\mathbf{z}$ under the null, and it is the term that accounts for LD.

> **Worked example: a TWAS z-score from weights, z-scores and LD.** Three SNPs with weights $\mathbf{w} = (0.40, -0.10, 0.25)$, GWAS z-scores $\mathbf{z} = (4.0, 3.2, 3.5)$ and LD matrix
>
> $$R = \begin{pmatrix} 1 & 0.6 & 0.3 \\ 0.6 & 1 & 0.5 \\ 0.3 & 0.5 & 1 \end{pmatrix}.$$
>
> Numerator: $\mathbf{w}^{\top}\mathbf{z} = 0.40 \times 4.0 - 0.10 \times 3.2 + 0.25 \times 3.5 = 1.60 - 0.32 + 0.875 = 2.155$.
> Denominator: $\mathbf{w}^{\top}R\,\mathbf{w} = (0.16 + 0.01 + 0.0625) + 2\,[0.40 \times (-0.10) \times 0.6 + 0.40 \times 0.25 \times 0.3 + (-0.10) \times 0.25 \times 0.5] = 0.2325 + 2 \times (-0.0065) = 0.2195$, whose square root is 0.4685.
> $z_{\mathrm{TWAS}} = 2.155/0.4685 = 4.60$, $P = 4.2 \times 10^{-6}$. With about 10,000 genes tested, a Bonferroni threshold of $0.05/10{,}000 = 5 \times 10^{-6}$ is just met. If LD were ignored ($R = I$), the denominator would be $\sqrt{0.2325} = 0.482$ and $z = 4.47$: the LD-aware statistic differs because the second SNP's negative weight works against its positive correlation with the first.

**What a TWAS hit does and does not mean.** A TWAS identifies genes whose predicted expression is associated with a trait, but the association is also produced whenever a causal GWAS variant is in LD with an eQTL of a *neighbouring* gene, or when a gene's predictor includes variants that act through a different gene. [Wainberg et al. 2019](https://doi.org/10.1038/s41588-019-0385-z) discuss these opportunities and challenges; in practice TWAS hits are best read as candidate loci, with fine-mapping of the TWAS signals (for example FOCUS) used to separate neighbouring genes. Use TWAS for gene discovery in many tissues and SMR, coloc or MR to test causality. Prediction accuracy is limited by the eQTL sample size: keep only genes with a cross-validated prediction $R^2$ above a stated threshold, and report which tissue each hit is in.

### 3.5 Mendelian randomisation

**Mendelian randomisation** (MR) estimates the causal effect of an exposure (for example a protein level or an LDL-cholesterol concentration) on an outcome by using genetic variants as **instrumental variables** ([Davey Smith & Ebrahim 2003](https://doi.org/10.1093/ije/dyg070)). Genotype is assigned at conception and is largely independent of environment, so it plays the role of a natural randomisation. The variants must satisfy three assumptions:

1. **Relevance:** the variant is associated with the exposure (checked by the first-stage F-statistic, with $F \gt 10$ the usual rule of thumb).
2. **Independence:** the variant is not associated with confounders of the exposure–outcome relationship (population structure is the main threat; use ancestry-matched samples and PCs).
3. **Exclusion restriction:** the variant affects the outcome only through the exposure. Pleiotropy, when a variant acts on the outcome by another route, violates this and is the main problem in practice.

**Two-sample summary-data MR** needs the per-variant association with the exposure ($\hat\beta_{X}$, from a QTL study) and with the outcome ($\hat\beta_{Y}$, $\mathrm{SE}_{Y}$, from a GWAS). For one variant the **Wald ratio** is

$$
\hat\beta_{\mathrm{Wald}} = \frac{\hat\beta_{Y}}{\hat\beta_{X}}, \qquad \mathrm{SE} \approx \frac{\mathrm{SE}_{Y}}{|\hat\beta_{X}|},
$$

the second ignoring error in $\hat\beta_{X}$ (first-order approximation). With several variants, the **inverse-variance-weighted (IVW)** estimate ([Burgess et al. 2013](https://doi.org/10.1002/gepi.21758)) is a weighted average of the Wald ratios, with weights $\hat\beta_{X}^2/\mathrm{SE}_{Y}^2$:

$$
\hat\beta_{\mathrm{IVW}} = \frac{\sum_j \hat\beta_{Xj}\hat\beta_{Yj}/\mathrm{SE}_{Yj}^2}{\sum_j \hat\beta_{Xj}^2/\mathrm{SE}_{Yj}^2}, \qquad \mathrm{SE}(\hat\beta_{\mathrm{IVW}}) = \frac{1}{\sqrt{\sum_j \hat\beta_{Xj}^2/\mathrm{SE}_{Yj}^2}} .
$$

> **Worked example: Wald ratios and IVW (illustrative).** Four independent variants for exposure X (in SD units) and outcome Y:
>
> | Variant | $\hat\beta_X$ | $\hat\beta_Y$ | $\mathrm{SE}_Y$ | Wald ratio | SE (ratio) |
> |---|---|---|---|---|---|
> | 1 | 0.20 | 0.060 | 0.020 | 0.30 | 0.100 |
> | 2 | 0.15 | 0.036 | 0.020 | 0.24 | 0.133 |
> | 3 | 0.30 | 0.105 | 0.025 | 0.35 | 0.083 |
> | 4 | 0.10 | 0.034 | 0.015 | 0.34 | 0.150 |
>
> Numerator: $\sum \hat\beta_X \hat\beta_Y/\mathrm{SE}_Y^2 = 100 \times 0.30 + 56.25 \times 0.24 + 144 \times 0.35 + 44.4 \times 0.34 = 109.01$; denominator: $\sum \hat\beta_X^2/\mathrm{SE}_Y^2 = 100 + 56.25 + 144 + 44.4 = 344.69$. So $\hat\beta_{\mathrm{IVW}} = 109.01/344.69 = 0.316$, $\mathrm{SE} = 1/\sqrt{344.69} = 0.054$, $z = 5.87$. The weights (0.29, 0.16, 0.42, 0.13) are the shares of the denominator. A one-SD increase in X raises Y by 0.32 units. **Heterogeneity:** Cochran's $Q = \sum \big((\hat\beta_{Y} - \hat\beta_{\mathrm{IVW}}\hat\beta_X)/\mathrm{SE}_Y\big)^2 = 0.54$ on 3 degrees of freedom ($P = 0.91$): the four ratios are consistent, no sign of pleiotropy with this (low) power.

**Pleiotropy-robust estimators.**

- **MR-Egger** ([Bowden et al. 2015](https://doi.org/10.1093/ije/dyv080)) regresses $\hat\beta_Y$ on $\hat\beta_X$ with a free intercept; a non-zero intercept signals directional (average) pleiotropy and the slope is a causal estimate that remains valid under the INSIDE assumption (instrument strength independent of the direct effect). For the four variants above: intercept $-0.006$ (SE 0.025), slope 0.348 (SE 0.139). The intercept is consistent with zero, and the wide SE shows the cost of Egger regression: it needs many variants with varied strength, so four variants give little power.
- **Weighted median** ([Bowden et al. 2016](https://doi.org/10.1002/gepi.21965)) takes the weighted 50th percentile of the Wald ratios, with weights from their precision; it stays consistent if at most half of the weight comes from invalid instruments. For the table above the interpolated weighted median is 0.337.
- **MR-PRESSO** ([Verbanck et al. 2018](https://doi.org/10.1038/s41588-018-0099-7)) runs a global test of heterogeneity, detects individual outlier variants, removes them and tests the change in the estimate. It assumes that at least half of the instruments are valid and that the outliers are the pleiotropic ones.
- **Steiger filtering** ([Hemani et al. 2017](https://doi.org/10.1371/journal.pgen.1007081)) checks the **direction**: for a variant that acts on X which then acts on Y, the variance explained in X ($r^2_X$) should exceed that in Y ($r^2_Y$). For a variant with allele frequency 0.3 and $\hat\beta_X = 0.20$ SD, $r^2_X = 2 \times 0.3 \times 0.7 \times 0.2^2 = 0.0168$; under a causal effect of 0.3, $\hat\beta_Y = 0.06$ and $r^2_Y = 0.0015$. Since $r^2_X \gt r^2_Y$, the variant is oriented X → Y. Variants where $r^2_Y \gt r^2_X$ are removed, because they suggest reverse causation. The first-stage F-statistic for this variant at $n = 5{,}000$ is $0.0168 \times 4{,}998 / 0.9832 = 85$, well above 10.

Fig. 16.2 plots the four variants with the three slopes.

{{< figure src="images/guide/g16_mr.png" caption="**Fig. 16.2 | Four-variant Mendelian randomisation.** Illustrative data from the worked example. **a**, Variant–outcome against variant–exposure effects (bars, ±1 s.e.) with three slope estimates: inverse-variance weighted (IVW, through the origin, 0.316), MR-Egger (free intercept −0.006, slope 0.348) and weighted median (0.337). **b**, Wald ratio of each variant with its 95% interval (first-order s.e.), and the fixed-effect IVW estimate (0.316, 95% interval 0.21–0.42). Values computed from the example." >}}

**Other design points.** Report with STROBE-MR ([Skrivankova et al. 2021](https://doi.org/10.1136/bmj.n2233)); use cis-only instruments for a protein or expression exposure, which is the drug-target MR design ([Schmidt et al. 2020](https://doi.org/10.1038/s41467-020-16969-0)); use multivariable MR to separate correlated exposures; and pair MR with colocalisation, since a cis-MR result is only as good as its claim that the instrument is not in LD with a different causal variant. A review of MR assumptions, estimators and extensions is given by [Sanderson et al. 2022](https://doi.org/10.1038/s43586-021-00092-5).

**Run it (R, not executed here).** `MendelianRandomization` ships the LDL-cholesterol and coronary-disease summary data used in its own vignette (`ldlc`, `ldlcse`, `chdlodds`, `chdloddsse`), so the three estimators above can be reproduced without any download. Its dependency chain (`iterpc` and `arrangements`) did not build in the environment used for this page (December 2026), so the code is shown without output:

```r
library(MendelianRandomization)
obj <- mr_input(bx = ldlc, bxse = ldlcse, by = chdlodds, byse = chdloddsse)
mr_ivw(obj)                                # inverse-variance weighted
mr_egger(obj)                              # intercept = directional pleiotropy
mr_median(obj, weighting = "weighted")     # weighted median
```

With your own files, `TwoSampleMR` reads local summary statistics, harmonises alleles and runs the same estimators plus the Steiger direction test. The OpenGWAS route (`extract_instruments`, `extract_outcome_data`) needs an OpenGWAS API token and was not reachable without one in this environment:

```r
library(TwoSampleMR)
exp <- read_exposure_data("exposure.tsv", sep = "\t", snp_col = "SNP", beta_col = "beta", se_col = "se",
                          effect_allele_col = "A1", other_allele_col = "A2", eaf_col = "freq", pval_col = "p")
out <- read_outcome_data("outcome.tsv", sep = "\t", snp_col = "SNP", beta_col = "beta", se_col = "se",
                         effect_allele_col = "A1", other_allele_col = "A2", eaf_col = "freq", pval_col = "p")
dat <- harmonise_data(exp, out)
mr(dat, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
mr_heterogeneity(dat); mr_pleiotropy_test(dat); directionality_test(dat)   # Q, Egger intercept, Steiger
```

Restrict the exposure file to independent, genome-wide significant variants (clumped at $r^2 \lt 0.001$) before calling `harmonise_data`.


### 3.6 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Linear regression on normalised trait | Residuals approximately normal after rank transform; samples independent | cis and trans QTL discovery | tensorQTL, FastQTL, QTLtools, MatrixEQTL | Related samples need a mixed model; rank transform changes the effect scale |
| Permutation plus beta approximation | The min-p distribution is beta; LD and covariates are preserved by permuting phenotypes | Gene-level p-values in cis | FastQTL, tensorQTL | Needs enough permutations; less well calibrated for rare variants |
| Storey q-value | p-values from true nulls are uniform; $\pi_0$ estimable from the right tail | eGene FDR | qvalue (R), GTEx pipeline | Unstable with few features |
| Single-effect Bayes (Wakefield ABF) | One causal variant in the region; prior on effect size | PIP for a single signal | coloc, custom code | Fails with two or more signals |
| SuSiE and SuSiE-RSS | Sum of $L$ sparse single effects; LD from a matching panel | Multiple credible sets from individual or summary data | susieR | Wrong LD matrix gives confident errors |
| coloc ABF | One causal variant per trait; priors $p_1, p_2, p_{12}$ | Shared vs distinct causal variants | coloc | Sensitive to priors; independent samples needed |
| coloc-SuSiE | SuSiE credible sets are separate signals | Colocalisation with multiple signals | coloc (SuSiE mode) | Needs reliable LD and enough power to resolve signals |
| SMR and HEIDI | Top cis variant is the instrument; HEIDI tests for linkage | Gene prioritisation from summary data | SMR | Cannot separate causality from pleiotropy; one instrument per gene |
| TWAS (PrediXcan, FUSION) | Expression predicted from weights is a valid mediator | Gene discovery across tissues | FUSION, S-PrediXcan | Many false-positive neighbours; weights depend on reference ancestry |
| IVW MR | All instruments valid, or balanced pleiotropy | Causal effect with many instruments | TwoSampleMR, MendelianRandomization | Biased by directional pleiotropy |
| MR-Egger | INSIDE assumption | Directional pleiotropy test and correction | TwoSampleMR | Low power; sensitive to outliers and instrument strength |
| Weighted median | At least half of the weight is from valid instruments | Robust estimate | TwoSampleMR | Less precise than IVW |
| MR-PRESSO | Most instruments valid; outliers are pleiotropic | Outlier removal | MR-PRESSO | Needs many variants |
| Steiger directionality | Exposure explains more variance than outcome in valid instruments | Orientation of the effect | TwoSampleMR | Sensitive to measurement error |

**Which to choose.** To find the likely variant in a locus, use SuSiE with an LD matrix from the same sample. To ask whether a GWAS locus shares a signal with a QTL, use coloc with a range of $p_{12}$ values, or coloc-SuSiE when a locus has several signals. Use SMR/HEIDI to rank genes when you have only summary data and a good LD reference, TWAS for broad screening followed by fine-mapping, and MR when the question is about a causal effect of an exposure: choose IVW first, then show that MR-Egger, weighted median and MR-PRESSO agree in direction, and exclude variants failing Steiger filtering. For protein exposures use cis-pQTL instruments only and require colocalisation. No single method is sufficient; agreement across methods with different assumptions is what supports a causal claim.

### 3.7 Pitfalls that apply to every method

- **LD confounding.** A QTL and a GWAS variant in LD without sharing a causal variant produce a false "causal" gene in TWAS, SMR and cis-MR alike; coloc and fine-mapping are the controls.
- **Pleiotropy.** Vertical pleiotropy (the variant acts through the exposure) is fine; horizontal pleiotropy is not. Trans-pQTLs and variants near genes in a pathway are often horizontally pleiotropic; ABO and the HLA region are well-known examples in the plasma proteome ([Sun et al. 2023](https://doi.org/10.1038/s41586-023-06592-6) reported long-range effects of ABO and FUT2).
- **Ancestry mismatch of the LD reference.** SuSiE-RSS, coloc-SuSiE, SMR and FUSION need LD that reflects the ancestry of the summary statistics; a European panel applied to an East Asian GWAS changes which variants appear correlated and can swap the lead variant. Prefer in-sample LD or a reference from the same population.
- **Winner's curse.** Selecting instruments by significance in the same sample used to estimate their effect on the exposure overstates effects ($\hat\beta_X$), so the Wald ratio is biased towards zero; select instruments in one sample and estimate in a second ([Jiang et al. 2022](https://doi.org/10.1093/ije/dyac233) examine its empirical impact).
- **Sample overlap.** When the exposure and outcome GWAS share participants, IVW is biased towards the observational (confounded) association, and the bias grows as instruments weaken ([Burgess et al. 2016](https://doi.org/10.1002/gepi.21998)). Use non-overlapping samples or methods that model the overlap.
- **Weak instruments.** An $F$ below 10 biases two-sample MR towards the null and makes Egger estimates unreliable.
- **Measurement artefacts in pQTL.** Variants in or near the epitope or aptamer binding region change the assay signal without changing protein abundance; a cis-pQTL at a missense variant needs confirmation with a second assay platform or mass spectrometry.
- **Tissue and cell-type mismatch.** MR and coloc with the wrong tissue yield false negatives; with bulk tissue they confound cell composition and regulation.
- **Reverse causation and selection.** Steiger filtering helps with the first; case–control or collider selection bias in the outcome GWAS needs its own check.

## 4. Future directions (2024–2026)

### 4.1 Research directions

- **Cell-type and context resolution.** Population single-cell eQTL cohorts (OneK1K, and the Asian Immune Diversity Atlas, section 4.2) show that many regulatory effects are specific to one cell type or state, and that the colocalisation gap persists even in large bulk resources ([Reales et al. 2026](https://doi.org/10.1371/journal.pgen.1012141)). New count-based single-cell models aim for more power and robustness ([Zhang et al. 2026](https://doi.org/10.1038/s41588-026-02830-5)); see the [single-cell chapter](../single-cell/#34-population-single-cell-eqtl-designs-and-power).
- **Multi-omic fine-mapping and priors.** Joint analysis across expression, splicing, methylation and accessibility QTLs, functional-prior fine-mapping and variant-specific priors in coloc ([Pullin et al. 2025](https://doi.org/10.1371/journal.pgen.1011697)) are active areas.
- **Proteomics at scale.** Plasma proteomics of tens of thousands of people (deCODE and other large plasma-proteomics projects) turned pQTLs into the main instrument source for drug-target MR; the issues are assay specificity, tissue origin of plasma proteins and trans-pQTL pleiotropy.
- **Multi-ancestry QTL and MR.** Reference panels beyond European ancestry, and methods that model ancestry-specific LD, are the priority for fine-mapping, TWAS and MR in non-European populations.
- **Splicing and isoform QTL.** Splicing QTLs explain GWAS loci not explained by expression eQTLs; run colocalisation separately for each molecular phenotype ([Chapter 3 bridge](../bulk-rnaseq/#5-bridge-to-statistical-genetics)).
- **Fewer assumptions in MR.** Methods that correct for winner's curse, weak instruments and sample overlap together are being developed; treat any new method as a sensitivity analysis next to IVW and median-based estimates until it is widely benchmarked.

### 4.2 Applications

- **Target prioritisation.** Genetic support from cis-pQTL or cis-eQTL MR with colocalisation is used to rank drug targets; the design is described in [Schmidt et al. 2020](https://doi.org/10.1038/s41467-020-16969-0), and the deCODE study reported 938 genes encoding potential drug targets with variants that influence levels of possible biomarkers ([Ferkingstad et al. 2021](https://doi.org/10.1038/s41588-021-00978-w)).
- **Interpreting GWAS loci.** Colocalisation of GWAS and QTL signals nominates genes and cell types at autoimmune and cardiometabolic loci; OneK1K used MR to assign 305 autoimmune risk loci to cell types ([Yazar et al. 2022](https://doi.org/10.1126/science.abf3041)).
- **Asian resources (verified publications).**
  - *Single-cell eQTL.* The Asian Immune Diversity Atlas ([Kock et al. 2025](https://doi.org/10.1016/j.cell.2025.02.017)) comprises 1,265,624 circulating immune cells from 619 donors across 7 population groups in 5 Asian countries, and reports functional variants that influence cell-type-specific expression and are under-represented in non-Asian populations.
  - *Han Chinese pQTL.* [Xu et al. 2023](https://doi.org/10.1038/s41467-023-36491-3) measured 304 proteins by mass spectrometry in 2,958 Han Chinese participants and found 195 variant–protein associations; colocalisation and MR highlighted 60 gene–protein–phenotype associations, of which 45 had not been prioritised in Europeans. A larger SomaScan atlas of 7,289 aptamers in 3,965 Chinese adults identified 3,212 pQTLs, with 572 high-confidence protein–phenotype pairs supported by both colocalisation and MR ([Pozarickij et al. 2026](https://doi.org/10.1016/j.scib.2026.10.060)).
  - *Japan.* A plasma-proteome atlas from the Nagahama cohort is available only as a preprint ([Yang et al. 2025](https://doi.org/10.1101/2025.11.20.25340712), *preprint*); it should be treated as unreviewed.
  - *Vietnam and Southeast Asia.* No verified published Vietnamese eQTL, pQTL, mQTL or single-cell QTL study was found (OpenAlex, December 2026), so none is cited; a population-matched resource from a Vietnamese cohort would be new. Singapore is represented through the Asian Immune Diversity Atlas above.
- **Practical consequence.** For an Asian GWAS, use the Asian-ancestry QTL sets where they exist for the tissue of interest, state the LD reference population, and report when only European QTL data were available.

## 5. Bridge to statistical genetics

This chapter is where GWAS ([Chapter 1](../genetic-variation/)) meets the molecular chapters. A GWAS locus becomes a mechanism in four steps: **map** the locus's associations with molecular traits (this chapter, section 2); **fine-map** the signals to credible sets (section 3.1, and the [GWAS fine-mapping section](../genetic-variation/#32-fine-mapping)); **colocalise** them (section 3.2, and the [colocalisation section](../genetic-variation/#34-colocalisation-and-causal-inference)); and **test causality** of the intermediate trait with MR or SMR. The molecular trait chapters supply the phenotypes: [bulk RNA-seq](../bulk-rnaseq/) for expression and splicing, [single-cell](../single-cell/) for cell-type eQTLs, [chromatin accessibility](../chromatin-accessibility/) for caQTLs and [DNA methylation](../dna-methylation/) for mQTLs.

Three links to other parts of the guide:

- **Polygenic scores.** MR instruments are the genome-wide significant variants of a GWAS; a PRS uses many more. Both are weakened by ancestry mismatch, so the LD-reference and ancestry cautions in this chapter apply equally to PRS.
- **Heritability and enrichment.** Stratified LD-score regression with QTL annotations tests whether trait heritability concentrates in variants with expression effects; colocalisation then tests specific loci.
- **Ancestry.** eQTL effect sizes and allele frequencies differ between populations; matching ancestry in the QTL reference, the LD matrix and the GWAS is the single most important design decision for methods in this chapter.

## 6. Exercises

<details>
<summary>1. A gene has 1,000 permutations, and 9 of the minimum p-values are as small as or smaller than the observed minimum. What is the empirical gene-level p-value, and why is the beta approximation needed for gene-level FDR across thousands of genes?</summary>

$P = (9 + 1)/(1000 + 1) = 0.00999$. The smallest value reported is $1/1001 \approx 0.001$, so the empirical p-value cannot resolve genes with $P \lt 0.001$, and a q-value needs an accurate p-value for every gene. The beta approximation fits a smooth null distribution to the 1,000 minima and gives extreme p-values from the fitted tail.
</details>

<details>
<summary>2. Three SNPs have approximate Bayes factors 90, 9 and 1 (single-effect model). Give the PIPs and the 95% credible set.</summary>

The sum is 100, so the PIPs are 0.90, 0.09 and 0.01. Sorted: 0.90, then 0.99 after adding the second. The 95% credible set is the first two SNPs (cumulative 0.99). The first SNP alone has 0.90 and does not reach 0.95.
</details>

<details>
<summary>3. coloc returns PP.H3 = 0.90 and PP.H4 = 0.05 for a GWAS locus and a pQTL. A colleague says "the pQTL has no effect at this locus". Is that right?</summary>

No. PP.H3 high means both traits have a causal variant, but different ones: the pQTL signal exists, and coincidentally lies next to the GWAS signal. Neither the gene nor the protein is supported as the mediator; high PP.H1 (GWAS only) would be the "no QTL signal" outcome. Check conditional or SuSiE-based colocalisation if the locus has several signals, and make sure the LD reference matches.
</details>

<details>
<summary>4. Two SNPs, w = (0.5, 0.5), z = (3, 3). Compute z_TWAS when the SNPs have r = 1 and when r = 0.</summary>

Numerator: $0.5 \times 3 + 0.5 \times 3 = 3$. For $r = 1$: $\mathbf{w}^{\top}R\,\mathbf{w} = 0.25 + 0.25 + 2 \times 0.25 = 1$, so $z_{\mathrm{TWAS}} = 3/1 = 3$. For $r = 0$: $\mathbf{w}^{\top}R\,\mathbf{w} = 0.5$, so $z_{\mathrm{TWAS}} = 3/\sqrt{0.5} = 4.24$. Ignoring LD (treating perfectly correlated SNPs as independent) inflates the statistic by a factor 1.41.
</details>

<details>
<summary>5. One variant has β_X = 0.25 (exposure) and β_Y = 0.05 (outcome, SE 0.02). Give the Wald ratio, its SE and z.</summary>

Ratio $= 0.05/0.25 = 0.20$; $\mathrm{SE} \approx 0.02/0.25 = 0.08$; $z = 0.20/0.08 = 2.5$ ($P = 0.012$). The SE ignores the error in $\hat\beta_X$, which is a first-order approximation.
</details>

<details>
<summary>6. Two variants give Wald ratios 0.2 (SE 0.08) and 0.4 (SE 0.10). Compute the IVW estimate and its SE.</summary>

Weights $1/\mathrm{SE}^2 = 156.25$ and $100$. $\hat\beta_{\mathrm{IVW}} = (156.25 \times 0.2 + 100 \times 0.4)/256.25 = 71.25/256.25 = 0.278$; $\mathrm{SE} = 1/\sqrt{256.25} = 0.0625$. The estimate sits nearer the more precise ratio (0.2). Two variants cannot test heterogeneity reliably.
</details>

<details>
<summary>7. A cis-pQTL for protein P lies at a missense variant in the protein's epitope region. Why can an MR analysis using it be misleading, and what two checks help?</summary>

The missense variant can change how well the aptamer or antibody binds the protein, so the measured level changes without any change in true abundance. The instrument then does not satisfy relevance in the intended sense, and the MR estimate refers to an assay artefact. Checks: replicate the pQTL with a different platform (for example mass spectrometry or another affinity reagent), and require that an independent cis variant (not the missense variant) also associates with the protein and colocalises with the outcome signal.
</details>
