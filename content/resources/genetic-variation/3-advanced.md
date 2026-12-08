---
title: "3. Advanced"
linkTitle: "Advanced"
weight: 3
math: true
---

## 3.1 From loci to independent signals

A locus can hold more than one association. **Clumping** (PLINK `--clump`, for example $r^2 < 0.1$ within 250 kb) keeps the most significant SNP and removes those in LD with it; it is a heuristic. **Conditional analysis** asks whether a second SNP is still associated after adjusting for the first; GCTA-COJO ([Yang et al. 2012](https://doi.org/10.1038/ng.2213)) does this from summary statistics and an LD reference. Both depend on the LD reference matching the GWAS sample.

```bash
# clump the covariate-adjusted GWAS of Section 2.7 (LD taken from the same samples)
plink2 --pfile qc2 --clump gwas_pc.y.glm.linear \
  --clump-p1 5e-8 --clump-r2 0.1 --clump-kb 250 --out clump
cut -f1-5 clump.clumps
```

On the 2,477 unrelated samples of Section 2.7, `--clump` forms 3 clumps from 273 genome-wide-significant candidates; the index variants are 22:20201855 ($P = 3 \times 10^{-17}$), 22:16218885 ($P = 1.6 \times 10^{-16}$) and 22:43452418 ($P = 7.6 \times 10^{-10}$), one per simulated causal locus.

## 3.2 Fine-mapping

GWAS finds loci; fine-mapping asks which variant in a locus is causal. Under a single-causal-variant model, the posterior inclusion probability (PIP) of variant $i$ is its Bayes factor divided by the sum over the locus. Wakefield's approximate Bayes factor ([Wakefield 2009](https://doi.org/10.1002/gepi.20359)) needs only $z$ and its variance $V = \mathrm{SE}^2$, with a prior effect variance $W$:

$$
\mathrm{ABF}_i = \sqrt{\frac{V_i}{V_i + W}}\;\exp\!\left(\frac{z_i^2\,W}{2(V_i + W)}\right), \qquad
\mathrm{PIP}_i = \frac{\mathrm{ABF}_i}{\sum_j \mathrm{ABF}_j}.
$$

> **Worked example.** A SNP with $z = 6$, $\mathrm{SE} = 0.02$ ($V = 0.0004$) and prior $W = 0.2^2 = 0.04$: $\sqrt{0.0004/0.0404} = 0.0995$; the exponent is $36 \times 0.04 / 0.0808 = 17.8$; so $\mathrm{ABF} = 0.0995 \times e^{17.8} \approx 5.5 \times 10^6$.
>
> Now three variants with Bayes factors 1000, 300 and 2. The sum is 1302, so the PIPs are 0.768, 0.230 and 0.002. Sorting by PIP and adding until the total reaches 0.95 gives the **95% credible set** {variant 1, variant 2}.

{{< figure src="images/guide/g1_finemap.png" caption="**Fig. 1.7 | The lead SNP need not be the causal SNP.** Fine-mapping of one simulated locus (3,000 individuals; 120 SNPs in strong linkage disequilibrium; one causal SNP at index 60). **a**, Association −log₁₀*P* for each SNP, coloured by *r*² with the lead SNP (diamond, index 61); dashed line, *P* = 5 × 10⁻⁸. **b**, Posterior inclusion probabilities (PIP) assuming one causal variant. The 95% credible set (orange) contains three SNPs, including the causal SNP (dotted line), whose PIP is smaller than that of the lead SNP. Data are simulated." >}}

Figure 1.7 shows the lesson in one picture: the most significant SNP is a neighbour of the causal variant, carried up by LD and noise. Fine-mapping does not pick the causal SNP; it gives a set that contains it with stated probability.

The formula needs a few lines of Python. This applies it to the ±250 kb window around the chr22 signal simulated in Section 2.7, with a prior effect SD of 0.15 trait SD ($W = 0.15^2$):

```python
import numpy as np, pandas as pd
d = pd.read_csv("gwas_pc.y.glm.linear", sep="\t").dropna(subset=["P"])
loc = d[d.POS.between(20201867 - 250_000, 20201867 + 250_000)].copy()
V = loc.SE**2; z = loc.BETA / loc.SE; W = 0.15**2
loc["log_bf"] = 0.5 * np.log(V / (V + W)) + 0.5 * z**2 * W / (V + W)
bf = np.exp(loc.log_bf - loc.log_bf.max())            # subtract the maximum for stability
loc["PIP"] = bf / bf.sum()
loc = loc.sort_values("PIP", ascending=False)
n95 = int((loc.PIP.cumsum() < 0.95).sum()) + 1         # size of the 95% credible set
print(loc[["POS", "ID", "P", "PIP"]].head(5).to_string(index=False), n95, len(loc))
```

Result on that window (2,028 variants): the top PIP is only 0.11, shared exactly by three variants (22:20201855, 22:20201859 and 22:20201867) that have identical statistics because they are in near-perfect LD, and the 95% credible set holds 14 variants. A $P = 3 \times 10^{-17}$ signal still cannot name one variant, which is the point of Figure 1.7.


Methods:

- **SuSiE** ([Wang et al. 2020](https://doi.org/10.1111/rssb.12388)) models several causal variants as a sum of single effects, each with its own credible set; **SuSiE-RSS** ([Zou et al. 2022](https://doi.org/10.1371/journal.pgen.1010299)) works from summary statistics and an LD matrix.
- **FINEMAP** ([Benner et al. 2016](https://doi.org/10.1093/bioinformatics/btw018)) searches over causal configurations stochastically.
- **PolyFun** ([Weissbrod et al. 2020](https://doi.org/10.1038/s41588-020-00735-5)) sets each SNP's prior from functional annotations estimated genome-wide.

The usual failure is an LD matrix that does not match the GWAS sample: another ancestry, another imputation, or a meta-analysis with sample sizes differing by SNP. It produces confident, wrong credible sets. Use in-sample LD where possible, and run the SuSiE-RSS diagnostic that compares observed z-scores with those predicted from their neighbours.

## 3.3 Heritability and enrichment

LD score regression models the expected $\chi^2$ of SNP $j$ as

$$
E[\chi^2_j] = \frac{N h^2}{M}\,\ell_j + N a + 1,
$$

where $\ell_j$ is its LD score (sum of $r^2$ with all SNPs), $h^2$ the SNP heritability, $M$ the number of SNPs and $a$ the confounding term. Regressing $\chi^2$ on $\ell$ gives $h^2$ from the slope and confounding from the intercept. The bivariate version gives genetic correlation between two traits. **Stratified LDSC** ([Finucane et al. 2015](https://doi.org/10.1038/ng.3404)) splits $\ell_j$ by functional annotation and tests whether heritability is enriched, for example in the open chromatin of one cell type (see [chromatin accessibility](../../chromatin-accessibility/)).

## 3.4 Colocalisation and causal inference

**Colocalisation** asks whether a GWAS signal and a QTL (expression, splicing, methylation, accessibility) share one causal variant; coloc reports the posterior for that hypothesis (PP.H4), and > 0.8 is a common threshold. Details are in the [bulk RNA-seq bridge](../../bulk-rnaseq/5-bridge/). **Mendelian randomisation** uses variants associated with an exposure as instruments to estimate its causal effect on an outcome; it rests on assumptions (no pleiotropic path from the instrument to the outcome) that need sensitivity analyses.

## 3.5 Rare variants

Single-variant tests have no power for variants seen in a handful of people. Gene-based tests aggregate them:

- **Burden test**: add up qualifying rare alleles per person (for example predicted loss-of-function with MAF < 0.1%) and test the sum. Powerful when all variants push the trait the same way.
- **SKAT** ([Wu et al. 2011](https://doi.org/10.1016/j.ajhg.2011.05.029)): a variance-component test that allows effects in both directions.
- **ACAT** ([Liu et al. 2019](https://doi.org/10.1016/j.ajhg.2019.01.002)): combines p-values from several tests or masks with a Cauchy transformation, robust to correlation between them.

> **Worked example: burden.** A gene has three rare loss-of-function variants. Person 1 carries one of them (burden 1), person 2 none (0), person 3 two (2). The burden test regresses the trait on these scores (1, 0, 2, …) exactly as a single-variant test regresses on dosage. REGENIE and SAIGE-GENE run burden, SKAT and ACAT across masks of variant classes and frequency cut-offs.

## 3.6 Polygenic scores

A polygenic score is a weighted sum of dosages:

$$
\mathrm{PGS} = \sum_{i=1}^{M} \hat w_i \, x_i .
$$

> **Worked example.** Three SNPs with weights 0.10, −0.05 and 0.20 and an individual's dosages 2, 1 and 0.5: PGS $= 0.2 - 0.05 + 0.1 = 0.25$. On its own the number means nothing; it is compared with the distribution in an ancestry-matched reference sample and reported as a z-score or percentile.

{{< figure src="images/guide/g1_pgs.png" caption="**Fig. 1.8 | A polygenic score stratifies a population but predicts poorly for individuals.** Simulated score explaining 8% of liability for a disease with 10% prevalence (*n* = 100,000). **a**, Score distributions in cases and controls overlap heavily (AUC = 0.66). **b**, Prevalence by score decile, rising from 3.2% in the lowest to 20.9% in the highest; dashed line, population prevalence. Data are simulated." >}}

The weights are not the raw GWAS betas: methods shrink them using LD.

| Method | Idea |
|---|---|
| Clumping and thresholding | Keep independent lead SNPs below a p-value cut-off |
| LDpred2 ([Privé et al. 2020](https://doi.org/10.1093/bioinformatics/btaa1029)) | Bayesian shrinkage with a point-normal prior |
| PRS-CS ([Ge et al. 2019](https://doi.org/10.1038/s41467-019-09718-5)) | Continuous shrinkage prior, no tuning set needed |
| SBayesRC ([Zheng et al. 2024](https://doi.org/10.1038/s41588-024-01704-y)) | Mixture prior with functional annotations |
| PRS-CSx ([Ruan et al. 2022](https://doi.org/10.1038/s41588-022-01054-7)) | Couples GWAS from several ancestries |

> **Code: clumping and thresholding on held-out samples.** The chr22 data of Section 2.7 are split 1,700 / 777; the GWAS and clumping use training samples only, and the score is evaluated in the test samples.

```bash
awk 'NR>1{print $1,$2}' qc2.psam | shuf --random-source=<(yes) > all.ids
head -n 1700 all.ids > train.keep; tail -n +1701 all.ids > test.keep
plink2 --pfile qc2 --keep train.keep --pheno pheno.txt --covar pca.eigenvec \
  --covar-col-nums 3-7 --glm hide-covar --out gwas_train
plink2 --pfile qc2 --keep train.keep --clump gwas_train.y.glm.linear \
  --clump-p1 1e-4 --clump-r2 0.1 --clump-kb 250 --out clump_train
awk 'NR>1{print $3}' clump_train.clumps > lead.ids
awk 'NR==FNR{l[$1]=1; next} ($3 in l) && $10=="ADD"{print $3,$7,$12}' \
  lead.ids gwas_train.y.glm.linear > weights.txt          # ID, effect allele, BETA
plink2 --pfile qc2 --keep test.keep --score weights.txt 1 2 3 --out prs_test
```

```python
import pandas as pd, numpy as np
d = (pd.read_csv("prs_test.sscore", sep="\t")
       .merge(pd.read_csv("pheno.txt", sep="\t"), on="IID")
       .merge(pd.read_csv("pca.eigenvec", sep="\t"), on="IID"))
cov = ["PC1", "PC2", "PC3", "PC4", "PC5"]
def r2(X, y):
    X = np.column_stack([np.ones(len(X)), X]); b = np.linalg.lstsq(X, y, rcond=None)[0]
    return 1 - (y - X @ b).var() / y.var()
base = r2(d[cov].values, d.y.values)
full = r2(np.column_stack([d[cov].values, d.SCORE1_AVG.values]), d.y.values)
print(f"covariates R2={base:.3f}, with PGS R2={full:.3f}, incremental={full-base:.3f}")
```

With 10 clumped variants, the covariates alone give $R^2 = 0.066$, adding the score gives 0.103, and the incremental $R^2$ is 0.036 in the 777 test samples. Incremental $R^2$ over the covariates, in samples that played no part in training, is the quantity defined under "Evaluating a score" below.

**Evaluating a score.** Report incremental $R^2$ (or liability-scale $R^2$ for disease) over a covariate-only model, AUC, the odds ratio per standard deviation, and **calibration**: whether predicted absolute risk matches observed risk in each stratum. Evaluate in samples that played no part in training or tuning.

**Portability.** Accuracy falls with genetic distance from the training GWAS ([Martin et al. 2019](https://doi.org/10.1038/s41588-019-0379-x)), because LD, allele frequencies and sometimes effect sizes differ. The PGS-hub benchmark ([Chen et al. 2026](https://doi.org/10.1038/s41467-026-68599-7)) compared single- and multi-ancestry methods and found that no method wins everywhere, and that combining ancestry-specific scores is a strong, simple option. Publish scores to the PGS Catalog ([Lambert et al. 2021](https://doi.org/10.1038/s41588-021-00783-5)) with the ancestry of the evaluation sample.

## 3.7 Structural variants

{{< figure src="images/guide/g1_sv_types.png" caption="**Fig. 1.9 | Classes of structural variant and the evidence for each.** Deletion, tandem duplication, inversion, insertion and translocation, each drawn as reference and sample haplotypes, with the signature it leaves in short-read data (discordant read pairs, split reads, read depth, soft-clipping) and the way a single long read reveals it. Schematic." >}}

Short-read SV callers each use part of the evidence in Fig. 1.9 (discordant pairs, split reads, depth), so each sees a different subset. A common design runs several callers (Manta, DELLY, GRIDSS, CNVnator) and merges calls supported by at least two with SURVIVOR. Recall stays low for insertions longer than the read and for SVs in repeats.

Long reads change this:

- **Sniffles2** ([Smolka et al. 2024](https://doi.org/10.1038/s41587-023-02024-y)) calls SVs per sample and merges across a population, including mosaic SVs.
- **1,019 long-read genomes** from 26 populations ([Schloissnig et al. 2025](https://doi.org/10.1038/s41586-025-09290-7)) and the HGSVC3 near-complete assemblies ([Logsdon et al. 2025](https://doi.org/10.1038/s41586-025-09140-6)) are the current population SV references.
- To use those SVs in a short-read cohort, genotype them on a pangenome graph with PanGenie (see [pangenomes](../../t2t-pangenome/)).

## 3.8 Asian and Vietnamese reference data

| Resource | Content |
|---|---|
| GenomeAsia 100K ([2019](https://doi.org/10.1038/s41586-019-1793-z)) | Pilot of 1,739 genomes across Asia |
| SG10K ([Wu et al. 2019](https://doi.org/10.1016/j.cell.2019.09.019)) | Singapore Chinese, Malay and Indian genomes |
| Vietnamese Genetic Variation Database ([Le et al. 2019](https://doi.org/10.1002/humu.23835)) | Early Kinh Vietnamese WGS and WES |
| Southeast Asian panel ([Cengnata et al. 2024](https://doi.org/10.1038/s41525-024-00435-7)) | Imputation panel for native Southeast Asians |
| **VN1K** ([Tran et al. 2026](https://doi.org/10.1038/s41467-026-75375-0)) | 1,011 unrelated Kinh Vietnamese genomes (about 42 million variants, 90 thousand SVs) with a pangenome graph, multi-omics and phenotypes |

In the VN1K evaluation on Vietnamese array data, a merged VN1K + SG10K panel imputed best, and VN1K-based panels also improved HLA imputation over 1000 Genomes alone. For Vietnamese GWAS, impute with a merged panel and fine-map with in-sample LD rather than an East Asian proxy.

## 3.9 Low-pass sequencing and imputation

**Principle.** Low-pass whole-genome sequencing (lpWGS, roughly 0.5–4× mean depth) reads each genome shallowly and recovers genotypes by imputation. At mean depth $c$ the number of reads covering a site is approximately Poisson($c$), so the fraction of sites with no read at all is $e^{-c}$: 61% at 0.5×, 37% at 1×, 1.8% at 4×. A single site is therefore almost uninformative, and the information comes from neighbours: the Li–Stephens model of Section 2.4 shares evidence across the reads that fall on the same haplotype segment and fills the rest from the reference panel. The input is a **genotype likelihood** (Section 1.4) for every site, not a hard call. The current tool is GLIMPSE2 ([Rubinacci et al. 2023](https://doi.org/10.1038/s41588-023-01438-3)), built to impute from a 150,119-genome reference panel and reported to keep high accuracy at rare variants and at very low coverage.

> **Worked example: a genotype posterior from two reads.** One biallelic site, alternative-allele frequency $p = 0.2$ in the panel, per-base error $\varepsilon = 0.01$. The prior under Hardy–Weinberg is $(0.64, 0.32, 0.04)$ for RR, RA, AA.
>
> *Case A, one ref and one alt read.* Likelihood of the reads under RR: $(1-\varepsilon)\,\varepsilon = 0.0099$; under RA: $0.5 \times 0.5 = 0.25$; under AA: $\varepsilon\,(1-\varepsilon) = 0.0099$. Products with the prior: $0.006336$, $0.08$, $0.000396$; their sum is $0.086732$. Posterior $= (0.073, 0.922, 0.005)$. Two reads of opposite alleles almost prove a heterozygote.
>
> *Case B, one alt read only.* Likelihoods: RR $= \varepsilon = 0.01$; RA $= 0.5$; AA $= 1-\varepsilon = 0.99$. Products: $0.0064$, $0.16$, $0.0396$; sum $0.206$. Posterior $= (0.031, 0.777, 0.192)$, dosage $= 0.777 + 2 \times 0.192 = 1.16$. A single read cannot separate RA from AA.
>
> *Case C, the same read with a haplotype-informed prior.* Suppose the neighbouring sites place this person on a haplotype segment where the panel gives prior $(0.90, 0.09, 0.01)$ at this site. The posterior becomes $(0.141, 0.704, 0.155)$. The reads were identical; the answer changed because the prior now carries the neighbours' information. This is what imputation adds, and it is why panel match matters more than depth below about 1×.
>
> *Data volume.* At 0.5× a 3.1 Gb genome needs $0.5 \times 3.1 = 1.55$ Gb of sequence, about 5.2 million 2 × 150 bp read pairs, against $30 \times 3.1 = 93$ Gb at 30×: a 60-fold difference in sequence per sample (library preparation and handling costs do not scale this way, so check actual per-sample quotes).

**Accuracy by minor allele frequency (MAF).** Common variants (MAF above about 5%) are imputed well from almost any depth if the panel matches the ancestry; accuracy then falls with MAF because fewer panel haplotypes carry the allele and a shallow read set rarely contains the allele itself. Empirical comparisons with arrays:

- [Li et al. 2021](https://doi.org/10.1101/gr.266486.120) sequenced 120 1000 Genomes samples at 0.5× and 1× and genotyped the same samples on the Illumina Global Screening Array (GSA). Imputed lpWGS gave more GWAS power than the imputed array and more accurate polygenic scores from effective coverage of about 0.5× upward.
- [Chat et al. 2022](https://doi.org/10.3389/fgene.2021.790445) sequenced 72 Europeans at 0.4× and compared them with the GSA-MD array against 30× truth: non-reference concordance was 0.90 versus 0.88 for SNPs and 0.86 versus 0.83 for indels, with mean imputation $R^2$ of 0.93 for SNPs.

**Decision rules.**

- Use lpWGS when a well-matched panel exists, when variants not on any array (indels, population-specific SNPs) matter, or when the same data will later be re-imputed against a larger panel. Higher depth (1× and above) improves rare-variant dosages; the comparisons above suggest about 0.5× already suffices for common-variant GWAS and polygenic scores.
- Use an array when the ancestry has no matched panel, when per-sample turnaround and a fixed marker set matter (clinical reporting), or when lab pipelines for the array already exist.
- Never convert to hard calls before testing: carry genotype probabilities or dosages into the association model.

**Pitfalls.** (1) Coverage that varies between batches changes imputation accuracy, so check that mean depth and the per-sample imputation INFO score are balanced between cases and controls. (2) Reference bias pulls low-coverage genotypes towards the reference allele; compare imputed allele frequencies with the panel and with any array-typed subset. (3) Do not estimate kinship or run PCA on raw low-pass genotypes without imputation. (4) The per-variant INFO score, not the average, is what to filter on.

## 3.10 Rare-variant association with unbalanced case–control data

**The problem.** Case–control phenotypes in large cohorts are often very unbalanced: a disease with 0.2% prevalence gives 200 cases in 100,000 people. The score test (the default in fast tools, Section 2.5) fits the null model once, then evaluates for each variant

$$
T = \sum_i g_i\,(y_i - \hat\mu_i), \qquad \mathrm{Var}(T) \approx \sum_i g_i^2\,\hat\mu_i(1-\hat\mu_i),
$$

where $g_i$ is the genotype or dosage and $\hat\mu_i$ the fitted probability under the null. It refers $T/\sqrt{\mathrm{Var}(T)}$ to a standard normal. That is fine when many carriers and many cases contribute, since $T$ is then a sum of many small independent terms. With rare variants *and* rare cases, $T$ is built from a handful of terms and is strongly skewed, and the normal approximation puts far too much probability in the tail. The result is inflated type I error, worst at the small-$P$ end that matters for genome-wide significance.

> **Worked example: normal approximation versus exact.** 100,000 people, 1,000 cases (prevalence 1%, so $\hat\mu = 0.01$ for everyone in an intercept-only null). A variant has minor allele count 10 in 10 different carriers. Under the null the number of cases among the carriers is Binomial(10, 0.01).
>
> 1. Observe one case among the 10 carriers. $T = 1 - 10 \times 0.01 = 0.9$.
> 2. $\mathrm{Var}(T) = 10 \times 0.01 \times 0.99 = 0.099$, so $z = 0.9/\sqrt{0.099} = 2.86$ and the normal one-sided $P = 0.0021$.
> 3. The exact probability of at least one case among 10 carriers is $1 - 0.99^{10} = 0.0956$.
> 4. The normal approximation reports a $P$ value 45 times too small. The skewness of $T$ is $(1-2\mu)/\sqrt{n\mu(1-\mu)} = 3.11$, far from the 0 that a normal assumes.
>
> **Saddlepoint approximation (SPA).** Instead of assuming normality, use the whole distribution of $T$ through its cumulant generating function $K(t) = 10\,[\ln(1-\mu+\mu e^{t}) - \mu t]$. Solve $K'(\hat t) = 0.9$, which gives $\hat t = 2.398$; then $w = \mathrm{sign}(\hat t)\sqrt{2(\hat t \cdot 0.9 - K(\hat t))} = 1.700$ and $v = \hat t \sqrt{K''(\hat t)} = 2.275$, and the Lugannani–Rice tail is $P \approx 1 - \Phi\!\left(w + \tfrac{1}{w}\ln\tfrac{v}{w}\right) = 0.031$. SPA is 3 times too small instead of 45 times: much better, but still anticonservative here because with only 10 carriers $T$ is discrete. This is why rare-variant pipelines also impose a minimum minor allele count.

**Firth correction.** Logistic regression of a rare binary trait on a rare variant suffers *separation*: if all carriers are cases the maximum-likelihood odds ratio is infinite. Firth's penalised likelihood ([Firth 1993](https://doi.org/10.1093/biomet/80.1.27); [Heinze and Schemper 2002](https://doi.org/10.1002/sim.1047)) adds a Jeffreys-prior penalty that keeps the estimate finite and removes first-order bias.

> **Worked example: Firth with a zero cell.** 500 cases and 49,500 controls. Three cases and no controls carry the variant, so the 2 × 2 table has carrier cases $a = 3$, carrier controls $b = 0$, non-carrier cases $c = 497$, non-carrier controls $d = 49{,}500$. The maximum-likelihood odds ratio $ad/(bc)$ divides by zero. For a single binary covariate the Firth estimate equals the odds ratio after adding 0.5 to every cell: $(3.5 \times 49{,}500.5)/(0.5 \times 497.5) = 696.5$, which matches a full iterative Firth fit ($\hat\beta = 6.546$, $e^{6.546} = 696.5$). The estimate is finite, and the likelihood-ratio or penalised-likelihood confidence interval, not the Wald interval, should be reported.

**How the tools combine them.**

- **SAIGE** applies SPA to the score statistic of a generalised linear mixed model, which was designed to control type I error under extreme case–control imbalance ([Zhou et al. 2018](https://doi.org/10.1038/s41588-018-0184-y); SPA for the score test was introduced by [Dey et al. 2017](https://doi.org/10.1016/j.ajhg.2017.05.014)). **SAIGE-GENE+** extends it to gene-based tests and fixes inflation seen in variance-component tests restricted to MAF at or below 0.1% ([Zhou et al. 2022](https://doi.org/10.1038/s41588-022-01178-w)).
- **REGENIE** runs a fast score test for every variant and re-tests with Firth regression those that pass a $P$-value threshold, so the slow step is only paid where it matters ([Mbatchou et al. 2021](https://doi.org/10.1038/s41588-021-00870-7)).

**Choosing.** Balanced case–control or quantitative traits and common variants: the plain score or Wald test is fine. Unbalanced binary traits with MAF above about 1%: SPA is enough. Very rare variants, very low case counts, or any zero cell: Firth (or exact methods), and aggregate into gene-based masks (Section 3.5) instead of testing single variants. Always check a QQ plot stratified by MAC bin; inflation concentrated in the lowest bin is the signature of a failing approximation.

## 3.11 Local ancestry and admixture-aware GWAS

**Global versus local ancestry.** *Global ancestry* is one set of proportions per person (for example 80% ancestry A, 20% ancestry B), estimated with ADMIXTURE or PCA (Section 2.3). *Local ancestry inference (LAI)* labels each chromosomal segment with the ancestry it came from. After admixture, recombination breaks chromosomes into tracts of alternating ancestry; the tracts get shorter every generation.

> **Worked example: expected tract length.** For a single admixture pulse $g$ generations ago in which ancestry A contributed a fraction $\alpha$, the mean length of an A tract is about $1/(g(1-\alpha))$ Morgans. With $g = 10$ and $\alpha = 0.8$: $1/(10 \times 0.2) = 0.5$ M = 50 cM. The minor ancestry ($\alpha = 0.2$) has tracts of $1/(10 \times 0.8) = 0.125$ M = 12.5 cM. Short tracts mean LAI needs dense, accurate phased data and reference haplotypes that resemble the true sources.

**Tools.** **RFMix** ([Maples et al. 2013](https://doi.org/10.1016/j.ajhg.2013.06.020)) classifies windows with random-forest classifiers inside a conditional random field. **FLARE** ([Browning et al. 2023](https://doi.org/10.1016/j.ajhg.2022.12.010)) is a Li–Stephens-type hidden Markov model that copies from ancestry-labelled reference haplotypes and is designed for large reference panels and many admixed samples. Both need phased input and a reference panel with labelled source populations; the usual failure is a missing or poorly matched source (for example an unsampled Southeast Asian component), which is assigned silently to the closest available label. Check the per-ancestry tract-length distribution against the expected value above.

**Admixture-aware GWAS (Tractor).** A standard GWAS treats an allele as the same regardless of which ancestry segment it sits on, which is wrong if LD, allele frequency or effect size differs by ancestry. **Tractor** ([Atkinson et al. 2021](https://doi.org/10.1038/s41588-020-00766-y)) first corrects phase switch errors, then splits each person's alternative-allele dosage by ancestry of origin and fits

$$
y = \beta_0 + \beta_A\,x_A + \beta_B\,x_B + \gamma\,L + \text{covariates},
$$

where $x_A$ and $x_B$ are the counts of the alternative allele sitting on A-ancestry and B-ancestry segments, and $L$ is the local ancestry dosage at that locus (which absorbs ancestry-driven phenotype differences). It reports ancestry-specific effects, and the original paper shows power gains in admixed cohorts. Use it when the cohort has at least two sizeable ancestry components, you have a matched LAI reference, and ancestry-specific effects or LD are plausible; otherwise a mixed model with global PCs (Section 2.5) is simpler and robust.

## 3.12 Ancestry-aware polygenic scores

**Why scores lose accuracy.** The expected squared correlation between score and trait in a target population depends on three things that all differ between populations: how well the score's SNPs tag the causal variants (LD), the allele frequencies of those variants (the variance they contribute), and the true effect sizes. [Martin et al. 2019](https://doi.org/10.1038/s41588-019-0379-x) showed the consequence at population level. [Ding et al. 2023](https://doi.org/10.1038/s41586-023-06079-4) showed that accuracy also falls individual by individual along the genetic-ancestry continuum: across 84 traits, genetic distance from the training data correlated with accuracy at $r = -0.95$ in two large cohorts, even inside labelled "homogeneous" groups. Treat ancestry as continuous, not as a categorical label. Fig. 1.10 shows the same pattern in a simulation in which the causal effect sizes are identical in every population, so only LD and allele frequency change.

{{< figure src="images/guide/g1_prs_portability.png" caption="**Fig. 1.10 | Polygenic score accuracy falls with genetic distance from the discovery population.** Simulated score built from 300 causal variants (heritability 0.5 in every population), each represented by a tag SNP with *r* = 0.95 in the discovery population and weights estimated from a GWAS of 100,000 people. In each target population, allele frequencies drift with genetic distance (Balding–Nichols model, *F*<sub>ST</sub> 0 to 0.15) and the tag–causal correlation weakens at random. **a**, Score *R*² in each target population (grey, 20 replicate draws; blue, mean). **b**, Accuracy relative to the discovery population. Effect sizes are the same in every population, so the whole loss comes from LD and allele frequency. Data are simulated." >}}

> **Worked example: how $R^2$ falls when LD and allele frequency differ.** One causal SNP with effect $\beta = 0.25$ trait SD per allele, and one tag SNP used in the score. Assume the trait has unit variance in both populations.
>
> *Source population:* causal allele frequency $p_S = 0.30$, so the causal SNP explains $v_S = 2 \times 0.30 \times 0.70 \times 0.25^2 = 0.02625$. The tag has $r^2_S = 0.9$ with the causal SNP, so the weight learned in the source gives $R^2_S = 0.9 \times 0.02625 = 0.0236$ (2.4%).
>
> *Target population:* causal allele frequency $p_T = 0.10$: $v_T = 2 \times 0.10 \times 0.90 \times 0.25^2 = 0.01125$. The tag has weaker LD, $r^2_T = 0.5$. Because the score uses the tag with the source-trained weight, its squared correlation with the trait is $R^2_T = r^2_T\,v_T = 0.5 \times 0.01125 = 0.0056$ (0.56%).
>
> *Decomposition:* $R^2_T/R^2_S = (r^2_T/r^2_S) \times (v_T/v_S) = 0.556 \times 0.429 = 0.238$. The score keeps 24% of its source accuracy: the LD factor retains 0.556 and the allele-frequency factor retains 0.429, and the two multiply. Differences in effect size would reduce it further. Methods that use several GWAS (PRS-CSx, [Ruan et al. 2022](https://doi.org/10.1038/s41588-022-01054-7)) or a target-ancestry GWAS recover the LD term; they cannot fix a variant that is not polymorphic in the target.

**Calibration across ancestries.** $R^2$ is unaffected by shifting or rescaling a score, but a clinical threshold is. If the score distribution in a target population is shifted, a cut-off set in the source flags the wrong fraction.

> **Worked example: flagging under a shift.** Suppose the score is approximately standard normal in the source and normal with the same variance but mean $+0.47$ SD in the target. The source top-20% cut-off is $z = 0.842$. In the target the fraction above it is $1 - \Phi(0.842 - 0.47) = 1 - \Phi(0.372) = 35.5\%$ instead of 20%. A shift of that size is not hypothetical: see the Vietnamese example in Section 4.2.

Practical rules: report scores as ancestry-adjusted z-scores (regress the score on genetic PCs, then standardise the residual by the PC-predicted variance) or within a matched reference; check calibration slope and intercept of predicted against observed risk in each ancestry stratum; and never apply a source-ancestry percentile threshold to another population without local recalibration.

**Reporting standards and sharing.** The polygenic risk score reporting standards (PRS-RS; [Wand et al. 2021](https://doi.org/10.1038/s41586-021-03243-6)) list what a paper must state: the GWAS and training data with ancestry and sample size, how variants were selected, the weights and the genome build, the validation sample and its ancestry, and the performance measures with confidence intervals. The PGS Catalog ([Lambert et al. 2021](https://doi.org/10.1038/s41588-021-00783-5)) stores scores in a harmonised format with that metadata, so you can apply published weights with PLINK 2 or pgsc_calc and report the ancestry of your evaluation sample. Check the genome build and the effect-allele column first: strand and allele mismatches are the commonest silent error in applying a catalogue score.

## 3.13 Privacy and federated analysis

**What can leak.** Individual genotypes identify people, and so, with enough SNPs, can aggregate statistics: [Homer et al. 2008](https://doi.org/10.1371/journal.pgen.1000167) showed that allele frequencies from a mixture or study group can reveal whether a known individual is in it. [Shringarpure and Bustamante 2015](https://doi.org/10.1016/j.ajhg.2015.09.010) showed that even the yes/no answers of a variant-presence Beacon can disclose membership after enough queries. The risk grows with the number of SNPs released, shrinks with group size, and is highest when a reference genome of the target is available. Practical consequences: release summary statistics, not genotype counts per variant, when the group is small; apply minimum-count thresholds; control access (data access committees, trusted research environments).

**Sharing summary statistics.** The standard currency is a per-variant file (chromosome, position, alleles, effect allele frequency, $\hat\beta$, SE, $P$, $N$) in a harmonised format. Fixed-effect inverse-variance meta-analysis ([METAL, Willer et al. 2010](https://doi.org/10.1093/bioinformatics/btq340)) combines cohorts without moving individual-level data:

$$
\hat\beta_{\text{meta}} = \frac{\sum_k w_k \hat\beta_k}{\sum_k w_k}, \qquad w_k = \frac{1}{\mathrm{SE}_k^2}, \qquad \mathrm{SE}_{\text{meta}} = \frac{1}{\sqrt{\sum_k w_k}} .
$$

> **Worked example: three-cohort meta-analysis.** Cohort estimates $(\hat\beta, \mathrm{SE})$: $(0.10, 0.04)$, $(0.06, 0.03)$, $(0.14, 0.05)$. Weights: $625$, $1111.1$, $400$; total $2136.1$. $\hat\beta_{\text{meta}} = (62.5 + 66.7 + 56.0)/2136.1 = 0.0867$; $\mathrm{SE}_{\text{meta}} = 1/\sqrt{2136.1} = 0.0216$; $z = 4.01$, $P = 6.2 \times 10^{-5}$. Heterogeneity: Cochran's $Q = \sum w_k(\hat\beta_k - \hat\beta_{\text{meta}})^2 = 2.04$ on 2 degrees of freedom, $I^2 = (Q-2)/Q = 1.9\%$: no evidence of heterogeneity. Meta-analysis of per-cohort linear-regression estimates approximates, but does not exactly equal, pooled analysis; the difference is small if the same covariates are used and cohorts are not tiny. Differences in ancestry and LD between cohorts argue for random-effects or ancestry-aware meta-analysis (Section 3.12).

**Federated and secure analysis.** When even summary statistics cannot leave a site, or when the analysis (for example PCA or a mixed model) needs individual-level data from all sites, cryptographic methods let sites compute jointly: secure multiparty computation for GWAS ([Cho et al. 2018](https://doi.org/10.1038/nbt.4108)), the sfkit toolkit that packages secure GWAS and PCA for non-specialists ([Mendelsohn et al. 2023](https://doi.org/10.1093/nar/gkad464)), and SF-GWAS, which supports PCA- and mixed-model-based pipelines and was demonstrated on a cohort of 410,000 individuals ([Cho et al. 2025](https://doi.org/10.1038/s41588-025-02109-1)). Federated analysis protects data location and gives formal guarantees about what is revealed; it does not remove the need for QC, harmonised phenotypes and matching genome builds at every site.

**GA4GH Beacon v2.** Beacon is a discovery protocol of the Global Alliance for Genomics and Health ([Rehm et al. 2021](https://doi.org/10.1016/j.xgen.2021.100029) describe the GA4GH standards). Version 1 answered one question with yes or no: "does this dataset contain this variant?". Version 2 ([Rambla et al. 2022](https://doi.org/10.1002/humu.24369)) is a REST API with a defined data model; queries can ask for a boolean, a count or records, filter on ontology terms and phenotypes, and return case-level information when permitted. Basic use: a client sends the assembly, reference name, position, and reference and alternate bases; each Beacon replies at the granularity its access policy allows; a Beacon network forwards one query to many sites. Because answers can be combined to infer membership, Beacons should rate-limit queries and set a minimum count.

## 3.14 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Linear / logistic regression | Independent samples; correct covariates; additive allele effect | Single-variant GWAS in unrelated people | PLINK 2, REGENIE step 2 | Confounded by relatedness; separation at low counts |
| Firth penalised logistic | Jeffreys-prior penalty reduces small-sample bias | Rare variants, zero cells, rare binary traits | PLINK 2, REGENIE, `logistf` | Slower; use for variants that pass a screen |
| Score test with SPA | Null model fitted once; tail from the exact cumulant function | Unbalanced case–control at very large scale | SAIGE, SAIGE-GENE+ | Still approximate at very small minor allele count |
| Linear mixed model (LMM) | Polygenic effect with covariance $\sigma_g^2 K$ | Relatedness and fine structure; $h^2$ | BOLT-LMM, REGENIE, GCTA | Needs large memory or a two-step approximation; proximal contamination if the test SNP is in $K$ |
| Li–Stephens hidden Markov model | Each haplotype is a mosaic of reference haplotypes with rare mutation | Phasing, imputation, local ancestry | SHAPEIT5, Beagle, GLIMPSE2, FLARE | Needs a matched panel; rare-variant accuracy depends on panel size |
| SuSiE / FINEMAP / ABF | One or few causal variants per locus; LD matrix correct | Credible sets and PIPs | SuSiE-RSS, FINEMAP, PolyFun | Wrong with mismatched LD; assumes causal variant is in the data |
| LD score regression | $E[\chi^2_j]$ increases linearly with LD score | $h^2$, genetic correlation, confounding, enrichment | LDSC, S-LDSC | Needs a matched LD reference; weak for small $N$ or small $h^2$; poor in admixed samples |
| Mendelian randomisation (IVW, MR-Egger, weighted median) | Instruments relevant, independent of confounders, no direct path to outcome | Causal effect of an exposure | TwoSampleMR, MendelianRandomization | IVW is biased by directional pleiotropy; Egger loses power; weighted median needs at least half the weight from valid instruments |
| Burden / SKAT / ACAT | Rare variants in a unit share direction (burden), vary in direction (SKAT), or are combined by Cauchy | Gene-based tests on sequence data | REGENIE, SAIGE-GENE+, SKAT, STAAR | Depend on mask definition; ACAT is one combined $P$ and gives no effect size |
| Bayesian shrinkage polygenic score | Effects drawn from a prior (point-normal, continuous shrinkage, annotation mixture) | Polygenic scores | LDpred2, PRS-CS, PRS-CSx, SBayesRC | Need a matched LD reference; weak portability across ancestries |
| Tractor ancestry-specific regression | Allele effects may differ by ancestry of origin | Admixed GWAS | Tractor | Needs accurate phasing and local ancestry |

For Mendelian randomisation, the inverse-variance-weighted (IVW) estimator ([Burgess et al. 2013](https://doi.org/10.1002/gepi.21758)) pools per-instrument ratio estimates; MR-Egger ([Bowden et al. 2015](https://doi.org/10.1093/ije/dyv080)) adds an intercept to detect directional pleiotropy; the weighted median ([Bowden et al. 2016](https://doi.org/10.1002/gepi.21965)) tolerates up to half the weight from invalid instruments.

> **Worked example: IVW from three instruments.** Instrument effects on exposure $\hat\beta_X$ = 0.10, 0.20, 0.15 and on outcome $\hat\beta_Y$ = 0.03, 0.05, 0.045 with outcome SEs 0.010, 0.012, 0.010. Wald ratios $\hat\beta_Y/\hat\beta_X$ = 0.30, 0.25, 0.30 with SEs $\mathrm{SE}_Y/|\hat\beta_X|$ = 0.100, 0.060, 0.067. Inverse-variance weights $1/\mathrm{SE}^2$ = 100, 278, 225; the IVW estimate is $0.277$ with SE $0.041$. The three ratios agree closely, which is what valid instruments should show; wide spread would suggest pleiotropy.

**Which model when.** Start from the data type and the failure you must avoid. For a quantitative trait in a related cohort use an LMM; for a binary trait with imbalance use SPA or Firth; for rare variants aggregate and then use a gene-based test; for a locus use fine-mapping with in-sample LD; for a genome-wide summary of architecture use LDSC; for prediction use a shrinkage score trained on the ancestry nearest the target. When two models disagree on a signal, suspect the assumption, not the software: check LD reference, relatedness, case–control imbalance and ancestry first.
