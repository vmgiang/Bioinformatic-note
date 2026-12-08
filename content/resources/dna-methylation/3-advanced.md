---
title: "3. Advanced"
linkTitle: "Advanced"
weight: 3
math: true
---

## 3.1 Platform comparisons

- SEQC2 EpiQC ([Foox et al. 2021](https://doi.org/10.1186/s13059-021-02529-2)) compared bisulfite, enzymatic and array methods on the same reference samples.
- [Sigurpálsdóttir et al. 2024](https://doi.org/10.1186/s13059-024-03207-9) compared methylation calling from nanopore sequencing of 7,179 Icelandic blood genomes with oxidative bisulfite data: concordance was high and the long reads covered a few percent more CpGs.

Differences between platforms are small per CpG but can change which regions a differential test calls, so do not mix platforms within one comparison without a bridging design.

## 3.2 Haplotype-resolved methylation

Long reads carry both the sequence variants and the methylation of the same molecule. Phasing reads with heterozygous SNPs (WhatsHap, HiPhase) then gives methylation per haplotype, which reveals imprinted regions (one parental allele methylated), X inactivation in females, and allele-specific methylation driven by a nearby variant: a methylation QTL observed within a single person.

```bash
# not executed here: phase reads with heterozygous SNPs, then pile up methylation per haplotype
whatshap haplotag --reference ref.fa --ignore-read-groups phased.vcf.gz sample.modbam.bam -o hap.bam
samtools index hap.bam
modkit pileup hap.bam hap_out/ --cpg --ref ref.fa --combine-strands --partition-tag HP --prefix hap
# writes hap_1.bed, hap_2.bed and hap_ungrouped.bed (bedMethyl, one file per HP tag value)
```

```python
from scipy.stats import fisher_exact
# haplotype 1: 18 methylated, 2 unmethylated reads; haplotype 2: 3 methylated, 17 unmethylated
odds, p = fisher_exact([[18, 2], [3, 17]])
print(f"p = {p:.2e}")      # 3.36e-06, the value in the allele-specific methylation example (section 3.8)
```

## 3.3 Epigenetic clocks

A clock is a penalised regression of age (or a health outcome) on β values:

$$
\widehat{\text{age}} = b_0 + \sum_i w_i \beta_i .
$$

| Clock | Trained on | Reference |
|---|---|---|
| Horvath | Chronological age, many tissues | [Horvath 2013](https://doi.org/10.1186/gb-2013-14-10-r115) |
| Hannum | Chronological age, blood | [Hannum et al. 2013](https://doi.org/10.1016/j.molcel.2012.10.016) |
| PhenoAge | Phenotypic (clinical) age | [Levine et al. 2018](https://doi.org/10.18632/aging.101414) |
| GrimAge | Mortality via plasma protein and smoking surrogates | [Lu et al. 2019](https://doi.org/10.18632/aging.101684) |
| DunedinPACE | Pace of ageing from repeated measures | [Belsky et al. 2022](https://doi.org/10.7554/eLife.73420) |

Single-CpG noise makes clocks unreliable between technical replicates; principal-component versions ([Higgins-Chen et al. 2022](https://doi.org/10.1038/s43587-022-00248-2)) fix much of this. "Age acceleration" is the residual of predicted on chronological age and is confounded by cell composition, so adjust for estimated cell fractions.

```python
# Horvath (2013) age transformation and its inverse; adult.age = 20
import numpy as np
def anti_trafo(x, adult_age=20):
    x = np.asarray(x, float)
    return np.where(x < 0, (1 + adult_age) * np.exp(x) - 1, (1 + adult_age) * x + adult_age)

print(anti_trafo([-1, 0, 1]))     # [ 6.73 20. 41. ]: negative scores map to children, positive to adults
# with a weight Series `coef` (CpG -> weight, from the clock's supplementary table) and intercept b0:
# pred_age = anti_trafo(b0 + beta[coef.index].values @ coef.values)   # beta: samples x CpGs, no missing values
```

```python
# not executed here: pyaging ships the published clock weights
import pandas as pd, pyaging as pya
df = pd.read_csv("beta_samples_by_cpg.csv.gz", index_col=0)   # rows = samples, columns = CpG IDs, plus an 'age' column
adata = pya.pp.df_to_adata(df, metadata_cols=["age"], imputer_strategy="knn")
pya.pred.predict_age(adata, ["Horvath2013", "Hannum", "PhenoAge"])
print(adata.obs[["age", "horvath2013", "hannum", "phenoage"]].head())
```

The pyaging package ([Camillo et al. 2024](https://doi.org/10.1093/bioinformatics/btae200)) bundles the published weights of many clocks. On the array route of section 2.2, the β matrix of GSE110554 (49 sorted-cell and mixture samples with a stated age) can be written transposed with `data.table::fwrite(as.data.frame(t(beta)), "beta_samples_by_cpg.csv.gz")` and used here. Check that predicted and stated ages correlate, then look at the residual by cell type: sorted cell types sit at different offsets, which is the cell-composition confounding of age acceleration described in section 3.6. Sorted cells are outside the training data of whole-blood clocks, so the absolute errors are not a performance estimate.

## 3.4 Reference atlases and cfDNA

The WGBS atlas of 39 purified cell types ([Loyfer et al. 2023](https://doi.org/10.1038/s41586-022-05580-6)) gives cell-type-specific markers. The same markers let cell-free DNA methylation in plasma reveal which tissues are releasing DNA, the basis of methylation-based cancer detection (see [cancer genomics](../../cancer-genomics/3-advanced/#34-liquid-biopsy)).

## 3.5 EWAS in practice

An epigenome-wide association study ([Rakyan et al. 2011](https://doi.org/10.1038/nrg3000); design recommendations in [Michels et al. 2013](https://doi.org/10.1038/nmeth.2632)) tests every CpG for association with a trait or exposure. The per-CpG model is a linear regression on M-values, usually fitted for all CpGs at once with limma ([Ritchie et al. 2015](https://doi.org/10.1093/nar/gkv007)):

$$
M_{ij} = \alpha_i + \beta_i\, x_j + \gamma_{i1}\,\text{age}_j + \gamma_{i2}\,\text{sex}_j + \sum_{k} \delta_{ik}\, f_{jk} + \sum_{l} \theta_{il}\, \text{PC}_{jl} + \text{batch}_j + \varepsilon_{ij},
$$

where $i$ indexes CpGs, $j$ samples, $x_j$ is the trait (for example pack-years of smoking), $f_{jk}$ are estimated cell fractions (section 1.4; one fraction is dropped because they sum to 1) and $\text{PC}_{jl}$ are genetic-ancestry principal components. Smoking, age and sex are the strongest non-genetic drivers of blood methylation, so they are covariates in almost every EWAS even when they are not the trait of interest. Add surrogate variables or control-probe principal components for technical structure, and include chip and row as batch terms.

**Genomic inflation.** Blood methylation is correlated with cell composition, age and technical batch, so unmodelled structure inflates test statistics. As in GWAS, quantify it with $\lambda = \text{median}(\chi^2_{\text{obs}}) / 0.4549$, where 0.4549 is the median of a $\chi^2$ distribution with one degree of freedom. Because many CpGs are truly associated with common traits, $\lambda$ above 1 is not always bias, and EWAS statistics are often both inflated and shifted. The Bayesian method *bacon* ([van Iterson et al. 2017](https://doi.org/10.1186/s13059-016-1131-9)) estimates an empirical null from the bulk of the test statistics and corrects both inflation and bias. [Mansell et al. 2019](https://doi.org/10.1186/s12864-019-5761-7) give practical guidance on EPIC-array statistics, including variance and replicate probes.

**Significance and replication.** For about 935,000 EPIC v2 probes, Bonferroni gives $0.05/935{,}000 = 5.3 \times 10^{-8}$. Report this, then require replication in an independent cohort with the same direction of effect, a Bonferroni threshold over the number of discovery hits, and a check that a hit is not driven by a methylation QTL or a probe-SNP overlap (section 5).

> **Worked example: inflation and correction.** An EWAS of 500 people gives a median observed $\chi^2$ of 0.68 across all CpGs.
>
> Step 1. $\lambda = 0.68 / 0.4549 = 1.49$: inflated.
>
> Step 2. A CpG has $\hat\beta = -0.30$ M-value units per 10 pack-years with SE 0.05, so $z = -0.30/0.05 = -6.0$, $\chi^2 = 36.0$ and $p = 2.0 \times 10^{-9}$ (passes $5.3 \times 10^{-8}$).
>
> Step 3. Genomic-control correction divides by $\lambda$: $\chi^2_{\text{GC}} = 36.0/1.49 = 24.1$, $p = 9.2 \times 10^{-7}$, which does **not** pass. The same CpG is significant or not depending on whether the inflation is real bias or true polygenic signal, which is why an empirical-null method (bacon) and replication, not a single threshold, decide.
>
> Step 4. On the β scale, a CpG at β = 0.80 has $M = \log_2(0.80/0.20) = 2.00$; a shift of $-0.30$ gives $M = 1.70$, so $\beta = 2^{1.70}/(1 + 2^{1.70}) = 0.765$, a change of $-0.035$ (3.5 percentage points). Always report the effect on β as well, since a statistically strong shift of a few percentage points may be of little biological consequence.

```r
# not executed here: the per-CpG model with limma, genomic inflation and an empirical null
library(limma); library(bacon)
M <- minfi::logit2(beta)                          # beta -> M values
design <- model.matrix(~ pack_years + age + sex + Neu + Mono + Bcell + CD4T + CD8T + batch, data = pd)  # NK dropped
fit <- eBayes(lmFit(M, design))
tt <- topTable(fit, coef = "pack_years", number = Inf, sort.by = "none")
lambda <- median(qchisq(tt$P.Value, df = 1, lower.tail = FALSE)) / qchisq(0.5, df = 1)
bc <- bacon(teststatistics = tt$t)                # empirical null; use inflation(bc) and bias(bc)
p_bacon <- pval(bc)
```

## 3.6 Clocks: types, reliability and age acceleration

Clocks differ in what they are trained to predict, and that changes what they measure:

| Generation | Target | Examples | Reads as |
|---|---|---|---|
| First | Chronological age | Horvath (353 CpGs, multi-tissue), Hannum (blood) | How old the tissue looks |
| Second | Clinical or mortality risk | PhenoAge, GrimAge | Biological risk; predicts disease and death better than first-generation clocks |
| Third | Rate of change over time | DunedinPACE | Years of biological ageing per calendar year; a pace of about 1.0 is average |

The reference in each case is the table in section 3.3. The lasso or elastic-net model behind a clock ([Friedman et al. 2010](https://doi.org/10.18637/jss.v033.i01)) is trained to minimise error against its target, so a first-generation clock is deliberately tuned to *remove* the variation that a mortality clock tries to capture. Review: [Horvath and Raj 2018](https://doi.org/10.1038/s41576-018-0004-3).

**Reliability.** A clock reads a weighted sum of single CpGs, and single probes have technical noise. Between technical replicates of the same blood, a first-generation clock can differ by several years, which swamps an age-acceleration effect of one to two years. The principal-component clocks of [Higgins-Chen et al. 2022](https://doi.org/10.1038/s43587-022-00248-2) train on principal components instead of CpGs, which averages away probe noise. Check test-retest reliability (intraclass correlation) before using any clock on a new array version or platform, and do not apply an array-trained clock to sequencing data without re-validation.

**What age acceleration is statistically.** Raw "predicted minus chronological" age is correlated with chronological age (clocks regress toward the mean), so the standard measure is the *residual* of predicted age regressed on chronological age. By construction, residuals have mean zero and are uncorrelated with age in the training sample.

> **Worked example: age acceleration as a residual.** Five people have chronological ages 30, 40, 50, 60, 70 and clock predictions 34, 38, 55, 58, 76.
>
> Step 1. Raw differences: $+4, -2, +5, -2, +6$. They trend upward with age, because the fitted slope is 1.04.
>
> Step 2. Fit predicted = $a + b \times$ chronological: $b = 1.04$, $a = 0.20$.
>
> Step 3. Residuals = predicted $-$ fitted: $+2.6, -3.8, +2.8, -4.6, +3.0$ (sum zero). The 60-year-old is "2 years young" by raw difference but 4.6 years young relative to what is expected for age 60.
>
> Step 4. A residual of +2.6 years is only meaningful relative to the clock's error: with a replicate noise of 3 years it is within noise. Adjust the residual for estimated cell fractions and smoking before testing an association.

## 3.7 cfDNA methylation for cancer detection and tissue of origin

Dying cells release DNA fragments into plasma. Most plasma cfDNA comes from blood cells (a healthy sample is mostly neutrophil, lymphocyte and megakaryocyte-derived DNA), so tumour or organ-specific DNA is a small minority. Methylation helps because tissue-specific markers are stable and cover many CpGs per fragment.

**Principle: deconvolution against an atlas.** The cfDNA methylation profile is modelled as a mixture of reference methylomes, exactly as in section 1.4 but with constrained regression over thousands of tissue-specific CpGs and a non-negativity constraint on the fractions. The reference comes from tissue atlases ([Moss et al. 2018](https://doi.org/10.1038/s41467-018-07466-6); [Loyfer et al. 2023](https://doi.org/10.1038/s41586-022-05580-6)); early plasma tissue mapping was done by [Sun et al. 2015](https://doi.org/10.1073/pnas.1508736112). Fragment-level methods (counting how many CpGs on one molecule are methylated) use the haplotype-block idea of [Guo et al. 2017](https://doi.org/10.1038/ng.3805) and are more sensitive than averaging over a CpG. Tissue of origin (TOO) is the tissue that explains the cancer signal.

**Multi-cancer early detection (MCED)** tests apply a classifier to cfDNA methylation (and sometimes fragment size). In the CCGA study, a targeted-methylation test reached high specificity and a stage-dependent sensitivity ([Liu et al. 2020](https://doi.org/10.1016/j.annonc.2020.02.011); independent validation in [Klein et al. 2021](https://doi.org/10.1016/j.annonc.2021.05.806)). Sensitivity is much lower for stage I than for stage IV, and the screened population is mostly cancer-free, so the headline sensitivity is not the clinical question; the positive predictive value is.

> **Worked example: PPV depends on prevalence.** Use the sensitivity (70.83%) and specificity (99.71%) of the SPOT-MAS validation study below. By Bayes' rule

$$
\text{PPV} = \frac{\text{sens} \times \pi}{\text{sens} \times \pi + (1 - \text{spec})(1 - \pi)} .
$$

> At prevalence $\pi = 0.25\%$: PPV $= 0.0017708 / (0.0017708 + 0.0028928) = 0.38$. At $\pi = 0.5\%$: 0.55. At $\pi = 1\%$: 0.71. At $\pi = 3\%$ (a high-risk group): 0.88. In 100,000 people at 0.5% prevalence, the test finds $0.7083 \times 500 = 354$ true cancers and $0.0029 \times 99{,}500 = 289$ false positives. The same assay is therefore far more useful in a high-risk group than in the general population, and the false-positive workup is a cost to count.

**Asian example (Vietnam).** SPOT-MAS combines fragment size, end motifs and copy-number features with methylation. In the prospective K-DETEK study of 9,057 asymptomatic adults aged 40 or older across 75 hospitals ([Nguyen et al. 2025](https://doi.org/10.1186/s12916-025-03929-y); registered as NCT05227261), 43 of 9,024 eligible participants tested positive; 17 had a confirmed malignancy (PPV 39.53%), and 9 of these 17 had a correctly predicted tissue of origin (TOO accuracy 52.94%). Of 8,981 negatives, 8,974 were cancer-free at 12 months (NPV 99.92%). Overall sensitivity was 70.83% (17 of 24 cancers) and specificity 99.71%. Read this with caution: the study was **funded by the manufacturer (Gene Solutions JSC)**, several authors hold equity in the company or are inventors on a patent application, there were only 24 cancers (wide confidence interval on sensitivity, 50.83–85.09%), the follow-up is 12 months and the positives that were not confirmed may include cancers found later.

## 3.8 5hmC versus 5mC, methylation haplotypes and allele-specific methylation

**5hmC.** TET enzymes oxidise 5mC to 5-hydroxymethylcytosine (5hmC) ([Tahiliani et al. 2009](https://doi.org/10.1126/science.1170116)), which is abundant in brain and a marker of active demethylation. Bisulfite and EM-seq cannot separate it: both 5mC and 5hmC protect the base, so the read-out is the sum $\text{5mC} + \text{5hmC}$ (EM-seq protects 5hmC by glucosylation, so it also reports the sum). Two chemistries resolve them:

- **oxBS-seq** ([Booth et al. 2012](https://doi.org/10.1126/science.1220671)): oxidation converts 5hmC to a form read as T, so oxBS reports 5mC only; subtract it from standard bisulfite to get 5hmC.
- **TAB-seq** ([Yu et al. 2012](https://doi.org/10.1016/j.cell.2012.04.027)): glucosylation protects 5hmC while TET converts 5mC, so TAB-seq reports 5hmC directly.
- **Native long reads**: nanopore and PacBio modified-base models can call 5mC and 5hmC separately in the same read, but the 5hmC model needs validation against TAB-seq or oxBS for the context in use.

> **Worked example: subtraction and its noise.** At one CpG, standard bisulfite gives 0.80 and oxBS gives 0.70, so $\text{5hmC} = 0.80 - 0.70 = 0.10$ and $\text{5mC} = 0.70$. Both estimates carry sampling error, and the variance of a difference is the sum of the variances. At 30× depth each has an SE of about 0.08, so the difference has an SE of about $\sqrt{0.08^2 + 0.08^2} = 0.11$: a 0.10 estimate is not distinguishable from zero at one CpG, which is why 5hmC analyses need high depth or pooled CpGs.

**Methylation haplotypes and allele-specific methylation (ASM).** Neighbouring CpGs on one read are strongly coupled. A methylation haplotype is the pattern (for example methylated, methylated, unmethylated) on one molecule; blocks of tightly co-methylated CpGs give more power than single sites and are the basis for the cfDNA deconvolution above ([Guo et al. 2017](https://doi.org/10.1038/ng.3805)). ASM tests whether the two parental alleles differ in methylation within one person ([Onuchic et al. 2018](https://doi.org/10.1126/science.aar3146)): phase reads to a heterozygous SNP, then compare counts.

> **Worked example: an ASM test.** At a phased region, haplotype 1 has 18 methylated and 2 unmethylated reads, haplotype 2 has 3 methylated and 17 unmethylated. Methylation is 0.90 versus 0.15, a difference of 0.75. A Fisher exact test of the $2 \times 2$ table gives $p = 3.4 \times 10^{-6}$. Before calling ASM, confirm that the difference is not an artefact of a SNP that changes read mapping or conversion, and distinguish imprinting (the same parent's allele is methylated in all people) from sequence-dependent ASM (the methylated allele follows the genotype).

## 3.9 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Beta-binomial | Counts at a CpG are binomial with a per-sample methylation probability that varies between samples (overdispersion) | Differential methylation from bisulfite counts | DSS, dmrseq | Needs replicates to estimate dispersion; smoothing assumes neighbouring CpGs are similar |
| Logistic regression on counts | Binomial counts, no overdispersion | Differential methylation, few replicates | methylKit | Overly significant when between-sample variance is real |
| Linear model on M-values | Roughly Gaussian errors with constant variance after the logit transform | EWAS and array DMP analysis | limma, minfi | Heteroscedastic near 0 and 1 for β; assumes independent samples |
| Mixed model / kinship | Random effect captures relatedness or batch | EWAS in family or twin cohorts | OSCA, lme4 | Slower; needs correct random-effect structure |
| Penalised regression (lasso, elastic net) | Few CpGs matter; effects are sparse and linear | Epigenetic clocks, methylation risk scores | glmnet | Training population and platform specific; weights not causal |
| Constrained regression | Sample is a non-negative mixture of reference profiles that sum to 1 | Cell-type deconvolution, cfDNA tissue mapping | Houseman, EpiDISH, cfDNA atlases | Missing cell types in the reference bias the fractions; reference must match platform |
| Hidden Markov model | Methylation state is a latent, spatially persistent Markov chain | Segmentation into methylated, unmethylated and partially methylated regions | MethylSeekR | Needs enough depth; states are an approximation |
| Empirical null (bacon) | Most test statistics come from a null that is approximately normal | Correcting EWAS inflation and bias | bacon | Fails if a large fraction of CpGs truly associate |

**Choosing.** Counts from sequencing with replicates: beta-binomial with smoothing, or dmrseq at region level. Arrays: a linear model on M-values with cell fractions and ancestry PCs, followed by bacon. A prediction target: penalised regression on a large training set, validated on another cohort and platform. Mixtures: constrained regression with a reference built for the same platform. Related individuals: a mixed model.

```r
# not executed here: region-level differential methylation from Bismark coverage files
library(bsseq); library(DSS); library(dmrseq)
files <- c("C1.bismark.cov.gz", "C2.bismark.cov.gz", "C3.bismark.cov.gz",
           "T1.bismark.cov.gz", "T2.bismark.cov.gz", "T3.bismark.cov.gz")
bs <- read.bismark(files, colData = data.frame(row.names = c("C1","C2","C3","T1","T2","T3"),
                   group = rep(c("ctrl", "case"), each = 3)), rmZeroCov = TRUE)
dml <- DMLtest(bs, group1 = c("C1","C2","C3"), group2 = c("T1","T2","T3"), smoothing = TRUE)  # beta-binomial
dmr <- callDMR(dml, p.threshold = 0.01, minlen = 50, minCG = 3)
reg <- dmrseq(bs = bs, testCovariate = "group", cutoff = 0.05, minNumRegion = 5)               # permutation FDR
```
