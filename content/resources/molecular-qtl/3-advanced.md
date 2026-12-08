---
title: "3. Advanced"
linkTitle: "Advanced"
weight: 3
math: true
---

## 3.1 Fine-mapping a QTL with SuSiE

Fine-mapping assigns each variant in a locus a **posterior inclusion probability** (PIP), the probability that it is causal. Under a single-causal-variant assumption, the PIP is the variant's Bayes factor divided by the sum over the locus. Wakefield's approximate Bayes factor ([Wakefield 2009](https://doi.org/10.1002/gepi.20359)) needs the estimated effect $\hat\beta$, its standard error ($V = \mathrm{SE}^2$, $z = \hat\beta/\mathrm{SE}$) and a prior effect variance $W$:

$$
\mathrm{ABF}_i = \sqrt{\frac{V_i}{V_i + W}}\;\exp\!\left(\frac{z_i^2\,W}{2(V_i + W)}\right), \qquad
\mathrm{PIP}_i = \frac{\mathrm{ABF}_i}{\sum_j \mathrm{ABF}_j}.
$$

The GWAS chapter derives the same formula ([fine-mapping](../../genetic-variation/3-advanced/#32-fine-mapping)); here the focus is the eQTL setting.

> **Worked example: single-effect ABF and credible set.** Five SNPs in a cis window, each with $\mathrm{SE} = 0.05$ ($V = 0.0025$) and a prior standard deviation of 0.15 for the effect ($W = 0.0225$), with z-scores 5.2, 5.9, 6.3, 3.1, 2.0.
>
> For SNP 3 ($z = 6.3$): $\sqrt{V/(V+W)} = \sqrt{0.0025/0.025} = 0.316$; the exponent is $39.69 \times 0.0225/(2 \times 0.025) = 17.86$, so $\mathrm{ABF} = 0.316 \times e^{17.86} = 1.81 \times 10^7$. The same steps give $2.01 \times 10^6$ for SNP 2, $6.09 \times 10^4$ for SNP 1, 23.9 for SNP 4 and 1.9 for SNP 5. Because $V$ is the same for all SNPs, the ABF ratio of two SNPs is $\exp\!\big(0.45\,(z_i^2 - z_j^2)\big)$: a z-score difference of only 0.4 (6.3 against 5.9) already means a factor $e^{0.45 \times 4.88} = 9.0$.
>
> The sum is $2.01 \times 10^7$, so PIPs are 0.003, 0.100, 0.897, about $10^{-6}$ and about $10^{-7}$. Sorting by PIP and adding until the total reaches 0.95: SNP 3 gives 0.897, adding SNP 2 gives 0.997. The 95% credible set is {SNP 2, SNP 3}: the lead SNP (SNP 3) has a 90% chance of being the causal one, not 100%.

A single-effect model is wrong whenever a gene has two independent signals. **SuSiE** ([Wang et al. 2020](https://doi.org/10.1111/rssb.12388)) models the trait as a sum of $L$ single effects, each with its own posterior over variants, and so returns up to $L$ credible sets and a combined PIP per variant. Each single effect is fitted in turn by iterative Bayesian stepwise selection. **SuSiE-RSS** ([Zou et al. 2022](https://doi.org/10.1371/journal.pgen.1010299)) takes z-scores and an LD matrix as input, which makes it usable on published summary statistics. Reading a SuSiE output:

- A **credible set** is reported only if its **purity** (the minimum absolute correlation among its variants) is high enough, conventionally at least 0.5; low purity indicates a set of unrelated variants and should be ignored.
- A set with one variant at PIP above 0.9 is a precise result; a set of 50 variants in tight LD cannot be resolved with these data, however significant the locus.
- Run the SuSiE-RSS consistency check between z-scores and the LD matrix before trusting sets; an inconsistent LD panel (wrong ancestry, wrong build, different imputation) produces confident but wrong sets ([GWAS chapter](../../genetic-variation/3-advanced/#32-fine-mapping)).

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

## 3.2 Colocalisation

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


## 3.3 SMR and HEIDI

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


## 3.4 TWAS: PrediXcan and FUSION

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

## 3.5 Mendelian randomisation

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


## 3.6 Analysis models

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

## 3.7 Pitfalls that apply to every method

- **LD confounding.** A QTL and a GWAS variant in LD without sharing a causal variant produce a false "causal" gene in TWAS, SMR and cis-MR alike; coloc and fine-mapping are the controls.
- **Pleiotropy.** Vertical pleiotropy (the variant acts through the exposure) is fine; horizontal pleiotropy is not. Trans-pQTLs and variants near genes in a pathway are often horizontally pleiotropic; ABO and the HLA region are well-known examples in the plasma proteome ([Sun et al. 2023](https://doi.org/10.1038/s41586-023-06592-6) reported long-range effects of ABO and FUT2).
- **Ancestry mismatch of the LD reference.** SuSiE-RSS, coloc-SuSiE, SMR and FUSION need LD that reflects the ancestry of the summary statistics; a European panel applied to an East Asian GWAS changes which variants appear correlated and can swap the lead variant. Prefer in-sample LD or a reference from the same population.
- **Winner's curse.** Selecting instruments by significance in the same sample used to estimate their effect on the exposure overstates effects ($\hat\beta_X$), so the Wald ratio is biased towards zero; select instruments in one sample and estimate in a second ([Jiang et al. 2022](https://doi.org/10.1093/ije/dyac233) examine its empirical impact).
- **Sample overlap.** When the exposure and outcome GWAS share participants, IVW is biased towards the observational (confounded) association, and the bias grows as instruments weaken ([Burgess et al. 2016](https://doi.org/10.1002/gepi.21998)). Use non-overlapping samples or methods that model the overlap.
- **Weak instruments.** An $F$ below 10 biases two-sample MR towards the null and makes Egger estimates unreliable.
- **Measurement artefacts in pQTL.** Variants in or near the epitope or aptamer binding region change the assay signal without changing protein abundance; a cis-pQTL at a missense variant needs confirmation with a second assay platform or mass spectrometry.
- **Tissue and cell-type mismatch.** MR and coloc with the wrong tissue yield false negatives; with bulk tissue they confound cell composition and regulation.
- **Reverse causation and selection.** Steiger filtering helps with the first; case–control or collider selection bias in the outcome GWAS needs its own check.
