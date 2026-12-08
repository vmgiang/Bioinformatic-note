---
title: "2. Intermediate: regression and testing"
linkTitle: "Intermediate"
weight: 2
math: true
---

## 2.1 Linear regression

For a quantitative trait $y$ and an additive genotype dosage $x \in \{0,1,2\}$,

$$
y_i = \beta_0 + \beta\, x_i + \varepsilon_i, \qquad \varepsilon_i \sim N(0, \sigma^2).
$$

Least squares gives $\hat\beta = \sum (x_i - \bar x)(y_i - \bar y) / \sum (x_i - \bar x)^2$ and $\mathrm{SE}(\hat\beta) = \sqrt{\hat\sigma^2 / \sum (x_i-\bar x)^2}$ with $\hat\sigma^2 = \mathrm{RSS}/(n-2)$. A t-test with $n-2$ degrees of freedom tests $\beta = 0$.

> **Worked example: a single-SNP regression (illustrative data).** Ten individuals have dosages $x = 0,0,0,1,1,1,2,2,2,1$ and phenotype $y = 4.1, 5.0, 4.6, 5.2, 5.9, 5.4, 6.8, 6.1, 6.5, 5.7$. Then $\bar x = 1.0$, $\bar y = 5.53$ and $\sum (x_i - \bar x)^2 = 6$. The slope is $\hat\beta = 0.95$ per allele and the intercept is 4.58. The residual variance is $\hat\sigma^2 = 0.118$, so $\mathrm{SE} = \sqrt{0.118/6} = 0.140$, $t = 0.95/0.140 = 6.77$ on 8 degrees of freedom, $p = 1.4 \times 10^{-4}$, and $R^2 = 0.85$. In a real GWAS the same calculation is run a million times with covariates (age, sex, ancestry PCs) added as extra columns of the design matrix.

## 2.2 Logistic regression and GLMs with offsets

A **generalised linear model** (GLM) has three parts: a distribution for the response, a linear predictor $\eta = X\beta$, and a link function connecting them. Linear regression is the normal GLM with an identity link.

| GLM | Response | Link | Coefficient means | Use |
|---|---|---|---|---|
| Linear | Quantitative trait | identity | Change in trait per allele | Quantitative GWAS, eQTL |
| Logistic | Case/control | $\log(p/(1-p))$ | Log odds ratio per allele | Case–control GWAS |
| Poisson | Counts | $\log$ | Log rate ratio | Variant or event counts |
| Negative binomial | Overdispersed counts | $\log$ | Log fold change | RNA-seq, accessibility |

An **offset** is a term in the linear predictor with its coefficient fixed at 1. It is used when each observation has a different "exposure": the number of callable bases, the library size, the transcript length.

$$
\log \mathbb{E}[K_i] = \log(\text{exposure}_i) + x_i^\top \beta .
$$

> **Worked example: rare variants per callable megabase (illustrative).** Cohort A has 30 rare variants in 10 callable Mb; cohort B has 107 in 26 Mb. The rates are $30/10 = 3.00$ and $107/26 = 4.12$ per Mb, a rate ratio of $1.37$. Comparing raw counts (30 versus 107) would suggest a 3.6-fold difference that is only a difference in callable sequence. In the Poisson model, $\log \text{RR} = 0.316$ with $\mathrm{SE} = \sqrt{1/30 + 1/107} = 0.207$, $z = 1.53$, $p = 0.13$, and the 95% interval for the rate ratio is 0.92 to 2.06. This is the same mechanism as the tximport length offset and the DESeq2 size factors ([Chapter 3](../../bulk-rnaseq/)).

## 2.3 Wald, score and likelihood-ratio tests

Three tests ask whether a coefficient is zero. They agree when the sample is large and the likelihood is close to quadratic, and they differ in what must be fitted.

| Test | Needs | Statistic | Good for |
|---|---|---|---|
| Wald | Full model only | $(\hat\beta/\mathrm{SE})^2$ | Reporting effect sizes and confidence intervals |
| Score (Rao) | Null model only | $U(0)^2 / I(0)$ | Millions of tests (fit the null once); rare variants; SPA corrections |
| Likelihood ratio | Both fits | $2(\ell_1 - \ell_0)$ | Nested models, several parameters, the most reliable at small $n$ |

All three are $\chi^2_1$ under the null for one parameter.

> **Worked example: one case–control SNP, three tests.** 300 cases and 300 controls with genotype counts (0, 1, 2 alleles): cases 100 / 120 / 80 and controls 150 / 100 / 50. Fit a logistic model with the dosage as predictor.
>
> 1. **Fit.** Maximum likelihood gives $\hat\beta = 0.458$ (odds ratio 1.58 per allele), $\mathrm{SE} = 0.109$, log-likelihood $\ell_1 = -406.82$.
> 2. **Wald.** $\chi^2 = (0.458/0.109)^2 = 17.65$, $p = 2.6 \times 10^{-5}$.
> 3. **Likelihood ratio.** The null model has a single risk $300/600 = 0.5$ and $\ell_0 = 600 \ln 0.5 = -415.89$. So $\chi^2 = 2(-406.82 + 415.89) = 18.14$, $p = 2.1 \times 10^{-5}$.
> 4. **Score.** Without fitting the genotype effect, $U = \sum x_i (y_i - 0.5) = 40$ (the excess of alternative alleles in cases) and $I = 0.25 \sum (x_i - \bar x)^2 = 89$. Then $\chi^2 = 40^2/89 = 17.98$, $p = 2.2 \times 10^{-5}$. This particular score test is the **Cochran–Armitage trend test**.
>
> The three statistics (17.65, 17.98, 18.14) are close, as expected at $n = 600$ with a modest effect. With a rare variant or a very unbalanced case–control ratio they diverge, and the score test needs a saddlepoint correction (SAIGE, [Zhou et al. 2018](https://doi.org/10.1038/s41588-018-0184-y)) to stay calibrated.

**In code: Firth logistic regression.** For a rare variant whose carriers are all cases, ordinary maximum likelihood has no finite estimate (complete separation) and the Wald statistic is meaningless. Firth's penalty (the Jeffreys prior) adds a half-weighted hat-matrix term to the score and always gives a finite estimate. The function below is the standard modified-score iteration in 15 lines; in R the same fit is `logistf::logistf(y ~ g)`, and in large cohorts the approach is implemented in REGENIE's Firth option.

```python
import numpy as np
def firth_logit(X, y, iters=100, tol=1e-8):
    """Firth-penalised logistic regression (Heinze-Schemper modified score). X includes the intercept column."""
    n, k = X.shape; b = np.zeros(k)
    for _ in range(iters):
        p = 1 / (1 + np.exp(-X @ b)); W = p * (1 - p)
        XtWX = X.T @ (X * W[:, None]); inv = np.linalg.inv(XtWX)
        h = np.einsum("ij,jk,ik->i", X, inv, X) * W          # hat-matrix diagonal
        step = inv @ (X.T @ (y - p + h * (0.5 - p)))
        b += step
        if np.abs(step).max() < tol: break
    se = np.sqrt(np.diag(np.linalg.inv(X.T @ (X * (p * (1 - p))[:, None]))))
    return b, se
# complete separation: every carrier is a case (rare variant, 30 carriers)
rng = np.random.default_rng(0)
g = np.r_[np.zeros(470), np.ones(30)]; y = np.r_[rng.binomial(1, 0.3, 470), np.ones(30)]
X = np.column_stack([np.ones(500), g])
b, se = firth_logit(X, y)
print("Firth log-OR = %.2f (SE %.2f), OR = %.1f" % (b[1], se[1], np.exp(b[1])))
import statsmodels.api as sm
try:
    print(sm.Logit(y, X).fit(disp=0).params)          # ordinary ML: diverges or warns under separation
except Exception as e:
    print("ordinary logit failed:", type(e).__name__)
```

Expected output: a finite Firth log odds ratio (about 4.7, SE about 1.5) while the ordinary fit warns of non-convergence and returns a coefficient above 20 that would grow with more iterations. The SE here is the Wald value at the penalised estimate; for a confidence interval use the profile penalised likelihood (`logistf` does this).

## 2.4 Multiple testing

With $m$ tests at $p \lt 0.05$ you expect $0.05\,m$ false positives. Two error rates are in use. The **family-wise error rate** (FWER) is the chance of at least one false positive; **Bonferroni** controls it by testing at $\alpha/m$. The **false discovery rate** (FDR) is the expected fraction of false positives among the calls. The **Benjamini–Hochberg** (BH) step-up procedure ([Benjamini and Hochberg 1995](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)) sorts the p-values, finds the largest $i$ with $p_{(i)} \le (i/m)\,q$ and calls all up to it; its adjusted values are $q_{(i)} = \min_{j \ge i} \, p_{(j)}\, m / j$. The **Storey q-value** ([Storey and Tibshirani 2003](https://doi.org/10.1073/pnas.1530509100)) multiplies by an estimate of the proportion of true nulls, $\hat\pi_0 = \#\{p \gt \lambda\} / \bigl((1-\lambda)\,m\bigr)$, which is below 1 when true effects exist and so gains power.

> **Worked example: 15 p-values, three corrections (illustrative).** With $m = 15$, Bonferroni uses $0.05/15 = 0.0033$. For Storey take $\lambda = 0.5$: 5 of the 15 p-values exceed 0.5, so $\hat\pi_0 = 5/(0.5 \times 15) = 0.667$.
>
> | Rank $i$ | p | Bonferroni | $p\,m/i$ | BH q | Storey q |
> |---|---|---|---|---|---|
> | 1 | 0.0002 | 0.003 | 0.0030 | 0.0030 | 0.0020 |
> | 2 | 0.0009 | 0.0135 | 0.0068 | 0.0068 | 0.0045 |
> | 3 | 0.0021 | 0.0315 | 0.0105 | 0.0105 | 0.0070 |
> | 4 | 0.0123 | 0.185 | 0.0461 | 0.0461 | 0.0308 |
> | 5 | 0.0210 | 0.315 | 0.0630 | 0.0630 | 0.0420 |
> | 6 | 0.0380 | 0.570 | 0.0950 | 0.0883 | 0.0589 |
> | 7 | 0.0412 | 0.618 | 0.0883 | 0.0883 | 0.0589 |
> | 8 | 0.1100 | 1 | 0.2062 | 0.2062 | 0.1375 |
>
> (Ranks 9 to 15, with $p = 0.33$ to $0.98$, are never called.) The BH q-value for rank 6 is the minimum of its own 0.0950 and the values at later ranks (0.0883 at rank 7), which is the running minimum. At 5%: Bonferroni calls 3 hypotheses, BH calls 4 and Storey calls 5. They are not in conflict: they control different error rates, and the gain from BH and Storey grows when many true effects exist. For FDR control under correlated tests (as in GWAS across linked SNPs, or genes in a pathway) BH remains valid under positive dependence; the Benjamini–Yekutieli variant covers arbitrary dependence at lower power.

Fig. 19.2 draws the three thresholds on the sorted p-values.

{{< figure src="images/guide/g19_multitest.png" caption="**Fig. 19.2 | Bonferroni, Benjamini–Hochberg and Storey on the same 15 p-values.** The ten smallest of the illustrative p-values of the worked example, sorted, against their rank (log scale). Grey, the Bonferroni threshold 0.05/15; blue, the BH line 0.05 *i*/15; orange, the Storey line 0.05 *i*/(15 π̂₀) with π̂₀ = 0.667. Each procedure calls every hypothesis up to the largest rank whose p-value lies below its line: 3, 4 and 5 calls. Values from the example." >}}

**In code: Bonferroni, BH and Storey on 10,000 simulated tests.** 8,000 true nulls and 2,000 real effects (z about 3.5). `multipletests` gives the BH-adjusted values; the Storey estimate $\hat\pi_0$ at $\lambda = 0.5$ and the monotone q-value are written out (the R package `qvalue` does the same with a smoother over $\lambda$).

```python
import numpy as np
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests
rng = np.random.default_rng(5)
m0, m1 = 8000, 2000                                   # 80% true nulls, 20% real effects
p = np.r_[rng.uniform(size=m0), 2 * (1 - norm.cdf(rng.normal(3.5, 1, m1)))]
is_null = np.r_[np.ones(m0, bool), np.zeros(m1, bool)]
bh = multipletests(p, alpha=0.05, method="fdr_bh")[1]  # BH adjusted p-values
def storey_q(p, lam=0.5):
    m = len(p); pi0 = min(1.0, np.mean(p > lam) / (1 - lam))
    order = np.argsort(p); q = np.empty(m)
    q[order] = np.minimum.accumulate((pi0 * m * p[order] / np.arange(1, m + 1))[::-1])[::-1]
    return np.minimum(q, 1), pi0
q, pi0 = storey_q(p)
print("pi0 estimate %.3f (truth 0.800)" % pi0)
for name, v in [("Bonferroni", p * len(p)), ("BH", bh), ("Storey", q)]:
    call = v < 0.05
    print("%-10s calls %4d  false discoveries %3d (FDP %.3f)" % (name, call.sum(), (call & is_null).sum(), (call & is_null).sum() / max(call.sum(), 1)))
```

Expected output: $\hat\pi_0 = 0.799$ (truth 0.800); Bonferroni 321 calls, BH 1,713 and Storey 1,789, with realised false-discovery proportions 0.003, 0.043 and 0.053, all at or under the nominal 5% for the FDR methods.

## 2.5 Permutation tests and the bootstrap

A **permutation test** builds the null distribution from the data: if the label has no effect, shuffling it changes nothing. It needs no distributional assumption beyond exchangeability, and it is the usual guard against model mis-specification (the bulk-RNA-seq chapter's population-scale null tests, GSEA, eQTL FDR; [Chapter 3](../../bulk-rnaseq/)). With a Monte Carlo sample of $B$ shuffles and $b$ extreme ones, report $(b+1)/(B+1)$, never zero ([Phipson and Smyth 2010](https://doi.org/10.2202/1544-6115.1585)).

The **bootstrap** ([Efron 1979](https://doi.org/10.1214/aos/1176344552)) resamples the observed data with replacement to approximate the sampling distribution of a statistic, giving standard errors and intervals without a formula.

> **Worked example: exact permutation test and bootstrap (illustrative).** Group A: 5.1, 6.3, 5.8, 6.9; group B: 4.2, 4.9, 5.0, 5.5. The means are 6.025 and 4.900, a difference of 1.125. There are $\binom{8}{4} = 70$ ways to relabel four of the eight values as "A". Only 2 of the 70 relabelings give a difference of at least 1.125, so the one-sided exact p-value is $2/70 = 0.029$; counting absolute differences gives 4 of 70, two-sided $p = 0.057$. The equal-variance t-test gives $p = 0.052$ (6 degrees of freedom), close to the exact answer. The smallest attainable one-sided p-value here is $1/70 = 0.014$: with groups this small, a permutation test cannot reach genome-wide thresholds, however large the effect. A percentile bootstrap (10,000 resamples within groups, seed 1) gives a 95% interval for the difference of 0.35 to 1.90 and a standard error of 0.40; with $n = 4$ per group such an interval is itself unstable, and a bootstrap should not be trusted below roughly 20 observations.

## 2.6 Choosing a test: a working table

| Step | Tool | Why | Pitfall |
|---|---|---|---|
| Decide the data type | Counts, proportions, continuous | Fixes the distribution family | Using a normal model on small counts |
| Check mean–variance | Plot variance against mean per feature | Poisson, NB or beta-binomial? | Reading overdispersion as biology |
| Fit with covariates | GLM with offsets | Handles depth, length, ancestry | Offsets forgotten; covariates collinear with the exposure |
| Choose the test | Wald for reporting, score for scans, LRT for nested models | Speed against reliability | Wald at small $n$ or rare events |
| Check calibration | QQ-plot, genomic inflation $\lambda_{GC}$, permutation null | Inflated statistics produce false positives | Correcting inflation that is real polygenicity |
| Correct for multiplicity | BH or Storey for discoveries; Bonferroni for confirmatory loci | Controls the error rate you actually care about | Counting only the tests you reported |
| Report | Effect, interval, test, N, model | Reproducibility | Reporting p only |
