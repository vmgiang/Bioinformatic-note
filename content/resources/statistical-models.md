---
title: "19. Statistical models: a cheat-sheet"
linkTitle: "19. Statistical models"
weight: 19
math: true
---

A reference to the probability distributions, tests and models that recur across the genomics chapters: what each assumes, how to compute it by hand, where it breaks, and which chapter uses it.

## 1. Beginner: distributions for genomic data

### 1.1 How to read a model

A **statistical model** is a recipe for how data could have been generated, with a few unknown numbers (**parameters**) left free. The **likelihood** is the probability of the observed data seen as a function of the parameters; **maximum likelihood** picks the parameters that make the data most probable. Almost every method in this guide is a likelihood with a particular distribution inside it. Two properties decide which distribution fits:

- **The support**: counts (0, 1, 2, …), proportions (between 0 and 1), or real numbers.
- **The mean–variance relationship**: whether the spread is fixed, grows with the mean, or grows faster than the mean. Getting this wrong does not change the estimated mean much, but it makes the standard errors, and so every p-value, wrong.

| Distribution | Data | Mean | Variance | Typical genomic use |
|---|---|---|---|---|
| Binomial($n$, $p$) | Successes in $n$ trials | $np$ | $np(1-p)$ | Alternative-allele reads at a site |
| Poisson($\lambda$) | Counts of rare independent events | $\lambda$ | $\lambda$ | Read depth, peak background |
| Negative binomial($\mu$, $\alpha$) | Overdispersed counts | $\mu$ | $\mu + \alpha\mu^2$ | RNA-seq, Hi-C, ATAC counts |
| Beta-binomial($n$, $a$, $b$) | Overdispersed successes | $na/(a+b)$ | see 1.4 | Allele-specific expression, methylation |
| Multinomial($n$, $\mathbf{p}$) | Counts in $K$ categories | $n p_k$ | $n p_k(1-p_k)$ | Genotype classes, mutation types |
| Dirichlet-multinomial | Overdispersed categories | $n p_k$ | inflated, see 1.5 | Microbiome, intron usage |
| Normal | Real-valued trait | $\mu$ | $\sigma^2$ | Residuals, effect estimates |
| Log-normal | Positive, right-skewed | $e^{\mu+\sigma^2/2}$ | $(e^{\sigma^2}-1)e^{2\mu+\sigma^2}$ | Biomarker levels, expression |

### 1.2 Binomial and Poisson: the baseline for counts

**Binomial.** Each read covering a heterozygous site is an independent coin flip, alternative with probability 0.5. With $n$ reads the number of alternative reads $k$ has

$$
P(K = k) = \binom{n}{k} p^k (1-p)^{n-k}.
$$

> **Worked example: allele balance and a genotype likelihood.** A site has 30 reads. A called heterozygote with 8 alternative reads looks lopsided (expected 15). $P(K \le 8 \mid n=30, p=0.5) = 0.0081$, so the two-sided p-value is $0.016$: suspicious, but not impossible if many sites are checked. Now a different question at a site with 12 reads, 8 alternative, error rate $\epsilon = 0.01$. The likelihood of the data under each genotype is the binomial probability with $p = \epsilon$ (0/0), $0.5$ (0/1) or $1-\epsilon$ (1/1): $4.8 \times 10^{-14}$, $0.1208$ and $4.6 \times 10^{-6}$. With a uniform prior the posterior probability of 0/1 is $0.99996$. This is the genotype-likelihood calculation behind the variant callers discussed in [Chapter 1](../genetic-variation/) and [Chapter 2](../t2t-pangenome/).

**Poisson.** When $n$ is large and each event is rare, the binomial becomes Poisson with variance equal to the mean:

$$
P(K = k) = \frac{\lambda^k e^{-\lambda}}{k!}.
$$

> **Worked example: coverage as Poisson.** At mean depth 30×, the Poisson probability that a position has depth below 10 is $P(K \le 9) = 7.1 \times 10^{-6}$, and of reaching 45 or more is $P(K \ge 45) = 0.0063$. Real coverage has heavier tails than this (GC bias, mappability, copy number), which is exactly why the next distribution is needed. The same Poisson tail is the "local background" test used by peak callers ([Chapter 6](../chip-seq/), [Chapter 5](../chromatin-accessibility/)).

### 1.3 Negative binomial: counts with extra variation

Biological replicates differ in their true expression, not only through sampling. If the Poisson rate itself varies as a gamma distribution across replicates, the counts become negative binomial with

$$
\mathrm{Var}(K) = \mu + \alpha \mu^2 ,
$$

where $\alpha$ is the dispersion (the squared coefficient of variation of the hidden rate). As $\alpha \to 0$ it collapses to Poisson.

> **Worked example: why Poisson over-calls.** Mean count $\mu = 50$, dispersion $\alpha = 0.1$. Poisson variance is 50 (SD 7.1); the NB variance is $50 + 0.1 \times 2500 = 300$ (SD 17.3). The chance of seeing 80 or more counts when nothing has changed is $5.7 \times 10^{-5}$ under Poisson but $0.058$ under NB: a Poisson test would call a "significant" gene in about 1 null replicate in 17,000 instead of 1 in 17. Real data at this mean are NB-like. DESeq2 and edgeR shrink $\alpha$ across genes ([Chapter 3](../bulk-rnaseq/)); Hi-C loop calling and ATAC differential accessibility do the same ([Chapter 8](../hi-c/), [Chapter 5](../chromatin-accessibility/), [Chapter 4](../single-cell/)).

Fig. 19.1 shows both points: the variance grows quadratically, and a count that the Poisson calls extreme is ordinary under the negative binomial.

{{< figure src="images/guide/g19_meanvar.png" caption="**Fig. 19.1 | Overdispersion changes what counts as surprising.** **a**, Variance against mean for the Poisson (variance = μ) and the negative binomial with dispersion α = 0.1 (variance = μ + 0.1μ²); at μ = 50 the variances are 50 and 300. **b**, Probability of each count at mean 50 under both models; shaded, the upper tail *K* ≥ 80, which has probability 5.7 × 10⁻⁵ under the Poisson and 0.058 under the negative binomial. Computed from the distributions." >}}

**In code: fit the negative binomial.** Setup for every snippet in this chapter: `pip install numpy scipy statsmodels lifelines scikit-learn` (run with Python 3.13, numpy 2.5, scipy 1.18, statsmodels 0.15, lifelines 0.30, scikit-learn 1.9; each block is self-contained and uses simulated data with a fixed seed). The first part reproduces the tail probabilities of the worked example; the second fits an NB regression with a library-size offset and recovers the simulated log fold change (0.7) and dispersion (0.1).

```python
import numpy as np, statsmodels.api as sm
from scipy import stats
# (a) tail probability: Poisson vs NB at mu = 50, alpha = 0.1 (var = mu + alpha*mu^2)
mu, alpha = 50, 0.1
n = 1 / alpha                      # scipy's nbinom uses size n and p = n/(n+mu)
print("P(K>=80) Poisson %.2e  NB %.3f" % (stats.poisson.sf(79, mu), stats.nbinom.sf(79, n, n / (n + mu))))
# (b) fit an NB GLM with a library-size offset to simulated counts
rng = np.random.default_rng(1)
N = 400
group = rng.integers(0, 2, N)                       # 0 = control, 1 = treated
libsize = rng.uniform(0.5, 2.0, N)                  # sequencing depth factor
mean = 20 * libsize * np.exp(0.7 * group)           # true log fold change 0.7
y = rng.negative_binomial(n, n / (n + mean))        # true alpha = 0.1
X = sm.add_constant(group)
fit = sm.GLM(y, X, family=sm.families.NegativeBinomial(alpha=0.1),
             offset=np.log(libsize)).fit()
print(fit.params, fit.bse)                          # slope should be near 0.7
# alpha unknown: estimate it jointly by maximum likelihood
nb = sm.NegativeBinomial(y, X, offset=np.log(libsize)).fit(disp=0)
print("estimated alpha:", nb.params[-1])            # near 0.1
```

Expected output: `P(K>=80) Poisson 5.67e-05  NB 0.058`; a slope near 0.71 (SE about 0.04); estimated alpha near 0.10. In `statsmodels`, `NegativeBinomial(alpha=...)` in the GLM family takes the dispersion as $\alpha$ in $\mu + \alpha\mu^2$; `sm.NegativeBinomial` (NB2) estimates it.

### 1.4 Beta-binomial: proportions that vary between samples

If the success probability is itself Beta($a$, $b$) distributed, $K$ is beta-binomial. Its variance is the binomial variance times an inflation factor, with intra-class correlation $\rho = 1/(a+b+1)$:

$$
\mathrm{Var}(K) = n p (1-p)\,\bigl[1 + (n-1)\rho\bigr], \qquad p = \frac{a}{a+b}.
$$

> **Worked example: allele-specific expression.** $n = 30$ reads at a heterozygous SNP in RNA-seq, and the true allelic ratio varies between individuals around 0.5 with $a = b = 10$, so $\rho = 1/21 = 0.048$. Binomial variance is 7.5; beta-binomial variance is $7.5 \times (1 + 29/21) = 17.9$, an inflation of 2.4. A split of 24 reference to 6 alternative reads gives a one-sided p of $7.2 \times 10^{-4}$ under the binomial but $0.020$ under the beta-binomial, a 28-fold difference. This is why methylation callers and somatic SNV callers use beta-binomial rather than binomial models ([Chapter 7](../dna-methylation/), [Chapter 9](../cancer-genomics/)).

### 1.5 Multinomial and Dirichlet-multinomial

The multinomial extends the binomial to $K$ categories: the three genotypes, the 96 trinucleotide mutation classes, the taxa in a stool sample. The **Dirichlet-multinomial** lets the category probabilities vary between samples (Dirichlet parameters $\alpha_k$ with total $A = \sum_k \alpha_k$), which inflates every variance by the factor $(n + A)/(1 + A)$.

> **Worked example: Hardy–Weinberg as a multinomial test.** In 1,000 individuals the genotype counts are 510 / 380 / 110. The allele frequency is $(380 + 2 \times 110)/2000 = 0.30$, so the Hardy–Weinberg expectations are $1000 \times (0.49, 0.42, 0.09) = 490, 420, 90$. The chi-square statistic is
> $$\chi^2 = \frac{(510-490)^2}{490} + \frac{(380-420)^2}{420} + \frac{(110-90)^2}{90} = 0.82 + 3.81 + 4.44 = 9.07,$$
> with 1 degree of freedom (3 categories, minus 1, minus 1 estimated parameter), $p = 0.0026$. A deficit of heterozygotes points to genotyping error, population structure or inbreeding. This is the standard variant-level QC in [Chapter 1](../genetic-variation/).

> **Worked example: overdispersion in microbiome-like data.** Take three taxa with Dirichlet parameters $(4, 2, 1)$, so $A = 7$ and mean proportions $(0.571, 0.286, 0.143)$. With 100 reads, the multinomial variance of the first taxon is $100 \times 0.571 \times 0.429 = 24.5$. The inflation is $(100 + 7)/(1 + 7) = 13.4$, so the Dirichlet-multinomial variance is 327.6: a standard deviation of 18 reads instead of 5. LeafCutter uses the same model for intron usage ([Chapter 3](../bulk-rnaseq/)); microbiome differential-abundance models use it for taxon counts.

### 1.6 Normal and log-normal

The **normal** distribution is the model for residuals and for effect estimates ($\hat\beta$ is approximately normal by the central limit theorem even when the data are not). The **log-normal** describes positive quantities that are normal after taking logs: serum biomarkers, many expression levels, sequencing-library sizes.

> **Worked example: mean, median and the log scale.** If $\log y \sim N(\mu = 3, \sigma = 0.5)$, the median of $y$ is $e^{3} = 20.1$, the mean is $e^{3 + 0.125} = 22.8$ (above the median because of the right skew), and the central 95% range is $e^{3 \pm 1.96\times 0.5} = 7.5$ to $53.5$. Averaging on the raw scale and averaging on the log scale answer different questions; GWAS of biomarkers usually uses a log or rank-based inverse-normal transform.

## 2. Intermediate: regression and testing

### 2.1 Linear regression

For a quantitative trait $y$ and an additive genotype dosage $x \in \{0,1,2\}$,

$$
y_i = \beta_0 + \beta\, x_i + \varepsilon_i, \qquad \varepsilon_i \sim N(0, \sigma^2).
$$

Least squares gives $\hat\beta = \sum (x_i - \bar x)(y_i - \bar y) / \sum (x_i - \bar x)^2$ and $\mathrm{SE}(\hat\beta) = \sqrt{\hat\sigma^2 / \sum (x_i-\bar x)^2}$ with $\hat\sigma^2 = \mathrm{RSS}/(n-2)$. A t-test with $n-2$ degrees of freedom tests $\beta = 0$.

> **Worked example: a single-SNP regression (illustrative data).** Ten individuals have dosages $x = 0,0,0,1,1,1,2,2,2,1$ and phenotype $y = 4.1, 5.0, 4.6, 5.2, 5.9, 5.4, 6.8, 6.1, 6.5, 5.7$. Then $\bar x = 1.0$, $\bar y = 5.53$ and $\sum (x_i - \bar x)^2 = 6$. The slope is $\hat\beta = 0.95$ per allele and the intercept is 4.58. The residual variance is $\hat\sigma^2 = 0.118$, so $\mathrm{SE} = \sqrt{0.118/6} = 0.140$, $t = 0.95/0.140 = 6.77$ on 8 degrees of freedom, $p = 1.4 \times 10^{-4}$, and $R^2 = 0.85$. In a real GWAS the same calculation is run a million times with covariates (age, sex, ancestry PCs) added as extra columns of the design matrix.

### 2.2 Logistic regression and GLMs with offsets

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

> **Worked example: rare variants per callable megabase (illustrative).** Cohort A has 30 rare variants in 10 callable Mb; cohort B has 107 in 26 Mb. The rates are $30/10 = 3.00$ and $107/26 = 4.12$ per Mb, a rate ratio of $1.37$. Comparing raw counts (30 versus 107) would suggest a 3.6-fold difference that is only a difference in callable sequence. In the Poisson model, $\log \text{RR} = 0.316$ with $\mathrm{SE} = \sqrt{1/30 + 1/107} = 0.207$, $z = 1.53$, $p = 0.13$, and the 95% interval for the rate ratio is 0.92 to 2.06. This is the same mechanism as the tximport length offset and the DESeq2 size factors ([Chapter 3](../bulk-rnaseq/)).

### 2.3 Wald, score and likelihood-ratio tests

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

### 2.4 Multiple testing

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

### 2.5 Permutation tests and the bootstrap

A **permutation test** builds the null distribution from the data: if the label has no effect, shuffling it changes nothing. It needs no distributional assumption beyond exchangeability, and it is the usual guard against model mis-specification (the bulk-RNA-seq chapter's population-scale null tests, GSEA, eQTL FDR; [Chapter 3](../bulk-rnaseq/)). With a Monte Carlo sample of $B$ shuffles and $b$ extreme ones, report $(b+1)/(B+1)$, never zero ([Phipson and Smyth 2010](https://doi.org/10.2202/1544-6115.1585)).

The **bootstrap** ([Efron 1979](https://doi.org/10.1214/aos/1176344552)) resamples the observed data with replacement to approximate the sampling distribution of a statistic, giving standard errors and intervals without a formula.

> **Worked example: exact permutation test and bootstrap (illustrative).** Group A: 5.1, 6.3, 5.8, 6.9; group B: 4.2, 4.9, 5.0, 5.5. The means are 6.025 and 4.900, a difference of 1.125. There are $\binom{8}{4} = 70$ ways to relabel four of the eight values as "A". Only 2 of the 70 relabelings give a difference of at least 1.125, so the one-sided exact p-value is $2/70 = 0.029$; counting absolute differences gives 4 of 70, two-sided $p = 0.057$. The equal-variance t-test gives $p = 0.052$ (6 degrees of freedom), close to the exact answer. The smallest attainable one-sided p-value here is $1/70 = 0.014$: with groups this small, a permutation test cannot reach genome-wide thresholds, however large the effect. A percentile bootstrap (10,000 resamples within groups, seed 1) gives a 95% interval for the difference of 0.35 to 1.90 and a standard error of 0.40; with $n = 4$ per group such an interval is itself unstable, and a bootstrap should not be trusted below roughly 20 observations.

### 2.6 Choosing a test: a working table

| Step | Tool | Why | Pitfall |
|---|---|---|---|
| Decide the data type | Counts, proportions, continuous | Fixes the distribution family | Using a normal model on small counts |
| Check mean–variance | Plot variance against mean per feature | Poisson, NB or beta-binomial? | Reading overdispersion as biology |
| Fit with covariates | GLM with offsets | Handles depth, length, ancestry | Offsets forgotten; covariates collinear with the exposure |
| Choose the test | Wald for reporting, score for scans, LRT for nested models | Speed against reliability | Wald at small $n$ or rare events |
| Check calibration | QQ-plot, genomic inflation $\lambda_{GC}$, permutation null | Inflated statistics produce false positives | Correcting inflation that is real polygenicity |
| Correct for multiplicity | BH or Storey for discoveries; Bonferroni for confirmatory loci | Controls the error rate you actually care about | Counting only the tests you reported |
| Report | Effect, interval, test, N, model | Reproducibility | Reporting p only |

## 3. Advanced

### 3.1 Mixed models and the genetic relationship matrix

When individuals are related, or share fine-scale ancestry, their phenotypes are correlated beyond what the covariates explain. The **linear mixed model** adds a random polygenic effect:

$$
\mathbf{y} = X\boldsymbol\beta + \mathbf{g} + \boldsymbol\varepsilon, \qquad \mathbf{g} \sim N(0, \sigma_g^2 A), \qquad \boldsymbol\varepsilon \sim N(0, \sigma_e^2 I).
$$

$A$ is the **genetic relationship matrix** (GRM) estimated from the genotypes: with $M$ SNPs, allele frequencies $p_m$ and genotypes $x_{im}$,

$$
A_{ij} = \frac{1}{M}\sum_{m=1}^{M} \frac{(x_{im} - 2p_m)(x_{jm} - 2p_m)}{2 p_m (1-p_m)} .
$$

The variance components give the SNP heritability $h^2 = \sigma_g^2 / (\sigma_g^2 + \sigma_e^2)$, estimated by REML ([Yang et al. 2010](https://doi.org/10.1038/ng.608); GCTA, [Yang et al. 2011](https://doi.org/10.1016/j.ajhg.2010.11.011)). Large-$n$ implementations avoid the $N \times N$ inversion: BOLT-LMM ([Loh et al. 2015](https://doi.org/10.1038/ng.3190)) and REGENIE ([Mbatchou et al. 2021](https://doi.org/10.1038/s41588-021-00870-7)) use the same idea with leave-one-chromosome-out predictions, and SAIGE handles binary traits.

> **Worked example: two entries of a GRM (illustrative).** Four individuals at five SNPs, with dosages (rows are individuals): 
> (0,1,2,1,0), (1,1,2,0,0), (2,0,1,1,1), (0,2,0,1,2). The allele frequencies are $p = (0.375, 0.5, 0.625, 0.375, 0.375)$. Standardise each genotype by $(x - 2p)/\sqrt{2p(1-p)}$. Individual 1 becomes $(-1.095, 0, 1.095, 0.365, -1.095)$ and individual 2 becomes $(0.365, 0, 1.095, -1.095, -1.095)$. Their products are $-0.40, 0, 1.20, -0.40, 1.20$, which sum to 1.60, so $A_{12} = 1.60/5 = 0.32$. The diagonal is $A_{11} = (1.20 + 0 + 1.20 + 0.133 + 1.20)/5 = 0.747$. With only five SNPs these are very noisy (the same matrix gives $A_{44} = 2.0$, impossible for an outbred individual); with $10^5$ to $10^6$ SNPs, unrelated pairs sit near 0 and the diagonal near 1. Kinship thresholds and the sharing of the GRM across a large cohort are covered in [Chapter 1](../genetic-variation/).

**In code: a mixed model on a GRM.** 1,000 individuals in 100 families, 2,000 SNPs; the polygenic effect is drawn from $N(0, h^2 A)$ with $h^2 = 0.5$ and recovered by REML. The trick used by GEMMA and FaST-LMM is to eigendecompose $A$ once, after which every evaluation of the likelihood is $O(N)$. This is not the leave-one-chromosome-out machinery of REGENIE or BOLT-LMM, only the model they approximate.

```python
import numpy as np
from scipy.optimize import minimize_scalar
rng = np.random.default_rng(2)
N, M, h2_true = 1000, 2000, 0.5
# genotypes with structure: 100 families of 10 siblings/cousins share a mix of founders' alleles
pf = rng.uniform(0.1, 0.9, M)
fam = np.repeat(rng.binomial(2, pf, (100, M)), 10, axis=0)             # family founder genotype
G = np.where(rng.uniform(size=(N, M)) < 0.5, fam, rng.binomial(2, pf, (N, M))).astype(float)
p = G.mean(0) / 2; Z = (G - 2 * p) / np.sqrt(2 * p * (1 - p))
A = Z @ Z.T / M                                                          # GRM, as in the formula above
g = rng.multivariate_normal(np.zeros(N), h2_true * A)                    # polygenic effect
y = g + rng.normal(0, np.sqrt(1 - h2_true), N)
# REML for y = mu + g + e with var = sg2*A + se2*I, via eigendecomposition of A (one O(N^3) step)
lam, U = np.linalg.eigh(A); lam = np.clip(lam, 0, None); yt = U.T @ y; ones = U.T @ np.ones(N)
def negreml(h2):                                   # profile over total variance, y standardised
    d = h2 * lam + (1 - h2)                        # eigenvalues of V / s2
    beta = (ones @ (yt / d)) / (ones @ (ones / d))
    r = yt - beta * ones
    s2 = (r @ (r / d)) / (N - 1)
    return 0.5 * (np.sum(np.log(d)) + np.log(ones @ (ones / d)) + (N - 1) * np.log(s2))
res = minimize_scalar(negreml, bounds=(1e-4, 1 - 1e-4), method="bounded")
print("REML h2 = %.2f (simulated 0.50)" % res.x)
```

Expected output: `REML h2 = 0.52 (simulated 0.50)` (runs in a few seconds on a laptop; a single-seed estimate varies by about $\pm 0.05$).

### 3.2 Empirical Bayes and shrinkage

Estimates from many noisy features (SNP effects, gene fold changes, dispersions) are best treated as draws from a common distribution. The **empirical Bayes** step estimates that distribution from the whole set and uses it as the prior. With a normal prior of variance $\tau^2$ and an estimate $\hat\beta$ with standard error $s$, the posterior mean and variance are

$$
\tilde\beta = \frac{\tau^2}{\tau^2 + s^2}\,\hat\beta, \qquad \mathrm{Var}(\beta \mid \hat\beta) = \frac{\tau^2 s^2}{\tau^2 + s^2}.
$$

The noisier the estimate, the harder it is pulled to zero. This counters the **winner's curse**: the SNPs selected for passing a threshold are those whose noise happened to be positive. DESeq2 (dispersion and fold change), limma (variances) and the adaptive shrinkage method ash ([Stephens 2017](https://doi.org/10.1093/biostatistics/kxw041)) are all instances.

> **Worked example: shrinking four SNP effects (illustrative).** Assume a prior standard deviation 0.08 ($\tau^2 = 0.0064$), estimated from many SNPs. The four estimates are
>
> | SNP | $\hat\beta$ | SE | $z$ | Shrink factor | $\tilde\beta$ |
> |---|---|---|---|---|---|
> | 1 | 0.30 | 0.10 | 3.0 | 0.0064/(0.0064+0.0100) = 0.39 | 0.117 |
> | 2 | 0.12 | 0.04 | 3.0 | 0.0064/(0.0064+0.0016) = 0.80 | 0.096 |
> | 3 | 0.05 | 0.05 | 1.0 | 0.72 | 0.036 |
> | 4 | −0.02 | 0.04 | −0.5 | 0.80 | −0.016 |
>
> SNPs 1 and 2 have the same $z$ score but SNP 1 is a much larger and much noisier estimate: after shrinkage its effect (0.117) is only 22% above SNP 2's (0.096), not 2.5 times as large. Ranking by $z$ and ranking by shrunken effect differ, and for effect-size comparison, polygenic scores and replication the shrunken value is the better estimate.

### 3.3 The EM algorithm

When some variables are hidden (which component a data point came from, which transcript a read came from), the likelihood is hard to maximise directly. The **EM algorithm** ([Dempster et al. 1977](https://doi.org/10.1111/j.2517-6161.1977.tb01600.x)) alternates two steps and never decreases the likelihood: the **E step** computes the expected value of the hidden labels given the current parameters (responsibilities), and the **M step** re-estimates the parameters as if those expectations were observed. Salmon and kallisto's transcript quantification ([Chapter 3](../bulk-rnaseq/)), mixture models for allele fractions ([Chapter 9](../cancer-genomics/)) and the Baum–Welch fitting of hidden Markov models are EM.

> **Worked example: a two-component mixture, one full iteration.** Six observations $x = 0.8, 1.1, 1.6, 2.6, 3.1, 3.5$ are from two groups with a known common standard deviation $\sigma = 0.8$ (kept fixed to make the arithmetic short). Start with $\pi = 0.5$ (the share in group 1) and means $\mu_0 = 1$, $\mu_1 = 3$.
>
> 1. **E step.** For each point the responsibility of group 1 is $r_i = \pi f_1(x_i) / [\pi f_1(x_i) + (1-\pi) f_0(x_i)]$ with $f_k$ the $N(\mu_k, 0.8^2)$ density. For $x = 1.6$: $f_0 = 0.3764$, $f_1 = 0.1078$, so $r = 0.1078/(0.1078 + 0.3764) = 0.2227$. All six: $0.023, 0.057, 0.223, 0.867, 0.969, 0.991$.
> 2. **M step.** $\sum r_i = 3.129$, so $\pi = 3.129/6 = 0.5215$. The weighted means are $\mu_1 = \sum r_i x_i / \sum r_i = 9.163/3.129 = 2.928$ and $\mu_0 = \sum (1-r_i) x_i / \sum (1-r_i) = 3.537/2.871 = 1.232$.
> 3. **Repeat.** The log-likelihood rises from $-8.465$ to $-8.298$ (iteration 2), $-8.286$ (iteration 3) and settles at $-8.282$ with $\pi = 0.491$, $\mu_0 = 1.339$, $\mu_1 = 2.925$.
>
> The point at 1.6 is the instructive one: its responsibility ends at 0.21, so it is counted as mostly, not entirely, group 0. This "soft assignment" is why EM beats hard clustering when groups overlap. EM finds a **local** maximum: run it from several starts, and watch for variance collapsing onto a single point.

**In code: EM for the two-component mixture.** This reproduces the worked example: log-likelihood $-8.465$ at the start, responsibilities 0.023 to 0.991 after the first E step, and convergence to $\pi = 0.491$, $\mu_0 = 1.339$, $\mu_1 = 2.925$. For a real mixture (unknown $\sigma$, many components) use `sklearn.mixture.GaussianMixture`, which runs the same loop with several random starts.

```python
import numpy as np
from scipy.stats import norm
x = np.array([0.8, 1.1, 1.6, 2.6, 3.1, 3.5]); sd = 0.8
pi, mu0, mu1 = 0.5, 1.0, 3.0
for it in range(1, 31):
    f0, f1 = norm.pdf(x, mu0, sd), norm.pdf(x, mu1, sd)
    ll = np.log((1 - pi) * f0 + pi * f1).sum()                  # log-likelihood at the current parameters
    r = pi * f1 / (pi * f1 + (1 - pi) * f0)                      # E step: responsibility of group 1
    pi, mu1, mu0 = r.mean(), (r * x).sum() / r.sum(), ((1 - r) * x).sum() / (1 - r).sum()   # M step
    if it in (1, 2, 3, 30): print(it, round(ll, 3), np.round(r, 3) if it == 1 else "")
print("pi=%.3f mu0=%.3f mu1=%.3f" % (pi, mu0, mu1))
```

Expected output: log-likelihoods $-8.465, -8.298, -8.286$ at iterations 1 to 3 and $-8.282$ at iteration 30.

### 3.4 Hidden Markov models

An HMM has a hidden state that changes along the genome (copy-number state, haplotype copying, chromatin state, methylation state) and an observation emitted from each state. It is specified by initial probabilities, transition probabilities (sticky states have large diagonals) and emission distributions. The **forward algorithm** computes the probability of the state at each position given the data so far: predict with the transition matrix, then multiply by the emission and renormalise.

> **Worked example: a copy-number forward step.** States: loss (mean logR $-0.5$), neutral (0), gain ($+0.4$), all with emission SD 0.25. Initial probabilities $(0.05, 0.90, 0.05)$. Transitions: loss stays with 0.95 (to neutral 0.04, gain 0.01), neutral stays with 0.98 (0.01 and 0.01), gain stays with 0.95 (to neutral 0.04, to loss 0.01). Probes in order: logR $= 0.02, -0.41, -0.30, -0.46, -0.38, -0.44$.
>
> 1. **Probe 1 (0.02).** Emission densities (loss, neutral, gain) are $0.183, 1.591, 0.503$. Multiplied by the initial probabilities and normalised (sum 1.466): $(0.006, 0.977, 0.017)$.
> 2. **Probe 2 ($-0.41$).** Predict: loss $0.006 \times 0.95 + 0.977 \times 0.01 + 0.017 \times 0.01 = 0.0159$; neutral 0.958; gain 0.0261. Emissions: $1.496, 0.416, 0.008$. Product normalised (sum 0.422): $(0.056, 0.943, 0.0005)$.
> 3. **Probe 3 ($-0.30$).** Predict $(0.063, 0.927, 0.011)$, emissions $(1.159, 0.777, 0.032)$, normalised $(0.092, 0.908, 0.0004)$.
> 4. **Probes 4 to 6.** The posterior of loss goes $0.367, 0.612, 0.869$.
>
> Three probes with a clearly negative logR are still not enough to overrule a neutral state that is expected to persist (0.092 after three); six are. This is the behaviour that makes HMM segmenters robust to single noisy probes, and it is also the reason they miss very short events. The **Viterbi** algorithm replaces sums with maxima to give the single best state path, and Baum–Welch (EM) fits the parameters ([Rabiner 1989](https://doi.org/10.1109/5.18626)). The Li–Stephens model for phasing and imputation ([Chapter 1](../genetic-variation/), [Chapter 2](../t2t-pangenome/)) is an HMM whose states are reference haplotypes; ChromHMM and methylation segmenters are HMMs too ([Chapter 6](../chip-seq/), [Chapter 7](../dna-methylation/)).

**In code: one forward pass.** The same six probes as the worked example. The two lines inside the loop are the whole algorithm: predict with the transition matrix, multiply by the emission density, renormalise. For fitting (Baum–Welch) and Viterbi decoding on real data use `hmmlearn` (`GaussianHMM`).

```python
import numpy as np
from scipy.stats import norm
mu = np.array([-0.5, 0.0, 0.4]); sd = 0.25                          # loss, neutral, gain
T = np.array([[0.95, 0.04, 0.01], [0.01, 0.98, 0.01], [0.01, 0.04, 0.95]])   # rows = from-state
alpha = np.array([0.05, 0.90, 0.05])                                  # initial probabilities
logr = [0.02, -0.41, -0.30, -0.46, -0.38, -0.44]
for t, o in enumerate(logr):
    pred = alpha if t == 0 else alpha @ T                             # predict with the transition matrix
    alpha = pred * norm.pdf(o, mu, sd); alpha /= alpha.sum()          # multiply by emission, renormalise
    print("probe %d  P(loss, neutral, gain) = %s" % (t + 1, np.round(alpha, 4)))
```

Expected output: posterior of the loss state 0.006, 0.056, 0.092, 0.367, 0.612, 0.869 for probes 1 to 6, matching the hand calculation.

### 3.5 Bayesian fine-mapping and approximate Bayes factors

A GWAS gives $\hat\beta$ and SE per variant. **Wakefield's approximate Bayes factor** ([Wakefield 2009](https://doi.org/10.1002/gepi.20359)) puts a normal prior $N(0, W)$ on the true effect and compares association with no association using only $\hat\beta$ and SE. With $V = \mathrm{SE}^2$, $z = \hat\beta/\mathrm{SE}$ and $r = W/(V + W)$,

$$
\mathrm{ABF} = \sqrt{1 - r}\;\exp\!\left(\frac{z^2 r}{2}\right).
$$

Under the **single-causal-variant assumption** in a locus, the posterior inclusion probability (PIP) of variant $j$ is $\mathrm{ABF}_j / \sum_k \mathrm{ABF}_k$ ([Maller et al. 2012](https://doi.org/10.1038/ng.2435)). Several causal variants require SuSiE ([Wang et al. 2020](https://doi.org/10.1111/rssb.12388)), which sums several single-effect components and needs an LD matrix matched to the GWAS sample.

> **Worked example: four variants in a locus (illustrative).** Prior SD 0.2 ($W = 0.04$), SE 0.03 for all (so $r = 0.04/(0.0009 + 0.04) = 0.978$). Effects 0.12, 0.105, 0.06 and 0.02 give $z = 4.0, 3.5, 2.0$ and $0.67$.
>
> | Variant | $z$ | ABF | PIP |
> |---|---|---|---|
> | 1 | 4.0 | 370.8 | 0.860 |
> | 2 | 3.5 | 59.3 | 0.137 |
> | 3 | 2.0 | 1.05 | 0.002 |
> | 4 | 0.67 | 0.18 | 0.0004 |
>
> The sum is 431.3. The 95% credible set needs variants 1 and 2 ($0.860 + 0.137 = 0.997$). The z score of 4.0 versus 3.5 sounds like a small difference but is a 6-fold difference in Bayes factor; and the answer would change if variants 1 and 2 were in near-perfect LD, which this model cannot see on its own. Details of credible sets and LD are in [Chapter 1](../genetic-variation/).

**In code: Wakefield ABF and posterior inclusion probabilities.** Four variants with prior SD 0.2 and SE 0.03, as in the worked example. The credible set is built by sorting PIPs and accumulating to 95%.

```python
import numpy as np
beta = np.array([0.12, 0.105, 0.06, 0.02]); se = np.full(4, 0.03); W = 0.2 ** 2
V = se ** 2; z = beta / se; r = W / (V + W)
abf = np.sqrt(1 - r) * np.exp(z ** 2 * r / 2)                         # Wakefield (2009) approximate Bayes factor
pip = abf / abf.sum()                                                  # single-causal-variant PIP
order = np.argsort(-pip); n_cs = np.searchsorted(np.cumsum(pip[order]), 0.95) + 1
print("ABF", abf.round(2), "PIP", pip.round(4), "95%% credible set = variants %s" % (order[:n_cs] + 1))
```

Expected output: ABF 370.8, 59.3, 1.05, 0.18; PIP 0.860, 0.137, 0.002, 0.0004; credible set = variants 1 and 2.

### 3.6 Meta-analysis: fixed versus random effects

**Fixed-effect** meta-analysis assumes one true effect shared by all studies and combines estimates with inverse-variance weights $w_k = 1/s_k^2$ (METAL, [Willer et al. 2010](https://doi.org/10.1093/bioinformatics/btq340)). **Random-effects** meta-analysis assumes each study's true effect varies around a mean with variance $\tau^2$, and weights by $1/(s_k^2 + \tau^2)$. Heterogeneity is measured by Cochran's $Q = \sum w_k(\hat\beta_k - \hat\beta_{\text{FE}})^2$, by $I^2 = (Q - (K-1))/Q$, the share of variation beyond chance ([Higgins and Thompson 2002](https://doi.org/10.1002/sim.1186); [Higgins et al. 2003](https://doi.org/10.1136/bmj.327.7414.557)), and by the DerSimonian–Laird moment estimate

$$
\hat\tau^2 = \max\!\left(0,\ \frac{Q - (K-1)}{\sum w_k - \sum w_k^2 / \sum w_k}\right)
$$

([DerSimonian and Laird 1986](https://doi.org/10.1016/0197-2456%2886%2990046-2)).

> **Worked example: four cohorts (illustrative).** Estimates (SE): 0.10 (0.05), 0.25 (0.08), 0.18 (0.06), 0.45 (0.10).
>
> 1. **Weights.** $1/\mathrm{SE}^2 = 400, 156.25, 277.8, 100$; total 934.0.
> 2. **Fixed effect.** $\hat\beta_{\text{FE}} = (40 + 39.06 + 50 + 45)/934.0 = 0.186$, $\mathrm{SE} = 1/\sqrt{934.0} = 0.0327$, $z = 5.70$, $p = 1.2 \times 10^{-8}$.
> 3. **Heterogeneity.** $Q = 10.58$ on 3 degrees of freedom, $p = 0.014$. $I^2 = (10.58 - 3)/10.58 = 71.6\%$.
> 4. **Between-study variance.** $\sum w_k^2 = 271{,}574$, so $\sum w_k^2/\sum w_k = 290.7$ and the denominator is $934.0 - 290.7 = 643.3$. Then $\hat\tau^2 = (10.58 - 3)/643.3 = 0.0118$ ($\tau = 0.11$).
> 5. **Random effects.** Weights become $1/(\mathrm{SE}^2 + 0.0118) = 70.0, 55.0, 65.0, 45.9$; $\hat\beta_{\text{RE}} = 0.225$, $\mathrm{SE} = 0.065$, $z = 3.46$, $p = 5.4 \times 10^{-4}$, with a 95% confidence interval of 0.098 to 0.353.
>
> The pooled effect moves from 0.186 to 0.225, the standard error doubles, and the p-value weakens by four orders of magnitude: heterogeneity is paid for. The 95% **prediction interval** for a new cohort's true effect, $\hat\beta_{\text{RE}} \pm t_{K-2}\sqrt{\hat\tau^2 + \mathrm{SE}^2}$, is $-0.32$ to $0.77$: wide, as it should be with four studies. Use fixed-effect meta-analysis for homogeneous cohorts of one ancestry, random effects or ancestry-aware methods when $I^2$ is high, and check that heterogeneity is not due to one different imputation panel or phenotype definition.

**In code: inverse-variance fixed and random-effects meta-analysis.** The four cohorts of the worked example. For many variants, vectorise the same arithmetic over arrays of effects and standard errors (METAL does this per SNP); for regression-style meta-analysis with moderators use R `metafor::rma()`.

```python
import numpy as np
from scipy import stats
b = np.array([0.10, 0.25, 0.18, 0.45]); se = np.array([0.05, 0.08, 0.06, 0.10]); K = len(b)
w = 1 / se ** 2; fe = (w * b).sum() / w.sum(); se_fe = w.sum() ** -0.5
Q = (w * (b - fe) ** 2).sum(); I2 = max(0, (Q - (K - 1)) / Q)
tau2 = max(0, (Q - (K - 1)) / (w.sum() - (w ** 2).sum() / w.sum()))   # DerSimonian-Laird
wr = 1 / (se ** 2 + tau2); re = (wr * b).sum() / wr.sum(); se_re = wr.sum() ** -0.5
print("FE %.3f (SE %.4f, p %.1e)" % (fe, se_fe, 2 * stats.norm.sf(fe / se_fe)))
print("Q %.2f (p %.3f)  I2 %.1f%%  tau2 %.4f" % (Q, stats.chi2.sf(Q, K - 1), 100 * I2, tau2))
t = stats.t.ppf(0.975, K - 2); half = t * np.sqrt(tau2 + se_re ** 2)
print("RE %.3f (SE %.3f, p %.1e)  95%% prediction interval %.2f to %.2f" % (re, se_re, 2 * stats.norm.sf(re / se_re), re - half, re + half))
```

Expected output: fixed effect 0.186 (SE 0.0327, $p$ = 1.2e-08); $Q$ = 10.58, $I^2$ = 71.6%, $\hat\tau^2$ = 0.0118; random effect 0.225 (SE 0.065) with prediction interval $-0.32$ to 0.77.

### 3.7 Dimensionality reduction: PCA and the Marchenko–Pastur edge

**PCA** rotates the data to orthogonal axes of decreasing variance; the eigenvalues of the sample covariance (or of the GRM) give the variance on each axis. Genotype PCA captures ancestry ([Patterson et al. 2006](https://doi.org/10.1371/journal.pgen.0020190)); expression and single-cell PCA capture batch and cell type. The practical question is **how many components are real**. For pure noise with $N$ samples and $M$ standardised features (aspect ratio $\gamma = N/M$), the eigenvalues of $\frac{1}{M} ZZ^\top$ do not sit at 1: they spread between the **Marchenko–Pastur** edges $(1 \pm \sqrt{\gamma})^2$. A component is evidence of structure only if its eigenvalue is clearly above the upper edge (and the Tracy–Widom distribution gives the fluctuation of the largest eigenvalue, the basis of the significance test in the EIGENSOFT eigenanalysis of Patterson et al.).

> **Worked example: where does noise end?** With $N = 500$ individuals and $M = 2000$ SNPs, $\gamma = 0.25$, so the noise eigenvalues fill $(1 - 0.5)^2 = 0.25$ to $(1 + 0.5)^2 = 2.25$. A simulation of pure Gaussian noise (seed 3) gave a largest eigenvalue of 2.22 and a smallest of 0.25, as predicted. A top eigenvalue of 4.1 would be real structure; one of 2.0 is noise although it is "twice the average". With $N = 1000$ and $M = 10^5$, $\gamma = 0.01$ and the edge is $1.1^2 = 1.21$, so more SNPs make small real components easier to detect. A real component with population eigenvalue $\ell$ is only detectable if $\ell \gt 1 + \sqrt\gamma$ (here 1.5 for $\gamma = 0.25$); below that, it is hidden inside the noise bulk.

**In code: the Marchenko–Pastur edge.** Pure noise with $N = 500$ and $M = 2000$ should fill $(0.25, 2.25)$. The second part adds two real axes of variation and counts the eigenvalues that clear the upper edge. For genotype data standardise each SNP first and use `numpy.linalg.eigvalsh` on the $N \times N$ matrix as here, or a truncated SVD (`scipy.sparse.linalg.svds`) when $N$ is large.

```python
import numpy as np
rng = np.random.default_rng(3)
N, M = 500, 2000; gamma = N / M
Z = rng.standard_normal((N, M))                       # pure noise, standardised features
ev = np.linalg.eigvalsh(Z @ Z.T / M)                  # N eigenvalues of (1/M) Z Z^T
lo, hi = (1 - np.sqrt(gamma)) ** 2, (1 + np.sqrt(gamma)) ** 2
print("MP edges %.2f to %.2f; observed %.2f to %.2f" % (lo, hi, ev.min(), ev.max()))
# add two real axes of structure and count eigenvalues above the upper edge
S = Z + np.outer(rng.standard_normal(N), rng.standard_normal(M)) * 0.8 \
      + np.outer(rng.standard_normal(N), rng.standard_normal(M)) * 0.6
ev2 = np.linalg.eigvalsh(S @ S.T / M)[::-1]
print("top 5 eigenvalues:", ev2[:5].round(2), "-> components above the edge:", int((ev2 > hi).sum()))
```

Expected output: edges 0.25 to 2.25 with observed 0.25 to 2.22, and two eigenvalues (about 319 and 188) far above the edge; the next three (about 2.2) are at the noise edge.

### 3.8 Clustering and its circularity

Clustering (k-means, Leiden, hierarchical) always returns groups, whether or not any exist. The trap is **double dipping**: define groups from the data, then test the same data for differences between them. The test is then guaranteed to look significant ([Kriegeskorte et al. 2009](https://doi.org/10.1038/nn.2303); for single-cell data, [Zhang et al. 2019](https://doi.org/10.1016/j.cels.2019.07.012)).

> **Worked example: significant genes from pure noise (simulation, seed 7).** 200 "cells" with 20 "genes" drawn independently from $N(0,1)$ have no structure. K-means with $k=2$ returns clusters of 117 and 83. A t-test of each gene between clusters gives 7 of 20 genes at $p \lt 0.05$, and the smallest p-value is $1.3 \times 10^{-16}$. The same effect appears at scale: splitting 200 noise cells by their first principal component over 2,000 genes gives 191 genes at $p \lt 0.05$ (100 expected) and 17 at $p \lt 0.001$ (2 expected).

Remedies: selective-inference tests that condition on the clustering ([Gao et al. 2022](https://doi.org/10.1080/01621459.2022.2116331)), data thinning or sample splitting (cluster on one half, test on the other), and treating the clusters as hypotheses to validate in independent data. This is the central caution of [Chapter 4](../single-cell/) and applies to any "subtype" analysis in [Chapter 9](../cancer-genomics/).

### 3.9 Survival analysis: Kaplan–Meier and Cox

Time-to-event data are **censored**: some patients are still event-free at the last follow-up, and discarding them biases the estimate. The **Kaplan–Meier** estimator ([Kaplan and Meier 1958](https://doi.org/10.1080/01621459.1958.10501452)) multiplies, at each event time, the fraction who survive it: $\hat S(t) = \prod_{t_j \le t} (1 - d_j/n_j)$ with $d_j$ events among $n_j$ at risk. The **Cox model** ([Cox 1972](https://doi.org/10.1111/j.2517-6161.1972.tb00899.x)) writes the hazard as $h(t \mid x) = h_0(t)\exp(x^\top\beta)$ and estimates $\beta$ from the **partial likelihood**, in which each event contributes the probability that it was that patient, among those at risk.

> **Worked example: Kaplan–Meier by hand (illustrative).** Ten patients with times (months) 3, 5, 5, 8, 10, 12, 12, 15, 18, 20; events at 3, 5 (one of the two), 8, 10, 12 (one of the two), 15, 20, and censored at 5 (one), 12 (one) and 18.
>
> | Time | At risk $n_j$ | Events $d_j$ | Censored | $1 - d_j/n_j$ | $\hat S(t)$ |
> |---|---|---|---|---|---|
> | 3 | 10 | 1 | 0 | 0.900 | 0.900 |
> | 5 | 9 | 1 | 1 | 0.889 | 0.800 |
> | 8 | 7 | 1 | 0 | 0.857 | 0.686 |
> | 10 | 6 | 1 | 0 | 0.833 | 0.571 |
> | 12 | 5 | 1 | 1 | 0.800 | 0.457 |
> | 15 | 3 | 1 | 0 | 0.667 | 0.305 |
> | 20 | 1 | 1 | 0 | 0.000 | 0.000 |
>
> The patient censored at 5 leaves the risk set without lowering $\hat S$; the median survival is the first time $\hat S \le 0.5$, here 12 months. Treating the censored patients as events would give a lower curve; dropping them would raise it. For a Cox fit on the same data with a binary marker that alternates between patients, the first event (time 3) contributes $1/(5 + 5e^{\beta})$ to the partial likelihood (all ten at risk, five carrying the marker). The maximum is at $\hat\beta = 0.435$ (hazard ratio 1.54, $\mathrm{SE} = 0.87$, score test $p = 0.62$): with ten patients and seven events no association can be claimed. A rule of thumb is at least ten events per fitted parameter.

Check the proportional-hazards assumption (Schoenfeld residuals), do not dichotomise continuous markers at the "optimal" cut-off, and use competing-risk models when other events preclude the one of interest.

**In code: Kaplan–Meier and Cox with `lifelines`.** The ten patients of the worked example. In R the equivalent is `survfit(Surv(time, event) ~ 1)` and `coxph(Surv(time, event) ~ marker)` from the `survival` package. Check the proportional-hazards assumption with `cox.check_assumptions(df)` (lifelines) or `cox.zph()` (R).

```python
import pandas as pd
from lifelines import KaplanMeierFitter, CoxPHFitter
# the ten patients of the worked example; event = 0 means censored
time  = [3, 5, 5, 8, 10, 12, 12, 15, 18, 20]
event = [1, 1, 0, 1,  1,  1,  0,  1,  0,  1]
marker = [0, 1, 0, 1, 0, 1, 0, 1, 0, 1]                 # binary marker alternating between patients
df = pd.DataFrame({"time": time, "event": event, "marker": marker})
km = KaplanMeierFitter().fit(df["time"], df["event"])
print(km.survival_function_.round(3).T)
print("median survival:", km.median_survival_time_)
cox = CoxPHFitter().fit(df, duration_col="time", event_col="event")
cox.print_summary(decimals=2, columns=["coef", "exp(coef)", "se(coef)", "p"])
```

Expected output: $\hat S$ = 0.9, 0.8, 0.686, 0.571, 0.457, 0.305, 0.305 (at 18, censored), 0 (at 20); median survival 12; Cox coefficient 0.43 (hazard ratio 1.54, SE 0.87, $p$ = 0.62). The alternating marker is `[0, 1, 0, 1, 0, 1, 0, 1, 0, 1]` in order of patients.

### 3.10 Prediction and evaluation

A model for prediction (a polygenic score, a classifier, a variant-effect model) is judged on **new data**, not on the data used to fit it.

- **Cross-validation.** Split into $k$ folds, train on $k-1$, evaluate on the held-out fold, rotate. Every data-driven step (feature selection, scaling, hyperparameters) must be inside the loop; otherwise information leaks. **Nested** cross-validation tunes in an inner loop and evaluates in an outer loop: 5 outer folds, 10 inner folds and 20 hyperparameter settings means $5 \times 10 \times 20 = 1000$ fits. For related individuals, split by family or ancestry cluster, or the estimate is optimistic.
- **Discrimination.** The **AUROC** is the probability that a random case scores above a random control; it ignores the scale of the scores.
- **Calibration.** Predicted risks should match observed frequencies. Discrimination can be high while calibration is poor ([Van Calster et al. 2019](https://doi.org/10.1186/s12916-019-1466-7)).
- **Variance explained on the liability scale.** For a binary disease the observed-scale $R^2$ depends on the case fraction in the sample, so it is converted to the population liability scale ([Lee et al. 2012](https://doi.org/10.1002/gepi.21614)).

> **Worked example: AUROC by counting.** Five cases score 0.9, 0.8, 0.7, 0.55, 0.4 and six controls score 0.6, 0.5, 0.45, 0.3, 0.2, 0.1. Of the $5 \times 6 = 30$ case–control pairs, the case scores higher in 26 (ties would count 0.5). $\mathrm{AUROC} = 26/30 = 0.867$. The four losing pairs are: 0.55 against 0.6; 0.4 against 0.6, 0.5 and 0.45.

> **Worked example: a calibration table (illustrative).** A risk model puts 100 individuals into each of five bins and observes event rates:
>
> | Bin | Mean predicted | Observed | Absolute gap |
> |---|---|---|---|
> | 1 | 0.05 | 0.08 | 0.03 |
> | 2 | 0.20 | 0.22 | 0.02 |
> | 3 | 0.40 | 0.35 | 0.05 |
> | 4 | 0.60 | 0.48 | 0.12 |
> | 5 | 0.90 | 0.72 | 0.18 |
>
> The expected calibration error (average gap with equal-sized bins) is $0.40/5 = 0.08$. The pattern, over-prediction in the high-risk bins and under-prediction in the lowest, is the usual signature of an overconfident model, and is common in scores transferred across ancestry ([Ding et al. 2023](https://doi.org/10.1038/s41586-023-06079-4)). Recalibration on the target population (logistic slope and intercept) fixes the average without changing the ranking, so the AUROC does not move.

> **Worked example: converting $R^2$ to the liability scale.** A polygenic score gives an observed-scale $R^2_O = 0.02$ in a case–control sample with 50% cases ($P = 0.5$) for a disease of population prevalence $K = 0.01$. The normal density at the threshold is $z = \varphi(\Phi^{-1}(1-K)) = 0.0267$. The conversion is
> $$R^2_L = R^2_O \cdot \frac{K(1-K)}{z^2} \cdot \frac{K(1-K)}{P(1-P)} = 0.02 \times 13.94 \times 0.0396 = 0.011.$$
> The sample was enriched for cases, which inflates the observed-scale $R^2$ about 1.8-fold; on the liability scale the score explains 1.1%. For $K = 0.05$ the same $R^2_O$ gives 1.7%. Comparing scores across studies requires the same scale. In the Vietnamese PRS preprint of [Nguyen et al. 2025](https://doi.org/10.64898/2025.12.08.25341869) (*preprint*), accuracy is reported as incremental liability-scale $R^2$ ranging from 1.8% (chronic kidney disease) to 8.3% (coronary artery disease) across nine diseases, which is the scale to use when comparing against European-ancestry benchmarks.

**In code: AUROC and a calibration curve.** Part (a) recomputes the 26/30 AUROC by `roc_auc_score`. Part (b) simulates a model whose scores are stretched on the logit scale (over-confident), so ranking is intact but calibration is not; `calibration_curve` bins by quantile and returns observed event rate and mean predicted risk per bin. Recalibrate by fitting a logistic regression of the outcome on the logit of the prediction in the target population.

```python
import numpy as np
from sklearn.metrics import roc_auc_score
from sklearn.calibration import calibration_curve
# (a) the worked example: 5 cases, 6 controls
cases = [0.9, 0.8, 0.7, 0.55, 0.4]; controls = [0.6, 0.5, 0.45, 0.3, 0.2, 0.1]
score = np.r_[cases, controls]; label = np.r_[np.ones(5), np.zeros(6)]
print("AUROC %.3f" % roc_auc_score(label, score))             # 26/30 = 0.867
# (b) calibration curve for an over-confident model on simulated data
rng = np.random.default_rng(4); n = 5000
true_p = 1 / (1 + np.exp(-rng.normal(-1, 1.2, n))); y = rng.binomial(1, true_p)
logit = np.log(true_p / (1 - true_p)); pred = 1 / (1 + np.exp(-1.6 * logit))   # stretched scores
obs, mean_pred = calibration_curve(y, pred, n_bins=5, strategy="quantile")
for m, o in zip(mean_pred, obs): print("predicted %.2f  observed %.2f" % (m, o))
print("AUROC %.3f   ECE %.3f" % (roc_auc_score(y, pred), np.abs(obs - mean_pred).mean()))
```

Expected output: `AUROC 0.867`; then five bins in which the lowest-risk bin is under-predicted (predicted 0.02, observed 0.08) and the highest over-predicted (0.72 versus 0.64); AUROC 0.763 and mean absolute gap 0.069 for the simulated model.

### 3.11 Analysis models

| Model | Key assumption | Used for | Tools | Limits | Chapters that use it |
|---|---|---|---|---|---|
| Binomial | Independent reads, fixed $p$ | Allele balance, genotype likelihoods | GATK, bcftools | No extra-binomial variation | [1](../genetic-variation/), [2](../t2t-pangenome/), [9](../cancer-genomics/) |
| Poisson with local background | Counts independent around a rate | Peak calling, coverage, k-mer counts | MACS, HOMER | Variance equals mean; real data overdispersed | [5](../chromatin-accessibility/), [6](../chip-seq/), [11](../liftover-kmers/) |
| Negative-binomial GLM | Mean–variance $\mu + \alpha\mu^2$, dispersion shrunk | Differential expression, accessibility, contacts | DESeq2, edgeR | Fails with outliers at large $n$ | [3](../bulk-rnaseq/), [4](../single-cell/), [5](../chromatin-accessibility/), [8](../hi-c/) |
| Beta-binomial | Proportion varies between samples | ASE, methylation, somatic VAF | DSS, Mutect2 | Needs enough replicates for the overdispersion | [7](../dna-methylation/), [9](../cancer-genomics/) |
| Multinomial, Dirichlet-multinomial | Categories fixed (or Dirichlet-varying) | Genotype classes, signatures, intron usage | LeafCutter, signature fitting | Compositional, sparse at low counts | [1](../genetic-variation/), [3](../bulk-rnaseq/), [9](../cancer-genomics/) |
| Linear or logistic regression | Additive effect, independent errors | GWAS, eQTL, covariate adjustment | PLINK, regenie | Unmodelled relatedness inflates tests | [1](../genetic-variation/), [3](../bulk-rnaseq/), [4](../single-cell/) |
| Wald, score, likelihood-ratio tests | Regular likelihood, large sample | Hypothesis tests at different cost | statsmodels, SAIGE | Wald and score unreliable for rare events | [1](../genetic-variation/), [3](../bulk-rnaseq/) |
| BH, Storey q-value | Independent or positively dependent p-values | FDR across genes, peaks, SNPs | `p.adjust`, qvalue | Needs uniform null p-values; Storey needs a good $\hat\pi_0$ | [3](../bulk-rnaseq/), [5](../chromatin-accessibility/), [6](../chip-seq/) |
| Permutation, bootstrap | Exchangeability (permutation); representative sample (bootstrap) | Calibrating tests, intervals | `scipy`, `boot` | Resolution limited by group size; breaks with dependence | [3](../bulk-rnaseq/), [4](../single-cell/), [10](../immunogenomics/) |
| Linear mixed model (GRM) | Polygenic effect with covariance $\sigma_g^2 A$ | Relatedness, $h^2$ | GCTA, BOLT-LMM, REGENIE | Needs a good GRM; cost with large $N$ | [1](../genetic-variation/), [7](../dna-methylation/) |
| Empirical Bayes shrinkage | Effects come from a common prior | Dispersions, fold changes, effect sizes | DESeq2, limma, ash | Prior misfit shrinks real outliers | [3](../bulk-rnaseq/), [4](../single-cell/) |
| EM (mixtures, latent labels) | Fixed number of components; model correct | Quantification, clone clustering | Salmon, kallisto | Local maxima; component number | [3](../bulk-rnaseq/), [8](../hi-c/), [9](../cancer-genomics/) |
| Hidden Markov model | Markov states; fixed emissions | Copy number, phasing, chromatin, methylation | ASCAT, ChromHMM, SHAPEIT | Short events missed; state number set by user | [1](../genetic-variation/), [2](../t2t-pangenome/), [5](../chromatin-accessibility/), [6](../chip-seq/), [7](../dna-methylation/), [9](../cancer-genomics/) |
| Bayesian fine-mapping (ABF, SuSiE) | Few causal variants; correct LD | Credible sets, PIPs | SuSiE, FINEMAP | LD mismatch, imputation quality | [1](../genetic-variation/) |
| Meta-analysis (fixed, random) | One shared effect (fixed); varying effect (random) | Combining cohorts | METAL, `metafor` | Heterogeneity, overlapping samples | [1](../genetic-variation/), [10](../immunogenomics/) |
| PCA with MP edge | Noise eigenvalues follow Marchenko–Pastur | Ancestry, batch, number of components | EIGENSOFT, PLINK, scanpy | Nonlinear structure missed | [1](../genetic-variation/), [3](../bulk-rnaseq/), [4](../single-cell/) |
| Clustering | Groups are separated in the chosen space | Cell types, subtypes | k-means, Leiden | Circular testing; always returns clusters | [4](../single-cell/), [9](../cancer-genomics/) |
| Kaplan–Meier, Cox | Non-informative censoring; proportional hazards | Outcome, biomarker association | `survival`, lifelines | Few events; immortal-time bias | Not yet used elsewhere in this guide; relevant to tumour cohorts in [9](../cancer-genomics/) |
| Cross-validation, AUROC, calibration | Held-out data represent the target population | Model evaluation | scikit-learn | Leakage; shift across ancestry | [1](../genetic-variation/), [7](../dna-methylation/), [10](../immunogenomics/) |

**Which to choose.** Start from the data type: counts need a count model, and the first check is whether variance outgrows the mean (then NB or beta-binomial, not Poisson or binomial). Related samples need a mixed model; one million tests need a score test and a multiplicity rule chosen to match the aim (Bonferroni for confirmatory loci, BH or Storey for discovery lists). When the model's assumptions are in doubt and the group is not tiny, check with a permutation null before trusting the p-value. Use shrinkage when many noisy estimates are compared, HMMs when neighbours share a hidden state, EM when labels are hidden, and always report the model, not only the tool.

## 4. Future directions (2024–2026)

### 4.1 Research directions

- **Calibrated machine learning.** Deep models often rank well and calibrate poorly. The TRIPOD+AI reporting guideline ([Collins et al. 2024](https://doi.org/10.1136/bmj-2023-078378)) covers prediction models built with regression or machine learning and asks authors to report performance measures such as calibration. In genomics the open problem is calibration across ancestries and across time, where accuracy varies continuously along the ancestry continuum ([Ding et al. 2023](https://doi.org/10.1038/s41586-023-06079-4)).
- **Individual-level uncertainty.** The polygenic score of one person is an estimate with its own error: [Ding et al. 2022](https://doi.org/10.1038/s41588-021-00961-5) showed that individual PRS uncertainty is large enough to change risk-group assignment. Conformal prediction ([Angelopoulos and Bates 2023](https://doi.org/10.1561/2200000101)) gives intervals with finite-sample coverage under exchangeability, and its use for PRS (for example conformalised quantile regression, [Wang et al. 2025](https://doi.org/10.1101/2025.10.13.682102), *preprint*) is early; coverage guarantees weaken under ancestry shift, which is the setting that matters.
- **Causal machine learning.** Double machine learning ([Chernozhukov et al. 2018](https://doi.org/10.1111/ectj.12097)) combines flexible nuisance models with debiased estimates of a causal parameter. Combining it with genetic instruments (Mendelian randomisation) or with perturbation data is an active area; the key question remains whether the identifying assumptions hold, not the flexibility of the learner.
- **Valid inference after data-driven steps.** Selective inference for clustering ([Gao et al. 2022](https://doi.org/10.1080/01621459.2022.2116331)), data thinning and sample splitting are replacing the circular "cluster, then test" workflow.
- **Heavy-tailed and overdispersed models at cohort scale.** Rank-based and saddlepoint methods (SAIGE, REGENIE) keep type I error under case–control imbalance; extending them to rare variants and to long-read structural variants is open.
- **Scalable inference.** Mixed models, fine-mapping and Bayesian regression are being re-implemented for distributed engines ([Chapter 12](../pipelines/)).

### 4.2 Applications

- **Variant calling and QC.** Genotype likelihoods, Hardy–Weinberg tests and allele-balance checks (sections 1.2 and 1.5) remain the first filters in clinical and research pipelines.
- **Multi-cohort and multi-ancestry studies.** Fixed-effect meta-analysis and heterogeneity statistics (3.6) are the standard way to combine cohorts; a high $I^2$ at a locus is a flag for ancestry-specific effects or a technical difference between cohorts.
- **Clinical risk prediction.** Evaluation by calibration, decision curves and liability-scale $R^2$ (3.10) is what separates a publishable PRS from a usable one.
- **Vietnam and Southeast Asia.** VN1K ([Tran et al. 2026](https://doi.org/10.1038/s41467-026-75375-0)) provides a Vietnamese resource of 1,011 unrelated individuals with high-depth whole-genome sequencing, a pangenome-informed variant callset and a population-matched imputation panel, so the allele-frequency and reference assumptions behind all of these models can be checked in the target population. GRUD ([Duong et al. 2023](https://doi.org/10.1038/s41598-023-50086-4)) is a recurrent-network genotype imputation method for low-cost genotyping platforms; the PRS preprint of [Nguyen et al. 2025](https://doi.org/10.64898/2025.12.08.25341869) (*preprint*) evaluates seven PRS algorithms for nine diseases in Vietnamese samples. No verified Vietnamese application of conformal prediction or of causal machine learning to genomic data was found (OpenAlex, December 2026), so none is claimed.

## 5. Bridge to statistical genetics

The same small set of ideas carries the whole of statistical genetics.

- **GWAS** is a regression per variant (2.1, 2.2), tested by score statistics and corrected for $10^6$ tests with a fixed threshold ($5 \times 10^{-8}$ is Bonferroni for about one million independent common variants); relatedness and structure enter through the GRM or PCs (3.1, 3.7). See [Chapter 1](../genetic-variation/).
- **QTLs** (eQTL, sQTL, meQTL) are the same regression with a molecular phenotype, with permutation-based per-gene FDR and hidden-factor adjustment; the count models of section 1 produce the phenotype ([Chapter 3](../bulk-rnaseq/), [Chapter 4](../single-cell/), [Chapter 7](../dna-methylation/)).
- **Fine-mapping and colocalisation** apply approximate Bayes factors (3.5) to the signals found by GWAS and QTL scans.
- **PRS** is a prediction problem: shrinkage of effect sizes (3.2) and evaluation by cross-validation, AUROC, calibration and liability-scale $R^2$ (3.10), with every metric needing re-checking in a new ancestry.
- **Ancestry and relatedness** rest on PCA and the GRM (3.1, 3.7); the HMM framework (3.4) gives phasing, imputation and local ancestry ([Chapter 1](../genetic-variation/), [Chapter 2](../t2t-pangenome/)).
- **Meta-analysis** (3.6) combines cohorts, and its heterogeneity statistics detect ancestry-specific effects.

A working rule that summarises the chapter: *choose the distribution by checking the mean–variance relationship, choose the test by what you can afford to fit, choose the correction by the error rate you care about, and choose the evaluation by what the model will be used for*. For hands-on practice, see [Chapter 13](../learning/) and the workflow tools in [Chapter 12](../pipelines/).

## 6. Exercises

<details>
<summary>1. A heterozygous call has 20 reads, of which 3 are alternative. Is this consistent with p = 0.5?</summary>

$P(K \le 3 \mid n=20, p=0.5) = 0.0013$; two-sided $p = 0.0026$. It is not consistent with a balanced heterozygote at the 1% level: suspect a mismapped paralogue, a sequencing artefact, or a mosaic or somatic variant. If 5,000 such sites are scanned, about 13 would reach this p by chance, so use a threshold or an FDR rule, not a single p.
</details>

<details>
<summary>2. A gene has mean count 20 and dispersion 0.25. What is the variance, and how does it compare with Poisson?</summary>

$\mathrm{Var} = 20 + 0.25 \times 20^2 = 120$ (SD 11), against 20 (SD 4.5) for Poisson: six times the variance. A Poisson test would treat random differences of 10 counts as 2.2 SDs rather than 0.9 SDs.
</details>

<details>
<summary>3. Five p-values: 0.004, 0.011, 0.019, 0.20, 0.60. Which pass BH at 5%, and which pass Bonferroni?</summary>

$p \cdot 5/i = 0.020, 0.0275, 0.0317, 0.25, 0.60$; these are already non-decreasing, so the running minimum changes nothing, and the first three pass BH. Bonferroni uses $0.05/5 = 0.01$: only $0.004$ passes. The difference between 3 and 1 call is the price of controlling the family-wise instead of the false discovery rate.
</details>

<details>
<summary>4. Two cohorts report beta = 0.2 (SE 0.1) and beta = 0.4 (SE 0.1). Give the fixed-effect estimate, Q, I² and the random-effects estimate.</summary>

Weights are 100 each. Fixed: $\hat\beta = 0.30$, $\mathrm{SE} = 1/\sqrt{200} = 0.0707$. $Q = 100(0.1)^2 + 100(0.1)^2 = 2$ on 1 degree of freedom; $I^2 = (2 - 1)/2 = 50\%$. $\hat\tau^2 = (2-1)/(200 - 20000/200) = 1/100 = 0.01$. Random-effects weights are $1/(0.01 + 0.01) = 50$ each, so $\hat\beta = 0.30$ with $\mathrm{SE} = 1/\sqrt{100} = 0.10$: the same estimate, wider interval. With only two studies $\tau^2$ is poorly estimated; treat it as a warning, not a number to rely on.
</details>

<details>
<summary>5. A PRS has observed-scale R² = 0.02 in a 50:50 case–control sample for a disease with prevalence 5%. What is the liability-scale R²?</summary>

$z = \varphi(\Phi^{-1}(0.95)) = 0.1031$. $R^2_L = 0.02 \times \dfrac{0.0475}{0.1031^2} \times \dfrac{0.0475}{0.25} = 0.02 \times 4.47 \times 0.19 = 0.017$. So 1.7%. The more common the disease, the smaller the adjustment.
</details>

<details>
<summary>6. You cluster 10,000 cells, find two clusters, and run a t-test for each gene between them, getting hundreds of p-values below 1e-10. Why is the result suspect, and what would you do?</summary>

The clusters were chosen to separate the cells on those very genes, so the test is circular and its p-values are not valid even for pure noise (section 3.8: 7 of 20 noise genes passed at 0.05 with a smallest p of $10^{-16}$). Use a test that conditions on the clustering (selective inference), split the cells and cluster on one half, or validate in an independent dataset or with orthogonal evidence such as a protein marker. Pseudobulk by donor (not by cell) for differential expression across conditions.
</details>

<details>
<summary>7. Five patients have follow-up times 2 (event), 4 (censored), 7 (event), 9 (event) and 10 (censored). Compute the Kaplan–Meier estimate at 9 months.</summary>

At 2: 5 at risk, 1 event, $\hat S = 4/5 = 0.800$. At 4 the patient leaves the risk set without changing $\hat S$. At 7: 3 at risk, 1 event, $\hat S = 0.800 \times 2/3 = 0.533$. At 9: 2 at risk, 1 event, $\hat S = 0.533 \times 1/2 = 0.267$. So $\hat S(9) = 0.267$; the median survival (first time $\hat S \le 0.5$) is 9 months. Treating the censored patient at 4 as an event would give a lower, biased curve.
</details>
