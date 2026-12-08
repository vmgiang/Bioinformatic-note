---
title: "1. Beginner: distributions for genomic data"
linkTitle: "Beginner"
weight: 1
math: true
---

## 1.1 How to read a model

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

## 1.2 Binomial and Poisson: the baseline for counts

**Binomial.** Each read covering a heterozygous site is an independent coin flip, alternative with probability 0.5. With $n$ reads the number of alternative reads $k$ has

$$
P(K = k) = \binom{n}{k} p^k (1-p)^{n-k}.
$$

> **Worked example: allele balance and a genotype likelihood.** A site has 30 reads. A called heterozygote with 8 alternative reads looks lopsided (expected 15). $P(K \le 8 \mid n=30, p=0.5) = 0.0081$, so the two-sided p-value is $0.016$: suspicious, but not impossible if many sites are checked. Now a different question at a site with 12 reads, 8 alternative, error rate $\epsilon = 0.01$. The likelihood of the data under each genotype is the binomial probability with $p = \epsilon$ (0/0), $0.5$ (0/1) or $1-\epsilon$ (1/1): $4.8 \times 10^{-14}$, $0.1208$ and $4.6 \times 10^{-6}$. With a uniform prior the posterior probability of 0/1 is $0.99996$. This is the genotype-likelihood calculation behind the variant callers discussed in [Chapter 1](../../genetic-variation/) and [Chapter 2](../../t2t-pangenome/).

**Poisson.** When $n$ is large and each event is rare, the binomial becomes Poisson with variance equal to the mean:

$$
P(K = k) = \frac{\lambda^k e^{-\lambda}}{k!}.
$$

> **Worked example: coverage as Poisson.** At mean depth 30×, the Poisson probability that a position has depth below 10 is $P(K \le 9) = 7.1 \times 10^{-6}$, and of reaching 45 or more is $P(K \ge 45) = 0.0063$. Real coverage has heavier tails than this (GC bias, mappability, copy number), which is exactly why the next distribution is needed. The same Poisson tail is the "local background" test used by peak callers ([Chapter 6](../../chip-seq/), [Chapter 5](../../chromatin-accessibility/)).

## 1.3 Negative binomial: counts with extra variation

Biological replicates differ in their true expression, not only through sampling. If the Poisson rate itself varies as a gamma distribution across replicates, the counts become negative binomial with

$$
\mathrm{Var}(K) = \mu + \alpha \mu^2 ,
$$

where $\alpha$ is the dispersion (the squared coefficient of variation of the hidden rate). As $\alpha \to 0$ it collapses to Poisson.

> **Worked example: why Poisson over-calls.** Mean count $\mu = 50$, dispersion $\alpha = 0.1$. Poisson variance is 50 (SD 7.1); the NB variance is $50 + 0.1 \times 2500 = 300$ (SD 17.3). The chance of seeing 80 or more counts when nothing has changed is $5.7 \times 10^{-5}$ under Poisson but $0.058$ under NB: a Poisson test would call a "significant" gene in about 1 null replicate in 17,000 instead of 1 in 17. Real data at this mean are NB-like. DESeq2 and edgeR shrink $\alpha$ across genes ([Chapter 3](../../bulk-rnaseq/)); Hi-C loop calling and ATAC differential accessibility do the same ([Chapter 8](../../hi-c/), [Chapter 5](../../chromatin-accessibility/), [Chapter 4](../../single-cell/)).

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

## 1.4 Beta-binomial: proportions that vary between samples

If the success probability is itself Beta($a$, $b$) distributed, $K$ is beta-binomial. Its variance is the binomial variance times an inflation factor, with intra-class correlation $\rho = 1/(a+b+1)$:

$$
\mathrm{Var}(K) = n p (1-p)\,\bigl[1 + (n-1)\rho\bigr], \qquad p = \frac{a}{a+b}.
$$

> **Worked example: allele-specific expression.** $n = 30$ reads at a heterozygous SNP in RNA-seq, and the true allelic ratio varies between individuals around 0.5 with $a = b = 10$, so $\rho = 1/21 = 0.048$. Binomial variance is 7.5; beta-binomial variance is $7.5 \times (1 + 29/21) = 17.9$, an inflation of 2.4. A split of 24 reference to 6 alternative reads gives a one-sided p of $7.2 \times 10^{-4}$ under the binomial but $0.020$ under the beta-binomial, a 28-fold difference. This is why methylation callers and somatic SNV callers use beta-binomial rather than binomial models ([Chapter 7](../../dna-methylation/), [Chapter 9](../../cancer-genomics/)).

## 1.5 Multinomial and Dirichlet-multinomial

The multinomial extends the binomial to $K$ categories: the three genotypes, the 96 trinucleotide mutation classes, the taxa in a stool sample. The **Dirichlet-multinomial** lets the category probabilities vary between samples (Dirichlet parameters $\alpha_k$ with total $A = \sum_k \alpha_k$), which inflates every variance by the factor $(n + A)/(1 + A)$.

> **Worked example: Hardy–Weinberg as a multinomial test.** In 1,000 individuals the genotype counts are 510 / 380 / 110. The allele frequency is $(380 + 2 \times 110)/2000 = 0.30$, so the Hardy–Weinberg expectations are $1000 \times (0.49, 0.42, 0.09) = 490, 420, 90$. The chi-square statistic is
> $$\chi^2 = \frac{(510-490)^2}{490} + \frac{(380-420)^2}{420} + \frac{(110-90)^2}{90} = 0.82 + 3.81 + 4.44 = 9.07,$$
> with 1 degree of freedom (3 categories, minus 1, minus 1 estimated parameter), $p = 0.0026$. A deficit of heterozygotes points to genotyping error, population structure or inbreeding. This is the standard variant-level QC in [Chapter 1](../../genetic-variation/).

> **Worked example: overdispersion in microbiome-like data.** Take three taxa with Dirichlet parameters $(4, 2, 1)$, so $A = 7$ and mean proportions $(0.571, 0.286, 0.143)$. With 100 reads, the multinomial variance of the first taxon is $100 \times 0.571 \times 0.429 = 24.5$. The inflation is $(100 + 7)/(1 + 7) = 13.4$, so the Dirichlet-multinomial variance is 327.6: a standard deviation of 18 reads instead of 5. LeafCutter uses the same model for intron usage ([Chapter 3](../../bulk-rnaseq/)); microbiome differential-abundance models use it for taxon counts.

## 1.6 Normal and log-normal

The **normal** distribution is the model for residuals and for effect estimates ($\hat\beta$ is approximately normal by the central limit theorem even when the data are not). The **log-normal** describes positive quantities that are normal after taking logs: serum biomarkers, many expression levels, sequencing-library sizes.

> **Worked example: mean, median and the log scale.** If $\log y \sim N(\mu = 3, \sigma = 0.5)$, the median of $y$ is $e^{3} = 20.1$, the mean is $e^{3 + 0.125} = 22.8$ (above the median because of the right skew), and the central 95% range is $e^{3 \pm 1.96\times 0.5} = 7.5$ to $53.5$. Averaging on the raw scale and averaging on the log scale answer different questions; GWAS of biomarkers usually uses a log or rank-based inverse-normal transform.
