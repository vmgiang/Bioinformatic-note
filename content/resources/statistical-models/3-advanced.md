---
title: "3. Advanced"
linkTitle: "Advanced"
weight: 3
math: true
---

## 3.1 Mixed models and the genetic relationship matrix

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
> (0,1,2,1,0), (1,1,2,0,0), (2,0,1,1,1), (0,2,0,1,2). The allele frequencies are $p = (0.375, 0.5, 0.625, 0.375, 0.375)$. Standardise each genotype by $(x - 2p)/\sqrt{2p(1-p)}$. Individual 1 becomes $(-1.095, 0, 1.095, 0.365, -1.095)$ and individual 2 becomes $(0.365, 0, 1.095, -1.095, -1.095)$. Their products are $-0.40, 0, 1.20, -0.40, 1.20$, which sum to 1.60, so $A_{12} = 1.60/5 = 0.32$. The diagonal is $A_{11} = (1.20 + 0 + 1.20 + 0.133 + 1.20)/5 = 0.747$. With only five SNPs these are very noisy (the same matrix gives $A_{44} = 2.0$, impossible for an outbred individual); with $10^5$ to $10^6$ SNPs, unrelated pairs sit near 0 and the diagonal near 1. Kinship thresholds and the sharing of the GRM across a large cohort are covered in [Chapter 1](../../genetic-variation/).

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

## 3.2 Empirical Bayes and shrinkage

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

## 3.3 The EM algorithm

When some variables are hidden (which component a data point came from, which transcript a read came from), the likelihood is hard to maximise directly. The **EM algorithm** ([Dempster et al. 1977](https://doi.org/10.1111/j.2517-6161.1977.tb01600.x)) alternates two steps and never decreases the likelihood: the **E step** computes the expected value of the hidden labels given the current parameters (responsibilities), and the **M step** re-estimates the parameters as if those expectations were observed. Salmon and kallisto's transcript quantification ([Chapter 3](../../bulk-rnaseq/)), mixture models for allele fractions ([Chapter 9](../../cancer-genomics/)) and the Baum–Welch fitting of hidden Markov models are EM.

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

## 3.4 Hidden Markov models

An HMM has a hidden state that changes along the genome (copy-number state, haplotype copying, chromatin state, methylation state) and an observation emitted from each state. It is specified by initial probabilities, transition probabilities (sticky states have large diagonals) and emission distributions. The **forward algorithm** computes the probability of the state at each position given the data so far: predict with the transition matrix, then multiply by the emission and renormalise.

> **Worked example: a copy-number forward step.** States: loss (mean logR $-0.5$), neutral (0), gain ($+0.4$), all with emission SD 0.25. Initial probabilities $(0.05, 0.90, 0.05)$. Transitions: loss stays with 0.95 (to neutral 0.04, gain 0.01), neutral stays with 0.98 (0.01 and 0.01), gain stays with 0.95 (to neutral 0.04, to loss 0.01). Probes in order: logR $= 0.02, -0.41, -0.30, -0.46, -0.38, -0.44$.
>
> 1. **Probe 1 (0.02).** Emission densities (loss, neutral, gain) are $0.183, 1.591, 0.503$. Multiplied by the initial probabilities and normalised (sum 1.466): $(0.006, 0.977, 0.017)$.
> 2. **Probe 2 ($-0.41$).** Predict: loss $0.006 \times 0.95 + 0.977 \times 0.01 + 0.017 \times 0.01 = 0.0159$; neutral 0.958; gain 0.0261. Emissions: $1.496, 0.416, 0.008$. Product normalised (sum 0.422): $(0.056, 0.943, 0.0005)$.
> 3. **Probe 3 ($-0.30$).** Predict $(0.063, 0.927, 0.011)$, emissions $(1.159, 0.777, 0.032)$, normalised $(0.092, 0.908, 0.0004)$.
> 4. **Probes 4 to 6.** The posterior of loss goes $0.367, 0.612, 0.869$.
>
> Three probes with a clearly negative logR are still not enough to overrule a neutral state that is expected to persist (0.092 after three); six are. This is the behaviour that makes HMM segmenters robust to single noisy probes, and it is also the reason they miss very short events. The **Viterbi** algorithm replaces sums with maxima to give the single best state path, and Baum–Welch (EM) fits the parameters ([Rabiner 1989](https://doi.org/10.1109/5.18626)). The Li–Stephens model for phasing and imputation ([Chapter 1](../../genetic-variation/), [Chapter 2](../../t2t-pangenome/)) is an HMM whose states are reference haplotypes; ChromHMM and methylation segmenters are HMMs too ([Chapter 6](../../chip-seq/), [Chapter 7](../../dna-methylation/)).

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

## 3.5 Bayesian fine-mapping and approximate Bayes factors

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
> The sum is 431.3. The 95% credible set needs variants 1 and 2 ($0.860 + 0.137 = 0.997$). The z score of 4.0 versus 3.5 sounds like a small difference but is a 6-fold difference in Bayes factor; and the answer would change if variants 1 and 2 were in near-perfect LD, which this model cannot see on its own. Details of credible sets and LD are in [Chapter 1](../../genetic-variation/).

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

## 3.6 Meta-analysis: fixed versus random effects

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

## 3.7 Dimensionality reduction: PCA and the Marchenko–Pastur edge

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

## 3.8 Clustering and its circularity

Clustering (k-means, Leiden, hierarchical) always returns groups, whether or not any exist. The trap is **double dipping**: define groups from the data, then test the same data for differences between them. The test is then guaranteed to look significant ([Kriegeskorte et al. 2009](https://doi.org/10.1038/nn.2303); for single-cell data, [Zhang et al. 2019](https://doi.org/10.1016/j.cels.2019.07.012)).

> **Worked example: significant genes from pure noise (simulation, seed 7).** 200 "cells" with 20 "genes" drawn independently from $N(0,1)$ have no structure. K-means with $k=2$ returns clusters of 117 and 83. A t-test of each gene between clusters gives 7 of 20 genes at $p \lt 0.05$, and the smallest p-value is $1.3 \times 10^{-16}$. The same effect appears at scale: splitting 200 noise cells by their first principal component over 2,000 genes gives 191 genes at $p \lt 0.05$ (100 expected) and 17 at $p \lt 0.001$ (2 expected).

Remedies: selective-inference tests that condition on the clustering ([Gao et al. 2022](https://doi.org/10.1080/01621459.2022.2116331)), data thinning or sample splitting (cluster on one half, test on the other), and treating the clusters as hypotheses to validate in independent data. This is the central caution of [Chapter 4](../../single-cell/) and applies to any "subtype" analysis in [Chapter 9](../../cancer-genomics/).

## 3.9 Survival analysis: Kaplan–Meier and Cox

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

## 3.10 Prediction and evaluation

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

## 3.11 Analysis models

| Model | Key assumption | Used for | Tools | Limits | Chapters that use it |
|---|---|---|---|---|---|
| Binomial | Independent reads, fixed $p$ | Allele balance, genotype likelihoods | GATK, bcftools | No extra-binomial variation | [1](../../genetic-variation/), [2](../../t2t-pangenome/), [9](../../cancer-genomics/) |
| Poisson with local background | Counts independent around a rate | Peak calling, coverage, k-mer counts | MACS, HOMER | Variance equals mean; real data overdispersed | [5](../../chromatin-accessibility/), [6](../../chip-seq/), [11](../../liftover-kmers/) |
| Negative-binomial GLM | Mean–variance $\mu + \alpha\mu^2$, dispersion shrunk | Differential expression, accessibility, contacts | DESeq2, edgeR | Fails with outliers at large $n$ | [3](../../bulk-rnaseq/), [4](../../single-cell/), [5](../../chromatin-accessibility/), [8](../../hi-c/) |
| Beta-binomial | Proportion varies between samples | ASE, methylation, somatic VAF | DSS, Mutect2 | Needs enough replicates for the overdispersion | [7](../../dna-methylation/), [9](../../cancer-genomics/) |
| Multinomial, Dirichlet-multinomial | Categories fixed (or Dirichlet-varying) | Genotype classes, signatures, intron usage | LeafCutter, signature fitting | Compositional, sparse at low counts | [1](../../genetic-variation/), [3](../../bulk-rnaseq/), [9](../../cancer-genomics/) |
| Linear or logistic regression | Additive effect, independent errors | GWAS, eQTL, covariate adjustment | PLINK, regenie | Unmodelled relatedness inflates tests | [1](../../genetic-variation/), [3](../../bulk-rnaseq/), [4](../../single-cell/) |
| Wald, score, likelihood-ratio tests | Regular likelihood, large sample | Hypothesis tests at different cost | statsmodels, SAIGE | Wald and score unreliable for rare events | [1](../../genetic-variation/), [3](../../bulk-rnaseq/) |
| BH, Storey q-value | Independent or positively dependent p-values | FDR across genes, peaks, SNPs | `p.adjust`, qvalue | Needs uniform null p-values; Storey needs a good $\hat\pi_0$ | [3](../../bulk-rnaseq/), [5](../../chromatin-accessibility/), [6](../../chip-seq/) |
| Permutation, bootstrap | Exchangeability (permutation); representative sample (bootstrap) | Calibrating tests, intervals | `scipy`, `boot` | Resolution limited by group size; breaks with dependence | [3](../../bulk-rnaseq/), [4](../../single-cell/), [10](../../immunogenomics/) |
| Linear mixed model (GRM) | Polygenic effect with covariance $\sigma_g^2 A$ | Relatedness, $h^2$ | GCTA, BOLT-LMM, REGENIE | Needs a good GRM; cost with large $N$ | [1](../../genetic-variation/), [7](../../dna-methylation/) |
| Empirical Bayes shrinkage | Effects come from a common prior | Dispersions, fold changes, effect sizes | DESeq2, limma, ash | Prior misfit shrinks real outliers | [3](../../bulk-rnaseq/), [4](../../single-cell/) |
| EM (mixtures, latent labels) | Fixed number of components; model correct | Quantification, clone clustering | Salmon, kallisto | Local maxima; component number | [3](../../bulk-rnaseq/), [8](../../hi-c/), [9](../../cancer-genomics/) |
| Hidden Markov model | Markov states; fixed emissions | Copy number, phasing, chromatin, methylation | ASCAT, ChromHMM, SHAPEIT | Short events missed; state number set by user | [1](../../genetic-variation/), [2](../../t2t-pangenome/), [5](../../chromatin-accessibility/), [6](../../chip-seq/), [7](../../dna-methylation/), [9](../../cancer-genomics/) |
| Bayesian fine-mapping (ABF, SuSiE) | Few causal variants; correct LD | Credible sets, PIPs | SuSiE, FINEMAP | LD mismatch, imputation quality | [1](../../genetic-variation/) |
| Meta-analysis (fixed, random) | One shared effect (fixed); varying effect (random) | Combining cohorts | METAL, `metafor` | Heterogeneity, overlapping samples | [1](../../genetic-variation/), [10](../../immunogenomics/) |
| PCA with MP edge | Noise eigenvalues follow Marchenko–Pastur | Ancestry, batch, number of components | EIGENSOFT, PLINK, scanpy | Nonlinear structure missed | [1](../../genetic-variation/), [3](../../bulk-rnaseq/), [4](../../single-cell/) |
| Clustering | Groups are separated in the chosen space | Cell types, subtypes | k-means, Leiden | Circular testing; always returns clusters | [4](../../single-cell/), [9](../../cancer-genomics/) |
| Kaplan–Meier, Cox | Non-informative censoring; proportional hazards | Outcome, biomarker association | `survival`, lifelines | Few events; immortal-time bias | Not yet used elsewhere in this guide; relevant to tumour cohorts in [9](../../cancer-genomics/) |
| Cross-validation, AUROC, calibration | Held-out data represent the target population | Model evaluation | scikit-learn | Leakage; shift across ancestry | [1](../../genetic-variation/), [7](../../dna-methylation/), [10](../../immunogenomics/) |

**Which to choose.** Start from the data type: counts need a count model, and the first check is whether variance outgrows the mean (then NB or beta-binomial, not Poisson or binomial). Related samples need a mixed model; one million tests need a score test and a multiplicity rule chosen to match the aim (Bonferroni for confirmatory loci, BH or Storey for discovery lists). When the model's assumptions are in doubt and the group is not tiny, check with a permutation null before trusting the p-value. Use shrinkage when many noisy estimates are compared, HMMs when neighbours share a hidden state, EM when labels are hidden, and always report the model, not only the tool.
