---
title: "6. Exercises"
linkTitle: "Exercises"
weight: 6
math: true
---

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
