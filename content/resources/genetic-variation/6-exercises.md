---
title: "6. Exercises"
linkTitle: "Exercises"
weight: 6
math: true
---

<details>
<summary>1. Genotype counts AA = 490, Aa = 420, aa = 90. Is the site in Hardy–Weinberg equilibrium?</summary>

$p = (980 + 420)/2000 = 0.7$. Expected counts: $0.49 \times 1000 = 490$, $0.42 \times 1000 = 420$, $0.09 \times 1000 = 90$. They match exactly, so $\chi^2 = 0$.
</details>

<details>
<summary>2. Two SNPs with p<sub>A</sub> = p<sub>B</sub> = 0.5 and p<sub>AB</sub> = 0.35. What is r²?</summary>

$D = 0.35 - 0.25 = 0.10$; $r^2 = 0.01 / (0.5 \cdot 0.5 \cdot 0.5 \cdot 0.5) = 0.16$.
</details>

<details>
<summary>3. A GWAS has median χ² = 0.60. What is λ<sub>GC</sub>, and what do you check next?</summary>

$\lambda_{GC} = 0.60/0.4549 = 1.32$. Run LD score regression: if the intercept is near 1, the inflation is mostly polygenic signal; if it is well above 1, look for stratification, relatedness or batch effects.
</details>

<details>
<summary>4. Genotype probabilities (0.05, 0.15, 0.80). What dosage goes into the test?</summary>

$0 \times 0.05 + 1 \times 0.15 + 2 \times 0.80 = 1.75$.
</details>

<details>
<summary>5. Three SNPs have Bayes factors 50, 50 and 1. Give the PIPs and the 95% credible set.</summary>

Sum = 101. PIPs: 0.495, 0.495, 0.010. The first two sum to 0.99, so the 95% credible set is {SNP 1, SNP 2}: the data cannot tell them apart, typically because they are in near-perfect LD.
</details>

<details>
<summary>6. KING reports kinship 0.13 for a pair. How are they related?</summary>

0.13 lies between 0.088 and 0.177: second degree (half-siblings, grandparent–grandchild, avuncular). Keep one of the pair in an analysis that assumes unrelated samples, or use a mixed model.
</details>

<details>
<summary>7. At a site with alternative-allele frequency 0.2 and error rate 0.01, a low-pass sample has a single read showing the reference allele. Give the genotype posterior and the dosage.</summary>

Prior (0.64, 0.32, 0.04). Likelihoods: RR $= 0.99$, RA $= 0.5$, AA $= 0.01$. Products: $0.6336$, $0.16$, $0.0004$; sum $0.7940$. Posterior $= (0.798, 0.202, 0.0005)$; dosage $= 0.202 + 2 \times 0.0005 = 0.203$. One reference read raises the RR probability only from 0.64 to 0.80, because a heterozygote shows the reference allele half the time.
</details>

<details>
<summary>8. A rare variant has 4 carrier cases, 0 carrier controls, 96 non-carrier cases and 900 non-carrier controls. Why can the maximum-likelihood odds ratio not be used, and what is the Firth estimate?</summary>

The zero cell makes $ad/(bc) = (4 \times 900)/(0 \times 96)$ infinite (complete separation). For one binary covariate, the Firth estimate equals the odds ratio after adding 0.5 to each cell: $(4.5 \times 900.5)/(0.5 \times 96.5) = 84.0$. Report a penalised-likelihood confidence interval, not a Wald interval, and treat an estimate from four carrier cases as hypothesis-generating.
</details>

<details>
<summary>9. A causal SNP has effect 0.2 SD per allele. In the source population its frequency is 0.4 and the score tag has r² = 0.8 with it; in the target the frequency is 0.2 and r² = 0.4. By what factor does the score's R² fall? Assume unit trait variance.</summary>

Source: $v_S = 2 \times 0.4 \times 0.6 \times 0.2^2 = 0.0192$, $R^2_S = 0.8 \times 0.0192 = 0.01536$. Target: $v_T = 2 \times 0.2 \times 0.8 \times 0.2^2 = 0.0128$, $R^2_T = 0.4 \times 0.0128 = 0.00512$. The ratio is $0.00512/0.01536 = 0.333$, which equals the LD factor $0.4/0.8 = 0.5$ times the frequency factor $0.0128/0.0192 = 0.667$. The score keeps one third of its accuracy.
</details>
