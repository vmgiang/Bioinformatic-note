---
title: "6. Exercises"
linkTitle: "Exercises"
weight: 6
math: true
---

<details>
<summary>1. A missense variant has PS3 at moderate (2 points), PM2 at supporting (1) and PP3 supporting (1). What are the points, the likelihood ratio, and the class?</summary>

Total 4 points. $\mathrm{LR} = 350^{4/8} = 18.7$. With prior 0.10 the posterior odds are $18.7 \times 0.111 = 2.08$, so $P = 2.08/3.08 = 0.675$. That is in the 0 to 5 point range: **VUS**.
</details>

<details>
<summary>2. For a dominant disease with prevalence 1 in 10,000, penetrance 0.5 and allelic contribution 0.1, what is the maximum credible allele frequency?</summary>

$\mathrm{AF}_{\max} = \frac{1}{10000} \times \frac{1}{2} \times 0.1 \times \frac{1}{0.5} = 1.0 \times 10^{-5}$.
</details>

<details>
<summary>3. A variant is absent from the 2,022 chromosomes of a Vietnamese reference panel. What is the largest frequency still compatible with this at 95% confidence, and what does it mean for PM2?</summary>

The rule of three gives $3/2022 = 0.148\%$. A frequency up to about 0.15% cannot be excluded, which is far higher than the maximum credible frequency of a rare dominant disorder (for example $6.25 \times 10^{-6}$ in section 1.5), so absence in a panel this small gives almost no support for PM2; use it together with gnomAD and with a rare-disease-specific threshold.
</details>

<details>
<summary>4. A family has 6 informative concordant meioses for a dominant variant. Give the likelihood ratio, the LOD and the points on the Tavtigian scale. Why is the points value an upper bound?</summary>

LR $= 2^6 = 64$; LOD $= 6 \times 0.301 = 1.81$; points $= 8 \times \ln 64/\ln 350 = 8 \times 4.159/5.858 = 5.68$. It is an upper bound because reduced penetrance, phenocopies, a non-specific phenotype, and choosing the candidate because it fits the family all make the raw ratio too high. The ClinGen points heuristic is applied instead of the raw ratio.
</details>

<details>
<summary>5. In 1,000 trios, a gene has expected de novo count 0.03 under the null. How many de novo damaging variants make it significant at 0.05 divided by 18,000 genes?</summary>

The threshold is $2.8 \times 10^{-6}$. $P(X \ge 3) = 4.4 \times 10^{-6}$ is above it; $P(X \ge 4) = 3.3 \times 10^{-8}$ is below it. So **four** are needed.
</details>

<details>
<summary>6. A 2 Mb deletion contains 20 genes, none with established haploinsufficiency, and was inherited from a healthy parent. The child has a non-specific phenotype. What class does the CNV scoring give?</summary>

Gene count 20 is in the 0 to 24 band: 0 points. Inheritance from an unaffected parent with a non-specific phenotype is $-0.15$ (5C). Total $-0.15$: **VUS** (between −0.89 and 0.89). Population frequency evidence for the same deletion could move it to likely benign.
</details>

<details>
<summary>7. SpliceAI gives 0.15 for a deep intronic variant, and 0.35 for another intronic variant at +5. How are they treated under the ClinGen SVI splicing recommendation?</summary>

0.15 lies between 0.1 and 0.2, the uninformative zone: neither PP3 nor BP4 applies. 0.35 is at or above 0.2, so PP3 applies, at supporting strength (the +5 position is outside ±1,2, so the PVS1 decision tree is not used). RNA evidence would strengthen either assessment.
</details>
