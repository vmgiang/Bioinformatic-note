---
title: "6. Exercises"
linkTitle: "Exercises"
weight: 6
math: true
---

<details>
<summary>1. A CpG has 12 C and 28 T reads. What is its methylation level, and roughly its standard error?</summary>

12/40 = 0.30; SE ≈ $\sqrt{0.3 \times 0.7 / 40} = 0.072$.
</details>

<details>
<summary>2. A sample is a mixture of two cell types with methylation 0.8 and 0.2 at a marker CpG; the sample measures 0.35. What fraction is the first cell type?</summary>

$(0.35 - 0.2)/(0.8 - 0.2) = 0.25$.
</details>

<details>
<summary>3. Why can a C/T SNP at a CpG fake a methylation difference between two populations?</summary>

The T allele reads as T after conversion regardless of methylation, so carriers look unmethylated. If the SNP's frequency differs between populations, so does the apparent methylation. Mask SNPs, using an ancestry-matched variant list.
</details>

<details>
<summary>4. An EWAS has median χ² = 0.91. Compute λ. A CpG has z = −5.2: what is its p-value before and after genomic-control correction?</summary>

$\lambda = 0.91/0.4549 = 2.00$. Uncorrected: $\chi^2 = 27.04$, $p = 2.0 \times 10^{-7}$. Corrected: $27.04/2.00 = 13.5$, $p = 2.4 \times 10^{-4}$. An inflation of 2 usually means unmodelled cell composition, batch or ancestry; fix the model before correcting.
</details>

<details>
<summary>5. A test has sensitivity 80% and specificity 99%. What is the PPV at 0.5% prevalence?</summary>

$\text{PPV} = 0.8 \times 0.005 / (0.8 \times 0.005 + 0.01 \times 0.995) = 0.004/(0.004 + 0.00995) = 0.29$. Even a 99% specific test gives about 7 false positives for every 3 true positives at this prevalence.
</details>

<details>
<summary>6. Standard bisulfite gives 0.62 and oxBS gives 0.55 at a CpG. Estimate 5mC and 5hmC. Why is this difficult at low depth?</summary>

5mC = 0.55 (oxBS); 5hmC = 0.62 − 0.55 = 0.07. The two measurements each have sampling error and their errors add, so a difference of 0.07 is usually within noise unless depth is high or CpGs are pooled.
</details>
