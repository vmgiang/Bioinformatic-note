---
title: "6. Exercises"
linkTitle: "Exercises"
weight: 6
math: true
---

<details>
<summary>1. At MOI λ = 0.5, what fraction of cells carry at least one guide, and what fraction of those carry exactly one?</summary>

$P(0) = e^{-0.5} = 0.607$, so $P(\ge 1) = 0.393$. $P(1) = 0.5 \times 0.607 = 0.303$. Exactly one among infected: $0.303/0.393 = 0.771$ (77.1%).
</details>

<details>
<summary>2. A guide has 250 CPM at day 0 and 50 CPM at day 14. What is its LFC with a pseudocount of 1 CPM, and what does it mean?</summary>

$\log_2\frac{50 + 1}{250 + 1} = \log_2(0.203) = -2.30$: the guide fell to about 20% of its starting share, roughly a five-fold depletion. Whether this is a gene effect depends on guide efficiency, copy number and the other guides of the gene.
</details>

<details>
<summary>3. 90 of 100 reference essential genes and 10 of 200 reference non-essential genes are called essential. Compute precision, recall and the precision if only 10% of genes are essential.</summary>

TP = 90, FN = 10, FP = 10, TN = 190. Precision $= 90/100 = 0.90$; recall $= 0.90$; FPR $= 10/200 = 0.05$. At 10% prevalence: $\dfrac{0.90 \times 0.10}{0.90 \times 0.10 + 0.05 \times 0.90} = \dfrac{0.090}{0.135} = 0.667$. Precision drops because the number of non-essential genes is large, so even a small FPR produces many false calls.
</details>

<details>
<summary>4. In a calibration set with P₁ = 0.5, an assay calls 40 variants abnormal, of which 38 are pathogenic and 2 benign. What is OddsPath and the evidence level?</summary>

$P_2 = 38/40 = 0.95$. $\mathrm{OddsPath} = \dfrac{0.95 \times 0.5}{0.05 \times 0.5} = 19.0$, just above 18.7: PS3 at strong strength. With a pseudocount (one added misclassified variant) it would be lower, so check the small-sample caveat.
</details>

<details>
<summary>5. A DMS variant has 8,000 input reads and 2,000 selected reads (4 million reads in each library); wild type has 100,000 reads in both. Compute the score and its standard error.</summary>

$\mathrm{ER} = (2000/4\times10^6)/(8000/4\times10^6) = 0.25$, $\log_2 = -2.00$. Wild type has $\mathrm{ER} = 1$, so the score is $-2.00$. $\mathrm{SE} = \sqrt{1/8000 + 1/2000 + 1/10^5 + 1/10^5}/\ln 2 = 0.0366$. A fourfold depletion, very precisely estimated.
</details>

<details>
<summary>6. In an MPRA, the reference allele has 800 DNA and 3,200 RNA reads and the alternative has 800 DNA and 1,600 RNA reads. What is the allelic effect?</summary>

Ratios: ref $3200/800 = 4.0$ ($\log_2 = 2.0$), alt $1600/800 = 2.0$ ($\log_2 = 1.0$). Effect $= 1.0 - 2.0 = -1.0$ $\log_2$ units: the alternative allele has half the activity. Real analysis needs several barcodes, a variance estimate and a test (mpralm or MPRAnalyze).
</details>

<details>
<summary>7. Why can a growth-based SGE assay not by itself justify BS3 for a variant in a gene whose disease mechanism is gain of function?</summary>

A growth assay in a cell line that needs the gene measures loss of function. A variant with normal growth is not necessarily benign if its pathogenic effect is a gain of function, a dominant-negative effect or a tissue-specific role. ClinGen's framework requires the assay to match the disease mechanism before PS3 or BS3 is applied ([Brnich et al. 2019](https://doi.org/10.1186/s13073-019-0690-2)).
</details>
