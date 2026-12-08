---
title: "6. Exercises"
linkTitle: "Exercises"
weight: 6
math: true
---

<details>
<summary>1. Gene X: 2 kb, 300 reads. Gene Y: 0.5 kb, 150 reads. Which has the higher TPM in this sample?</summary>

RPK: X = 150, Y = 300. Y has twice the TPM of X despite half the reads.
</details>

<details>
<summary>2. Counts for one gene: sample 1 = 40, sample 2 = 90; size factors 0.8 and 1.5. What are the normalised counts?</summary>

40/0.8 = 50 and 90/1.5 = 60: a fold change of 1.2, not the raw 2.25.
</details>

<details>
<summary>3. Five p-values: 0.002, 0.010, 0.020, 0.300, 0.800. Which pass BH at 5%?</summary>

$p \cdot 5/i$: 0.010, 0.025, 0.033, 0.375, 0.800. The running minimum leaves the first three below 0.05.
</details>

<details>
<summary>4. All controls were extracted in March and all treated samples in June. What can you conclude?</summary>

Nothing about treatment alone: extraction date and condition are confounded. Report it as a limitation, or re-run with a balanced design.
</details>

<details>
<summary>5. Two transcripts, A (effective length 900) and B (1,900), start with 60 estimated fragments each. 40 fragments are compatible with both; 60 only with A and 20 only with B. What are the estimates after one EM iteration?</summary>

Rates: 60/900 = 0.0667, 60/1900 = 0.0316. A gets 0.0667/0.0983 = 0.679 of the 40 shared fragments (27.14), B gets 12.86. New estimates: A = 60 + 27.14 = 87.14, B = 20 + 12.86 = 32.86. The estimate converges to about 95.7 and 24.3.
</details>

<details>
<summary>6. How many replicates per group for 80% power to detect a 2-fold change for a gene with mean 50 and dispersion 0.1, at p = 0.001 (Wald approximation)? Would doubling depth help?</summary>

$n = 2(1/50 + 0.1)(4.13)^2/0.693^2 = 8.5$, so 9 per group. Doubling depth to a mean of 100 gives $n = 2(0.01 + 0.1)(17.07)/0.4805 = 7.8$, i.e. 8: a small gain because the dispersion term, which depth cannot reduce, dominates.
</details>

<details>
<summary>7. A gene has two isoforms of 1,000 bp and 3,000 bp. Count totals are equal in two samples, but the long isoform makes up 20% of the molecules in one sample and 80% in the other. Is the gene differentially expressed?</summary>

Average lengths are 1,400 and 2,600 bp. Counts divided by length give 0.714 and 0.385, a 1.86-fold difference, so yes: fewer molecules in the second sample. Without a length offset a count-based model would see no change.
</details>
