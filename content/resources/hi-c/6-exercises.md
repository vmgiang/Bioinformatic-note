---
title: "6. Exercises"
linkTitle: "Exercises"
weight: 6
math: true
---

<details>
<summary>1. A map has 1.5 × 10⁸ valid contacts. Is 5 kb resolution realistic for the human genome?</summary>

No: 1.5 × 10⁸ × 2 / 620,000 ≈ 480 contacts per 5-kb bin on average, below the ~1,000 target, and many bins will have fewer. 10–25 kb is more realistic.
</details>

<details>
<summary>2. Contacts at 20 kb average 300 and at 200 kb average 15. What is the P(s) slope?</summary>

$\log_{10}(15/300)/\log_{10}(10) = \log_{10}(0.05) = -1.30$.
</details>

<details>
<summary>3. A heterozygous 300-kb deletion removes a TAD boundary next to a developmental gene. What would you look for in the patient's Hi-C or in an Akita prediction?</summary>

Loss of insulation at the deleted boundary and new contacts between the gene's promoter and enhancers in the neighbouring domain (a merged TAD). Then check whether those enhancers are active in the relevant tissue.
</details>

<details>
<summary>4. Why do cohesin depletion experiments separate TADs from compartments?</summary>

Removing cohesin abolishes loops and TADs but leaves compartments (they even sharpen), so compartments do not need loop extrusion and arise from a different mechanism.
</details>

<details>
<summary>5. A pixel has 45 contacts and the local background expects 20. Write P(X ≥ 45) approximately and say whether it passes a Bonferroni threshold for 10⁶ tests at 1%.</summary>

Compute the Poisson tail: P(X ≥ 45 | μ = 20) is about 1.1 × 10⁻⁶ (check with `scipy.stats.poisson.sf(44, 20)`). The Bonferroni threshold is 0.01/10⁶ = 10⁻⁸, so the pixel does not pass.
</details>

<details>
<summary>6. A loop set has 600 convergent, 250 tandem and 150 divergent motif pairs. Is it close to the >90% convergent benchmark? What does it suggest?</summary>

600/1000 = 0.60 convergent, enrichment 2.4 over the random 0.25 but well below 0.90. The set is probably mixed: some real CTCF loops plus false positives or CTCF-independent loops. Check APA and replicate reproducibility.
</details>

<details>
<summary>7. Why is a pixel-wise t-test on balanced contact values a poor way to find differential loops?</summary>

Counts are discrete and overdispersed with a mean-dependent variance, depth differs between libraries, expected contacts depend on distance, and millions of pixels are tested. A negative-binomial model with replicate-estimated dispersion, normalisation and FDR handles all four.
</details>
