---
title: "6. Exercises"
linkTitle: "Exercises"
weight: 6
math: true
---

<details>
<summary>1. Counts are A = 80, B = 15, C = 5. What are the Shannon index (nats), effective number of taxa and Gini–Simpson index?</summary>

$p = (0.8, 0.15, 0.05)$. $H = -(0.8\ln 0.8 + 0.15\ln 0.15 + 0.05\ln 0.05) = 0.1785 + 0.2846 + 0.1498 = 0.613$. $e^H = 1.85$. $\sum p^2 = 0.64 + 0.0225 + 0.0025 = 0.665$, so $1 - D = 0.335$.
</details>

<details>
<summary>2. Samples x = (10, 0, 30) and y = (20, 10, 10). Compute Bray–Curtis dissimilarity.</summary>

Minima: 10, 0, 10, sum 20. Totals: 40 and 40. $BC = 1 - 2 \times 20/80 = 0.5$.
</details>

<details>
<summary>3. The counts (200, 100, 100) become (200, 100, 100) × 3 in a deeper sample. What are the CLR values, and how do they compare?</summary>

CLR is scale invariant. $\ln$ values: 5.298, 4.605, 4.605 with mean 4.836, so CLR = (0.462, −0.231, −0.231) for both samples. Multiplying by 3 adds $\ln 3$ to every log count and to the mean, which cancels.
</details>

<details>
<summary>4. A kit adds 0.02 ng of contaminant DNA per tube. What contaminant share do you expect at 2 ng and at 0.02 ng of real DNA input?</summary>

At 2 ng: $0.02/2.02 = 0.99\%$. At 0.02 ng: $0.02/0.04 = 50\%$. The share rises as input falls; this is the signature used by decontam's frequency method.
</details>

<details>
<summary>5. Why can a PERMANOVA with p = 0.001 still be misleading, and what test do you add?</summary>

PERMANOVA responds to differences in dispersion as well as in centroid, especially when group sizes differ. Run `betadisper` (distance to centroid, then ANOVA with permutation), and plot the ordination. If dispersion differs, a significant PERMANOVA cannot be read as a shift in the group centre.
</details>

<details>
<summary>6. A dataset has depths from 3,000 to 120,000 reads. You want to compare Shannon diversity across groups and also find differential taxa. What do you do for each?</summary>

Shannon: rarefy to a depth that retains most samples (for example 3,000 to 5,000, checking that diversity curves have plateaued), or rarefy many times and average; confirm with a second depth. Differential taxa: do not rarefy; use a compositional or count model that includes depth in the design (ANCOM-BC2, ALDEx2, LinDA, MaAsLin), and report the taxa found by at least two methods, following the consensus advice of Nearing et al.
</details>

<details>
<summary>7. A tree has three tips with root-to-node branches: n1 (0.5) holding A (1) and B (1), and C attached to the root with branch 2. What is Faith's PD for {A, C} and for {A, B}?</summary>

{A, C}: A (1) + n1 (0.5) + C (2) = 3.5. {A, B}: A (1) + B (1) + n1 (0.5) = 2.5. Faith PD rises more when the added taxon sits on a distant branch.
</details>
