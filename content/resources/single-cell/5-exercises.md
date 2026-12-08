---
title: "5. Exercises"
linkTitle: "Exercises"
weight: 5
math: true
---

<details>
<summary>1. You load a 10x channel for 15,000 recovered cells (original chips). About how many doublets?</summary>

About $15 \times 0.8\% = 12\%$, roughly 1,800 barcodes.
</details>

<details>
<summary>2. Two conditions, 4 donors each, 2,000 cells per donor. How many replicates does a pseudobulk test have per group?</summary>

Four: donors, not cells, are the replicates.
</details>

<details>
<summary>3. B cells rise from 10% to 20% of PBMCs after treatment, while their gene expression is unchanged. What does a pseudobulk DE test on all PBMCs show?</summary>

B-cell markers appear "up-regulated" in the bulk of PBMCs. The change is in composition, not expression; test DE within cell types and abundance separately.
</details>

<details>
<summary>4. A Perturb-seq screen uses mean MOI λ = 1. What fraction of cells carry no guide, and what fraction of guide-carrying cells carry exactly one?</summary>

$P(0) = e^{-1} = 0.368$, so 36.8% carry no guide. $P(1) = 0.368$, $P(\ge 2) = 1 - 0.368 - 0.368 = 0.264$. Among carriers ($1 - 0.368 = 0.632$), $0.368 / 0.632 = 58.2\%$ have exactly one guide. A lower MOI would give cleaner single-guide cells at the cost of more empty cells.
</details>

<details>
<summary>5. A gene has three guides at normalised ranks 0.005, 0.02 and 0.30 in a pooled screen. Compute the RRA score.</summary>

With $n = 3$, $\rho_k = I_{u_{(k)}}(k, n - k + 1)$: $\rho_1 = 1 - (1 - 0.005)^3 = 0.0149$; $\rho_2 = 0.0012$; $\rho_3 = 0.30^3 = 0.0270$. The RRA score is the minimum, $0.0012$, driven by the two strongest guides; the weak third guide does not change it.
</details>

<details>
<summary>6. Using the power table in section 3.4, which gives more power for a modest eQTL at 982 donors: raising cells per pseudobulk from 100 to 1000, or tripling donors to about 3000 at 100 cells?</summary>

Raising cells from 100 to 1000 moves the power from 0.127 to 0.179. Going to 3000 donors at 100 cells gives 0.908. Donors matter far more once the technical variance ($4/m$) is small compared with the between-donor variance of 0.25; extra cells only help while $4/m$ is comparable to that.
</details>
