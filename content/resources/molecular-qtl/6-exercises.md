---
title: "6. Exercises"
linkTitle: "Exercises"
weight: 6
math: true
---

<details>
<summary>1. A gene has 1,000 permutations, and 9 of the minimum p-values are as small as or smaller than the observed minimum. What is the empirical gene-level p-value, and why is the beta approximation needed for gene-level FDR across thousands of genes?</summary>

$P = (9 + 1)/(1000 + 1) = 0.00999$. The smallest value reported is $1/1001 \approx 0.001$, so the empirical p-value cannot resolve genes with $P \lt 0.001$, and a q-value needs an accurate p-value for every gene. The beta approximation fits a smooth null distribution to the 1,000 minima and gives extreme p-values from the fitted tail.
</details>

<details>
<summary>2. Three SNPs have approximate Bayes factors 90, 9 and 1 (single-effect model). Give the PIPs and the 95% credible set.</summary>

The sum is 100, so the PIPs are 0.90, 0.09 and 0.01. Sorted: 0.90, then 0.99 after adding the second. The 95% credible set is the first two SNPs (cumulative 0.99). The first SNP alone has 0.90 and does not reach 0.95.
</details>

<details>
<summary>3. coloc returns PP.H3 = 0.90 and PP.H4 = 0.05 for a GWAS locus and a pQTL. A colleague says "the pQTL has no effect at this locus". Is that right?</summary>

No. PP.H3 high means both traits have a causal variant, but different ones: the pQTL signal exists, and coincidentally lies next to the GWAS signal. Neither the gene nor the protein is supported as the mediator; high PP.H1 (GWAS only) would be the "no QTL signal" outcome. Check conditional or SuSiE-based colocalisation if the locus has several signals, and make sure the LD reference matches.
</details>

<details>
<summary>4. Two SNPs, w = (0.5, 0.5), z = (3, 3). Compute z_TWAS when the SNPs have r = 1 and when r = 0.</summary>

Numerator: $0.5 \times 3 + 0.5 \times 3 = 3$. For $r = 1$: $\mathbf{w}^{\top}R\,\mathbf{w} = 0.25 + 0.25 + 2 \times 0.25 = 1$, so $z_{\mathrm{TWAS}} = 3/1 = 3$. For $r = 0$: $\mathbf{w}^{\top}R\,\mathbf{w} = 0.5$, so $z_{\mathrm{TWAS}} = 3/\sqrt{0.5} = 4.24$. Ignoring LD (treating perfectly correlated SNPs as independent) inflates the statistic by a factor 1.41.
</details>

<details>
<summary>5. One variant has β_X = 0.25 (exposure) and β_Y = 0.05 (outcome, SE 0.02). Give the Wald ratio, its SE and z.</summary>

Ratio $= 0.05/0.25 = 0.20$; $\mathrm{SE} \approx 0.02/0.25 = 0.08$; $z = 0.20/0.08 = 2.5$ ($P = 0.012$). The SE ignores the error in $\hat\beta_X$, which is a first-order approximation.
</details>

<details>
<summary>6. Two variants give Wald ratios 0.2 (SE 0.08) and 0.4 (SE 0.10). Compute the IVW estimate and its SE.</summary>

Weights $1/\mathrm{SE}^2 = 156.25$ and $100$. $\hat\beta_{\mathrm{IVW}} = (156.25 \times 0.2 + 100 \times 0.4)/256.25 = 71.25/256.25 = 0.278$; $\mathrm{SE} = 1/\sqrt{256.25} = 0.0625$. The estimate sits nearer the more precise ratio (0.2). Two variants cannot test heterogeneity reliably.
</details>

<details>
<summary>7. A cis-pQTL for protein P lies at a missense variant in the protein's epitope region. Why can an MR analysis using it be misleading, and what two checks help?</summary>

The missense variant can change how well the aptamer or antibody binds the protein, so the measured level changes without any change in true abundance. The instrument then does not satisfy relevance in the intended sense, and the MR estimate refers to an assay artefact. Checks: replicate the pQTL with a different platform (for example mass spectrometry or another affinity reagent), and require that an independent cis variant (not the missense variant) also associates with the protein and colocalises with the outcome signal.
</details>
