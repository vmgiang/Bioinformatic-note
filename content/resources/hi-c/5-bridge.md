---
title: "5. Bridge to statistical genetics"
linkTitle: "Bridge to statistical genetics"
weight: 5
math: true
---

Most GWAS variants are non-coding and act on genes that are not the nearest one. Contact data link enhancers to promoters. The Activity-by-Contact model ([Fulco et al. 2019](https://doi.org/10.1038/s41588-019-0538-0); [Nasser et al. 2021](https://doi.org/10.1038/s41586-021-03446-x)) scores each enhancer–gene pair as

$$
\text{ABC}_{E,G} = \frac{A_E \times C_{E,G}}{\sum_{e} A_e \times C_{e,G}},
$$

where $A$ is enhancer activity (geometric mean of ATAC or DNase and H3K27ac signal) and $C$ is contact frequency with the gene's promoter, summed over all elements within 5 Mb.

> **Worked example.** Gene G has three candidate enhancers: E1 (activity 10, contact 0.05), E2 (4, 0.20), E3 (2, 0.10). Products are 0.5, 0.8 and 0.2, total 1.5, so the scores are 0.33, 0.53 and 0.13. E2 is the strongest regulator even though E1 is more active, because E2 is in closer contact. A GWAS credible SNP in E2 points to G even if another gene is nearer.

ABC is one of the better single predictors of the causal gene at a GWAS locus, and it works with an average Hi-C map when cell-type Hi-C is missing, since contact frequency is more conserved across cell types than activity.
