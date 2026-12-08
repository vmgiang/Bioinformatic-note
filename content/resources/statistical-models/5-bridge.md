---
title: "5. Bridge to statistical genetics"
linkTitle: "Bridge to statistical genetics"
weight: 5
math: true
---

The same small set of ideas carries the whole of statistical genetics.

- **GWAS** is a regression per variant (2.1, 2.2), tested by score statistics and corrected for $10^6$ tests with a fixed threshold ($5 \times 10^{-8}$ is Bonferroni for about one million independent common variants); relatedness and structure enter through the GRM or PCs (3.1, 3.7). See [Chapter 1](../../genetic-variation/).
- **QTLs** (eQTL, sQTL, meQTL) are the same regression with a molecular phenotype, with permutation-based per-gene FDR and hidden-factor adjustment; the count models of section 1 produce the phenotype ([Chapter 3](../../bulk-rnaseq/), [Chapter 4](../../single-cell/), [Chapter 7](../../dna-methylation/)).
- **Fine-mapping and colocalisation** apply approximate Bayes factors (3.5) to the signals found by GWAS and QTL scans.
- **PRS** is a prediction problem: shrinkage of effect sizes (3.2) and evaluation by cross-validation, AUROC, calibration and liability-scale $R^2$ (3.10), with every metric needing re-checking in a new ancestry.
- **Ancestry and relatedness** rest on PCA and the GRM (3.1, 3.7); the HMM framework (3.4) gives phasing, imputation and local ancestry ([Chapter 1](../../genetic-variation/), [Chapter 2](../../t2t-pangenome/)).
- **Meta-analysis** (3.6) combines cohorts, and its heterogeneity statistics detect ancestry-specific effects.

A working rule that summarises the chapter: *choose the distribution by checking the mean–variance relationship, choose the test by what you can afford to fit, choose the correction by the error rate you care about, and choose the evaluation by what the model will be used for*. For hands-on practice, see [Chapter 13](../../learning/) and the workflow tools in [Chapter 12](../../pipelines/).
