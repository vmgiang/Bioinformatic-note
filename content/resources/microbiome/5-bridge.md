---
title: "5. Bridge to statistical genetics"
linkTitle: "Bridge to statistical genetics"
weight: 5
math: true
---

The microbiome is a phenotype of the host–environment pair. Three links to the rest of this guide:

1. **mbGWAS and mbQTL.** Treat a taxon or pathway as a quantitative trait: transform (CLR or rank-based inverse normal), adjust for age, sex, depth, batch and genetic principal components, and test each variant with a linear model as in a standard GWAS ([Chapter 1](../../genetic-variation/)). The lactase locus and ABO are the reproducible examples. Heritability estimates for most taxa are low, so GWAS needs thousands of samples, and effect sizes for taxa depend on cohort diet.
2. **Ancestry and structure.** Microbiome composition correlates with geography, diet and household, which correlate with ancestry. A microbiome–genotype association that vanishes after adjusting for population structure and shared environment is confounded, not genetic.
3. **Normalisation parallels.** Library-size normalisation, compositional effects and mean–variance trends are the same issues met in bulk RNA-seq ([Chapter 3](../../bulk-rnaseq/)). DESeq2-style size factors assume most features do not change; so does ANCOM-BC2. Mendelian randomisation of microbial traits shares the assumptions (relevance, independence, exclusion) of MR for any exposure, with weaker instruments. For cohorts such as VN1K, matched genotypes and stool metagenomes would allow population-specific mbQTL and the study of local strain diversity, but no published mbGWAS from a Vietnamese cohort was found (December 2026).

Pipelines for such work are workflow-managed (see [Chapter 12](../../pipelines/)), for example the nf-core pipelines for amplicon and shotgun data.
