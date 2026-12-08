---
title: "5. Bridge to statistical genetics"
linkTitle: "Bridge to statistical genetics"
weight: 5
math: true
---

This chapter is where GWAS ([Chapter 1](../../genetic-variation/)) meets the molecular chapters. A GWAS locus becomes a mechanism in four steps: **map** the locus's associations with molecular traits (this chapter, section 2); **fine-map** the signals to credible sets (section 3.1, and the [GWAS fine-mapping section](../../genetic-variation/3-advanced/#32-fine-mapping)); **colocalise** them (section 3.2, and the [colocalisation section](../../genetic-variation/3-advanced/#34-colocalisation-and-causal-inference)); and **test causality** of the intermediate trait with MR or SMR. The molecular trait chapters supply the phenotypes: [bulk RNA-seq](../../bulk-rnaseq/) for expression and splicing, [single-cell](../../single-cell/) for cell-type eQTLs, [chromatin accessibility](../../chromatin-accessibility/) for caQTLs and [DNA methylation](../../dna-methylation/) for mQTLs.

Three links to other parts of the guide:

- **Polygenic scores.** MR instruments are the genome-wide significant variants of a GWAS; a PRS uses many more. Both are weakened by ancestry mismatch, so the LD-reference and ancestry cautions in this chapter apply equally to PRS.
- **Heritability and enrichment.** Stratified LD-score regression with QTL annotations tests whether trait heritability concentrates in variants with expression effects; colocalisation then tests specific loci.
- **Ancestry.** eQTL effect sizes and allele frequencies differ between populations; matching ancestry in the QTL reference, the LD matrix and the GWAS is the single most important design decision for methods in this chapter.
