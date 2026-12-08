---
title: "5. Bridge to statistical genetics"
linkTitle: "Bridge to statistical genetics"
weight: 5
math: true
---

{{< figure src="images/guide/g5_caqtl.png" caption="**Fig. 5.5 | From a non-coding variant to a trait.** A variant may change transcription-factor binding, then accessibility (caQTL), then expression (eQTL) and finally the trait (GWAS). Each link can be measured as a quantitative trait locus, but any one may be invisible in the available data; a caQTL active only in a rare cell type may never reach bulk expression. Colocalisation tests whether two of these signals share one causal variant. Schematic." >}}

**Chromatin accessibility QTLs (caQTLs)** often explain GWAS loci that eQTLs miss, because a variant can change accessibility in a cell type or state that bulk expression data do not capture. In peripheral blood cells, [Mu et al. 2025](https://doi.org/10.1016/j.xgen.2025.101061) found that adding caQTLs to eQTLs substantially increased the fraction of GWAS loci with a colocalising molecular trait. Allelic imbalance of reads at heterozygous sites in a peak gives caQTL evidence from even a few individuals, provided reference bias is controlled (see [pangenomes](../../t2t-pangenome/1-beginner/#14-worked-example-reference-bias)).

Cell-type-specific peaks also define annotations for **stratified LD score regression** ([Finucane et al. 2015](https://doi.org/10.1038/ng.3404)), which tests whether a trait's heritability is enriched in a cell type's open chromatin.
