---
title: "5. Bridge to statistical genetics"
linkTitle: "Bridge to statistical genetics"
weight: 5
math: true
---

Expression is the classic molecular trait for QTL mapping. GTEx v8 ([GTEx Consortium 2020](https://doi.org/10.1126/science.aaz1776)) maps eQTLs across 49 tissues. **Colocalisation** ([coloc; Giambartolomei et al. 2014](https://doi.org/10.1371/journal.pgen.1004383)) asks whether a GWAS signal and an eQTL share one causal variant, giving posterior probabilities for five hypotheses: H0 no association, H1 GWAS only, H2 eQTL only, H3 two distinct causal variants, H4 one shared variant. A PP.H4 above 0.8 is the usual evidence of a shared signal. Most eQTL resources are of European ancestry, so colocalisation in East and Southeast Asian GWAS is often underpowered; ancestry-matched eQTL data are one of the clearest gaps.

**Splicing QTLs and transcript-level QTLs.** Many GWAS signals act through splicing rather than total expression. sQTLs are mapped on intron-excision ratios from LeafCutter, and transcript-level QTLs on Salmon estimates; the eQTL Catalogue ([Kerimov et al. 2023](https://doi.org/10.1371/journal.pgen.1010932)) provides both. Run coloc separately for gene-level, transcript-level and splicing phenotypes: a signal absent from the gene-level eQTL can be present as an sQTL.

**Practical checklist for eQTL mapping.**

1. Normalise (TMM or DESeq2 size factors, then inverse-normal transform per gene), and remove hidden factors with PEER or principal components (typically tens of factors; more factors increase eQTL discovery until power is lost).
2. Adjust for genotype principal components (ancestry), sex, batch and, for blood or tumour, cell-type proportions.
3. Test variants within about 1 Mb of the transcription start site, with per-gene permutation to control the false discovery rate.
4. Colocalise with the GWAS using coloc; PP.H4 above 0.8 supports a shared causal variant, but PP.H3 high means two distinct signals, not "no effect".
5. For a trans-ancestry study, match the eQTL reference to the GWAS ancestry or use a fine-mapping method that models the reference LD of each population.
