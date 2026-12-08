---
title: "4. Future directions (2024–2026)"
linkTitle: "Future directions"
weight: 4
math: true
---

- Long-read isoform atlases per sample, and direct RNA sequencing that calls modifications (m6A, pseudouridine) in the same read.
- Pantranscriptomes matched to pangenome haplotypes (HPRC Release 2, *preprint*), which reduce reference bias in allele-specific expression.
- Read-level allele-specific expression on personal or graph genomes.

## 4.1 Research directions

- **Quantification from long reads.** LRGASP found identification solved better than quantification. The open problem is deeper, cheaper long-read data (Kinnex-style concatenation, higher-yield nanopore flow cells) and models that combine long-read structure with short-read depth.
- **Calibrated testing in cohorts.** Rank tests, permutation and robust models for hundreds to thousands of samples, plus pseudobulk and cell-type deconvolution, to separate expression changes from composition changes.
- **Splicing as a first-class phenotype.** Intron-usage and isoform QTLs, with annotation-free methods, explain disease variants that expression eQTLs miss.
- **Ancestry-matched references.** Expression and splicing reference panels for under-represented populations, including Southeast Asian cohorts; No verified Vietnamese bulk RNA-seq cohort paper was found (OpenAlex, December 2026), so none is cited.
- **Foundation models for expression.** Sequence-to-expression and expression foundation models are advancing quickly, but they are benchmarked mostly on European-ancestry data and should be treated as hypotheses until validated.

## 4.2 Applications

- **Rare-disease diagnosis.** When exome or genome sequencing finds no causal variant, RNA-seq of an accessible tissue can reveal aberrant expression, aberrant splicing and monoallelic expression. [Cummings et al. 2017](https://doi.org/10.1126/scitranslmed.aal5209) showed that RNA-seq improves the diagnostic yield in Mendelian disease; [Yépez et al. 2022](https://doi.org/10.1186/s13073-022-01019-9) described its clinical implementation with OUTRIDER ([Brechtmann et al. 2018](https://doi.org/10.1016/j.ajhg.2018.10.025)) for expression outliers and FRASER ([Mertes et al. 2021](https://doi.org/10.1038/s41467-020-20573-7)) for splicing outliers; FRASER 2.0 ([Scheller et al. 2023](https://doi.org/10.1016/j.ajhg.2023.10.014)) improves splicing detection with the intron Jaccard index. Results need a matched reference of control samples from the same tissue, and the diagnostic tissue (blood, fibroblasts) must express the gene of interest.
- **Long-read clinical use.** Full-length reads resolve complex splicing and phase variants to isoforms. A 2026 study reports that HiFi long-read RNA sequencing improves diagnostics in rare disorders ([Jaramillo Oquendo et al. 2026](https://doi.org/10.1038/s41431-026-02042-9)); read the original paper for the cohort and yield before relying on it.
- **Population-scale resources.** GTEx v8 ([GTEx Consortium 2020](https://doi.org/10.1126/science.aaz1776)) and the eQTL Catalogue ([Kerimov et al. 2023](https://doi.org/10.1371/journal.pgen.1010932)) provide uniformly processed expression, eQTL and transcript-level QTL data for colocalisation and fine-mapping. Check the GTEx portal for the current release before analysis.
- **Population-specific analysis.** Applying a European reference to an Asian cohort changes gene models, isoform usage and variant effects. Vietnamese long-read and genomics resources (for example VN1K) can supply population-matched references, but no verified published bulk RNA-seq application was found, so none is claimed.
