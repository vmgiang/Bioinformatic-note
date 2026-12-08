---
title: "4. Future directions (2024–2026)"
linkTitle: "Future directions"
weight: 4
math: true
---

- Joint scATAC + RNA atlases across tissues and ancestries.
- Large multimodal sequence models such as AlphaGenome ([Avsec et al. 2026](https://doi.org/10.1038/s41586-025-10014-0)) that predict accessibility, expression and splicing together; useful for prioritising non-coding variants, but they still need validation in your population and tissue.
- Single-molecule long-read accessibility (Fiber-seq), which reads accessibility, methylation and sequence on the same molecule and is haplotype-resolved; HPRC Release 2 includes such a map *(preprint)*.

## 4.1 Research directions

- Bias-aware sequence models (ChromBPNet-type) trained on many cell types, so that variant effects are read from bias-free signal rather than raw reads.
- Joint multiome atlases with calibrated peak–gene links, checked against perturbation data rather than correlation alone.
- Footprinting at single-cell or single-molecule resolution; Fiber-seq footprints avoid Tn5 bias because an adenine methyltransferase marks accessible DNA on long molecules, although that enzyme has its own sequence preference.
- Consistent comparison of protocols and pipelines; [Yan et al. 2020](https://doi.org/10.1186/s13059-020-1929-3) give a practical map of the bulk ATAC-seq analysis choices.

## 4.2 Applications

- **Tumour epigenomes.** [Corces et al. 2018](https://doi.org/10.1126/science.aav1898) profiled the accessibility landscape of primary human cancers (TCGA samples), linking regulatory regions to cancer-type-specific programmes and to non-coding risk variants. ATAC-seq works on frozen tissue and low input, which suits clinical biopsies.
- **Variant interpretation.** Accessible, footprinted and model-predicted disruption of a motif together provide evidence to rank a non-coding GWAS variant before functional testing.
