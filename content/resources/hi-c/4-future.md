---
title: "4. Future directions (2024–2026)"
linkTitle: "Future directions"
weight: 4
math: true
---

- Multi-way contacts from long reads (Pore-C), which show which three or more loci meet at once.
- Combined imaging and sequencing of 3D structure in single cells.
- Pangenome-aware Hi-C mapping, which matters at SVs and segmental duplications.
- Caution about deep-learning "enhancement" of low-depth maps: recent benchmarks report that enhanced maps rarely recover loops better than simpler baselines once depths differ from training data.

## 4.1 Research directions

- Targeted deep assays (RCMC, capture Micro-C) at GWAS loci in disease-relevant primary cells, so that each locus has a verified enhancer-promoter contact instead of a prediction.
- Benchmarks that evaluate loop callers against orientation-aware and perturbation-validated sets, not only against each other, and that report depth-matched results.
- Replicate-aware differential methods for single-cell and sparse data, where dispersion estimation is hardest.
- Unified sequence models (AlphaGenome) that predict folding together with expression and accessibility, evaluated on contact maps in cell types and ancestries they were not trained on.
- Population-scale 3D genome data: heritability of contacts and contact QTLs, which require hundreds of samples and low-cost assays.

## 4.2 Applications

- **Non-coding GWAS interpretation.** Linking variants to genes with contact-aware maps such as ENCODE-rE2G ([Gschwind et al. 2026](https://doi.org/10.1038/s41586-026-10781-4)) and ABC ([Nasser et al. 2021](https://doi.org/10.1038/s41586-021-03446-x)).
- **Rare disease with structural variants.** Boundary-disrupting SVs and enhancer hijacking explain unsolved developmental disorders and some cancers (section 3.3); Hi-C or sequence-to-contact predictions prioritise candidates.
- **Cancer genomics.** Rearrangements that move an enhancer to an oncogene are detectable as off-diagonal blocks (section 3.2).
- **Asia and Southeast Asia.** No published Hi-C resource specific to Southeast Asian or Vietnamese populations could be verified (December 2026); contact maps and ABC links are mostly from European-ancestry or cell-line samples. A VN1K-based GWAS locus is a natural place to apply capture Hi-C or Micro-C; that would be new work, not an existing result.
