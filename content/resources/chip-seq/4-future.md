---
title: "4. Future directions (2024–2026)"
linkTitle: "Future directions"
weight: 4
math: true
---

- Single-cell and multi-target CUT&Tag, profiling several marks in the same cell.
- Long-read CUT&Tag and DiMeLo-seq, which mark binding by methylating nearby DNA and read it on long molecules, giving haplotype-resolved binding in repeats.
- Antibody-free profiling of chromatin state with Fiber-seq.

## 4.1 Research directions

- Quantitative, spike-in-aware comparison across marks and doses, with a clear statement of what the spike-in assumes.
- Combined single-cell multiomics: single-cell CUT&Tag with transcriptome or accessibility from the same cell, so that regulatory marks are linked to cell states.
- Better benchmarks for CUT&Tag peak callers and normalisation, including protocol-specific effects of fixation and antibody.

## 4.2 Applications

- **Low-input clinical samples.** CUT&RUN and CUT&Tag need far fewer cells than ChIP-seq, so biopsies, sorted populations and rare cells become tractable. [Henikoff et al. 2023](https://doi.org/10.1038/s41467-023-41666-z) showed that CUT&Tag also works on formalin-fixed, paraffin-embedded (FFPE) samples, which opens archived pathology blocks with years of follow-up. Expect noisier signal and a higher fraction of fragmented DNA than in fresh nuclei: use IgG controls on the same block, check the fragment-size profile, and apply the same antibody-validation standard as for fresh material.
- **Liquid biopsy.** [Sadeh et al. 2021](https://doi.org/10.1038/s41587-020-00775-6) used ChIP-seq of plasma cell-free nucleosomes to infer gene-expression programmes of the cells of origin, a route to tissue-of-origin and tumour signals from a blood draw.
- **Single-cell histone and TF profiling.** [Bartosovic et al. 2021](https://doi.org/10.1038/s41587-021-00869-9) adapted CUT&Tag to single cells in complex tissues, mapping histone modifications and transcription factors cell type by cell type. Single-cell CUT&Tag data are very sparse (a few thousand unique fragments per cell), so analysis follows scATAC practice: binned or peak counts, LSI, and clustering on aggregated groups.
