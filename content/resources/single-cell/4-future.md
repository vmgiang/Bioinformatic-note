---
title: "4. Future directions (2024–2026)"
linkTitle: "Future directions"
weight: 4
math: true
---

**Foundation models.** scGPT ([Cui et al. 2024](https://doi.org/10.1038/s41592-024-02201-0)) and Geneformer ([Theodoris et al. 2023](https://doi.org/10.1038/s41586-023-06139-9)) are transformers pre-trained on millions of cells. Peer-reviewed evaluations are sobering:

- [Kedzierska et al. 2025](https://doi.org/10.1186/s13059-025-03574-x) found that zero-shot embeddings often did worse than highly variable genes or scVI for clustering and batch integration.
- [Ahlmann-Eltze, Huber and Anders 2025](https://doi.org/10.1038/s41592-025-02772-6) found that none of the five foundation models and two other deep-learning models they tested beat simple linear or additive baselines at predicting the effect of genetic perturbations.

A reasonable position: use foundation models as embedding and annotation tools, and require any perturbation-prediction claim to beat a linear baseline. Large Perturb-seq atlases and open "virtual cell" benchmarks are where this is being tested.

Other directions: single-cell long-read isoforms, joint spatial and single-cell atlases, and population-scale single-cell cohorts for cell-type QTLs in diverse ancestries.

## 4.1 Research directions

**Always compare to a simple baseline: the foundation-model lesson.** Two peer-reviewed evaluations give the same message from different angles.

- *Embeddings.* [Kedzierska et al. 2025](https://doi.org/10.1186/s13059-025-03574-x) ("Zero-shot evaluation reveals limitations of single-cell foundation models", Genome Biology) tested Geneformer and scGPT without any fine-tuning, which is the setting that matters in discovery work where labels are unknown. They compared cell-type clustering and batch integration against HVG selection, scVI and Harmony, and reported that in some cases the foundation models were outperformed by these simpler methods; they were not consistently better.
- *Perturbation prediction.* [Ahlmann-Eltze, Huber and Anders 2025](https://doi.org/10.1038/s41592-025-02772-6) (Nature Methods) compared five foundation models and two other deep-learning models against deliberately simple baselines for predicting transcriptome changes after single or double perturbations; none outperformed the baselines. In their setting the baselines were an additive model (the double-perturbation effect equals the sum of the two single effects) and a mean of the training perturbations. [Csendes et al. 2025](https://doi.org/10.1186/s12864-025-11600-2) reached a similar conclusion for scGPT and scFoundation: even taking the mean of training examples was competitive, and the benchmark datasets have low perturbation-specific variance, so they cannot easily separate good from bad models.

*The lesson, as a checklist:* (1) before trusting a model, run the cheapest method that could answer the question (HVG + PCA, scVI, Harmony, an additive or mean predictor); (2) evaluate on a held-out perturbation, donor or study, not on random cells; (3) report the baseline next to the model in the same table; (4) check whether the dataset has enough signal for a metric to distinguish models at all. This is the same discipline as comparing a deep imputation method with a standard reference-panel imputer, or a new polygenic score with a simple clumping-and-thresholding score.

**Other research directions.** Larger and more diverse Perturb-seq atlases and open benchmarks; combined perturbation and lineage readouts (barcoded edits that record both); full-length isoform atlases per cell type; sc-eQTL cohorts across ancestries, including Southeast Asian populations, where cell-type-specific regulation of GWAS loci is largely unmeasured; joint use of sc-eQTLs and pooled screens to test candidate causal genes at GWAS loci.

## 4.2 Applications

- **Translating GWAS loci.** A cell-type sc-eQTL colocalised with a GWAS signal nominates the cell type and gene; a CRISPRi/CRISPRa screen or a Perturb-seq of the candidate enhancers ([Gasperini et al. 2019](https://doi.org/10.1016/j.cell.2018.11.029) mapped enhancer-gene links at scale) then tests it directly.
- **Immune-disease genetics.** The lupus cohort of [Perez et al. 2022](https://doi.org/10.1126/science.abf1970) combined single-cell data with genotypes to link disease associations to cell types, a template for clinical immunology cohorts.
- **Target discovery.** Genome-wide screens (bulk MAGeCK-style or Perturb-seq) identify dependencies and resistance mechanisms in cancer, and Perturb-seq shows which transcriptional programmes a hit controls.
- **Asia and Vietnam.** No Vietnam-specific single-cell eQTL or Perturb-seq study could be verified; no such published dataset was confirmed. This is a gap that population-genomics groups with local cohorts could fill, and it should be tested as an open question, not claimed.
