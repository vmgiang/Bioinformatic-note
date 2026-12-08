---
title: "4. Future directions (2024–2026)"
linkTitle: "Future directions"
weight: 4
math: true
---

- Haplotype-resolved methylomes at cohort scale from long reads, with methylation QTLs and imprinting read directly from phased reads.
- Methylation of sequence absent from the reference, mapped on pangenomes (HPRC Release 2, *preprint*).
- Routine 5hmC and 6mA calling from PacBio and nanopore data (PacBio's Jasmine now calls both).
- Long-read Vietnamese methylation references from VN1K.

## 4.1 Research directions

- Fragment-level cfDNA methylation (haplotype blocks, end motifs, size) in prospective screening cohorts, with explicit decisions on thresholds for the false-positive workup rather than headline AUC.
- Clocks that are reliable across array and sequencing platforms, with documented test-retest noise, and clocks validated in East and Southeast Asian ancestries; most clocks were trained in European-ancestry cohorts.
- Cell-type-resolved EWAS: using atlas-based deconvolution to test CpG effects within a cell type rather than adjusting away composition.
- Joint modelling of 5mC and 5hmC from native long reads, and of methylation with the sequence variants on the same haplotype.
- Causal frameworks for methylation (Mendelian randomisation with mQTLs) so that EWAS hits can be separated into cause, consequence and confounding.

## 4.2 Applications

- **Cancer detection and monitoring.** Multi-cancer tests use cfDNA methylation for screening and tissue-of-origin prediction ([Liu et al. 2020](https://doi.org/10.1016/j.annonc.2020.02.011)). The Vietnamese SPOT-MAS prospective study ([Nguyen et al. 2025](https://doi.org/10.1186/s12916-025-03929-y)) is a rare lower-middle-income-country example; remember that it was funded by the assay's manufacturer.
- **Ageing and risk stratification.** Second- and third-generation clocks (GrimAge, DunedinPACE) predict morbidity and mortality in cohorts, but are not validated for individual clinical decisions.
- **Exposure biomarkers.** Smoking has a strong, reproducible methylation signature, used to check self-report and adjust EWAS.
- **Imprinting and rare disease.** Episignature panels and phased long-read methylation detect imprinting disorders and some neurodevelopmental syndromes.
- **Cohort infrastructure.** A Vietnamese methylation reference built from VN1K would let ancestry-matched probe masks and cell-type references be derived locally.
