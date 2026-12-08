---
title: "4. Future directions (2024–2026)"
linkTitle: "Future directions"
weight: 4
math: true
---

- Paired single-cell TCR + RNA atlases linking clonotype to cell state across diseases.
- Predicting which TCR binds which peptide–HLA: models still do little better than chance on epitopes not seen in training.
- Presentation models trained on immunopeptidomics (mass spectrometry of HLA-bound peptides).
- KIR and HLA haplotypes fully resolved by T2T assemblies and pangenome graphs.

## 4.1 Research directions

- Benchmarks that hold out entire epitopes and HLA alleles, with leakage-free negatives, so that "unseen-epitope" performance means what it says ([Nielsen et al. 2024](https://doi.org/10.1016/j.immuno.2024.100045); [Lu et al. 2025](https://doi.org/10.1038/s41592-025-02910-0)).
- Allele-specific HLA expression and copy number as routine inputs to neoantigen ranking ([Filip et al. 2023](https://doi.org/10.1186/s13073-023-01154-x)).
- Long-read HLA and KIR typing at three or four fields, with phased haplotypes in diverse Asian populations.
- Generation-probability-aware clustering, so that public sequences are not mistaken for antigen-specific groups.

## 4.2 Applications

- **Drug safety.** Pre-prescription HLA-B\*15:02 (carbamazepine) and HLA-B\*58:01 (allopurinol) genotyping in Southeast Asian populations (section 3.3). In Vietnam, a southern case–control study supports the carbamazepine association but is small ([Nguyen et al. 2023](https://doi.org/10.3389/fphar.2023.1217516)), and a meta-analysis that also searched Vietnamese-language articles supports the allopurinol association ([Pham et al. 2025](https://doi.org/10.1038/s41598-025-16062-w)).
- **Cancer immunotherapy.** Neoantigen selection for vaccines and cell therapy, with HLA LOH and expression filters; TCR clonality and clone tracking as response biomarkers.
- **Infection and vaccination.** Public TCR clusters (meta-clonotypes) as repertoire biomarkers of exposure ([Mayer-Blackwell et al. 2021](https://doi.org/10.7554/eLife.68605)).
