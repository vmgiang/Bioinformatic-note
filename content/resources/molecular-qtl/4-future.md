---
title: "4. Future directions (2024–2026)"
linkTitle: "Future directions"
weight: 4
math: true
---

## 4.1 Research directions

- **Cell-type and context resolution.** Population single-cell eQTL cohorts (OneK1K, and the Asian Immune Diversity Atlas, section 4.2) show that many regulatory effects are specific to one cell type or state, and that the colocalisation gap persists even in large bulk resources ([Reales et al. 2026](https://doi.org/10.1371/journal.pgen.1012141)). New count-based single-cell models aim for more power and robustness ([Zhang et al. 2026](https://doi.org/10.1038/s41588-026-02830-5)); see the [single-cell chapter](../../single-cell/3-advanced/#34-population-single-cell-eqtl-designs-and-power).
- **Multi-omic fine-mapping and priors.** Joint analysis across expression, splicing, methylation and accessibility QTLs, functional-prior fine-mapping and variant-specific priors in coloc ([Pullin et al. 2025](https://doi.org/10.1371/journal.pgen.1011697)) are active areas.
- **Proteomics at scale.** Plasma proteomics of tens of thousands of people (deCODE and other large plasma-proteomics projects) turned pQTLs into the main instrument source for drug-target MR; the issues are assay specificity, tissue origin of plasma proteins and trans-pQTL pleiotropy.
- **Multi-ancestry QTL and MR.** Reference panels beyond European ancestry, and methods that model ancestry-specific LD, are the priority for fine-mapping, TWAS and MR in non-European populations.
- **Splicing and isoform QTL.** Splicing QTLs explain GWAS loci not explained by expression eQTLs; run colocalisation separately for each molecular phenotype ([Chapter 3 bridge](../../bulk-rnaseq/5-bridge/)).
- **Fewer assumptions in MR.** Methods that correct for winner's curse, weak instruments and sample overlap together are being developed; treat any new method as a sensitivity analysis next to IVW and median-based estimates until it is widely benchmarked.

## 4.2 Applications

- **Target prioritisation.** Genetic support from cis-pQTL or cis-eQTL MR with colocalisation is used to rank drug targets; the design is described in [Schmidt et al. 2020](https://doi.org/10.1038/s41467-020-16969-0), and the deCODE study reported 938 genes encoding potential drug targets with variants that influence levels of possible biomarkers ([Ferkingstad et al. 2021](https://doi.org/10.1038/s41588-021-00978-w)).
- **Interpreting GWAS loci.** Colocalisation of GWAS and QTL signals nominates genes and cell types at autoimmune and cardiometabolic loci; OneK1K used MR to assign 305 autoimmune risk loci to cell types ([Yazar et al. 2022](https://doi.org/10.1126/science.abf3041)).
- **Asian resources (verified publications).**
  - *Single-cell eQTL.* The Asian Immune Diversity Atlas ([Kock et al. 2025](https://doi.org/10.1016/j.cell.2025.02.017)) comprises 1,265,624 circulating immune cells from 619 donors across 7 population groups in 5 Asian countries, and reports functional variants that influence cell-type-specific expression and are under-represented in non-Asian populations.
  - *Han Chinese pQTL.* [Xu et al. 2023](https://doi.org/10.1038/s41467-023-36491-3) measured 304 proteins by mass spectrometry in 2,958 Han Chinese participants and found 195 variant–protein associations; colocalisation and MR highlighted 60 gene–protein–phenotype associations, of which 45 had not been prioritised in Europeans. A larger SomaScan atlas of 7,289 aptamers in 3,965 Chinese adults identified 3,212 pQTLs, with 572 high-confidence protein–phenotype pairs supported by both colocalisation and MR ([Pozarickij et al. 2026](https://doi.org/10.1016/j.scib.2026.10.060)).
  - *Japan.* A plasma-proteome atlas from the Nagahama cohort is available only as a preprint ([Yang et al. 2025](https://doi.org/10.1101/2025.11.20.25340712), *preprint*); it should be treated as unreviewed.
  - *Vietnam and Southeast Asia.* No verified published Vietnamese eQTL, pQTL, mQTL or single-cell QTL study was found (OpenAlex, December 2026), so none is cited; a population-matched resource from a Vietnamese cohort would be new. Singapore is represented through the Asian Immune Diversity Atlas above.
- **Practical consequence.** For an Asian GWAS, use the Asian-ancestry QTL sets where they exist for the tissue of interest, state the LD reference population, and report when only European QTL data were available.
