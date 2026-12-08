---
title: "4. Future directions (2024–2026)"
linkTitle: "Future directions"
weight: 4
math: true
---

## 4.1 Research directions

- **More genes, more cell types.** SGE has been extended to *BRCA2*, *RAD51C*, *BAP1* and *VHL* (Section 3.4), and 2025–2026 preprints report *BARD1* ([Woo et al. 2025](https://doi.org/10.1101/2025.11.03.25339440), *preprint*) and *RAD51D* with *XRCC2* ([Casadei et al. 2026](https://doi.org/10.64898/2026.06.12.731983), *preprint*). Assays in non-growth phenotypes will need new selection designs.
- **Editing at scale.** Base- and prime-editing scans of more than one gene at endogenous loci ([Belli et al. 2024](https://doi.org/10.1038/s41587-024-02439-1)) and prime-editing screens with single-cell readouts (a 2026 *preprint*, [De Jonghe et al.](https://doi.org/10.64898/2026.10.28.762453)).
- **Regulatory variant maps.** MPRAs of hundreds of thousands of fine-mapped variants ([Siraj et al. 2026](https://doi.org/10.1038/s41586-026-10121-6)) set the target for linking GWAS loci to mechanisms.
- **Better calibration.** Combining several multiplexed datasets and calibrated predictors into one classification ([Calhoun et al. 2026](https://doi.org/10.1186/s13073-026-01715-w)) and checking the equity effects of using them ([Dawood et al. 2024](https://doi.org/10.1186/s13073-024-01392-7)).
- **Scoring tools.** Standardised, maintained software for DMS ([Çubuk et al. 2025](https://doi.org/10.1038/s44320-025-00137-x)).

## 4.2 Applications

- **Clinical variant reclassification.** SGE scores of *BRCA1*, *BRCA2*, *RAD51C* and *BAP1* are used to classify variants of uncertain significance, via OddsPath calibration (Section 3.5).
- **Ancestry equity.** [Dawood et al. 2024](https://doi.org/10.1186/s13073-024-01392-7) found a higher prevalence of variants of uncertain significance in individuals of non-European-like genetic ancestry in gnomAD and other large reference datasets, and that incorporating calibrated MAVE data into ClinGen rules reclassified such variants at a higher rate. Functional data are independent of the ancestry of the people sequenced, which is why they help.
- **Drug target and resistance discovery.** Genome-wide knockout and CRISPRa screens find dependencies and resistance genes, with DepMap as the cross-check. Base-editing of *EGFR* tests drug response (Section 3.3).
- **Asia and Vietnam.** No published saturation genome editing, deep mutational scanning or MPRA study built specifically on a Vietnamese or Southeast Asian cohort or variant set was verified (December 2026). Population-specific rare variants from VN1K-type data are a natural *input* to look up in MaveDB and in existing SGE maps, but that would be new work, not an existing result.
