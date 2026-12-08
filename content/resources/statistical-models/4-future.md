---
title: "4. Future directions (2024–2026)"
linkTitle: "Future directions"
weight: 4
math: true
---

## 4.1 Research directions

- **Calibrated machine learning.** Deep models often rank well and calibrate poorly. The TRIPOD+AI reporting guideline ([Collins et al. 2024](https://doi.org/10.1136/bmj-2023-078378)) covers prediction models built with regression or machine learning and asks authors to report performance measures such as calibration. In genomics the open problem is calibration across ancestries and across time, where accuracy varies continuously along the ancestry continuum ([Ding et al. 2023](https://doi.org/10.1038/s41586-023-06079-4)).
- **Individual-level uncertainty.** The polygenic score of one person is an estimate with its own error: [Ding et al. 2022](https://doi.org/10.1038/s41588-021-00961-5) showed that individual PRS uncertainty is large enough to change risk-group assignment. Conformal prediction ([Angelopoulos and Bates 2023](https://doi.org/10.1561/2200000101)) gives intervals with finite-sample coverage under exchangeability, and its use for PRS (for example conformalised quantile regression, [Wang et al. 2025](https://doi.org/10.1101/2025.10.13.682102), *preprint*) is early; coverage guarantees weaken under ancestry shift, which is the setting that matters.
- **Causal machine learning.** Double machine learning ([Chernozhukov et al. 2018](https://doi.org/10.1111/ectj.12097)) combines flexible nuisance models with debiased estimates of a causal parameter. Combining it with genetic instruments (Mendelian randomisation) or with perturbation data is an active area; the key question remains whether the identifying assumptions hold, not the flexibility of the learner.
- **Valid inference after data-driven steps.** Selective inference for clustering ([Gao et al. 2022](https://doi.org/10.1080/01621459.2022.2116331)), data thinning and sample splitting are replacing the circular "cluster, then test" workflow.
- **Heavy-tailed and overdispersed models at cohort scale.** Rank-based and saddlepoint methods (SAIGE, REGENIE) keep type I error under case–control imbalance; extending them to rare variants and to long-read structural variants is open.
- **Scalable inference.** Mixed models, fine-mapping and Bayesian regression are being re-implemented for distributed engines ([Chapter 12](../../pipelines/)).

## 4.2 Applications

- **Variant calling and QC.** Genotype likelihoods, Hardy–Weinberg tests and allele-balance checks (sections 1.2 and 1.5) remain the first filters in clinical and research pipelines.
- **Multi-cohort and multi-ancestry studies.** Fixed-effect meta-analysis and heterogeneity statistics (3.6) are the standard way to combine cohorts; a high $I^2$ at a locus is a flag for ancestry-specific effects or a technical difference between cohorts.
- **Clinical risk prediction.** Evaluation by calibration, decision curves and liability-scale $R^2$ (3.10) is what separates a publishable PRS from a usable one.
- **Vietnam and Southeast Asia.** VN1K ([Tran et al. 2026](https://doi.org/10.1038/s41467-026-75375-0)) provides a Vietnamese resource of 1,011 unrelated individuals with high-depth whole-genome sequencing, a pangenome-informed variant callset and a population-matched imputation panel, so the allele-frequency and reference assumptions behind all of these models can be checked in the target population. GRUD ([Duong et al. 2023](https://doi.org/10.1038/s41598-023-50086-4)) is a recurrent-network genotype imputation method for low-cost genotyping platforms; the PRS preprint of [Nguyen et al. 2025](https://doi.org/10.64898/2025.12.08.25341869) (*preprint*) evaluates seven PRS algorithms for nine diseases in Vietnamese samples. No verified Vietnamese application of conformal prediction or of causal machine learning to genomic data was found (OpenAlex, December 2026), so none is claimed.
