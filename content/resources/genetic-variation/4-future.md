---
title: "4. Future directions (2024–2026)"
linkTitle: "Future directions"
weight: 4
math: true
---

- **Rare-variant tests on WGS** at cohort scale, extended to non-coding regulatory units.
- **Pangenome-based association**: HPRC Release 2 reports improved association when variants are called against the pangenome *(preprint)*.
- **Multi-ancestry fine-mapping** (SuSiEx, MESuSiE) that shares causal variants across populations while allowing different LD.
- **Calibrated absolute-risk PGS** for diverse ancestries, with reporting standards.
- **Long-read population panels** that let short-read cohorts impute SVs and tandem repeats.

## 4.1 Research directions

- **Low-pass sequencing as the default cohort assay.** GLIMPSE2 against a 150,119-genome reference panel ([Rubinacci et al. 2023](https://doi.org/10.1038/s41588-023-01438-3)) removed the compute barrier; the open questions are panels matched to under-represented ancestries and joint calling of rare variants and structural variants from shallow data.
- **Individual-level, continuous ancestry in prediction.** Ding et al. ([2023](https://doi.org/10.1038/s41586-023-06079-4)) show that accuracy varies along the ancestry continuum, which argues for scores and error bars that are functions of an individual's genetic distance from the training data, not of a population label.
- **Admixture-aware testing and scores.** Local ancestry (FLARE, RFMix) combined with ancestry-specific effects (Tractor) for GWAS, and local-ancestry-aware weights for polygenic scores, remain under development for cohorts with three or more source ancestries.
- **Rare-variant tests with calibrated tails.** SPA and Firth are approximations; extending set-based tests to non-coding units while keeping type I error controlled at MAC below 10 is unsolved at that scale.
- **Secure federation at cohort scale.** SF-GWAS ([Cho et al. 2025](https://doi.org/10.1038/s41588-025-02109-1)) ran PCA- and mixed-model-based GWAS on 410,000 individuals under secure computation; extending this to rare-variant tests, fine-mapping and polygenic-score training is the next step, together with Beacon v2 networks for discovery.

## 4.2 Applications

- **Population-specific resources in Vietnam.** VN1K ([Tran et al. 2026](https://doi.org/10.1038/s41467-026-75375-0)) reports high-depth short-read WGS of 1,011 unrelated Vietnamese people, about 42 million variants including 7 million short indels and 90 thousand structural variants, a pangenome-graph reference, a long-read methylation profile, an imputation panel with high accuracy for the Vietnamese population, and loci for hepatitis B infection, triglycerides, LDL-C, glucose, HbA1c, ALT and AST.
- **Polygenic risk in Vietnamese women.** In 892 breast-cancer patients and 735 controls, a score of 34 SNPs reached AUC 0.61 (95% CI 0.56–0.68); women in the top 1% had an odds ratio of 5.09 against 0.21 in the bottom 1% ([Vinh et al. 2024](https://doi.org/10.1038/s44276-024-00100-7)). The modest AUC and small training set show why local data are needed before screening recommendations.
- **Calibration of European scores in Southeast Asians** *(preprint)*. Four European-derived coronary-artery-disease scores from the PGS Catalog, applied to 1000 Genomes Vietnamese Kinh samples, were not consistently calibrated: the standardised score of the primary score was +0.47 SD above the European mean, and 22.2–57.6% of Kinh were flagged "high risk" by the European top-20% threshold, depending on the score ([Hoang et al. 2026](https://doi.org/10.64898/2026.07.10.26357796), *preprint*). This is the situation sketched in the worked example of Section 3.12; the authors stress that distribution shift bounds but does not quantify the loss in accuracy, which needs phenotyped data.
- **Polygenic plus transcriptional risk** *(preprint)*. In 550 Vietnamese samples across nine diseases, with VN1K controls, incremental liability $R^2$ of polygenic scores ranged from 1.8% (chronic kidney disease) to 8.3% (coronary artery disease), and adding transcriptional risk scores raised it for all nine ([Nguyen et al. 2025](https://doi.org/10.64898/2025.12.08.25341869), *preprint*).
- **Low-pass sequencing in practice.** Peer-reviewed comparisons of lpWGS and arrays are in European and mixed African–European samples ([Li et al. 2021](https://doi.org/10.1101/gr.266486.120); [Chat et al. 2022](https://doi.org/10.3389/fgene.2021.790445)); No peer-reviewed lpWGS-versus-array comparison in a Vietnamese cohort was found, so for Vietnamese studies treat the choice as something to benchmark on a pilot subset against the VN1K-based panel.
