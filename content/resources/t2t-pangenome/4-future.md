---
title: "4. Future directions (2024–2026)"
linkTitle: "Future directions"
weight: 4
math: true
---

- HPRC Release 3 and more ancestry-specific graphs, including Southeast Asian haplotypes.
- Pangenome-native coordinates and gene annotation, so that results need not be projected onto one linear sequence.
- Association testing on graph-derived variants, including SVs and tandem repeats.
- Pangenome-aware callers becoming the default in production pipelines.

## 4.1 Research directions

- **Graph-native coordinates and annotation**: HPRC2 proposes formal coordinate systems for off-reference variation ([Lucas et al. 2026](https://doi.org/10.64898/2026.07.21.739710), *preprint*). The open question is whether ClinVar, gnomAD and HGVS adopt them or keep projecting onto GRCh38/CHM13.
- **Association on graph variants**: GWAS and QTL pipelines that accept multiallelic SVs and nested bubbles without flattening them, and handle LD between a nested allele and flanking SNPs.
- **Pantranscriptome and panepigenome QTLs**: isoform- and methylation-QTL mapping per haplotype (section 3.6).
- **Better small-variant callers on graphs**, and long-read modes of Giraffe, so that the same graph serves short- and long-read cohorts.
- **Diverse, ancestry-matched graphs**: Southeast Asian assemblies are the clearest gap; Vietnam currently has a scaffold-level Kinh assembly (VHG1.2) and a graph-aware short-read resource (VN1K), but no phased T2T-level graph.

## 4.2 Applications

- **Clinical genomics of difficult genes**: lower false positives in falsely duplicated regions ([Aganezov et al. 2022](https://doi.org/10.1126/science.abl3533)), and complete haplotypes at *KIR*, *SMN* and similar loci ([Suzuki et al. 2026](https://doi.org/10.1038/s41467-026-73461-x)). A pragmatic route today is to call on a graph or CHM13 and report on GRCh38 (see [liftover](../../liftover-kmers/)).
- **Population reference building**: population-specific graphs recover more variants in the population they represent (Japanese and Saudi graphs, [Kulmanov et al. 2025](https://doi.org/10.1038/s41597-025-05652-y); VN1K, [Tran et al. 2026](https://doi.org/10.1038/s41467-026-75375-0)).
- **Pharmacogenomics and immunogenetics**: haplotype-resolved *CYP2D6*, *HLA* and *KIR* calling where short-read callers fail because of paralogues.
- **Imputation panels with SVs**: graph genotyping of SVs in a reference cohort, then imputation into array cohorts (section 5).
