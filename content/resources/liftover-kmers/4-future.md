---
title: "4. Future directions (2024–2026)"
linkTitle: "Future directions"
weight: 4
math: true
---

- Pangenome coordinate systems that make pairwise chain files unnecessary.
- k-mer-based genotyping of known variants at cohort scale (as in PanGenie).
- Compressed k-mer indexes (spectrum-preserving string sets) for searching whole sequence archives.

## 4.1 Research directions

- **Pangenome coordinates replace chain files.** HPRC Release 2 defines pangenome coordinate systems for variants without a position on a linear reference ([Lucas et al. 2026](https://doi.org/10.64898/2026.07.21.739710), *preprint*); the open problem is for annotation databases to adopt them.
- **Liftover that reports where it fails.** Region-stratified failure rates, and a standard way to flag one-to-many and many-to-one lifts, are not yet standard output.
- **Strand- and allele-aware lifting of summary statistics**, including allele frequencies and effect signs.
- **Cohort-scale k-mer genotyping and compressed k-mer indexes** that search whole sequence archives.

## 4.2 Applications

- **Clinical re-analysis on CHM13.** Aganezov et al. found that CHM13 reduces false positives in 269 medically relevant genes by up to a factor of 12 ([Aganezov et al. 2022](https://doi.org/10.1126/science.abl3533)); re-calling on CHM13 and lifting back to GRCh38 for annotation is a practical route.
- **Structural differences between builds.** The 67 additional discrepant regions of [Yang et al. 2023](https://doi.org/10.1186/s13059-023-02995-w), including the *KLRC* cluster, are the places where a lifted GRCh38 call is most likely to be wrong.
- **Quality control of sequencing cohorts.** k-mer sex checks, contamination screens and Merqury QV can be run on raw reads and assemblies before any reference is chosen.
- **Population assemblies.** A Kinh Vietnamese hybrid assembly (VHG1.2, QV 48; [Le et al. 2025](https://doi.org/10.3390/genes16050536)) is a further coordinate system; moving results between it, GRCh38 and CHM13 needs chains whose failures are counted by region.
