---
title: "Coordinate liftover and k-mer tools"
weight: 3
---

## Liftover

Moving between assemblies (GRCh37, GRCh38, CHM13) is lossy. Match the tool to the data type, and report how many records failed to convert.

| Data | Tools | Notes |
|---|---|---|
| Intervals, BED, BAM, VCF | [CrossMap](https://github.com/liguowang/CrossMap), UCSC liftOver | CrossMap is actively maintained (commit December 2026). |
| SNVs and indels in VCF | [BCFtools +liftover](https://github.com/freeseek/score), Picard LiftoverVcf | The BCFtools plugin handles multiallelic sites and indels with care. |
| Annotations (GFF/GTF) | [Liftoff](https://github.com/agshumate/Liftoff) | Last commit August 2023. |
| Reads | [AirLift](https://github.com/CMU-SAFARI/AirLift) | Remaps alignments between references without full realignment; last commit May 2024. |
| Chromatin contacts | [HiCLift](https://github.com/XiaoTaoWang/HiCLift) ([Wang and Yue 2023](https://doi.org/10.1093/bioinformatics/btad389)), pairLiftOver | HiCLift updated July 2025. |
| Python | [liftover](https://github.com/jeremymcrae/liftover) | Fast Cython implementation. |

The benchmark by [Luu et al., NAR Genomics and Bioinformatics 2020](https://doi.org/10.1093/nargab/lqaa054) compares six tools on CpG sites and WGBS data. Avoid [liftOverBedpe](https://github.com/dphansti/liftOverBedpe): it targets Python 2.7 and has not been updated since 2017.

## k-mers

- [Merqury](https://github.com/marbl/merqury): reference-free assembly evaluation. The old note spelled it "Mercury".
- [KAT](https://github.com/TGAC/KAT): k-mer spectra comparison; last commit November 2022.
- [kmertools](https://github.com/anuradhawick/kmertools): k-mer feature extraction for ML and metagenomics (Rust); actively updated.
- [kmdiff](https://github.com/tlemane/kmdiff): differential k-mer analysis; last commit January 2024.
- Repeat detection: [Chen et al., Bioinformatics 2019](https://doi.org/10.1093/bioinformatics/btz262) on the D2R statistic.
