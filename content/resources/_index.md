---
title: "Genomics field guide"
linkTitle: "Genomics field guide"
weight: 2
sidebar:
  open: true
math: true
---

Nineteen chapters, one per data type or skill, each written on the same four levels:

1. **Beginner.** What the assay physically measures, the file formats, and at least one statistic computed by hand on toy numbers.
2. **Intermediate.** The standard workflow step by step, the tool for each step and why, QC metrics with thresholds and their source, and the usual pitfalls.
3. **Advanced.** Model assumptions, named benchmark papers and their winners, scaling to cohorts, and integration with other data.
4. **Future directions.** Work from 2024 to 2026. Preprints are marked *(preprint)* and may change on publication.

Most chapters end with a **bridge to statistical genetics** box: how the assay feeds QTL mapping, colocalisation or polygenic scores, and where ancestry mismatch in reference data hurts. The genetics and pangenome chapters are written for an expert reader at the advanced level; the others assume you know sequencing data but not that assay.

## Chapters

| # | Chapter | Core question |
|---|---|---|
| 1 | [Human genetic variation](genetic-variation/) | From reads to genotypes, GWAS, fine-mapping and polygenic scores |
| 2 | [T2T genomes and pangenomes](t2t-pangenome/) | What a complete reference and a graph reference change |
| 3 | [Bulk RNA-seq](bulk-rnaseq/) | Counting transcripts and testing for differential expression |
| 4 | [Single-cell and multiome](single-cell/) | Tool landscape beyond the [theory chapter](../sc-spatial/) |
| 5 | [Chromatin accessibility](chromatin-accessibility/) | ATAC-seq and scATAC-seq |
| 6 | [ChIP-seq, CUT&RUN and CUT&Tag](chip-seq/) | Where proteins and histone marks sit |
| 7 | [DNA methylation](dna-methylation/) | Arrays, bisulfite, enzymatic and native long-read calling |
| 8 | [Hi-C and the 3D genome](hi-c/) | Contact maps, compartments, TADs, loops, single-cell Hi-C |
| 9 | [Cancer genomics](cancer-genomics/) | Somatic calling, purity, signatures, clonality, liquid biopsy |
| 10 | [Immunogenomics](immunogenomics/) | TCR/BCR repertoires, HLA typing, neoantigens, deconvolution |
| 11 | [Liftover and k-mer methods](liftover-kmers/) | Moving between assemblies; counting and sketching k-mers |
| 12 | [Pipelines and workflow managers](pipelines/) | Nextflow, Snakemake, WDL, CWL, Galaxy, standards |
| 13 | [Learning paths and running a core](learning/) | A curriculum from Unix to fine-mapping |
| 14 | [Clinical variant interpretation and rare disease](clinical-variants/) | From a VCF to an ACMG classification and a diagnosis |
| 15 | [Pharmacogenomics](pharmacogenomics/) | Star alleles, phenotypes and dosing guidelines |
| 16 | [Molecular QTLs and causal inference](molecular-qtl/) | eQTL to colocalisation, TWAS and Mendelian randomisation |
| 17 | [Functional genomics screens](functional-screens/) | CRISPR screens, MPRA and variant-effect maps |
| 18 | [Microbiome and metagenomics](microbiome/) | Amplicon and shotgun data, compositionality, diversity |
| 19 | [Statistical models: a cheat-sheet](statistical-models/) | The models behind every chapter, with worked examples |
| — | [New directions, 2024 to 2026](new-directions/) | The cross-cutting trends in one page |

## What changed since a 2023-era reading list

These corrections were confirmed against primary sources or the tools' own repositories in December 2026:

- **HPRC Release 2** has 232 individuals (preprint, July 2026); Release 1 had 47.
- **UK Biobank** whole genomes for about 490,000 participants are published (Nature 2025).
- **Long-read population SVs**: 1,019 genomes from the 1000 Genomes samples (Nature 2025).
- **Nextflow 26.04** turned the strict syntax parser on by default; the nf-core template now requires Nextflow 25.10.4 or later.
- **pb-CpG-tools** is deprecated in favour of **MethBat** (PacBio's Jasmine documentation), and Jasmine now also calls 5hmC and 6mA.
- **MACS3** replaces MACS2; **SnapATAC2** replaces SnapATAC; Fast-Higashi has had no release since 2022.
- **Single-cell foundation models** do not yet beat simple linear baselines for predicting perturbation effects (peer-reviewed, 2025).
- **Vietnamese reference data**: VN1K (1,011 genomes; Nature Communications 2026) joins SG10K, GenomeAsia 100K and SEAD.

## Provenance and attribution

The topic map follows Mikhail Dozmorov's public notes, [Bioinformatics_notes](https://github.com/mdozmorov/Bioinformatics_notes) and his linked topic repositories (RNA-seq, scRNA-seq, ChIP-seq, methylation, scATAC-seq, SNP, Hi-C, scHi-C, cancer and immuno notes), released under the MIT licence (Copyright 2019 Mikhail Dozmorov). The text here is written from primary sources, not copied, and his entries were checked against those sources. The original repositories remain an excellent link collection, much larger than these chapters.

Every DOI on these pages was resolved against Crossref or OpenAlex in December 2026. Tool status (active, superseded, unmaintained) reflects releases and commits seen at that time and will drift.
