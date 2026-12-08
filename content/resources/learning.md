---
title: "13. Learning paths and running a core"
linkTitle: "13. Learning paths"
weight: 13
---

A curriculum from the command line to fine-mapping, the curated lists worth following, and what is known about running a bioinformatics core.

## 1. A curriculum, beginner to advanced

| Stage | What to learn | Material |
|---|---|---|
| 1. Tools | Unix shell, Git, Python or R, reproducible environments | Software Carpentry ([Wilson et al. 2014](https://doi.org/10.1371/journal.pbio.1001745)); Rosalind problems |
| 2. Statistics | Distributions, testing and multiple testing, linear and generalised linear models, mixed models, Bayesian basics | *Modern Statistics for Modern Biology* (Holmes and Huber, free online); the worked examples in each chapter here |
| 3. One assay end to end | Pick the data type you work with and follow its chapter in this guide | Galaxy Training Network ([Hiltemann et al. 2023](https://doi.org/10.1371/journal.pcbi.1010752)); OSCA for single cell ([Amezquita et al. 2020](https://doi.org/10.1038/s41592-019-0654-x)); [Heumos et al. 2023](https://doi.org/10.1038/s41576-023-00586-w) |
| 4. Statistical genetics | GWAS QC, association, LD, imputation, fine-mapping, PGS | GWAS tutorial ([Marees et al. 2018](https://doi.org/10.1002/mpr.1608)); QC protocol ([Anderson et al. 2010](https://doi.org/10.1038/nprot.2010.116)); [chapter 1](../genetic-variation/) |
| 5. Engineering | Workflow managers, containers, cloud, distributed computing | Nextflow training (updated for strict syntax), nf-core bytesize talks, Hail tutorials; [chapter 12](../pipelines/) |

A rule that saves time at every stage: reproduce one published figure from its public data before building your own analysis.

## 2. Curated lists

| List | Status (December 2026) |
|---|---|
| [Awesome-Bioinformatics](https://github.com/danielecook/Awesome-Bioinformatics) | Very active |
| [awesome-single-cell](https://github.com/seandavi/awesome-single-cell) | Very active |
| [awesome-bioinformatics-education](https://github.com/lskatz/awesome-bioinformatics-education) | Active |
| [SIB training collection](https://github.com/sib-swiss/training-collection) | Updated continuously |
| [Caltech BE/CS/Bi 183, 2023](https://github.com/pachterlab/BI-BE-CS-183-2023) | Static course, current methods |
| [Harvard Informatics: learning bioinformatics at home](https://github.com/harvardinformatics/learning-bioinformatics-at-home) | Last commit January 2025 |
| [OSSU bioinformatics](https://github.com/ossu/bioinformatics) | Last commit April 2024 |
| [bio.tools registry](https://bio.tools/) ([Ison et al. 2016](https://doi.org/10.1093/nar/gkv1116)) | Tool registry |
| [Genome coordinate cheat sheet](http://alternateallele.blogspot.com/2012/03/genome-coordinate-cheat-sheet.html) | Old but correct: 0-based versus 1-based coordinates |

Dozmorov's own topic repositories ([Bioinformatics_notes](https://github.com/mdozmorov/Bioinformatics_notes) and the RNA-seq, scRNA-seq, ChIP-seq, methylation, scATAC-seq, SNP, Hi-C and cancer notes it links to) remain the largest single link collection on these topics.

## 3. Running a bioinformatics core

Four short papers cover most of what is written on the subject:

- [Lewitter and Rebhan 2009](https://doi.org/10.1371/journal.pcbi.1000368): building the team.
- [Richter and Sexton 2009](https://doi.org/10.1371/journal.pcbi.1000369): managing sequencing data.
- [Lewitter et al. 2009](https://doi.org/10.1371/journal.pcbi.1000372): the case for centralised resources.
- [Dragon et al. 2020](https://doi.org/10.7171/jbt.20-3102-005): a survey of the challenges cores face.

In practice, a core that works has:

1. A project intake form that records the design, replicate numbers and batch layout **before** samples are sequenced.
2. Standard pipelines (usually nf-core) with locked versions, run the same way for every project.
3. A reporting template: MultiQC plus a methods paragraph generated from the pipeline's software versions.
4. Cost recovery and a clear policy on authorship versus service.

The [bioinfo-core.org](http://www.bioinfo-core.org) community wiki and the ABRF and ISCB core-facility groups are the peer networks.
