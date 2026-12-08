---
title: "Pipelines and workflow managers"
weight: 2
---

## Nextflow ecosystem

- [Nextflow](https://www.nextflow.io/) is the workflow language and runtime. Its blog hosts a [learning guide](https://www.nextflow.io/blog/2020/learning-nextflow-in-2020.html), which is dated but still a fair starting point.
- [nf-core](https://nf-co.re/) is the community collection of curated pipelines ([Ewels et al., Nature Biotechnology 2020](https://doi.org/10.1038/s41587-020-0439-x); preprint [bioRxiv 2019](https://doi.org/10.1101/610741)). Pipelines ship with containers (Docker, Singularity, Conda) and a common parameter schema. The older note linked nf-core to the Nextflow home page; use nf-co.re.
- **Seqera Platform** is the current name for what was called Nextflow Tower. The old address `tower.nf` now redirects to `cloud.seqera.io`.

## Other managers

- [bcbio-nextgen](https://github.com/chapmanb/bcbio-nextgen): validated variant-calling and RNA-seq pipelines. The last commit I found is from August 2024, so check activity before adopting it for a new project.
- [Appyters](https://appyters.maayanlab.cloud) ([Clarke et al., Patterns 2021](https://doi.org/10.1016/j.patter.2021.100213)): turns Jupyter notebooks into parameterised web apps. The catalogue is live.
- [IHEC tools page](http://ihec-epigenomes.org/research/tools/): the page loads but no longer lists named tools, so it is not useful as a directory.

## Choosing, in practice

- Population-scale cohort work (GWAS, relatedness, imputation) usually needs scatter-gather over many files; pick a manager that supports your scheduler (Slurm, cloud batch) and resumes after failure.
- For distributed variant-level analysis, Spark-based frameworks avoid file-per-chunk bookkeeping at the cost of a heavier runtime. See [Spark4VCF](../about/) among the publications listed on my About page.
- Reproducibility is mostly engineering: pinned container digests, versioned references, and tests on a small fixture. [Pérez-Rodríguez et al., Frontiers in Bioinformatics 2026](https://doi.org/10.3389/fbinf.2026.1824590) is a recent discussion of software engineering for pipelines.
