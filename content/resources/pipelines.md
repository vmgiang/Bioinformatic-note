---
title: "12. Pipelines and workflow managers"
linkTitle: "12. Pipelines"
weight: 12
math: true
---

Turning scripts into reproducible, resumable, scalable workflows.

## 1. Beginner

### 1.1 What a workflow manager does

A workflow manager turns a set of commands into a **directed acyclic graph** (DAG) of tasks. Each task declares its inputs, outputs and software environment (a container). The manager then

- runs independent tasks in parallel on a laptop, an HPC scheduler (Slurm, PBS) or a cloud batch service, with the same code;
- **resumes** after a failure, re-running only tasks whose inputs changed;
- records what ran, with which versions, for how long.

A bash script does none of these, which is why it breaks at the first cohort of more than a few samples.

### 1.2 Worked example: a minimal Nextflow pipeline

```groovy
params.reads = 'data/*_{1,2}.fastq.gz'

process FASTP {
    // container 'quay.io/biocontainers/fastp:<version>'
    input:
    tuple val(sample), path(reads)

    output:
    tuple val(sample), path("${sample}_trim_{1,2}.fastq.gz"), emit: reads

    script:
    """
    fastp -i ${reads[0]} -I ${reads[1]} \\
          -o ${sample}_trim_1.fastq.gz -O ${sample}_trim_2.fastq.gz
    """
}

workflow {
    reads_ch = channel.fromFilePairs(params.reads)
    FASTP(reads_ch)
}
```

`channel.fromFilePairs` emits one item per sample, `(sample, [R1, R2])`. Nextflow starts one FASTP task per item, as many at once as the executor allows. `nextflow run main.nf -resume` after a crash skips every task whose inputs and script are unchanged.

The same step in Snakemake is a rule matched on file names:

```python
rule fastp:
    input:  r1="data/{s}_1.fastq.gz", r2="data/{s}_2.fastq.gz"
    output: r1="trim/{s}_1.fastq.gz", r2="trim/{s}_2.fastq.gz"
    shell:  "fastp -i {input.r1} -I {input.r2} -o {output.r1} -O {output.r2}"
```

Nextflow pushes data through channels (dataflow); Snakemake works backwards from the files you ask for.

## 2. Intermediate: the systems

| System | Strengths | Status (December 2026) |
|---|---|---|
| Nextflow ([Di Tommaso et al. 2017](https://doi.org/10.1038/nbt.3820)) + nf-core ([Ewels et al. 2020](https://doi.org/10.1038/s41587-020-0439-x)) | Dataflow, portable executors, large curated pipeline collection, nf-test | Strict syntax parser on by default since Nextflow 26.04; nf-core/tools 4.x (from April 2026) lints for strict syntax and the template requires Nextflow ≥ 25.10.4 |
| Snakemake ([Mölder et al. 2021](https://doi.org/10.12688/f1000research.29032.2)) | Python, file-based rules, executor plugins | Version 9 |
| WDL (Cromwell, miniwdl) | Terra and AnVIL, GATK best-practice workflows, Dockstore | Active; used by HPRC and vg workflows |
| CWL ([Crusoe et al. 2022](https://doi.org/10.1145/3486897)) | Vendor-neutral standard | Active |
| Galaxy ([Galaxy Community 2024](https://doi.org/10.1093/nar/gkae410)) | Web interface, training material | Active |

**Seqera Platform** is the current name of what used to be Nextflow Tower (the old `tower.nf` address redirects to `cloud.seqera.io`). Wave builds containers on the fly and Fusion mounts object storage as a file system.

A comparison of the main managers: [Wratten et al. 2021](https://doi.org/10.1038/s41592-021-01254-9).

**Older options.** bcbio-nextgen pioneered validated community pipelines, but its last commit seen was in August 2024; prefer nf-core equivalents (sarek, rnaseq) for new projects.

## 3. Advanced

- **Testing.** nf-test snapshot tests on a small fixture, run in CI on every change; `nextflow lint` for strict syntax.
- **Reproducibility.** Pin containers by digest, version the reference files, validate parameters with nf-schema, and export provenance (RO-Crate). The software versions file that nf-core pipelines write belongs in the methods section.
- **Standards.** GA4GH ([Rehm et al. 2021](https://doi.org/10.1016/j.xgen.2021.100029)) defines the execution APIs (TES, WES), data access (DRS, htsget, refget) and variant and phenotype representations (VRS, Phenopackets) that let a workflow run where the data live.
- **Distributed engines.** Spark/Hail jobs do their own parallelism; wrap one as a single Nextflow process rather than reimplementing Spark inside Nextflow. Use Nextflow for the per-sample fan-out and Spark for the cohort-level step.

## 4. Future directions (2024–2026)

- **Static typing** in Nextflow: typed inputs, outputs and records, checked before a run starts (on the 26.x roadmap; requires the strict parser).
- Containers built per module by Seqera for nf-core.
- LLM-assisted pipeline writing. Treat generated workflow code as untrusted until it passes tests on real data.
