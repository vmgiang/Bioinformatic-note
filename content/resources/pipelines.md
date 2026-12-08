---
title: "12. Pipelines and workflow managers"
linkTitle: "12. Pipelines"
weight: 12
math: true
---

Turning scripts into reproducible, resumable, scalable workflows.

## 1. Beginner

### 1.1 What a workflow manager does

{{< figure src="images/guide/g12_dag.png" caption="**Fig. 12.1 | A per-sample workflow as a directed acyclic graph.** Each box is a task with declared inputs, outputs and a container. Trimming (FASTP), alignment and gVCF calling run in parallel for the three samples; joint genotyping waits for all of them, and MultiQC collects quality control from every step (dashed arrow). The same code runs on a laptop, an HPC scheduler (Slurm, PBS), a cloud batch service (AWS, Google or Azure Batch) or Kubernetes by changing only the profile, and -resume skips tasks whose inputs have not changed. Schematic." >}}

A workflow manager turns a set of commands into a **directed acyclic graph** (DAG) of tasks. Each task declares its inputs, outputs and software environment (a container). The manager then

- runs independent tasks in parallel on a laptop, an HPC scheduler (Slurm, PBS) or a cloud batch service, with the same code;
- **resumes** after a failure, re-running only tasks whose inputs changed;
- records what ran, with which versions, for how long.

A bash script does none of these, which is why it breaks at the first cohort of more than a few samples.

> **Worked example: why resume matters.** A 200-sample WGS run has 4 tasks per sample plus one joint step: 801 tasks. If each task fails independently with probability 0.5%, the chance that all 801 succeed is $0.995^{801} = 0.018$ — the run almost certainly fails somewhere. Without resume, a failure at hour 20 costs the whole 20 hours. With resume, it costs one task. Pipelines are built around failure being normal at scale, not exceptional.

> **Worked example: where the time goes.** Suppose per-sample work takes 4 CPU-hours and the joint step 20 CPU-hours, for 200 samples: 800 + 20 = 820 CPU-hours. With 100 concurrent tasks, the per-sample stage finishes in about 8 hours of wall time and the joint step adds 20 (it cannot be split by sample), so 28 hours total. Amdahl's law in practice: throwing more cores at the fan-out stops helping once the serial joint step dominates. That is the moment to look at a distributed engine (Hail, GLnexus, Spark) for the cohort step rather than more parallelism in the manager.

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

Nextflow pushes data through channels (dataflow); Snakemake works backwards from the files you ask for. The practical difference: Nextflow does not need to know the output file names in advance, which suits tools whose outputs depend on the data; Snakemake's file-pattern model is easier to reason about when every step has predictable names.

### 1.3 How resume actually works

Nextflow hashes each task's inputs, script text, container and relevant parameters, and stores the result in `work/<xx>/<hash…>`. On `-resume` a task whose hash is unchanged is restored from that directory instead of re-run. Two consequences people meet on day one:

- Changing a comment inside the script block changes the hash, so the task re-runs. Changing a file's timestamp usually does not (Nextflow hashes content metadata), but copying files between filesystems can.
- The `work/` directory grows quickly. Publish final outputs with `publishDir`, then clean `work/` with `nextflow clean -f -before <run-name>`.

## 2. Intermediate: the systems

| System | Strengths | Status (December 2026) |
|---|---|---|
| Nextflow ([Di Tommaso et al. 2017](https://doi.org/10.1038/nbt.3820)) + nf-core ([Ewels et al. 2020](https://doi.org/10.1038/s41587-020-0439-x)) | Dataflow, portable executors, large curated pipeline collection, nf-test | Strict syntax parser on by default since Nextflow 26.04; nf-core/tools 4.x (from April 2026) lints for strict syntax and the template requires Nextflow ≥ 25.10.4 |
| Snakemake ([Mölder et al. 2021](https://doi.org/10.12688/f1000research.29032.3)) | Python, file-based rules, executor plugins | Version 9 |
| WDL (Cromwell, miniwdl) | Terra and AnVIL, GATK best-practice workflows, Dockstore | Active; used by HPRC and vg workflows |
| CWL ([Crusoe et al. 2022](https://doi.org/10.1145/3486897)) | Vendor-neutral standard | Active |
| Galaxy ([Galaxy Community 2024](https://doi.org/10.1093/nar/gkae410)) | Web interface, training material | Active |

**Seqera Platform** is the current name of what used to be Nextflow Tower (the old `tower.nf` address redirects to `cloud.seqera.io`). Wave builds containers on the fly and Fusion mounts object storage as a file system.

A comparison of the main managers: [Wratten et al. 2021](https://doi.org/10.1038/s41592-021-01254-9).

**Older options.** bcbio-nextgen pioneered validated community pipelines, but its last commit seen was in August 2024; prefer nf-core equivalents (sarek, rnaseq) for new projects.

### 2.1 How nf-core is organised

{{< figure src="images/guide/g12_nfcore.png" caption="**Fig. 12.2 | Structure of an nf-core pipeline.** A pipeline (for example, nf-core/rnaseq, with main.nf, nextflow.config, nextflow_schema.json and conf/test.config) composes subworkflows, which compose modules. Each module wraps one tool with one container, a meta.yml and nf-test snapshot tests, and is shared across pipelines through nf-core/modules. Schematic." >}}

This structure is why installing a module (`nf-core modules install fastp`) gives a tested, containerised step rather than a snippet to adapt, and why a bug fixed in a module propagates to every pipeline that uses it.

**Running one in anger.** Three things decide whether a first nf-core run succeeds: a correct samplesheet (validated against `nextflow_schema.json` before anything executes), a profile that matches the machine (`-profile singularity,slurm` plus an institutional config from nf-core/configs), and resource limits that fit the queue. Always do a `-profile test,<container>` run first: it pulls the containers and exercises the whole graph on tiny files in a few minutes.

> **Worked example: resource retries.** nf-core processes are labelled (`process_low`, `process_medium`, `process_high`) and multiply their memory by the attempt number. A task labelled `process_medium` asking 36 GB that is killed by the scheduler retries at 72 GB, then 108 GB, before failing. This is why a cohort with one unusually large sample often completes without intervention — and why a silent "it worked eventually" can hide a sample that deserves a look.

**Pitfalls.** Running out of disk in `work/` halfway through a cohort; a Slurm queue whose time limit is shorter than the longest task (set `time` per label); mixing reference files from different builds between steps; `-resume` not resuming because the pipeline was run from a different directory or the work directory was on scratch that has been purged.

## 3. Advanced

- **Testing.** nf-test snapshot tests on a small fixture, run in CI on every change; `nextflow lint` for strict syntax. A snapshot test fixes the md5 of outputs, so an unintended change in a tool version shows up as a failing test rather than as a different result six months later.
- **Reproducibility.** Pin containers by digest, version the reference files, validate parameters with nf-schema, and export provenance (RO-Crate). The software versions file that nf-core pipelines write belongs in the methods section.
- **Standards.** GA4GH ([Rehm et al. 2021](https://doi.org/10.1016/j.xgen.2021.100029)) defines the execution APIs (TES, WES), data access (DRS, htsget, refget) and variant and phenotype representations (VRS, Phenopackets) that let a workflow run where the data live. This matters when data cannot be moved across borders: the workflow travels instead.
- **Distributed engines.** Spark/Hail jobs do their own parallelism; wrap one as a single Nextflow process rather than reimplementing Spark inside Nextflow. Use Nextflow for the per-sample fan-out and Spark for the cohort-level step — the division in the second worked example above.
- **Cost.** On cloud batch, spot or preemptible instances cut cost substantially but are reclaimed mid-task; combine them with retries on a non-spot queue (`errorStrategy` switching the queue on attempt 2), and keep intermediate data in the same region as the compute to avoid egress charges.

## 4. Future directions (2024–2026)

- **Static typing** in Nextflow: typed inputs, outputs and records, checked before a run starts (on the 26.x roadmap; requires the strict parser).
- Containers built per module by Seqera for nf-core.
- LLM-assisted pipeline writing. Treat generated workflow code as untrusted until it passes tests on real data.

## 5. Exercises

<details>
<summary>1. A pipeline has 500 tasks, each failing independently with probability 1%. What is the chance of a clean run, and what does that imply?</summary>

$0.99^{500} = 0.0066$. Essentially every run hits at least one failure, so retry policies and `-resume` are requirements, not conveniences.
</details>

<details>
<summary>2. Per-sample work is 2 CPU-hours for 400 samples; the cohort step is 40 CPU-hours and cannot be parallelised by sample. With 200 concurrent tasks, what is the wall time, and where would you optimise?</summary>

Fan-out: 800 CPU-hours / 200 = 4 hours; plus 40 hours serial = 44 hours. Optimising the per-sample step is nearly pointless; the cohort step needs a distributed engine or splitting by genomic interval.
</details>

<details>
<summary>3. You change a tool's container version. Which tasks does `-resume` re-run?</summary>

Every task using that container, and everything downstream of them, because the container is part of the task hash and downstream inputs change.
</details>

<details>
<summary>4. Why is a `-profile test` run worth the few minutes it takes?</summary>

It exercises the whole graph and pulls every container on tiny inputs, so configuration errors (profiles, permissions, missing images, schema problems) surface in minutes instead of after hours of real data.
</details>
