---
title: "1. Beginner"
linkTitle: "Beginner"
weight: 1
math: true
---

## 1.1 What a workflow manager does

{{< figure src="images/guide/g12_dag.png" caption="**Fig. 12.1 | A per-sample workflow as a directed acyclic graph.** Each box is a task with declared inputs, outputs and a container. Trimming (FASTP), alignment and gVCF calling run in parallel for the three samples; joint genotyping waits for all of them, and MultiQC collects quality control from every step (dashed arrow). The same code runs on a laptop, an HPC scheduler (Slurm, PBS), a cloud batch service (AWS, Google or Azure Batch) or Kubernetes by changing only the profile, and -resume skips tasks whose inputs have not changed. Schematic." >}}

A workflow manager turns a set of commands into a **directed acyclic graph** (DAG) of tasks. Each task declares its inputs, outputs and software environment (a container). The manager then

- runs independent tasks in parallel on a laptop, an HPC scheduler (Slurm, PBS) or a cloud batch service, with the same code;
- **resumes** after a failure, re-running only tasks whose inputs changed;
- records what ran, with which versions, for how long.

A bash script does none of these, which is why it breaks at the first cohort of more than a few samples.

> **Worked example: why resume matters.** A 200-sample WGS run has 4 tasks per sample plus one joint step: 801 tasks. If each task fails independently with probability 0.5%, the chance that all 801 succeed is $0.995^{801} = 0.018$ — the run almost certainly fails somewhere. Without resume, a failure at hour 20 costs the whole 20 hours. With resume, it costs one task. Pipelines are built around failure being normal at scale, not exceptional.

> **Worked example: where the time goes.** Suppose per-sample work takes 4 CPU-hours and the joint step 20 CPU-hours, for 200 samples: 800 + 20 = 820 CPU-hours. With 100 concurrent tasks, the per-sample stage finishes in about 8 hours of wall time and the joint step adds 20 (it cannot be split by sample), so 28 hours total. Amdahl's law in practice: throwing more cores at the fan-out stops helping once the serial joint step dominates. That is the moment to look at a distributed engine (Hail, GLnexus, Spark) for the cohort step rather than more parallelism in the manager.

## 1.2 Worked example: a minimal Nextflow pipeline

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

## 1.3 How resume actually works

Nextflow hashes each task's inputs, script text, container and relevant parameters, and stores the result in `work/<xx>/<hash…>`. On `-resume` a task whose hash is unchanged is restored from that directory instead of re-run. Two consequences people meet on day one:

- Changing a comment inside the script block changes the hash, so the task re-runs. Changing a file's timestamp usually does not (Nextflow hashes content metadata), but copying files between filesystems can.
- The `work/` directory grows quickly. Publish final outputs with `publishDir`, then clean `work/` with `nextflow clean -f -before <run-name>`.

## 1.4 Public test datasets for workflow practice

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| Human paired-end test reads (nf-core test-datasets, `modules` branch) | `genomics/homo_sapiens/illumina/fastq/test_{1,2}.fastq.gz` | Small Illumina read pair used by nf-core modules and the sarek test profile | 16.0 MB and 16.7 MB (checked from the HTTP headers) | The toy workflow below; the sarek test profile |
| Yeast RNA-seq test subset (nf-core test-datasets, `rnaseq` branch) | GEO [GSE110004](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE110004), runs SRR6357070 to SRR6357076 | Saccharomyces cerevisiae total RNA-seq (wild type and RAP1-depleted); the test files are down-sampled copies of the runs, for example 2.2 MB for `SRR6357070_1` against 2.5 GB in the archive | A few MB per file | The nf-core/rnaseq `test` profile; samplesheet practice |
| nf-core/test-datasets | [github.com/nf-core/test-datasets](https://github.com/nf-core/test-datasets) | Tiny inputs for every nf-core pipeline and module, organised by branch | Per file, KB to MB | nf-test fixtures; checking a new pipeline against the nf-core layout |
| 1000 Genomes high-coverage phased panel, chromosome 22 | [FTP directory](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/) | Phased SNV, indel and SV calls for 3,202 samples (header checked: 3,202 sample columns) | 446 MB for chr22 | The scatter-by-chromosome exercise in [chapter 13](../../learning/1-curriculum/#14-a-worked-mini-project-for-each-stage) |
