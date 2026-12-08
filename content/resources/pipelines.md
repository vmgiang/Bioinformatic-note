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

### 1.4 Public test datasets for workflow practice

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| Human paired-end test reads (nf-core test-datasets, `modules` branch) | `genomics/homo_sapiens/illumina/fastq/test_{1,2}.fastq.gz` | Small Illumina read pair used by nf-core modules and the sarek test profile | 16.0 MB and 16.7 MB (checked from the HTTP headers) | The toy workflow below; the sarek test profile |
| Yeast RNA-seq test subset (nf-core test-datasets, `rnaseq` branch) | GEO [GSE110004](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE110004), runs SRR6357070 to SRR6357076 | Saccharomyces cerevisiae total RNA-seq (wild type and RAP1-depleted); the test files are down-sampled copies of the runs, for example 2.2 MB for `SRR6357070_1` against 2.5 GB in the archive | A few MB per file | The nf-core/rnaseq `test` profile; samplesheet practice |
| nf-core/test-datasets | [github.com/nf-core/test-datasets](https://github.com/nf-core/test-datasets) | Tiny inputs for every nf-core pipeline and module, organised by branch | Per file, KB to MB | nf-test fixtures; checking a new pipeline against the nf-core layout |
| 1000 Genomes high-coverage phased panel, chromosome 22 | [FTP directory](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/) | Phased SNV, indel and SV calls for 3,202 samples (header checked: 3,202 sample columns) | 446 MB for chr22 | The scatter-by-chromosome exercise in [chapter 13](../learning/#14-a-worked-mini-project-for-each-stage) |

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

### 2.2 Migrating to Nextflow 26.04: strict syntax

Nextflow 26.04 was [released on 29 April 2026](https://docs.seqera.io/nextflow/migrations/26-04). The main change for existing pipelines is that the **strict syntax parser is on by default**: the checks that `nextflow lint` used to do are now applied by `nextflow run`. The old parser can be re-enabled with `export NXF_SYNTAX_PARSER=v1`, but the Nextflow documentation says the legacy parser will eventually be removed, and new language features (records, static typing) work only with the strict parser. nf-core followed: [nf-core/tools 4.0.0](https://nf-co.re/blog/2026/tools-4_0_0) makes the pipeline template strict-syntax compliant and raises the minimum Nextflow version to 25.10.4.

What the strict parser rejects is "arbitrary Groovy": the parser accepts only a defined subset. The documented patterns that matter most in practice:

| Removed or changed | Replace with |
|---|---|
| `import` declarations | Fully qualified class name at the point of use |
| Class declarations | Standalone functions; custom types in `lib/` |
| Top-level statements mixed with `process`/`workflow` blocks | Put statements inside the entry `workflow { }` |
| Assignments inside expressions, `x++` in an argument | Separate statement, `x += 1` |
| `for` and `while` loops | Higher-order functions (`each`, `collect`, `findAll`) |
| `switch` statements | `if` / `else if` chains |

**Before and after.** A typical pre-26.04 fragment, and its strict-syntax equivalent:

```groovy
// Before: legacy parser accepted this
import groovy.json.JsonSlurper

def modules = ['tin', 'read_distribution']
for (m in modules) {                 // loop
    if (params.skip.contains(m)) modules.remove(m)
}
switch (params.aligner) {            // switch
    case 'bwa':  tool = 'bwa-mem2'; break
    default:     tool = 'minimap2'
}
def meta = new JsonSlurper().parseText(file(params.meta).text)
```

```groovy
// After: strict syntax
workflow {
    def modules = ['tin', 'read_distribution']
    modules.each { m ->
        if (params.skip.contains(m)) modules.remove(m)
    }
    def tool = params.aligner == 'bwa' ? 'bwa-mem2' : 'minimap2'
    def meta = new groovy.json.JsonSlurper().parseText(file(params.meta).text)
}
```

Run `nextflow lint .` before upgrading: it lists every offending line with a message, and the VS Code Nextflow extension shows the same errors as you type.

**Command-line parameters are now strings.** With the legacy parser, `--n_threads 8` became an integer and `--skip_qc false` a boolean. Under the strict parser every `--param` given on the command line arrives as a **string**, which is why pipelines that validate types with nf-schema started failing after upgrade with messages of the form "Value is [string] but should be [boolean]" (see the nf-core post [Why parameters are strings all of a sudden](https://nf-co.re/blog/2026/parameter-types)). The documented fixes, in order of preference: (1) put parameters in a JSON or YAML file and use `-params-file params.yml`, which keeps types; (2) for pipeline developers, declare a typed `params { }` block; (3) nf-schema 2.7.2 or later coerces types during validation, but it does not write the coerced values back into `params`, so arithmetic on `params.my_int` can still see a string.

**Records and static typing (preview).** 26.04 adds *records*, named-field alternatives to tuples, and typed processes and workflows behind the `nextflow.enable.types` feature flag:

```groovy
// tuple: position matters, a swap of fastq_1/fastq_2 is silent
input: tuple val(id), path(fastq_1), path(fastq_2)

// record: fields are named and checked before the run starts
record Sample {
    id: String
    fastq_1: Path
    fastq_2: Path?
}
```

Treat this as a preview feature: the first preview's syntax already changed between 25.10 and 26.04 (for example `nextflow.preview.types` became `nextflow.enable.types`), so pin the Nextflow version in CI while you experiment. Also note one cache-breaking change in 26.04: maps are now hashed by keys and values, so any process with a map input re-runs on the first `-resume` after upgrading.

**Migration checklist.** (1) Pin the current version and get the test suite green; (2) `nextflow lint .` and fix errors by category from the table above; (3) switch CI to a params file instead of CLI parameters; (4) run `-profile test` on both 25.10.x and 26.04; (5) expect one full re-run of map-input tasks; (6) only then try typed workflows.

### 2.3 Workflow design patterns

Most pipelines are combinations of a small number of patterns. Naming them helps when deciding where a step belongs.

| Pattern | Use when | Example |
|---|---|---|
| Fan-out per sample | Samples are independent | FASTP, alignment, per-sample gVCF |
| Scatter-gather by interval | One sample is too slow as a single job, or memory scales with genome size | HaplotypeCaller by 50 genomic intervals, then merge |
| Fan-in / cohort step | A result needs all samples at once | Joint genotyping, GRM construction, MultiQC |
| Conditional branch | The step depends on data type or a flag | Short-read versus long-read aligner chosen from the samplesheet |
| Checkpoint and publish | A product is reused by other projects | Publish the CRAM and gVCF, not the BAM intermediates |
| Wrap an engine | The step has its own parallelism | One process that launches a Spark or Hail job |
| Pin and snapshot | Results must be reproducible years later | Container digest, checksummed reference, nf-test snapshot |
| Fail-fast validation | Bad input is cheaper to reject early | nf-schema samplesheet validation before any task runs |

### 2.4 Try it on real data

The aim is a workflow that runs end to end on a laptop in minutes: first an nf-core pipeline on its own public test profile, then a two-process toy workflow written in the strict syntax, then the same toy in Snakemake and in WDL for comparison. Assumed machine: 4 cores, 16 GB, Docker (or conda) installed, Nextflow 26.04.0, Java 17 or later. Nothing in this subsection was executed in the environment used to write it (no container runtime was available), except where stated; the Snakemake and WDL files were checked with `snakemake -n` and `miniwdl check`.

**Step 1: install Nextflow and run an nf-core pipeline on its test profile.**

```bash
export NXF_VER=26.04.0                       # pin the launcher version
curl -s https://get.nextflow.io | bash       # writes ./nextflow
./nextflow run nf-core/rnaseq -r 3.28.0 -profile test,docker --outdir results_rnaseq
./nextflow run nf-core/sarek  -r 3.12.0 -profile test,docker --outdir results_sarek
```

The `test` profile of each pipeline carries its own input and reference URLs, so no other parameter is needed (profile order matters: `test` first, then the container profile). Both versions list `nextflowVersion = '!>=25.10.4'` in their `nextflow.config`, so they run under 26.04. Expected: the run ends with a success message in a few minutes plus the container pulls; `results_rnaseq/multiqc/` holds a MultiQC report and `results_rnaseq/pipeline_info/` the software-versions file.

A samplesheet for nf-core/rnaseq has the columns `sample,fastq_1,fastq_2,strandedness`; rows with the same `sample` are merged as technical replicates, and a single-end sample leaves `fastq_2` empty. These rows are copied from the pipeline's own test samplesheet:

```text
sample,fastq_1,fastq_2,strandedness
WT_REP1,https://raw.githubusercontent.com/nf-core/test-datasets/rnaseq/testdata/GSE110004/SRR6357070_1.fastq.gz,https://raw.githubusercontent.com/nf-core/test-datasets/rnaseq/testdata/GSE110004/SRR6357070_2.fastq.gz,auto
WT_REP1,https://raw.githubusercontent.com/nf-core/test-datasets/rnaseq/testdata/GSE110004/SRR6357071_1.fastq.gz,https://raw.githubusercontent.com/nf-core/test-datasets/rnaseq/testdata/GSE110004/SRR6357071_2.fastq.gz,auto
RAP1_UNINDUCED_REP1,https://raw.githubusercontent.com/nf-core/test-datasets/rnaseq/testdata/GSE110004/SRR6357073_1.fastq.gz,,reverse
```

For a run on your own data replace the profile by `-profile docker` (or an institutional profile) and add `--input samplesheet.csv --genome <key>` or explicit `--fasta` and `--gtf`.

**Step 2: the toy workflow (strict syntax).** Download the input, then create three files. The workflow trims one read pair with fastp and builds a MultiQC report, so it has a fan-out (FASTP) and a fan-in (MULTIQC) step, as in Fig. 12.1.

```bash
mkdir -p toy/tests/data && cd toy
B=https://raw.githubusercontent.com/nf-core/test-datasets/modules/data/genomics/homo_sapiens/illumina/fastq
curl -L -o tests/data/test_1.fastq.gz $B/test_1.fastq.gz
curl -L -o tests/data/test_2.fastq.gz $B/test_2.fastq.gz
```

`modules.nf` (container tags checked on quay.io; conda versions are the matching Bioconda releases):

```groovy
process FASTP {
    tag "${sample}"
    container 'quay.io/biocontainers/fastp:0.23.4--h5f740d0_0'
    conda 'bioconda::fastp=0.23.4'

    input:
    tuple val(sample), path(reads)

    output:
    tuple val(sample), path("${sample}_trim_{1,2}.fastq.gz"), emit: reads
    path "${sample}.fastp.json", emit: json

    script:
    """
    fastp -i ${reads[0]} -I ${reads[1]} \\
          -o ${sample}_trim_1.fastq.gz -O ${sample}_trim_2.fastq.gz \\
          --json ${sample}.fastp.json --html ${sample}.fastp.html \\
          --thread ${task.cpus}
    """
}

process MULTIQC {
    container 'quay.io/biocontainers/multiqc:1.35--pyhdfd78af_2'
    conda 'bioconda::multiqc=1.35'

    input:
    path reports

    output:
    path 'multiqc_report.html', emit: report

    script:
    """
    multiqc .
    """
}
```

`main.nf` uses the `params` block, an `include`, and the workflow `publish:` section with an `output` block instead of `publishDir`:

```groovy
include { FASTP; MULTIQC } from './modules.nf'

params {
    reads: String = 'data/*_{1,2}.fastq.gz'
}

workflow {
    main:
    reads_ch = channel.fromFilePairs(params.reads, checkIfExists: true)
    FASTP(reads_ch)
    MULTIQC(FASTP.out.json.collect())

    publish:
    trimmed    = FASTP.out.reads
    fastp_json = FASTP.out.json
    report     = MULTIQC.out.report
}

output {
    trimmed {
        path 'trimmed'
        mode 'copy'
    }
    fastp_json {
        path 'fastp'
        mode 'copy'
    }
    report {
        path '.'
        mode 'copy'
    }
}
```

`nextflow.config` with the two container profiles and a `test` profile that points at the downloaded files:

```groovy
manifest {
    name            = 'toy-fastp'
    version         = '0.1.0'
    nextflowVersion = '!>=26.04.0'
}

outputDir = 'results'

process {
    cpus          = 2
    memory        = 4.GB
    maxRetries    = 2
    errorStrategy = { task.exitStatus in ((130..145) + 104) ? 'retry' : 'finish' }
}

profiles {
    docker {
        docker.enabled = true
    }
    conda {
        conda.enabled  = true
        conda.channels = ['conda-forge', 'bioconda']
    }
    test {
        params {
            reads = "${projectDir}/tests/data/*_{1,2}.fastq.gz"
        }
    }
}
```

Run and check:

```bash
nextflow lint .                                   # strict-syntax check, no execution
nextflow run main.nf -profile test,docker         # or: -profile test,conda
nextflow run main.nf -profile test,docker -resume # every task should be cached
zcat tests/data/test_1.fastq.gz | awk 'END{print 2*NR/4}'   # expected read count
python3 -c "import json; print(json.load(open('results/fastp/test.fastp.json'))['summary']['before_filtering']['total_reads'])"
```

Sanity checks: `results/multiqc_report.html` exists; the `before_filtering` `total_reads` in the fastp JSON equals twice the number of records in `test_1.fastq.gz` (both mates are counted), which is the number the `awk` line prints; the `-resume` run reports both tasks as cached. If `nextflow lint` or the run complains about a construct in the files above, the Nextflow 26.04 migration page is the authority: the code here follows the documented strict syntax but was not run. The `params` block with a typed declaration and the `output` block with a `mode` directive are the two constructs to check first.

**Step 3: the same toy in Snakemake** (9.x; the dry run, `snakemake -n -c2`, was executed with empty placeholder inputs and plans 2 fastp jobs and 1 MultiQC job for two samples). Put the YAML files in `envs/`; they need only `channels: [conda-forge, bioconda]` and `dependencies: [fastp=0.23.4]` or `[multiqc=1.35]`.

```python
SAMPLES = glob_wildcards("data/{sample}_1.fastq.gz").sample

rule all:
    input: "results/multiqc_report.html"

rule fastp:
    input:
        r1="data/{sample}_1.fastq.gz",
        r2="data/{sample}_2.fastq.gz",
    output:
        r1="results/trimmed/{sample}_trim_1.fastq.gz",
        r2="results/trimmed/{sample}_trim_2.fastq.gz",
        json="results/fastp/{sample}.fastp.json",
        html="results/fastp/{sample}.fastp.html",
    threads: 2
    conda: "envs/fastp.yaml"
    container: "docker://quay.io/biocontainers/fastp:0.23.4--h5f740d0_0"
    shell:
        "fastp -i {input.r1} -I {input.r2} -o {output.r1} -O {output.r2} "
        "--json {output.json} --html {output.html} --thread {threads}"

rule multiqc:
    input: expand("results/fastp/{sample}.fastp.json", sample=SAMPLES)
    output: "results/multiqc_report.html"
    conda: "envs/multiqc.yaml"
    container: "docker://quay.io/biocontainers/multiqc:1.35--pyhdfd78af_2"
    shell: "multiqc --force -o results results/fastp"
```

```bash
mkdir -p data
cp tests/data/test_1.fastq.gz data/test_1.fastq.gz   # Snakemake reads data/{sample}_1 and _2
cp tests/data/test_2.fastq.gz data/test_2.fastq.gz
snakemake -c4 --use-conda          # or: --use-apptainer, using the container: lines
```

Differences worth noticing: the Snakefile names every output file, so the DAG is known before anything runs; the Nextflow version needs no file names but cannot be drawn until the channels are populated. The `multiqc` rule here reads a directory, which Nextflow stages explicitly with `.collect()`.

**Step 4: one task in WDL 1.1** for comparison (checked with `miniwdl check`; run it with `miniwdl run fastp.wdl sample=test r1=tests/data/test_1.fastq.gz r2=tests/data/test_2.fastq.gz`, not executed here). WDL declares types on every input and output and names the container in `runtime`; scheduling, caching and retries belong to the engine (Cromwell, miniwdl) rather than to the file.

```text
version 1.1

task fastp {
  input {
    String sample
    File   r1
    File   r2
    Int    threads = 2
  }

  command <<<
    fastp -i ~{r1} -I ~{r2} \
          -o ~{sample}_trim_1.fastq.gz -O ~{sample}_trim_2.fastq.gz \
          --json ~{sample}.fastp.json --html ~{sample}.fastp.html \
          --thread ~{threads}
  >>>

  output {
    File trim_1 = "~{sample}_trim_1.fastq.gz"
    File trim_2 = "~{sample}_trim_2.fastq.gz"
    File json   = "~{sample}.fastp.json"
  }

  runtime {
    docker: "quay.io/biocontainers/fastp:0.23.4--h5f740d0_0"
    cpu: threads
    memory: "4 GB"
  }
}

workflow fastp_wf {
  input {
    String sample
    File   r1
    File   r2
  }
  call fastp { input: sample = sample, r1 = r1, r2 = r2 }
  output {
    File json = fastp.json
  }
}
```


## 3. Advanced

- **Testing.** nf-test snapshot tests on a small fixture, run in CI on every change; `nextflow lint` for strict syntax. A snapshot test fixes the md5 of outputs, so an unintended change in a tool version shows up as a failing test rather than as a different result six months later.
- **Reproducibility.** Pin containers by digest, version the reference files, validate parameters with nf-schema, and export provenance (RO-Crate). The software versions file that nf-core pipelines write belongs in the methods section.
- **Standards.** GA4GH ([Rehm et al. 2021](https://doi.org/10.1016/j.xgen.2021.100029)) defines the execution APIs (TES, WES), data access (DRS, htsget, refget) and variant and phenotype representations (VRS, Phenopackets) that let a workflow run where the data live. This matters when data cannot be moved across borders: the workflow travels instead.
- **Distributed engines.** Spark/Hail jobs do their own parallelism; wrap one as a single Nextflow process rather than reimplementing Spark inside Nextflow. Use Nextflow for the per-sample fan-out and Spark for the cohort-level step — the division in the second worked example above.
- **Cost.** On cloud batch, spot or preemptible instances cut cost substantially but are reclaimed mid-task; combine them with retries on a non-spot queue (`errorStrategy` switching the queue on attempt 2), and keep intermediate data in the same region as the compute to avoid egress charges.

### 3.1 Provenance and reproducibility in practice

Reproducibility has four layers, and a pipeline is only as reproducible as the weakest one:

1. **Code**: a Git tag or commit; for a shared pipeline, `nextflow run org/pipeline -r <tag>`, not `-r main`.
2. **Software**: a container referenced by an immutable **digest** (`image@sha256:…`), because a tag such as `:1.2` can be re-pushed. nf-core records the exact container of every process in the software-versions file.
3. **Reference and resource data**: genome FASTA, annotation, known-sites VCFs. Record a checksum (md5 or sha256) of each file, or use a manager that does. Refgenie ([Stolarczyk et al. 2020](https://doi.org/10.1093/gigascience/giz149)) manages reference assets with names, versions and checksums; the GA4GH refget standard identifies a sequence by a digest of its bases, so two files that differ by one contig name or one masked region are detected rather than silently mixed.
4. **Parameters and environment**: the full resolved configuration (`nextflow config`) and the samplesheet, saved with the run.

**Provenance packaging.** An RO-Crate ([Soiland-Reyes et al. 2022](https://doi.org/10.3233/ds-210053)) is a directory with a `ro-crate-metadata.json` file that describes what was run, on which inputs, producing which outputs, in machine-readable form. nf-core pipelines now ship an RO-Crate metadata file in the template (it appears in the 4.0.0 merge-conflict guidance). Registering a workflow in WorkflowHub ([Gustafsson et al. 2025](https://doi.org/10.1038/s41597-025-04786-3)) gives it a DOI and a citable, FAIR record.

**Testing in CI.** nf-test ([Forer et al. 2025](https://doi.org/10.1093/gigascience/giaf130)) runs a pipeline or module on a fixture and asserts on outputs: file existence, a snapshot of checksums, or content assertions. For genomic outputs prefer assertions on *content* (variant count within a range, a known truth variant present) over whole-file md5 where tools embed timestamps or command lines in headers. Run the suite on every pull request, and run it once on a schedule so that an upstream change in a base image shows up as a failing job rather than as a changed result.

**Worked code: an nf-test snapshot test for one process.** Install nf-test 0.9.x (`conda install -c bioconda nf-test`), run `nf-test init` once in the project root, and save the following as `tests/modules.nf.test`. The first run writes a `.snap` file next to it; commit that file, and later runs compare against it. The JSON assertion checks content rather than a checksum, because fastp embeds its command line in the report. Not executed here.

```groovy
nextflow_process {

    name "Test FASTP"
    script "modules.nf"
    process "FASTP"

    test("paired-end test reads are trimmed") {

        when {
            process {
                """
                input[0] = tuple('test', [
                    file("${projectDir}/tests/data/test_1.fastq.gz"),
                    file("${projectDir}/tests/data/test_2.fastq.gz")
                ])
                """
            }
        }

        then {
            assert process.success
            assert snapshot(process.out.reads).match()
            assert path(process.out.json[0]).json.summary.before_filtering.total_reads > 0
        }
    }
}
```

```bash
nf-test test tests/modules.nf.test --profile docker
```

**Worked code: pin the container by digest.** The tag in `modules.nf` can be re-pushed; the digest cannot. The digest below is the manifest digest quay.io reports for the tag used in the toy workflow (queried through the quay.io API).

```groovy
process FASTP {
    container 'quay.io/biocontainers/fastp@sha256:b635334b6bb25eba14d0b8c240a45a51234984247d79715f8cd0b7959df850c2'
    // ... inputs, outputs and script unchanged
}
```

**Pitfall.** A container pinned by digest and a reference pinned by checksum still give different results if a tool's output depends on thread count (some aligners and variant callers are not deterministic across `--threads`). Fix the thread count in the test profile and say so in the methods.

### 3.2 Scaling patterns: scatter-gather, Spark and cost

> **Worked example: scatter-gather by genomic interval.** One 30× WGS sample takes 24 CPU-hours for variant calling as a single job. Split the genome into 50 intervals of similar size. Each shard does $24/50 = 0.48$ h of work plus 0.1 h of fixed overhead (container start, reading the reference index, loading known sites), so a shard takes $0.48 + 0.1 = 0.58$ h and the 50 shards together use $50 \times 0.58 = 29$ CPU-hours, an increase of $(29-24)/24 = 21\%$. Gathering the 50 partial gVCFs adds 0.2 h. If all shards run at once, wall time is $0.58 + 0.2 = 0.78$ h, a speed-up of $24/0.78 = 30.8\times$ for one sample. Now the cohort: 200 samples cost $200 \times 29 = 5{,}800$ CPU-hours. With 400 concurrent slots that is $5800/400 = 14.5$ h; the unsplit version (4,800 CPU-hours, one 24 h job per sample, all 200 running at once) takes 24 h. Scattering therefore cuts latency but costs 21% more CPU; it pays when slots are limited or one sample must finish quickly, not when you only care about throughput on an idle cluster. The overhead term sets the optimum: with 200 intervals the shard is $0.12 + 0.1 = 0.22$ h but total CPU rises to 44 h per sample, so more shards past a point only add cost.

**Choosing the interval scheme.** Equal-length intervals give unequal work (centromeres and satellites are cheap, segmental duplications are costly); balance by non-N bases or by a previous run's per-interval times. Cut intervals at gaps rather than within genes, and for joint calling keep the *same* interval list for every sample.

**Worked code: scatter-gather by interval in Nextflow.** `intervals.txt` holds one interval per line (50 lines for the worked example). `combine` pairs every input with every interval, so one sample yields 50 tasks; `collect` is the gather step. The process names `CALL_SHARD` and `MERGE_GVCF` are placeholders for a caller and a merger; the channel logic is the point. Not executed here.

```groovy
workflow {
    main:
    bam_ch       = channel.fromPath(params.bams).map { bam -> tuple(bam.baseName, bam) }
    intervals_ch = channel.fromPath(params.intervals).splitText().map { line -> line.trim() }

    shards = CALL_SHARD(bam_ch.combine(intervals_ch))   // (sample, bam, interval)
    MERGE_GVCF(shards.groupTuple())                     // one merge per sample
}
```

Use `groupTuple` rather than a bare `collect` when there is more than one sample: `collect` would gather the shards of all samples into one list, whereas `groupTuple` groups them by the sample key, so `CALL_SHARD` must take `tuple val(sample), path(bam), val(interval)` and emit `tuple val(sample), path(gvcf)`.

**Spark, Hail and GLOW for cohort steps.** When the cohort step is serial or needs all genotypes in memory, hand it to an engine that distributes by variant rather than by sample: Hail for MatrixTable-style GWAS and QC, Spark-based tools for variant-level queries, and the GLOW toolkit for Spark-native regression. Wrap the job as one Nextflow process (as in the Advanced section above) and let it write a Parquet, Zarr or Hail table that later steps read. The practical test for switching: if your serial step takes more than the rest of the pipeline combined (the 20 h joint step in the first example), it is the place to move.

> **Worked example: cost on cloud.** Assume, for illustration only, USD 0.04 per vCPU-hour on demand and USD 0.015 on spot. The 5,800 CPU-hour cohort costs $5800 \times 0.04 = 232$ USD on demand and $5800 \times 0.015 = 87$ USD on spot. If 15% of shards are reclaimed and each loses on average half a shard of work, the expected extra work is $0.15 \times 0.5 = 7.5\%$, so the spot cost becomes $87 \times 1.075 = 93.5$ USD. Spot remains about 60% cheaper provided shards are short, which is another argument for scattering: a reclaimed 0.58 h shard wastes minutes, a reclaimed 24 h job wastes a day. Storage and egress usually exceed this compute figure for long-lived cohorts; delete intermediates and keep data and compute in one region.


## 4. Future directions (2024–2026)

- **Static typing** in Nextflow: typed inputs, outputs and records, checked before a run starts (on the 26.x roadmap; requires the strict parser).
- Containers built per module by Seqera for nf-core.
- LLM-assisted pipeline writing. Treat generated workflow code as untrusted until it passes tests on real data.

### 4.1 Research directions

- **Typed, self-checking pipelines.** Records and typed workflows (preview in 26.04) move interface errors from run time to start-up. The open question is how quickly the nf-core module library converts: nf-core has announced work on types and records for modules.
- **Native modules from a registry.** 26.04 adds `nextflow module install/run` against a Nextflow registry that mirrors nf-core modules, which makes a single step a runnable unit.
- **Benchmarking as a first-class pipeline output.** Truth-set comparisons (GIAB and HG002-style benchmarks, hap.py or vcfdist) run inside CI, so that a tool update is accepted only if the benchmark does not regress. nf-core has started a benchmarking special interest group.
- **Federated execution.** Moving the workflow to the data through GA4GH WES/TES, for cohorts that cannot leave a country or a trusted research environment.
- **Provenance by default.** RO-Crate emission from every run, with WorkflowHub registration at release.

### 4.2 Applications

- **Clinical genomics.** Locked pipeline versions, signed containers and nf-test regression suites are the evidence a laboratory needs for validated clinical workflows; the unit of validation is the pipeline tag plus the container digests.
- **Population cohorts.** Cohort-scale WGS (chapter on genetic variation) is run as per-sample scatter-gather plus a distributed cohort step. Regional cohorts such as VN1K follow the same design at smaller scale; the engineering lessons (resume, interval scatter, pinned references) transfer unchanged.
- **Core facilities.** One reviewed pipeline version per project type, a params file kept with each delivery, and a scheduled CI run to catch upstream drift ([chapter 13](../learning/#3-running-a-bioinformatics-core)).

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

<details>
<summary>5. A pipeline fails after upgrading to Nextflow 26.04 with "Value is [string] but should be [boolean]" for `--skip_qc false`. Why, and what is the most robust fix?</summary>

Under the strict syntax parser every parameter given on the command line is a string; the legacy parser inferred the type. The most robust fix is to supply parameters in a YAML or JSON file with `-params-file`, which preserves booleans and numbers. Upgrading nf-schema to 2.7.2 or later also coerces types during validation, but it does not write the coerced value back into `params`.
</details>

<details>
<summary>6. Variant calling takes 18 CPU-hours per sample unsplit. You scatter it into 36 shards with 0.15 h of fixed overhead each and 0.25 h of gathering. Compute the per-sample wall time with all shards in parallel, the total CPU-hours and the speed-up.</summary>

Work per shard: $18/36 = 0.5$ h; shard time $0.5 + 0.15 = 0.65$ h. Wall time $= 0.65 + 0.25 = 0.90$ h. Total CPU $= 36 \times 0.65 = 23.4$ h (30% more than 18 h). Speed-up $= 18/0.90 = 20\times$.
</details>

<details>
<summary>7. Name three things that can make two runs of the same pipeline tag give different results, and how you would pin each.</summary>

(1) A container tag re-pushed upstream: pin by digest. (2) A reference or known-sites file replaced under the same name: record and check a checksum, or use a reference manager with versioned assets. (3) Non-determinism from thread count or an unseeded random step: fix threads and seeds in the test profile and compare on content assertions. Also acceptable: a different Nextflow version (pin it) or a changed samplesheet (save it with the run).
</details>
