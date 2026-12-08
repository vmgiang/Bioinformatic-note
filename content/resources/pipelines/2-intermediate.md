---
title: "2. Intermediate: the systems"
linkTitle: "Intermediate"
weight: 2
math: true
---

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

## 2.1 How nf-core is organised

{{< figure src="images/guide/g12_nfcore.png" caption="**Fig. 12.2 | Structure of an nf-core pipeline.** A pipeline (for example, nf-core/rnaseq, with main.nf, nextflow.config, nextflow_schema.json and conf/test.config) composes subworkflows, which compose modules. Each module wraps one tool with one container, a meta.yml and nf-test snapshot tests, and is shared across pipelines through nf-core/modules. Schematic." >}}

This structure is why installing a module (`nf-core modules install fastp`) gives a tested, containerised step rather than a snippet to adapt, and why a bug fixed in a module propagates to every pipeline that uses it.

**Running one in anger.** Three things decide whether a first nf-core run succeeds: a correct samplesheet (validated against `nextflow_schema.json` before anything executes), a profile that matches the machine (`-profile singularity,slurm` plus an institutional config from nf-core/configs), and resource limits that fit the queue. Always do a `-profile test,<container>` run first: it pulls the containers and exercises the whole graph on tiny files in a few minutes.

> **Worked example: resource retries.** nf-core processes are labelled (`process_low`, `process_medium`, `process_high`) and multiply their memory by the attempt number. A task labelled `process_medium` asking 36 GB that is killed by the scheduler retries at 72 GB, then 108 GB, before failing. This is why a cohort with one unusually large sample often completes without intervention — and why a silent "it worked eventually" can hide a sample that deserves a look.

**Pitfalls.** Running out of disk in `work/` halfway through a cohort; a Slurm queue whose time limit is shorter than the longest task (set `time` per label); mixing reference files from different builds between steps; `-resume` not resuming because the pipeline was run from a different directory or the work directory was on scratch that has been purged.

## 2.2 Migrating to Nextflow 26.04: strict syntax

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

## 2.3 Workflow design patterns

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

## 2.4 Try it on real data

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
