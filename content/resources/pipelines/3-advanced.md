---
title: "3. Advanced"
linkTitle: "Advanced"
weight: 3
math: true
---

- **Testing.** nf-test snapshot tests on a small fixture, run in CI on every change; `nextflow lint` for strict syntax. A snapshot test fixes the md5 of outputs, so an unintended change in a tool version shows up as a failing test rather than as a different result six months later.
- **Reproducibility.** Pin containers by digest, version the reference files, validate parameters with nf-schema, and export provenance (RO-Crate). The software versions file that nf-core pipelines write belongs in the methods section.
- **Standards.** GA4GH ([Rehm et al. 2021](https://doi.org/10.1016/j.xgen.2021.100029)) defines the execution APIs (TES, WES), data access (DRS, htsget, refget) and variant and phenotype representations (VRS, Phenopackets) that let a workflow run where the data live. This matters when data cannot be moved across borders: the workflow travels instead.
- **Distributed engines.** Spark/Hail jobs do their own parallelism; wrap one as a single Nextflow process rather than reimplementing Spark inside Nextflow. Use Nextflow for the per-sample fan-out and Spark for the cohort-level step — the division in the second worked example above.
- **Cost.** On cloud batch, spot or preemptible instances cut cost substantially but are reclaimed mid-task; combine them with retries on a non-spot queue (`errorStrategy` switching the queue on attempt 2), and keep intermediate data in the same region as the compute to avoid egress charges.

## 3.1 Provenance and reproducibility in practice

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

## 3.2 Scaling patterns: scatter-gather, Spark and cost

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
