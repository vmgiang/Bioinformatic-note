---
title: "4. Future directions (2024–2026)"
linkTitle: "Future directions"
weight: 4
math: true
---

- **Static typing** in Nextflow: typed inputs, outputs and records, checked before a run starts (on the 26.x roadmap; requires the strict parser).
- Containers built per module by Seqera for nf-core.
- LLM-assisted pipeline writing. Treat generated workflow code as untrusted until it passes tests on real data.

## 4.1 Research directions

- **Typed, self-checking pipelines.** Records and typed workflows (preview in 26.04) move interface errors from run time to start-up. The open question is how quickly the nf-core module library converts: nf-core has announced work on types and records for modules.
- **Native modules from a registry.** 26.04 adds `nextflow module install/run` against a Nextflow registry that mirrors nf-core modules, which makes a single step a runnable unit.
- **Benchmarking as a first-class pipeline output.** Truth-set comparisons (GIAB and HG002-style benchmarks, hap.py or vcfdist) run inside CI, so that a tool update is accepted only if the benchmark does not regress. nf-core has started a benchmarking special interest group.
- **Federated execution.** Moving the workflow to the data through GA4GH WES/TES, for cohorts that cannot leave a country or a trusted research environment.
- **Provenance by default.** RO-Crate emission from every run, with WorkflowHub registration at release.

## 4.2 Applications

- **Clinical genomics.** Locked pipeline versions, signed containers and nf-test regression suites are the evidence a laboratory needs for validated clinical workflows; the unit of validation is the pipeline tag plus the container digests.
- **Population cohorts.** Cohort-scale WGS (chapter on genetic variation) is run as per-sample scatter-gather plus a distributed cohort step. Regional cohorts such as VN1K follow the same design at smaller scale; the engineering lessons (resume, interval scatter, pinned references) transfer unchanged.
- **Core facilities.** One reviewed pipeline version per project type, a params file kept with each delivery, and a scheduled CI run to catch upstream drift ([chapter 13](../../learning/3-running-a-bioinformatics-core/)).
