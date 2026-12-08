---
title: "5. Exercises"
linkTitle: "Exercises"
weight: 5
math: true
---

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
