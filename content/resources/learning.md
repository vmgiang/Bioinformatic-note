---
title: "13. Learning paths and running a core"
linkTitle: "13. Learning paths"
weight: 13
math: true
---

A curriculum from the command line to fine-mapping, the curated lists worth following, and what is known about running a bioinformatics core.

## 1. A curriculum, beginner to advanced

{{< figure src="images/guide/g13_roadmap.png" caption="**Fig. 13.1 | A five-stage curriculum.** (1) Tools: Unix shell, Git, Python or R, conda and containers. (2) Statistics: distributions, testing, false discovery rate, generalised linear and mixed models, Bayesian methods. (3) One assay end to end, beginning by reproducing one published figure. (4) Statistical genetics: quality control, GWAS, linkage disequilibrium, imputation, fine-mapping, polygenic scores. (5) Engineering: workflows, cloud, Spark and Hail, testing, provenance. Each stage builds on the one before it. Schematic." >}}

| Stage | What to learn | Material |
|---|---|---|
| 1. Tools | Unix shell, Git, Python or R, reproducible environments | Software Carpentry ([Wilson et al. 2014](https://doi.org/10.1371/journal.pbio.1001745)); Rosalind problems |
| 2. Statistics | Distributions, testing and multiple testing, linear and generalised linear models, mixed models, Bayesian basics | *Modern Statistics for Modern Biology* (Holmes and Huber, free online); the worked examples in each chapter here |
| 3. One assay end to end | Pick the data type you work with and follow its chapter in this guide | Galaxy Training Network ([Hiltemann et al. 2023](https://doi.org/10.1371/journal.pcbi.1010752)); OSCA for single cell ([Amezquita et al. 2020](https://doi.org/10.1038/s41592-019-0654-x)); [Heumos et al. 2023](https://doi.org/10.1038/s41576-023-00586-w) |
| 4. Statistical genetics | GWAS QC, association, LD, imputation, fine-mapping, PGS | GWAS tutorial ([Marees et al. 2018](https://doi.org/10.1002/mpr.1608)); QC protocol ([Anderson et al. 2010](https://doi.org/10.1038/nprot.2010.116)); [chapter 1](../genetic-variation/) |
| 5. Engineering | Workflow managers, containers, cloud, distributed computing | Nextflow training (updated for strict syntax), nf-core bytesize talks, Hail tutorials; [chapter 12](../pipelines/) |

A rule that saves time at every stage: reproduce one published figure from its public data before building your own analysis.

### 1.1 The statistics that actually recur

Across the twelve preceding chapters the same handful of ideas does most of the work. If stage 2 feels open-ended, this is the finite list:

| Idea | Where it appears |
|---|---|
| Counts and overdispersion (Poisson, negative binomial) | RNA-seq dispersion, ChIP-seq peaks, Hi-C contacts, pseudobulk |
| Binomial sampling at a locus | Methylation levels, VAF and clonality, variant-calling power |
| Multiple testing (Bonferroni, BH, FDR) | GWAS thresholds, differential expression, peak calling |
| Linear and mixed models | Covariate adjustment, relatedness, batch |
| Regularised regression | Epigenetic clocks, polygenic scores, deconvolution |
| Dimension reduction (PCA) | Ancestry, batch structure, compartments (as an eigenvector) |
| Bayesian posteriors | Fine-mapping credible sets, imputation, clonal clustering |

> **Worked example: the one you will meet first.** Testing 1,000,000 SNPs at $\alpha = 0.05$ gives 50,000 false positives by chance. Bonferroni divides: $0.05/10^6 = 5 \times 10^{-8}$, the genome-wide threshold. Benjamini–Hochberg instead controls the expected *proportion* of false discoveries among the hits: sort p-values, find the largest $i$ with $p_{(i)} \le (i/m)\,q$. With $m = 20{,}000$ genes, $q = 0.05$ and the 400th smallest p-value equal to $9 \times 10^{-4}$, the threshold at that rank is $(400/20000) \times 0.05 = 10^{-3}$, so that gene and all 399 below it are called significant. The two procedures answer different questions, which is why one is used for GWAS and the other for expression.

### 1.2 How long each stage takes

Rough, and personal, but useful for planning: stage 1 a few weeks of daily use; stage 2 a few months, and it never really finishes; stage 3 one project; stage 4 one project plus the reading; stage 5 as needed, driven by a cohort that no longer fits on one machine. The common failure is skipping stage 2 and learning tool invocations instead — it works until the first result that needs defending.

### 1.3 Habits worth forming early

- Version control from the first script, not from the first paper.
- One environment file (conda, container) per project, pinned.
- Every number in a figure traceable to a command that produced it.
- Write the methods paragraph while doing the analysis; what you cannot write down, you cannot defend.
- Keep raw data read-only and derived data disposable.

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

**How to read a curated list.** Check the last commit date before trusting a recommendation, prefer the tool's own documentation to the list's one-line description, and treat a benchmark paper as the better entry point when one exists: lists record what was popular when they were written.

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

### 3.1 Why the intake form is the highest-value document

Most unrescuable analyses were decided before sequencing. Three cases that recur:

- **Confounded batch.** Cases on one flow cell, controls on another: the batch effect and the biology are the same variable, and no normalisation separates them. Randomise, or at least split each group across batches.
- **Too few replicates.** For RNA-seq, three per group detects only large fold changes; the intake form should force the number and the expected effect size into the open.
- **No matched normal, no PoN** for a tumour project, decided when the budget was set.

> **Worked example: the capacity sum a core should be able to do in its head.** 30× WGS is about 90 Gb of sequence, roughly 60 GB as a compressed CRAM plus intermediates; a 300-sample cohort is therefore of order 20–30 TB with working space, and alignment alone is on the order of $300 \times 24 = 7{,}200$ CPU-hours. Knowing this before accepting a project is the difference between a queue and a crisis.

### 3.2 Service versus collaboration

The authorship policy exists because the same request ("just run the standard pipeline") becomes a collaboration the moment the analysis requires a judgement that affects the conclusions — choosing a model, deciding what to exclude, interpreting a result. Writing down where that line falls, in advance, prevents the argument that otherwise happens at submission.

The [bioinfo-core.org](http://www.bioinfo-core.org) community wiki and the ABRF and ISCB core-facility groups are the peer networks.

## 4. Exercises

<details>
<summary>1. 20,000 genes are tested; you want an FDR of 10%. The 1,000th smallest p-value is 4 × 10⁻³. Is it significant?</summary>

The BH threshold at rank 1,000 is $(1000/20000) \times 0.10 = 5 \times 10^{-3}$. Since $4 \times 10^{-3} \le 5 \times 10^{-3}$, yes — and so is everything ranked above it.
</details>

<details>
<summary>2. A collaborator sequenced all 12 cases in March and all 12 controls in September. What can you still do?</summary>

Nothing that separates batch from group: the two are perfectly confounded. You can describe the data, and you can propose re-sequencing a balanced subset to estimate the batch effect. Say so plainly rather than adjusting for a variable that is the comparison.
</details>

<details>
<summary>3. Why is "reproduce a published figure from public data" a better first project than a new analysis?</summary>

It has a known answer, so every discrepancy is informative; it exercises the whole chain (download, process, analyse, plot); and it teaches how incompletely methods are usually described.
</details>
