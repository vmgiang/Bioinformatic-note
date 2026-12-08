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

### 1.4 A worked mini-project for each stage

Each plan is small enough to finish in days to a few weeks, has a checkable output, and uses public data. "Done" means the listed outputs exist and the repository re-runs from a clean clone.

| Stage | Mini-project | Data | Expected outputs | How you know it worked |
|---|---|---|---|---|
| 1. Tools | Count variants per chromosome-22 class (SNV, indel, multiallelic) from a public VCF, in a Git repository with a pinned environment | One chromosome of the 1000 Genomes high-coverage release (2,504 unrelated samples) | `environment.yml`, a script, a counts table, a README with the exact commands, at least five meaningful commits | A colleague clones the repository and reproduces the table in one command |
| 2. Statistics | Simulate 10,000 tests: 9,500 nulls and 500 true effects; compare raw, Bonferroni and BH calls | Simulated | A p-value histogram, a table of calls and false discoveries per method, a half-page explanation | Raw $p \lt 0.05$ gives about $9500 \times 0.05 = 475$ false positives from the nulls alone; Bonferroni at $0.05/10000 = 5 \times 10^{-6}$ gives an expected $9500 \times 5 \times 10^{-6} = 0.0475$ |
| 3. One assay | Reproduce the dexamethasone-treated airway smooth-muscle differential-expression result (eight samples, four treated and four untreated) from raw counts to MA plot | GEO series GSE52778 or the `airway` Bioconductor package | A PCA plot, a differential-expression table, an MA plot, a list of the top genes | Known glucocorticoid-responsive genes (DUSP1, KLF15, PER1, TSC22D3) appear among the strongest up-regulated genes; if they do not, a sample label or a size-factor step is wrong |
| 4. Statistical genetics | Run a GWAS on chromosome 22 with a *simulated* phenotype so the truth is known | 1000 Genomes genotypes plus a phenotype you simulate with one causal variant explaining 1% of variance | QC log (per-step counts removed), PCA of ancestry, Manhattan and QQ plots, genomic inflation $\lambda_{GC}$, lead-SNP table | $\lambda_{GC}$ close to 1.0 with PCs included; the lead SNP is the causal variant or in high LD with it; you can state the power |
| 5. Engineering | Wrap the stage 4 analysis as a Nextflow workflow with a container, a test profile, nf-test, and a scatter by chromosome | Same | A tagged release, a passing CI run, a params file, an RO-Crate or at least a software-versions file | A second person runs `-profile test` successfully on a machine that is not yours |

> **Worked example: the power calculation behind the stage 4 project.** With $n = 2{,}504$ samples and a causal variant explaining $h^2_{SNP} = 1\%$ of phenotypic variance, the non-centrality of the 1-degree-of-freedom association test is approximately $n\,h^2/(1-h^2) = 2504 \times 0.01/0.99 = 25.3$. The genome-wide threshold $p = 5 \times 10^{-8}$ corresponds to $\chi^2_1 = 29.7$. The chance that a non-central $\chi^2_1$ with parameter 25.3 exceeds 29.7 is about 0.34, so you would detect this variant in roughly one run in three. If the variant explained 2%, the non-centrality is $2504 \times 0.02/0.98 = 51.1$ and the power is about 0.96. Knowing this beforehand tells you that a "null" GWAS in a few thousand samples is expected, not a failure, and that you should simulate several effect sizes rather than one.

**Choosing the next project.** Move up a stage only when you can explain the previous project's output without looking at the code: why $\lambda_{GC}$ was what it was, why a gene was or was not called, which step removed the most samples. Repeat a stage with different data (a second chromosome, a second assay) before moving on if you cannot.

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

### 3.3 Data ethics and governance

A core or a lab handling human data needs these rules in writing before the first sample arrives. The sums and pipelines above are the easy part.

**Consent defines what you may do.** The consent form (or its waiver) sets the permitted uses: this disease only, health research in general, commercial use, recontact, return of results, and whether data may be shared outside the country. Record the consent category with each sample; it travels with the data. The GA4GH Data Use Ontology ([Lawson et al. 2021](https://doi.org/10.1016/j.xgen.2021.100028)) gives machine-readable codes (for example "general research use", "disease-specific", "no commercial use") so that a data use limit can be matched automatically against a request.

**Controlled access.** Open data (aggregate allele frequencies, summary statistics) can usually be shared freely; individual-level genotypes and sequences usually cannot, because a genome is identifying and cannot be changed. Archives therefore split access:

| Resource | Individual-level access works through |
|---|---|
| dbGaP (NIH, US) | A data access request to the relevant NIH Data Access Committee (DAC) and agreement to data use terms |
| European Genome-phenome Archive (EGA) | A request to the data owner's DAC, which approves or declines; EGA stores and distributes the data |
| A local cohort or consortium | Its own access committee, often with a data transfer agreement and a trusted research environment |

A **data access committee** decides whether a requested use fits the consent and the study's purpose. Practical consequences: give the committee a project description specific enough to judge, list every person who will touch the data, state where it will be stored and for how long, and expect weeks to months. Many data holders now require analysis inside their own environment, with output checks for small cell counts, so budget for this in the timeline.

**Frameworks.** The GA4GH Framework for Responsible Sharing of Genomic and Health-Related Data ([Knoppers 2014](https://doi.org/10.1186/s11568-014-0003-1)) sets the principles (respect for privacy, benefit sharing, transparency, reciprocity); the broader policy and technical standards are summarised in [Rehm et al. 2021](https://doi.org/10.1016/j.xgen.2021.100029). GA4GH also publishes a Regulatory and Ethics Toolkit and a Passports and authorisation standard that lets a researcher's approved status be recognised across repositories.

**Vietnam.** Personal data protection in Vietnam was governed from 2023 by Decree 13/2023/ND-CP. The Law on Personal Data Protection (Law No. 91/2025/QH15), passed on 26 June 2025, took effect on 1 January 2026, together with a guiding decree (Decree 356/2025/ND-CP), according to [a law-firm summary](https://www.tilleke.com/insights/vietnams-new-personal-data-protection-law-a-closer-look/37/); the same source says the new law does not explicitly define its relationship with Decree 13/2023 and that processing begun before 2026 on the basis of valid consent may continue. The lists of basic and sensitive personal data are set in the implementing rules. Treat this as orientation, not legal advice: check the current text of the law, any sector rules for health data, and your institution's ethics board and legal office before transferring genomic data across borders. If you work with human genomes in Vietnam or other regional cohorts, write down the legal basis for each transfer.

**Habits that prevent most incidents.**

- Keep identifiers, phenotypes and genotypes in separate access-controlled locations, linked by a study ID.
- Never put individual-level data, or a sample sheet with identifiers, in a Git repository, a chat message or a public bucket.
- Share summary statistics only after checking that small groups (a rare variant in a few carriers) are not exposed.
- Log who accessed what; delete or return data at the end date in the agreement.
- Ask what the participants were told. A technically allowed analysis can still breach the consent.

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

<details>
<summary>4. In the stage 4 project, the causal variant explains 1% of variance and <i>n</i> = 2,504. A colleague runs the GWAS once, finds nothing at 5 × 10<sup>−8</sup> and concludes the pipeline is broken. What do you say?</summary>

The expected power is about 0.34 (non-centrality $2504 \times 0.01/0.99 = 25.3$ against a threshold of $\chi^2_1 = 29.7$), so a miss is the expected outcome in about two runs out of three. Check the pipeline with a larger effect (2%, power about 0.96) or a larger sample before concluding that it is broken; also check $\lambda_{GC}$ and the QQ plot for signs of a real fault.
</details>

<details>
<summary>5. A collaborator in another country asks for the individual-level genotypes of your Vietnamese cohort by e-mail "for a quick check". What do you do?</summary>

Do not send them. Check the consent categories, the data access agreement and the cross-border transfer rules; route the request through the data access committee or the cohort's governance process, with a project description and a named list of users. If the need is a quick check, offer summary statistics or a run inside your own environment (the workflow travels, the data stay), after confirming that these are permitted.
</details>

<details>
<summary>6. Why does the Data Use Ontology matter for a lab that is not itself a data repository?</summary>

It lets you record consent limits in a machine-readable form on each dataset, so that a later request (new project, new collaborator, commercial partner) can be checked against the limit before any data move, rather than depending on someone's memory of a consent form.
</details>
