---
title: "3. Running a bioinformatics core"
linkTitle: "Running a bioinformatics core"
weight: 3
math: true
---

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

## 3.1 Why the intake form is the highest-value document

Most unrescuable analyses were decided before sequencing. Three cases that recur:

- **Confounded batch.** Cases on one flow cell, controls on another: the batch effect and the biology are the same variable, and no normalisation separates them. Randomise, or at least split each group across batches.
- **Too few replicates.** For RNA-seq, three per group detects only large fold changes; the intake form should force the number and the expected effect size into the open.
- **No matched normal, no PoN** for a tumour project, decided when the budget was set.

> **Worked example: the capacity sum a core should be able to do in its head.** 30× WGS is about 90 Gb of sequence, roughly 60 GB as a compressed CRAM plus intermediates; a 300-sample cohort is therefore of order 20–30 TB with working space, and alignment alone is on the order of $300 \times 24 = 7{,}200$ CPU-hours. Knowing this before accepting a project is the difference between a queue and a crisis.

## 3.2 Service versus collaboration

The authorship policy exists because the same request ("just run the standard pipeline") becomes a collaboration the moment the analysis requires a judgement that affects the conclusions — choosing a model, deciding what to exclude, interpreting a result. Writing down where that line falls, in advance, prevents the argument that otherwise happens at submission.

The [bioinfo-core.org](http://www.bioinfo-core.org) community wiki and the ABRF and ISCB core-facility groups are the peer networks.

## 3.3 Data ethics and governance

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
