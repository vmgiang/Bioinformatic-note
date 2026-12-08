---
title: "New directions, 2024 to 2026"
linkTitle: "New directions"
weight: 14
---

The trends that cut across the chapters, with pointers to where each is treated in detail. Preprints are marked.

## 1. Complete references and pangenomes everywhere

T2T-CHM13 and HPRC graphs are moving from research to production: HPRC Release 2 covers 232 individuals ([Lucas et al. 2026](https://doi.org/10.64898/2026.07.21.739710), *preprint*), pangenome-aware variant callers are appearing, and graph genotyping makes SVs testable in short-read cohorts.

What changes in practice: fewer false positives in segmental duplications and the acrocentric arms, genes that were missing or collapsed in GRCh38 becoming callable, and a slow shift in what "coordinates" mean — a graph position is not a chromosome position, so every tool in a chain has to agree on the reference. Expect to maintain both builds for several more years. Details: [T2T and pangenomes](../t2t-pangenome/).

## 2. Long reads as one assay for many questions

One long-read run now gives SNVs, SVs, tandem repeats, phasing and methylation together. Population catalogues exist: 1,019 long-read genomes from the 1000 Genomes samples ([Schloissnig et al. 2025](https://doi.org/10.1038/s41586-025-09290-7)) and HGSVC3 ([Logsdon et al. 2025](https://doi.org/10.1038/s41586-025-09140-6)).

The consequence for study design is that assays which used to be separate (WGS, an SV panel, an array for methylation, a repeat-expansion test) collapse into one library, and the analysis bottleneck moves from calling to interpretation — above all for SVs and repeats, where population frequencies in non-European ancestries are still thin. Details: [genetic variation](../genetic-variation/#38-structural-variants), [DNA methylation](../dna-methylation/).

## 3. Biobank-scale whole genomes

UK Biobank WGS for about 490,000 participants ([2025](https://doi.org/10.1038/s41586-025-09272-9)) and All of Us ([2024](https://doi.org/10.1038/s41586-023-06957-x)) shift the problem from calling variants to computing on them: rare-variant tests, distributed engines and summary-statistic methods.

Three practical consequences: analysis happens inside the data holder's environment rather than on your cluster, so portable workflows and GA4GH APIs matter; most variants are singletons, so rare-variant work is aggregation (burden, SKAT) rather than single-variant testing; and compute cost becomes a design parameter, not an afterthought. Details: [genetic variation](../genetic-variation/#37-biobank-scale), [pipelines](../pipelines/).

## 4. Sequence-to-function models

AlphaGenome ([Avsec et al. 2026](https://doi.org/10.1038/s41586-025-10014-0)) predicts regulatory tracks and variant effects from sequence; Evo 2 ([Brixi et al. 2026](https://doi.org/10.1038/s41586-026-10176-5)) is a genome language model across all domains of life. They are useful for ranking non-coding variants, but they still need validation in the population and tissue you study.

The honest summary is that these models are good at the average cell type they were trained on and much weaker at individual-level prediction: a model that predicts a tissue's accessibility profile well can still fail to predict the effect of a common variant in one person. Treat a prediction as a prioritisation, and say so in the methods. Details: [chromatin accessibility](../chromatin-accessibility/#32-motifs-and-sequence-models).

## 5. Foundation models in single-cell biology, and their limits

Peer-reviewed evaluations show that current single-cell foundation models do not beat simple linear baselines for predicting perturbation effects, and often lose to simpler embeddings zero-shot. Treat them as embedding tools until a benchmark says otherwise, and always include the trivial baseline (a linear model, or the mean of the training perturbations) in any comparison you publish. Details: [single-cell](../single-cell/#4-future-directions-20242026).

## 6. AI agents for analysis

Multi-agent LLM systems that plan and run analyses are being published ([Bu et al. 2026](https://doi.org/10.1038/s41551-026-01634-6)). Most of the literature is still reviews and preprints. Keep a person responsible for every analysis that reaches a publication or a clinical decision, and test generated code as you would any untested code: on data with a known answer, under version control, with the output compared against an established tool.

## 7. Planetary-scale reuse of public data

Logan assembled the public sequencing archive at very large scale ([Chikhi et al. 2024](https://doi.org/10.1101/2024.07.30.605881), *preprint*), turning raw reads that nobody re-analysed into searchable contigs. The methods behind this are the k-mer indexes of [chapter 11](../liftover-kmers/); the research opportunity is that a question can now be asked of the whole archive rather than of the datasets you happen to know about.

## 8. Diverse reference data, including Southeast Asia

VN1K ([Tran et al. 2026](https://doi.org/10.1038/s41467-026-75375-0)), SG10K, GenomeAsia 100K and Southeast Asian imputation panels make ancestry-matched imputation, HLA typing and fine-mapping possible for Vietnamese and neighbouring populations. The remaining gap is functional data (eQTL, caQTL, mQTL) in the same ancestries, which is what fine-mapping and polygenic scores need in order to transfer. Details: [genetic variation](../genetic-variation/#39-asian-and-vietnamese-reference-data), [immunogenomics](../immunogenomics/).

## 9. Workflow languages grow up

Nextflow's strict syntax became the default in version 26.04, and static typing is next; nf-core tooling already requires it. The direction is the same one other engineering fields took: errors caught before a run starts rather than three hours in. Details: [pipelines](../pipelines/).

## 10. How to read any of these claims

A method is worth adopting when an independent benchmark, not the method's own paper, shows it beating what you already run on data like yours; when it is maintained (commits, releases, issues answered); and when its failure mode is understood. Each chapter here names the benchmark where one exists, and says plainly where the field has not yet settled — those are the honest places to start a project.
