---
title: "New directions, 2024 to 2026"
linkTitle: "New directions"
weight: 14
---

The trends that cut across the chapters, with pointers to where each is treated in detail. Preprints are marked.

## 1. Complete references and pangenomes everywhere

T2T-CHM13 and HPRC graphs are moving from research to production: HPRC Release 2 covers 232 individuals ([Lucas et al. 2026](https://doi.org/10.64898/2026.07.21.739710), *preprint*), pangenome-aware variant callers are appearing, and graph genotyping makes SVs testable in short-read cohorts. Details: [T2T and pangenomes](../t2t-pangenome/).

## 2. Long reads as one assay for many questions

One long-read run now gives SNVs, SVs, tandem repeats, phasing and methylation together. Population catalogues exist: 1,019 long-read genomes from the 1000 Genomes samples ([Schloissnig et al. 2025](https://doi.org/10.1038/s41586-025-09290-7)) and HGSVC3 ([Logsdon et al. 2025](https://doi.org/10.1038/s41586-025-09140-6)). Details: [genetic variation](../genetic-variation/#35-structural-variants), [DNA methylation](../dna-methylation/).

## 3. Biobank-scale whole genomes

UK Biobank WGS for about 490,000 participants ([2025](https://doi.org/10.1038/s41586-025-09272-9)) and All of Us ([2024](https://doi.org/10.1038/s41586-023-06957-x)) shift the problem from calling variants to computing on them: rare-variant tests, distributed engines and summary-statistic methods. Details: [genetic variation](../genetic-variation/#34-biobank-scale).

## 4. Sequence-to-function models

AlphaGenome ([Avsec et al. 2026](https://doi.org/10.1038/s41586-025-10014-0)) predicts regulatory tracks and variant effects from sequence; Evo 2 ([Brixi et al. 2026](https://doi.org/10.1038/s41586-026-10176-5)) is a genome language model across all domains of life. They are useful for ranking non-coding variants, but they still need validation in the population and tissue you study. Details: [chromatin accessibility](../chromatin-accessibility/#32-motifs-and-sequence-models).

## 5. Foundation models in single-cell biology, and their limits

Peer-reviewed evaluations show that current single-cell foundation models do not beat simple linear baselines for predicting perturbation effects, and often lose to simpler embeddings zero-shot. Treat them as embedding tools until a benchmark says otherwise. Details: [single-cell](../single-cell/#4-future-directions-20242026).

## 6. AI agents for analysis

Multi-agent LLM systems that plan and run analyses are being published ([Bu et al. 2026](https://doi.org/10.1038/s41551-026-01634-6)). Most of the literature is still reviews and preprints. Keep a person responsible for every analysis that reaches a publication or a clinical decision, and test generated code as you would any untested code.

## 7. Planetary-scale reuse of public data

Logan assembled the public sequencing archive at very large scale ([Chikhi et al. 2024](https://doi.org/10.1101/2024.07.30.605881), *preprint*), turning raw reads that nobody re-analysed into searchable contigs.

## 8. Diverse reference data, including Southeast Asia

VN1K ([Tran et al. 2026](https://doi.org/10.1038/s41467-026-75375-0)), SG10K, GenomeAsia 100K and Southeast Asian imputation panels make ancestry-matched imputation, HLA typing and fine-mapping possible for Vietnamese and neighbouring populations. The remaining gap is functional data (eQTL, caQTL, mQTL) in the same ancestries. Details: [genetic variation](../genetic-variation/#36-asian-and-vietnamese-reference-data).

## 9. Workflow languages grow up

Nextflow's strict syntax became the default in version 26.04, and static typing is next; nf-core tooling already requires it. Details: [pipelines](../pipelines/).
