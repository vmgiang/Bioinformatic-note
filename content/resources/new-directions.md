---
title: "New directions, 2024 to 2026"
weight: 5
---

Items below were found by searching OpenAlex on 8 December 2026. Peer-reviewed papers and preprints are labelled. I read titles and abstracts for most of these, not full texts, so treat the one-line summaries as pointers.

## Population-scale long-read variation

[Schloissnig et al., Nature 2025](https://doi.org/10.1038/s41586-025-09290-7) profile structural variation in 1,019 diverse humans by long-read sequencing. For anyone building cohort SV callsets, this is the main reference point for what a population-scale long-read resource looks like.

## Pangenome release 2 and SV resources

HPRC release 2 ([Lucas et al., preprint](https://doi.org/10.64898/2026.07.21.739710)) and a pangenome SV resource for disease association ([Lin et al., preprint](https://doi.org/10.64898/2026.08.21.26361050)) point toward graph references replacing a single linear reference in clinical-grade pipelines. Expect tooling for graph-based genotyping to matter more.

## Sequence-to-function and genome language models

- [Evo 2](https://doi.org/10.1038/s41586-026-10176-5) (Nature 2026): a genome language model across all domains of life, for modelling and design.
- [AlphaGenome](https://doi.org/10.1038/s41586-025-10014-0) (Nature 2026): regulatory variant effect prediction from sequence.

Both bear on variant interpretation outside coding regions. Benchmark them on your own population before trusting scores, particularly for under-represented ancestries.

## Planetary-scale assembly

[Logan](https://doi.org/10.1101/2024.07.30.605881) (bioRxiv 2024, preprint) assembles public sequencing archives at very large scale. It shows how archive reuse is changing metagenomics and discovery work.

## AI agents for analysis

[Bu et al., Nature Biomedical Engineering 2026](https://doi.org/10.1038/s41551-026-01634-6) describe a multi-agent LLM framework for autonomous, tool-aware biomedical data analysis. The surrounding literature is mostly reviews and preprints, so treat claims of autonomy cautiously and keep a human in the loop for anything that reaches a clinical or publication decision.

## Reference choice

T2T-CHM13 versus GRCh38 is no longer only a technical choice: see the mapping-bias report in [T2T genomes and pangenomes](../t2t-pangenome/). Record the reference build in every output.

## Interpretation caveats

- Preprints are not peer reviewed; the HPRC2 and naked mole-rat entries may change.
- Citation counts in OpenAlex for very recent papers are small and say little about quality.
