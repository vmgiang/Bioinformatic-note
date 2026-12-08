---
title: "New directions, 2024 to 2026"
linkTitle: "New directions"
weight: 20
---

The trends that cut across the chapters, with pointers to where each is treated in detail. Preprints are marked.

This page is organised **benchmark-first**: for each trend it says what independent evaluations show (a benchmark run by someone other than the method's authors, on data the method did not see), and separates **zero-shot** use (a pretrained model applied as is) from **fine-tuned or supervised** use (weights or a new model trained on your labels). The two often give opposite answers for the same model, so a claim that does not say which was tested is incomplete. Rough maturity ranking, from most to least settled: sequence-to-function models, then diverse reference data and long reads, then biobank-scale computing, then single-cell foundation models, then agents.

## 1. Complete references and pangenomes everywhere

T2T-CHM13 and HPRC graphs are moving from research to production: HPRC Release 2 covers 232 individuals ([Lucas et al. 2026](https://doi.org/10.64898/2026.07.21.739710), *preprint*), pangenome-aware variant callers are appearing, and graph genotyping makes SVs testable in short-read cohorts.

What changes in practice: fewer false positives in segmental duplications and the acrocentric arms, genes that were missing or collapsed in GRCh38 becoming callable, and a slow shift in what "coordinates" mean — a graph position is not a chromosome position, so every tool in a chain has to agree on the reference. Expect to maintain both builds for several more years. *Benchmark status:* the gains are measured on truth sets (GIAB-style benchmarks, and the T2T-based difficult regions) rather than on foundation-model leaderboards; for your own data, a lift-over or graph-mapping comparison against the previous call set is the check that matters. Details: [T2T and pangenomes](../t2t-pangenome/).

## 2. Long reads as one assay for many questions

One long-read run now gives SNVs, SVs, tandem repeats, phasing and methylation together. Population catalogues exist: 1,019 long-read genomes from the 1000 Genomes samples ([Schloissnig et al. 2025](https://doi.org/10.1038/s41586-025-09290-7)) and HGSVC3 ([Logsdon et al. 2025](https://doi.org/10.1038/s41586-025-09140-6)).

The consequence for study design is that assays which used to be separate (WGS, an SV panel, an array for methylation, a repeat-expansion test) collapse into one library, and the analysis bottleneck moves from calling to interpretation — above all for SVs and repeats, where population frequencies in non-European ancestries are still thin. *Benchmark status:* SV and repeat callers disagree more than SNV callers, so report which caller and which truth set a sensitivity figure refers to; a catalogue of 1,000-odd genomes still leaves most rare SVs unobserved. Details: [genetic variation](../genetic-variation/#38-structural-variants), [DNA methylation](../dna-methylation/).

## 3. Biobank-scale whole genomes

UK Biobank WGS for about 490,000 participants ([2025](https://doi.org/10.1038/s41586-025-09272-9)) and All of Us ([2024](https://doi.org/10.1038/s41586-023-06957-x)) shift the problem from calling variants to computing on them: rare-variant tests, distributed engines and summary-statistic methods.

Three practical consequences: analysis happens inside the data holder's environment rather than on your cluster, so portable workflows and GA4GH APIs matter; most variants are singletons, so rare-variant work is aggregation (burden, SKAT) rather than single-variant testing; and compute cost becomes a design parameter, not an afterthought. *Benchmark status:* tool speed claims at this scale should be read with the hardware and the interval-splitting stated (see the scatter-gather worked example in [pipelines](../pipelines/)). Details: [genetic variation](../genetic-variation/#37-biobank-scale), [pipelines](../pipelines/).

## 4. Sequence-to-function models

AlphaGenome ([Avsec et al. 2026](https://doi.org/10.1038/s41586-025-10014-0)) predicts regulatory tracks and variant effects from sequence; Evo 2 ([Brixi et al. 2026](https://doi.org/10.1038/s41586-026-10176-5)) is a genome language model across all domains of life. They are useful for ranking non-coding variants, but they still need validation in the population and tissue you study.

**What benchmarks show.** Supervised sequence-to-function models, which are trained on thousands of experimentally measured tracks, are currently the most mature part of this area. The AlphaGenome paper reports that the model takes 1 Mb of sequence, predicts many modalities (expression, accessibility, histone marks, TF binding, contact maps, splicing) and matches or exceeds the strongest external models in 25 of 26 variant-effect evaluations. That is a result from the model's own paper, so the independent test is whether it holds for your tissue and ancestry.

**Zero-shot versus fine-tuned.** Genomic language models (gLMs) are trained to predict masked or next bases, with no functional labels, and the claim is that this teaches regulatory grammar. Independent benchmarks are more cautious:

- [Tang and Koo 2025](https://doi.org/10.1186/s13059-025-03674-8) probed the representations of pre-trained gLMs on six functional-genomics prediction tasks and found they do not offer substantial advantages over conventional models using one-hot encoded sequence, and that well-tuned supervised models trained from scratch were competitive with or better than the pre-trained ones.
- [Feng et al. 2025](https://doi.org/10.1038/s41467-025-65823-8) benchmarked five DNA foundation models with zero-shot embeddings: they were competitive for pathogenic variant identification but less effective than specialised models for predicting gene expression and putative causal QTLs.
- [DART-Eval](https://doi.org/10.52202/079017-1981) (NeurIPS 2024) is a benchmark suite designed for regulatory DNA.

Independent evaluations are appearing quickly, so check for newer ones before citing a specific result.

**What to do.** For variant prioritisation use a supervised sequence-to-function model, then compare its score with an orthogonal annotation (conservation, a measured QTL, an MPRA) rather than with a second model. Use gLM embeddings only against a one-hot supervised baseline trained on the same labels. The honest summary is that these models are good at the average cell type they were trained on and much weaker at individual-level prediction: a model that predicts a tissue's accessibility profile well can still fail to predict the effect of a common variant in one person. Treat a prediction as a prioritisation, and say so in the methods. Details: [chromatin accessibility](../chromatin-accessibility/#32-motifs-and-sequence-models).

## 5. Foundation models in single-cell biology, and their limits

Peer-reviewed evaluations show that current single-cell foundation models do not beat simple linear baselines for predicting perturbation effects, and often lose to simpler embeddings zero-shot. Treat them as embedding tools until a benchmark says otherwise, and always include the trivial baseline (a linear model, or the mean of the training perturbations) in any comparison you publish. Details: [single-cell](../single-cell/#4-future-directions-20242026).

Two independent evaluations carry this:

- **Zero-shot embeddings.** [Kedzierska et al. 2025](https://doi.org/10.1186/s13059-025-03574-x) evaluated Geneformer and scGPT without any fine-tuning, the setting for discovery work where labels are unknown, and found that in some cases they face reliability challenges and can be outperformed by simpler methods.
- **Perturbation prediction.** [Ahlmann-Eltze et al. 2025](https://doi.org/10.1038/s41592-025-02772-6) (*Nature Methods*) compared five foundation models and two other deep-learning models against deliberately simple baselines for predicting transcriptome changes after single or double perturbations; none outperformed the baselines.

*Interpreting these.* The negative results are specific to the tasks and models tested and to the zero-shot or limited-adaptation setting; fine-tuning on labelled data of your own can still help, and the benchmark is the test of whether it does. A benchmark where the baseline is a linear model that predicts the training average is not a trick: it is the question "does the model know anything the data do not already say?"

## 6. AI agents for analysis

Multi-agent LLM systems that plan and run analyses are being published ([Bu et al. 2026](https://doi.org/10.1038/s41551-026-01634-6)). Most of the literature is still reviews and preprints. Keep a person responsible for every analysis that reaches a publication or a clinical decision, and test generated code as you would any untested code: on data with a known answer, under version control, with the output compared against an established tool. *Benchmark status:* in the BioMedAgent paper ([Bu et al. 2026](https://doi.org/10.1038/s41551-026-01634-6)) the authors report a 77% success rate on their own 327-task benchmark, and say it generalised to the external BixBench set. A 23% failure rate is not acceptable unsupervised in a clinical or publication setting, which is why the human stays responsible.

## 7. Planetary-scale reuse of public data

Logan assembled the public sequencing archive at very large scale ([Chikhi et al. 2024](https://doi.org/10.1101/2024.07.30.605881), *preprint*), turning raw reads that nobody re-analysed into searchable contigs. The methods behind this are the k-mer indexes of [chapter 11](../liftover-kmers/); the research opportunity is that a question can now be asked of the whole archive rather than of the datasets you happen to know about. *Benchmark status:* a search over the archive returns candidate matches; the match still has to be validated on the underlying reads and the sample metadata, which are the weak point of public archives.

## 8. Diverse reference data, including Southeast Asia

VN1K ([Tran et al. 2026](https://doi.org/10.1038/s41467-026-75375-0)), SG10K, GenomeAsia 100K and Southeast Asian imputation panels make ancestry-matched imputation, HLA typing and fine-mapping possible for Vietnamese and neighbouring populations. The remaining gap is functional data (eQTL, caQTL, mQTL) in the same ancestries, which is what fine-mapping and polygenic scores need in order to transfer. *Benchmark status:* evaluate imputation by accuracy in the target ancestry stratified by allele frequency, not by overall $r^2$, which is dominated by common variants. Details: [genetic variation](../genetic-variation/#39-asian-and-vietnamese-reference-data), [immunogenomics](../immunogenomics/).

## 9. Workflow languages grow up

Nextflow's strict syntax became the default in version 26.04, and static typing is next; nf-core tooling already requires it. The direction is the same one other engineering fields took: errors caught before a run starts rather than three hours in. Practical migration steps, including the fact that command-line parameters are now strings, are in [pipelines](../pipelines/#22-migrating-to-nextflow-2604-strict-syntax). Details: [pipelines](../pipelines/).

## 10. How to read any of these claims

A method is worth adopting when an independent benchmark, not the method's own paper, shows it beating what you already run on data like yours; when it is maintained (commits, releases, issues answered); and when its failure mode is understood. Each chapter here names the benchmark where one exists, and says plainly where the field has not yet settled — those are the honest places to start a project.

## 11. Newborn genome sequencing

Genome sequencing as an addition to conventional newborn screening is moving from pilots to large prospective studies. The GUARDIAN study in New York City ([Ziegler et al. 2025](https://doi.org/10.1001/jama.2024.19662), *JAMA*) reported interim results for the first 4,000 newborns, screened for 156 early-onset conditions with established interventions: 72.0% of approached families consented, sequencing was completed for 99.6%, and the screen-positive rate was 3.7%, including treatable conditions that current screening does not cover. The authors stress that it is not yet known whether sequencing changes management and outcomes.

*Benchmark status.* The questions that matter are not model accuracy but analytic validity (sensitivity and false-positive rate against truth sets, for the specific genes), positive predictive value in an unselected population, and downstream outcomes. Interim feasibility data do not answer the last two. For countries outside the US the open issues are ancestry-specific variant interpretation (the reference-data gap in section 8), consent for lifelong data, and cost per detected case.

## 12. Population pharmacogenomics

Drug-response alleles differ in frequency between populations, so implementation needs ancestry-specific data. For Vietnam, a targeted sequencing study of 100 pharmacogenes in 100 healthy Kinh volunteers ([Hang et al. 2025](https://doi.org/10.2147/pgpm.s520685)) found 689 variants, 59 of them novel (8.6%), with allele frequencies mostly similar to East Asians and different from Africans; a 2026 systematic review and meta-analysis ([Hoang et al. 2026](https://doi.org/10.3389/fphar.2026.1921144)) pooled 46 independent reports and 108 analysis-ready variant representations across 25 pharmacogenes, and notes that broad ancestry labels do not reliably capture clinically important alleles, haplotypes and structural variants.

*Benchmark status.* Star-allele callers from short reads are least reliable at complex loci (hybrid and copy-number alleles at CYP2D6, for example), so the check is concordance against long-read or orthogonally genotyped truth samples; and an allele frequency is not an outcome: clinical utility needs prescribing studies. Related: [Asian and Vietnamese reference data](../genetic-variation/#39-asian-and-vietnamese-reference-data).
