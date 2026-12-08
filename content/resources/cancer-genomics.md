---
title: "9. Cancer genomics"
linkTitle: "9. Cancer genomics"
weight: 9
math: true
---

Somatic variants, tumour purity and copy number, mutational signatures, clonal evolution, actionability and liquid biopsy.

## 1. Beginner

### 1.1 What is measured

A **somatic** variant is present in tumour cells but absent from the person's normal tissue. Sequencing a tumour and a matched normal (usually blood) and subtracting is the standard design. Three numbers shape every somatic call:

- **Purity** $p$: the fraction of cells in the sample that are tumour.
- **Copy number** $CN_t$ of the locus in tumour cells (2 in a diploid region).
- **Multiplicity** $m$: how many of those copies carry the mutation.

### 1.2 Worked example: expected VAF and cancer cell fraction

A heterozygous clonal mutation ($m = 1$) in a diploid region ($CN_t = 2$), purity 0.6. The fraction of all DNA copies that carry the mutation is

$$
\mathrm{VAF} = \frac{p \, m}{p \, CN_t + 2(1 - p)} = \frac{0.6 \times 1}{0.6 \times 2 + 2 \times 0.4} = \frac{0.6}{2.0} = 0.30 .
$$

Reversing the formula gives the **cancer cell fraction** (CCF), the share of tumour cells that carry the mutation:

$$
\mathrm{CCF} = \frac{\mathrm{VAF}\,\big[p\, CN_t + 2(1-p)\big]}{p\, m}.
$$

An observed VAF of 0.15 at the same locus gives CCF = $0.15 \times 2.0 / 0.6 = 0.5$: the mutation is subclonal, present in half of the tumour cells.

### 1.3 Mutational signatures

Each single-base substitution is classified by its change (C>A, C>G, C>T, T>A, T>C, T>G) and the two flanking bases: $6 \times 4 \times 4 = 96$ classes. A tumour's 96-class count vector is modelled as a non-negative mixture of signatures,

$$
M \approx S \cdot E,
$$

where $S$ holds the signatures (96 × k) and $E$ the exposures (k × tumours). Signatures point to causes: SBS4 tobacco, SBS7 ultraviolet light, SBS22 aristolochic acid (documented in Taiwan and other parts of Asia through herbal remedies).

## 2. Intermediate: the workflow

| Step | Tools | Notes |
|---|---|---|
| Pipeline | nf-core/sarek ([Hanssen et al. 2024](https://doi.org/10.1093/nargab/lqae031)) | Germline and somatic, WGS/WES/panels |
| SNV/indel | Mutect2 with a panel of normals and a germline resource; Strelka2 ([Kim et al. 2018](https://doi.org/10.1038/s41592-018-0051-x)) | Strelka2 has had few recent releases |
| SV | GRIDSS2 ([Cameron et al. 2021](https://doi.org/10.1186/s13059-021-02423-x)), Manta | |
| Copy number and purity | ASCAT ([Van Loo et al. 2010](https://doi.org/10.1073/pnas.1009843107)), FACETS ([Shen and Seshan 2016](https://doi.org/10.1093/nar/gkw520)), PURPLE ([Priestley et al. 2019](https://doi.org/10.1038/s41586-019-1689-y)) | Fit purity and ploidy jointly |
| Signatures | SigProfiler, against COSMIC ([Alexandrov et al. 2020](https://doi.org/10.1038/s41586-020-1943-3)) | COSMIC v3.5 is current (2025) |
| Truth sets | SEQC2 HCC1395 ([Fang et al. 2021](https://doi.org/10.1038/s41587-021-00993-6)); GIAB HG008 tumour–normal | Benchmark before deploying |

**Pitfalls.** Tumour-in-normal contamination (common in leukaemia) removes true calls. FFPE damage creates C>T artefacts. Clonal haematopoiesis puts somatic mutations in the "normal" blood. Low-purity tumours need deeper sequencing: at purity 0.2, a clonal heterozygous mutation has an expected VAF of 0.1.

## 3. Advanced

### 3.1 Calling across technologies

DeepSomatic ([Park et al. 2024](https://doi.org/10.1101/2024.08.16.608331), *preprint at the time of checking*) extends DeepVariant to tumour–normal and tumour-only calling on Illumina, PacBio and ONT data, including FFPE. Rankings of somatic callers depend on purity, depth and region; benchmark on a truth set close to your samples. Calling on CHM13 reduces false-positive somatic SVs in regions that GRCh38 represents badly.

### 3.2 Clonal evolution

Cluster mutations by CCF to infer clones (PyClone-VI, [Gillis and Roth 2020](https://doi.org/10.1186/s12859-020-03919-2)), then order clones into a tree. Multi-region sequencing, as in TRACERx ([Jamal-Hanjani et al. 2017](https://doi.org/10.1056/NEJMoa1616288)), separates mutations shared by all regions (truncal) from regional ones. Pan-cancer whole genomes: PCAWG ([2020](https://doi.org/10.1038/s41586-020-1969-6)).

### 3.3 Actionability

Variants are tiered by clinical evidence using the AMP/ASCO/CAP guideline ([Li et al. 2017](https://doi.org/10.1016/j.jmoldx.2016.10.002)), with evidence from OncoKB ([Chakravarty et al. 2017](https://doi.org/10.1200/PO.17.00011)) and CIViC ([Griffith et al. 2017](https://doi.org/10.1038/ng.3774)). Germline findings in a tumour–normal pair need their own consent and reporting pathway.

### 3.4 Liquid biopsy

Tumour DNA circulates in plasma (ctDNA), often below 1% of cell-free DNA. Three families of methods:

- **Targeted mutation detection** with error suppression: CAPP-Seq ([Newman et al. 2014](https://doi.org/10.1038/nm.3519)) with unique molecular identifiers and consensus reads.
- **Fragmentomics**: fragment-size and position patterns genome-wide, as in DELFI ([Cristiano et al. 2019](https://doi.org/10.1038/s41586-019-1272-6)).
- **Methylation** of cfDNA, which also reveals tissue of origin (see [DNA methylation](../dna-methylation/#33-reference-atlases-and-cfdna)).

Sequence matched white blood cells to remove clonal haematopoiesis variants, which otherwise look like tumour mutations in plasma.

## 4. Future directions (2024–2026)

- Long-read tumour genomes with phased methylation and complex SVs resolved in one assay.
- Tumour-only calling that uses population pangenomes to remove germline variants without a matched normal.
- Minimal residual disease tests built from a patient's own tumour WGS.
- Signature catalogues from Asian cohorts, where exposures such as aristolochic acid differ from European cohorts.

## 5. Bridge to statistical genetics

Germline variants shape somatic evolution: inherited risk alleles (*BRCA1/2*, Lynch syndrome genes) change signatures, and germline polygenic scores for cancer risk are now combined with screening. Somatic calling also depends on the germline: a population-matched panel of normals removes more ancestry-specific germline variants from tumour-only calls.
