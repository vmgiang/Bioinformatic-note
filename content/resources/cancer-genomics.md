---
title: "9. Cancer genomics"
linkTitle: "9. Cancer genomics"
weight: 9
math: true
---

Somatic variants, tumour purity and copy number, mutational signatures, clonal evolution, actionability and liquid biopsy.

## 1. Beginner

### 1.1 What is measured

{{< figure src="images/guide/g9_overview.jpg" caption="**Fig. 9.1 | Tumour–normal sequencing, clonal evolution and liquid biopsy.** **a**, A tumour biopsy mixes tumour, stromal and immune cells (purity) and is sequenced together with a matched normal blood sample; somatic mutations are specific to the tumour, whereas germline variants are inherited and present in both. **b**, Truncal mutations arise in the founding clone and are present in every tumour cell; subclonal mutations mark later branches. **c**, Circulating tumour DNA (ctDNA; red) is a small fraction of the cell-free DNA in plasma. Created in BioRender." >}}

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

{{< figure src="images/guide/g9_vaf_sig.png" caption="**Fig. 9.2 | Variant allele fractions and a mutational signature.** **a**, Variant allele fractions (VAF) of 1,200 clonal and 600 subclonal (cancer cell fraction 0.4) heterozygous mutations in a diploid tumour of purity 0.6; dashed lines, expected VAFs of 0.30 (clonal) and 0.12 (subclonal). **b**, 96-channel substitution profile dominated by C>T changes at CpG contexts, the shape of the clock-like signature SBS1. Data are simulated and are not taken from COSMIC." >}}

The clonal peak also estimates purity: in a diploid region, $p = 2 \times \mathrm{VAF}_{\text{clonal}} = 0.6$. Copy-number callers do the same jointly across the genome.

### 1.3 Worked example: can we detect it? (depth and power)

A caller needs, say, at least 3 reads with the alternate allele. With a true VAF of 0.10, the number of ALT reads at depth $n$ is binomial, so

| Depth | P(≥ 3 ALT reads), VAF 0.10 | VAF 0.05 |
|---|---|---|
| 30× | 0.59 | 0.19 |
| 60× | 0.95 | 0.58 |
| 100× | 1.00 | 0.88 |

At purity 0.2, a clonal heterozygous mutation has VAF 0.10, so a 30× tumour genome misses four in ten of them. Tumour depth should be chosen from the expected purity and the smallest clone you care about.

### 1.4 Worked example: reading copy number from logR and BAF

Copy-number callers use two signals over germline heterozygous SNPs: **logR** (total depth relative to normal) and **BAF** (fraction of reads carrying the B allele). At purity 0.6:

- **Single-copy loss** ($CN_t = 1$): total copies $0.6 \times 1 + 0.4 \times 2 = 1.4$, so logR $= \log_2(1.4/2) = -0.51$; the retained allele has BAF $= (0.6 + 0.4)/1.4 = 0.71$, so heterozygous SNPs split into bands at 0.29 and 0.71.
- **Copy-neutral LOH** ($CN_t = 2$, both copies from one parent): logR $= 0$, but BAF splits to 0.20 and 0.80, because only the normal cells still carry the lost allele.
- **Gain to 4 copies**: a mutation's VAF depends on how many copies carry it: $m = 1, 2, 3$ give 0.19, 0.38, 0.56. Mutations on 2 of 4 copies arose before the gain; those on 1 copy arose after it. This is how mutations are timed against copy-number events ([Gerstung et al. 2020](https://doi.org/10.1038/s41586-019-1907-7)).

ASCAT, FACETS and PURPLE fit purity and ploidy so that all segments land on integer copy numbers at once.

### 1.5 Mutational signatures

Each single-base substitution is classified by its change (C>A, C>G, C>T, T>A, T>C, T>G) and the two flanking bases: $6 \times 4 \times 4 = 96$ classes. A tumour's 96-class count vector is modelled as a non-negative mixture of signatures,

$$
M \approx S \cdot E,
$$

where $S$ holds the signatures (96 × k) and $E$ the exposures (k × tumours). Signatures point to causes: SBS1 cell-division clock (C>T at CpG; Fig. 9.2b), SBS4 tobacco, SBS7 ultraviolet light, SBS3 homologous-recombination deficiency, SBS22 aristolochic acid, which is widespread in liver cancers in Taiwan and elsewhere in Asia through herbal remedies ([Ng et al. 2017](https://doi.org/10.1126/scitranslmed.aan6446)).

> **Worked example: fitting exposures.** Use three channels to keep the arithmetic small. Signature S1 = (0.7, 0.2, 0.1) and S2 = (0.1, 0.3, 0.6). A tumour has counts (40, 25, 35). Solving $40 = 0.7a + 0.1b$ and $35 = 0.1a + 0.6b$ gives $a = 50$, $b = 50$; the middle channel checks: $0.2 \times 50 + 0.3 \times 50 = 25$. With 96 channels and many signatures, the same problem is solved by non-negative least squares, and with too few mutations (under a few hundred) exposures become unstable: restrict the fit to signatures plausible for the tissue.

### 1.6 Tumour mutational burden

TMB is mutations per megabase of sequence examined. A panel covering 1.1 Mb with 12 qualifying mutations gives $12/1.1 = 10.9$ mutations/Mb, above the 10 mutations/Mb threshold used for pembrolizumab in TMB-high solid tumours ([Marabelle et al. 2020](https://doi.org/10.1016/S1470-2045%2820%2930445-9)). TMB is not comparable across panels without calibration: footprint, germline filtering and which variants count all change it.

## 2. Intermediate: the workflow

{{< figure src="images/guide/g9_workflow.png" caption="**Fig. 9.3 | A tumour–normal analysis workflow.** Tumour and normal reads are aligned, deduplicated and recalibrated together (nf-core/sarek). SNVs and indels (Mutect2 with a panel of normals and a germline resource), structural variants (GRIDSS2, Manta) and copy number, purity and ploidy (ASCAT, FACETS, PURPLE) are called separately. They meet again in mutational signatures (SigProfiler; COSMIC v3.5), clonality (cancer cell fractions from VAF and copy number; PyClone-VI) and annotation (VEP), ending in clinical tiers (OncoKB, CIViC; AMP/ASCO/CAP). Schematic." >}}

| Step | Tools | Notes |
|---|---|---|
| Pipeline | nf-core/sarek ([Hanssen et al. 2024](https://doi.org/10.1093/nargab/lqae031)) | Germline and somatic, WGS/WES/panels |
| SNV/indel | Mutect2 with a panel of normals and a germline resource; Strelka2 ([Kim et al. 2018](https://doi.org/10.1038/s41592-018-0051-x)) | Strelka2 has had few recent releases |
| SV | GRIDSS2 ([Cameron et al. 2021](https://doi.org/10.1186/s13059-021-02423-x)), Manta | |
| Copy number and purity | ASCAT ([Van Loo et al. 2010](https://doi.org/10.1073/pnas.1009843107)), FACETS ([Shen and Seshan 2016](https://doi.org/10.1093/nar/gkw520)), PURPLE ([Priestley et al. 2019](https://doi.org/10.1038/s41586-019-1689-y)) | Fit purity and ploidy jointly |
| Signatures | SigProfiler, against COSMIC ([Alexandrov et al. 2020](https://doi.org/10.1038/s41586-020-1943-3)) | COSMIC v3.5 is current (2025) |
| HRD | HRDetect ([Davies et al. 2017](https://doi.org/10.1038/nm.4292)), CHORD | Combine SBS3, deletions at microhomology and rearrangement signatures |
| Truth sets | SEQC2 HCC1395 ([Fang et al. 2021](https://doi.org/10.1038/s41587-021-00993-6)); GIAB HG008 tumour–normal | Benchmark before deploying |

**Filters that matter.** A panel of normals (PoN) removes recurrent artefacts and common germline variants; a germline resource (gnomAD) supplies the prior that a variant is inherited; orientation-bias filters remove FFPE (C>T) and oxidation (G>T) artefacts; contamination estimates (GATK CalculateContamination) adjust for cross-sample DNA.

**Pitfalls.**

- Tumour-in-normal contamination (common in leukaemia and when "normal" tissue is adjacent) removes true calls.
- Clonal haematopoiesis puts somatic mutations (*DNMT3A*, *TET2*) in the "normal" blood.
- Tumour-only sequencing leaves rare germline variants in the call set, more so for ancestries underrepresented in gnomAD.
- A purity/ploidy fit can land on a wrong solution with all copy numbers doubled; check it against the VAF of clonal mutations.

## 3. Advanced

### 3.1 Calling across technologies

DeepSomatic ([Park et al. 2025](https://doi.org/10.1038/s41587-025-02839-x)) extends DeepVariant to tumour–normal and tumour-only calling on Illumina, PacBio and ONT data, including FFPE. Rankings of somatic callers depend on purity, depth and region; benchmark on a truth set close to your samples. Calling on CHM13 reduces false-positive somatic SVs in regions that GRCh38 represents badly.

### 3.2 Clonal evolution

Cluster mutations by CCF to infer clones (PyClone-VI, [Gillis and Roth 2020](https://doi.org/10.1186/s12859-020-03919-2)), then order clones into a tree using the pigeonhole rule: a child clone's CCF cannot exceed its parent's, and two sibling clones' CCFs cannot sum to more than their parent's. Multi-region sequencing, as in TRACERx ([Jamal-Hanjani et al. 2017](https://doi.org/10.1056/NEJMoa1616288)), separates mutations shared by all regions (truncal) from regional ones. Pan-cancer whole genomes: PCAWG ([2020](https://doi.org/10.1038/s41586-020-1969-6)); timing of driver mutations and whole-genome doubling across PCAWG: [Gerstung et al. 2020](https://doi.org/10.1038/s41586-019-1907-7).

### 3.3 Actionability

Variants are tiered by clinical evidence using the AMP/ASCO/CAP guideline ([Li et al. 2017](https://doi.org/10.1016/j.jmoldx.2016.10.002)): tier I strong clinical significance, II potential, III unknown, IV benign or likely benign. Evidence comes from OncoKB ([Chakravarty et al. 2017](https://doi.org/10.1200/PO.17.00011)) and CIViC ([Griffith et al. 2017](https://doi.org/10.1038/ng.3774)). Germline findings in a tumour–normal pair need their own consent and reporting pathway.

### 3.4 Liquid biopsy

Tumour DNA circulates in plasma (ctDNA), often below 1% of cell-free DNA. Three families of methods:

- **Targeted mutation detection** with error suppression: CAPP-Seq ([Newman et al. 2014](https://doi.org/10.1038/nm.3519)) with unique molecular identifiers and consensus reads.
- **Fragmentomics**: fragment-size and position patterns genome-wide, as in DELFI ([Cristiano et al. 2019](https://doi.org/10.1038/s41586-019-1272-6)).
- **Methylation** of cfDNA, which also reveals tissue of origin (see [DNA methylation](../dna-methylation/#34-reference-atlases-and-cfdna)).

> **Worked example: why minimal residual disease tests track many mutations.** 10 ng of cfDNA holds about $10\,\text{ng} / 3.3\,\text{pg} \approx 3{,}000$ haploid genome copies. At a tumour fraction of 0.1%, a heterozygous mutation is present on about $3000 \times 0.001 \times 0.5 = 1.5$ molecules, so with Poisson sampling there is a $e^{-1.5} = 22\%$ chance that not a single mutant molecule is in the tube, whatever the sequencing depth. Tracking 20 patient-specific mutations raises the expected count to 30 molecules and makes a complete miss essentially impossible. This is the logic of tumour-informed assays ([Reinert et al. 2019](https://doi.org/10.1001/jamaoncol.2019.0528)) and of integrating thousands of mutations genome-wide ([Zviran et al. 2020](https://doi.org/10.1038/s41591-020-0915-3)).

Sequence matched white blood cells to remove clonal haematopoiesis variants, which otherwise look like tumour mutations in plasma ([Razavi et al. 2019](https://doi.org/10.1038/s41591-019-0652-7)).

## 4. Future directions (2024–2026)

- Long-read tumour genomes with phased methylation and complex SVs resolved in one assay.
- Tumour-only calling that uses population pangenomes to remove germline variants without a matched normal.
- Minimal residual disease tests built from a patient's own tumour WGS.
- Signature catalogues from Asian cohorts, where exposures such as aristolochic acid differ from European cohorts.

## 5. Bridge to statistical genetics

Germline variants shape somatic evolution: inherited risk alleles (*BRCA1/2*, Lynch syndrome genes) change signatures, and germline polygenic scores for cancer risk are now combined with screening. Somatic calling also depends on the germline: a population-matched panel of normals removes more ancestry-specific germline variants from tumour-only calls, which is one practical reason for Vietnamese and other Asian reference panels (see [Asian and Vietnamese reference data](../genetic-variation/#39-asian-and-vietnamese-reference-data)).

## 6. Exercises

<details>
<summary>1. Purity 0.4, diploid region. What VAF do you expect for a clonal heterozygous mutation, and for one with CCF 0.5?</summary>

Clonal: $0.4/(0.8 + 1.2) = 0.20$. CCF 0.5: 0.10.
</details>

<details>
<summary>2. A segment has logR ≈ 0 and BAF bands at 0.25 and 0.75 in a tumour of purity 0.5. What is it?</summary>

Copy-neutral LOH: no change in total copies, but only normal cells keep both alleles, so BAF = 0.5 × 1 / 2 = 0.25 for the lost allele.
</details>

<details>
<summary>3. Why might a tumour-only panel report higher TMB for a Vietnamese patient than a tumour–normal assay would?</summary>

Rare germline variants not in the population databases used for filtering are counted as somatic. Fewer Vietnamese genomes in those databases means more such variants slip through.
</details>

<details>
<summary>4. Two subclones have CCF 0.6 and 0.5. Can they be siblings under the same clonal parent with CCF 1.0?</summary>

No: siblings must sum to at most their parent's CCF, and 0.6 + 0.5 = 1.1. One must descend from the other.
</details>
