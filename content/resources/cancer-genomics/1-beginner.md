---
title: "1. Beginner"
linkTitle: "Beginner"
weight: 1
math: true
---

## 1.1 What is measured

{{< figure src="images/guide/g9_overview.jpg" caption="**Fig. 9.1 | Tumour–normal sequencing, clonal evolution and liquid biopsy.** **a**, A tumour biopsy mixes tumour, stromal and immune cells (purity) and is sequenced together with a matched normal blood sample; somatic mutations are specific to the tumour, whereas germline variants are inherited and present in both. **b**, Truncal mutations arise in the founding clone and are present in every tumour cell; subclonal mutations mark later branches. **c**, Circulating tumour DNA (ctDNA; red) is a small fraction of the cell-free DNA in plasma." >}}

A **somatic** variant is present in tumour cells but absent from the person's normal tissue. Sequencing a tumour and a matched normal (usually blood) and subtracting is the standard design. Three numbers shape every somatic call:

- **Purity** $p$: the fraction of cells in the sample that are tumour.
- **Copy number** $CN_t$ of the locus in tumour cells (2 in a diploid region).
- **Multiplicity** $m$: how many of those copies carry the mutation.

## 1.2 Worked example: expected VAF and cancer cell fraction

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

## 1.3 Worked example: can we detect it? (depth and power)

A caller needs, say, at least 3 reads with the alternate allele. With a true VAF of 0.10, the number of ALT reads at depth $n$ is binomial, so

| Depth | P(≥ 3 ALT reads), VAF 0.10 | VAF 0.05 |
|---|---|---|
| 30× | 0.59 | 0.19 |
| 60× | 0.95 | 0.58 |
| 100× | 1.00 | 0.88 |

At purity 0.2, a clonal heterozygous mutation has VAF 0.10, so a 30× tumour genome misses four in ten of them. Tumour depth should be chosen from the expected purity and the smallest clone you care about.

## 1.4 Worked example: reading copy number from logR and BAF

Copy-number callers use two signals over germline heterozygous SNPs: **logR** (total depth relative to normal) and **BAF** (fraction of reads carrying the B allele). At purity 0.6:

- **Single-copy loss** ($CN_t = 1$): total copies $0.6 \times 1 + 0.4 \times 2 = 1.4$, so logR $= \log_2(1.4/2) = -0.51$; the retained allele has BAF $= (0.6 + 0.4)/1.4 = 0.71$, so heterozygous SNPs split into bands at 0.29 and 0.71.
- **Copy-neutral LOH** ($CN_t = 2$, both copies from one parent): logR $= 0$, but BAF splits to 0.20 and 0.80, because only the normal cells still carry the lost allele.
- **Gain to 4 copies**: a mutation's VAF depends on how many copies carry it: $m = 1, 2, 3$ give 0.19, 0.38, 0.56. Mutations on 2 of 4 copies arose before the gain; those on 1 copy arose after it. This is how mutations are timed against copy-number events ([Gerstung et al. 2020](https://doi.org/10.1038/s41586-019-1907-7)).

ASCAT, FACETS and PURPLE fit purity and ploidy so that all segments land on integer copy numbers at once.

## 1.5 Mutational signatures

Each single-base substitution is classified by its change (C>A, C>G, C>T, T>A, T>C, T>G) and the two flanking bases: $6 \times 4 \times 4 = 96$ classes. A tumour's 96-class count vector is modelled as a non-negative mixture of signatures,

$$
M \approx S \cdot E,
$$

where $S$ holds the signatures (96 × k) and $E$ the exposures (k × tumours). Signatures point to causes: SBS1 cell-division clock (C>T at CpG; Fig. 9.2b), SBS4 tobacco, SBS7 ultraviolet light, SBS3 homologous-recombination deficiency, SBS22 aristolochic acid, which is widespread in liver cancers in Taiwan and elsewhere in Asia through herbal remedies ([Ng et al. 2017](https://doi.org/10.1126/scitranslmed.aan6446)).

> **Worked example: fitting exposures.** Use three channels to keep the arithmetic small. Signature S1 = (0.7, 0.2, 0.1) and S2 = (0.1, 0.3, 0.6). A tumour has counts (40, 25, 35). Solving $40 = 0.7a + 0.1b$ and $35 = 0.1a + 0.6b$ gives $a = 50$, $b = 50$; the middle channel checks: $0.2 \times 50 + 0.3 \times 50 = 25$. With 96 channels and many signatures, the same problem is solved by non-negative least squares, and with too few mutations (under a few hundred) exposures become unstable: restrict the fit to signatures plausible for the tissue.

## 1.6 Tumour mutational burden

TMB is mutations per megabase of sequence examined. A panel covering 1.1 Mb with 12 qualifying mutations gives $12/1.1 = 10.9$ mutations/Mb, above the 10 mutations/Mb threshold used for pembrolizumab in TMB-high solid tumours ([Marabelle et al. 2020](https://doi.org/10.1016/S1470-2045%2820%2930445-9)). TMB is not comparable across panels without calibration: footprint, germline filtering and which variants count all change it.

## 1.7 Public datasets for practice

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| SEQC2 HCC1395 tumour and HCC1395BL normal | BioProject PRJNA489865; data and truth sets at `ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG` | Breast cancer cell line and a matched B-lymphoblastoid line, sequenced by several centres as WGS, WES and panels; truth release v1.2.1 lists 39,447 SNVs and 1,625 indels (counted from the VCFs, December 2026) | WES BAMs 3.4–35 GB each; WGS BAMs 60–110 GB; truth VCFs under 5 MB | Benchmarking somatic SNV/indel callers and filters |
| GIAB HG008 (and HG009) | `ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data_somatic/HG008` | Pancreatic cancer cell line with matched normal tissue; multi-technology data and ongoing somatic benchmark work (see the `README_HG008.md` in that directory) | Tens to hundreds of GB; choose a sub-directory | Tumour–normal benchmarking beyond short reads |
| TCGA-BRCA, PanCancer Atlas | cBioPortal study `brca_tcga_pan_can_atlas_2018` | 1,066 breast tumours in the sequenced sample list, with mutation, copy-number and clinical data | Queried through the API; no download | Cohort-level mutation frequencies |
| GDC open-access somatic data | `api.gdc.cancer.gov` (data release 46.0, 10 August 2026, from the `/status` endpoint) | Masked somatic mutation (MAF) files for TCGA and other programmes | Per file, megabytes | Building your own mutation catalogue per cancer type |
| SigProfiler example catalogue | `Samples_SBS.txt`, shipped inside the SigProfilerExtractor Python package | 21 breast cancer genomes × 96 substitution classes (the file also exists as `21_breast_WGS_substitutions.mat`) | Under 100 kB | Signature refitting and extraction in minutes |
