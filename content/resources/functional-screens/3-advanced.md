---
title: "3. Advanced"
linkTitle: "Advanced"
weight: 3
math: true
---

## 3.1 Gene-level models, benchmarks and DepMap

**MAGeCK** ([Li et al. 2014](https://doi.org/10.1186/s13059-014-0554-4)) models guide counts with a negative binomial and aggregates by robust rank aggregation (RRA); the MLE module fits a design matrix and returns a $\beta$ score per gene and condition ([Li et al. 2015](https://doi.org/10.1186/s13059-015-0843-6)). The worked RRA example is in the [single-cell chapter](../../single-cell/3-advanced/#36-pooled-crispr-screens-with-a-bulk-readout-mageck).

**Run it (MAGeCK MLE, command line, not executed to completion here).** The design matrix has one row per sample and one column per coefficient: a `baseline` column of ones shared by all samples, then one column per condition that is 1 for the samples it applies to. The matrix below ships with the MAGeCK demos and fits a shared baseline plus a separate $\beta$ for the final HL60 and final KBM7 samples relative to their initial samples:

```bash
# designmat.txt (tab-separated), from the MAGeCK demo5 folder
# Samples        baseline  HL60_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE  KBM7
# HL60.initial   1         0                                        0
# KBM7.initial   1         0                                        0
# HL60.final     1         1                                        0
# KBM7.final     1         0                                        1
mageck mle -k leukemia.new.csv -d designmat.txt -n beta_leukemia --permutation-round 2
```

The command is the one in the MAGeCK demo scripts. It was started on the 73,151-guide table (the `leukemia.new.csv` file of section 2.6) and stopped after about 25 minutes on the shared 2-core machine, still inside its permutation rounds, so no output is reported; budget well over 10 minutes and use `--threads` or a smaller `--permutation-round` for a first look.


**BAGEL2** ([Kim and Hart 2021](https://doi.org/10.1186/s13073-020-00809-3)) keeps the supervised Bayes-factor idea but widens the dynamic range of Bayes factors so that tumour suppressors (genes whose loss *enhances* growth) can be detected, adds a multi-target correction for guides with off-target sites, and cross-validates about ten times faster than the earlier bootstrap. Its authors present it as the new state of the art for CRISPR knockout fitness screens; the evidence is their own benchmark on the reference sets, so repeat that comparison on your data.

**Reference-set precision from a real BAGEL2 run (Python, executed).** Section 2.5 argued that precision measured on balanced reference sets overstates precision among new hits. Using the HAP1 Bayes factors from section 2.6, the true-positive and false-positive rates at a Bayes factor above 0 give the genome-wide precision for an assumed essential fraction $\pi$:

```python
import pandas as pd
bf  = pd.read_csv("hap1-t18.bf", sep="\t").set_index("GENE")["BF"]
ceg = set(pd.read_csv("CEGv2.txt", sep="\t")["GENE"]); neg = set(pd.read_csv("NEGv1.txt", sep="\t")["GENE"])
tpr = (bf[bf.index.isin(ceg)] > 0).mean()        # 0.961 of 646 reference essential genes
fpr = (bf[bf.index.isin(neg)] > 0).mean()        # 0.0075 of 797 reference non-essential genes
for pi in (0.5, 0.10, 0.05):                     # essential fraction of the tested genes
    print(pi, round(tpr * pi / (tpr * pi + fpr * (1 - pi)), 3))   # 0.992, 0.934, 0.87
```

With this screen the precision is 0.992 on the balanced reference sets, 0.934 if 10% of tested genes are truly essential and 0.870 if 5% are. The fall follows the same arithmetic as the illustrative example in section 2.5, but this screen separates the two sets far better than the numbers used there.


**CRISPRcleanR** ([Iorio et al. 2018](https://doi.org/10.1186/s12864-018-4989-y)) corrects gene-independent responses without external copy-number data. **CERES** ([Meyers et al. 2017](https://doi.org/10.1038/ng.3984)) models guide activity and copy number jointly to remove the copy-number effect first described by [Aguirre et al. 2016](https://doi.org/10.1158/2159-8290.CD-16-0154). **JACKS** ([Allen et al. 2019](https://doi.org/10.1101/gr.238923.118)) jointly estimates guide efficacy across screens. **drugZ** ([Colic et al. 2019](https://doi.org/10.1186/s13073-019-0665-3)) is designed for chemogenetic (drug–gene) interactions.

**Chronos** ([Dempster et al. 2021](https://doi.org/10.1186/s13059-021-02540-7)) models the cell population itself: counts at each time point arise from exponential growth whose rate is changed by the knockout, with guide efficacy, library composition and copy number as nuisance terms. In the authors' tests on two pan-cancer datasets and one longitudinal screen it generally separated controls and associated with biomarkers better than competitors, especially with longitudinal data, and showed the lowest copy-number and screen-quality bias of the methods compared. DepMap releases report Chronos gene-effect scores, on a scale where 0 is the median non-essential and −1 the median common-essential gene (the portal's convention; check the release notes). A gene effect near −0.5 therefore means "about half the growth defect of a typical core-essential gene" and should not be read as "half of cells die". Pan-cancer dependency maps: [Tsherniak et al. 2017](https://doi.org/10.1016/j.cell.2017.06.010).

**Benchmark lesson.** Rankings among these methods depend on the controls used, on whether time-course data exist and on screen quality. No single model wins everywhere; for a new dataset report at least two and the reference-set recovery of each.

## 3.2 CRISPRi and CRISPRa

dCas9 fused to the KRAB domain represses transcription when the guide targets roughly the region around the transcription start site (TSS); dCas9 fused to activator domains raises it when the guide sits upstream of the TSS ([Gilbert et al. 2014](https://doi.org/10.1016/j.cell.2014.09.029)). Compact, high-activity second-generation libraries followed ([Horlbeck et al. 2016](https://doi.org/10.7554/eLife.19760)) and so did optimised libraries ([Sanson et al. 2018](https://doi.org/10.1038/s41467-018-07901-8)). Analysis is the same as for knockout (MAGeCK, BAGEL2), with two differences: the artefact is TSS annotation (the wrong TSS in the library means the guide misses), and there is no copy-number cutting effect. CRISPRa gives *gain-of-function* hits that knockout cannot, for example genes whose over-expression confers drug resistance.

## 3.3 Base-editing and prime-editing screens

Cutting reveals whether a *gene* matters; it says little about a single amino acid. **Base editors** make C→T (cytosine base editors, [Komor et al. 2016](https://doi.org/10.1038/nature17946)) or A→G changes inside a short window of the protospacer without a double-strand break. **Prime editors** copy a template carried on a pegRNA and can write all single-nucleotide substitutions and small insertions or deletions ([Anzalone et al. 2019](https://doi.org/10.1038/s41586-019-1711-4)).

| Property | Base editing | Prime editing |
|---|---|---|
| Variants reachable | Transitions (C→T, A→G) in an editing window | All 12 substitutions plus small indels |
| Efficiency | Usually higher | Usually lower, more variable |
| Main problem | Bystander edits in the window (several bases changed by one guide) | pegRNA design and low efficiency |
| Typical use | Missense and splice-site tiling of many genes | Defined variants where base editing cannot reach |

Pooled base-editing screens interpreted variants in their native genomic context ([Hanna et al. 2021](https://doi.org/10.1016/j.cell.2021.01.012); DNA-damage-response genes: [Cuella-Martin et al. 2021](https://doi.org/10.1016/j.cell.2021.01.041)). Prime editing has been used for saturation-style variant interpretation ([Erwood et al. 2022](https://doi.org/10.1038/s41587-021-01201-1)), and a combined base- and prime-editing scan of *EGFR* installed tens of thousands of variants and tested their effect on tumorigenesis and kinase-inhibitor response ([Belli et al. 2024](https://doi.org/10.1038/s41587-024-02439-1)). A methods overview is in [Cooper et al. 2024](https://doi.org/10.1016/j.crmeth.2024.100776).

**Analysis.** The guide count is a *proxy* for the edit: one guide may produce several edits, or none. Always (1) confirm editing by sequencing the target in a sample of cells, (2) include splice-site guides (expected loss-of-function) and synonymous or non-coding guides (expected neutral) as controls, and (3) model the LFC of each guide by the expected set of edits it makes, or sequence the edited allele directly. Treat a score derived from one guide as a hypothesis until a second guide or an orthogonal assay agrees.

## 3.4 Saturation genome editing

SGE writes *every* possible single-nucleotide variant of a region into the endogenous locus by homology-directed repair, in a cell line where the gene is required for growth ([Findlay et al. 2014](https://doi.org/10.1038/nature13695)). The landmark application assayed 96.5% of all possible single-nucleotide variants in 13 exons of *BRCA1* that encode the RING and BRCT domains ([Findlay et al. 2018](https://doi.org/10.1038/s41586-018-0461-z)). The function scores of nearly 4,000 variants were bimodal and almost perfectly concordant with established assessments of pathogenicity; they identified more than 400 non-functional missense variants and around 300 variants that disrupt expression, which a protein-level assay would miss. The cell line is HAP1 and the readout is the change in each variant's frequency while cells grow (the paper's methods give the exact time points).

Later work extended the approach to other genes:

- *BRCA2*: saturation genome editing-based clinical classification of variants ([Sahu et al. 2025](https://doi.org/10.1038/s41586-024-08349-1)).
- *RAD51C*: 9,188 variants including more than 99.5% of possible coding single-nucleotide changes, classified by Gaussian mixture modelling with more than 99.9% accuracy against clinical truth sets, and evidence that some missense variants deplete more slowly (hypomorphs) ([Olvera-León et al. 2024](https://doi.org/10.1016/j.cell.2024.08.039)).
- *BAP1*: 18,108 variants, 6,196 of them with abnormal function, with a classifier of more than 98% sensitivity and specificity, and a link between disruptive germline variants and circulating IGF-1 in a large population cohort ([Waters et al. 2024](https://doi.org/10.1038/s41588-024-01799-3)).
- *VHL*: the functional spectrum of pathogenic alleles ([Buckley et al. 2024](https://doi.org/10.1038/s41588-024-01800-z)).

**Limits.** SGE reports what the cell line can show. A loss-of-function (growth) assay cannot score gain-of-function or dominant-negative effects, tissue-specific roles, or variants whose phenotype is not fitness. It does include splicing and RNA-level effects because the edit is in the genome, which is a strength of the method.

## 3.5 From function scores to ACMG evidence: OddsPath

The ACMG/AMP guidelines ([Richards et al. 2015](https://doi.org/10.1038/gim.2015.30)) give functional evidence two codes, **PS3** (well-established assay shows abnormal function) and **BS3** (shows normal function), but not how to judge an assay. The ClinGen Sequence Variant Interpretation group's recommendations ([Brnich et al. 2019](https://doi.org/10.1186/s13073-019-0690-2), Genome Medicine 2020;12:3) add a four-step framework: define the disease mechanism, evaluate the class of assay, evaluate the specific assay's validity, apply evidence to the variant. They also found that **at least 11 total pathogenic and benign control variants** are needed to reach *moderate* evidence without rigorous statistical analysis.

The statistical route computes the **odds of pathogenicity**. Take a set of controls already classified by other evidence. Let $P_1$ be the proportion pathogenic in that set (the prior). Let $P_2$ be the proportion pathogenic among the controls the assay calls *abnormal* (or *normal*). Then

$$
\mathrm{OddsPath} = \frac{P_2\,(1-P_1)}{(1-P_2)\,P_1}.
$$

The Brnich thresholds, reproduced from their Table 3:

| OddsPath | Evidence |
|---|---|
| greater than 350 | PS3 very strong |
| greater than 18.7 | PS3 (strong) |
| greater than 4.3 | PS3 moderate |
| greater than 2.1 | PS3 supporting |
| 0.48 to 2.1 | Indeterminate |
| less than 0.48 | BS3 supporting |
| less than 0.23 | BS3 moderate |
| less than 0.053 | BS3 (strong) |

> **Worked example: OddsPath from a calibration set.** (illustrative numbers) 100 pathogenic or likely pathogenic and 100 benign or likely benign variants were classified without functional data, so $P_1 = 0.5$. After applying the function-score cut-offs: of the 98 variants called *abnormal*, 95 are pathogenic and 3 benign; of the 102 called *normal*, 5 are pathogenic and 97 benign.
>
> - Abnormal group: $P_2 = 95/98 = 0.969$. $\mathrm{OddsPath} = \dfrac{0.969 \times 0.5}{0.031 \times 0.5} = 31.7$, above 18.7: **PS3 at strong strength**.
> - Normal group: $P_2 = 5/102 = 0.049$. $\mathrm{OddsPath} = \dfrac{0.049 \times 0.5}{0.951 \times 0.5} = 0.0515$, just below 0.053: **BS3 at strong strength**.
>
> A previously uncertain variant whose score is abnormal now carries PS3. In the point system of [Tavtigian et al. 2020](https://doi.org/10.1002/humu.24088) (supporting 1, moderate 2, strong 4, very strong 8 points; 6 to 9 points likely pathogenic, 0 to 5 uncertain), PS3 strong contributes 4 points. With 2 further points from other evidence the total is 6 (likely pathogenic); without the functional result it is 2 (uncertain). The Bayesian framework behind these thresholds is in [Tavtigian et al. 2018](https://doi.org/10.1038/gim.2017.210).
>
> **Cautions.** (1) The cut-offs must not be tuned on the same controls that are then used to estimate OddsPath; use cross-validation or a hold-out. (2) Brnich et al. add one misclassified variant to each group so that probabilities never reach 0 or 1, which lowers OddsPath for small control sets; the example above ignores this because the sets are large. (3) Intermediate scores are left out of the calculation and the variants stay indeterminate. (4) The assay must match the disease mechanism: a loss-of-function assay applies only to loss-of-function disease.

Systematic integration of calibrated multiplexed functional data resolved variants of uncertain significance in *BRCA1*, *TP53* and *PTEN* ([Fayer et al. 2021](https://doi.org/10.1016/j.ajhg.2021.11.001)); recommendations for collecting and using such data are in [Gelman et al. 2019](https://doi.org/10.1186/s13073-019-0698-7). The scale of the problem is set out by [Fowler et al. 2023](https://doi.org/10.1016/j.ajhg.2023.11.005).

Fig. 17.2 follows the same numbers from scores to points.

{{< figure src="images/guide/g17_oddspath.png" caption="**Fig. 17.2 | From an assay's function scores to ACMG functional evidence.** Worked example of section 3.5: classified control variants set the prior (*P*₁ = 0.5), the assay splits them into abnormal and normal calls, and the proportion pathogenic in each group (*P*₂) gives the odds of pathogenicity. OddsPath 31.7 exceeds 18.7 (PS3 at strong strength); 0.0515 is below 0.053 (BS3 at strong strength). In the point system, PS3 strong adds 4 points, enough to move a variant with 2 other points to likely pathogenic. Schematic with values from the example." >}}

## 3.6 Deep mutational scanning pipelines

DMS ([Fowler and Fields 2014](https://doi.org/10.1038/nmeth.3027)) expresses a library of variants of one protein (or domain) and selects on a function: growth, binding by display methods, or abundance. VAMP-seq measures abundance by fluorescence-sorting cells into bins by the level of a fusion tag ([Matreyek et al. 2018](https://doi.org/10.1038/s41588-018-0122-z), applied to *PTEN* and *TPMT*). A framework combining measurements with imputation of missing variants maps missense variants exhaustively ([Weile et al. 2017](https://doi.org/10.15252/msb.20177908)).

Two widely used analysis tools:

- **Enrich2** ([Rubin et al. 2017](https://doi.org/10.1186/s13059-017-1272-5)) scores variants by regression over multiple time points and combines replicates in a hierarchical model, giving a score and a standard error per variant.
- **DiMSum** ([Faure et al. 2020](https://doi.org/10.1186/s13059-020-02091-3)) is a full pipeline from FASTQ to scores, with an error model that accounts for sources of noise beyond counting error and diagnostics for common experimental problems.

A 2025 review compares 12 scoring tools by statistical approach, supported designs and assumptions ([Çubuk et al. 2025](https://doi.org/10.1038/s44320-025-00137-x)). Repositories: MaveDB (Section 1.2).

**Practical rules.** Count each variant from several independent codons or barcodes where possible; use at least two replicates; standardise the score scale (wild type at one anchor and null-like variants such as nonsense at the other, as in Section 1.5); filter variants with low input counts; and record the filter in the methods.

**Read a MaveDB score set (Python, executed).** Synonymous variants have a median score of 1.0 in this set, so values near 1 are wild-type-like and low values are loss of function (the score-set page on MaveDB defines the scale); the table also gives a standard error per variant.

```python
import pandas as pd
urn = "urn:mavedb:00000001-a-1"                       # UBE2I DMS, Weile et al. 2017
s = pd.read_csv(f"https://api.mavedb.org/api/v1/score-sets/{urn}/scores")   # accession, hgvs_pro, score, sd, se, ...
syn = s["hgvs_pro"].str.endswith("=")                 # synonymous variants, e.g. p.Ala5=
mis = s[~syn]
print(len(s), syn.sum(), s.loc[syn, "score"].median(), round(mis["score"].median(), 3))
print(round((mis["score"] < 0.5).mean(), 3), round((mis["score"] + 1.96 * mis["se"] < 0.5).mean(), 3))
# 3180 159 1.0 0.368  | 0.589 of missense variants score below 0.5; 0.479 are below 0.5 even at the upper 95% bound
```

The second proportion is the one to report: it counts only variants whose loss of function is distinguishable from the 0.5 cut-off given their error.

**Enrich2 and DiMSum (command line, not executed here).** Enrich2 ([Rubin et al. 2017](https://doi.org/10.1186/s13059-017-1272-5)) is on PyPI (version 2.0.2 in December 2026); its example repository holds FASTQ files, a barcode map and a JSON configuration with relative paths, so run it from inside the repository. The example's README gives an expected run time of about 5 minutes.

```bash
pip install enrich2
git clone --depth 1 https://github.com/FowlerLab/Enrich2-Example && cd Enrich2-Example
enrich_cmd BRCA1_example.json WLS wt          # WLS = weighted least squares across rounds; wt = wild-type normalisation
```

DiMSum ([Faure et al. 2020](https://doi.org/10.1186/s13059-020-02091-3)) is installed from bioconda (`conda create -n dimsum r-base=4.0 fastqc=0.11 r-dimsum`, as in its README). Its demo runs the variant-count to fitness stage on counts bundled with the package (documented run time under 10 minutes); for your own FASTQ files the call is:

```bash
DiMSum --runDemo T                                                     # built-in demo, no input files needed
DiMSum --fastqFileDir FASTQ_dir --experimentDesignPath experimentDesign.txt --wildtypeSequence AGCTAGCT   # replace the toy wild-type sequence
```

Output goes to `DiMSum_Project/`. The experimental design file lists, per FASTQ pair, the sample name, replicate, selection id and file names (its header is `sample_name experiment_replicate selection_id selection_replicate technical_replicate pair1 pair2`).


## 3.7 Massively parallel reporter assays and STARR-seq

In an **MPRA**, each candidate sequence is placed upstream of a minimal promoter and a reporter that carries a *barcode* in its transcript; many barcodes tag each sequence ([Melnikov et al. 2012](https://doi.org/10.1038/nbt.2137); [Patwardhan et al. 2012](https://doi.org/10.1038/nbt.2136)). **Activity** is the RNA reads per barcode divided by the plasmid (DNA) reads of the same barcode. In **STARR-seq** the candidate sequence sits *downstream* of the promoter inside the transcript, so an active enhancer transcribes itself and no barcode is needed ([Arnold et al. 2013](https://doi.org/10.1126/science.1232542)); activity is the fold enrichment of RNA over the input library.

Applications to variants: allelic MPRAs of expression-modulating variants ([Tewhey et al. 2016](https://doi.org/10.1016/j.cell.2016.04.027)); GWAS variants for red blood cell traits, with the *GATA1* locus as a worked case ([Ulirsch et al. 2016](https://doi.org/10.1016/j.cell.2016.04.048)); saturation mutagenesis of 20 disease-associated regulatory elements ([Kircher et al. 2019](https://doi.org/10.1038/s41467-019-11526-w)); lentiviral MPRA integrated into the genome with the MPRAflow workflow ([Gordon et al. 2020](https://doi.org/10.1038/s41596-020-0333-5)); a large lentiMPRA of regulatory elements ([Agarwal et al. 2025](https://doi.org/10.1038/s41586-024-08430-9)); and 221,412 fine-mapped trait-associated variants in five cell types, of which 13,121 were regulatory and only 69% could plausibly be explained by disruption of a known transcription-factor motif ([Siraj et al. 2026](https://doi.org/10.1038/s41586-026-10121-6)).

> **Worked example: activity and allelic effect.** (illustrative counts) Five barcodes tag the reference allele and five the alternative allele. DNA reads per barcode: ref 310, 280, 350, 295, 265 (sum 1,500); alt 300, 320, 270, 335, 290 (sum 1,515). RNA reads: ref 1,240, 1,010, 1,490, 1,105, 980 (sum 5,825); alt 610, 700, 540, 690, 560 (sum 3,100).
>
> Step 1. Per-barcode $\log_2(\mathrm{RNA}/\mathrm{DNA})$: ref 2.000, 1.851, 2.090, 1.905, 1.887 (mean 1.947, SD 0.097); alt 1.024, 1.129, 1.000, 1.042, 0.949 (mean 1.029, SD 0.066).
> Step 2. Allelic effect $= 1.029 - 1.947 = -0.918$ in $\log_2$ units, a fold change of 0.53: the alternative allele has about half the activity.
> Step 3. Standard error from the barcodes: $\sqrt{0.097^2/5 + 0.066^2/5} = 0.053$; $t = -0.918/0.053 = -17.5$ with about 7 degrees of freedom (Welch). Pooling the counts instead gives ratios of 3.88 (ref) and 2.05 (alt), a $\log_2$ effect of $-0.924$, similar.
> Step 4. Normalise to controls: if scrambled sequences have a median RNA/DNA ratio of 1.10, the reference activity relative to background is $\log_2(3.88/1.10) = 1.82$ and the alternative is $0.90$.
>
> **STARR-seq in one line.** For three fragments with input reads 400, 350, 500 of 10 million and RNA reads 2,400, 420, 1,500 of 8 million, fold enrichments are $(2400/8\times10^6)/(400/10\times10^6) = 7.5$, 1.5 and 3.75 ($\log_2$ = 2.91, 0.58, 1.91).

**Models.** MPRAnalyze ([Ashuach et al. 2019](https://doi.org/10.1186/s13059-019-1787-z)) fits RNA counts with DNA counts as the exposure, and tests for differential activity by a likelihood-ratio test. mpralm ([Myint et al. 2019](https://doi.org/10.1186/s12864-019-5556-x)) applies the linear-model machinery of limma to log RNA/DNA ratios with precision weights. Both beat naive t-tests on barcode ratios when DNA counts are low. **Pitfalls:** an episomal reporter lacks the chromatin context of the real locus; the cell type may not express the relevant transcription factor; DNA counts that are too low make the ratio unstable.

## 3.8 CRISPRi enhancer screens and activity-by-contact validation

A GWAS variant in a non-coding region is only useful once it is linked to a gene. CRISPRi of a candidate enhancer, with dCas9–KRAB placing repressive chromatin, shows which gene's expression falls. Tiling guides across loci around *MYC* and *GATA1* mapped enhancer–promoter connections ([Fulco et al. 2016](https://doi.org/10.1126/science.aag2445)); combining thousands of candidate enhancers with single-cell expression readout extended this to genome scale ([Gasperini et al. 2019](https://doi.org/10.1016/j.cell.2018.11.029)). Thousands of CRISPR perturbations then trained and tested the **Activity-by-Contact (ABC)** model ([Fulco et al. 2019](https://doi.org/10.1038/s41588-019-0538-0)), whose genome-wide maps link risk variants to genes ([Nasser et al. 2021](https://doi.org/10.1038/s41586-021-03446-x)). The model, its inputs (accessibility, H3K27ac and contact frequency) and its limits are in [Chapter 8, Hi-C](../../hi-c/3-advanced/#310-variant-to-gene-methods-using-3d-contacts-at-scale). The chromatin inputs are explained in [chromatin accessibility](../../chromatin-accessibility/) and [ChIP-seq](../../chip-seq/). ENCODE-rE2G combines several predictors and was evaluated on CRISPR data ([Gschwind et al. 2026](https://doi.org/10.1038/s41586-026-10781-4)).

**Analysis of an enhancer CRISPRi screen.** For each guide, compare the target gene's expression (bulk after sorting, or single-cell) with non-targeting guides; combine guides over the same candidate element; test element–gene pairs with a calibrated model (permutation or resampling, not a simple t-test, because cells and guides are not independent replicates). Use two or more guides per element. **Pitfalls:** a guide in the promoter of a neighbouring gene silences that gene directly, which looks like an enhancer effect; effects are often modest, so power depends on the number of cells per perturbation.

## 3.9 Perturb-seq, briefly

Perturb-seq reads the whole transcriptome of each perturbed cell and so measures many phenotypes per guide. Guide assignment, escaping cells, calibration against non-targeting controls and energy distance are worked in [Sections 3.5 and 3.6 of the single-cell chapter](../../single-cell/3-advanced/#35-perturb-seq-and-single-cell-crispr-screens); the genome-scale design is described by [Replogle et al. 2022](https://doi.org/10.1016/j.cell.2022.05.013). Use it when the phenotype is a *programme* (a cell state), and pooled guide counts when the phenotype is growth or survival.

## 3.10 Variant-effect predictors and the maps

Computational predictors score *every* possible missense variant, which maps do not yet cover. Maps serve three roles for predictors:

1. **Benchmarks.** Livesey and Marsh used DMS data to benchmark predictors ([2020](https://doi.org/10.15252/msb.20199380)); the more recent assessment of 97 predictors on missense DMS data from 36 human proteins found strong correspondence between performance in DMS benchmarks and in clinical classification, especially for predictors not directly trained on human clinical variants ([Livesey et al. 2025](https://doi.org/10.1186/s13059-025-03575-w)). Because the DMS data is independent of ClinVar, it avoids circularity.
2. **Disagreement analysis.** Predictors, which rely on conservation and structure, tend to over-call buried hydrophobic residues and under-call disordered regions, while maps can miss damage when the assay does not reflect the disease biology ([Livesey et al. 2026](https://doi.org/10.1038/s41467-026-77211-x)).
3. **Calibration to evidence.** Pejaver et al. calibrated predictors so that scores correspond to ACMG evidence strengths ([2022](https://doi.org/10.1016/j.ajhg.2022.10.013)). For newer tools, [Bergquist et al. 2025](https://doi.org/10.1016/j.gim.2025.101402) used the same approach on AlphaMissense ([Cheng et al. 2023](https://doi.org/10.1126/science.adg7492)), ESM1b and VARITY: all three reached the Strong level of evidence for pathogenicity and Moderate for benignity, sometimes for few variants, and gave at best modest improvements over the four previously recommended predictors. An evolutionary generative model, EVE ([Frazer et al. 2021](https://doi.org/10.1038/s41586-021-04043-8)), was also evaluated against experimental data.

**Rule.** A calibrated predictor can supply PP3 or BP4; a validated functional map supplies PS3 or BS3. Do not count a predictor's score *and* a map built from the same information as independent evidence.

## 3.11 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Negative binomial plus robust rank aggregation | Counts are over-dispersed; a real hit puts several guides near the top of the ranking | Gene-level ranking of guide counts | MAGeCK RRA | Ignores guide efficiency and copy number |
| Regression with a design matrix (MLE) | Log-linear effects per condition | Several conditions, covariates | MAGeCK MLE | Needs enough guides per gene and a correct design |
| Supervised Bayes factor | Reference essential and non-essential genes represent the two classes | Fitness screens | BAGEL, BAGEL2 | Depends on reference sets; weak outside fitness phenotypes |
| Segmentation of LFC along the genome | Copy-number cutting shifts neighbouring guides alike | Unsupervised copy-number correction | CRISPRcleanR | Can mask a real essential gene in an amplicon |
| Joint copy-number and efficacy model | Effect is a sum of gene, guide and copy-number terms | Pan-cancer dependency maps | CERES, JACKS | Needs matched copy-number data or many screens |
| Population-dynamics model | Cell number grows exponentially at a rate changed by the knockout | Time-series fitness, DepMap gene effect | Chronos | Needs several time points for best performance |
| Gaussian mixture on a function score | Scores form two clusters (functional, non-functional) | SGE variant classification | Mixture models in SGE papers | Hypomorphs fall between clusters |
| Bayesian OddsPath calibration | A control set represents the variants being classified | Turning a score into PS3/BS3 | ClinGen SVI framework | Controls must be independent of cut-off tuning |
| Weighted regression over time points | Log-ratios change linearly with time; Poisson-based error | DMS scoring | Enrich2 | Wild-type or reference anchor must be well-measured |
| Count error model beyond Poisson | Technical noise adds to counting error | DMS pipelines with replicates | DiMSum | Needs replicates to tell noise from signal |
| GLM of RNA given DNA | RNA counts scale with DNA counts and transcription rate | MPRA differential activity | MPRAnalyze | Needs several barcodes per element |
| Linear model with precision weights | Log ratios are approximately normal | MPRA, allelic effect | mpralm | Weights from low DNA counts can be unstable |
| Activity by contact | Regulatory effect is proportional to enhancer activity times contact | Enhancer–gene prediction | ABC, ENCODE-rE2G | Needs matched cell type; weak for long-distance links |

**Which to choose.** For a first pass on a growth screen use MAGeCK RRA, then confirm with BAGEL2 or Chronos. For a drug screen with several arms use MAGeCK MLE or drugZ. For variants, choose the pipeline that matches the assay: Enrich2 or DiMSum for DMS counts, a mixture model plus OddsPath for SGE-based clinical use, mpralm or MPRAnalyze for reporters. Treat predictors as supporting evidence.
