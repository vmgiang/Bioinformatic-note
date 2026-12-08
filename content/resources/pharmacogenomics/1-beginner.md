---
title: "1. Beginner"
linkTitle: "Beginner"
weight: 1
math: true
---

## 1.1 What is measured

Two people take the same dose of the same drug. One has no effect, the other a serious adverse reaction. **Pharmacogenomics** (PGx) asks how much of that difference is written in the genome. Most clinically useful PGx variants fall into three groups:

- **Pharmacokinetic genes** change how much drug reaches its target: enzymes that metabolise the drug (*CYP2D6*, *CYP2C19*, *CYP2C9*, *TPMT*, *DPYD*), transporters that move it into or out of cells (*SLCO1B1*), or enzymes that clean up toxic by-products (*NUDT15*).
- **Pharmacodynamic genes** change the target or the pathway, for example *VKORC1* (the target of warfarin).
- **Immune genes** (HLA) decide whether a drug or its metabolite is presented to T cells as foreign. These cause severe cutaneous adverse reactions (SCARs) such as Stevens–Johnson syndrome (SJS) and toxic epidermal necrolysis (TEN). The HLA typing itself is covered in [Chapter 10](../../immunogenomics/).

A **prodrug** (clopidogrel, codeine) must be activated by an enzyme, so a loss-of-function genotype means *less* effect. An **active drug** cleared by an enzyme (many antidepressants, warfarin) behaves the other way: a loss-of-function genotype means *more* exposure and more side effects.

Four terms recur throughout:

| Term | Meaning |
|---|---|
| Star (\*) allele | A named haplotype of a pharmacogene, such as *CYP2C19*\*2 |
| Diplotype | The pair of star alleles in one person, such as \*1/\*2 |
| Phenotype | Predicted enzyme status: poor, intermediate, normal, rapid or ultrarapid metaboliser |
| Actionable | A genotype for which a guideline recommends a change to the standard prescription |

## 1.2 Star alleles and PharmVar

A **star allele** is a haplotype, not a single variant. \*1 is by convention the reference (normal function) haplotype, and each higher number is a haplotype defined by one or more variants that were named in order of discovery. Because the unit is a haplotype, a star allele often bundles several variants: *CYP2C19*\*2 is defined by one splice-site SNV (c.681G>A, rs4244285), whereas *CYP2D6*\*4 is a haplotype whose key variant is a splice-site change together with other variants on the same chromosome.

Names are issued and curated by the **Pharmacogene Variation Consortium** ([PharmVar](https://www.pharmvar.org/)), which took over the older Human Cytochrome P450 Allele Nomenclature Database ([Gaedigk et al. 2017](https://doi.org/10.1002/cpt.910); [Gaedigk et al. 2018](https://doi.org/10.1002/cpt.1275)). PharmVar adds structure to the name:

- **Core allele** (\*4): the variants that define the function class.
- **Suballele** (\*4.001, \*4.002): extra variants on the same core that do not change the assigned function but matter for traceability. Suballeles are why two laboratories can both say "\*4" and still differ in the exact sequence.
- **Structural alleles** of *CYP2D6* (see Section 3.1): \*5 is a whole-gene deletion, \*1x2 or \*2x3 are duplications with the copy number after "x", and \*36, \*13 or \*68 are hybrids with *CYP2D7*. Each gene has a PharmVar GeneFocus article that explains its nomenclature (for example [Nofziger et al. 2019](https://doi.org/10.1002/cpt.1643) for *CYP2D6*).

The system is **dynamic**. In an analysis of 70 GeT-RM reference samples called with Aldy, PyPGx and StellarPGx, 272 of 1,400 published diplotypes (19.4%) were outdated against PharmVar version 6.2, and for *SLCO1B1* the change could alter a statin recommendation ([van der Maas et al. 2025](https://doi.org/10.3389/fphar.2025.1584658)). Always record the PharmVar version with a result.

## 1.3 From diplotype to phenotype: the activity score

Guidelines assign each allele a function: normal, decreased, no function or (for *CYP2C19*\*17) increased. For genes such as *CYP2D6*, *DPYD* and *CYP2C9*, each allele also gets a numeric **activity value**, and the **activity score** (AS) is the sum over the two alleles. A score is converted to a phenotype by agreed cut-offs.

For *CYP2D6*, a consensus of CPIC and the Dutch Pharmacogenetics Working Group (DPWG) set the cut-offs: poor metaboliser (PM) at AS = 0, intermediate (IM) at $0 \lt \mathrm{AS} \lt 1.25$, normal (NM) at $1.25 \le \mathrm{AS} \le 2.25$, and ultrarapid (UM) at $\mathrm{AS} \gt 2.25$. The same consensus lowered the value of \*10 from 0.5 to 0.25, moved AS = 1.0 from normal to intermediate, and sets the allele's activity multiplied by copy number when a gene is duplicated ([Caudle et al. 2020](https://doi.org/10.1111/cts.12692)). CPIC's standard terms for all phenotypes are in [Caudle et al. 2017](https://doi.org/10.1038/gim.2016.87).

> **Worked example: CYP2D6 activity scores.** Allele values used here: \*1 and \*2 = 1, \*9 and \*41 = 0.5, \*10 = 0.25, \*4 and \*5 = 0 (the 0.25 for \*10 is stated in the consensus above, the 0.5 for \*9 and \*41 is implied by its example diplotypes; check the current CPIC allele-function table before clinical use). Then:
>
> | Diplotype | Calculation | AS | Phenotype |
> |---|---|---|---|
> | \*1/\*1 | 1 + 1 | 2.0 | NM |
> | \*1/\*4 | 1 + 0 | 1.0 | IM |
> | \*4/\*5 | 0 + 0 | 0 | PM |
> | \*10/\*10 | 0.25 + 0.25 | 0.5 | IM |
> | \*1/\*10 | 1 + 0.25 | 1.25 | NM |
> | \*10/\*41 | 0.25 + 0.5 | 0.75 | IM |
> | \*1x2/\*41 | 2 × 1 + 0.5 | 2.5 | UM |
> | \*2x3/\*4 | 3 × 1 + 0 | 3.0 | UM |
>
> Two points follow. First, the cut-offs make \*1/\*10 (1.25) normal and \*10/\*10 (0.5) intermediate, a difference that matters in East Asia where \*10 is frequent. Second, the copy-number rule makes the phenotype depend on structural calling: \*1/\*4 with an unrecognised duplication of \*1 would be \*1x2/\*4, AS = 2.0 and NM, not IM.

> **Worked example: CYP2C19 from diplotype to population frequency.** *CYP2C19* has no activity score in the CPIC clopidogrel guideline; it uses allele function: \*1 normal, \*2 and \*3 no function, \*17 increased. The 2022 CPIC table gives \*1/\*17 = rapid metaboliser (RM), \*17/\*17 = UM, \*1/\*2 and \*2/\*17 = IM, and \*2/\*2 and \*2/\*3 = PM ([Lee et al. 2022](https://doi.org/10.1002/cpt.2526)). Now convert allele frequencies into phenotype frequencies with Hardy–Weinberg proportions. A meta-analysis of Vietnamese studies gives *CYP2C19*\*2 = 27.90% and \*3 = 5.74% ([Hoang et al. 2026](https://doi.org/10.3389/fphar.2026.1921144)). Let $q$ be the combined no-function frequency and ignore \*17, which is rare in East Asia (Table in Section 3.6):
>
> $$q = 0.2790 + 0.0574 = 0.3364, \qquad 1 - q = 0.6636 .$$
>
> $$\text{PM} = q^2 = 0.113, \qquad \text{IM} = 2q(1-q) = 0.446, \qquad \text{NM} = (1-q)^2 = 0.440 .$$
>
> About 11% of Vietnamese people are predicted *CYP2C19* poor metabolisers and 45% intermediate, so more than half would receive a different clopidogrel recommendation after an acute coronary syndrome. For a European-ancestry reference (1000 Genomes EUR: \*2 = 14.5%, \*3 not observed, \*17 = 22.4%) the same calculation gives PM = 2.1%, IM = 24.8% (adding the \*2/\*17 genotypes), RM = 28.2% and UM = 5.0%. Frequency, not the biology, is what differs.

Fig. 15.1 places the example diplotypes on the activity-score scale and compares the predicted phenotype frequencies.

{{< figure src="images/guide/g15_pgx.png" caption="**Fig. 15.1 | From genotype to metaboliser phenotype.** **a**, *CYP2D6* activity scores of the example diplotypes of this section (allele values \*1 and \*2 = 1, \*9 and \*41 = 0.5, \*10 = 0.25, \*4 and \*5 = 0; a duplication multiplies the allele value) on the CPIC–DPWG scale: poor metaboliser (PM) at 0, intermediate (IM) above 0 and below 1.25, normal (NM) from 1.25 to 2.25, ultrarapid (UM) above 2.25. **b**, Predicted *CYP2C19* phenotype frequencies under Hardy–Weinberg proportions, from the allele frequencies used above: the Vietnamese meta-analysis, 1000 Genomes KHV and 1000 Genomes EUR. Values computed from those frequencies." >}}

## 1.4 Guidelines, levels of evidence and the knowledge base

Three bodies turn genotype into advice:

- **CPIC** (Clinical Pharmacogenetics Implementation Consortium) writes gene–drug guidelines that assume the genotype is already available and say what to do with it ([Relling and Klein 2011](https://doi.org/10.1038/clpt.2010.279)). Each gene–drug pair is graded for evidence level A to D (A and B: prescribing should or could change; C and D: no action recommended), and each recommendation has a strength (strong, moderate, optional) ([Caudle et al. 2014](https://doi.org/10.2174/1389200215666140130124910)).
- **DPWG** (Dutch Pharmacogenetics Working Group) publishes gene–drug recommendations of its own. [Abdullah-Koolmees et al. 2021](https://doi.org/10.3389/fphar.2020.595219) compares the DPWG, CPIC, CPNDS and RNPGx guidelines: they often agree in direction, but individual thresholds and recommendations differ, so state which guideline a report follows.
- **PharmGKB, now ClinPGx.** The Pharmacogenomics Knowledge Base curated drug labels, gene–drug annotations and pathways, and graded clinical annotations on a 1A to 4 scale: 1A means a variant–drug combination in a guideline or implemented in a health system, 4 means a case report or in-vitro finding ([Whirl-Carrillo et al. 2021](https://doi.org/10.1002/cpt.2350)). The rename was verified in December 2026: a post on the [PharmGKB blog](https://pharmgkb.blogspot.com/search/label/Announcement?m=0) dated 14 June 2024 announced that PharmGKB, CPIC and PharmCAT were transitioning to a unified resource under the ClinPGx umbrella; pharmgkb.org now redirects to [clinpgx.org](https://www.clinpgx.org/), which describes itself as integrating PharmGKB, CPIC and PharmCAT. PharmVar was not named in that merger. Older papers and tools still say "PharmGKB".

The software that links genotype files to these tables is **PharmCAT**, which reads a VCF, assigns diplotypes and phenotypes, and prints the matching CPIC and DPWG text ([Sangkuhl et al. 2019](https://doi.org/10.1002/cpt.1568)).

## 1.5 Key gene–drug pairs

| Gene(s) | Drug | What the variant does | Guideline action (verified source) |
|---|---|---|---|
| *CYP2C19* | Clopidogrel | \*2 and \*3 remove activation of the prodrug | IM or PM after ACS or PCI: avoid clopidogrel, use prasugrel or ticagrelor if no contraindication; strong for both IM and PM ([Lee et al. 2022](https://doi.org/10.1002/cpt.2526)) |
| *CYP2C9*, *VKORC1* | Warfarin | \*2 and \*3 slow clearance; *VKORC1* −1639G>A lowers the target's expression | Use a genotype-based dosing algorithm when genotype is known ([Johnson et al. 2017](https://doi.org/10.1002/cpt.668)); worked example in Section 1.6 |
| *TPMT*, *NUDT15* | Mercaptopurine, azathioprine, thioguanine | Less inactivation of thiopurines, more active nucleotide in cells, myelosuppression | IM: start at 30–80% of the normal dose; PM: 10-fold lower dose given three times weekly (cancer indications); strong ([Relling et al. 2019](https://doi.org/10.1002/cpt.1304)) |
| *DPYD* | Fluorouracil, capecitabine | Reduced DPD activity, drug accumulates | Gene activity score 1.5: reduce start dose by 25–50%; score 1: by 50%; score 0.5 or 0: avoid ([Amstutz et al. 2018](https://doi.org/10.1002/cpt.911)) |
| *SLCO1B1* | Simvastatin and other statins | c.521T>C reduces hepatic uptake, raising blood levels and muscle toxicity | Lower dose or alternative statin, depending on statin ([Cooper-DeHoff et al. 2022](https://doi.org/10.1002/cpt.2557)) |
| *HLA-B* | Carbamazepine, oxcarbazepine | HLA-B\*15:02 presents the drug to T cells, causing SJS/TEN | Carriers: do not use; strong ([Phillips et al. 2018](https://doi.org/10.1002/cpt.1004)) |
| *HLA-B* | Allopurinol | HLA-B\*58:01 and SCARs | Carriers: avoid allopurinol ([Saito et al. 2015](https://doi.org/10.1002/cpt.161)) |
| *HLA-A* | Carbamazepine | HLA-A\*31:01 and hypersensitivity in Europeans ([McCormack et al. 2011](https://doi.org/10.1056/NEJMoa1013297)) | Carbamazepine-naive carriers: do not use if an alternative exists; strong (Phillips et al. 2018) |

The first discovery for the HLA-B\*15:02 association was in Han Chinese ([Chung et al. 2004](https://doi.org/10.1038/428486a)). The *SLCO1B1* finding came from a genome-wide scan of 85 myopathy cases and 90 controls on high-dose simvastatin: the odds ratio was 4.5 per C allele of rs4149056 and 16.9 for CC against TT homozygotes ([SEARCH Collaborative Group 2008](https://doi.org/10.1056/NEJMoa0801936)). The *NUDT15* missense variant was found as a risk factor for thiopurine-induced leukopenia by [Yang et al. 2014](https://doi.org/10.1038/ng.3060), with functional work in [Moriyama et al. 2016](https://doi.org/10.1038/ng.3508). For HLA-B\*58:01, a national prospective cohort in Taiwan screened 2,910 people before allopurinol: no SCAR occurred among those who tested negative and were treated, against seven expected from historical incidence ([Ko et al. 2015](https://doi.org/10.1136/bmj.h4848)).

> **Worked example: a DPYD activity score.** In the CPIC DPYD system each variant is scored 1 (normal), 0.5 (decreased) or 0 (no function), and the gene score is the sum of the two lowest variant scores. A patient heterozygous for c.1905+1G>A (\*2A, score 0) and otherwise normal has $0 + 1 = 1$: intermediate metaboliser, start at 50% of the standard fluorouracil dose and titrate. A patient with c.1905+1G>A on both copies has $0 + 0 = 0$: avoid fluoropyrimidines. In a prospective Dutch study of 1,181 patients, heterozygous carriers of four DPYD variants received 25% or 50% lower starting doses; for \*2A carriers the relative risk of severe toxicity was 1.31 (95% CI 0.63–2.73) against 2.87 (2.14–3.86) in a historical cohort treated at full dose ([Henricks et al. 2018](https://doi.org/10.1016/s1470-2045%2818%2930686-7)). The DPWG version of the guideline is [Lunenburg et al. 2019](https://doi.org/10.1038/s41431-019-0540-0).

## 1.6 Worked example: an IWPC-style warfarin dose

The International Warfarin Pharmacogenetics Consortium fitted a regression to 4,043 patients and validated it in 1,009 (5,052 in total); the pharmacogenetic model reached R² = 47% in the derivation and 43% in the validation cohort, against 26% for a clinical-only model ([IWPC 2009](https://doi.org/10.1056/NEJMoa0809329)). The model predicts the square root of the weekly dose:

$$\sqrt{\text{weekly dose}} = 5.6044 - 0.2614\,\text{age}_{\text{decades}} + 0.0087\,\text{height}_{\text{cm}} + 0.0128\,\text{weight}_{\text{kg}} - \dots$$

with genotype terms $-0.8677$ (*VKORC1* A/G), $-1.6974$ (A/A), $-0.5211$ (*CYP2C9* \*1/\*2), $-0.9357$ (\*1/\*3), $-1.0616$ (\*2/\*2), $-1.9206$ (\*2/\*3), $-2.3312$ (\*3/\*3), $-0.1092$ (Asian race), $+1.1816$ (enzyme inducer) and $-0.5503$ (amiodarone). The coefficients are as printed in the CPIC warfarin guideline supplement, which reproduces the IWPC equation ([Johnson et al. 2017](https://doi.org/10.1002/cpt.668)).

> **Worked example: three patients.** Take a 60-year-old person of Asian ancestry, 165 cm, 60 kg, no inducer, no amiodarone (age = 6 decades). The shared part is
> $$5.6044 - 0.2614 \times 6 + 0.0087 \times 165 + 0.0128 \times 60 - 0.1092 = 5.6044 - 1.5684 + 1.4355 + 0.768 - 0.1092 = 6.1303 .$$
> - *VKORC1* G/G, *CYP2C9* \*1/\*1: $6.1303^2 = 37.58$ mg/week, **5.4 mg/day**.
> - *VKORC1* A/A, \*1/\*1: $6.1303 - 1.6974 = 4.4329$; squared 19.65 mg/week, **2.8 mg/day**.
> - *VKORC1* A/A, \*1/\*3: $4.4329 - 0.9357 = 3.4972$; squared 12.23 mg/week, **1.7 mg/day**.
>
> The same person needs about half the dose with *VKORC1* A/A and about a third with the extra \*3 allele. In 1000 Genomes Kinh Vietnamese the *VKORC1* −1639A allele frequency is 84% and in a Vietnamese meta-analysis 89.9% ([Hoang et al. 2026](https://doi.org/10.3389/fphar.2026.1921144)), so A/A is expected in about $0.899^2 = 81\%$ of Vietnamese and the "low-dose" genotype is the norm, not the exception.

Randomised trials were mixed. COAG (1,015 patients) found no difference in time in therapeutic range between genotype-guided and clinical dosing (45.2% vs 45.4%) and a significant interaction with race ([Kimmel et al. 2013](https://doi.org/10.1056/nejmoa1310669)), while EU-PACT (455 patients) found a higher time in range with genotype-guided dosing (67.4% vs 60.3%) against a standard loading regimen ([Pirmohamed et al. 2013](https://doi.org/10.1056/nejmoa1311386)). The comparison arm, algorithm and ancestry mix explain much of the disagreement.

## 1.7 Worked example: number needed to genotype

Clinical value depends on how many people must be tested to help one. Define the **number needed to treat** (NNT) among people with an actionable result, and the **number needed to genotype** (NNG) over everyone tested:

$$\mathrm{NNG} = \frac{\mathrm{NNT}}{\text{fraction of tested people with an actionable result}} .$$

> **Worked example: PREPARE and carbamazepine.**
> *PREPARE* (a 12-gene panel guided by DPWG, 6,944 patients in seven European countries). In patients with an actionable result, clinically relevant adverse drug reactions occurred in 21.0% of the genotype-guided arm and 27.7% of controls: an absolute reduction of 6.7 points, so NNT = $100/6.7 = 14.9 \approx 15$. A total of 1,558 of 6,944 patients (22.4%) had an actionable result, so NNG $= 14.9 / 0.224 = 66.5 \approx 67$ people genotyped to prevent one reaction ([Swen et al. 2023](https://doi.org/10.1016/S0140-6736%2822%2901841-4)). Using the 6,193 patients (2,923 + 3,270) in the all-patient analysis as the denominator gives 25.2% and NNG = 59. Caution: the all-patient odds ratio was also 0.70 (21.5% vs 28.6%), so the benefit is not confined to actionable patients as the formula assumes; the trial was open-label, so the design may inflate both.
>
> *Carbamazepine screening (illustrative).* In 3,750 Kinh Vietnamese cord blood units HLA-B\*15:02 had an allele frequency of 15.1% ([Que et al. 2022](https://doi.org/10.3389/fimmu.2022.875283)). Under Hardy–Weinberg proportions the carrier frequency is $1 - (1 - 0.151)^2 = 0.279$, so about 28% of Kinh patients would be told to avoid carbamazepine. If the SJS/TEN risk among carriers who take the drug were 1% (an invented round number, not a measured one), switching all carriers would prevent 1 case per 100 switched, giving NNT = 100 and NNG = $100/0.279 = 358$. Halving the risk doubles the NNG to 716. The retrospective southern Vietnamese study of 37 patients reported an odds ratio of 12.5 for SJS (p = 0.017) and NNT and NNG of two and nine ([Nguyen et al. 2023a](https://doi.org/10.3389/fphar.2023.1217516)), but those numbers come from a small case–control sample and should not be read as a population screening yield.

## 1.8 Public datasets for practice

All are open downloads (sizes checked December 2026).

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| PharmVar gene download (*CYP2D6*) | `https://www.pharmvar.org/get-download-file?name=CYP2D6&refSeq=ALL&fileType=zip&version=current` (version 6.2.29 in December 2026) | Haplotype FASTA plus one VCF per core allele and suballele on GRCh37, GRCh38, RefSeqGene and M33388 coordinates | 13.6 MB | Reading star-allele definitions as variants (section 2.5) |
| CPIC allele definition tables | `https://files.cpicpgx.org/data/report/current/allele_definition/CYP2C19_allele_definition_table.xlsx` (one file per gene) | Variants that define each star allele, with legacy names and rsIDs | 11 kB for *CYP2C19* | Building or checking a caller's allele table |
| CPIC API | `https://api.cpicpgx.org/v1/` (tables `gene`, `drug`, `diplotype`, `recommendation`) | Diplotype-to-phenotype and drug recommendations as JSON; no key needed | 132 gene records | Turning a diplotype into guideline text (section 2.5) |
| 1000 Genomes 30x phased panel (NYGC) | `ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/` | Phased SNV, indel and SV genotypes for 3,202 people, one file per chromosome (GRCh38); includes 122 Kinh (KHV) samples | 446 MB for chr22 | Running a star-allele caller on a real VCF |
| 1000 Genomes 30x CRAMs | `ftp.sra.ebi.ac.uk/vol1/run/ERR324/ERR3242062/HG01595.final.cram` (ENA run ERR3242062, sample HG01595, KHV) | Whole-genome alignments for one Kinh individual | 16.5 GB | *CYP2D6* callers that need aligned reads (section 3.2) |
| Ensembl REST, `variation` endpoint with `pops=1` | `https://rest.ensembl.org/variation/human/{rsID}` | Allele frequencies in 1000 Genomes Phase 3 populations, including KHV, EAS, EUR and AFR | none | Population frequency tables (section 3.6) |
