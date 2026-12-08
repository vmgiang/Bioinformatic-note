---
title: "15. Pharmacogenomics"
linkTitle: "15. Pharmacogenomics"
weight: 15
math: true
---

How inherited variation in drug-metabolising enzymes, transporters and HLA genes is named (star alleles), translated into a phenotype, turned into dosing advice, and measured from arrays, short reads and long reads, with population frequencies that differ sharply between Europe, East Asia and Vietnam.

## 1. Beginner

### 1.1 What is measured

Two people take the same dose of the same drug. One has no effect, the other a serious adverse reaction. **Pharmacogenomics** (PGx) asks how much of that difference is written in the genome. Most clinically useful PGx variants fall into three groups:

- **Pharmacokinetic genes** change how much drug reaches its target: enzymes that metabolise the drug (*CYP2D6*, *CYP2C19*, *CYP2C9*, *TPMT*, *DPYD*), transporters that move it into or out of cells (*SLCO1B1*), or enzymes that clean up toxic by-products (*NUDT15*).
- **Pharmacodynamic genes** change the target or the pathway, for example *VKORC1* (the target of warfarin).
- **Immune genes** (HLA) decide whether a drug or its metabolite is presented to T cells as foreign. These cause severe cutaneous adverse reactions (SCARs) such as Stevens–Johnson syndrome (SJS) and toxic epidermal necrolysis (TEN). The HLA typing itself is covered in [Chapter 10](../immunogenomics/).

A **prodrug** (clopidogrel, codeine) must be activated by an enzyme, so a loss-of-function genotype means *less* effect. An **active drug** cleared by an enzyme (many antidepressants, warfarin) behaves the other way: a loss-of-function genotype means *more* exposure and more side effects.

Four terms recur throughout:

| Term | Meaning |
|---|---|
| Star (\*) allele | A named haplotype of a pharmacogene, such as *CYP2C19*\*2 |
| Diplotype | The pair of star alleles in one person, such as \*1/\*2 |
| Phenotype | Predicted enzyme status: poor, intermediate, normal, rapid or ultrarapid metaboliser |
| Actionable | A genotype for which a guideline recommends a change to the standard prescription |

### 1.2 Star alleles and PharmVar

A **star allele** is a haplotype, not a single variant. \*1 is by convention the reference (normal function) haplotype, and each higher number is a haplotype defined by one or more variants that were named in order of discovery. Because the unit is a haplotype, a star allele often bundles several variants: *CYP2C19*\*2 is defined by one splice-site SNV (c.681G>A, rs4244285), whereas *CYP2D6*\*4 is a haplotype whose key variant is a splice-site change together with other variants on the same chromosome.

Names are issued and curated by the **Pharmacogene Variation Consortium** ([PharmVar](https://www.pharmvar.org/)), which took over the older Human Cytochrome P450 Allele Nomenclature Database ([Gaedigk et al. 2017](https://doi.org/10.1002/cpt.910); [Gaedigk et al. 2018](https://doi.org/10.1002/cpt.1275)). PharmVar adds structure to the name:

- **Core allele** (\*4): the variants that define the function class.
- **Suballele** (\*4.001, \*4.002): extra variants on the same core that do not change the assigned function but matter for traceability. Suballeles are why two laboratories can both say "\*4" and still differ in the exact sequence.
- **Structural alleles** of *CYP2D6* (see Section 3.1): \*5 is a whole-gene deletion, \*1x2 or \*2x3 are duplications with the copy number after "x", and \*36, \*13 or \*68 are hybrids with *CYP2D7*. Each gene has a PharmVar GeneFocus article that explains its nomenclature (for example [Nofziger et al. 2019](https://doi.org/10.1002/cpt.1643) for *CYP2D6*).

The system is **dynamic**. In an analysis of 70 GeT-RM reference samples called with Aldy, PyPGx and StellarPGx, 272 of 1,400 published diplotypes (19.4%) were outdated against PharmVar version 6.2, and for *SLCO1B1* the change could alter a statin recommendation ([van der Maas et al. 2025](https://doi.org/10.3389/fphar.2025.1584658)). Always record the PharmVar version with a result.

### 1.3 From diplotype to phenotype: the activity score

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

### 1.4 Guidelines, levels of evidence and the knowledge base

Three bodies turn genotype into advice:

- **CPIC** (Clinical Pharmacogenetics Implementation Consortium) writes gene–drug guidelines that assume the genotype is already available and say what to do with it ([Relling and Klein 2011](https://doi.org/10.1038/clpt.2010.279)). Each gene–drug pair is graded for evidence level A to D (A and B: prescribing should or could change; C and D: no action recommended), and each recommendation has a strength (strong, moderate, optional) ([Caudle et al. 2014](https://doi.org/10.2174/1389200215666140130124910)).
- **DPWG** (Dutch Pharmacogenetics Working Group) publishes gene–drug recommendations of its own. [Abdullah-Koolmees et al. 2021](https://doi.org/10.3389/fphar.2020.595219) compares the DPWG, CPIC, CPNDS and RNPGx guidelines: they often agree in direction, but individual thresholds and recommendations differ, so state which guideline a report follows.
- **PharmGKB, now ClinPGx.** The Pharmacogenomics Knowledge Base curated drug labels, gene–drug annotations and pathways, and graded clinical annotations on a 1A to 4 scale: 1A means a variant–drug combination in a guideline or implemented in a health system, 4 means a case report or in-vitro finding ([Whirl-Carrillo et al. 2021](https://doi.org/10.1002/cpt.2350)). The rename was verified in December 2026: a post on the [PharmGKB blog](https://pharmgkb.blogspot.com/search/label/Announcement?m=0) dated 14 June 2024 announced that PharmGKB, CPIC and PharmCAT were transitioning to a unified resource under the ClinPGx umbrella; pharmgkb.org now redirects to [clinpgx.org](https://www.clinpgx.org/), which describes itself as integrating PharmGKB, CPIC and PharmCAT. PharmVar was not named in that merger. Older papers and tools still say "PharmGKB".

The software that links genotype files to these tables is **PharmCAT**, which reads a VCF, assigns diplotypes and phenotypes, and prints the matching CPIC and DPWG text ([Sangkuhl et al. 2019](https://doi.org/10.1002/cpt.1568)).

### 1.5 Key gene–drug pairs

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

### 1.6 Worked example: an IWPC-style warfarin dose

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

### 1.7 Worked example: number needed to genotype

Clinical value depends on how many people must be tested to help one. Define the **number needed to treat** (NNT) among people with an actionable result, and the **number needed to genotype** (NNG) over everyone tested:

$$\mathrm{NNG} = \frac{\mathrm{NNT}}{\text{fraction of tested people with an actionable result}} .$$

> **Worked example: PREPARE and carbamazepine.**
> *PREPARE* (a 12-gene panel guided by DPWG, 6,944 patients in seven European countries). In patients with an actionable result, clinically relevant adverse drug reactions occurred in 21.0% of the genotype-guided arm and 27.7% of controls: an absolute reduction of 6.7 points, so NNT = $100/6.7 = 14.9 \approx 15$. A total of 1,558 of 6,944 patients (22.4%) had an actionable result, so NNG $= 14.9 / 0.224 = 66.5 \approx 67$ people genotyped to prevent one reaction ([Swen et al. 2023](https://doi.org/10.1016/S0140-6736%2822%2901841-4)). Using the 6,193 patients (2,923 + 3,270) in the all-patient analysis as the denominator gives 25.2% and NNG = 59. Caution: the all-patient odds ratio was also 0.70 (21.5% vs 28.6%), so the benefit is not confined to actionable patients as the formula assumes; the trial was open-label, so the design may inflate both.
>
> *Carbamazepine screening (illustrative).* In 3,750 Kinh Vietnamese cord blood units HLA-B\*15:02 had an allele frequency of 15.1% ([Que et al. 2022](https://doi.org/10.3389/fimmu.2022.875283)). Under Hardy–Weinberg proportions the carrier frequency is $1 - (1 - 0.151)^2 = 0.279$, so about 28% of Kinh patients would be told to avoid carbamazepine. If the SJS/TEN risk among carriers who take the drug were 1% (an invented round number, not a measured one), switching all carriers would prevent 1 case per 100 switched, giving NNT = 100 and NNG = $100/0.279 = 358$. Halving the risk doubles the NNG to 716. The retrospective southern Vietnamese study of 37 patients reported an odds ratio of 12.5 for SJS (p = 0.017) and NNT and NNG of two and nine ([Nguyen et al. 2023a](https://doi.org/10.3389/fphar.2023.1217516)), but those numbers come from a small case–control sample and should not be read as a population screening yield.

### 1.8 Public datasets for practice

All are open downloads (sizes checked December 2026).

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| PharmVar gene download (*CYP2D6*) | `https://www.pharmvar.org/get-download-file?name=CYP2D6&refSeq=ALL&fileType=zip&version=current` (version 6.2.29 in December 2026) | Haplotype FASTA plus one VCF per core allele and suballele on GRCh37, GRCh38, RefSeqGene and M33388 coordinates | 13.6 MB | Reading star-allele definitions as variants (section 2.5) |
| CPIC allele definition tables | `https://files.cpicpgx.org/data/report/current/allele_definition/CYP2C19_allele_definition_table.xlsx` (one file per gene) | Variants that define each star allele, with legacy names and rsIDs | 11 kB for *CYP2C19* | Building or checking a caller's allele table |
| CPIC API | `https://api.cpicpgx.org/v1/` (tables `gene`, `drug`, `diplotype`, `recommendation`) | Diplotype-to-phenotype and drug recommendations as JSON; no key needed | 132 gene records | Turning a diplotype into guideline text (section 2.5) |
| 1000 Genomes 30x phased panel (NYGC) | `ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/` | Phased SNV, indel and SV genotypes for 3,202 people, one file per chromosome (GRCh38); includes 122 Kinh (KHV) samples | 446 MB for chr22 | Running a star-allele caller on a real VCF |
| 1000 Genomes 30x CRAMs | `ftp.sra.ebi.ac.uk/vol1/run/ERR324/ERR3242062/HG01595.final.cram` (ENA run ERR3242062, sample HG01595, KHV) | Whole-genome alignments for one Kinh individual | 16.5 GB | *CYP2D6* callers that need aligned reads (section 3.2) |
| Ensembl REST, `variation` endpoint with `pops=1` | `https://rest.ensembl.org/variation/human/{rsID}` | Allele frequencies in 1000 Genomes Phase 3 populations, including KHV, EAS, EUR and AFR | none | Population frequency tables (section 3.6) |

## 2. Intermediate: the workflow

### 2.1 Choosing a genotyping technology

| Technology | Detects | Strengths | Blind spots |
|---|---|---|---|
| Genotyping array or PCR panel | A fixed list of SNVs and indels; sometimes CYP2D6 copy number by a separate assay | Cheap, fast, clinically validated | Rare and novel alleles are missed and silently read as \*1; unphased |
| Imputed array data | Untyped SNVs in a reference-panel haplotype | Re-uses existing GWAS data | Poor for structural and rare alleles; panel must match ancestry ([Chapter 1, imputation](../genetic-variation/#24-phasing-and-imputation)) |
| Short-read WGS or WES | All SNVs and indels; copy number from depth | Finds rare alleles; one assay for all genes | Paralogues (*CYP2D6*/*CYP2D7*, *CYP2A6*/*2A7*) and phasing; exome often lacks introns and flanks |
| Long-read WGS or targeted amplicon | Haplotypes, structural variants, novel alleles | Direct phasing, full-length alleles | Cost, DNA quality; callers still maturing |

Imputation helps more than expected. In a benchmark of four open star-allele callers across data types, imputation "greatly improved" SNP-chip and low-pass sequencing results to a level comparable with sequencing data ([Gros-La-Faige et al. 2026](https://doi.org/10.1002/cpt.70365)). The caveat is that imputation recovers SNV-defined alleles but does not see copy number.

### 2.2 The step table

| Step | Tool | Why | Pitfall |
|---|---|---|---|
| Align and call variants | BWA-MEM or DRAGEN; GATK or DeepVariant | Input for star-allele calling | Aligner and reference build change the rare *CYP2D6* alleles reported ([Halman et al. 2024](https://doi.org/10.1111/cts.13911)) |
| Copy number and structural variants | Cyrius, Aldy, StellarPGx, PyPGx | Needed for \*5, duplications, hybrids | General SV callers (Manta, GRIDSS) do not know paralog logic |
| Star-allele calling | PharmCAT, PyPGx, Aldy, StellarPGx, Stargazer | Map variants to PharmVar definitions | Outdated allele tables; record version ([van der Maas et al. 2025](https://doi.org/10.3389/fphar.2025.1584658)) |
| Phasing | Statistical (Beagle, SHAPEIT) or read-backed (WhatsHap) | Resolve cis/trans | Statistical phasing fails for rare haplotypes |
| Diplotype to phenotype | CPIC or DPWG tables, PharmCAT | Standard terms | Use the consensus *CYP2D6* AS cut-offs, not older ones |
| Report | Gene, diplotype, phenotype, guideline, PharmVar and guideline versions | Reproducibility | Reporting only a drug recommendation hides the gene result |

### 2.3 Quality control: what the sources support

Few universal numerical cut-offs exist in PGx; many come from tool defaults. The sources in this chapter support the following:

- **Depth.** For *CYP2D6* from WGS, concordance with a consensus changed little between 20× and higher depths but fell at 5× ([Halman et al. 2024](https://doi.org/10.1111/cts.13911)). Plan at least 20× on the gene.
- **Truth materials.** Test every pipeline on the GeT-RM reference samples, which carry consensus diplotypes from several assays, and report concordance per gene.
- **Imputation.** Apply the same quality filters as for GWAS ([Chapter 1](../genetic-variation/)), then require that each clinically important variant is either typed or has a high imputation score, because a single misimputed SNV such as \*2 changes the phenotype.
- **Version control.** Record PharmVar, CPIC allele-function table, caller and reference build for every result.

### 2.4 Pitfalls and decision rules

- **Absent is not reference.** An array that does not probe a variant returns "\*1" by default; a report must say which variants were tested.
- **Phenoconversion.** A strong inhibitor drug (for example of *CYP2D6*) can make an NM behave as a PM. The phenotype from DNA is a prediction of capacity, not a measurement of current enzyme activity.
- **Ancestry.** Guideline allele tables were built mainly on European data; alleles specific to other populations may be missing or have unassigned function.
- **Decision rule.** If the question is one drug in one cohort, use a targeted assay for the guideline variants. If you already have WGS or want future-proofing, call all pharmacogenes from sequence and spend the extra effort on *CYP2D6*, *HLA* and the other structurally complex genes. For reporting, follow the guideline; for discovery, keep the raw haplotypes.

### 2.5 Try it on real data

**Goal.** Take one Kinh Vietnamese genome from the 1000 Genomes 30x panel (HG01595, population KHV; ENA run ERR3242062), cut out seven pharmacogenes, call star alleles with PharmCAT, turn the diplotype into a CPIC phenotype and drug recommendation, and read the allele definitions from PharmVar.

**Data and machine.** The 30x phased panel of 3,202 people (section 1.8), read remotely: only the gene regions are transferred, about 1.4 MB for this sample. Python 3.10 or later with `pysam` 0.22 or later, `requests`; Docker for PharmCAT. A laptop is enough; step 1 took about 50 s on a stable connection, mostly network latency, with negligible memory.

**Step 1: extract the seven genes for one sample.** Gene spans are Ensembl GRCh38 coordinates with 2 kb flanks (*CYP2C19*, *CYP2C9*, *SLCO1B1*, *TPMT*, *NUDT15*, *VKORC1*, *CYP2D6*; *DPYD* is left out to keep the download small). Save as `slice.py` and run `python3 -I slice.py HG01595 HG01595.pgx.vcf.gz`.

```python
import sys
import pysam

SAMPLE, OUT = sys.argv[1], sys.argv[2]
URL = ("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/"
       "working/20220422_3202_phased_SNV_INDEL_SV/"
       "1kGP_high_coverage_Illumina.{c}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz")
GENES = {"TPMT": ("chr6", 18128311, 18155348), "CYP2C19": ("chr10", 94762536, 94922264),
         "CYP2C9": ("chr10", 94938544, 94990149), "SLCO1B1": ("chr12", 21127862, 21298065),
         "NUDT15": ("chr13", 48037514, 48054196), "VKORC1": ("chr16", 31090000, 31110000),
         "CYP2D6": ("chr22", 42120962, 42131727)}      # contig order keeps the output sorted

out = None
for gene, (chrom, start, end) in GENES.items():
    vcf = pysam.VariantFile(URL.format(c=chrom))        # remote bgzip + tbi: only the region is read
    vcf.subset_samples([SAMPLE])
    out = out or pysam.VariantFile(OUT, "wz", header=vcf.header)
    n = 0
    for rec in vcf.fetch(chrom, start - 2000, end + 2000):
        out.write(rec)
        n += 1
    print(gene, chrom, n, "records")
out.close()
pysam.tabix_index(OUT, preset="vcf", force=True)
```

**Step 2: sanity check the genotypes.** The panel is phased, so genotypes print as allele pairs; `(1, 1)` is homozygous alternative.

```python
import pysam
CHECK = {("chr10", 94781859): "rs4244285 CYP2C19*2", ("chr16", 31096368): "rs9923231 VKORC1",
         ("chr12", 21178615): "rs4149056 SLCO1B1", ("chr13", 48045719): "rs116855232 NUDT15"}
for rec in pysam.VariantFile("HG01595.pgx.vcf.gz"):
    if (rec.chrom, rec.pos) in CHECK:
        print(CHECK[(rec.chrom, rec.pos)], rec.ref, rec.alts, rec.samples["HG01595"]["GT"])
```

Expected output, as run in December 2026: 765, 5,434, 1,599, 4,785, 492, 577 and 572 records for *TPMT*, *CYP2C19*, *CYP2C9*, *SLCO1B1*, *NUDT15*, *VKORC1* and *CYP2D6*; then rs4244285 `G ('A',) (1, 1)` (two copies of *CYP2C19*\*2), rs9923231 `C ('T',) (1, 0)` (one copy of the *VKORC1* −1639A allele), and reference genotypes at rs4149056 and rs116855232. If the record counts differ, the panel files have been replaced.

**Step 3: call star alleles with PharmCAT.** The panel lists only sites that vary in the cohort, so positions absent from the file are assumed reference; PharmCAT flags that option as dangerous because on a clinical VCF it would silently turn untested positions into \*1. It is acceptable here for a demonstration and not for patient data (use a gVCF or a VCF that records all PharmCAT positions).

```bash
# not executed here (no Docker daemon in the build environment); command and flags from the PharmCAT documentation
docker run --rm -v "$PWD":/pharmcat/data pgkb/pharmcat \
    pharmcat_pipeline /pharmcat/data/HG01595.pgx.vcf.gz \
    --absent-to-ref -o /pharmcat/data/results -reporterJson
```

Expected, not observed: the pipeline writes `.preprocessed`, `.match`, `.phenotype` and `.report` files for the sample; *CYP2C19* should be called \*2/\*2 (poor metaboliser) because rs4244285 is homozygous and no other *CYP2C19* allele-defining variant is expected to differ, while *CYP2D6* copy number cannot be read from a VCF, so an outside call from a copy-number-aware caller is needed before it is reportable (section 3.1). Record the PharmCAT and PharmVar versions printed in the report.

**Step 4: from diplotype to guideline text with the CPIC API.** Save as `cpic.py`.

```python
import requests
API = "https://api.cpicpgx.org/v1"
get = lambda path, **p: requests.get(f"{API}/{path}", params=p, timeout=60).json()

print(get("diplotype", genesymbol="eq.CYP2C19", diplotype="eq.*2/*2", select="genesymbol,diplotype,generesult")[0])
drug = get("drug", name="eq.clopidogrel", select="drugid,name")[0]
for r in get("recommendation", drugid=f"eq.{drug['drugid']}",
             lookupkey='cs.{"CYP2C19":"Poor Metabolizer"}', select="drugrecommendation,classification,population"):
    print(r["population"], "|", r["classification"], "|", r["drugrecommendation"][:110])
```

Observed output: `{'genesymbol': 'CYP2C19', 'diplotype': '*2/*2', 'generesult': 'Poor Metabolizer'}`, then recommendations in three clinical settings (for example, for ACS/PCI cardiovascular indications, strength Strong: "Avoid clopidogrel if possible. Use prasugrel or ticagrelor at standard dose if no contraindication."). The CPIC tables are updated; check the printed text against the guideline version you cite.

**Step 5: read PharmVar definitions as variants.** Save as `pharmvar.py`.

```python
import io, urllib.request, zipfile
URL = "https://www.pharmvar.org/get-download-file?name=CYP2D6&refSeq=ALL&fileType=zip&version=current"
z = zipfile.ZipFile(io.BytesIO(urllib.request.urlopen(URL, timeout=120).read()))
root = z.namelist()[0].split("/")[0]                      # folder name carries the PharmVar version
heads = [l[1:].split()[0] for l in z.read(f"{root}/CYP2D6.haplotypes.fasta").decode().splitlines() if l.startswith(">")]
print(root, "|", len(heads), "named haplotypes |", len({h.split('*')[1].split('.')[0] for h in heads}),
      "distinct core numbers |", sum("." in h for h in heads), "with a suballele suffix")
for line in z.read(f"{root}/GRCh38/CYP2D6_4.001.vcf").decode().splitlines():
    if not line.startswith("#"):
        print(*line.split("\t")[:5], line.split("\t")[7])
```

Observed output (December 2026): `CYP2D6-6.2.29 | 568 named haplotypes | 172 distinct core numbers | 396 with a suballele suffix`, then the 16 GRCh38 variants that define *CYP2D6*\*4.001, among them rs3892097 (`C>T`, annotated `splice_defect`) at chr22:42128945. The numbers move with each PharmVar release, which is why the folder name (the PharmVar version) belongs in every report.

## 3. Advanced

### 3.1 CYP2D6: deletions, duplications and hybrids with CYP2D7

*CYP2D6* sits on chromosome 22 next to the pseudogenes *CYP2D7* and *CYP2D8P*, and their sequences are highly similar. Unequal crossover and gene conversion create whole-gene deletions (\*5), tandem duplications (xN) and hybrid genes in which part of *CYP2D6* is replaced by *CYP2D7* sequence (for example \*13, \*36, \*68). The PharmVar tutorial on *CYP2D6* structural variation sets out terms, detection methods and reporting recommendations ([Turner et al. 2023a](https://doi.org/10.1002/cpt.3044)).

Why it matters: the activity score depends on the number of functional copies. A caller that misses a deletion reads the single remaining copy as homozygous, so \*1/\*5 (AS 1.0, intermediate) becomes \*1/\*1 (AS 2.0, normal); a missed duplication turns \*1x2/\*4 (AS 2.0, normal) into \*1/\*4 (AS 1.0, intermediate).

Short-read callers estimate **total copy number** from read depth against a control region, and then tell the genes apart using **paralog-differentiating sites**, positions where the *CYP2D6* and *CYP2D7* sequences differ. The fraction of reads with the *CYP2D6* base at such a site gives the ratio of *CYP2D6*-type to *CYP2D7*-type copies.

> **Worked example: reading copy number from a differentiating site.** A normal person has two *CYP2D6* and two *CYP2D7* copies, so reads at a differentiating site carry the *CYP2D6* base with expected fraction $f = 2/4 = 0.50$. With one \*5 deletion: 1 *CYP2D6* + 2 *CYP2D7* copies, $f = 1/3 = 0.33$ and total depth is three-quarters of normal. With a duplication (\*1x2/\*1): 3 + 2, $f = 3/5 = 0.60$. A hybrid shows up as a *change* in $f$ along the gene: for example, \*1 plus a \*36 hybrid with a *CYP2D7*-type exon 9 reads $f = 0.50$ in the upstream exons but $1/4 = 0.25$ at an exon 9 site. How reliably does 30× WGS separate 0.50 from 0.33? At 30× genome-wide, each haploid copy gets about 15× coverage, so about 60 informative reads at a site in a normal sample and 45 in a deletion sample. Using the midpoint threshold 0.417 and the binomial distribution (independent reads, no mapping bias, an idealised model):
>
> | Informative sites pooled | Normal called deletion | Deletion called normal |
> |---|---|---|
> | 1 | 7.8% | 13.5% |
> | 5 | 0.2% | 0.5% |
> | 10 | 0.0% | 0.01% |
>
> One site is not enough; callers therefore pool many sites and also use total depth. With 5× per copy (20 and 15 reads) the single-site error is 25% and 20%, which is why very low depth fails. Real data add mapping bias and correlated errors, so treat the table as a lower bound on the error.

The binomial table above can be reproduced in a few lines. A site is called "deletion" when the *CYP2D6*-type fraction falls below the midpoint 5/12 of 1/2 and 1/3; the two error rates are the binomial tail probabilities for 60 informative reads per site in a normal sample and 45 in a deletion sample:

```python
from scipy.stats import binom

threshold = 5 / 12                        # midpoint of 1/2 (two CYP2D6 copies) and 1/3 (one deleted)
for sites in (1, 5, 10):
    n_norm, n_del = 60 * sites, 45 * sites
    normal_as_deletion = binom.cdf(int(threshold * n_norm - 1e-9), n_norm, 1 / 2)
    deletion_as_normal = binom.sf(int(threshold * n_del - 1e-9), n_del, 1 / 3)
    print(sites, f"{100 * normal_as_deletion:.2f}%", f"{100 * deletion_as_normal:.2f}%")
```

Run here, it gives 7.75% and 13.48% for one site, 0.16% and 0.50% for five, and 0.00% and 0.01% for ten, matching the table (the table rounds 0.16% to 0.2%). Replacing the read counts by 20 and 15 (about 5× per copy) gives 25.2% and 20.3% for a single site, the figures quoted in the text after the table.

### 3.2 Star-allele callers and benchmark findings

| Tool | Approach | Notes (verified) |
|---|---|---|
| Stargazer | Variants plus read-depth copy number; many genes | Recalled 100% of 92 star alleles present in GeT-RM consensus genotypes across 28 pharmacogenes in 70 samples ([Lee et al. 2019](https://doi.org/10.1002/cpt.1552)) |
| Aldy | Combinatorial optimisation over allele combinations and copy-number configurations | Original method [Numanagić et al. 2018](https://doi.org/10.1038/s41467-018-03273-1); Aldy 4 adds long reads and a new phasing model ([Hari et al. 2023](https://doi.org/10.1101/gr.277075.122)) |
| Cyrius | *CYP2D6*-specific, WGS | 96.5% concordance with truth genotypes against 84–86.8% for other methods at first release, 99.3% after improvements ([Chen et al. 2021](https://doi.org/10.1038/s41397-020-00205-5)) |
| StellarPGx | Genome-graph variant detection, depth and combinatorial diplotype assignment | 99% CYP2D6 diplotype concordance against GeT-RM in 109 WGS samples, compared with Cyrius 98%, Aldy 82%, Stargazer 84% ([Twesigomwe et al. 2021](https://doi.org/10.1002/cpt.2173)) |
| PyPGx | SVM classifiers on copy-number profiles; Beagle phasing; 88 genes in the documentation | Successor to Stargazer; the project asks users to cite the ClinPharmSeq paper ([Lee et al. 2022](https://doi.org/10.1371/journal.pone.0272129)) |
| PharmCAT | Reads a VCF, matches PharmVar definitions, outputs guideline text | ([Sangkuhl et al. 2019](https://doi.org/10.1002/cpt.1568)) |

The rankings differ between papers, and this is itself a finding:

- A systematic comparison on 4,618 simulations and 75 GeT-RM genomes found that Aldy and Astrolabe called both common and rare diplotypes better than Stargazer, which was affected by population structure; Aldy was best at structural variants, and a consensus of tools had higher haplotype concordance but ambiguities when tools disagreed completely ([Twesigomwe et al. 2020](https://doi.org/10.1038/s41525-020-0135-2)).
- In a six-gene WGS comparison, Cyrius had the highest *CYP2D6* concordance at every setting, and different aligners or reference builds produced incorrect rare alleles in some samples ([Halman et al. 2024](https://doi.org/10.1111/cts.13911)).
- Simulating every known *CYP2D6* haplotype, Cyrius failed or misidentified 50 of 360 samples because it had not been updated for new alleles; BCyrius called 100% of minor star alleles against 85.6% (Cyrius), 92.2% (Aldy) and 87.8% (StellarPGx) ([Halman et al. 2025](https://doi.org/10.1002/prp2.70065)).
- In a multi-gene, multi-data-type comparison of PyPGx, ursaPGx, PharmCAT and Aldy, PyPGx and Aldy were the better general callers, ursaPGx (using Cyrius) the best for *CYP2D6*, and the commercial DRAGEN best for *CYP2D6* among the tools compared ([Gros-La-Faige et al. 2026](https://doi.org/10.1002/cpt.70365)).
- The SG10K_Health analysis used a consensus of Cyrius, Aldy and StellarPGx on 1,850 genomes and found 46% of the cohort with actionable *CYP2D6* variants and 14 candidate novel star alleles ([Maulana et al. 2024](https://doi.org/10.1038/s41598-024-67691-6)).

Lessons: (i) a caller's score depends on the version of the allele table, the truth set and the sample mix; (ii) a gene-specific caller beats a general one for *CYP2D6*, but must be kept current; (iii) when two good tools disagree, the disagreement is information, so use a consensus and send the discordant cases for review.

Callers that need aligned reads are run on a CRAM, and callers that need only a VCF on the slice from section 2.5. The commands below follow the Cyrius README and the PyPGx command-line documentation; they were not executed here (the CRAM is 16.5 GB, and Cyrius and PyPGx were not run in the build environment), so check the flags against the version you install.

```bash
# not executed here
BASE=https://ftp.sra.ebi.ac.uk/vol1/run/ERR324/ERR3242062
wget $BASE/HG01595.final.cram $BASE/HG01595.final.cram.crai          # 16.5 GB CRAM + index
wget https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa
echo "$PWD/HG01595.final.cram" > manifest.txt

# Cyrius: CYP2D6 from whole-genome alignments (the README suggests --reference for CRAM)
python3 star_caller.py --manifest manifest.txt --genome 38 --prefix HG01595 \
    --outDir cyrius_out --threads 4 --reference GRCh38_full_analysis_set_plus_decoy_hla.fa

# PyPGx: a gene without structural variation, from the VCF of section 2.5
pypgx run-ngs-pipeline CYP2C19 CYP2C19-pipeline --variants HG01595.pgx.vcf.gz --assembly GRCh38
```

Cyrius writes a `.tsv` with the sample, genotype and filter, and a `.json` with the total copy number, median depth and the raw star allele. Compare its *CYP2D6* diplotype with any second caller before reporting (lesson iii above).

### 3.3 Phasing problems

A genotype record tells you the alleles at each variant but not which chromosome carries them. With $h$ heterozygous sites there are $2^{h-1}$ ways to split them into two haplotypes: 1 for one site, 4 for three, 16 for five and 512 for ten. A star-allele caller resolves this by assuming the haplotypes are those in the PharmVar table. That works when each haplotype is already defined, and fails in three situations:

1. **Variants in trans or in cis.** Two heterozygous variants, one defining allele A and one defining allele B, give the same unphased genotype whether they sit on different chromosomes (A/B) or both on one chromosome (a combined A+B haplotype opposite \*1). The two readings can mean different phenotypes. The *CYP2C19* \*2/\*17 call (IM) is a convention of this kind: a single haplotype carrying both the \*2 and \*17 variants is not defined, so the pair is read as two alleles in trans.
2. **Duplications.** With three or more gene copies, which allele is duplicated is often unknown: \*1x2/\*4 and \*1/\*4x2 differ in AS (2.0 vs 1.0).
3. **Novel haplotypes.** Statistical phasing uses reference haplotypes; a rare haplotype that is absent from the reference panel is phased badly.

Remedies are read-backed phasing (WhatsHap-style) when reads span adjacent variants, long reads that span the whole gene, or family data. Among 100 1000 Genomes samples with long reads, phasing accuracy exceeded 98% with ONT and 96.5% with PacBio, and 77 genotypes in 58 of the 100 subjects were reassigned compared with the earlier calls ([Samarasinghe et al. 2025](https://doi.org/10.1002/cpt.70115)).

### 3.4 Long reads and targeted assays

- **Full-length gene reads.** A single read of 5–10 kb can span *CYP2D6* (4.4 kb). In 32 samples sequenced on a GridION, 52 alleles matched known star alleles and 12 were new or new subvariants, and duplications were detected from allelic balance ([Liau et al. 2019](https://doi.org/10.2217/pgs-2019-0080)).
- **Hybrid alleles.** Cas9-targeted nanopore sequencing with the CoLoRGen pipeline resolved *CYP2D6*–*CYP2D7* hybrids, and showed that the reference sample NA12878 should be updated to include the \*68 hybrid ([Rubben et al. 2022](https://doi.org/10.1371/journal.pgen.1010176)). Single-molecule sequencing characterised complex structural variation across the *CYP2D6*–*CYP2D7*–*CYP2D8* locus ([Turner et al. 2023b](https://doi.org/10.3389/fphar.2023.1195778)).
- **Whole-genome long reads.** In 20 pharmacogenes, genotype and phenotype concordance between short and long reads exceeded 99%, long reads found 19 novel star alleles and 106 novel suballeles that were submitted to PharmVar, and resolved 13 ambiguous *CYP2D6* structural variants ([Samarasinghe et al. 2025](https://doi.org/10.1002/cpt.70115)). The short-read side contributed nearly twice as many of the discordant calls.

The practical reading: long reads do not change common calls, they fix the hard 1–2% (hybrids, ambiguous duplications, novel alleles). That share is small but it concentrates in the very genes where a wrong call changes a prescription. HLA typing from long reads is discussed in [Chapter 10](../immunogenomics/#32-hla-typing-from-long-reads-and-graph-references-expression-and-loh).

### 3.5 Pre-emptive panel testing, PREPARE and cost-effectiveness

The old model orders one test when one drug is prescribed ("reactive"). **Pre-emptive** testing genotypes a panel once and stores the result for later prescriptions. [Van Driest et al. 2013](https://doi.org/10.1038/clpt.2013.229) counted the clinically actionable genotypes among 10,000 patients tested pre-emptively, an early estimate of how often a stored result would be used.

PREPARE was the first large randomised test of the idea. It was an open-label, cluster-randomised crossover study in 18 hospitals, nine community health centres and 28 pharmacies in seven European countries. Participants were genotyped for 50 variants in 12 genes and, if actionable, treated by DPWG recommendations. The primary outcome was clinically relevant adverse drug reactions within 12 weeks: 21.0% against 27.7% in patients with an actionable result (odds ratio 0.70, 95% CI 0.54–0.91) ([Swen et al. 2023](https://doi.org/10.1016/S0140-6736%2822%2901841-4)). Of 6,944 patients, 97.7% reported European, Mediterranean or Middle Eastern ethnicity, so the result says little about East or Southeast Asia.

The follow-up cost-utility analysis in 6,930 patients found an incremental cost-effectiveness ratio (ICER) of €12,020 per QALY and described the strategy as marginally cost-effective at the threshold used; with the test cost excluded (the pre-emptive logic, since one panel serves many later drugs) the strategy was cost-saving ([Fragoulakis et al. 2025](https://doi.org/10.1016/j.eclinm.2025.103686)).

> **Worked example: the ICER.** The ICER is the extra cost per extra unit of health:
> $$\mathrm{ICER} = \frac{\Delta C}{\Delta Q} .$$
> The analysis reports a mean cost difference of €21.4 per patient and a QALY gain of 0.00178, so $\mathrm{ICER} = 21.4 / 0.00178 = 12{,}022$ euros per QALY, matching the reported €12,020 once rounding is allowed for. The QALY gain is tiny (about 0.65 quality-adjusted days) and measured on a visual analogue scale, so the ICER depends on a very small denominator. A change of €10 in the test cost moves it by about €5,600 per QALY. This is why the cost of the assay, the share of patients with an actionable result and the number of future prescriptions the single test serves dominate economic models.

For single gene–drug pairs the randomised evidence is uneven. In primary PCI, a *CYP2C19* genotype-guided choice of P2Y12 inhibitor was non-inferior for net adverse events (5.1% vs 5.9%) with less bleeding (9.8% vs 12.5%; hazard ratio 0.78, 95% CI 0.61–0.98) ([Claassens et al. 2019](https://doi.org/10.1056/nejmoa1907096)), whereas TAILOR-PCI (5,302 patients) had a primary event rate in loss-of-function carriers of 4.0% vs 5.9% (HR 0.66, 95% CI 0.43–1.02; P = 0.06), not significant at the powered effect size ([Pereira et al. 2020](https://doi.org/10.1001/jama.2020.12443)).

### 3.6 Why East and Southeast Asian frequencies differ

Pharmacogene allele frequencies differ between continents, sometimes by an order of magnitude. A meta-analysis of sequencing data from 56,945 unrelated individuals in five major populations derived frequencies of 176 *CYP* haplotypes and showed considerable differences between populations ([Zhou et al. 2017](https://doi.org/10.1002/cpt.690)). The reasons are not settled: drift and bottlenecks in each population's history are the default explanation, and selection from diet or xenobiotic exposure remains a hypothesis. A second reason for apparent differences is ascertainment: allele tables and function assignments were built mostly from European-ancestry studies, so alleles common elsewhere are less well characterised.

The table gives derived-allele frequencies for key variants from 1000 Genomes Phase 3 (retrieved from Ensembl in December 2026 and computed as printed there; KHV = Kinh in Ho Chi Minh City, about 99 individuals, so the numbers are imprecise; "n.o." = not observed in that group):

| Variant (star allele) | KHV | EAS | EUR | AFR |
|---|---|---|---|---|
| rs4244285 (*CYP2C19*\*2) | 28.3% | 31.3% | 14.5% | 17.0% |
| rs4986893 (*CYP2C19*\*3) | 4.0% | 5.6% | n.o. | 0.2% |
| rs12248560 (*CYP2C19*\*17) | 2.0% | 1.5% | 22.4% | 23.5% |
| rs1057910 (*CYP2C9*\*3) | 3.5% | 3.4% | 7.3% | 0.2% |
| rs1799853 (*CYP2C9*\*2) | n.o. | 0.1% | 12.4% | 0.8% |
| rs116855232 (*NUDT15* c.415C>T) | 6.1% | 9.5% | 0.2% | 0.1% |
| rs9923231 (*VKORC1* −1639A) | 84.3% | 88.5% | 38.8% | 5.5% |
| rs4149056 (*SLCO1B1* c.521C) | 10.1% | 12.3% | 16.1% | 1.4% |

Three consequences. First, *CYP2C19* poor metabolisers are about five times commoner in KHV than in Europeans (10.4% vs 2.1% by Hardy–Weinberg from the table), so clopidogrel resistance is commoner. Second, *NUDT15* c.415C>T is nearly absent in Europeans, which is why *TPMT* is the dominant thiopurine gene in European-ancestry patients but *NUDT15* must be tested in Asia; at q = 0.0606 in KHV, heterozygotes are $2 \times 0.0606 \times 0.9394 = 11.4\%$ and carriers of any copy 11.8%. Third, HLA-B\*15:02 has a frequency of 15.1% in a Kinh cord blood sample (Que et al. 2022) while the CPIC guideline reports an East Asian average of 6.9%, below 1% in Caucasians and not observed in Africans (Phillips et al. 2018): Kinh Vietnamese appear well above even the East Asian average (the methods and sampling differ, so compare cautiously). Guideline text that says "East Asian" is a poor proxy for Vietnam.

The frequency table above can be rebuilt from the Ensembl REST API. This script requests Phase 3 allele frequencies for five variants and pivots them by population:

```python
import requests, pandas as pd

# rsID: (label, forward-strand allele whose frequency is wanted)
RS = {"rs4244285": ("CYP2C19*2", "A"), "rs12248560": ("CYP2C19*17", "T"),
      "rs116855232": ("NUDT15 c.415C>T", "T"), "rs9923231": ("VKORC1 -1639G>A", "T"),
      "rs4149056": ("SLCO1B1 c.521T>C", "C")}
POPS = {f"1000GENOMES:phase_3:{p}": p for p in ["KHV", "EAS", "EUR", "AFR"]}
rows = []
for rs, (label, allele) in RS.items():
    r = requests.get(f"https://rest.ensembl.org/variation/human/{rs}",
                     params={"pops": 1, "content-type": "application/json"}, timeout=60)
    r.raise_for_status()
    for p in r.json()["populations"]:
        if p["population"] in POPS and p["allele"] == allele:
            rows.append((label, POPS[p["population"]], p["frequency"]))
t = pd.DataFrame(rows, columns=["variant", "pop", "af"])
print(t.pivot(index="variant", columns="pop", values="af")[list(POPS.values())].round(3))
```

Run in December 2026, it gives for *CYP2C19*\*2 0.283 (KHV), 0.312 (EAS), 0.145 (EUR) and 0.170 (AFR), and for *NUDT15* c.415C>T 0.061, 0.095, 0.002 and 0.001, the same values as the table. The allele must be named explicitly: the `minor_allele` field can be empty (it was for rs4244285), and an allele that is minor in one population can be major in another. Add further `rsID` entries to extend the table, and keep the KHV caveat that about 100 people give wide confidence intervals.

### 3.7 Association testing for new pharmacogenomic loci

Most known PGx genes were found by candidate-gene or small GWAS studies, but the same methods as in [Chapter 1](../genetic-variation/) apply, with three twists:

- **Phenotype definition.** Drug response is noisy: adverse drug reaction grading, dose at stable response, drug levels or time in therapeutic range. A binary SCAR case needs adjudication; a continuous outcome such as warfarin dose is better powered.
- **Large effects, small samples.** Single-gene effects are often very large (OR 4.5 per allele for *SLCO1B1* myopathy; a pooled OR of 117.6 for HLA-B\*58:01 and allopurinol SCARs in a living systematic review of 24 case–control studies, [Pham et al. 2025](https://doi.org/10.1038/s41598-025-16062-w)), so 85 cases were enough for a genome-wide significant locus (SEARCH). That does not make small studies safe: a small retrospective Vietnamese study with 37 patients gave a wide interval (Nguyen et al. 2023a).
- **HLA and structural variants.** Test HLA at two-field resolution as multi-allelic categories (allele carrier versus non-carrier, then conditional on the lead allele), and test copy number of *CYP2D6*, not just the SNVs. See [Chapter 10](../immunogenomics/#33-pharmacogenomic-hla-associations-in-southeast-asia) for the HLA examples and the low positive predictive value that results from low penetrance.

### 3.8 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Activity-score (additive) model | Enzyme activity is the sum of two allele values; thresholds map score to phenotype | Diplotype to phenotype for *CYP2D6*, *DPYD*, *CYP2C9* | CPIC tables, PharmCAT, PyPGx | Values are consensus, not measured; substrate-specific effects; phenoconversion ignored |
| Dosing regression | Linear on a transformed scale; genotype and covariates additive | Warfarin dose, tacrolimus dose | IWPC algorithm; Gage algorithm | Derived in specific ancestries; misses population-specific alleles |
| Likelihood or combinatorial star-allele callers | Observed variants and depth are explained by the best pair of known haplotypes | Star-allele and copy-number calling from sequence | Aldy, StellarPGx, Stargazer, PyPGx | Only reports alleles in the table; novel alleles are forced to the nearest known one |
| Read-depth and copy-number models | Depth is proportional to copy number after normalisation; paralog fractions are binomial | *CYP2D6* deletions, duplications, hybrids | Cyrius, Aldy, PyPGx (SVM) | Low depth, mapping bias, tandem repeats |
| Statistical phasing (HMM) | Haplotypes are mosaics of reference haplotypes | Cis/trans resolution, imputing star-allele SNVs | Beagle, SHAPEIT5 ([Chapter 1](../genetic-variation/#24-phasing-and-imputation)) | Poor for rare haplotypes and gene-conversion events |
| Association tests for new loci | Genotype–phenotype link under additive or HLA allele models | New drug-response loci; HLA carriage | PLINK, regenie, Fisher exact for HLA | Small $n$, outcome definition, ancestry confounding |
| Cost-effectiveness (decision or Markov) | Fixed costs, risks and utilities; ICER versus threshold | Health-technology assessment of tests | Decision trees, Markov models | Sensitive to test cost, actionability and QALY measurement ([Fragoulakis et al. 2025](https://doi.org/10.1016/j.eclinm.2025.103686)) |

**Which to choose.** For translating a result to a prescription, use the guideline's own activity-score table (any other will disagree with the guideline). For the genotyping step, use a gene-specific caller for *CYP2D6* and a general caller for the remaining genes, keep the PharmVar version fixed, and run two tools in parallel on a validation subset. For a new locus, treat PGx as ordinary association work (power, ancestry, outcome definition), and add structural and HLA testing explicitly. For an investment decision, run a cost-effectiveness model with a sensitivity analysis on test cost and on the fraction actionable before trusting a single ICER.

## 4. Future directions (2024–2026)

### 4.1 Research directions

- **Versioned, ancestry-aware allele tables.** Dynamic nomenclature already changes calls ([van der Maas et al. 2025](https://doi.org/10.3389/fphar.2025.1584658)); tools that carry the PharmVar version and confidence scores are an open need.
- **Long-read-first PGx.** Results above suggest long reads resolve phasing and structure in one assay, but calling software and population reference data are still maturing ([Samarasinghe et al. 2025](https://doi.org/10.1002/cpt.70115)).
- **Imputation of star alleles.** Using a population-matched panel to recover pharmacogene haplotypes from array data, with structural alleles handled by dedicated assays. VN1K provides a Vietnamese imputation panel ([Tran et al. 2026](https://doi.org/10.1038/s41467-026-75375-0)); no verified study testing it for star-allele recovery was found (December 2026).
- **Population-specific function.** Novel alleles found in Asian cohorts (14 candidate *CYP2D6* alleles in SG10K_Health, Maulana et al. 2024) have no assigned function; functional assays and drug-level data are needed. Even established values change: the CYP2D6 \*10 activity value was lowered from 0.5 to 0.25 by consensus (Caudle et al. 2020).
- **Randomised evidence outside Europe.** PREPARE enrolled almost entirely European, Mediterranean and Middle Eastern participants; a trial in East or Southeast Asia is missing.

### 4.2 Applications

- **Clinical implementation.** A pre-emptive panel for drugs with strong guideline support (clopidogrel, thiopurines, fluoropyrimidines, statins, carbamazepine, allopurinol), reported with the diplotype and the guideline version. See also the DPYD implementation guide ([Ho et al. 2025](https://doi.org/10.1002/cpt.3567)).
- **Vietnam: frequencies.** A targeted sequencing study of 100 pharmacogenes in 100 healthy Kinh people found 689 variants, 59 novel (8.6%), and Kinh frequencies close to East Asians and far from Africans, with significant differences at *NAT2*, *ABCG2*, *SLCO1B1* rs2306283 and *UGT1A1* ([Hang et al. 2025](https://doi.org/10.2147/pgpm.s520685)). A systematic review and meta-analysis of 46 datasets covering 108 variant representations across 25 pharmacogenes reported *CYP2C19*\*2 27.90%, \*3 5.74%, *VKORC1* −1639A 89.91% and *SLCO1B1* c.388A>G 75.95%, and concluded that Vietnamese frequencies are "East Asian-adjacent but not interchangeable with a generic East Asian reference": 18 of 20 variants in the principal comparison were within 5 percentage points of EAS, with larger differences for *ABCB1* 3435C>T (−19.9 points) and *CYP3A5*\*3 (−7.2 points) ([Hoang et al. 2026](https://doi.org/10.3389/fphar.2026.1921144)). Note that *SLCO1B1* c.388A>G is the common \*1b variant, not the risk-associated c.521T>C.
- **Vietnam: clinical studies.** *NUDT15* variants were found in about one-quarter (24.5%) of 102 Vietnamese children with acute lymphoblastic leukaemia; 68% of intermediate metabolisers had early neutropenia against 18.2% of normal metabolisers, and c.415C>T carriage had an odds ratio of 12 (95% CI 3.5–41.7) ([Nguyen et al. 2023b](https://doi.org/10.1016/j.xhgg.2023.100183)). In 113 Vietnamese patients with ACS undergoing PCI, *CYP2C19* poor-metaboliser status predicted 30-day major adverse cardiovascular events ([Nguyễn Duy et al. 2025](https://doi.org/10.2174/011871529x384209250812065418)). In a prospective Ho Chi Minh City study of allopurinol, HLA-B\*58:01 carriage had an odds ratio of 147 (95% CI 45–746) for SCARs against 395 tolerant controls, with an allele frequency of 7.3% in controls ([Do et al. 2020](https://doi.org/10.1186/s13075-020-02273-1)); the Kinh cord blood HLA-B\*58:01 frequency was 7.65% (Que et al. 2022).
- **Vietnam: reference data.** VN1K (1,011 unrelated Vietnamese, high-depth WGS, a pangenome graph and an imputation panel) lists drug-response genes among those with frequency differences from other populations ([Tran et al. 2026](https://doi.org/10.1038/s41467-026-75375-0)); see also [Chapter 1, Asian and Vietnamese reference data](../genetic-variation/#38-asian-and-vietnamese-reference-data). No verified Vietnamese randomised trial of pre-emptive PGx testing was found (December 2026).

## 5. Bridge to statistical genetics

PGx is population genetics with a prescription pad. Allele frequencies and Hardy–Weinberg proportions decide how many people a test affects (Section 1.3), and the ancestry match of the reference panel decides whether imputation and calling can be trusted ([Chapter 1](../genetic-variation/#38-asian-and-vietnamese-reference-data)). The same GWAS machinery finds new response loci (Section 3.7), and a polygenic score can add a small background effect on top of a large-effect variant. HLA typing and PPV arithmetic are in [Chapter 10](../immunogenomics/#33-pharmacogenomic-hla-associations-in-southeast-asia) and [Chapter 9](../cancer-genomics/#38-worked-example-ppv-and-npv-of-a-multi-cancer-early-detection-test), and germline pharmacogenes also matter in oncology (*DPYD*, *UGT1A1*, *TPMT*). The unique element is the **decision threshold**: a statistically perfect association is useful only if a cheaper, safer alternative exists and the number needed to genotype is acceptable.

## 6. Exercises

<details>
<summary>1. Give the CYP2D6 activity score and phenotype for &ast;1/&ast;5, &ast;10/&ast;10 and &ast;1x3/&ast;4.</summary>

\*1/\*5: $1 + 0 = 1.0$, intermediate. \*10/\*10: $0.25 + 0.25 = 0.5$, intermediate. \*1x3/\*4: $3 \times 1 + 0 = 3.0$, ultrarapid ($\mathrm{AS} \gt 2.25$). Under the old CPIC cut-offs AS 1.0 was normal; the consensus moved it to intermediate.
</details>

<details>
<summary>2. A population has CYP2C19 &ast;2 = 0.30 and &ast;3 = 0.05 and no &ast;17. What fraction are poor and intermediate metabolisers?</summary>

$q = 0.35$. PM $= q^2 = 0.1225$ (12.3%). IM $= 2q(1-q) = 2 \times 0.35 \times 0.65 = 0.455$ (45.5%). NM $= 0.65^2 = 0.4225$.
</details>

<details>
<summary>3. Using the IWPC equation, estimate the daily dose for a 50-year-old White patient, 170 cm, 70 kg, VKORC1 A/G, CYP2C9 &ast;1/&ast;2, no inducer or amiodarone.</summary>

$\sqrt{\text{weekly}} = 5.6044 - 0.2614 \times 5 + 0.0087 \times 170 + 0.0128 \times 70 - 0.8677 - 0.5211 = 5.2836$. Weekly dose $= 5.2836^2 = 27.9$ mg, so $27.9/7 = 4.0$ mg/day.
</details>

<details>
<summary>4. Carrier frequency of a risk allele is 20%, and 25 carriers must switch drug to prevent one adverse reaction. What is the number needed to genotype?</summary>

$\mathrm{NNG} = \mathrm{NNT}/(\text{actionable fraction}) = 25/0.20 = 125$. If the allele frequency is 0.1, the carrier frequency under Hardy–Weinberg is $1 - 0.9^2 = 0.19$ (not 0.20), a reminder to convert allele frequency to carrier frequency first.
</details>

<details>
<summary>5. What allele fraction of CYP2D6-type reads at a paralog-differentiating site do you expect for &ast;1/&ast;1x2, and why is that not enough to call a duplication?</summary>

Three CYP2D6 and two CYP2D7 copies give $3/5 = 0.60$. It is not enough alone because noise at one site (about 60 informative reads at 30×) overlaps neighbouring values, and a hybrid also changes the fraction; callers pool many sites and use total depth against a control region.
</details>

<details>
<summary>6. An array reports CYP2C19 &ast;1/&ast;1 for a Vietnamese patient and the clinic prescribes standard-dose clopidogrel. Name two reasons the call may be wrong.</summary>

First, the array may not probe a relevant variant (for example a rarer no-function allele), and variants that are not tested default silently to \*1. Second, a probe for \*2 or \*3 can fail quality control or be disturbed by a nearby variant, giving a missed call. Check which alleles were tested, and confirm with an independent assay when the decision is clinically important.
</details>

<details>
<summary>7. A test costs an extra EUR 300 per patient and adds 0.02 QALYs. What is the ICER, and what happens if the extra cost halves?</summary>

$\mathrm{ICER} = 300/0.02 = 15{,}000$ euros per QALY. With the extra cost halved to 150 euros (everything else unchanged) the ICER is $150/0.02 = 7{,}500$ euros per QALY.
</details>
