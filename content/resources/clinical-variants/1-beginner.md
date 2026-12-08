---
title: "1. Beginner"
linkTitle: "Beginner"
weight: 1
math: true
---

## 1.1 The problem and the vocabulary

A rare-disease genome contains roughly four to five million differences from the reference, and almost all are harmless. The clinical question is narrow: *is one of these variants the cause of this person's disease?* The answer is not a p-value from a study. It is a **classification of a variant**, made by combining many small pieces of evidence, in five classes:

| Class | Meaning | Typical action |
|---|---|---|
| Pathogenic (P) | Causes disease (posterior probability of 0.99 or more) | Report; test relatives |
| Likely pathogenic (LP) | Probably causes disease (0.90 to 0.99) | Report; act with care |
| Variant of uncertain significance (VUS) | Not enough evidence either way | Do not use for clinical decisions; re-evaluate later |
| Likely benign (LB) | Probably harmless | Usually not reported |
| Benign (B) | Harmless | Not reported |

The probability thresholds are those of the Bayesian model of [Tavtigian et al. 2018](https://doi.org/10.1038/gim.2017.210), which turned the original qualitative rules into mathematics.

Words you need:

- **Proband**: the affected person who is sequenced first. A **trio** is proband plus both parents.
- **Penetrance**: the share of people with the genotype who develop the disease. **Expressivity**: how severe it is in those who do.
- **Mode of inheritance**: autosomal dominant (one altered copy is enough), autosomal recessive (two altered copies, either homozygous or compound heterozygous *in trans*), X-linked, de novo (new in the child, absent from both parents).
- **Loss of function (LoF)**: a variant predicted to remove the gene's product (nonsense, frameshift, canonical splice site, whole-exon deletion). **Haploinsufficiency**: one working copy is not enough.
- **Allelic and genetic heterogeneity**: many different variants in one gene cause the same disease, and many different genes cause one clinical picture. Both lower the frequency any single causal allele can have.
- **HGVS** is the naming standard for variants (for example *P3H1* c.1170+5G\>C: coding-DNA position 1170, then five bases into the intron, a G to C change).

## 1.2 The data you meet

| Resource | What it holds | Use |
|---|---|---|
| ClinVar ([Landrum et al. 2018](https://doi.org/10.1093/nar/gkx1153)) | Laboratory and expert-panel classifications, with a review status of 0 to 4 stars | Prior assertions; check star level and conflicts |
| gnomAD ([Karczewski et al. 2020](https://doi.org/10.1038/s41586-020-2308-7)); v4 has [807,162 individuals](https://gnomad.broadinstitute.org/news/2023-11-gnomad-v4-0/) (730,947 exomes, 76,215 genomes) | Allele counts by genetic ancestry group | Frequency evidence (BA1, BS1, PM2) |
| ClinGen ([clinicalgenome.org](https://clinicalgenome.org/)) | Gene–disease validity, dosage sensitivity, expert-panel rules, SVI recommendations | Which genes count; how to apply each criterion |
| Human Phenotype Ontology ([Köhler et al. 2021](https://doi.org/10.1093/nar/gkaa1043)) | A controlled vocabulary of phenotypic abnormalities | Machine-readable phenotypes for prioritisation |
| VN1K ([Tran et al. 2026](https://doi.org/10.1038/s41467-026-75375-0)) | 1,011 unrelated Kinh Vietnamese genomes | Local frequency evidence (section 3.10) |

## 1.3 The ACMG/AMP 2015 criteria

The joint guideline of the American College of Medical Genetics and Genomics and the Association for Molecular Pathology ([Richards et al. 2015](https://doi.org/10.1038/gim.2015.30)) defines 28 criteria, 16 for pathogenicity and 12 for benignity. Each has a code (a letter group for strength, then a number) and a nominal strength.

| Strength | Pathogenic criteria (abbreviated) | Benign criteria (abbreviated) |
|---|---|---|
| Stand-alone | | BA1: allele frequency above 5% |
| Very strong | PVS1: predicted null variant in a gene where LoF causes disease | |
| Strong | PS1 same amino-acid change as a known pathogenic variant; PS2 confirmed de novo; PS3 damaging functional assay; PS4 enriched in affected people | BS1 frequency greater than expected for the disease; BS2 seen in healthy adults; BS3 normal functional assay; BS4 no segregation |
| Moderate | PM1 hotspot or critical domain; PM2 absent or rare in controls; PM3 in trans with a pathogenic variant (recessive); PM4 length change; PM5 novel missense at a residue with a known pathogenic missense; PM6 assumed de novo | |
| Supporting | PP1 co-segregation; PP2 missense in a gene intolerant of missense; PP3 computational evidence; PP4 specific phenotype; PP5 reputable source | BP1 missense in a gene where truncation causes disease; BP2 in trans with a dominant pathogenic variant or in cis; BP3 in-frame change in a repeat; BP4 computational evidence; BP5 alternative cause found; BP6 reputable source; BP7 synonymous without splice effect |

The 2015 rules combine them like this (V = very strong, S = strong, M = moderate, P = supporting):

- **Pathogenic**: V + (≥1 S, or ≥2 M, or 1 M + 1 P, or ≥2 P); or ≥2 S; or 1 S + (≥3 M, or 2 M + ≥2 P, or 1 M + ≥4 P).
- **Likely pathogenic**: V + 1 M; or 1 S + 1–2 M; or 1 S + ≥2 P; or ≥3 M; or 2 M + ≥2 P; or 1 M + ≥4 P.
- **Benign**: BA1, or ≥2 strong benign. **Likely benign**: 1 strong + 1 supporting benign, or ≥2 supporting benign.
- Anything else, and any mixture of pathogenic and benign evidence that is not resolved, is a **VUS**.

## 1.4 Worked example: combining evidence, then converting to points

A novel missense variant in a dominant disease gene has three pieces of evidence: a validated functional assay showing loss of function (PS3, strong), absence from gnomAD (PM2, which ClinGen now applies at supporting strength; section 3.1) and a REVEL score of 0.80, which falls in the moderate pathogenic band (section 3.2).

*By the 2015 table*: 1 strong + 1 moderate + 1 supporting is "1 S + 1–2 M", so the variant is **likely pathogenic**.

*By points.* [Tavtigian et al. 2020](https://doi.org/10.1002/humu.24088) showed that the strength categories behave like log-odds and can be added as integers: supporting 1, moderate 2, strong 4, very strong 8 (benign evidence is negative). The key assumption is that very strong evidence is odds of pathogenicity of 350 to 1, and each lower level takes a power of that: strong $350^{1/2} = 18.7$, moderate $350^{1/4} = 4.3$, supporting $350^{1/8} = 2.08$. For $x$ points the likelihood ratio is

$$
\mathrm{LR}(x) = 350^{x/8}, \qquad \text{posterior odds} = \mathrm{LR}(x) \times \frac{\pi}{1-\pi}, \qquad \pi = 0.10 .
$$

The prior $\pi = 0.10$ is the assumed probability that a variant that has reached a clinical laboratory is pathogenic. Our variant has $4 + 1 + 2 = 7$ points:

1. $\mathrm{LR} = 350^{7/8} = 168.3$.
2. Prior odds $= 0.10/0.90 = 0.111$, so posterior odds $= 168.3 \times 0.111 = 18.7$.
3. Posterior probability $= 18.7/(1 + 18.7) = 0.949$.

That is between 0.90 and 0.99, so likely pathogenic, in agreement with the table. The points scale ([Tavtigian et al. 2020](https://doi.org/10.1002/humu.24088)) gives these classes:

| Points | LR | Posterior | Class |
|---|---|---|---|
| 10 or more | 1514 or more | 0.994 or more | Pathogenic |
| 6 to 9 | 81 to 728 | 0.900 to 0.988 | Likely pathogenic |
| 0 to 5 | 1 to 38.9 | 0.100 to 0.812 | VUS |
| −1 to −6 | 0.48 to 0.012 | 0.051 to 0.001 | Likely benign |
| −7 or fewer | 0.006 or less | below 0.001 | Benign |

Mixed evidence cancels: add BS1 (strong benign, −4) and the variant has 3 points, LR 9.0, posterior 0.50, a **VUS**. The 2015 table says "unresolved conflict, VUS" in words; the points give the same answer with a number. [Tavtigian et al. 2018](https://doi.org/10.1038/gim.2017.210) found that only 2 of the 18 combining rules in the 2015 table were mathematically inconsistent with the Bayesian model.

Fig. 14.1 plots the whole curve, with both versions of this variant on it.

{{< figure src="images/guide/g14_points.png" caption="**Fig. 14.1 | Evidence points and the posterior probability of pathogenicity.** Likelihood ratio 350^(points/8) applied to a prior of 0.10, as in the worked example. Shaded bands are the point classes: benign (B), likely benign (LB), uncertain (VUS), likely pathogenic (LP) and pathogenic (P); dashed lines mark the 0.90 and 0.99 posteriors that define those classes. Red, the variant with PS3, PM2 and PP3 (7 points, posterior 0.949); blue, the same variant once a strong benign criterion is added (3 points, posterior 0.500). Curve computed from the formula." >}}

## 1.5 Worked example: the maximum credible allele frequency

A disease allele cannot be more common than the disease allows. [Whiffin et al. 2017](https://doi.org/10.1038/gim.2017.26) turned this into a calculation. For a dominant disease,

$$
\mathrm{AF}_{\max} = \text{prevalence} \times \tfrac{1}{2} \times \text{allelic contribution} \times \frac{1}{\text{penetrance}} .
$$

The $\tfrac{1}{2}$ converts people to chromosomes (a heterozygote has one affected copy among two). The **allelic contribution** is the largest share of all cases that one variant could plausibly explain; for a disease with many causal alleles it is small. Their own example is hypertrophic cardiomyopathy: prevalence 1/500, penetrance 0.5, and allelic contribution 0.02 give $\mathrm{AF}_{\max} = 4.0 \times 10^{-5}$.

*Illustrative numbers* for a new dominant disorder: prevalence 1 in 5,000, no single allele above 5% of cases, penetrance 0.8:

$$
\mathrm{AF}_{\max} = \frac{1}{5000} \times \frac{1}{2} \times 0.05 \times \frac{1}{0.8} = 6.25 \times 10^{-6}.
$$

At an allele number of 1,400,000 (the exome part of gnomAD v4 has up to 1,461,894 chromosomes) the expected allele count if the variant were exactly this common is $\lambda = 6.25 \times 10^{-6} \times 1.4 \times 10^6 = 8.75$. The most observed copies we should tolerate is the upper bound of the one-sided 95% Poisson interval, the smallest $k$ with $P(X \le k) \ge 0.95$. Here $P(X \le 13) = 0.938$ and $P(X \le 14) = 0.966$, so the tolerated count is **14**.

- A variant seen 3 times is compatible with causing this disease.
- A variant seen 40 times ($\mathrm{AF} = 2.9 \times 10^{-5}$; its 95% lower bound, the filtering allele frequency, is $2.2 \times 10^{-5}$) is about 3.5 times too common: it supports BS1, and a variant that common should not be prioritised.

Do the same check *within each genetic ancestry group*, not on the global frequency. A variant with 20 copies in 50,000 East Asian chromosomes ($4 \times 10^{-4}$) fails this test even if its global frequency of $10^{-5}$ passes it. Section 3.3 returns to this.

## 1.6 Public datasets for practice

All of these are open downloads (sizes checked December 2026). They are enough to rehearse the whole workflow without any patient data.

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| ClinVar VCF, GRCh38 | `ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz` (file date 2026-11-29) | One record per variant with aggregate classification (`CLNSIG`), review status (`CLNREVSTAT`), gene and consequence | 202 MB | Prior assertions; star-level filtering (section 2.4) |
| ClinVar `variant_summary.txt.gz` | `ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz` | Tab-delimited table, one row per variant per assembly, with disease names and submitter counts | 459 MB | Counting conflicts and VUS by gene (section 3.11) |
| gnomAD v4.1 exomes, sites VCF | `gs://gcp-public-data--gnomad/release/4.1/vcf/exomes/gnomad.exomes.v4.1.sites.chr22.vcf.bgz` (also under `https://storage.googleapis.com/`) | Allele counts by genetic ancestry group; one file per chromosome | 5.06 GB for chr22 | Frequency filters, BA1/BS1/PM2 (sections 1.5 and 3.3); for a single variant use the GraphQL API instead |
| ClinGen gene–disease validity and dosage sensitivity | `search.clinicalgenome.org/kb/gene-validity/download` (CSV); `ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv` | Curated gene–disease classifications; haploinsufficiency and triplosensitivity scores per gene | 1.1 MB; 0.25 MB | Step 8 of section 2.1; CNV scoring (section 3.6) |
| Human Phenotype Ontology annotations | `purl.obolibrary.org/obo/hp/hpoa/phenotype.hpoa` | Disease-to-HPO-term annotations | 36 MB | Phenotype-driven ranking (section 3.7) |
| Exomiser CLI and data | `data.monarchinitiative.org/exomiser/latest/` (listing in December 2026: `exomiser-cli-14.0.0-distribution.zip`, `2406_hg38.zip`, `2406_phenotype.zip`) | Phenotype-driven variant ranking; the distribution ships a Pfeiffer syndrome example (*FGFR2*) | 76 MB program; 23.5 GB hg38 data; 6.2 GB phenotype data | Practising section 3.7 on a case with a known answer; newer releases may exist, so match the program and data versions |
