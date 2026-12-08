---
title: "3. Advanced"
linkTitle: "Advanced"
weight: 3
math: true
---

## 3.1 CYP2D6: deletions, duplications and hybrids with CYP2D7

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

## 3.2 Star-allele callers and benchmark findings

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

## 3.3 Phasing problems

A genotype record tells you the alleles at each variant but not which chromosome carries them. With $h$ heterozygous sites there are $2^{h-1}$ ways to split them into two haplotypes: 1 for one site, 4 for three, 16 for five and 512 for ten. A star-allele caller resolves this by assuming the haplotypes are those in the PharmVar table. That works when each haplotype is already defined, and fails in three situations:

1. **Variants in trans or in cis.** Two heterozygous variants, one defining allele A and one defining allele B, give the same unphased genotype whether they sit on different chromosomes (A/B) or both on one chromosome (a combined A+B haplotype opposite \*1). The two readings can mean different phenotypes. The *CYP2C19* \*2/\*17 call (IM) is a convention of this kind: a single haplotype carrying both the \*2 and \*17 variants is not defined, so the pair is read as two alleles in trans.
2. **Duplications.** With three or more gene copies, which allele is duplicated is often unknown: \*1x2/\*4 and \*1/\*4x2 differ in AS (2.0 vs 1.0).
3. **Novel haplotypes.** Statistical phasing uses reference haplotypes; a rare haplotype that is absent from the reference panel is phased badly.

Remedies are read-backed phasing (WhatsHap-style) when reads span adjacent variants, long reads that span the whole gene, or family data. Among 100 1000 Genomes samples with long reads, phasing accuracy exceeded 98% with ONT and 96.5% with PacBio, and 77 genotypes in 58 of the 100 subjects were reassigned compared with the earlier calls ([Samarasinghe et al. 2025](https://doi.org/10.1002/cpt.70115)).

## 3.4 Long reads and targeted assays

- **Full-length gene reads.** A single read of 5–10 kb can span *CYP2D6* (4.4 kb). In 32 samples sequenced on a GridION, 52 alleles matched known star alleles and 12 were new or new subvariants, and duplications were detected from allelic balance ([Liau et al. 2019](https://doi.org/10.2217/pgs-2019-0080)).
- **Hybrid alleles.** Cas9-targeted nanopore sequencing with the CoLoRGen pipeline resolved *CYP2D6*–*CYP2D7* hybrids, and showed that the reference sample NA12878 should be updated to include the \*68 hybrid ([Rubben et al. 2022](https://doi.org/10.1371/journal.pgen.1010176)). Single-molecule sequencing characterised complex structural variation across the *CYP2D6*–*CYP2D7*–*CYP2D8* locus ([Turner et al. 2023b](https://doi.org/10.3389/fphar.2023.1195778)).
- **Whole-genome long reads.** In 20 pharmacogenes, genotype and phenotype concordance between short and long reads exceeded 99%, long reads found 19 novel star alleles and 106 novel suballeles that were submitted to PharmVar, and resolved 13 ambiguous *CYP2D6* structural variants ([Samarasinghe et al. 2025](https://doi.org/10.1002/cpt.70115)). The short-read side contributed nearly twice as many of the discordant calls.

The practical reading: long reads do not change common calls, they fix the hard 1–2% (hybrids, ambiguous duplications, novel alleles). That share is small but it concentrates in the very genes where a wrong call changes a prescription. HLA typing from long reads is discussed in [Chapter 10](../../immunogenomics/3-advanced/#32-hla-typing-from-long-reads-and-graph-references-expression-and-loh).

## 3.5 Pre-emptive panel testing, PREPARE and cost-effectiveness

The old model orders one test when one drug is prescribed ("reactive"). **Pre-emptive** testing genotypes a panel once and stores the result for later prescriptions. [Van Driest et al. 2013](https://doi.org/10.1038/clpt.2013.229) counted the clinically actionable genotypes among 10,000 patients tested pre-emptively, an early estimate of how often a stored result would be used.

PREPARE was the first large randomised test of the idea. It was an open-label, cluster-randomised crossover study in 18 hospitals, nine community health centres and 28 pharmacies in seven European countries. Participants were genotyped for 50 variants in 12 genes and, if actionable, treated by DPWG recommendations. The primary outcome was clinically relevant adverse drug reactions within 12 weeks: 21.0% against 27.7% in patients with an actionable result (odds ratio 0.70, 95% CI 0.54–0.91) ([Swen et al. 2023](https://doi.org/10.1016/S0140-6736%2822%2901841-4)). Of 6,944 patients, 97.7% reported European, Mediterranean or Middle Eastern ethnicity, so the result says little about East or Southeast Asia.

The follow-up cost-utility analysis in 6,930 patients found an incremental cost-effectiveness ratio (ICER) of €12,020 per QALY and described the strategy as marginally cost-effective at the threshold used; with the test cost excluded (the pre-emptive logic, since one panel serves many later drugs) the strategy was cost-saving ([Fragoulakis et al. 2025](https://doi.org/10.1016/j.eclinm.2025.103686)).

> **Worked example: the ICER.** The ICER is the extra cost per extra unit of health:
> $$\mathrm{ICER} = \frac{\Delta C}{\Delta Q} .$$
> The analysis reports a mean cost difference of €21.4 per patient and a QALY gain of 0.00178, so $\mathrm{ICER} = 21.4 / 0.00178 = 12{,}022$ euros per QALY, matching the reported €12,020 once rounding is allowed for. The QALY gain is tiny (about 0.65 quality-adjusted days) and measured on a visual analogue scale, so the ICER depends on a very small denominator. A change of €10 in the test cost moves it by about €5,600 per QALY. This is why the cost of the assay, the share of patients with an actionable result and the number of future prescriptions the single test serves dominate economic models.

For single gene–drug pairs the randomised evidence is uneven. In primary PCI, a *CYP2C19* genotype-guided choice of P2Y12 inhibitor was non-inferior for net adverse events (5.1% vs 5.9%) with less bleeding (9.8% vs 12.5%; hazard ratio 0.78, 95% CI 0.61–0.98) ([Claassens et al. 2019](https://doi.org/10.1056/nejmoa1907096)), whereas TAILOR-PCI (5,302 patients) had a primary event rate in loss-of-function carriers of 4.0% vs 5.9% (HR 0.66, 95% CI 0.43–1.02; P = 0.06), not significant at the powered effect size ([Pereira et al. 2020](https://doi.org/10.1001/jama.2020.12443)).

## 3.6 Why East and Southeast Asian frequencies differ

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

## 3.7 Association testing for new pharmacogenomic loci

Most known PGx genes were found by candidate-gene or small GWAS studies, but the same methods as in [Chapter 1](../../genetic-variation/) apply, with three twists:

- **Phenotype definition.** Drug response is noisy: adverse drug reaction grading, dose at stable response, drug levels or time in therapeutic range. A binary SCAR case needs adjudication; a continuous outcome such as warfarin dose is better powered.
- **Large effects, small samples.** Single-gene effects are often very large (OR 4.5 per allele for *SLCO1B1* myopathy; a pooled OR of 117.6 for HLA-B\*58:01 and allopurinol SCARs in a living systematic review of 24 case–control studies, [Pham et al. 2025](https://doi.org/10.1038/s41598-025-16062-w)), so 85 cases were enough for a genome-wide significant locus (SEARCH). That does not make small studies safe: a small retrospective Vietnamese study with 37 patients gave a wide interval (Nguyen et al. 2023a).
- **HLA and structural variants.** Test HLA at two-field resolution as multi-allelic categories (allele carrier versus non-carrier, then conditional on the lead allele), and test copy number of *CYP2D6*, not just the SNVs. See [Chapter 10](../../immunogenomics/3-advanced/#33-pharmacogenomic-hla-associations-in-southeast-asia) for the HLA examples and the low positive predictive value that results from low penetrance.

## 3.8 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Activity-score (additive) model | Enzyme activity is the sum of two allele values; thresholds map score to phenotype | Diplotype to phenotype for *CYP2D6*, *DPYD*, *CYP2C9* | CPIC tables, PharmCAT, PyPGx | Values are consensus, not measured; substrate-specific effects; phenoconversion ignored |
| Dosing regression | Linear on a transformed scale; genotype and covariates additive | Warfarin dose, tacrolimus dose | IWPC algorithm; Gage algorithm | Derived in specific ancestries; misses population-specific alleles |
| Likelihood or combinatorial star-allele callers | Observed variants and depth are explained by the best pair of known haplotypes | Star-allele and copy-number calling from sequence | Aldy, StellarPGx, Stargazer, PyPGx | Only reports alleles in the table; novel alleles are forced to the nearest known one |
| Read-depth and copy-number models | Depth is proportional to copy number after normalisation; paralog fractions are binomial | *CYP2D6* deletions, duplications, hybrids | Cyrius, Aldy, PyPGx (SVM) | Low depth, mapping bias, tandem repeats |
| Statistical phasing (HMM) | Haplotypes are mosaics of reference haplotypes | Cis/trans resolution, imputing star-allele SNVs | Beagle, SHAPEIT5 ([Chapter 1](../../genetic-variation/2-intermediate/#24-phasing-and-imputation)) | Poor for rare haplotypes and gene-conversion events |
| Association tests for new loci | Genotype–phenotype link under additive or HLA allele models | New drug-response loci; HLA carriage | PLINK, regenie, Fisher exact for HLA | Small $n$, outcome definition, ancestry confounding |
| Cost-effectiveness (decision or Markov) | Fixed costs, risks and utilities; ICER versus threshold | Health-technology assessment of tests | Decision trees, Markov models | Sensitive to test cost, actionability and QALY measurement ([Fragoulakis et al. 2025](https://doi.org/10.1016/j.eclinm.2025.103686)) |

**Which to choose.** For translating a result to a prescription, use the guideline's own activity-score table (any other will disagree with the guideline). For the genotyping step, use a gene-specific caller for *CYP2D6* and a general caller for the remaining genes, keep the PharmVar version fixed, and run two tools in parallel on a validation subset. For a new locus, treat PGx as ordinary association work (power, ancestry, outcome definition), and add structural and HLA testing explicitly. For an investment decision, run a cost-effectiveness model with a sensitivity analysis on test cost and on the fraction actionable before trusting a single ICER.
