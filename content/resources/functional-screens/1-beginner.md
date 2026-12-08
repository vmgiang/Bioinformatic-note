---
title: "1. Beginner"
linkTitle: "Beginner"
weight: 1
math: true
---

## 1.1 What a pooled screen measures

Sequencing tells you which variants exist; it does not tell you which ones matter. A **functional screen** answers that directly: it makes many genetic changes in a population of cells, applies a selection, and counts how each change fares. Everything in this chapter shares one design.

1. Build a **library**: a pool of thousands to millions of distinct DNA sequences (guide RNAs, variant coding sequences, or reporter fragments), each of which carries a built-in barcode or *is* its own barcode.
2. Put the library into cells so that, ideally, each cell carries one member.
3. Apply a **selection** (growth for 14–21 days, a drug, sorting on a fluorescent marker, or simply the passage of time).
4. Sequence the barcodes **before and after** selection. A change in a barcode's share of the reads is the phenotype.

The table lists the families covered here.

| Family | What is changed | Readout | Typical question |
|---|---|---|---|
| CRISPR knockout (Cas9) | A double-strand break, repaired with indels that usually disrupt the gene | Guide counts | Which genes are essential, or required for drug response? |
| CRISPRi / CRISPRa | dCas9 fused to a repressor (KRAB) or an activator, no cutting | Guide counts | Which genes, promoters or enhancers matter when expression is turned down or up? |
| Base- and prime-editing screens | A defined nucleotide change at the endogenous locus | Guide counts, or the edited sequence | What does this amino-acid change do in its native context? |
| Saturation genome editing (SGE) | Every possible single-nucleotide variant in a region, written into the genome | Variant frequency by sequencing | Is each variant of a disease gene loss-of-function? |
| Deep mutational scanning (DMS) | Every amino-acid substitution, expressed from a plasmid or a landing pad | Variant frequency before and after selection or sorting | How does each substitution change stability, binding or activity? |
| MPRA and STARR-seq | A short DNA sequence placed in a reporter | RNA reads divided by DNA reads | Which sequences, and which alleles, drive expression? |

The first two use *guide abundance* as the readout. The others read the *variant itself*.

## 1.2 Vocabulary and data resources

| Term | Meaning |
|---|---|
| sgRNA, guide | The 20-nucleotide RNA that directs Cas9 (or dCas9) to a target |
| Coverage (representation) | Cells (or reads) per library member. 500× means about 500 cells carry each guide |
| MOI (multiplicity of infection) | Mean number of viral particles, hence guides, entering each cell; written $\lambda$ |
| LFC | $\log_2$ fold change of normalised counts, selected over reference |
| Non-targeting guide | A guide with no match in the genome; the null reference |
| Common essential / reference sets | Genes required in nearly all lines (CEG), and genes believed dispensable (NEG), used as positive and negative controls |
| Gene effect | A per-gene, per-cell-line fitness score from a model such as Chronos; 0 is the median non-essential gene and −1 the median common-essential gene on the DepMap scale |
| Function score | A per-variant score from a saturation assay, scaled so that wild-type-like and null-like variants sit at two fixed points |
| MAVE | Multiplexed assay of variant effect, the umbrella term for DMS, SGE and MPRA-type variant maps |

**Files and resources.** A screen produces FASTQ files, a **count table** (rows = guides or variants, columns = samples) and a library annotation that maps each guide to a gene. The Cancer Dependency Map ([Tsherniak et al. 2017](https://doi.org/10.1016/j.cell.2017.06.010)) distributes genome-scale CRISPR screens of hundreds of cell lines with per-gene effect scores, and is the standard reference for "is this gene essential in my cell type". MaveDB ([Esposito et al. 2019](https://doi.org/10.1186/s13059-019-1845-6); update: [Rubin et al. 2025](https://doi.org/10.1186/s13059-025-03476-y)) is the community repository of variant-effect score sets; its 2024 update reports over seven million variant effects and a data model that supports saturation genome editing.

## 1.3 Worked example: MOI, coverage and the number of cells

Lentiviral infection is roughly Poisson: with mean $\lambda$ guides per cell, $P(k) = e^{-\lambda}\lambda^k/k!$. Chapter 4 works the same distribution for Perturb-seq (see [Section 3.5 there](../../single-cell/3-advanced/#35-perturb-seq-and-single-cell-crispr-screens)); here the question is how many cells to grow.

> **Worked example: how many cells for an 80,000-guide library at 500×?** (illustrative library size) Choose a low MOI, $\lambda = 0.3$.
>
> - $P(0) = e^{-0.3} = 0.741$; $P(1) = 0.3 \times 0.741 = 0.222$; $P(\ge 2) = 1 - 0.741 - 0.222 = 0.037$.
> - Cells that carry any guide: $1 - 0.741 = 0.259$. Among them, $0.222/0.259 = 85.7\%$ carry exactly one guide and $14.3\%$ carry two or more.
> - The experiment needs $80{,}000 \times 500 = 4.0 \times 10^7$ guide-bearing cells. Each infected cell is only 25.9% of those exposed, so about $4.0 \times 10^7 / 0.259 = 1.54 \times 10^8$ cells must be transduced. Antibiotic selection then removes the uninfected 74%, and the $4.0 \times 10^7$ survivors are carried through every passage.
> - At $\lambda = 1$ the need falls to $4.0 \times 10^7 / 0.632 = 6.3 \times 10^7$ cells, but only 58.2% of infected cells carry exactly one guide, so a cell's phenotype is a blend of several perturbations.
>
> **Why 500?** A guide against an essential gene may deplete 16-fold (LFC −4). Starting from 500 cells per guide, about $500/16 = 31$ remain. Poisson noise on 31 cells is $\sqrt{31} = 5.6$, a coefficient of variation of 18%. At 20 cells per guide the noise would swamp the signal, and the chance that a guide is *absent by chance* is $e^{-m}$ for a mean of $m$ cells: 5% at $m = 3$ and $5 \times 10^{-5}$ at $m = 10$. Coverage must hold at every passage, not only at transduction.

## 1.4 Worked example: from counts to a guide LFC and a z-score

Four guides target one gene. Day 0 has 1,500,000 reads in total and day 14 has 1,200,000.

| Guide | Reads d0 | Reads d14 | CPM d0 | CPM d14 | LFC |
|---|---|---|---|---|---|
| g1 | 620 | 95 | 413.3 | 79.2 | −2.370 |
| g2 | 480 | 640 | 320.0 | 533.3 | +0.735 |
| g3 | 550 | 60 | 366.7 | 50.0 | −2.850 |
| g4 | 300 | 310 | 200.0 | 258.3 | +0.368 |

> **Worked example: LFC and z.** Step 1. Counts per million: $620/1.5 = 413.3$ at day 0 and $95/1.2 = 79.2$ at day 14 for g1. Step 2. LFC with a pseudocount of 1 CPM: $\log_2\frac{79.2 + 1}{413.3 + 1} = -2.370$. The other three give +0.735, −2.850 and +0.368. Step 3. Gene LFC: mean $= -1.029$ (median $-1.001$).
>
> Step 4. A z-score needs a null. Take non-targeting (or non-essential) guides, whose LFCs are assumed to have mean $\mu_0 = 0.02$ and standard deviation $\sigma_0 = 0.40$ (illustrative). A single guide then has $z = (\mathrm{LFC} - 0.02)/0.40$: −5.97, 1.79, −7.17, 0.87. For the mean of $n = 4$ guides,
>
> $$
> z_{\text{gene}} = \frac{\overline{\mathrm{LFC}} - \mu_0}{\sigma_0/\sqrt{n}} = \frac{-1.029 - 0.02}{0.40/2} = -5.25,
> $$
>
> one-sided $P \approx 8 \times 10^{-8}$ under a normal null. Two of four guides did nothing (g2 and g4), which is normal: guide efficiency varies. The call is robust because two guides agree strongly. Two cautions. First, guides of one gene are not exchangeable, so a normal null is only a first approximation; the empirical alternative is to draw many random sets of four non-targeting guides and see how often their mean reaches −1.03. Second, if the gene sits in a copy-number amplification, part of this signal is cutting toxicity, not biology (Section 2.4).

## 1.5 Worked example: an enrichment ratio in a deep mutational scan

In a DMS the *variant* is the barcode. A library of amino-acid substitutions is expressed in cells, a selection is applied (growth, or sorting by abundance or binding), and variant counts are compared before and after.

> **Worked example: enrichment ratio, score and error.** The input library has 5,000,000 reads and the selected library 4,000,000. Counts (input → selected): wild type 200,000 → 300,000; a stop codon 20,000 → 1,000; variant M1 15,000 → 22,000; M2 12,000 → 2,400; M3 (a rare variant) 90 → 120.
>
> Step 1. Enrichment ratio $\mathrm{ER} = (c_{\text{sel}}/N_{\text{sel}})/(c_{\text{in}}/N_{\text{in}})$. Wild type: $(300000/4\times10^6)/(200000/5\times10^6) = 1.875$, so $\log_2 = 0.907$. Stop: $0.0625$, $\log_2 = -4.000$. M1: $1.833$ ($0.874$). M2: $0.25$ ($-2.000$). M3: $1.667$ ($0.737$).
>
> Step 2. Subtract the wild-type log-ratio so that wild type sits at 0: score $s = \log_2\mathrm{ER}_v - \log_2\mathrm{ER}_{\mathrm{wt}}$: stop $-4.907$, M1 $-0.032$, M2 $-2.907$, M3 $-0.170$.
>
> Step 3. Rescale so that wild type is 0 and the stop codon is 1 (loss of function): M1 0.007 (wild-type-like), M2 0.59 (partial loss), M3 0.035.
>
> Step 4. Poisson error on the log-ratio: $\mathrm{SE} = \sqrt{1/c_{\text{in}} + 1/c_{\text{sel}} + 1/c_{\text{wt,in}} + 1/c_{\text{wt,sel}}}\,/\ln 2$. M2: $0.033$; M1: $0.016$; M3: $0.201$. M3's interval $-0.17 \pm 0.39$ spans zero, so the score is uninformative, while M1 has $z = -2.0$ yet an effect of only 0.007 on the normalised scale: significance is not the same as effect size. Use the error to *weight* a variant, never as the only filter.

## 1.6 Public datasets to practise on

Files below were opened or listed in December 2026; sizes are what the servers report.

| Dataset | Accession or path | What it is | Size | Good for |
|---|---|---|---|---|
| DepMap Public CRISPR release | portal downloads page (`depmap.org/portal/data_page/?tab=allData`); files `CRISPRGeneEffect.csv`, `AchillesCommonEssentialControls.csv`, `AchillesNonessentialControls.csv`; raw guide counts and the guide and screen maps are separate files whose names change between releases (an older release used `Achilles_raw_readcounts.csv`) | Genome-wide CRISPR knockout screens of hundreds of cancer cell lines, gene-effect scores from Chronos, plus per-release control gene lists | Not measured: command-line requests to the portal returned a bot-verification page, so download in a browser | Is my gene essential in my cell type; benchmarking a new score |
| HAP1 TKOv3 example counts | `reads_hap1.txt` in `github.com/hart-lab/bagel` | One HAP1 fitness screen: 71,090 guide rows, a T0 column and three T18 replicates | 3.6 MB | BAGEL2 end to end; fold-change and Bayes-factor steps |
| Hart reference gene sets | `CEGv2.txt` and `NEGv1.txt` in `github.com/hart-lab/bagel` | 684 core-essential and 926 non-essential genes (tab-separated: `GENE`, `HGNC_ID`, `ENTREZ_ID`) | 15 KB for `CEGv2.txt` | Positive and negative controls for precision–recall (section 2.5) |
| MAGeCK leukemia demo | `leukemia.new.csv` at `sourceforge.net/projects/mageck/files/example/` | Guide counts for HL60 and KBM7 leukemia cell lines, initial and final samples; 73,151 guide rows. The MAGeCK paper analysed public screens in these two lines ([Li et al. 2014](https://doi.org/10.1186/s13059-014-0554-4)) | 2.9 MB | `mageck test` and `mageck mle` |
| MaveDB score set `urn:mavedb:00000001-a-1` | `api.mavedb.org/api/v1/score-sets/urn:mavedb:00000001-a-1/scores` | *UBE2I* deep mutational scan by yeast complementation, imputed and refined scores for 3,180 variants (159 synonymous), CC0 ([Weile et al. 2017](https://doi.org/10.15252/msb.20177908)) | 0.5 MB CSV | Reading a score table: score, standard error, synonymous and missense variants |
| Enrich2 BRCA1 example | `github.com/FowlerLab/Enrich2-Example` | Subset of a *BRCA1* RING-domain DMS ([Starita et al. 2015](https://doi.org/10.1534/genetics.115.175802)): FASTQ barcode reads for an input library and two replicates, each with selection rounds 2 and 5, plus a barcode map | 87 MB | Enrich2 from FASTQ to variant scores |

The DiMSum package also carries a built-in demo of the variant-count to fitness stage (`DiMSum --runDemo T`, section 3.6).
