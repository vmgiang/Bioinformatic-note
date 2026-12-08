---
title: "17. Functional genomics screens and variant-effect maps"
linkTitle: "17. Functional screens"
weight: 17
math: true
---

Perturbing thousands of genes, bases or regulatory sequences in one pooled experiment and reading the consequence by sequencing, from essential-gene maps to the function scores that now count as ACMG evidence.

## 1. Beginner

### 1.1 What a pooled screen measures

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

### 1.2 Vocabulary and data resources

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

### 1.3 Worked example: MOI, coverage and the number of cells

Lentiviral infection is roughly Poisson: with mean $\lambda$ guides per cell, $P(k) = e^{-\lambda}\lambda^k/k!$. Chapter 4 works the same distribution for Perturb-seq (see [Section 3.5 there](../single-cell/#35-perturb-seq-and-single-cell-crispr-screens)); here the question is how many cells to grow.

> **Worked example: how many cells for an 80,000-guide library at 500×?** (illustrative library size) Choose a low MOI, $\lambda = 0.3$.
>
> - $P(0) = e^{-0.3} = 0.741$; $P(1) = 0.3 \times 0.741 = 0.222$; $P(\ge 2) = 1 - 0.741 - 0.222 = 0.037$.
> - Cells that carry any guide: $1 - 0.741 = 0.259$. Among them, $0.222/0.259 = 85.7\%$ carry exactly one guide and $14.3\%$ carry two or more.
> - The experiment needs $80{,}000 \times 500 = 4.0 \times 10^7$ guide-bearing cells. Each infected cell is only 25.9% of those exposed, so about $4.0 \times 10^7 / 0.259 = 1.54 \times 10^8$ cells must be transduced. Antibiotic selection then removes the uninfected 74%, and the $4.0 \times 10^7$ survivors are carried through every passage.
> - At $\lambda = 1$ the need falls to $4.0 \times 10^7 / 0.632 = 6.3 \times 10^7$ cells, but only 58.2% of infected cells carry exactly one guide, so a cell's phenotype is a blend of several perturbations.
>
> **Why 500?** A guide against an essential gene may deplete 16-fold (LFC −4). Starting from 500 cells per guide, about $500/16 = 31$ remain. Poisson noise on 31 cells is $\sqrt{31} = 5.6$, a coefficient of variation of 18%. At 20 cells per guide the noise would swamp the signal, and the chance that a guide is *absent by chance* is $e^{-m}$ for a mean of $m$ cells: 5% at $m = 3$ and $5 \times 10^{-5}$ at $m = 10$. Coverage must hold at every passage, not only at transduction.

### 1.4 Worked example: from counts to a guide LFC and a z-score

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

### 1.5 Worked example: an enrichment ratio in a deep mutational scan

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

### 1.6 Public datasets to practise on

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

## 2. Intermediate: the workflow for pooled screens

### 2.1 Steps

| Step | Tool | Why | Pitfall |
|---|---|---|---|
| Library design | Rule Set 2 ([Doench et al. 2016](https://doi.org/10.1038/nbt.3437)); optimised libraries for knockout, CRISPRi and CRISPRa ([Sanson et al. 2018](https://doi.org/10.1038/s41467-018-07901-8)) | High on-target activity and few off-targets | A weak guide looks like a non-essential gene; use 4 or more guides per gene |
| Delivery | Lentivirus, MOI 0.3 to 0.5 | Mostly one guide per cell (Section 1.3) | A high MOI blurs the phenotype |
| Coverage | Several hundred cells per guide at every passage | Prevents drift from mimicking dropout | Bottlenecks at passaging or sorting |
| Sequencing | PCR of the guide cassette, at least a few hundred reads per guide | Counts have enough depth | PCR jackpots, index hopping |
| Counting | MAGeCK `count`, or `bowtie2` plus a script | Guide × sample matrix | Off-by-one trimming of the guide start |
| Guide QC | Zero-count guides, Gini index, replicate correlation ([single-cell chapter, Section 3.6](../single-cell/#36-pooled-crispr-screens-with-a-bulk-readout-mageck)) | Detect skewed libraries and bottlenecks | Judge the library on the plasmid and day-0 sample, not only the end point |
| Gene scoring | MAGeCK RRA or MLE, BAGEL2, Chronos | Aggregate guides to a gene | Different models rank differently on weak screens |
| Artefact correction | CRISPRcleanR, CERES, Chronos | Remove copy-number cutting toxicity | Corrects only Cas9 knockout, and can over-correct |
| Essential-gene QC | Precision–recall on reference sets | Does the screen discriminate? | Reference-set precision is not precision in the genome |
| Downstream | Enrichment, pathway and network analysis | Interpretation | Interpret hits only after they pass QC |

### 2.2 QC and thresholds

- **Guide-level.** Few guides with zero reads in the plasmid or day-0 sample; a modest Gini index; replicate LFCs that correlate. No universal numeric threshold is published; compare against your library supplier's reference data and previous screens of the same line.
- **Control separation.** Reference essential genes should deplete and non-targeting guides should not. A screen that cannot separate them at a few per cent false discovery is not ready for novel hits ([Hart et al. 2017](https://doi.org/10.1534/g3.117.041277) evaluate library design with such reference sets; the BAGEL2 paper adds a replicate-level quality metric, [Kim and Hart 2021](https://doi.org/10.1186/s13073-020-00809-3)).
- **Dynamic range.** The median LFC of reference essential genes should be clearly negative at the end of the experiment; if it is close to zero, selection time or Cas9 activity is the first suspect (a rule of thumb, not a published cut-off).
- **Cas9 activity.** Test the cell line with a reporter or with guides against a known essential gene before committing to the library.

### 2.3 Pitfalls and decision rules

- **Cutting is toxic.** A double-strand break itself slows growth, and several cuts in an amplified region slow it more ([Aguirre et al. 2016](https://doi.org/10.1158/2159-8290.CD-16-0154); [Meyers et al. 2017](https://doi.org/10.1038/ng.3984)). Use targeting controls aimed at non-genic sites, not only non-targeting guides.
- **Hits are not all essential genes.** A depleted gene may be required only in your medium or line. Compare with DepMap before calling a new dependency.
- **Use more than one analysis model** for any hit you will take forward (Section 3.11).
- **CRISPRi and CRISPRa do not cut**, so they avoid the copy-number artefact, but they act only near the transcription start site, and a guide aimed at a bidirectional promoter represses two genes.

**Decision rules.** Need a quick ranked list from a treatment–control comparison: MAGeCK RRA. Several conditions, time points or a covariate: MAGeCK MLE. A fitness screen where reference-set precision matters: BAGEL2, or Chronos if time-series data exist. A pan-cancer comparison with DepMap: Chronos.

### 2.4 Worked example: correcting a copy-number artefact

> **Worked example: why a non-essential gene looks essential (illustrative).** A cell line carries a focal amplification covering 12 consecutive genes (48 guides). The guides of *all* 12 genes are depleted by a similar amount, with a mean guide LFC of −0.65, because each guide cuts at many copies of the locus. Gene X inside the segment has a gene-level LFC of −1.05; gene Y, known to be dispensable, has −0.62.
>
> Unsupervised correction (the principle of CRISPRcleanR, [Iorio et al. 2018](https://doi.org/10.1186/s12864-018-4989-y)) sorts guides by genomic position, finds segments of consecutive guides that share a shift in LFC and cover several genes, and subtracts the segment mean. Gene X becomes $-1.05 - (-0.65) = -0.40$; gene Y becomes $-0.62 + 0.65 = +0.03$. Without correction, a threshold of −0.5 would have called gene Y essential. After correction neither passes, and gene X is a candidate only if its guides are more depleted than the neighbours.
>
> The cost: if a *truly* essential gene sits in the segment, the segment mean is pulled down by that gene and the correction under-calls it. This is why methods that use external copy-number data (CERES, [Meyers et al. 2017](https://doi.org/10.1038/ng.3984)) or model the effect explicitly (Chronos) complement, rather than replace, careful inspection of amplified regions.

### 2.5 Worked example: precision–recall on reference essential genes

The reference sets come from [Hart et al. 2015](https://doi.org/10.1016/j.cell.2015.11.015) (core-essential genes, CEG, and non-essential genes, NEG, of about 700 and 900 genes in current versions, see the cited paper for the exact versions). Any scoring method ranks genes; QC asks how well that ranking separates the two sets.

> **Worked example: confusion table and precision.** (illustrative numbers) A screen contains 100 reference essential and 100 reference non-essential genes. Call a gene essential when its gene LFC is below −1: 85 reference essential genes pass (true positives, TP), 15 do not (false negatives), 4 non-essential genes pass (false positives, FP), 96 do not.
>
> Precision $= 85/(85+4) = 0.955$; recall (TPR) $= 85/100 = 0.85$; FPR $= 4/100 = 0.04$; $F_1 = 2 \times 0.955 \times 0.85/(0.955+0.85) = 0.899$.
>
> The reference sets are 50% essential. In the whole genome the true essential fraction is far smaller (assume 10%, illustrative). Then
>
> $$
> \text{precision} = \frac{\mathrm{TPR}\,\pi}{\mathrm{TPR}\,\pi + \mathrm{FPR}(1-\pi)} = \frac{0.85 \times 0.10}{0.85 \times 0.10 + 0.04 \times 0.90} = 0.70,
> $$
>
> and at $\pi = 0.05$ it falls to 0.53. The same arithmetic as the positive predictive value of a screening test: a "5% FDR on reference sets" is not a 5% FDR among novel hits.
>
> **Bayes factor.** BAGEL ([Hart and Moffat 2016](https://doi.org/10.1186/s12859-016-1015-8)) calls essential genes with a Bayes factor $\mathrm{BF} = P(\mathrm{LFC}\mid \text{essential})/P(\mathrm{LFC}\mid \text{non-essential})$, with the two densities estimated from reference guides. Suppose 600 reference essential and 600 reference non-essential guides fall into four LFC bins:
>
> | LFC bin | Essential guides | Non-essential guides | BF | $\log_2$ BF |
> |---|---|---|---|---|
> | above −0.5 | 40 | 540 | 0.074 | −3.75 |
> | −1.0 to −0.5 | 70 | 48 | 1.46 | 0.54 |
> | −1.5 to −1.0 | 150 | 10 | 15.0 | 3.91 |
> | below −1.5 | 340 | 2 | 170 | 7.41 |
>
> A gene whose four guides fall in the bins "below −1.5", "−1.5 to −1.0", "below −1.5" and "−1.0 to −0.5" has summed $\log_2$ BF $= 7.41 + 3.91 + 7.41 + 0.54 = 19.27$. In the original formulation guide-level log Bayes factors are summed to a gene score. Genes are then ranked by BF and a cut-off is chosen where precision on the reference sets reaches the wanted FDR.

Fig. 17.1 shows how precision falls with the true fraction of essential genes, and the Bayes factors of the four bins.

{{< figure src="images/guide/g17_precision.png" caption="**Fig. 17.1 | Precision on reference sets overstates precision among new hits.** Worked example of section 2.5: a call rule with true-positive rate 0.85 and false-positive rate 0.04 on reference essential and non-essential genes. **a**, Precision against the fraction π of genes that are truly essential: 0.955 on the balanced reference sets (π = 0.5), 0.70 at π = 0.10 and 0.53 at π = 0.05. **b**, Bayes factors per guide log fold-change bin, from 600 reference essential and 600 non-essential guides, as used by BAGEL; a gene score sums its guides' log Bayes factors. Values computed from the example." >}}

### 2.6 Try it on real data

Three small, public inputs take you from FASTQ to a ranked gene list and a precision–recall curve. Tested December 2026 on 2 CPU cores and 7 GB of memory shared with other jobs (so the times are pessimistic), Python 3.13, MAGeCK 0.5.9.5, BAGEL2 from the `master` branch of `hart-lab/bagel`.

**Step 1: install and count reads (MAGeCK `count`).** MAGeCK is normally installed with `conda install -c bioconda mageck`; it was not on PyPI (December 2026), but the SourceForge release tarball installs with pip. The tarball includes a 2,550-guide library and two tiny FASTQ files.

```bash
curl -L -o mageck.tgz https://sourceforge.net/projects/mageck/files/0.5/mageck-0.5.9.5.tar.gz/download
tar xzf mageck.tgz && cd liulab-mageck-*/ && pip install . && cd demo/demo2
mageck count -l library.txt -n demo --sample-label L1,CTRL --fastq test1.fastq test2.fastq   # about 2 s
head -4 demo.count.txt          # sgRNA, Gene, L1, CTRL
cat demo.countsummary.txt
```

Sanity check: `demo.countsummary.txt` reports 2,500 reads per file, about 58% mapped, 2,550 guides, and a Gini index of 0.53 (L1) and 0.49 (CTRL); this toy library is deliberately sparse, so about half the guides have zero counts. A real screen should map most reads and have far fewer zeros (section 2.2).

**Step 2: gene ranking (MAGeCK `test`) on a real count table.** `leukemia.new.csv` has 73,151 guides and four count columns (HL60 and KBM7, initial and final).

```bash
curl -L -o leukemia.new.csv https://sourceforge.net/projects/mageck/files/example/leukemia.new.csv/download   # 2.9 MB
mageck test -k leukemia.new.csv -t HL60.final,KBM7.final -c HL60.initial,KBM7.initial -n leuk
head -3 leuk.gene_summary.txt   # id, num, neg|score, neg|p-value, neg|fdr, neg|rank, ...
```

Run time: about 25 minutes here, mostly in the two RRA runs, which competed with other jobs on the shared machine (not timed on an idle machine). Sanity check: 7,115 genes are tested; 404 are negatively selected at FDR below 0.05 (497 below 0.1) and only 9 positively selected at FDR below 0.1. The top ranks are ribosomal genes (`RPL3`, `RPL8`, `RPS2`, `RPS18`); `MYC` ranks 134, while `TP53` (rank 6,832, FDR 1) and `GAPDH` (rank 1,211) are not called. To see cell-line-specific hits, run the test one line at a time (`-t KBM7.final -c KBM7.initial`); the MAGeCK paper reports `BCR` and `ABL1` as KBM7-specific, which this pooled test dilutes (`BCR` rank 643, `ABL1` rank 2,113, both FDR above 0.1 when the two lines are pooled). The per-line run was not repeated here.

**Step 3: BAGEL2 on a HAP1 fitness screen.** BAGEL2 is a Python script (needs `click`, `numpy`, `pandas`, `scipy`, `scikit-learn`). With numpy 2.5 the `bf` step failed on a removed function (`np.in1d`); numpy 2.2 and pandas 3.1 worked.

```bash
git clone --depth 1 https://github.com/hart-lab/bagel && cd bagel
pip install click scikit-learn pandas scipy "numpy<2.3"
python BAGEL.py fc -i reads_hap1.txt -o hap1-t18 -c 1                                  # fold changes, 1 min
python BAGEL.py bf -i hap1-t18.foldchange -o hap1-t18.bf -e CEGv2.txt -n NEGv1.txt -c 1,2,3   # Bayes factors
python BAGEL.py pr -i hap1-t18.bf -o hap1-t18.pr -e CEGv2.txt -n NEGv1.txt             # precision-recall
```

`bf` plus `pr` took 4 minutes on the loaded machine. Sanity checks: `hap1-t18.bf` has 18,056 genes; 96% of the 646 reference core-essential genes found in the screen have a Bayes factor above 0, against 0.75% (6 of 797) of the non-essential reference genes; 2,053 genes in all have a Bayes factor above 0. The `.pr` file has columns `Gene`, `BF`, `Recall`, `Precision`, `FDR`: at a Bayes factor of −10.8 it reports precision 0.951 (FDR 0.049) at recall 0.988, where about 3,000 genes are called. Compare that with the 2,053 genes at Bayes factor above 0: a 5% FDR measured on the reference sets is a looser cut than the usual positive-BF rule, which is the caution of section 2.5.

**Step 4: copy-number correction (CRISPRcleanR, R, not executed here).** CRISPRcleanR needs the guide-to-genome library annotation for your library (shipped for several libraries; for others it is a table you supply). The calls below are the ones the BAGEL2 pipeline script uses (`pipeline-script-example/run_bagel_crisprcleanr.py` in the same repository):

```r
library(CRISPRcleanR)
# librarydata: data frame of guide annotation (e.g. data(KY_Library_v1.0); librarydata <- KY_Library_v1.0)
norm  <- ccr.NormfoldChanges("screen.readcount.tsv", min_reads = 30,
                             libraryAnnotation = librarydata, ncontrols = 1, outdir = "./")
gw    <- ccr.logFCs2chromPos(norm$logFCs, librarydata)           # sort guides by genomic position
clean <- ccr.GWclean(gw, display = FALSE, label = "screen")      # segment and mean-centre biased regions
corrected <- clean$corrected_logFCs                              # feed into BAGEL2 or gene summary
```

The repository's example (`python run_bagel_crisprcleanr.py -i HAP1-TKOv3-EXAMPLE.txt -s HAP1-TKOv3-EXAMPLE-SCREENINFO.txt -o HAP1-TKOv3-bagel`) chains this correction with BAGEL2; it needs R with CRISPRcleanR installed and was not run here.

## 3. Advanced

### 3.1 Gene-level models, benchmarks and DepMap

**MAGeCK** ([Li et al. 2014](https://doi.org/10.1186/s13059-014-0554-4)) models guide counts with a negative binomial and aggregates by robust rank aggregation (RRA); the MLE module fits a design matrix and returns a $\beta$ score per gene and condition ([Li et al. 2015](https://doi.org/10.1186/s13059-015-0843-6)). The worked RRA example is in the [single-cell chapter](../single-cell/#36-pooled-crispr-screens-with-a-bulk-readout-mageck).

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

### 3.2 CRISPRi and CRISPRa

dCas9 fused to the KRAB domain represses transcription when the guide targets roughly the region around the transcription start site (TSS); dCas9 fused to activator domains raises it when the guide sits upstream of the TSS ([Gilbert et al. 2014](https://doi.org/10.1016/j.cell.2014.09.029)). Compact, high-activity second-generation libraries followed ([Horlbeck et al. 2016](https://doi.org/10.7554/eLife.19760)) and so did optimised libraries ([Sanson et al. 2018](https://doi.org/10.1038/s41467-018-07901-8)). Analysis is the same as for knockout (MAGeCK, BAGEL2), with two differences: the artefact is TSS annotation (the wrong TSS in the library means the guide misses), and there is no copy-number cutting effect. CRISPRa gives *gain-of-function* hits that knockout cannot, for example genes whose over-expression confers drug resistance.

### 3.3 Base-editing and prime-editing screens

Cutting reveals whether a *gene* matters; it says little about a single amino acid. **Base editors** make C→T (cytosine base editors, [Komor et al. 2016](https://doi.org/10.1038/nature17946)) or A→G changes inside a short window of the protospacer without a double-strand break. **Prime editors** copy a template carried on a pegRNA and can write all single-nucleotide substitutions and small insertions or deletions ([Anzalone et al. 2019](https://doi.org/10.1038/s41586-019-1711-4)).

| Property | Base editing | Prime editing |
|---|---|---|
| Variants reachable | Transitions (C→T, A→G) in an editing window | All 12 substitutions plus small indels |
| Efficiency | Usually higher | Usually lower, more variable |
| Main problem | Bystander edits in the window (several bases changed by one guide) | pegRNA design and low efficiency |
| Typical use | Missense and splice-site tiling of many genes | Defined variants where base editing cannot reach |

Pooled base-editing screens interpreted variants in their native genomic context ([Hanna et al. 2021](https://doi.org/10.1016/j.cell.2021.01.012); DNA-damage-response genes: [Cuella-Martin et al. 2021](https://doi.org/10.1016/j.cell.2021.01.041)). Prime editing has been used for saturation-style variant interpretation ([Erwood et al. 2022](https://doi.org/10.1038/s41587-021-01201-1)), and a combined base- and prime-editing scan of *EGFR* installed tens of thousands of variants and tested their effect on tumorigenesis and kinase-inhibitor response ([Belli et al. 2024](https://doi.org/10.1038/s41587-024-02439-1)). A methods overview is in [Cooper et al. 2024](https://doi.org/10.1016/j.crmeth.2024.100776).

**Analysis.** The guide count is a *proxy* for the edit: one guide may produce several edits, or none. Always (1) confirm editing by sequencing the target in a sample of cells, (2) include splice-site guides (expected loss-of-function) and synonymous or non-coding guides (expected neutral) as controls, and (3) model the LFC of each guide by the expected set of edits it makes, or sequence the edited allele directly. Treat a score derived from one guide as a hypothesis until a second guide or an orthogonal assay agrees.

### 3.4 Saturation genome editing

SGE writes *every* possible single-nucleotide variant of a region into the endogenous locus by homology-directed repair, in a cell line where the gene is required for growth ([Findlay et al. 2014](https://doi.org/10.1038/nature13695)). The landmark application assayed 96.5% of all possible single-nucleotide variants in 13 exons of *BRCA1* that encode the RING and BRCT domains ([Findlay et al. 2018](https://doi.org/10.1038/s41586-018-0461-z)). The function scores of nearly 4,000 variants were bimodal and almost perfectly concordant with established assessments of pathogenicity; they identified more than 400 non-functional missense variants and around 300 variants that disrupt expression, which a protein-level assay would miss. The cell line is HAP1 and the readout is the change in each variant's frequency while cells grow (the paper's methods give the exact time points).

Later work extended the approach to other genes:

- *BRCA2*: saturation genome editing-based clinical classification of variants ([Sahu et al. 2025](https://doi.org/10.1038/s41586-024-08349-1)).
- *RAD51C*: 9,188 variants including more than 99.5% of possible coding single-nucleotide changes, classified by Gaussian mixture modelling with more than 99.9% accuracy against clinical truth sets, and evidence that some missense variants deplete more slowly (hypomorphs) ([Olvera-León et al. 2024](https://doi.org/10.1016/j.cell.2024.08.039)).
- *BAP1*: 18,108 variants, 6,196 of them with abnormal function, with a classifier of more than 98% sensitivity and specificity, and a link between disruptive germline variants and circulating IGF-1 in a large population cohort ([Waters et al. 2024](https://doi.org/10.1038/s41588-024-01799-3)).
- *VHL*: the functional spectrum of pathogenic alleles ([Buckley et al. 2024](https://doi.org/10.1038/s41588-024-01800-z)).

**Limits.** SGE reports what the cell line can show. A loss-of-function (growth) assay cannot score gain-of-function or dominant-negative effects, tissue-specific roles, or variants whose phenotype is not fitness. It does include splicing and RNA-level effects because the edit is in the genome, which is a strength of the method.

### 3.5 From function scores to ACMG evidence: OddsPath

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

### 3.6 Deep mutational scanning pipelines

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


### 3.7 Massively parallel reporter assays and STARR-seq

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

### 3.8 CRISPRi enhancer screens and activity-by-contact validation

A GWAS variant in a non-coding region is only useful once it is linked to a gene. CRISPRi of a candidate enhancer, with dCas9–KRAB placing repressive chromatin, shows which gene's expression falls. Tiling guides across loci around *MYC* and *GATA1* mapped enhancer–promoter connections ([Fulco et al. 2016](https://doi.org/10.1126/science.aag2445)); combining thousands of candidate enhancers with single-cell expression readout extended this to genome scale ([Gasperini et al. 2019](https://doi.org/10.1016/j.cell.2018.11.029)). Thousands of CRISPR perturbations then trained and tested the **Activity-by-Contact (ABC)** model ([Fulco et al. 2019](https://doi.org/10.1038/s41588-019-0538-0)), whose genome-wide maps link risk variants to genes ([Nasser et al. 2021](https://doi.org/10.1038/s41586-021-03446-x)). The model, its inputs (accessibility, H3K27ac and contact frequency) and its limits are in [Chapter 8, Hi-C](../hi-c/#310-variant-to-gene-methods-using-3d-contacts-at-scale). The chromatin inputs are explained in [chromatin accessibility](../chromatin-accessibility/) and [ChIP-seq](../chip-seq/). ENCODE-rE2G combines several predictors and was evaluated on CRISPR data ([Gschwind et al. 2026](https://doi.org/10.1038/s41586-026-10781-4)).

**Analysis of an enhancer CRISPRi screen.** For each guide, compare the target gene's expression (bulk after sorting, or single-cell) with non-targeting guides; combine guides over the same candidate element; test element–gene pairs with a calibrated model (permutation or resampling, not a simple t-test, because cells and guides are not independent replicates). Use two or more guides per element. **Pitfalls:** a guide in the promoter of a neighbouring gene silences that gene directly, which looks like an enhancer effect; effects are often modest, so power depends on the number of cells per perturbation.

### 3.9 Perturb-seq, briefly

Perturb-seq reads the whole transcriptome of each perturbed cell and so measures many phenotypes per guide. Guide assignment, escaping cells, calibration against non-targeting controls and energy distance are worked in [Sections 3.5 and 3.6 of the single-cell chapter](../single-cell/#35-perturb-seq-and-single-cell-crispr-screens); the genome-scale design is described by [Replogle et al. 2022](https://doi.org/10.1016/j.cell.2022.05.013). Use it when the phenotype is a *programme* (a cell state), and pooled guide counts when the phenotype is growth or survival.

### 3.10 Variant-effect predictors and the maps

Computational predictors score *every* possible missense variant, which maps do not yet cover. Maps serve three roles for predictors:

1. **Benchmarks.** Livesey and Marsh used DMS data to benchmark predictors ([2020](https://doi.org/10.15252/msb.20199380)); the more recent assessment of 97 predictors on missense DMS data from 36 human proteins found strong correspondence between performance in DMS benchmarks and in clinical classification, especially for predictors not directly trained on human clinical variants ([Livesey et al. 2025](https://doi.org/10.1186/s13059-025-03575-w)). Because the DMS data is independent of ClinVar, it avoids circularity.
2. **Disagreement analysis.** Predictors, which rely on conservation and structure, tend to over-call buried hydrophobic residues and under-call disordered regions, while maps can miss damage when the assay does not reflect the disease biology ([Livesey et al. 2026](https://doi.org/10.1038/s41467-026-77211-x)).
3. **Calibration to evidence.** Pejaver et al. calibrated predictors so that scores correspond to ACMG evidence strengths ([2022](https://doi.org/10.1016/j.ajhg.2022.10.013)). For newer tools, [Bergquist et al. 2025](https://doi.org/10.1016/j.gim.2025.101402) used the same approach on AlphaMissense ([Cheng et al. 2023](https://doi.org/10.1126/science.adg7492)), ESM1b and VARITY: all three reached the Strong level of evidence for pathogenicity and Moderate for benignity, sometimes for few variants, and gave at best modest improvements over the four previously recommended predictors. An evolutionary generative model, EVE ([Frazer et al. 2021](https://doi.org/10.1038/s41586-021-04043-8)), was also evaluated against experimental data.

**Rule.** A calibrated predictor can supply PP3 or BP4; a validated functional map supplies PS3 or BS3. Do not count a predictor's score *and* a map built from the same information as independent evidence.

### 3.11 Analysis models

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

## 4. Future directions (2024–2026)

### 4.1 Research directions

- **More genes, more cell types.** SGE has been extended to *BRCA2*, *RAD51C*, *BAP1* and *VHL* (Section 3.4), and 2025–2026 preprints report *BARD1* ([Woo et al. 2025](https://doi.org/10.1101/2025.11.03.25339440), *preprint*) and *RAD51D* with *XRCC2* ([Casadei et al. 2026](https://doi.org/10.64898/2026.06.12.731983), *preprint*). Assays in non-growth phenotypes will need new selection designs.
- **Editing at scale.** Base- and prime-editing scans of more than one gene at endogenous loci ([Belli et al. 2024](https://doi.org/10.1038/s41587-024-02439-1)) and prime-editing screens with single-cell readouts (a 2026 *preprint*, [De Jonghe et al.](https://doi.org/10.64898/2026.10.28.762453)).
- **Regulatory variant maps.** MPRAs of hundreds of thousands of fine-mapped variants ([Siraj et al. 2026](https://doi.org/10.1038/s41586-026-10121-6)) set the target for linking GWAS loci to mechanisms.
- **Better calibration.** Combining several multiplexed datasets and calibrated predictors into one classification ([Calhoun et al. 2026](https://doi.org/10.1186/s13073-026-01715-w)) and checking the equity effects of using them ([Dawood et al. 2024](https://doi.org/10.1186/s13073-024-01392-7)).
- **Scoring tools.** Standardised, maintained software for DMS ([Çubuk et al. 2025](https://doi.org/10.1038/s44320-025-00137-x)).

### 4.2 Applications

- **Clinical variant reclassification.** SGE scores of *BRCA1*, *BRCA2*, *RAD51C* and *BAP1* are used to classify variants of uncertain significance, via OddsPath calibration (Section 3.5).
- **Ancestry equity.** [Dawood et al. 2024](https://doi.org/10.1186/s13073-024-01392-7) found a higher prevalence of variants of uncertain significance in individuals of non-European-like genetic ancestry in gnomAD and other large reference datasets, and that incorporating calibrated MAVE data into ClinGen rules reclassified such variants at a higher rate. Functional data are independent of the ancestry of the people sequenced, which is why they help.
- **Drug target and resistance discovery.** Genome-wide knockout and CRISPRa screens find dependencies and resistance genes, with DepMap as the cross-check. Base-editing of *EGFR* tests drug response (Section 3.3).
- **Asia and Vietnam.** No published saturation genome editing, deep mutational scanning or MPRA study built specifically on a Vietnamese or Southeast Asian cohort or variant set was verified (December 2026). Population-specific rare variants from VN1K-type data are a natural *input* to look up in MaveDB and in existing SGE maps, but that would be new work, not an existing result.

## 5. Bridge to statistical genetics

- **From a GWAS locus to a mechanism.** Fine-mapping ([genetic variation, Section 3.2](../genetic-variation/#32-fine-mapping)) gives credible sets of variants; MPRA of those variants and CRISPRi of their enhancers test which one acts and on which gene ([Ulirsch et al. 2016](https://doi.org/10.1016/j.cell.2016.04.048); [Siraj et al. 2026](https://doi.org/10.1038/s41586-026-10121-6)), and ABC supplies the gene link ([Nasser et al. 2021](https://doi.org/10.1038/s41586-021-03446-x)).
- **Rare variants and burden tests.** Function scores can serve as a variant-level weight or mask in gene-based rare-variant tests, so that benign missense variants stop diluting the signal.
- **Variants of uncertain significance in cohorts.** Population cohorts yield thousands of rare missense variants in disease genes; MAVE scores turn them into evidence (Section 3.5), but cohorts of non-European ancestry still carry more unclassified variants than European ones ([Dawood et al. 2024](https://doi.org/10.1186/s13073-024-01392-7)).
- **Polygenic scores.** Variants with a measured regulatory or functional effect are candidates for up-weighting in score construction at loci where fine-mapping alone is ambiguous; this is a research idea, not an established method.
- **Cancer.** Dependency maps (DepMap) give targets for somatic drivers; see the [cancer chapter](../cancer-genomics/).
- **Single-cell readouts.** For pooled screens with a transcriptome readout, see the [single-cell chapter](../single-cell/).

## 6. Exercises

<details>
<summary>1. At MOI λ = 0.5, what fraction of cells carry at least one guide, and what fraction of those carry exactly one?</summary>

$P(0) = e^{-0.5} = 0.607$, so $P(\ge 1) = 0.393$. $P(1) = 0.5 \times 0.607 = 0.303$. Exactly one among infected: $0.303/0.393 = 0.771$ (77.1%).
</details>

<details>
<summary>2. A guide has 250 CPM at day 0 and 50 CPM at day 14. What is its LFC with a pseudocount of 1 CPM, and what does it mean?</summary>

$\log_2\frac{50 + 1}{250 + 1} = \log_2(0.203) = -2.30$: the guide fell to about 20% of its starting share, roughly a five-fold depletion. Whether this is a gene effect depends on guide efficiency, copy number and the other guides of the gene.
</details>

<details>
<summary>3. 90 of 100 reference essential genes and 10 of 200 reference non-essential genes are called essential. Compute precision, recall and the precision if only 10% of genes are essential.</summary>

TP = 90, FN = 10, FP = 10, TN = 190. Precision $= 90/100 = 0.90$; recall $= 0.90$; FPR $= 10/200 = 0.05$. At 10% prevalence: $\dfrac{0.90 \times 0.10}{0.90 \times 0.10 + 0.05 \times 0.90} = \dfrac{0.090}{0.135} = 0.667$. Precision drops because the number of non-essential genes is large, so even a small FPR produces many false calls.
</details>

<details>
<summary>4. In a calibration set with P₁ = 0.5, an assay calls 40 variants abnormal, of which 38 are pathogenic and 2 benign. What is OddsPath and the evidence level?</summary>

$P_2 = 38/40 = 0.95$. $\mathrm{OddsPath} = \dfrac{0.95 \times 0.5}{0.05 \times 0.5} = 19.0$, just above 18.7: PS3 at strong strength. With a pseudocount (one added misclassified variant) it would be lower, so check the small-sample caveat.
</details>

<details>
<summary>5. A DMS variant has 8,000 input reads and 2,000 selected reads (4 million reads in each library); wild type has 100,000 reads in both. Compute the score and its standard error.</summary>

$\mathrm{ER} = (2000/4\times10^6)/(8000/4\times10^6) = 0.25$, $\log_2 = -2.00$. Wild type has $\mathrm{ER} = 1$, so the score is $-2.00$. $\mathrm{SE} = \sqrt{1/8000 + 1/2000 + 1/10^5 + 1/10^5}/\ln 2 = 0.0366$. A fourfold depletion, very precisely estimated.
</details>

<details>
<summary>6. In an MPRA, the reference allele has 800 DNA and 3,200 RNA reads and the alternative has 800 DNA and 1,600 RNA reads. What is the allelic effect?</summary>

Ratios: ref $3200/800 = 4.0$ ($\log_2 = 2.0$), alt $1600/800 = 2.0$ ($\log_2 = 1.0$). Effect $= 1.0 - 2.0 = -1.0$ $\log_2$ units: the alternative allele has half the activity. Real analysis needs several barcodes, a variance estimate and a test (mpralm or MPRAnalyze).
</details>

<details>
<summary>7. Why can a growth-based SGE assay not by itself justify BS3 for a variant in a gene whose disease mechanism is gain of function?</summary>

A growth assay in a cell line that needs the gene measures loss of function. A variant with normal growth is not necessarily benign if its pathogenic effect is a gain of function, a dominant-negative effect or a tissue-specific role. ClinGen's framework requires the assay to match the disease mechanism before PS3 or BS3 is applied ([Brnich et al. 2019](https://doi.org/10.1186/s13073-019-0690-2)).
</details>
