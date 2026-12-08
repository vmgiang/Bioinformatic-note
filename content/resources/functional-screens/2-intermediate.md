---
title: "2. Intermediate: the workflow for pooled screens"
linkTitle: "Intermediate"
weight: 2
math: true
---

## 2.1 Steps

| Step | Tool | Why | Pitfall |
|---|---|---|---|
| Library design | Rule Set 2 ([Doench et al. 2016](https://doi.org/10.1038/nbt.3437)); optimised libraries for knockout, CRISPRi and CRISPRa ([Sanson et al. 2018](https://doi.org/10.1038/s41467-018-07901-8)) | High on-target activity and few off-targets | A weak guide looks like a non-essential gene; use 4 or more guides per gene |
| Delivery | Lentivirus, MOI 0.3 to 0.5 | Mostly one guide per cell (Section 1.3) | A high MOI blurs the phenotype |
| Coverage | Several hundred cells per guide at every passage | Prevents drift from mimicking dropout | Bottlenecks at passaging or sorting |
| Sequencing | PCR of the guide cassette, at least a few hundred reads per guide | Counts have enough depth | PCR jackpots, index hopping |
| Counting | MAGeCK `count`, or `bowtie2` plus a script | Guide × sample matrix | Off-by-one trimming of the guide start |
| Guide QC | Zero-count guides, Gini index, replicate correlation ([single-cell chapter, Section 3.6](../../single-cell/3-advanced/#36-pooled-crispr-screens-with-a-bulk-readout-mageck)) | Detect skewed libraries and bottlenecks | Judge the library on the plasmid and day-0 sample, not only the end point |
| Gene scoring | MAGeCK RRA or MLE, BAGEL2, Chronos | Aggregate guides to a gene | Different models rank differently on weak screens |
| Artefact correction | CRISPRcleanR, CERES, Chronos | Remove copy-number cutting toxicity | Corrects only Cas9 knockout, and can over-correct |
| Essential-gene QC | Precision–recall on reference sets | Does the screen discriminate? | Reference-set precision is not precision in the genome |
| Downstream | Enrichment, pathway and network analysis | Interpretation | Interpret hits only after they pass QC |

## 2.2 QC and thresholds

- **Guide-level.** Few guides with zero reads in the plasmid or day-0 sample; a modest Gini index; replicate LFCs that correlate. No universal numeric threshold is published; compare against your library supplier's reference data and previous screens of the same line.
- **Control separation.** Reference essential genes should deplete and non-targeting guides should not. A screen that cannot separate them at a few per cent false discovery is not ready for novel hits ([Hart et al. 2017](https://doi.org/10.1534/g3.117.041277) evaluate library design with such reference sets; the BAGEL2 paper adds a replicate-level quality metric, [Kim and Hart 2021](https://doi.org/10.1186/s13073-020-00809-3)).
- **Dynamic range.** The median LFC of reference essential genes should be clearly negative at the end of the experiment; if it is close to zero, selection time or Cas9 activity is the first suspect (a rule of thumb, not a published cut-off).
- **Cas9 activity.** Test the cell line with a reporter or with guides against a known essential gene before committing to the library.

## 2.3 Pitfalls and decision rules

- **Cutting is toxic.** A double-strand break itself slows growth, and several cuts in an amplified region slow it more ([Aguirre et al. 2016](https://doi.org/10.1158/2159-8290.CD-16-0154); [Meyers et al. 2017](https://doi.org/10.1038/ng.3984)). Use targeting controls aimed at non-genic sites, not only non-targeting guides.
- **Hits are not all essential genes.** A depleted gene may be required only in your medium or line. Compare with DepMap before calling a new dependency.
- **Use more than one analysis model** for any hit you will take forward (Section 3.11).
- **CRISPRi and CRISPRa do not cut**, so they avoid the copy-number artefact, but they act only near the transcription start site, and a guide aimed at a bidirectional promoter represses two genes.

**Decision rules.** Need a quick ranked list from a treatment–control comparison: MAGeCK RRA. Several conditions, time points or a covariate: MAGeCK MLE. A fitness screen where reference-set precision matters: BAGEL2, or Chronos if time-series data exist. A pan-cancer comparison with DepMap: Chronos.

## 2.4 Worked example: correcting a copy-number artefact

> **Worked example: why a non-essential gene looks essential (illustrative).** A cell line carries a focal amplification covering 12 consecutive genes (48 guides). The guides of *all* 12 genes are depleted by a similar amount, with a mean guide LFC of −0.65, because each guide cuts at many copies of the locus. Gene X inside the segment has a gene-level LFC of −1.05; gene Y, known to be dispensable, has −0.62.
>
> Unsupervised correction (the principle of CRISPRcleanR, [Iorio et al. 2018](https://doi.org/10.1186/s12864-018-4989-y)) sorts guides by genomic position, finds segments of consecutive guides that share a shift in LFC and cover several genes, and subtracts the segment mean. Gene X becomes $-1.05 - (-0.65) = -0.40$; gene Y becomes $-0.62 + 0.65 = +0.03$. Without correction, a threshold of −0.5 would have called gene Y essential. After correction neither passes, and gene X is a candidate only if its guides are more depleted than the neighbours.
>
> The cost: if a *truly* essential gene sits in the segment, the segment mean is pulled down by that gene and the correction under-calls it. This is why methods that use external copy-number data (CERES, [Meyers et al. 2017](https://doi.org/10.1038/ng.3984)) or model the effect explicitly (Chronos) complement, rather than replace, careful inspection of amplified regions.

## 2.5 Worked example: precision–recall on reference essential genes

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

## 2.6 Try it on real data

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
