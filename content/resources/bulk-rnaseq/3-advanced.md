---
title: "3. Advanced"
linkTitle: "Advanced"
weight: 3
math: true
---

## 3.1 The negative binomial model

Counts of one gene across biological replicates vary more than Poisson sampling allows, because the true expression itself varies between people or cultures. DESeq2 and edgeR model counts as negative binomial:

$$
K_{gj} \sim \mathrm{NB}(\mu_{gj}, \alpha_g), \qquad \mu_{gj} = s_j\, q_{gj}, \qquad \log_2 q_{gj} = x_j^\top \beta_g, \qquad \mathrm{Var}(K_{gj}) = \mu_{gj} + \alpha_g \mu_{gj}^2 .
$$

{{< figure src="images/guide/g3_meanvar.png" caption="**Fig. 3.4 | RNA-seq counts are overdispersed, and dispersion estimates benefit from shrinkage.** Simulated counts for 5,000 genes in 6 replicates. **a**, Per-gene variance against mean. The variance grows faster than the mean, as the negative binomial predicts (orange; variance = mean + α·mean²) and the Poisson does not (blue). **b**, Per-gene dispersion estimates (grey) scatter widely around the true trend (black); shrinking them towards the trend (orange) removes most of the noise. The shrinkage shown is a simple empirical-Bayes weight on the log scale that illustrates the principle; it is not the DESeq2 estimator. Data are simulated." >}}

The dispersion $\alpha_g$ is the key quantity. With three to six replicates, a gene's own estimate is very noisy (Fig. 3.4b), so both tools **shrink** it towards a trend fitted across all genes. Shrinking dispersion is what makes small experiments usable at all. DESeq2 also shrinks log fold changes (apeglm), which gives better rankings than raw estimates, particularly for low counts.

> **Worked example: a Wald test.** A gene has $\widehat{\mathrm{LFC}} = 1.2$ with standard error 0.35. Then $z = 1.2/0.35 = 3.43$ and $p = 2\Phi(-3.43) = 6 \times 10^{-4}$. Whether that survives depends on how many genes were tested (next section).

The model above is what `DESeq()` fits in three explicit steps. Running them separately shows where each piece of the theory sits (executed here on the `airway` counts from Section 2.4, DESeq2 1.42.0).

```r
dds <- estimateSizeFactors(dds)                    # median-of-ratios size factors s_j
dds <- estimateDispersions(dds)                    # gene-wise estimates -> trend -> shrunken (MAP) alpha_g
plotDispEsts(dds)                                  # the Fig. 3.4b picture, from real data
dds <- nbinomWaldTest(dds)                         # Wald test for each coefficient
res <- results(dds, name = "dex_trt_vs_untrt", alpha = 0.05)
resLFC <- lfcShrink(dds, coef = "dex_trt_vs_untrt", type = "apeglm")   # not executed here (apeglm not installed)
ddl <- DESeq(dds, test = "LRT", reduced = ~ cell)  # likelihood-ratio test: does dex improve on ~ cell?
```

On the `airway` data the Wald test finds 4,081 genes at an adjusted *P* below 0.05 and the likelihood-ratio test of the same term finds 4,051. The median gene-wise dispersion is 0.017 (a coefficient of variation near 13%) and the mean 0.044, far from the Poisson value of zero.

limma-voom takes a different route: it transforms counts to log-CPM, estimates how the variance depends on the mean, and gives each observation a precision weight. It then uses limma's linear models with empirical-Bayes moderated variances. It handles complex designs, random effects (via `duplicateCorrelation` or dream) and large samples well.

## 3.2 Multiple testing

With 20,000 genes, 5% of them (1,000) would pass $p < 0.05$ by chance. The **Benjamini–Hochberg** procedure controls the false discovery rate (FDR): the expected fraction of false positives among the genes called.

> **Worked example: BH.** Eight sorted p-values: 0.001, 0.008, 0.039, 0.041, 0.042, 0.060, 0.074, 0.205. Compute $p_{(i)} \cdot m / i$ with $m = 8$: 0.008, 0.032, 0.104, 0.082, 0.067, 0.080, 0.085, 0.205. Then take the running minimum from the bottom up: q = 0.008, 0.032, 0.067, 0.067, 0.067, 0.080, 0.085, 0.205. At FDR 5%, only the first two genes are called.

The same arithmetic in R (executed here) reproduces the worked example:

```r
p <- c(0.001, 0.008, 0.039, 0.041, 0.042, 0.060, 0.074, 0.205)
round(p.adjust(p, method = "BH"), 3)    # 0.008 0.032 0.067 0.067 0.067 0.080 0.085 0.205
```

DESeq2 also applies **independent filtering**: genes with counts too low to ever reach significance are removed before the correction, which increases power without breaking FDR control.

{{< figure src="images/guide/g3_ma_volcano.png" caption="**Fig. 3.5 | MA and volcano plots of a differential-expression test.** Simulated experiment with 10,000 genes, 4 versus 4 samples and 10% of genes truly changed. **a**, Log₂ fold change (M) against mean log₂ normalised count (A). **b**, −log₁₀*P* against log₂ fold change. Orange, false discovery rate < 5% (197 genes). For illustration, the test is a Welch *t*-test on log₂ normalised counts with Benjamini–Hochberg correction; a negative binomial model with shrunken dispersions has more power at this sample size. Data are simulated." >}}

## 3.3 Large population samples

[Li et al. 2022](https://doi.org/10.1186/s13059-022-02648-4) permuted labels in population-scale datasets (GTEx, TCGA, hundreds of samples) and found that DESeq2 and edgeR declared many genes significant under the null, because a few outliers violate the negative binomial assumption. The Wilcoxon rank-sum test controlled the false discovery rate. For n in the hundreds, use a rank test or limma-voom and check calibration with permutations.

The permutation check is a few lines in R: shuffle the condition labels so that no gene can truly differ, then count how often each test calls a gene at $P < 0.05$. A calibrated test returns about 5%. Run it on your own `dds` when the sample size is in the hundreds; the example below uses simulated null counts so that it runs anywhere (executed here: DESeq2 called 6.3% and the Wilcoxon test 5.4% of 2,000 null genes at 40 samples).

```r
library(DESeq2)
set.seed(1)
d0 <- makeExampleDESeqDataSet(n = 2000, m = 40)              # replace with your own dds
d0$condition <- factor(sample(rep(c("A", "B"), 20)))         # permuted labels = a true null
d0 <- DESeq(d0)
p_deseq  <- results(d0)$pvalue
nc       <- counts(d0, normalized = TRUE)
p_wilcox <- apply(nc, 1, function(x) wilcox.test(x ~ d0$condition)$p.value)
c(DESeq2 = mean(p_deseq < 0.05, na.rm = TRUE), Wilcoxon = mean(p_wilcox < 0.05))
```

## 3.4 Batch effects

Put batch in the design matrix (`~ batch + condition`) rather than correcting first and testing second, which underestimates uncertainty. If batch is unknown, estimate hidden factors with RUVSeq ([Risso et al. 2014](https://doi.org/10.1038/nbt.2931)) or surrogate variables. For visualisation or clustering only, ComBat-seq ([Zhang et al. 2020](https://doi.org/10.1093/nargab/lqaa078)) adjusts counts directly.

## 3.5 Gene sets

Two families of tests ask whether a pathway, not a gene, responds:

- **Over-representation** (ORA) takes the list of significant genes and asks whether a pathway is over-represented, using the hypergeometric distribution.
- **Rank-based** tests (GSEA, fgsea) use all genes ranked by a statistic and ask whether the pathway's genes sit near the top or bottom. No threshold needed.

> **Worked example: ORA.** 20,000 genes tested; 1,000 called; a pathway has 200 genes, 25 of them called. Expected by chance: $1000 \times 200 / 20000 = 10$, so the enrichment is 2.5-fold. The hypergeometric probability of 25 or more is $2.3 \times 10^{-5}$. Use the genes that were actually tested as the background, not the whole genome: genes never expressed in the tissue cannot be called and inflate the apparent enrichment.

A rank-based test on the `airway` result with fgsea ([Korotkevich et al. 2016](https://doi.org/10.1101/060012)) and the MSigDB Hallmark sets (executed here with fgsea 1.28.0 and msigdbr 26.1.1). The ranking statistic is the Wald statistic, which carries both effect size and precision; gene symbols come from the GENCODE table of Section 2.4 (`tx2gene_sym.tsv`) after removing the Ensembl version suffix.

```r
library(fgsea); library(msigdbr); library(data.table)
map  <- unique(fread("tx2gene_sym.tsv", header = FALSE, col.names = c("tx", "gene", "symbol"))[
                 , .(gene = sub("\\..*", "", gene), symbol)])
stat <- res$stat; names(stat) <- map$symbol[match(rownames(res), map$gene)]
stat <- stat[!is.na(names(stat)) & !is.na(stat)]
stat <- tapply(stat, names(stat), function(x) x[which.max(abs(x))])   # one value per symbol
ranks <- sort(unlist(as.list(stat)), decreasing = TRUE)
h <- msigdbr(species = "Homo sapiens", collection = "H")             # argument is 'category' in msigdbr < 10
pathways <- split(h$gene_symbol, h$gs_name)
set.seed(42)
fg <- fgsea(pathways = pathways, stats = ranks, minSize = 15, maxSize = 500)
fg[order(padj)][1:5, .(pathway, size, NES, padj)]
plotEnrichment(pathways[["HALLMARK_TNFA_SIGNALING_VIA_NFKB"]], ranks)
```

Here 15,566 genes were ranked and 18 of the 50 Hallmark sets had an adjusted *P* below 0.05; the top sets were HALLMARK_ADIPOGENESIS (NES 1.98) and HALLMARK_TNFA_SIGNALING_VIA_NFKB (NES 1.85), both positive, i.e. up with dexamethasone. Exact values change slightly with the permutation seed and the MSigDB release.

## 3.6 Isoforms and splicing

Differential transcript usage (DRIMSeq, DEXSeq on Salmon output) and event-level splicing with rMATS ([Shen et al. 2014](https://doi.org/10.1073/pnas.1419161111)) answer different questions from gene-level DE: a gene can keep its total output while switching isoform. Long-read RNA-seq identifies full-length isoforms directly. The LRGASP consortium ([Pardo-Palacios et al. 2024](https://doi.org/10.1038/s41592-024-02298-3)) found that longer, more accurate reads identify transcripts better, while quantification was still more accurate from greater read depth, which short reads provide more cheaply.

**Three tools, three questions.**

- **DEXSeq** ([Anders et al. 2012](https://doi.org/10.1101/gr.133744.111)) tests *differential exon usage*: for each exon bin it asks whether the share of the gene's reads changes between conditions (a negative binomial model with a condition-by-exon interaction). The Salmon-based DTU workflow of [Love et al. 2018](https://doi.org/10.12688/f1000research.15398.3) runs DRIMSeq filtering, DEXSeq testing and stageR to control the false discovery rate at gene and transcript level together. Use it when you want transcript-level conclusions and trust the annotation.
- **rMATS** tests *annotated event types* (skipped exon, alternative 5′/3′ splice site, mutually exclusive exons, retained intron) via the change in percent spliced in, $\Delta\psi$. Use it for a clean, interpretable event list; it needs the BAM from a splice-aware aligner.
- **LeafCutter** ([Li et al. 2017](https://doi.org/10.1038/s41588-017-0004-9)) is annotation-free: it clusters overlapping introns from split reads and tests the intron proportions within each cluster with a Dirichlet-multinomial model. Use it when annotation is incomplete, or for splicing QTL (sQTL) mapping at population scale, because the intron-usage phenotype is easy to feed to QTL tools.

A pitfall shared by all three: a splicing change inferred at low coverage is unreliable. Require a minimum number of junction reads per sample (often 10 or more) before testing, and confirm top hits visually (Sashimi plots) in the BAM.

## 3.7 Long-read RNA-seq and isoforms

{{< figure src="images/guide/g3_isoform.png" caption="**Fig. 3.6 | Short and long reads resolve isoforms differently.** A gene with four exons (E1–E4) makes isoform A (E1–E2–E4) and isoform B (E1–E3–E4). Short reads that fall inside a shared exon fit both isoforms; only reads spanning an informative junction (here E1–E2) separate them, so abundances are estimated statistically from all compatible reads. One long read covers the whole molecule and identifies isoform B directly. Schematic." >}}

Short reads (100–150 bp) see only fragments of a transcript, so full-length isoforms must be inferred (Fig. 3.6). Long-read platforms sequence the whole molecule:

| Protocol | What is read | Strengths | Limits |
|---|---|---|---|
| PacBio Iso-Seq | Full-length cDNA, circular consensus (HiFi) reads | High per-read accuracy, clean splice junctions | Lower throughput per run, so costly per sample; Kinnex concatenates cDNA fragments to raise the number of reads per run |
| ONT cDNA | Full-length cDNA, nanopore | High throughput, low cost, portable | Higher raw error rate than HiFi; template-switching artefacts |
| ONT direct RNA | The RNA molecule itself, no reverse transcription or PCR | No RT or amplification bias; reads modifications (m6A and others); poly(A) length | Needs more input RNA, lower yield, 3′ end truncation |

The LRGASP consortium ([Pardo-Palacios et al. 2024](https://doi.org/10.1038/s41592-024-02298-3)) generated more than 427 million long reads from cDNA and direct RNA datasets of human, mouse and manatee and let developers compete. Its main findings: libraries with longer, more accurate reads gave more accurate transcript *identification* than libraries with more reads; *quantification* improved with read depth, so it remained limited in long-read data relative to deep short-read data; in well-annotated genomes, reference-based tools did best; and for rare or novel transcripts, or reference-free analysis, orthogonal data and replicates are advised.

**Tools.** Bambu ([Chen et al. 2023](https://doi.org/10.1038/s41592-023-01908-w)) discovers and quantifies transcripts using a context-aware model that learns from the annotation. IsoQuant ([Prjibelski et al. 2023](https://doi.org/10.1038/s41587-022-01565-y)) assigns reads to known and novel isoforms using intron graphs. FLAIR corrects splice junctions and calls isoforms from long-read alignments; StringTie2 ([Kovaka et al. 2019](https://doi.org/10.1186/s13059-019-1910-1)) assembles them. **SQANTI3** ([Pardo-Palacios et al. 2024](https://doi.org/10.1038/s41592-024-02229-2); first version [Tardaguila et al. 2018](https://doi.org/10.1101/gr.222976.117)) classifies each detected isoform against the annotation:

| SQANTI3 category | Meaning | Treat as |
|---|---|---|
| FSM, full splice match | All junctions match a reference transcript | Known isoform |
| ISM, incomplete splice match | Consecutive subset of a reference transcript's junctions | Often a 5′ fragment (degradation), check carefully |
| NIC, novel in catalogue | New combination of known donors and acceptors | Plausible novel isoform |
| NNC, novel not in catalogue | Uses at least one new donor or acceptor | Most novel and most error-prone |
| Others | Genic genomic, antisense, fusion, intergenic, genic intron | Frequently artefacts or non-coding events |

SQANTI3 also flags likely artefacts (reverse-transcriptase template switching, non-canonical junctions near short repeats, lack of short-read junction support, no CAGE or polyA support), and its rule-based or machine-learning filters should be applied before any "novel isoform" claim. **Practical rule:** use long reads for isoform discovery and splice-junction structure, and short reads (or deep long-read data with replicates) for quantitative differential expression; combine them when both matter.

## 3.8 Power analysis and sample size

**Why replicates beat depth.** For a gene with mean count $\mu$ and dispersion $\alpha$, the variance of one log-count is approximately $1/\mu + \alpha$ (delta method on the NB variance $\mu + \alpha\mu^2$). Averaging over $n$ replicates divides it by $n$. The standard error of the log fold change between two groups of $n$ is therefore

$$
\mathrm{SE} \approx \sqrt{\frac{2\,(1/\mu + \alpha)}{n}} .
$$

Depth raises $\mu$ and shrinks only the $1/\mu$ part. The biological term $\alpha$ is untouched by depth and falls only with $n$.

> **Worked example: power of a two-group test.** Gene mean $\mu = 50$ counts, $\alpha = 0.1$ (a biological coefficient of variation of about 32%), true fold change 2 ($\beta = \ln 2 = 0.693$), two-sided test at $p = 0.001$ ($z = 3.29$), Wald approximation.
>
> 1. $n = 3$ per group: $\mathrm{SE} = \sqrt{2 \times 0.12/3} = 0.283$. Power $= \Phi(0.693/0.283 - 3.29) = \Phi(-0.84) = 0.20$.
> 2. $n = 6$: $\mathrm{SE} = 0.200$, power $= \Phi(3.47 - 3.29) = 0.57$.
> 3. $n = 12$: power $= 0.95$.
> 4. Double the depth at $n = 3$ ($\mu = 100$): power rises only from 0.20 to 0.23. Even infinite depth ($1/\mu \to 0$) caps it at 0.27, while doubling the replicates reaches 0.57.
> 5. Sample size for 80% power: $n = 2(1/\mu + \alpha)(z_{\alpha/2} + z_\beta)^2/\beta^2$ with $z_{\alpha/2} + z_\beta = 3.29 + 0.84 = 4.13$ gives 8.5, so **9 per group** at $\mu = 50$. For a weakly expressed gene ($\mu = 10$) it is 15 per group; for $\mu = 200$ it is 8; for a 1.5-fold change at $\mu = 50$ it is 25.

Fig. 3.7 plots the same formula over a range of replicates and depths: the curves for more replicates rise steeply, while extra depth flattens out quickly.

{{< figure src="images/guide/g3_power.png" caption="**Fig. 3.7 | Replicates, not depth, limit power for a typical gene.** Power of a two-group Wald test for a twofold change at *P* < 0.001, from the approximation SE = √(2(1/μ + α)/*n*) with dispersion α = 0.1, as in the worked example. **a**, Power against replicates per group for mean counts of 10, 50 and 200; dashed line, 80% power. **b**, Power against sequencing depth (1× gives a mean count of 50) for 3, 6 and 12 replicates per group; dotted line, the limit for 3 replicates at infinite depth (0.27). Curves are computed from the formula, not simulated." >}}

This is an approximation for one gene at a fixed $\mu$, $\alpha$ and a stringent per-gene threshold chosen to mimic multiple testing; it ignores dispersion shrinkage, which helps in practice. For planning, simulation-based tools model the whole transcriptome: PROPER ([Wu et al. 2015](https://doi.org/10.1093/bioinformatics/btu640)) simulates power from a pilot dataset's mean and dispersion distribution, and [Ching et al. 2014](https://doi.org/10.1261/rna.046011.114) give the corresponding analytic treatment; RNASeqPower ([Hart et al. 2013](https://doi.org/10.1089/cmb.2012.0283)) gives closed-form sample size estimates. Always take the dispersion from a pilot or a similar published cohort of the *same tissue and population*: dispersion in human cohorts is much larger than in cell lines, which is why [Schurch et al. 2016](https://doi.org/10.1261/rna.053959.115) numbers (yeast) are an optimistic lower bound for human studies.

## 3.9 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| NB generalised linear model (Wald or likelihood-ratio test) | Counts are NB with a mean-dependent dispersion shrunk to a trend | Gene-level DE with arbitrary designs | DESeq2, edgeR | Mis-calibrated at large $n$ with outliers ([Li et al. 2022](https://doi.org/10.1186/s13059-022-02648-4)) |
| Quasi-likelihood F-test | As above, but the uncertainty of the dispersion is carried into an F distribution | Small experiments, stricter type I error | edgeR `glmQLFit` ([Law et al. 2016](https://doi.org/10.12688/f1000research.9005.3)) | Less power than the plain LRT when replicates are very few |
| voom precision weights, then linear model | log-CPM is approximately normal; variance follows a smooth function of the mean | Complex designs, random effects, large $n$ | limma-voom, dream | Weak for very low counts |
| Rank test | Exchangeable samples, no model | Large population cohorts | Wilcoxon rank-sum | No covariates; the smallest attainable p-value is limited when groups are small (4 vs 4 gives 0.029) |
| EM over equivalence classes | Reads are drawn from transcripts in proportion to abundance and length | Transcript quantification, shared reads | Salmon, kallisto, RSEM | Depends on annotation completeness |
| Dirichlet-multinomial / NB interaction | Isoform or intron proportions vary between groups | Differential transcript or intron usage | DRIMSeq, DEXSeq, LeafCutter | Needs enough coverage per feature |
| Factor models (surrogate variables, RUV, ComBat) | Unwanted variation is low-rank or shifts mean and variance per batch | Batch and hidden-factor correction | sva, RUVSeq, ComBat-seq | Can remove real signal if the factor correlates with condition |
| Permutation and rank statistics (GSEA) | Pathway genes sit at random in the ranking under the null | Pathway-level tests | GSEA, fgsea ([Korotkevich et al. 2016](https://doi.org/10.1101/060012), *preprint*) | Gene-label permutation ignores gene correlation; sample permutation needs several samples per group |
| NB autoencoder for outliers | Most samples are controls; sample-specific covariation can be learned | Aberrant expression in a single patient | OUTRIDER | Needs tens of samples of the tissue (about 50 recommended) |

**Which model when.** Fewer than about 10 samples per group: DESeq2 or edgeR (preferably quasi-likelihood). Complex or repeated-measure designs, or very many samples: limma-voom or dream. Hundreds of samples with non-normal outliers: a rank test, or voom with a permutation check. Pathway questions: ORA for a fixed gene list, GSEA when there is no natural cut-off (use the GSEA original method, [Subramanian et al. 2005](https://doi.org/10.1073/pnas.0506580102)). Transcript-level questions: Salmon plus DEXSeq or DRIMSeq, never gene-level DE.
