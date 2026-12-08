---
title: "3. Bulk RNA-seq"
linkTitle: "3. Bulk RNA-seq"
weight: 3
math: true
---

Counting transcripts across samples and asking which genes change between conditions.

{{< figure src="images/guide/g3_library.jpg" caption="**Fig. 3.1 | Bulk RNA-seq library preparation.** Total RNA is enriched for mRNA by poly(A) selection or depleted of ribosomal RNA, fragmented and reverse-transcribed; incorporating dUTP in the second strand preserves strand information. After adapter ligation, PCR amplification and sequencing, reads are aligned to a gene model and counted per gene and sample." >}}

## 1. Beginner

### 1.1 What is measured

Ribosomal RNA is 80–90% of total RNA, so it must be removed or the library is wasted on it. Two strategies:

| Strategy | Keeps | Loses | Use |
|---|---|---|---|
| Poly(A) selection (oligo-dT beads) | Mature mRNA, polyadenylated lncRNA | Histone mRNA, most non-coding RNA, degraded RNA | Good-quality RNA, gene expression |
| rRNA depletion | mRNA, pre-mRNA (intronic reads), non-polyadenylated RNA | rRNA only | Degraded or FFPE RNA, total transcriptome |

The RNA is fragmented, converted to cDNA and sequenced. The number of reads from a gene is proportional to

$$
\text{reads} \propto \text{expression} \times \text{transcript length} \times \text{library depth}.
$$

Normalisation removes the last two factors so that samples and genes can be compared.

**Strandedness.** In the common dUTP protocol, the second cDNA strand contains uracil and is not amplified, so every read keeps the information of which strand the RNA came from. This separates overlapping genes on opposite strands and antisense transcription. Set strandedness correctly in the quantifier (Salmon infers it with `-l A`; RSeQC `infer_experiment.py` checks a BAM): a wrong setting silently discards half the reads.

### 1.2 Files

FASTQ → BAM/CRAM (alignment) *or* an equivalence-class table (pseudoalignment) → a **count matrix** (genes × samples) → results table. A **GTF/GFF3** annotation defines genes and transcripts; the annotation version (GENCODE or Ensembl release) belongs in the methods.

### 1.3 Units you will meet

| Unit | Formula | Use |
|---|---|---|
| CPM | count / total counts × 10⁶ | Within-gene comparison across samples |
| TPM | (count / length) / Σ(count / length) × 10⁶ | Within-sample comparison across genes |
| Raw counts | — | Input to DESeq2, edgeR, limma-voom |

> **Worked example: TPM.** Gene A is 1 kb long with 100 reads; gene B is 4 kb with 200 reads. Reads per kilobase: A = 100, B = 50; their sum is 150. TPM: A = 100/150 × 10⁶ = 666,667; B = 333,333. Gene B has more reads but half the transcripts of A, because each B transcript yields four times as many fragments.

Never feed TPM or FPKM into a count-based differential expression model: they discard the information about how many reads, and therefore how much certainty, each number rests on.

### 1.4 Worked example: DESeq2 size factors

Three genes in two samples:

| Gene | Sample 1 | Sample 2 | Geometric mean |
|---|---|---|---|
| A | 10 | 20 | $\sqrt{10 \times 20} = 14.14$ |
| B | 100 | 200 | 141.4 |
| C | 50 | 60 | 54.77 |

Step 1. Divide each count by the gene's geometric mean.
Sample 1: 10/14.14 = 0.707, 100/141.4 = 0.707, 50/54.77 = 0.913.
Sample 2: 1.414, 1.414, 1.095.

Step 2. The size factor is the median of each column: $s_1 = 0.707$, $s_2 = 1.414$.

Step 3. Divide counts by the size factor. Genes A and B become identical across samples (14.1 and 14.1). Gene C becomes 70.7 versus 42.4: it is the gene that changes.

The method assumes that **most genes do not change**. If a treatment raises total transcription globally, every gene appears unchanged after normalisation; spike-in controls (ERCC) are then needed.

### 1.5 TMM in one line

edgeR's TMM compares each sample with a reference sample through log-ratios $M_g = \log_2\!\big[(x_{g1}/N_1)/(x_{g2}/N_2)\big]$ and average log-expression $A_g$. It trims the 30% most extreme $M$ values and the 5% most extreme $A$ values, and takes a weighted mean of the remaining $M_g$ as the log scaling factor. Same assumption, different robust estimator.

## 2. Intermediate: the standard workflow

{{< figure src="images/guide/g3_workflow.png" caption="**Fig. 3.2 | A standard bulk RNA-seq workflow.** After trimming and quality control (fastp, FastQC), reads are either aligned with STAR, giving BAM files for quality control (RSeQC, Qualimap) and for splicing, variant and allele-specific analyses, or quantified directly with Salmon. Transcript estimates are summarised to genes with tximport, modelled with DESeq2, edgeR or limma-voom, and followed by MA and volcano plots with shrunken fold changes and gene-set analysis. nf-core/rnaseq runs STAR and Salmon together and collects all quality control in one MultiQC report. Schematic." >}}

| Step | Tools | Notes |
|---|---|---|
| Read QC, trimming | FastQC, fastp | Adapter content, base quality |
| Alignment | STAR ([Dobin et al. 2013](https://doi.org/10.1093/bioinformatics/bts635)) | Spliced alignment; BAMs for QC, splicing and variant calling |
| Quantification | Salmon ([Patro et al. 2017](https://doi.org/10.1038/nmeth.4197)), kallisto ([Bray et al. 2016](https://doi.org/10.1038/nbt.3519)) | Models reads that map to several isoforms |
| Import | tximport | Sums transcript estimates to genes with an offset for length |
| Differential expression | DESeq2 ([Love et al. 2014](https://doi.org/10.1186/s13059-014-0550-8)), edgeR ([Robinson and Oshlack 2010](https://doi.org/10.1186/gb-2010-11-3-r25)), limma-voom ([Law et al. 2014](https://doi.org/10.1186/gb-2014-15-2-r29)) | Section 3 |
| Pipeline | nf-core/rnaseq | Runs STAR and Salmon together; the sensible default |

### 2.1 Quality control

| Metric | Typical good value (human, poly(A)) | A bad value suggests |
|---|---|---|
| Uniquely mapped reads | > 70–80% | Contamination, wrong species, degraded RNA |
| rRNA fraction | < 5% | Failed selection or depletion |
| Exonic fraction | > 60% for poly(A); lower for total RNA | Genomic DNA contamination, pre-mRNA |
| Gene-body coverage | even from 5′ to 3′ | Strong 3′ bias = degraded RNA (low RIN) |
| Strandedness | > 90% of reads on the expected strand | Wrong kit setting or unstranded library |
| Sample PCA | groups by condition | Groups by batch or RIN: confounding |

Duplication is high in RNA-seq for a good reason (highly expressed genes); do not remove duplicates without UMIs.

### 2.2 Design

{{< figure src="images/guide/g3_design.png" caption="**Fig. 3.3 | Batch must not coincide with condition.** **a**, A confounded design: all six control samples are in batch 1 and all six treated samples in batch 2, so batch and condition are the same variable and no model can separate them. **b**, A balanced design with three samples of each condition in each batch; a model of the form ~ batch + condition estimates both effects. Schematic." >}}

**Replicates.** [Schurch et al. 2016](https://doi.org/10.1261/rna.053959.115) sequenced 48 replicates per condition in yeast and recommended at least six biological replicates per group, and at least twelve when changes of every size matter. Three replicates detect only large fold changes. Depth beyond 20–30 million reads per sample adds less than another replicate.

**Pitfalls.**

- Batch confounded with condition (all controls sequenced in one run).
- Treating technical replicates as biological replicates.
- Filtering genes with a rule that depends on the condition labels.

### 2.3 Quantification in depth

**Two ways to count.** *Alignment-based counting* aligns reads to the genome with a splice-aware aligner (STAR), then assigns each read to a gene with featureCounts ([Liao et al. 2013](https://doi.org/10.1093/bioinformatics/btt656)) or HTSeq ([Anders et al. 2014](https://doi.org/10.1093/bioinformatics/btu638)). Each read is a whole integer count for one gene; reads overlapping two genes or several isoforms are either dropped as ambiguous or assigned by a rule. This is simple, robust and gives a BAM, but it cannot say *which isoform* a read came from. *Selective alignment* (Salmon; kallisto uses pseudoalignment) maps reads to the transcriptome only, keeps every compatible transcript for each read and then estimates abundances statistically. [Srivastava et al. 2020](https://doi.org/10.1186/s13059-020-02151-8) showed that the mapping method itself changes transcript abundance estimates, which is why Salmon's selective alignment (with decoy sequences from the genome) is preferred to naive transcriptome mapping.

| | featureCounts / HTSeq | Salmon / kallisto |
|---|---|---|
| Input | Genome BAM (STAR) | FASTQ (or transcriptome BAM) |
| Unit counted | Reads per gene | Estimated fragments per transcript |
| Multi-isoform reads | Dropped or assigned by rule | Shared by an EM algorithm |
| Gives transcript-level estimates | No | Yes (needed for DTU, isoform switching) |
| Outputs useful for QC, variants | Yes (BAM) | No |
| Typical use | Gene-level DE with BAM-based QC | Gene- or transcript-level DE, fast, low memory |

Use both only through nf-core/rnaseq (STAR then Salmon): you get BAM-based QC and the better estimates.

**Equivalence classes.** Many reads are compatible with exactly the same set of transcripts. Salmon groups them: all reads compatible with {A} form one class, those compatible with {A, B} another. The EM algorithm then works on a few class counts rather than millions of reads. Each class $c$ has a count $n_c$ and a set of compatible transcripts. The EM iterates two steps: (E) divide each class count among its transcripts in proportion to the current abundance per base, $\alpha_t / \ell_t$; (M) sum the shares to give new transcript read estimates $\alpha_t$. Here $\ell_t$ is the *effective length* (transcript length minus the mean fragment length, so a transcript is penalised for positions where a fragment cannot start). The real Salmon likelihood also includes fragment-length, positional and GC bias terms; the example below keeps only length.

> **Worked example: one EM step for two transcripts sharing reads.** Transcript A has effective length $\ell_A = 900$ and B has $\ell_B = 1900$. There are 120 fragments in three classes: 60 compatible only with A, 20 only with B, and 40 compatible with both. Start with $\alpha_A = \alpha_B = 60$.
>
> 1. Rates: $\alpha_A/\ell_A = 60/900 = 0.0667$ and $\alpha_B/\ell_B = 60/1900 = 0.0316$.
> 2. E step for the shared class: A gets $0.0667/(0.0667+0.0316) = 0.679$ of the 40 fragments (27.14) and B gets 0.321 (12.86).
> 3. M step: $\alpha_A = 60 + 27.14 = 87.14$ and $\alpha_B = 20 + 12.86 = 32.86$.
> 4. Repeat. After iteration 2: 93.94 and 26.06; iteration 3: 95.35 and 24.65; iteration 5: 95.69 and 24.31. The fixed point is $\alpha_A = 95.71$, $\alpha_B = 24.29$.
>
> The shared reads end up mostly on A because A is the shorter transcript with more unique evidence, so a given read is more likely to come from it. Counting unique reads only would give 60 and 20; splitting shared reads evenly would give 80 and 40. Converting to TPM (rate $\alpha_t/\ell_t$, rescaled to sum to $10^6$) gives 892,670 for A and 107,330 for B.

**tximport and the length offset.** Transcript-level estimates are summed to genes with tximport ([Soneson et al. 2015](https://doi.org/10.12688/f1000research.7563.2)). The problem it solves is that a gene's average transcript length changes between samples when isoform usage changes, so raw summed counts confound expression with length. tximport therefore supplies the DESeq2 or edgeR model with a gene-by-sample **offset** built from the average transcript length per sample, divided by its geometric mean across samples.

> **Worked example: why the offset matters.** A gene has isoform 1 (1,000 bp) and isoform 2 (3,000 bp). In sample 1 the abundance fractions are 80% and 20%; in sample 2 they are 20% and 80%. Both samples have 1,000 counts for the gene.
>
> 1. Average length: sample 1 = $0.8 \times 1000 + 0.2 \times 3000 = 1400$ bp; sample 2 = $0.2 \times 1000 + 0.8 \times 3000 = 2600$ bp.
> 2. Geometric mean: $\sqrt{1400 \times 2600} = 1907.9$ bp. Offsets (length / geometric mean): 0.734 and 1.363.
> 3. Length-aware expression is count / length: $1000/1400 = 0.714$ and $1000/2600 = 0.385$, a 1.86-fold decrease ($\log_2 = 0.89$) in sample 2.
>
> A model on raw counts sees no change. With the offset, DESeq2 correctly reports a decrease of roughly 1.86-fold: the same number of reads came from a longer transcript, so fewer molecules were present. This is the case for using tximport rather than rounding TPM or counts yourself.

**Decision rule.** Use alignment-based counts when a BAM is needed anyway (variant calling, allele-specific expression, fusion calling) and isoforms do not matter. Use Salmon plus tximport as the default for DE, and always for transcript-level questions. Check strandedness (Salmon `--libType A` infers it; featureCounts needs `-s 0/1/2` set correctly, and a wrong value silently halves or empties counts).

## 3. Advanced

### 3.1 The negative binomial model

Counts of one gene across biological replicates vary more than Poisson sampling allows, because the true expression itself varies between people or cultures. DESeq2 and edgeR model counts as negative binomial:

$$
K_{gj} \sim \mathrm{NB}(\mu_{gj}, \alpha_g), \qquad \mu_{gj} = s_j\, q_{gj}, \qquad \log_2 q_{gj} = x_j^\top \beta_g, \qquad \mathrm{Var}(K_{gj}) = \mu_{gj} + \alpha_g \mu_{gj}^2 .
$$

{{< figure src="images/guide/g3_meanvar.png" caption="**Fig. 3.4 | RNA-seq counts are overdispersed, and dispersion estimates benefit from shrinkage.** Simulated counts for 5,000 genes in 6 replicates. **a**, Per-gene variance against mean. The variance grows faster than the mean, as the negative binomial predicts (orange; variance = mean + α·mean²) and the Poisson does not (blue). **b**, Per-gene dispersion estimates (grey) scatter widely around the true trend (black); shrinking them towards the trend (orange) removes most of the noise. The shrinkage shown is a simple empirical-Bayes weight on the log scale that illustrates the principle; it is not the DESeq2 estimator. Data are simulated." >}}

The dispersion $\alpha_g$ is the key quantity. With three to six replicates, a gene's own estimate is very noisy (Fig. 3.4b), so both tools **shrink** it towards a trend fitted across all genes. Shrinking dispersion is what makes small experiments usable at all. DESeq2 also shrinks log fold changes (apeglm), which gives better rankings than raw estimates, particularly for low counts.

> **Worked example: a Wald test.** A gene has $\widehat{\mathrm{LFC}} = 1.2$ with standard error 0.35. Then $z = 1.2/0.35 = 3.43$ and $p = 2\Phi(-3.43) = 6 \times 10^{-4}$. Whether that survives depends on how many genes were tested (next section).

limma-voom takes a different route: it transforms counts to log-CPM, estimates how the variance depends on the mean, and gives each observation a precision weight. It then uses limma's linear models with empirical-Bayes moderated variances. It handles complex designs, random effects (via `duplicateCorrelation` or dream) and large samples well.

### 3.2 Multiple testing

With 20,000 genes, 5% of them (1,000) would pass $p < 0.05$ by chance. The **Benjamini–Hochberg** procedure controls the false discovery rate (FDR): the expected fraction of false positives among the genes called.

> **Worked example: BH.** Eight sorted p-values: 0.001, 0.008, 0.039, 0.041, 0.042, 0.060, 0.074, 0.205. Compute $p_{(i)} \cdot m / i$ with $m = 8$: 0.008, 0.032, 0.104, 0.082, 0.067, 0.080, 0.085, 0.205. Then take the running minimum from the bottom up: q = 0.008, 0.032, 0.067, 0.067, 0.067, 0.080, 0.085, 0.205. At FDR 5%, only the first two genes are called.

DESeq2 also applies **independent filtering**: genes with counts too low to ever reach significance are removed before the correction, which increases power without breaking FDR control.

{{< figure src="images/guide/g3_ma_volcano.png" caption="**Fig. 3.5 | MA and volcano plots of a differential-expression test.** Simulated experiment with 10,000 genes, 4 versus 4 samples and 10% of genes truly changed. **a**, Log₂ fold change (M) against mean log₂ normalised count (A). **b**, −log₁₀*P* against log₂ fold change. Orange, false discovery rate < 5% (197 genes). For illustration, the test is a Welch *t*-test on log₂ normalised counts with Benjamini–Hochberg correction; a negative binomial model with shrunken dispersions has more power at this sample size. Data are simulated." >}}

### 3.3 Large population samples

[Li et al. 2022](https://doi.org/10.1186/s13059-022-02648-4) permuted labels in population-scale datasets (GTEx, TCGA, hundreds of samples) and found that DESeq2 and edgeR declared many genes significant under the null, because a few outliers violate the negative binomial assumption. The Wilcoxon rank-sum test controlled the false discovery rate. For n in the hundreds, use a rank test or limma-voom and check calibration with permutations.

### 3.4 Batch effects

Put batch in the design matrix (`~ batch + condition`) rather than correcting first and testing second, which underestimates uncertainty. If batch is unknown, estimate hidden factors with RUVSeq ([Risso et al. 2014](https://doi.org/10.1038/nbt.2931)) or surrogate variables. For visualisation or clustering only, ComBat-seq ([Zhang et al. 2020](https://doi.org/10.1093/nargab/lqaa078)) adjusts counts directly.

### 3.5 Gene sets

Two families of tests ask whether a pathway, not a gene, responds:

- **Over-representation** (ORA) takes the list of significant genes and asks whether a pathway is over-represented, using the hypergeometric distribution.
- **Rank-based** tests (GSEA, fgsea) use all genes ranked by a statistic and ask whether the pathway's genes sit near the top or bottom. No threshold needed.

> **Worked example: ORA.** 20,000 genes tested; 1,000 called; a pathway has 200 genes, 25 of them called. Expected by chance: $1000 \times 200 / 20000 = 10$, so the enrichment is 2.5-fold. The hypergeometric probability of 25 or more is $2.3 \times 10^{-5}$. Use the genes that were actually tested as the background, not the whole genome: genes never expressed in the tissue cannot be called and inflate the apparent enrichment.

### 3.6 Isoforms and splicing

Differential transcript usage (DRIMSeq, DEXSeq on Salmon output) and event-level splicing with rMATS ([Shen et al. 2014](https://doi.org/10.1073/pnas.1419161111)) answer different questions from gene-level DE: a gene can keep its total output while switching isoform. Long-read RNA-seq identifies full-length isoforms directly. The LRGASP consortium ([Pardo-Palacios et al. 2024](https://doi.org/10.1038/s41592-024-02298-3)) found that longer, more accurate reads identify transcripts better, while quantification was still more accurate from greater read depth, which short reads provide more cheaply.

**Three tools, three questions.**

- **DEXSeq** ([Anders et al. 2012](https://doi.org/10.1101/gr.133744.111)) tests *differential exon usage*: for each exon bin it asks whether the share of the gene's reads changes between conditions (a negative binomial model with a condition-by-exon interaction). The Salmon-based DTU workflow of [Love et al. 2018](https://doi.org/10.12688/f1000research.15398.3) runs DRIMSeq filtering, DEXSeq testing and stageR to control the false discovery rate at gene and transcript level together. Use it when you want transcript-level conclusions and trust the annotation.
- **rMATS** tests *annotated event types* (skipped exon, alternative 5′/3′ splice site, mutually exclusive exons, retained intron) via the change in percent spliced in, $\Delta\psi$. Use it for a clean, interpretable event list; it needs the BAM from a splice-aware aligner.
- **LeafCutter** ([Li et al. 2017](https://doi.org/10.1038/s41588-017-0004-9)) is annotation-free: it clusters overlapping introns from split reads and tests the intron proportions within each cluster with a Dirichlet-multinomial model. Use it when annotation is incomplete, or for splicing QTL (sQTL) mapping at population scale, because the intron-usage phenotype is easy to feed to QTL tools.

A pitfall shared by all three: a splicing change inferred at low coverage is unreliable. Require a minimum number of junction reads per sample (often 10 or more) before testing, and confirm top hits visually (Sashimi plots) in the BAM.

### 3.7 Long-read RNA-seq and isoforms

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

### 3.8 Power analysis and sample size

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

### 3.9 Analysis models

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


## 4. Future directions (2024–2026)

- Long-read isoform atlases per sample, and direct RNA sequencing that calls modifications (m6A, pseudouridine) in the same read.
- Pantranscriptomes matched to pangenome haplotypes (HPRC Release 2, *preprint*), which reduce reference bias in allele-specific expression.
- Read-level allele-specific expression on personal or graph genomes.

### 4.1 Research directions

- **Quantification from long reads.** LRGASP found identification solved better than quantification. The open problem is deeper, cheaper long-read data (Kinnex-style concatenation, higher-yield nanopore flow cells) and models that combine long-read structure with short-read depth.
- **Calibrated testing in cohorts.** Rank tests, permutation and robust models for hundreds to thousands of samples, plus pseudobulk and cell-type deconvolution, to separate expression changes from composition changes.
- **Splicing as a first-class phenotype.** Intron-usage and isoform QTLs, with annotation-free methods, explain disease variants that expression eQTLs miss.
- **Ancestry-matched references.** Expression and splicing reference panels for under-represented populations, including Southeast Asian cohorts; No verified Vietnamese bulk RNA-seq cohort paper was found (OpenAlex, December 2026), so none is cited.
- **Foundation models for expression.** Sequence-to-expression and expression foundation models are advancing quickly, but they are benchmarked mostly on European-ancestry data and should be treated as hypotheses until validated.

### 4.2 Applications

- **Rare-disease diagnosis.** When exome or genome sequencing finds no causal variant, RNA-seq of an accessible tissue can reveal aberrant expression, aberrant splicing and monoallelic expression. [Cummings et al. 2017](https://doi.org/10.1126/scitranslmed.aal5209) showed that RNA-seq improves the diagnostic yield in Mendelian disease; [Yépez et al. 2022](https://doi.org/10.1186/s13073-022-01019-9) described its clinical implementation with OUTRIDER ([Brechtmann et al. 2018](https://doi.org/10.1016/j.ajhg.2018.10.025)) for expression outliers and FRASER ([Mertes et al. 2021](https://doi.org/10.1038/s41467-020-20573-7)) for splicing outliers; FRASER 2.0 ([Scheller et al. 2023](https://doi.org/10.1016/j.ajhg.2023.10.014)) improves splicing detection with the intron Jaccard index. Results need a matched reference of control samples from the same tissue, and the diagnostic tissue (blood, fibroblasts) must express the gene of interest.
- **Long-read clinical use.** Full-length reads resolve complex splicing and phase variants to isoforms. A 2026 study reports that HiFi long-read RNA sequencing improves diagnostics in rare disorders ([Jaramillo Oquendo et al. 2026](https://doi.org/10.1038/s41431-026-02042-9)); read the original paper for the cohort and yield before relying on it.
- **Population-scale resources.** GTEx v8 ([GTEx Consortium 2020](https://doi.org/10.1126/science.aaz1776)) and the eQTL Catalogue ([Kerimov et al. 2023](https://doi.org/10.1371/journal.pgen.1010932)) provide uniformly processed expression, eQTL and transcript-level QTL data for colocalisation and fine-mapping. Check the GTEx portal for the current release before analysis.
- **Population-specific analysis.** Applying a European reference to an Asian cohort changes gene models, isoform usage and variant effects. Vietnamese long-read and genomics resources (for example VN1K) can supply population-matched references, but no verified published bulk RNA-seq application was found, so none is claimed.

## 5. Bridge to statistical genetics

Expression is the classic molecular trait for QTL mapping. GTEx v8 ([GTEx Consortium 2020](https://doi.org/10.1126/science.aaz1776)) maps eQTLs across 49 tissues. **Colocalisation** ([coloc; Giambartolomei et al. 2014](https://doi.org/10.1371/journal.pgen.1004383)) asks whether a GWAS signal and an eQTL share one causal variant, giving posterior probabilities for five hypotheses: H0 no association, H1 GWAS only, H2 eQTL only, H3 two distinct causal variants, H4 one shared variant. A PP.H4 above 0.8 is the usual evidence of a shared signal. Most eQTL resources are of European ancestry, so colocalisation in East and Southeast Asian GWAS is often underpowered; ancestry-matched eQTL data are one of the clearest gaps.

**Splicing QTLs and transcript-level QTLs.** Many GWAS signals act through splicing rather than total expression. sQTLs are mapped on intron-excision ratios from LeafCutter, and transcript-level QTLs on Salmon estimates; the eQTL Catalogue ([Kerimov et al. 2023](https://doi.org/10.1371/journal.pgen.1010932)) provides both. Run coloc separately for gene-level, transcript-level and splicing phenotypes: a signal absent from the gene-level eQTL can be present as an sQTL.

**Practical checklist for eQTL mapping.**

1. Normalise (TMM or DESeq2 size factors, then inverse-normal transform per gene), and remove hidden factors with PEER or principal components (typically tens of factors; more factors increase eQTL discovery until power is lost).
2. Adjust for genotype principal components (ancestry), sex, batch and, for blood or tumour, cell-type proportions.
3. Test variants within about 1 Mb of the transcription start site, with per-gene permutation to control the false discovery rate.
4. Colocalise with the GWAS using coloc; PP.H4 above 0.8 supports a shared causal variant, but PP.H3 high means two distinct signals, not "no effect".
5. For a trans-ancestry study, match the eQTL reference to the GWAS ancestry or use a fine-mapping method that models the reference LD of each population.

## 6. Exercises

<details>
<summary>1. Gene X: 2 kb, 300 reads. Gene Y: 0.5 kb, 150 reads. Which has the higher TPM in this sample?</summary>

RPK: X = 150, Y = 300. Y has twice the TPM of X despite half the reads.
</details>

<details>
<summary>2. Counts for one gene: sample 1 = 40, sample 2 = 90; size factors 0.8 and 1.5. What are the normalised counts?</summary>

40/0.8 = 50 and 90/1.5 = 60: a fold change of 1.2, not the raw 2.25.
</details>

<details>
<summary>3. Five p-values: 0.002, 0.010, 0.020, 0.300, 0.800. Which pass BH at 5%?</summary>

$p \cdot 5/i$: 0.010, 0.025, 0.033, 0.375, 0.800. The running minimum leaves the first three below 0.05.
</details>

<details>
<summary>4. All controls were extracted in March and all treated samples in June. What can you conclude?</summary>

Nothing about treatment alone: extraction date and condition are confounded. Report it as a limitation, or re-run with a balanced design.
</details>

<details>
<summary>5. Two transcripts, A (effective length 900) and B (1,900), start with 60 estimated fragments each. 40 fragments are compatible with both; 60 only with A and 20 only with B. What are the estimates after one EM iteration?</summary>

Rates: 60/900 = 0.0667, 60/1900 = 0.0316. A gets 0.0667/0.0983 = 0.679 of the 40 shared fragments (27.14), B gets 12.86. New estimates: A = 60 + 27.14 = 87.14, B = 20 + 12.86 = 32.86. The estimate converges to about 95.7 and 24.3.
</details>

<details>
<summary>6. How many replicates per group for 80% power to detect a 2-fold change for a gene with mean 50 and dispersion 0.1, at p = 0.001 (Wald approximation)? Would doubling depth help?</summary>

$n = 2(1/50 + 0.1)(4.13)^2/0.693^2 = 8.5$, so 9 per group. Doubling depth to a mean of 100 gives $n = 2(0.01 + 0.1)(17.07)/0.4805 = 7.8$, i.e. 8: a small gain because the dispersion term, which depth cannot reduce, dominates.
</details>

<details>
<summary>7. A gene has two isoforms of 1,000 bp and 3,000 bp. Count totals are equal in two samples, but the long isoform makes up 20% of the molecules in one sample and 80% in the other. Is the gene differentially expressed?</summary>

Average lengths are 1,400 and 2,600 bp. Counts divided by length give 0.714 and 0.385, a 1.86-fold difference, so yes: fewer molecules in the second sample. Without a length offset a count-based model would see no change.
</details>
