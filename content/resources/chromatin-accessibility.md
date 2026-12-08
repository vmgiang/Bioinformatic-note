---
title: "5. Chromatin accessibility: ATAC-seq and scATAC-seq"
linkTitle: "5. Chromatin accessibility"
weight: 5
math: true
---

Where the genome is open, and therefore where transcription factors can bind.

{{< figure src="images/guide/g5_atac.jpg" caption="**Fig. 5.1 | Principle of ATAC-seq.** Tn5 transposase loaded with sequencing adapters inserts preferentially into nucleosome-free DNA at transcription-factor-bound promoters and enhancers. The tagged fragments are sequenced and mapped back to the genome, where they pile up as peaks over open regions." >}}

## 1. Beginner

### 1.1 What is measured

ATAC-seq ([Buenrostro et al. 2013](https://doi.org/10.1038/nmeth.2688)) uses the Tn5 transposase, loaded with sequencing adapters, to cut and tag DNA in one step ("tagmentation"). Tn5 inserts preferentially where DNA is not wrapped around nucleosomes, so read density marks open chromatin: promoters, enhancers and insulators. It needs 500–50,000 cells, far fewer than DNase-seq, and works on single nuclei.

Two details of the chemistry show up in the analysis:

- Tn5 inserts as a dimer that cuts the two strands 9 bp apart, leaving a 9-bp duplication. Shifting + strand reads by +4 bp and − strand reads by −5 bp puts both ends on the centre of the insertion.
- Fragments come in a ladder: below 100 bp (nucleosome-free), then near 200, 400 and 600 bp (one, two and three nucleosomes between two cuts). A library without the ladder is usually over-digested or degraded.

### 1.2 Files

BAM → (single cell) `fragments.tsv.gz`, one line per fragment with its cell barcode → peaks (BED or narrowPeak) → bigWig coverage tracks → a peak × sample (or peak × cell) count matrix.

### 1.3 Worked example: the two QC numbers

**TSS enrichment.** Pile up Tn5 insertions around every transcription start site. If the mean depth at the TSS centre is 50 and the mean depth in the flanks (about ±2 kb) is 5,

$$
\text{TSS enrichment} = 50 / 5 = 10 .
$$

**FRiP** (fraction of reads in peaks). With 6 million of 20 million usable reads in peaks,

$$
\text{FRiP} = 6 / 20 = 0.30 .
$$

{{< figure src="images/guide/g5_qc.png" caption="**Fig. 5.2 | Quality-control signatures of a good ATAC-seq library.** **a**, Fragment-length distribution with a nucleosome-free peak and a ladder at one, two and three nucleosomes. **b**, Tn5 insertions around transcription start sites (TSS), normalised to the flanks; the TSS enrichment score is about 9. Dashed line, background. Data are simulated." >}}

| Metric | ENCODE guidance (GRCh38) | A low value suggests |
|---|---|---|
| TSS enrichment | > 7 ideal; 5–7 acceptable | Poor signal-to-noise, dead cells, over-fixation |
| FRiP | > 0.3 ideal; > 0.2 acceptable | Same |
| Mitochondrial reads | as low as possible | Poor nuclei isolation (mtDNA is not chromatinised) |
| Non-redundant fraction | > 0.9 | Too little input, over-amplified |
| Replicate concordance (IDR) | reproducible peaks | Noisy replicates |

The TSS cut-offs depend on the annotation used, so compare like with like.

## 2. Intermediate: the workflow

{{< figure src="images/guide/g5_workflow.png" caption="**Fig. 5.3 | Bulk and single-cell ATAC-seq workflows.** Top, bulk: trimming and alignment (Bowtie2); removal of mitochondrial reads, duplicates and blacklisted regions; Tn5 shift correction (+4/−5); peak calling (MACS3); reproducible peaks (IDR or consensus) and differential accessibility (DiffBind). Bottom, single cell: fragment files; cell quality control (TSS enrichment, fragments per cell, FRiP); a cell × tile or peak matrix; latent semantic indexing (TF-IDF and SVD) or spectral embedding; clustering with chromVAR motif deviations; and peak–gene links, including from multiome data. Tools: nf-core/atacseq (bulk); ArchR, Signac and SnapATAC2 (single cell). Schematic." >}}

| Step | Tools | Notes |
|---|---|---|
| Trim, align | fastp or Trim Galore; Bowtie2 or BWA-MEM2 | Paired-end |
| Filter | Remove mitochondrial reads, duplicates, ENCODE blacklist regions ([Amemiya et al. 2019](https://doi.org/10.1038/s41598-019-45839-z)) | Mito reads can be half the library |
| Tn5 shift | +4 bp on the + strand, −5 bp on the − strand | Centres the insertion |
| Peak calling | MACS3 (successor of MACS2), Genrich | Either call on whole fragments (`-f BAMPE`) or on cut sites (`--nomodel --shift -75 --extsize 150`) |
| Reproducibility | IDR or consensus peaks across replicates | See the [ChIP-seq chapter](../chip-seq/#31-how-idr-works) |
| Differential accessibility | DiffBind, DESeq2/edgeR on peak counts | Same count models as RNA-seq |
| Footprinting | TOBIAS ([Bentsen et al. 2020](https://doi.org/10.1038/s41467-020-18035-1)) | A bound factor protects its site from Tn5 |
| Pipeline | nf-core/atacseq | — |

**Consensus peaks.** Peaks called separately per sample have different boundaries. Merge them into one set (for example, peaks found in at least two samples, resized to a fixed width around the summit) before counting, or the count matrix compares different regions across samples.

## 3. Advanced

### 3.1 Single-cell ATAC

scATAC data are extremely sparse: a cell may have a few thousand fragments over a hundred thousand peaks, and most entries are 0 or 1 (each region has two copies per cell, so even a fully open region yields at most a few fragments). Dimensionality reduction therefore uses **latent semantic indexing**:

$$
\text{TF-IDF}_{ij} = \frac{x_{ij}}{\sum_i x_{ij}} \times \log\!\left(1 + \frac{N_{\text{cells}}}{\sum_j x_{ij}}\right),
$$

where $x_{ij}$ is the count in region $i$ and cell $j$. The first factor normalises for depth per cell; the second up-weights regions open in few cells. A truncated SVD follows; the first component usually tracks depth and is dropped.

| Tool | Strength | Reference |
|---|---|---|
| ArchR | Memory-efficient arrow files, complete R workflow | [Granja et al. 2021](https://doi.org/10.1038/s41588-021-00790-6) |
| Signac | Seurat integration, multiome | [Stuart et al. 2021](https://doi.org/10.1038/s41592-021-01282-5) |
| SnapATAC2 | Fast spectral embedding, Python, millions of cells | [Zhang et al. 2024](https://doi.org/10.1038/s41592-023-02139-9) |

Per-cell QC uses the same ideas as bulk: fragments per cell (often > 1,000–3,000), TSS enrichment per cell (> 4–8 depending on protocol), and the nucleosome signal (ratio of mono-nucleosome to nucleosome-free fragments). Doublets can be found from regions with more than two overlapping fragments, which a diploid cell cannot produce (AMULET, [Thibodeau et al. 2021](https://doi.org/10.1186/s13059-021-02469-x)).

**Benchmarks.** [Luo et al. 2024](https://doi.org/10.1186/s13059-024-03356-x) found SnapATAC and SnapATAC2 best at separating complex cell-type structure; LSI-based pipelines showed a library-size bias; SnapATAC2 was fastest and ArchR used least memory. [De Rop et al. 2023](https://doi.org/10.1038/s41587-023-01881-x) compared eight scATAC protocols across 47 experiments on the same sample and showed that data quality differs more by protocol than by analysis method.

**From peaks to genes.** A *gene activity score* sums accessibility over a gene body and promoter as a proxy for expression, useful for annotating clusters. *Peak-to-gene links* correlate accessibility of distal peaks with expression of nearby genes across cells (needs multiome or integrated RNA).

### 3.2 Motifs and sequence models

> **Worked example: chromVAR deviation.** For one cell and one motif, count fragments in all peaks that contain the motif: observed 120. From the cell's total fragments and each peak's average accessibility across cells, the expected count is 100. The raw deviation is $(120 - 100)/100 = 0.20$. chromVAR ([Schep et al. 2017](https://doi.org/10.1038/nmeth.4401)) repeats this for background peak sets matched on GC content and accessibility, and reports a z-score: how unusual 0.20 is for this cell.

Sequence-to-function models predict accessibility or binding from DNA sequence alone, then score a variant by predicting both alleles: BPNet ([Avsec et al. 2021](https://doi.org/10.1038/s41588-021-00782-6)) at base resolution for transcription factor binding, and Enformer ([Avsec et al. 2021](https://doi.org/10.1038/s41592-021-01252-x)) over long windows for expression and chromatin.

### 3.3 Transcription-factor footprinting

A bound transcription factor (TF) physically shields its ~6–20 bp site from Tn5. In aggregate over thousands of sites for the same motif, the insertion profile shows a **footprint**: a dip at the motif flanked by higher signal, sitting inside an accessible peak. Footprinting turns one ATAC-seq experiment into a genome-wide map of *which factors are bound*, not just *where chromatin is open*.

The central problem is **Tn5 sequence bias**. Tn5 does not cut at random: it prefers certain short sequences around the insertion site, and DNase I has its own different preference. If a motif is GC-rich or contains a Tn5-disfavoured k-mer, the insertion profile has a dip at the motif even when no protein is bound, a false footprint. Bias must therefore be modelled and removed before any footprint is interpreted ([Martins et al. 2017](https://doi.org/10.1093/nar/gkx1053) describe a correction for enzymatic bias in DNase-seq and ATAC-seq). Further limits: footprints are weak for factors with short residence times, they need many aggregated sites and good depth (a single site in one sample carries almost no information), and a footprint says "protected", not which paralogue was bound.

| Tool | Approach | Reference |
|---|---|---|
| TOBIAS | `ATACorrect` estimates a Tn5 bias model from non-peak regions and corrects the signal; `ScoreBigwig` computes a footprint score per position; `BINDetect` compares bound and unbound sites between conditions | [Bentsen et al. 2020](https://doi.org/10.1038/s41467-020-18035-1) |
| HINT-ATAC | Hidden Markov model on multi-scale signals, using nucleosome-free fragments separately from nucleosome-bound fragments, with bias correction | [Li et al. 2019](https://doi.org/10.1186/s13059-019-1642-2) |
| ChromBPNet | Neural network with an explicit bias model; footprints are read from bias-free contribution scores (section 3.5) | [Pampari et al. 2024](https://doi.org/10.1101/2024.12.25.630221) *(preprint)* |

> **Worked example: a footprint score before and after bias correction.** Pool insertions over all 4,000 sites of one motif and average them per base pair. The motif core (10 bp) averages 30 insertions per bp and the flanks (10 bp on each side, 20 bp in total) average 60 insertions per bp. The raw footprint depth is
>
> $$
> 1 - \frac{30}{60} = 0.50 .
> $$
>
> The bias model, trained away from peaks and rescaled to the same total, predicts 40 insertions per bp in the core and 60 in the flanks: Tn5 is simply less keen to cut this motif's core, so a depth of $1 - 40/60 = 0.33$ is expected with no protein at all. Dividing observed by expected gives corrected core 30/40 = 0.75 and flank 60/60 = 1.00, so the corrected depth is
>
> $$
> 1 - \frac{0.75}{1.00} = 0.25 .
> $$
>
> Half of the apparent footprint was sequence bias. TOBIAS's own score is defined differently (it contrasts flanking and core signal after correction), so use this as the logic, not as its formula.

**Decision rule.** Use footprinting to compare TF activity *between* conditions (for example `BINDetect` differential binding), where shared biases cancel. Treat a single-sample "bound or unbound" call at an individual site as a hypothesis, to be backed by ChIP-seq, CUT&Tag or a matching motif-and-conservation signal.

### 3.4 Single-cell multiome: peak–gene links, doublets and gene activity

**Gene activity scores** give an RNA-like value for a gene from scATAC data alone. Signac's `GeneActivity` counts fragments over the gene body plus 2 kb upstream; ArchR's gene score instead weights nearby tiles with a distance decay, so that a promoter counts more than a distant tile. Both are noisy proxies, useful for naming clusters with known markers and for integrating scATAC with a scRNA-seq reference, but not for measuring expression.

**Peak–gene links** nominate enhancers. With multiome data (RNA and ATAC from the same nucleus), correlate each peak's accessibility with the expression of each gene within a window around its TSS (ArchR: 250 kb by default; Signac `LinkPeaks`: 500 kb), then test the correlation against background peaks matched on GC content, accessibility and length. Because single-cell counts are mostly zeros, both tools first **aggregate** similar cells into pseudo-bulk groups so that correlations are not dominated by dropouts. Cicero ([Pliner et al. 2018](https://doi.org/10.1016/j.molcel.2018.06.044)) instead links peaks to *each other* by co-accessibility, which needs no RNA.

> **Worked example: one peak–gene correlation.** Across eight aggregated groups, a peak's accessibility is (0.2, 0.5, 0.9, 1.4, 1.8, 2.2, 2.9, 3.1) and its candidate gene's expression is (0.1, 0.4, 0.8, 1.0, 1.9, 1.7, 2.6, 3.2), both in normalised units. The Pearson correlation is $r = 0.979$, with an unadjusted p-value of $2.2 \times 10^{-5}$. If this peak is one of 50,000 peak–gene pairs tested, the Bonferroni threshold is $0.05 / 50{,}000 = 1 \times 10^{-6}$, so this pair does **not** pass, however clean the plot looks. With real data you have hundreds of groups, and you compare against a matched background rather than a theoretical p-value.

Correlation is not causation. Two peaks next to each other co-vary with each other and with the gene, so the link may point to the wrong peak. Support strong candidates with an independent model (the activity-by-contact model, [Fulco et al. 2019](https://doi.org/10.1038/s41588-019-0538-0)), with Hi-C/HiChIP contacts, with caQTLs, or with CRISPRi in the relevant cell type.

**Doublets.** Two nuclei in one droplet create a false "cell" with the open regions of both. AMULET ([Thibodeau et al. 2021](https://doi.org/10.1186/s13059-021-02469-x)) counts genomic regions covered by more than two fragments, which a diploid cell cannot produce, and tests whether a cell has more such regions than expected; it finds doublets even between cells of the same type. ArchR and Signac-compatible tools instead simulate heterotypic doublets by merging random pairs of cells and flagging real cells that embed close to the synthetic ones; this misses same-type doublets. Check both on droplet data with high loading, and remove flagged cells *before* clustering, otherwise they form small "intermediate" clusters that look like new cell states.

### 3.5 Sequence-to-function models: contribution scores and bias separation

A sequence model returns a prediction (for example, ATAC counts in a 1 kb window). That is not yet an explanation. **Contribution scores** assign to each input base a number saying how much it moved the prediction, so that you can see motifs inside the sequence (Fig. 5.4).

{{< figure src="images/guide/g5_seq2func.png" caption="**Fig. 5.4 | Sequence-to-function models and how they are used.** **a**, A model reads one-hot DNA, learns local motifs with convolutions and long-range interactions with attention, and predicts tracks per cell type (accessibility, histone marks, RNA-seq, splicing, contacts). **b**, Variant effect: the model is run on the reference and on the alternative sequence, and the difference is scored in a window around the variant or at a gene. **c**, Contribution scores (in-silico mutagenesis, DeepLIFT/DeepSHAP) show which bases drive a prediction; high-scoring stretches usually spell transcription-factor motifs. Input lengths: Enformer about 196 kb, Borzoi about 524 kb, AlphaGenome 1 Mb. Schematic." >}}

- **In-silico mutagenesis (ISM).** Substitute each base for each of the three alternatives, re-run the model and record the change. For one position, if the model predicts 120 reads for the reference and 30 for an alternative allele, the effect is $\log_2(30/120) = -2.0$; if the alternative gives 150, it is $\log_2(150/120) = +0.32$. ISM is exact but costs 3 forward passes per base (3,000 for a 1 kb window) and sees only single changes, so it can miss redundancy between two motif copies.
- **DeepLIFT** ([Shrikumar et al. 2017](https://doi.org/10.48550/arXiv.1704.02685)) compares the network's activations for the input with those for a reference (often a shuffled sequence) and back-propagates the difference. It obeys a *summation-to-delta* rule: the contributions add up to the change in output. With reference output 0.2 and input output 1.4, the difference is 1.2, and contributions of 0.7, 0.4 and 0.1 across three bases sum to exactly 1.2. **DeepSHAP** ([Lundberg and Lee 2017](https://doi.org/10.48550/arXiv.1705.07874)) combines DeepLIFT with Shapley-value averaging over several references. Both need one backward pass, so they are fast enough for a whole genome.
- **TF-MoDISco** ([Shrikumar et al. 2018](https://doi.org/10.48550/arXiv.1811.00416)) clusters high-contribution stretches ("seqlets") across many regions into non-redundant motifs and counts how often each occurs, which is how motif grammars are discovered from the model rather than from a motif database.

**Separating Tn5 bias.** Because Tn5 has its own sequence preferences (section 3.3), a model trained naively on ATAC signal learns "Tn5 likes this k-mer" as well as "this TF opens chromatin". ChromBPNet ([Pampari et al. 2024](https://doi.org/10.1101/2024.12.25.630221), *preprint*) handles this with two networks. A small *bias model* is first trained on background regions that are not accessible but are matched for GC content, so that only enzyme preference can explain what it learns. A second *accessibility model* is then trained on peaks to explain only what the bias model leaves over; the two outputs are summed to match the observed profile and counts. After training, the accessibility model is used alone, giving bias-free base-resolution footprints and contribution scores. A variant is scored by predicting both alleles and comparing predicted counts and contribution at the position. Check that the bias model itself behaves (it should not discover TF motifs), and remember that these scores are predictions in the training cell type and population, not measurements: use AlphaGenome-type models ([Avsec et al. 2026](https://doi.org/10.1038/s41586-025-10014-0)) to prioritise variants, then test them (caQTL, allelic imbalance, MPRA).

### 3.6 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Poisson with local background $\lambda$ | Reads in a window are Poisson around a local rate; the control or neighbouring windows estimate it | Bulk peak calling | MACS3, Genrich | Variance exceeds the mean in real data; no explicit replicate model |
| Negative-binomial GLM | Counts have variance $\mu + \phi\mu^2$ per peak; dispersion $\phi$ is shrunk across peaks | Differential accessibility between conditions | DESeq2, edgeR, DiffBind | Needs a good consensus peak set; global changes defeat library-size normalisation |
| TF-IDF + truncated SVD (LSI) | Cell similarity is carried by which regions are open; rare regions are most informative | scATAC embedding, clustering | Signac, ArchR | First component tracks depth; sensitive to peak set and library size |
| Spectral embedding / latent-variable models (LDA topics, VAE) | Low-dimensional latent state generates the sparse binary matrix | scATAC embedding at scale, integration, batch correction | SnapATAC2, cisTopic, PeakVI | Harder to interpret; training choices matter |
| chromVAR deviation z-score | Motif-set accessibility vs a background of peaks matched on GC and mean accessibility | TF activity per cell | chromVAR, ArchR | Motif $\ne$ binding factor: paralogues share motifs; weak with very sparse cells |
| Bias-corrected footprint model | Tn5 bias is estimable from non-peak regions | TF occupancy between conditions | TOBIAS, HINT-ATAC | Needs depth; weak for short-residence factors |
| Correlation against matched background | Peak and gene co-vary across cell states if they are linked | Peak–gene linking | Signac, ArchR, Cicero | Confounded by neighbouring peaks and cell-type structure |
| CNN / transformer sequence models | Accessibility is a learnable function of local (CNN) or long-range (transformer) sequence | Variant-effect prediction, motif grammar | BPNet, ChromBPNet, Enformer, AlphaGenome | Trained in specific cell types; need external validation; bias must be modelled |

**Which to choose.** For bulk differential accessibility use the negative-binomial GLM on consensus peaks, and add spike-in or a different normalisation if you expect a global change. For single cells start with LSI or spectral embedding (they are fast and well understood); move to latent-variable models when you must integrate batches. Use chromVAR for per-cell TF activity and footprinting for per-condition occupancy; they answer different questions. Reach for deep sequence models when the question is about *sequence*: which base in an enhancer matters, or what a non-coding variant does. For negative-binomial intuition: at a mean of 100 reads and $\phi = 0.1$, the variance is $100 + 0.1 \times 100^2 = 1{,}100$ (standard deviation 33.2), against a Poisson standard deviation of 10, which is why Poisson tests on replicates give too many false positives.

## 4. Future directions (2024–2026)

- Joint scATAC + RNA atlases across tissues and ancestries.
- Large multimodal sequence models such as AlphaGenome ([Avsec et al. 2026](https://doi.org/10.1038/s41586-025-10014-0)) that predict accessibility, expression and splicing together; useful for prioritising non-coding variants, but they still need validation in your population and tissue.
- Single-molecule long-read accessibility (Fiber-seq), which reads accessibility, methylation and sequence on the same molecule and is haplotype-resolved; HPRC Release 2 includes such a map *(preprint)*.

### 4.1 Research directions

- Bias-aware sequence models (ChromBPNet-type) trained on many cell types, so that variant effects are read from bias-free signal rather than raw reads.
- Joint multiome atlases with calibrated peak–gene links, checked against perturbation data rather than correlation alone.
- Footprinting at single-cell or single-molecule resolution; Fiber-seq footprints avoid Tn5 bias because an adenine methyltransferase marks accessible DNA on long molecules, although that enzyme has its own sequence preference.
- Consistent comparison of protocols and pipelines; [Yan et al. 2020](https://doi.org/10.1186/s13059-020-1929-3) give a practical map of the bulk ATAC-seq analysis choices.

### 4.2 Applications

- **Tumour epigenomes.** [Corces et al. 2018](https://doi.org/10.1126/science.aav1898) profiled the accessibility landscape of primary human cancers (TCGA samples), linking regulatory regions to cancer-type-specific programmes and to non-coding risk variants. ATAC-seq works on frozen tissue and low input, which suits clinical biopsies.
- **Variant interpretation.** Accessible, footprinted and model-predicted disruption of a motif together provide evidence to rank a non-coding GWAS variant before functional testing.

## 5. Bridge to statistical genetics

{{< figure src="images/guide/g5_caqtl.png" caption="**Fig. 5.5 | From a non-coding variant to a trait.** A variant may change transcription-factor binding, then accessibility (caQTL), then expression (eQTL) and finally the trait (GWAS). Each link can be measured as a quantitative trait locus, but any one may be invisible in the available data; a caQTL active only in a rare cell type may never reach bulk expression. Colocalisation tests whether two of these signals share one causal variant. Schematic." >}}

**Chromatin accessibility QTLs (caQTLs)** often explain GWAS loci that eQTLs miss, because a variant can change accessibility in a cell type or state that bulk expression data do not capture. In peripheral blood cells, [Mu et al. 2025](https://doi.org/10.1016/j.xgen.2025.101061) found that adding caQTLs to eQTLs substantially increased the fraction of GWAS loci with a colocalising molecular trait. Allelic imbalance of reads at heterozygous sites in a peak gives caQTL evidence from even a few individuals, provided reference bias is controlled (see [pangenomes](../t2t-pangenome/#14-worked-example-reference-bias)).

Cell-type-specific peaks also define annotations for **stratified LD score regression** ([Finucane et al. 2015](https://doi.org/10.1038/ng.3404)), which tests whether a trait's heritability is enriched in a cell type's open chromatin.

## 6. Exercises

<details>
<summary>1. Centre signal 36, flank signal 6. What is the TSS enrichment, and is it acceptable by ENCODE's GRCh38 guidance?</summary>

36/6 = 6: acceptable (5–7) but below the ideal of 7.
</details>

<details>
<summary>2. Why is a fragment of 180 bp informative even though it does not lie in a peak?</summary>

It spans one nucleosome between two Tn5 cuts, so it reports nucleosome positions; ratios of such fragments to nucleosome-free ones are a QC metric and are used for nucleosome positioning.
</details>

<details>
<summary>3. A cell has 300 fragments and a TSS enrichment of 2. Keep it?</summary>

No: too few fragments and poor enrichment; it is likely a dead cell, debris or an empty droplet with ambient DNA.
</details>

<details>
<summary>4. A motif shows a clear dip in raw insertions: core 20 per bp, flanks 40 per bp. The Tn5 bias model predicts core 30, flanks 40. What is the bias-corrected footprint depth, and is the footprint real?</summary>

Raw depth $= 1 - 20/40 = 0.50$. Expected from bias alone $= 1 - 30/40 = 0.25$. Corrected depth $= 1 - (20/30)/(40/40) = 1 - 0.667 = 0.33$. Half of the raw dip is explained by bias, but a corrected depth of 0.33 remains, so protection is still plausible; confirm with a matched ChIP or CUT&Tag dataset.
</details>

<details>
<summary>5. In a multiome experiment, 40,000 peak–gene pairs are tested and one pair has p = 3 × 10⁻⁵. Does it pass a Bonferroni threshold at 0.05? What else would you check?</summary>

Threshold $= 0.05/40{,}000 = 1.25\times10^{-6}$; $3\times10^{-5}$ is larger, so it does not pass. Prefer a background-matched test and FDR control; then check for a neighbouring peak with a stronger link, cell-type structure driving the correlation, and external evidence (contacts, caQTL, CRISPRi).
</details>

<details>
<summary>6. Why can a deep model trained on raw ATAC-seq signal "discover" a Tn5 motif that is not a transcription factor, and how does ChromBPNet avoid it?</summary>

Tn5 inserts preferentially at certain k-mers, so raw signal contains an enzyme-preference component that a flexible network will learn. ChromBPNet first fits a small bias model on GC-matched, non-accessible background, then trains the accessibility model on the part of the signal that the bias model cannot explain; only the accessibility model is used afterwards.
</details>
