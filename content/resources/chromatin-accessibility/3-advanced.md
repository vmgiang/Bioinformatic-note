---
title: "3. Advanced"
linkTitle: "Advanced"
weight: 3
math: true
---

## 3.1 Single-cell ATAC

scATAC data are extremely sparse: a cell may have a few thousand fragments over a hundred thousand peaks, and most entries are 0 or 1 (each region has two copies per cell, so even a fully open region yields at most a few fragments). Dimensionality reduction therefore uses **latent semantic indexing**:

$$
\text{TF-IDF}_{ij} = \frac{x_{ij}}{\sum_i x_{ij}} \times \log\!\left(1 + \frac{N_{\text{cells}}}{\sum_j x_{ij}}\right),
$$

where $x_{ij}$ is the count in region $i$ and cell $j$. The first factor normalises for depth per cell; the second up-weights regions open in few cells. A truncated SVD follows; the first component usually tracks depth and is dropped.

The same weighting in a few lines of Python, for a cells × regions count matrix. It was run on a random sparse matrix to check that it executes and returns a cells × components array; it has not been run on real data.

```python
import numpy as np
import scipy.sparse as sp
from sklearn.utils.extmath import randomized_svd

def tfidf_lsi(X, n_components=30, seed=0):
    """X: cells x regions sparse counts. Returns the embedding without component 1 (depth)."""
    X = sp.csr_matrix(X, dtype=np.float64)
    n_cells = X.shape[0]
    tf = sp.diags(1.0 / np.asarray(X.sum(axis=1)).ravel()) @ X           # divide by the cell's total
    idf = np.log1p(n_cells / np.asarray(X.sum(axis=0)).ravel())          # rare regions weigh more
    U, S, _ = randomized_svd(tf @ sp.diags(idf), n_components + 1, random_state=seed)
    return (U * S)[:, 1:]
```

Empty regions (column sum 0) must be removed first, or the IDF divides by zero.

| Tool | Strength | Reference |
|---|---|---|
| ArchR | Memory-efficient arrow files, complete R workflow | [Granja et al. 2021](https://doi.org/10.1038/s41588-021-00790-6) |
| Signac | Seurat integration, multiome | [Stuart et al. 2021](https://doi.org/10.1038/s41592-021-01282-5) |
| SnapATAC2 | Fast spectral embedding, Python, millions of cells | [Zhang et al. 2024](https://doi.org/10.1038/s41592-023-02139-9) |

Per-cell QC uses the same ideas as bulk: fragments per cell (often > 1,000–3,000), TSS enrichment per cell (> 4–8 depending on protocol), and the nucleosome signal (ratio of mono-nucleosome to nucleosome-free fragments). Doublets can be found from regions with more than two overlapping fragments, which a diploid cell cannot produce (AMULET, [Thibodeau et al. 2021](https://doi.org/10.1186/s13059-021-02469-x)).

**Benchmarks.** [Luo et al. 2024](https://doi.org/10.1186/s13059-024-03356-x) found SnapATAC and SnapATAC2 best at separating complex cell-type structure; LSI-based pipelines showed a library-size bias; SnapATAC2 was fastest and ArchR used least memory. [De Rop et al. 2023](https://doi.org/10.1038/s41587-023-01881-x) compared eight scATAC protocols across 47 experiments on the same sample and showed that data quality differs more by protocol than by analysis method.

**From peaks to genes.** A *gene activity score* sums accessibility over a gene body and promoter as a proxy for expression, useful for annotating clusters. *Peak-to-gene links* correlate accessibility of distal peaks with expression of nearby genes across cells (needs multiome or integrated RNA).

**Worked pipeline: SnapATAC2 on the 10x PBMC 5k fragments.** The real library API (SnapATAC2 2.10; the function was called `import_data` in some earlier releases), on the `atac_pbmc_5k_nextgem` fragment file from section 1.4 (1.0 GB, GRCh38). Expect roughly 15–30 minutes on 8 cores with 16–32 GB RAM; not executed here.

```python
# not executed here
import snapatac2 as snap

url = "https://cf.10xgenomics.com/samples/cell-atac/2.0.0/atac_pbmc_5k_nextgem/atac_pbmc_5k_nextgem_fragments.tsv.gz"
# curl -O <url>  (1.0 GB) first, then:
data = snap.pp.import_fragments("atac_pbmc_5k_nextgem_fragments.tsv.gz", chrom_sizes=snap.genome.hg38,
                                file="pbmc5k.h5ad", sorted_by_barcode=False, min_num_fragments=500)
snap.metrics.tsse(data, snap.genome.hg38)                  # per-cell TSS enrichment
snap.pp.filter_cells(data, min_counts=5000, min_tsse=10, max_counts=100000)
snap.pp.add_tile_matrix(data, bin_size=5000)               # cells x 5-kb bins
snap.pp.select_features(data, n_features=250000)
snap.pp.scrublet(data); snap.pp.filter_doublets(data)
snap.tl.spectral(data)                                     # spectral embedding (replaces LSI)
snap.pp.knn(data); snap.tl.leiden(data); snap.tl.umap(data)
snap.pl.umap(data, color="leiden")                      # interactive Plotly figure
```

Check: after filtering you should be left with a few thousand cells (the library holds about 5,000), the TSS-enrichment-versus-fragments plot (`snap.pl.tsse`) should show a cluster of cells with enrichment above 10 and several thousand fragments, and the UMAP should separate lymphoid (T, B, NK) from myeloid (monocyte) clusters. The thresholds are starting points; read them off the plot rather than copying them.

## 3.2 Motifs and sequence models

> **Worked example: chromVAR deviation.** For one cell and one motif, count fragments in all peaks that contain the motif: observed 120. From the cell's total fragments and each peak's average accessibility across cells, the expected count is 100. The raw deviation is $(120 - 100)/100 = 0.20$. chromVAR ([Schep et al. 2017](https://doi.org/10.1038/nmeth.4401)) repeats this for background peak sets matched on GC content and accessibility, and reports a z-score: how unusual 0.20 is for this cell.

Sequence-to-function models predict accessibility or binding from DNA sequence alone, then score a variant by predicting both alleles: BPNet ([Avsec et al. 2021](https://doi.org/10.1038/s41588-021-00782-6)) at base resolution for transcription factor binding, and Enformer ([Avsec et al. 2021](https://doi.org/10.1038/s41592-021-01252-x)) over long windows for expression and chromatin.

## 3.3 Transcription-factor footprinting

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

**TOBIAS in three commands.** Run `ATACorrect` on the filtered BAM *before* any Tn5 shifting (it applies the shift itself), score the corrected signal, then compare two conditions. Not executed here; TOBIAS 0.16 assumed, `GRCh38.primary_assembly.genome.fa` from the GENCODE release used above, and motifs from JASPAR 2024 (`JASPAR2024_CORE_vertebrates_non-redundant_pfms_jaspar.txt`, 284 KB).

```bash
# not executed here
for s in A B; do   # one BAM per condition, e.g. ENCODE replicate 1 and 2 of ENCSR095QNB
  TOBIAS ATACorrect --bam $s.noM.bam --genome GRCh38.primary_assembly.genome.fa \
        --peaks merged_peaks.bed --blacklist hg38-blacklist.v2.bed --outdir tobias --prefix $s --cores 8
  TOBIAS ScoreBigwig --signal tobias/${s}_corrected.bw --regions merged_peaks.bed \
        --output tobias/${s}_footprints.bw --cores 8
done
TOBIAS BINDetect --motifs JASPAR2024_CORE_vertebrates_non-redundant_pfms_jaspar.txt \
      --signal tobias/A_footprints.bw tobias/B_footprints.bw --genome GRCh38.primary_assembly.genome.fa \
      --peaks merged_peaks.bed --cond_names A B --outdir tobias/bindetect --cores 8
```

`BINDetect` writes one folder per motif and a `bindetect_results.txt` table with the bound-site counts and the differential-binding score per motif. Replicates of one cell line should give scores near zero; a footprint dip that disappears in the uncorrected-versus-corrected comparison (`_uncorrected.bw` against `_corrected.bw`) was sequence bias, as in the worked example above.

## 3.4 Single-cell multiome: peak–gene links, doublets and gene activity

**Gene activity scores** give an RNA-like value for a gene from scATAC data alone. Signac's `GeneActivity` counts fragments over the gene body plus 2 kb upstream; ArchR's gene score instead weights nearby tiles with a distance decay, so that a promoter counts more than a distant tile. Both are noisy proxies, useful for naming clusters with known markers and for integrating scATAC with a scRNA-seq reference, but not for measuring expression.

**Peak–gene links** nominate enhancers. With multiome data (RNA and ATAC from the same nucleus), correlate each peak's accessibility with the expression of each gene within a window around its TSS (ArchR: 250 kb by default; Signac `LinkPeaks`: 500 kb), then test the correlation against background peaks matched on GC content, accessibility and length. Because single-cell counts are mostly zeros, both tools first **aggregate** similar cells into pseudo-bulk groups so that correlations are not dominated by dropouts. Cicero ([Pliner et al. 2018](https://doi.org/10.1016/j.molcel.2018.06.044)) instead links peaks to *each other* by co-accessibility, which needs no RNA.

> **Worked example: one peak–gene correlation.** Across eight aggregated groups, a peak's accessibility is (0.2, 0.5, 0.9, 1.4, 1.8, 2.2, 2.9, 3.1) and its candidate gene's expression is (0.1, 0.4, 0.8, 1.0, 1.9, 1.7, 2.6, 3.2), both in normalised units. The Pearson correlation is $r = 0.979$, with an unadjusted p-value of $2.2 \times 10^{-5}$. If this peak is one of 50,000 peak–gene pairs tested, the Bonferroni threshold is $0.05 / 50{,}000 = 1 \times 10^{-6}$, so this pair does **not** pass, however clean the plot looks. With real data you have hundreds of groups, and you compare against a matched background rather than a theoretical p-value.

Correlation is not causation. Two peaks next to each other co-vary with each other and with the gene, so the link may point to the wrong peak. Support strong candidates with an independent model (the activity-by-contact model, [Fulco et al. 2019](https://doi.org/10.1038/s41588-019-0538-0)), with Hi-C/HiChIP contacts, with caQTLs, or with CRISPRi in the relevant cell type.

**Doublets.** Two nuclei in one droplet create a false "cell" with the open regions of both. AMULET ([Thibodeau et al. 2021](https://doi.org/10.1186/s13059-021-02469-x)) counts genomic regions covered by more than two fragments, which a diploid cell cannot produce, and tests whether a cell has more such regions than expected; it finds doublets even between cells of the same type. ArchR and Signac-compatible tools instead simulate heterotypic doublets by merging random pairs of cells and flagging real cells that embed close to the synthetic ones; this misses same-type doublets. Check both on droplet data with high loading, and remove flagged cells *before* clustering, otherwise they form small "intermediate" clusters that look like new cell states.

## 3.5 Sequence-to-function models: contribution scores and bias separation

A sequence model returns a prediction (for example, ATAC counts in a 1 kb window). That is not yet an explanation. **Contribution scores** assign to each input base a number saying how much it moved the prediction, so that you can see motifs inside the sequence (Fig. 5.4).

{{< figure src="images/guide/g5_seq2func.png" caption="**Fig. 5.4 | Sequence-to-function models and how they are used.** **a**, A model reads one-hot DNA, learns local motifs with convolutions and long-range interactions with attention, and predicts tracks per cell type (accessibility, histone marks, RNA-seq, splicing, contacts). **b**, Variant effect: the model is run on the reference and on the alternative sequence, and the difference is scored in a window around the variant or at a gene. **c**, Contribution scores (in-silico mutagenesis, DeepLIFT/DeepSHAP) show which bases drive a prediction; high-scoring stretches usually spell transcription-factor motifs. Input lengths: Enformer about 196 kb, Borzoi about 524 kb, AlphaGenome 1 Mb. Schematic." >}}

- **In-silico mutagenesis (ISM).** Substitute each base for each of the three alternatives, re-run the model and record the change. For one position, if the model predicts 120 reads for the reference and 30 for an alternative allele, the effect is $\log_2(30/120) = -2.0$; if the alternative gives 150, it is $\log_2(150/120) = +0.32$. ISM is exact but costs 3 forward passes per base (3,000 for a 1 kb window) and sees only single changes, so it can miss redundancy between two motif copies.
- **DeepLIFT** ([Shrikumar et al. 2017](https://doi.org/10.48550/arXiv.1704.02685)) compares the network's activations for the input with those for a reference (often a shuffled sequence) and back-propagates the difference. It obeys a *summation-to-delta* rule: the contributions add up to the change in output. With reference output 0.2 and input output 1.4, the difference is 1.2, and contributions of 0.7, 0.4 and 0.1 across three bases sum to exactly 1.2. **DeepSHAP** ([Lundberg and Lee 2017](https://doi.org/10.48550/arXiv.1705.07874)) combines DeepLIFT with Shapley-value averaging over several references. Both need one backward pass, so they are fast enough for a whole genome.
- **TF-MoDISco** ([Shrikumar et al. 2018](https://doi.org/10.48550/arXiv.1811.00416)) clusters high-contribution stretches ("seqlets") across many regions into non-redundant motifs and counts how often each occurs, which is how motif grammars are discovered from the model rather than from a motif database.

**Separating Tn5 bias.** Because Tn5 has its own sequence preferences (section 3.3), a model trained naively on ATAC signal learns "Tn5 likes this k-mer" as well as "this TF opens chromatin". ChromBPNet ([Pampari et al. 2024](https://doi.org/10.1101/2024.12.25.630221), *preprint*) handles this with two networks. A small *bias model* is first trained on background regions that are not accessible but are matched for GC content, so that only enzyme preference can explain what it learns. A second *accessibility model* is then trained on peaks to explain only what the bias model leaves over; the two outputs are summed to match the observed profile and counts. After training, the accessibility model is used alone, giving bias-free base-resolution footprints and contribution scores. A variant is scored by predicting both alleles and comparing predicted counts and contribution at the position. Check that the bias model itself behaves (it should not discover TF motifs), and remember that these scores are predictions in the training cell type and population, not measurements: use AlphaGenome-type models ([Avsec et al. 2026](https://doi.org/10.1038/s41586-025-10014-0)) to prioritise variants, then test them (caQTL, allelic imbalance, MPRA).

## 3.6 Analysis models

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
