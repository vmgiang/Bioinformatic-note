---
title: "6. ChIP-seq, CUT&RUN and CUT&Tag"
linkTitle: "6. ChIP & CUT&Tag"
weight: 6
math: true
---

Mapping where a transcription factor binds or a histone modification sits.

## 1. Beginner

### 1.1 Three ways to pull down chromatin

| Assay | Mechanism | Input | Background |
|---|---|---|---|
| ChIP-seq | Crosslink, shear, immunoprecipitate with an antibody | Millions of cells | Higher; needs an input control |
| CUT&RUN ([Skene and Henikoff 2017](https://doi.org/10.7554/eLife.21856)) | Antibody in permeabilised nuclei tethers protein A–MNase, which cuts around the target | ~10⁵ cells | Low |
| CUT&Tag ([Kaya-Okur et al. 2019](https://doi.org/10.1038/s41467-019-09982-5)) | Antibody tethers protein A–Tn5, which inserts adapters at the target | Down to single cells | Very low |

Targets fall into two shapes: **narrow** (transcription factors, H3K4me3 at promoters; peaks of a few hundred bp) and **broad** (H3K27me3, H3K36me3, H3K9me3; domains of tens of kb). The peak caller and its settings must match the shape.

### 1.2 Worked example: the MACS Poisson test

MACS ([Zhang et al. 2008](https://doi.org/10.1186/gb-2008-9-9-r137)) asks whether a window has more reads than expected from local background. It takes the largest of several background estimates (genome-wide, and from the control in 1, 5 and 10 kb windows), which protects against local biases:

$$
\lambda_{\text{local}} = \max(\lambda_{BG},\ \lambda_{1k},\ \lambda_{5k},\ \lambda_{10k}).
$$

Suppose $\lambda_{\text{local}} = 2$ reads and the window has 10. Under a Poisson model,

$$
P(X \ge 10 \mid \lambda = 2) = \sum_{k=10}^{\infty} \frac{e^{-2} 2^k}{k!}.
$$

The first term is $e^{-2} \cdot 1024 / 3628800 = 3.82 \times 10^{-5}$; each next term is the previous times $2/(k+1)$: $6.9 \times 10^{-6}$, $1.2 \times 10^{-6}$, … The sum is about $4.6 \times 10^{-5}$. MACS then corrects p-values across all windows (Benjamini–Hochberg) to give q-values.

## 2. Intermediate: the workflow

| Step | Tools | Notes |
|---|---|---|
| Align, filter | Bowtie2/BWA; remove duplicates (ChIP), keep for CUT&Tag with care; blacklist | CUT&Tag has many true duplicates at low input |
| Peak calling | MACS3 narrow mode; broad mode or SICER-type callers for broad marks; SEACR for CUT&RUN/CUT&Tag ([Meers et al. 2019](https://doi.org/10.1186/s13072-019-0287-4)) | SEACR works without an input control |
| Replicates | IDR ([Li et al. 2011](https://doi.org/10.1214/11-AOAS466)) | ENCODE uses IDR < 0.05 |
| Normalisation | Library size; spike-in (*Drosophila* chromatin for ChIP, carry-over *E. coli* DNA for CUT&Tag) | Spike-in when global levels may change |
| Pipelines | nf-core/chipseq, nf-core/cutandrun | — |

**ENCODE quality metrics** ([Landt et al. 2012](https://doi.org/10.1101/gr.136184.111)):

| Metric | Meaning | Good |
|---|---|---|
| NRF | Non-redundant fraction (unique reads / total) | > 0.9 |
| PBC1 | Positions with exactly one read / positions with at least one | > 0.9 |
| NSC | Normalised strand cross-correlation | > 1.05 |
| RSC | Relative strand cross-correlation | > 0.8 |
| FRiP | Fraction of reads in peaks | ≥ 1% for TFs; higher for histone marks |

## 3. Advanced

### 3.1 How IDR works

Rank peaks in each replicate by signal. True peaks tend to rank high in both replicates; noise peaks rank randomly. IDR fits a two-component copula mixture (reproducible versus irreproducible) to the paired ranks and gives each peak the probability that it belongs to the irreproducible component. Keeping peaks with IDR below 0.05 keeps the reproducible set without choosing an arbitrary p-value threshold per replicate.

### 3.2 Differential binding

[Eder and Grebien 2022](https://doi.org/10.1186/s13059-022-02686-y) benchmarked 33 tools and found that performance depends on peak shape (narrow versus broad) and on the regulation scenario (balanced changes versus global loss). DiffBind and csaw ([Lun and Smyth 2016](https://doi.org/10.1093/nar/gkv1191)) were among the most robust. When a treatment changes a mark genome-wide (for example, an EZH2 inhibitor removing H3K27me3), library-size or TMM normalisation hides the effect; spike-in normalisation is required.

## 4. Future directions (2024–2026)

- Single-cell and multi-target CUT&Tag, profiling several marks in the same cell.
- Long-read CUT&Tag and DiMeLo-seq, which mark binding by methylating DNA and read it on long molecules, giving haplotype-resolved binding.
- Antibody-free profiling of chromatin state with Fiber-seq.

## 5. Bridge to statistical genetics

Allelic imbalance in ChIP or CUT&Tag reads at heterozygous sites gives **binding QTLs** directly, with each person serving as their own control. Reference bias (see [pangenomes](../t2t-pangenome/#13-worked-example-reference-bias)) matters here: filter with WASP-style remapping or use a graph reference before testing allelic imbalance.
