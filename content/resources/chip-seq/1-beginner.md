---
title: "1. Beginner"
linkTitle: "Beginner"
weight: 1
math: true
---

## 1.1 Three ways to pull down chromatin

| Assay | Mechanism | Input | Background | Control |
|---|---|---|---|---|
| ChIP-seq | Crosslink, shear, immunoprecipitate with an antibody | 10⁶–10⁷ cells | Higher | Input DNA (sheared, not immunoprecipitated) |
| CUT&RUN ([Skene and Henikoff 2017](https://doi.org/10.7554/eLife.21856)) | Antibody in permeabilised nuclei tethers protein A–MNase, which cuts around the target | ~10⁵ cells | Low | IgG; carry-over *E. coli* DNA for scaling |
| CUT&Tag ([Kaya-Okur et al. 2019](https://doi.org/10.1038/s41467-019-09982-5)) | Antibody tethers protein A–Tn5, which inserts adapters at the target | down to single cells | Very low | IgG; spike-in |

Targets fall into two shapes, and the peak caller and its settings must match:

- **Narrow**: transcription factors, H3K4me3 at promoters, H3K27ac at active enhancers. Peaks of a few hundred bp.
- **Broad**: H3K27me3 (Polycomb repression), H3K36me3 (transcribed gene bodies), H3K9me3 (heterochromatin). Domains of tens of kilobases.

Everything rests on the antibody. A poor antibody gives a clean-looking but wrong profile. ENCODE requires antibody characterisation (immunoblot or mass spectrometry), and for histone marks, peptide-array specificity data are the standard check.

## 1.2 Worked example: the MACS Poisson test

MACS ([Zhang et al. 2008](https://doi.org/10.1186/gb-2008-9-9-r137)) asks whether a window has more reads than expected from local background. It takes the largest of several background estimates (genome-wide, and from the control in 1, 5 and 10 kb windows), which protects against local biases such as copy-number gains:

$$
\lambda_{\text{local}} = \max(\lambda_{BG},\ \lambda_{1k},\ \lambda_{5k},\ \lambda_{10k}).
$$

Suppose $\lambda_{\text{local}} = 2$ reads and the window has 10. Under a Poisson model,

$$
P(X \ge 10 \mid \lambda = 2) = \sum_{k=10}^{\infty} \frac{e^{-2} 2^k}{k!}.
$$

The first term is $e^{-2} \cdot 1024 / 3628800 = 3.82 \times 10^{-5}$; each next term is the previous one times $2/(k+1)$: $6.9 \times 10^{-6}$, $1.2 \times 10^{-6}$, … The sum is about $4.6 \times 10^{-5}$. MACS then corrects p-values across all windows (Benjamini–Hochberg) to give q-values.

## 1.3 Worked example: the library-complexity metrics

ENCODE's complexity metrics count genomic positions where reads start:

- **NRF** (non-redundant fraction) = distinct positions / total reads.
- **PBC1** = positions with exactly one read / positions with at least one read.
- **PBC2** = positions with exactly one read / positions with exactly two reads.

> With 20 million reads starting at 17 million distinct positions, of which 15.5 million have one read and 1.2 million have two: NRF = 17/20 = 0.85, PBC1 = 15.5/17 = 0.91, PBC2 = 15.5/1.2 = 12.9. NRF is slightly below the preferred 0.9, so the library is mildly over-amplified; PBC1 and PBC2 are fine.

## 1.4 Public datasets for practice

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| ENCODE CTCF ChIP-seq, GM12878 (Snyder lab) | [ENCSR000DZN](https://www.encodeproject.org/experiments/ENCSR000DZN/); control [ENCSR000EYX](https://www.encodeproject.org/experiments/ENCSR000EYX/) | Transcription-factor ChIP, 2 biological replicates, single-end 36 bp; ENCODE reference IDR peaks ENCFF960ZGP (GRCh38) | FASTQ 975 MB (ENCFF000VUW, rep 1), 499 MB (ENCFF000VUU, rep 2); control 345 MB (ENCFF000VWV) | Narrow peaks, IDR, motif enrichment |
| ENCODE H3K4me3 ChIP-seq, GM12878 | [ENCSR000DRY](https://www.encodeproject.org/experiments/ENCSR000DRY/); control [ENCSR000DRV](https://www.encodeproject.org/experiments/ENCSR000DRV/) | Narrow histone mark at active promoters, 2 replicates, single-end 36 bp | FASTQ 1.0 GB (ENCFF001EYF) and 0.9 GB (ENCFF001EYE); control 707 MB (ENCFF001HID) | Narrow-mark calling, TSS profiles |
| ENCODE H3K27me3 ChIP-seq, GM12878 | [ENCSR000DRX](https://www.encodeproject.org/experiments/ENCSR000DRX/); same control ENCSR000DRV | Broad Polycomb mark, 2 replicates, single-end 36 bp | FASTQ 597 MB (ENCFF001EXM) and 792 MB (ENCFF001EXO) | Broad-domain calling (MACS3 `--broad`, SICER-type callers) |
| CUT&Tag, K562 and H1 cells ([Kaya-Okur et al. 2019](https://doi.org/10.1038/s41467-019-09982-5)) | [GSE124557](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE124557) (BioProject PRJNA512492) | Paired-end CUT&Tag for histone marks, Pol II and TFs; K562 H3K27me3 is GSM3536515 (SRR8383510, SRR8383511), K562 IgG is GSM3560264 (SRR8435051, SRR8435052) | The runs used below are 50–180 MB each | SEACR, fragment-size analysis, low-input QC |
| ENCODE exclusion list v2 | [ENCFF356LFX](https://www.encodeproject.org/files/ENCFF356LFX/) | 636 GRCh38 regions to remove from any peak set ([Amemiya et al. 2019](https://doi.org/10.1038/s41598-019-45839-z)) | 8 KB | Blacklist filtering |

Sizes are the file sizes reported by the ENCODE portal and the European Nucleotide Archive in December 2026.
