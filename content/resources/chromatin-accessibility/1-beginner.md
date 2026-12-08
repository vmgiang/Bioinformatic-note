---
title: "1. Beginner"
linkTitle: "Beginner"
weight: 1
math: true
---

## 1.1 What is measured

ATAC-seq ([Buenrostro et al. 2013](https://doi.org/10.1038/nmeth.2688)) uses the Tn5 transposase, loaded with sequencing adapters, to cut and tag DNA in one step ("tagmentation"). Tn5 inserts preferentially where DNA is not wrapped around nucleosomes, so read density marks open chromatin: promoters, enhancers and insulators. It needs 500–50,000 cells, far fewer than DNase-seq, and works on single nuclei.

Two details of the chemistry show up in the analysis:

- Tn5 inserts as a dimer that cuts the two strands 9 bp apart, leaving a 9-bp duplication. Shifting + strand reads by +4 bp and − strand reads by −5 bp puts both ends on the centre of the insertion.
- Fragments come in a ladder: below 100 bp (nucleosome-free), then near 200, 400 and 600 bp (one, two and three nucleosomes between two cuts). A library without the ladder is usually over-digested or degraded.

## 1.2 Files

BAM → (single cell) `fragments.tsv.gz`, one line per fragment with its cell barcode → peaks (BED or narrowPeak) → bigWig coverage tracks → a peak × sample (or peak × cell) count matrix.

## 1.3 Worked example: the two QC numbers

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

## 1.4 Public datasets for practice

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| ENCODE GM12878 ATAC-seq (Snyder lab) | [ENCSR095QNB](https://www.encodeproject.org/experiments/ENCSR095QNB/) | Human lymphoblastoid line, 2 biological replicates, paired-end 2 × 100 bp, GRCh38 reference files | 4 FASTQ files of 2.0–2.4 GB; filtered BAMs 2.5–2.8 GB | A full bulk workflow; comparing your peaks with ENCODE's IDR peaks (ENCFF945SYZ) |
| ENCODE GM12878 ATAC-seq (3 replicates) | [ENCSR637XSC](https://www.encodeproject.org/experiments/ENCSR637XSC/) | Same cell line, 3 biological replicates, paired-end | 24 FASTQ files of 1.5–2.0 GB each | Replicate concordance and IDR with three replicates; too large for a first run |
| ENCODE exclusion list v2 | [ENCFF356LFX](https://www.encodeproject.org/files/ENCFF356LFX/) (annotation [ENCSR636HFF](https://www.encodeproject.org/annotations/ENCSR636HFF/)) | 636 GRCh38 regions that give artefactual signal ([Amemiya et al. 2019](https://doi.org/10.1038/s41598-019-45839-z)) | 8 KB | Filtering any ATAC, ChIP or CUT&Tag peak set |
| 10x Genomics PBMC 5k scATAC (Next GEM) | [atac_pbmc_5k_nextgem](https://cf.10xgenomics.com/samples/cell-atac/2.0.0/atac_pbmc_5k_nextgem/atac_pbmc_5k_nextgem_fragments.tsv.gz) (10x sample ID) | Human PBMCs from one healthy donor, Cell Ranger ATAC 2.0.0, GRCh38-2020-A | `fragments.tsv.gz` 1.0 GB, peak-barcode matrix 63 MB | The single-cell workflow of section 3.1 |
| 10x Genomics PBMC 10k multiome (ATAC + gene expression) | [pbmc_granulocyte_sorted_10k](https://cf.10xgenomics.com/samples/cell-arc/2.0.0/pbmc_granulocyte_sorted_10k/pbmc_granulocyte_sorted_10k_atac_fragments.tsv.gz) (10x sample ID) | Same nucleus measured for RNA and ATAC, GRCh38 | ATAC fragments 2.4 GB, RNA matrix 192 MB | Peak–gene links and gene activity scores (section 3.4) |

Sizes are the `Content-Length` of the files as served in December 2026.
