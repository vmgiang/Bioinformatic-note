---
title: "5. Chromatin accessibility: ATAC-seq and scATAC-seq"
linkTitle: "5. Chromatin accessibility"
weight: 5
math: true
---

Where the genome is open, and therefore where transcription factors can bind.

{{< figure src="images/guide/g5_atac.jpg" caption="**Fig. 5.1 | Principle of ATAC-seq.** Tn5 transposase loaded with sequencing adapters inserts preferentially into nucleosome-free DNA at transcription-factor-bound promoters and enhancers. The tagged fragments are sequenced and mapped back to the genome, where they pile up as peaks over open regions. Created in BioRender." >}}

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

## 4. Future directions (2024–2026)

- Joint scATAC + RNA atlases across tissues and ancestries.
- Large multimodal sequence models such as AlphaGenome ([Avsec et al. 2026](https://doi.org/10.1038/s41586-025-10014-0)) that predict accessibility, expression and splicing together; useful for prioritising non-coding variants, but they still need validation in your population and tissue.
- Single-molecule long-read accessibility (Fiber-seq), which reads accessibility, methylation and sequence on the same molecule and is haplotype-resolved; HPRC Release 2 includes such a map *(preprint)*.

## 5. Bridge to statistical genetics

{{< figure src="images/guide/g5_caqtl.png" caption="**Fig. 5.4 | From a non-coding variant to a trait.** A variant may change transcription-factor binding, then accessibility (caQTL), then expression (eQTL) and finally the trait (GWAS). Each link can be measured as a quantitative trait locus, but any one may be invisible in the available data; a caQTL active only in a rare cell type may never reach bulk expression. Colocalisation tests whether two of these signals share one causal variant. Schematic." >}}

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
