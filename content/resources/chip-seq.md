---
title: "6. ChIP-seq, CUT&RUN and CUT&Tag"
linkTitle: "6. ChIP & CUT&Tag"
weight: 6
math: true
---

Mapping where a transcription factor binds or a histone modification sits.

{{< figure src="images/guide/g6_methods.jpg" caption="**Fig. 6.1 | Three methods for mapping protein binding and histone marks.** **a**, ChIP-seq: chromatin is crosslinked with formaldehyde, sonicated and immunoprecipitated with antibody-coated magnetic beads; crosslinks are reversed before sequencing. **b**, CUT&RUN: in permeabilised nuclei bound to beads, an antibody tethers protein A–MNase to the target, which cleaves and releases the bound fragments. **c**, CUT&Tag: an antibody tethers protein A–Tn5, which inserts sequencing adapters next to the target; tagged fragments are amplified by PCR. Created in BioRender." >}}

## 1. Beginner

### 1.1 Three ways to pull down chromatin

| Assay | Mechanism | Input | Background | Control |
|---|---|---|---|---|
| ChIP-seq | Crosslink, shear, immunoprecipitate with an antibody | 10⁶–10⁷ cells | Higher | Input DNA (sheared, not immunoprecipitated) |
| CUT&RUN ([Skene and Henikoff 2017](https://doi.org/10.7554/eLife.21856)) | Antibody in permeabilised nuclei tethers protein A–MNase, which cuts around the target | ~10⁵ cells | Low | IgG; carry-over *E. coli* DNA for scaling |
| CUT&Tag ([Kaya-Okur et al. 2019](https://doi.org/10.1038/s41467-019-09982-5)) | Antibody tethers protein A–Tn5, which inserts adapters at the target | down to single cells | Very low | IgG; spike-in |

Targets fall into two shapes, and the peak caller and its settings must match:

- **Narrow**: transcription factors, H3K4me3 at promoters, H3K27ac at active enhancers. Peaks of a few hundred bp.
- **Broad**: H3K27me3 (Polycomb repression), H3K36me3 (transcribed gene bodies), H3K9me3 (heterochromatin). Domains of tens of kilobases.

Everything rests on the antibody. A poor antibody gives a clean-looking but wrong profile. ENCODE requires antibody characterisation (immunoblot or mass spectrometry), and for histone marks, peptide-array specificity data are the standard check.

### 1.2 Worked example: the MACS Poisson test

MACS ([Zhang et al. 2008](https://doi.org/10.1186/gb-2008-9-9-r137)) asks whether a window has more reads than expected from local background. It takes the largest of several background estimates (genome-wide, and from the control in 1, 5 and 10 kb windows), which protects against local biases such as copy-number gains:

$$
\lambda_{\text{local}} = \max(\lambda_{BG},\ \lambda_{1k},\ \lambda_{5k},\ \lambda_{10k}).
$$

Suppose $\lambda_{\text{local}} = 2$ reads and the window has 10. Under a Poisson model,

$$
P(X \ge 10 \mid \lambda = 2) = \sum_{k=10}^{\infty} \frac{e^{-2} 2^k}{k!}.
$$

The first term is $e^{-2} \cdot 1024 / 3628800 = 3.82 \times 10^{-5}$; each next term is the previous one times $2/(k+1)$: $6.9 \times 10^{-6}$, $1.2 \times 10^{-6}$, … The sum is about $4.6 \times 10^{-5}$. MACS then corrects p-values across all windows (Benjamini–Hochberg) to give q-values.

### 1.3 Worked example: the library-complexity metrics

ENCODE's complexity metrics count genomic positions where reads start:

- **NRF** (non-redundant fraction) = distinct positions / total reads.
- **PBC1** = positions with exactly one read / positions with at least one read.
- **PBC2** = positions with exactly one read / positions with exactly two reads.

> With 20 million reads starting at 17 million distinct positions, of which 15.5 million have one read and 1.2 million have two: NRF = 17/20 = 0.85, PBC1 = 15.5/17 = 0.91, PBC2 = 15.5/1.2 = 12.9. NRF is slightly below the preferred 0.9, so the library is mildly over-amplified; PBC1 and PBC2 are fine.

## 2. Intermediate: the workflow

{{< figure src="images/guide/g6_workflow.png" caption="**Fig. 6.2 | ChIP-seq and CUT&Tag analysis workflow.** After alignment and filtering (Bowtie2; blacklisted regions removed), the shape of the target decides the peak-calling mode: narrow for transcription factors, H3K4me3 and H3K27ac (MACS3); broad for H3K27me3, H3K36me3 and H3K9me3 (MACS3 in broad mode, SICER). CUT&RUN and CUT&Tag use SEACR or MACS3 with spike-in scaling. Replicates decide reproducibility (IDR < 0.05 or consensus peaks), and differential binding uses count models (DiffBind, csaw). Quality control: NRF, PBC1, NSC, RSC and FRiP (ENCODE), fingerprint plots, and input or IgG controls for ChIP. Schematic." >}}

| Step | Tools | Notes |
|---|---|---|
| Align, filter | Bowtie2 or BWA; remove duplicates for ChIP; blacklist | CUT&Tag has many true duplicates at low input: be cautious with deduplication |
| Peak calling | MACS3 narrow mode; broad mode or SICER-type callers for broad marks; SEACR for CUT&RUN/CUT&Tag ([Meers et al. 2019](https://doi.org/10.1186/s13072-019-0287-4)) | SEACR works without an input control |
| Replicates | IDR ([Li et al. 2011](https://doi.org/10.1214/11-AOAS466)) | ENCODE uses IDR < 0.05 |
| Normalisation | Library size; spike-in (*Drosophila* chromatin for ChIP, carry-over *E. coli* DNA for CUT&Tag) | Spike-in when global levels may change |
| Annotation | ChIPseeker ([Yu et al. 2015](https://doi.org/10.1093/bioinformatics/btv145)) | Distance to TSS, genomic features |
| Motifs | HOMER ([Heinz et al. 2010](https://doi.org/10.1016/j.molcel.2010.05.004)), MEME-ChIP ([Machanick and Bailey 2011](https://doi.org/10.1093/bioinformatics/btr189)) | De novo and known motifs at peak summits |
| Pipelines | nf-core/chipseq, nf-core/cutandrun | — |

**ENCODE quality metrics** ([Landt et al. 2012](https://doi.org/10.1101/gr.136184.111)):

| Metric | Meaning | Good |
|---|---|---|
| NRF | Non-redundant fraction | > 0.9 |
| PBC1 | One-read positions / occupied positions | > 0.9 |
| NSC | Normalised strand cross-correlation (fragment peak / minimum) | > 1.05 |
| RSC | Relative strand cross-correlation (fragment peak vs read-length "phantom" peak) | > 0.8 |
| FRiP | Fraction of reads in peaks | ≥ 1% for TFs; higher for histone marks |

{{< figure src="images/guide/g6_qc.png" caption="**Fig. 6.3 | Strand cross-correlation and peak shape.** **a**, Correlation between plus- and minus-strand read coverage of a simulated transcription-factor ChIP as a function of strand shift. Plus-strand reads mark fragment starts and minus-strand reads mark fragment ends, so the correlation peaks at the fragment length (200 bp; dotted line); NSC and RSC measure the height of this peak relative to background. **b**,**c**, A narrow transcription-factor peak (**b**) and a broad H3K27me3 domain (**c**) need different peak-calling modes; coverage is scaled to its maximum. Data are simulated." >}}

In real data, a second "phantom" peak appears at the read length, caused by mappability; RSC compares the fragment peak with it. A failed ChIP shows a phantom peak but no fragment peak.

## 3. Advanced

### 3.1 How IDR works

Rank peaks in each replicate by signal. True peaks tend to rank high in both replicates; noise peaks rank randomly. IDR fits a two-component copula mixture (reproducible versus irreproducible) to the paired ranks and gives each peak the probability of belonging to the irreproducible component. Keeping peaks with IDR below 0.05 keeps the reproducible set without choosing an arbitrary p-value threshold per replicate. Call peaks permissively (for example p < 0.01, a few hundred thousand peaks) before IDR, so that the model sees the noise component.

### 3.2 Spike-in normalisation

When a treatment changes a mark genome-wide (for example, an EZH2 inhibitor removing H3K27me3), library-size or TMM normalisation hides the effect, because both assume most regions do not change. A fixed amount of foreign chromatin per cell solves this.

> **Worked example.** Control and treated libraries each have 10 million human reads. Equal amounts of *Drosophila* chromatin were added per cell; the control gives 0.2 million fly reads and the treated sample 0.4 million. Relative to the spike-in, the treated sample has half as much human (target) signal per cell. Scaling factors proportional to 1/spike-in reads are 1/0.2 = 5 and 1/0.4 = 2.5, so the treated track is scaled to half the control. Without the spike-in, both tracks would look equal.

### 3.3 Differential binding

[Eder and Grebien 2022](https://doi.org/10.1186/s13059-022-02686-y) benchmarked 33 tools and found that performance depends on peak shape (narrow versus broad) and on the regulation scenario (balanced changes versus global loss). DiffBind and csaw ([Lun and Smyth 2016](https://doi.org/10.1093/nar/gkv1191)) were among the most robust. Use a consensus peak set, count reads per peak in every sample, and test with DESeq2 or edgeR; for broad marks, window-based tests (csaw) avoid depending on peak boundaries.

## 4. Future directions (2024–2026)

- Single-cell and multi-target CUT&Tag, profiling several marks in the same cell.
- Long-read CUT&Tag and DiMeLo-seq, which mark binding by methylating nearby DNA and read it on long molecules, giving haplotype-resolved binding in repeats.
- Antibody-free profiling of chromatin state with Fiber-seq.

## 5. Bridge to statistical genetics

Allelic imbalance in ChIP or CUT&Tag reads at heterozygous sites gives **binding QTLs** directly, with each person serving as their own control. Reference bias matters here: filter with WASP-style remapping or use a graph reference before testing allelic imbalance (see [pangenomes](../t2t-pangenome/#14-worked-example-reference-bias)). H3K27ac peaks in the relevant cell type are among the most enriched annotations for GWAS heritability.

## 6. Exercises

<details>
<summary>1. λ<sub>local</sub> = 3 and a window has 12 reads. Is P(X ≥ 12) closer to 10⁻² or 10⁻⁴?</summary>

$P(X=12) = e^{-3}3^{12}/12! \approx 5.5\times10^{-5}$; adding the tail gives about $7\times10^{-5}$, so closer to $10^{-4}$.
</details>

<details>
<summary>2. A CUT&Tag run for H3K27me3 has FRiP 0.45 but you removed duplicates and lost 70% of reads. What might have gone wrong?</summary>

At low input, CUT&Tag produces many identical fragments from the same Tn5 insertion hot spots that are not PCR duplicates; aggressive deduplication discards real signal. Keep duplicates or deduplicate by UMI.
</details>

<details>
<summary>3. Why use IgG rather than input as the control for CUT&RUN?</summary>

CUT&RUN has no shearing or immunoprecipitation step from bulk chromatin, so input DNA does not model its background; IgG captures non-specific tethering of the nuclease.
</details>
