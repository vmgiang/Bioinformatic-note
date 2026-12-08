---
title: "6. ChIP-seq, CUT&RUN and CUT&Tag"
linkTitle: "6. ChIP & CUT&Tag"
weight: 6
math: true
---

Mapping where a transcription factor binds or a histone modification sits.

{{< figure src="images/guide/g6_methods.jpg" caption="**Fig. 6.1 | Three methods for mapping protein binding and histone marks.** **a**, ChIP-seq: chromatin is crosslinked with formaldehyde, sonicated and immunoprecipitated with antibody-coated magnetic beads; crosslinks are reversed before sequencing. **b**, CUT&RUN: in permeabilised nuclei bound to beads, an antibody tethers protein A–MNase to the target, which cleaves and releases the bound fragments. **c**, CUT&Tag: an antibody tethers protein A–Tn5, which inserts sequencing adapters next to the target; tagged fragments are amplified by PCR." >}}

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

### 3.4 ENCODE4 standards and the blacklist

ENCODE4 sets per-target standards that are worth using as default cut-offs even outside ENCODE (see its [ChIP-seq standards pages](https://www.encodeproject.org/chip-seq/histone/)):

| Item | Standard (ENCODE4) |
|---|---|
| Replicates | Two biological replicates per experiment |
| Control | One input control per experiment, matched in run type and read length |
| Library complexity | NRF > 0.9, PBC1 > 0.9, PBC2 > 10 (preferred) |
| Depth, narrow histone marks | About 20 million usable fragments per replicate |
| Depth, broad histone marks | About 45 million usable fragments per replicate (H3K9me3 is an exception, counted as total mapped reads, because most of it lies in repeats) |
| Depth, transcription factors | About 20 million usable fragments per replicate; 10–20 million is flagged as low depth |
| TF replicate concordance | IDR-based rescue and self-consistency ratios both below 2 |

"Usable fragments" are those left after filtering for mapping quality, mitochondrial reads and duplicates. A run that fails depth by a little but passes complexity can still be informative; a run that passes depth but fails complexity (low NRF) contains many copies of few fragments and does not.

**Blacklist v2.** The ENCODE blacklist ([Amemiya et al. 2019](https://doi.org/10.1038/s41598-019-45839-z)) lists regions that attract high signal in nearly every assay regardless of antibody, mostly satellite repeats, centromeres, telomeres and other high-copy or poorly assembled sequence. Remove these from reads or peaks before computing FRiP or comparing replicates; otherwise a handful of artefact peaks dominate the top of every ranked list. Use the list that matches your genome build, and add your own mask for sample-specific copy-number gains in cancer lines, because the standard list does not know about them.

### 3.5 CUT&RUN and CUT&Tag: what is different

1. **Low background changes the statistics.** Reads are concentrated at the target and the rest of the genome is almost empty. MACS-style local-background estimates then approach zero, so tiny read clusters become "significant". **SEACR** ([Meers et al. 2019](https://doi.org/10.1186/s13072-019-0287-4)) therefore takes contiguous blocks of signal, ranks them by area under the curve, and sets the threshold either from an IgG track or from a user-chosen top fraction of blocks; *stringent* mode applies the more conservative cut-off and *relaxed* mode the less conservative one. A common choice is stringent for transcription factors and relaxed for histone marks, where you accept more false positives to keep weak domains.
2. **Fragment size carries information.** In CUT&RUN, factors bound to DNA release short fragments (roughly 120 bp or less) while nucleosome-bound marks release nucleosome-sized ones, so size selection can sharpen a TF profile.
3. **Duplicates are not PCR duplicates.** The same cut sites are reused at low input; keep duplicates or use UMIs (see exercise 2).
4. **IgG is the control.** It reports non-specific tethering of the nuclease or Tn5, and sets the SEACR threshold.
5. **Carry-over *E. coli* DNA as spike-in.** The recombinant protein A–MNase or protein A/G–Tn5 is produced in *E. coli* and drags in a small, roughly constant amount of bacterial DNA per reaction, which is tagged along with the sample ([Meers et al. 2019](https://doi.org/10.7554/eLife.46314), and see [Kaya-Okur et al. 2019](https://doi.org/10.1038/s41467-019-09982-5)). Because the amount depends on enzyme and cell number, not on the antibody target, the *E. coli* read count can serve as an internal reference, provided that cell numbers, enzyme amounts and incubation are matched across samples. If you do not match them, add a defined amount of a foreign genome instead (the logic of [Orlando et al. 2014](https://doi.org/10.1016/j.celrep.2014.10.018)).

> **Worked example: spike-in scaling factor.** Following the usual convention, scaling factor $= C / N_{\text{spike}}$, with an arbitrary constant $C = 10{,}000$ chosen only to give convenient numbers. The control has 10,000,000 human reads and 20,000 *E. coli* reads; the treated sample has 12,000,000 human reads and 60,000 *E. coli* reads.
>
> - Control: $10{,}000 / 20{,}000 = 0.5$. Scaled human reads $= 10{,}000{,}000 \times 0.5 = 5{,}000{,}000$.
> - Treated: $10{,}000 / 60{,}000 = 0.1667$. Scaled human reads $= 12{,}000{,}000 \times 0.1667 = 2{,}000{,}000$.
> - Ratio treated/control $= 2.0/5.0 = 0.40$.
>
> The treated sample has more reads in total but, relative to the reference, only 40% of the control's target signal. Library-size normalisation would call them 1.2:1. Check that the spike-in itself behaves: if replicates of the same condition differ in spike-in fraction by more than about 2-fold, the reference is unreliable and the scaled result should not be trusted.

### 3.6 Broad marks and domain calling

Broad marks (H3K27me3, H3K36me3, H3K9me3) are better described as **domains** than peaks: signal is low but extended, and narrow-peak callers fragment a domain into pieces or miss it altogether.

- **SICER** ([Zang et al. 2009](https://doi.org/10.1093/bioinformatics/btp340)) divides the genome into windows (200 bp by default), keeps windows whose counts are significant, merges them across a gap of a few windows, and scores each merged island against the control. **epic2** ([Stovner and Sætrom 2020](https://doi.org/10.1093/bioinformatics/btz232)) is a fast reimplementation of the SICER algorithm with a corrected statistical test; use it where SICER was previously used.
- **MACS3 `--broad`** links nearby narrow peaks into broad regions; it is the simplest choice and works well in nf-core pipelines.
- **ChromHMM** ([Ernst and Kellis 2012](https://doi.org/10.1038/nmeth.1906)) is not a peak caller: it segments the genome into chromatin states from the combination of several marks, and is the standard way to summarise many marks together.

Tune and report the gap size and window size, because they decide whether neighbouring H3K27me3 domains are merged; two groups using different values will not agree on "the number of domains".

**Differential binding with csaw windows.** [Lun and Smyth 2016](https://doi.org/10.1093/nar/gkv1191) count reads in sliding windows (width about the fragment size for sharp marks, wider for broad marks), keep windows with enough signal over the background, test the counts with edgeR's negative-binomial quasi-likelihood model, and merge adjacent significant windows into regions, combining their p-values (Simes) so that the false-discovery rate is controlled for *regions*, not windows. For composition bias, estimate TMM normalisation factors from large bins (for example 10 kb) rather than from windows near peaks; this prevents a real global change from being normalised away, unless you also supply spike-in factors.

### 3.7 Motif enrichment

HOMER and MEME-ChIP ask whether a sequence motif is more common at peaks than at matched background sequence, and whether a *new* motif can be found de novo. Take sequences of fixed length (typically 200 bp for TFs, centred on the summit; use 500 bp or more for broad marks) and a background matched for GC content, because GC-rich promoters otherwise score every GC-rich motif.

> **Worked example: HOMER's hypergeometric test.** There are 1,000 target peaks and 10,000 background sequences. A motif occurs in 220 targets (22%) and in 1,000 backgrounds (10%). Fold enrichment is $22\%/10\% = 2.2$. The 11,000 sequences together contain 1,220 motif hits. The probability of seeing at least 220 hits among the 1,000 targets by chance is $P = \sum_{k \ge 220} \binom{1220}{k}\binom{9780}{1000-k} / \binom{11000}{1000} = 8.8 \times 10^{-26}$ (hypergeometric tail). The p-value is extremely small, but it does not say the motif is *the* regulator: families share motifs (for example the AP-1 family), so check which paralogue is expressed, and look at motif position relative to the summit: true binding motifs peak sharply at the centre, contaminants are spread out.

### 3.8 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Poisson with local background | Reads in a window are Poisson around a local rate estimated from the control and surrounding windows | Narrow peak calling | MACS3 | Overdispersed in real data; unstable when the background is near zero (CUT&Tag) |
| AUC-block thresholding | Target signal blocks exceed those from IgG or from a top-fraction cut | CUT&RUN / CUT&Tag peaks | SEACR | Sensitive to depth and normalisation choice |
| Window-based enrichment against a gap-tolerant background | Domain scores follow a Poisson-like background over merged windows | Broad domains | SICER, epic2, MACS3 broad | Result depends on window and gap settings |
| Irreproducible Discovery Rate (copula mixture) | Reproducible peaks have consistent ranks in replicates; noise peaks are random | Reproducible peak sets | IDR | Needs two replicates and permissive input; not for global changes |
| Negative-binomial GLM | Counts have variance $\mu + \phi\mu^2$; dispersion shrunk | Differential binding | DiffBind, csaw (edgeR), DESeq2 | Normalisation assumptions fail with global change unless spike-in used |
| Hidden Markov model | Chromatin state is a hidden label that emits mark combinations | Chromatin-state maps | ChromHMM | Needs several marks; state number is a choice |
| Hypergeometric or binomial test | Motif hits are drawn without replacement from a matched background | Motif enrichment | HOMER, MEME-ChIP | Background choice determines the result |
| CNN on sequence | Binding is a learnable function of local sequence | Binding prediction, variant effects | BPNet and relatives | Cell-type specific; bias in ChIP signal can be learned |

**Which to choose.** Narrow marks with a control: MACS3, then IDR with replicates. CUT&RUN/CUT&Tag: SEACR or MACS3 with an IgG, and spike-in only when the sample-to-sample amounts of enzyme and cells are matched. Broad marks: epic2 or MACS3 broad, then csaw windows for differential tests. When you expect a global change in a mark, use spike-in factors for edgeR/DESeq2 rather than relying on TMM. For motif work, use HOMER for a quick known-motif scan and MEME-ChIP for de novo discovery at summits, with matched background in both.

## 4. Future directions (2024–2026)

- Single-cell and multi-target CUT&Tag, profiling several marks in the same cell.
- Long-read CUT&Tag and DiMeLo-seq, which mark binding by methylating nearby DNA and read it on long molecules, giving haplotype-resolved binding in repeats.
- Antibody-free profiling of chromatin state with Fiber-seq.

### 4.1 Research directions

- Quantitative, spike-in-aware comparison across marks and doses, with a clear statement of what the spike-in assumes.
- Combined single-cell multiomics: single-cell CUT&Tag with transcriptome or accessibility from the same cell, so that regulatory marks are linked to cell states.
- Better benchmarks for CUT&Tag peak callers and normalisation, including protocol-specific effects of fixation and antibody.

### 4.2 Applications

- **Low-input clinical samples.** CUT&RUN and CUT&Tag need far fewer cells than ChIP-seq, so biopsies, sorted populations and rare cells become tractable. [Henikoff et al. 2023](https://doi.org/10.1038/s41467-023-41666-z) showed that CUT&Tag also works on formalin-fixed, paraffin-embedded (FFPE) samples, which opens archived pathology blocks with years of follow-up. Expect noisier signal and a higher fraction of fragmented DNA than in fresh nuclei: use IgG controls on the same block, check the fragment-size profile, and apply the same antibody-validation standard as for fresh material.
- **Liquid biopsy.** [Sadeh et al. 2021](https://doi.org/10.1038/s41587-020-00775-6) used ChIP-seq of plasma cell-free nucleosomes to infer gene-expression programmes of the cells of origin, a route to tissue-of-origin and tumour signals from a blood draw.
- **Single-cell histone and TF profiling.** [Bartosovic et al. 2021](https://doi.org/10.1038/s41587-021-00869-9) adapted CUT&Tag to single cells in complex tissues, mapping histone modifications and transcription factors cell type by cell type. Single-cell CUT&Tag data are very sparse (a few thousand unique fragments per cell), so analysis follows scATAC practice: binned or peak counts, LSI, and clustering on aggregated groups.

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

<details>
<summary>4. Control: 8,000,000 human reads, 16,000 E. coli reads. Treated: 9,000,000 human reads, 54,000 E. coli reads. Using C = 10,000, what is the treated/control target signal ratio?</summary>

Control factor $10{,}000/16{,}000 = 0.625$, scaled $8{,}000{,}000 \times 0.625 = 5{,}000{,}000$. Treated factor $10{,}000/54{,}000 = 0.1852$, scaled $9{,}000{,}000 \times 0.1852 = 1{,}666{,}667$. Ratio $= 1.667/5.0 = 0.33$: the treated sample has one third of the control's target signal per reference, although it has more raw reads.
</details>

<details>
<summary>5. A motif is in 150 of 1,000 target peaks and in 500 of 10,000 background sequences. What is the fold enrichment, and why is a small p-value still not proof that this factor binds?</summary>

Targets 15%, background 5%, so fold enrichment $= 3.0$. With hundreds of peaks, almost any motif with a modest difference gives a tiny p-value. Related factors share motifs (paralogues), the background may not be matched for GC content, and the motif may not be centred at the summit; check expression of the factor, motif centrality and an independent ChIP or CUT&Tag for that factor.
</details>

<details>
<summary>6. Why does a narrow-peak caller on an H3K27me3 CUT&Tag sample give thousands of short peaks, and which settings would you change?</summary>

H3K27me3 forms domains of tens of kilobases with low signal per base. A narrow caller breaks a domain into fragments, splitting it at dips in coverage. Use a broad-mode caller (epic2, MACS3 `--broad`, or SEACR relaxed) with a gap size large enough to merge neighbours, and count differential signal in wide windows (csaw) rather than in the narrow peaks.
</details>
