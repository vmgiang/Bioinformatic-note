---
title: "Single-cell and spatial transcriptomics: technologies, statistical models and analysis"
date: 2026-12-08
tags: ["single-cell", "spatial transcriptomics", "Visium", "Xenium", "statistics"]
summary: "A complete theory chapter: how scRNA-seq, Visium, Visium HD, Xenium and the other spatial platforms work, the statistics of count data, and the classical analysis of single-cell and spatial data, with worked examples."
ShowToc: true
TocOpen: false
math: true
---

This chapter is written for someone who already knows sequencing data (FASTQ, BAM, VCF, GWAS) and wants a complete, self-contained account of single-cell and spatial transcriptomics: what the instruments physically do, what each choice at the bench leaves behind in the data, how count data behave statistically, and how a classical analysis proceeds from raw reads to biology. Every formula is followed by a small worked example you can check by hand. Boxes marked **Bridge from statistical genetics** connect a concept to its counterpart in population genomics.

Platform specifications change every year. Numbers given here are those published by the vendors or in the cited papers as of December 2026; vendor specifications and independent benchmarks are kept apart, because they are different kinds of evidence.

## 1. Why measure single cells, and why keep their location

### 1.1 Three ways to look at the same tissue

A piece of tissue is a mixture of many cell types, each in many states, arranged in a specific spatial architecture. Three technologies see this mixture differently (Figure 1).

{{< figure src="images/bulk-sc-spatial.jpg" caption="**Figure 1.** Bulk RNA-seq averages all cells and loses both cell identity and location; single-cell RNA-seq gives one profile per cell but loses location; spatial transcriptomics keeps expression and location together. Created in BioRender." >}}

**Bulk RNA-seq** measures one averaged profile per sample. If a sample contains $K$ cell types in proportions $\pi_k$, and cell type $k$ expresses gene $g$ at mean level $\mu_{kg}$, the bulk measurement of gene $g$ is

$$
\bar{x}_g = \sum_{k=1}^{K} \pi_k\, \mu_{kg}, \qquad \sum_k \pi_k = 1. \tag{1}
$$

For each gene, the right-hand side of equation (1) holds $K$ unknown proportions and $K$ unknown expression levels; the left-hand side is a single measured number. A change in $\bar{x}_g$ between two conditions can come from a change in expression ($\mu_{kg}$) or from a change in composition ($\pi_k$), and bulk data alone cannot tell them apart.

**Single-cell RNA-seq (scRNA-seq)** breaks the tissue into individual cells and measures each one, so both $\pi_k$ and $\mu_{kg}$ become observable. The price is that the tissue is dissociated: we know which cells exist but not where they were.

**Spatial transcriptomics** measures expression in a tissue section without dissociating it, so each measurement keeps its coordinates. Depending on the platform, the unit of measurement is a spot containing several cells, a square smaller than a cell, or a single RNA molecule.

> **Worked example: bulk changes although no cell changes**
>
> A tissue contains cell types A and B. Gene $g$ is expressed at 10 counts per cell in type A and 1 in type B, identically in healthy and diseased tissue. Healthy tissue is 20% A; diseased tissue is 60% A. From equation (1):
>
> $$\bar{x}^{\text{healthy}} = 0.2 \times 10 + 0.8 \times 1 = 2.8, \qquad \bar{x}^{\text{disease}} = 0.6 \times 10 + 0.4 \times 1 = 6.4 .$$
>
> Bulk RNA-seq reports gene $g$ as up 2.3-fold in disease, a textbook "differentially expressed gene", although no cell changed its expression (Figure 2). Single-cell data separate the two explanations: $\mu_{kg}$ is unchanged and $\pi_A$ tripled. This is the reason composition-aware analysis (deconvolution, differential abundance) appears throughout this chapter.

{{< figure src="images/composition.png" caption="**Figure 2.** A composition effect. **a**, expression per cell type is identical in control (grey) and disease (red). **b**, the fraction of type A triples. **c**, the bulk average rises 2.3-fold. Values computed from equation (1) with the numbers in the worked example." >}}

### 1.2 What a single-cell dataset looks like

After processing, an scRNA-seq experiment becomes a count matrix $X$ of $n$ cells by $G$ genes, where $x_{ig}$ is the number of distinct mRNA molecules of gene $g$ detected in cell $i$. Three properties shape every method that follows.

- **It is wide.** $n$ ranges from thousands to millions of cells; $G$ is about 20,000 to 30,000 genes.
- **It is very sparse.** With droplet methods, often more than 90% of entries are zero. A typical cell yields a few thousand detected molecules out of the hundreds of thousands of mRNA molecules it contains, so a gene with a modest expression level is often simply not sampled (Section 8).
- **Its replicate is hierarchical.** Cells are nested within samples, samples within donors, and donors within conditions. Ten thousand cells from one patient are still one patient.

Two terms need to be kept apart from the start. A **cell type** is a relatively stable identity linked to developmental origin (hepatocyte, T cell, fibroblast). A **cell state** is a condition that can change within one type: cycling, activated, stressed, hypoxic. The same cluster in a dataset can be a type or a state, and much of the interpretive work is deciding which.

> **Bridge from statistical genetics: the same objects under different names**
>
> | Population genomics | Single-cell and spatial |
> |---|---|
> | Sample × variant genotype matrix (0/1/2) | Cell × gene count matrix (counts, mostly zero) |
> | PCA reveals ancestry structure | PCA followed by a kNN graph reveals cell types and states |
> | Population stratification confounds association | Batch effects confound comparisons between conditions |
> | Reference panel and imputation | Reference atlas and label transfer; deconvolution |
> | LD: nearby variants are correlated | Spatial autocorrelation: nearby spots and cells are correlated |
> | Relatedness: related individuals are not independent | Pseudoreplication: cells from one donor are not independent |
> | eQTL in bulk tissue | Single-cell eQTL by cell type and state |

### 1.3 More than RNA from one cell

The same cell can be measured at several molecular layers (Figure 3). Some assays measure one layer per cell (scATAC-seq for chromatin accessibility); multi-omic assays measure two or more layers in the same cell (10x Multiome for RNA plus ATAC; CITE-seq for RNA plus surface proteins). Section 2.5 describes the common ones.

{{< figure src="images/modalities.jpg" caption="**Figure 3.** Molecular layers that can be measured in single cells and the assays that measure them. Created in BioRender." >}}

### 1.4 A short history

Figure 4 places the key technologies on a timeline. Three periods stand out.

{{< figure src="images/timeline.png" caption="**Figure 4.** Milestones in single-cell and spatial transcriptomics, 2009–2026. Dates follow the original papers cited in this section and vendor documentation. draw.io diagram." >}}

**Birth of scRNA-seq (2009–2014).** Tang and colleagues sequenced the transcriptome of a single mouse blastomere in 2009 ([Tang et al. 2009](https://doi.org/10.1038/nmeth.1315)). Plate-based protocols such as Smart-seq2 ([Picelli et al. 2013](https://doi.org/10.1038/nmeth.2639)) and CEL-seq ([Hashimshony et al. 2012](https://doi.org/10.1016/j.celrep.2012.08.003)) made the method reproducible, and MARS-seq ([Jaitin et al. 2014](https://doi.org/10.1126/science.1247651)) began to scale it. In parallel, in situ sequencing with padlock probes and rolling circle amplification ([Ke et al. 2013](https://doi.org/10.1038/nmeth.2563)) laid the chemical foundation that Xenium uses today.

**High throughput and the arrival of spatial (2015–2019).** Drop-seq ([Macosko et al. 2015](https://doi.org/10.1016/j.cell.2015.05.002)) and inDrop ([Klein et al. 2015](https://doi.org/10.1016/j.cell.2015.04.044)) put cells into droplets with barcoded beads and raised throughput to thousands of cells per run; 10x Genomics commercialised the approach as Chromium ([Zheng et al. 2017](https://doi.org/10.1038/ncomms14049)). Combinatorial indexing (sci-RNA-seq ([Cao et al. 2017](https://doi.org/10.1126/science.aam8940)), SPLiT-seq ([Rosenberg et al. 2018](https://doi.org/10.1126/science.aam8999))) removed the need for physical isolation altogether. CITE-seq ([Stoeckius et al. 2017](https://doi.org/10.1038/nmeth.4380)) added surface proteins. On the spatial side, MERFISH ([Chen et al. 2015](https://doi.org/10.1126/science.aaa6090)) showed that error-robust barcodes could image hundreds of genes, Ståhl and colleagues captured RNA on a barcoded slide ([Ståhl et al. 2016](https://doi.org/10.1126/science.aaf2403)) (the ancestor of Visium), and Slide-seq ([Rodriques et al. 2019](https://doi.org/10.1126/science.aaw1219)) and seqFISH+ ([Eng et al. 2019](https://doi.org/10.1038/s41586-019-1049-y)) pushed resolution and gene number.

**High resolution and AI (2020–2026).** Nature Methods named spatially resolved transcriptomics its Method of the Year 2020 ([Marx 2021](https://doi.org/10.1038/s41592-020-01033-y)). Stereo-seq ([Chen et al. 2022](https://doi.org/10.1016/j.cell.2022.04.003)), CosMx ([He et al. 2022b](https://doi.org/10.1038/s41587-022-01483-z)) and Xenium ([Janesick et al. 2023](https://doi.org/10.1038/s41467-023-43458-x)) brought subcellular resolution at scale; Visium HD moved the sequencing-based approach to a continuous 2 µm grid ([Oliveira et al. 2025](https://doi.org/10.1038/s41588-025-02193-3)); and between 2025 and 2026 10x added Visium HD 3' (poly(A) capture independent of species), Xenium Protein (RNA and protein in the same cells) and the whole-transcriptome imaging platform Atera ([10x Genomics: Atera](https://www.10xgenomics.com/platforms/atera)). On the analysis side, the field moved from count models and graph clustering to deep generative models and, more recently, foundation models trained on tens of millions of cells.

## 2. Single-cell technology: from tissue to reads

A computational scientist does not need to mix buffers, but does need to know what each bench decision leaves in the count matrix. This section follows the sample: from a block of tissue to a cell suspension, through barcoding, to the structure of the reads.

### 2.1 From tissue to a suspension

Figure 5 summarises the four standard routes of sample preparation. The first three lead to single-cell assays; the fourth leads to spatial assays (Section 3).

{{< figure src="images/sample-prep.jpg" caption="**Figure 5.** Sample-preparation routes. Row 1: fresh tissue is dissociated into a live single-cell suspension for scRNA-seq. Row 2: frozen tissue is lysed and nuclei are isolated for snRNA-seq. Row 3: an FFPE block is deparaffinised and dissociated into fixed cells for probe-based profiling (Flex). Row 4: tissue frozen in OCT or embedded in paraffin is sectioned onto a glass slide for spatial assays. Created in BioRender." >}}

**Fresh tissue and dissociation.** The tissue is minced, digested with enzymes (collagenase, dispase, trypsin) with mechanical agitation, filtered and checked for viability. Two consequences go straight into the data. First, incubation at 37 °C triggers a stress-response programme (*FOS*, *JUN*, heat-shock genes) that, if unrecognised, is read as tissue biology ([van den Brink et al. 2017](https://doi.org/10.1038/nmeth.4437)). Second, cell types survive dissociation unequally: immune cells are recovered easily, whereas adipocytes, neurons and tightly attached epithelial cells are often lost, biasing the estimated proportions $\pi_k$.

**Cells or nuclei.** Single-nucleus RNA-seq (snRNA-seq) breaks the cell membrane and keeps only the nucleus. It works on archived frozen tissue and on tissues that are hard to dissociate (brain, muscle, fat), and it avoids most dissociation stress. In exchange, the nucleus holds less RNA and much of it is unspliced pre-mRNA, so reads in introns must be counted, and mitochondrial transcripts are nearly absent.

| | scRNA-seq (whole cells) | snRNA-seq (nuclei) |
|---|---|---|
| Input | Fresh tissue, live cells | Frozen or archived tissue |
| Composition bias | Loses hard-to-dissociate cells | More balanced across cell types |
| RNA captured | Cytoplasmic, spliced mRNA | Nuclear RNA, intron-rich |
| In the data | Higher UMIs per cell; %mt informative | Lower UMIs; introns must be counted; %mt near 0 |
| Specific risk | Dissociation stress genes | Ambient RNA from lysed cytoplasm |

**Fixation and probes.** A third route fixes cells with formaldehyde and measures RNA with probes instead of capturing the poly(A) tail. 10x Chromium Flex hybridises pairs of probes to each target RNA, ligates them, and only then attaches the cell barcode. Because intact RNA is not required, Flex works on FFPE material and on fixed samples shipped from other sites. The limits are that only genes and species covered by the probe set are measured, and isoforms are invisible. According to the vendor, the Flex Apex version released at the end of 2025 multiplexes up to 384 samples on one plate ([10x Genomics: Flex](https://www.prnewswire.com/news-releases/10x-genomics-launches-the-next-generation-of-chromium-flex-to-empower-scientists-to-massively-scale-single-cell-research-302597705.html)).

### 2.2 Experimental design

Three principles matter more than any later choice of algorithm.

**The replicate is the donor.** Ten thousand cells from one patient are $n = 1$ when the question is "how does disease differ from control". The statistical power of a between-group comparison depends first on the number of donors per group and only second on the number of cells per donor (Section 9.1).

**Never let batch coincide with condition.** If all disease samples are processed on day one and all controls on day two, the measured difference is the sum of biology and batch, and no algorithm can separate them (Figure 6). The remedy is to spread every group across every run, chip and slide.

{{< figure src="images/design.png" caption="**Figure 6.** A confounded design, where batch coincides with condition (left), and a balanced design (right). draw.io diagram." >}}

**Multiplex samples to reduce batch effects and cost.** Several samples are labelled and pooled into one run. The label can be an oligo-tagged antibody (**cell hashing** with hashtag oligos, HTOs ([Stoeckius et al. 2018](https://doi.org/10.1186/s13059-018-1603-1))), an oligo-tagged lipid (MULTI-seq), a sample barcode in the probes (Flex), or the donor's own genotype.

> **Bridge from statistical genetics: genetic demultiplexing**
>
> When cells from several people are pooled in one run, the reads still carry the SNPs that fall in transcribed regions. These SNPs assign each cell to its donor: **demuxlet** uses known genotypes ([Kang et al. 2018](https://doi.org/10.1038/nbt.4042)), while **souporcell** ([Heaton et al. 2020](https://doi.org/10.1038/s41592-020-0820-1)) and **vireo** cluster cells by their alleles without prior genotypes. A droplet carrying the alleles of two people is a doublet, so the method detects between-donor doublets at the same time. The whole problem is genotype calling at extremely low coverage followed by a mixture model, which makes it the most natural entry point for someone used to VCF files.

On sequencing depth, the usual recommendation for 3' gene expression on Chromium is at least about 20,000 read pairs per cell; deeper sequencing helps until the sequencing saturation (Section 2.4) approaches 1. With a fixed budget, most designs gain more from additional donors and cells than from additional depth.

### 2.3 Platform families

Every single-cell platform solves the same problem: make sure that every cDNA molecule from one cell carries the same label, the **cell barcode**. They differ in how cells are isolated.

| Family | Examples | Part of the transcript read | Cells per run | Strengths and weaknesses |
|---|---|---|---|---|
| Plate | Smart-seq2, Smart-seq3, FLASH-seq | Full length | $10^2$–$10^3$ | Isoforms and SNVs visible; sensitive; expensive per cell |
| Droplet | 10x Chromium (GEM-X 3'/5', Flex), inDrop, Drop-seq | 3' or 5' end, or probe | $10^3$–$10^5$ | The common standard; doublets and ambient RNA |
| Microwell | BD Rhapsody, Seq-Well, HIVE | 3' end or targeted panel | $10^4$–$10^5$ | Gentle on cells; wells can be inspected |
| Split-pool | Parse Evercode, Scale Bio, sci-RNA-seq3 | 3' end | $10^5$–$10^7$ | No dedicated instrument; scales easily; needs many input cells |
| Templated emulsion | PIPseq (Fluent, now part of Illumina) | 3' end | $10^3$–$10^5$ | Emulsion made by vortexing, no chip |
| Long-read | PacBio Kinnex, Oxford Nanopore on barcoded cDNA | Full-length cDNA | As the source library | Isoforms and fusions; fewer reads |

#### Droplets and Chromium

In a droplet system, a microfluidic chip brings together three streams: barcoded gel beads, cells in reverse-transcription mix, and oil. Each aqueous droplet in oil is what 10x calls a GEM (Gel bead-in-EMulsion). Figure 7 shows a GEM and the oligo on the bead.

{{< figure src="images/gem.jpg" caption="**Figure 7.** Droplet scRNA-seq. Left: gel beads, cells and oil meet to form GEMs. Middle: each oligo on the bead carries a Read 1 adapter, a 16 nt cell barcode (identical on one bead), a 12 nt UMI (different between oligos) and a poly(dT) tail that captures mRNA. Right: the steps after GEM formation. Created in BioRender." >}}

Each gel bead carries millions of oligos with the same cell barcode. When the cell is lysed inside the droplet, its mRNA binds the poly(dT) tails and is reverse-transcribed, so every cDNA molecule made in that droplet carries the same barcode. The emulsion is then broken, all cDNA is pooled, and the remaining steps (amplification, fragmentation, adapter ligation, sequencing) are those of an ordinary RNA-seq library.

The hardware consists of a microfluidic controller (Chromium Controller, iX or X) and single-use chips; libraries are sequenced on a short-read instrument, most often Illumina. GEM-X chemistry (from 2024) is the current generation for the 3' and 5' kits; the 5' kit is used when T-cell or B-cell receptor V(D)J sequences are also needed.

#### Poisson loading: why most droplets are empty and why doublets exist

Cells fall into droplets at random, so the number of cells in a droplet approximately follows a Poisson distribution with mean $\lambda$:

$$
P(K = k) = \frac{\lambda^k e^{-\lambda}}{k!}.
$$

To make it rare for two cells to share a droplet, cells are loaded dilutely (small $\lambda$), accepting that most droplets are empty. Among droplets that contain at least one cell, the multiplet fraction is

$$
P(K \ge 2 \mid K \ge 1) = \frac{1 - e^{-\lambda} - \lambda e^{-\lambda}}{1 - e^{-\lambda}} \approx \frac{\lambda}{2} \quad \text{for small } \lambda. \tag{2}
$$

> **Worked example: the doublet rate at $\lambda = 0.1$**
>
> $e^{-0.1} = 0.9048$. The probability of an empty droplet is 0.9048; of exactly one cell, $0.1 \times 0.9048 = 0.0905$; of two or more, $1 - 0.9048 - 0.0905 = 0.0047$. Among occupied droplets, the multiplet fraction is $0.0047 / (1 - 0.9048) = 0.0047 / 0.0952 \approx 4.9\%$, close to the approximation $\lambda / 2 = 5\%$. Doubling the load ($\lambda = 0.2$) gives about 9.7%: the doublet rate grows almost linearly with the number of cells loaded (Figure 8).

{{< figure src="images/poisson-loading.png" caption="**Figure 8.** Poisson loading. **a**, probability that a droplet is empty, holds one cell, or holds two or more, as a function of λ. **b**, multiplet rate among occupied droplets from equation (2), with the approximation λ/2. Curves computed directly from the Poisson formula." >}}

In practice, the rule of thumb for Next GEM chemistry was about 0.8% multiplets per 1,000 cells recovered, and the vendor states that GEM-X roughly halves this ([10x Genomics: Chromium](https://www.10xgenomics.com/platforms/chromium)). A doublet of two different cell types (**heterotypic**) creates a false "hybrid cell type" and must be removed during QC (Section 7.4); a doublet of two cells of the same type (**homotypic**) is harder to detect but also less harmful.

#### The other families in brief

**Plate-based** methods (Smart-seq2 ([Picelli et al. 2013](https://doi.org/10.1038/nmeth.2639)), Smart-seq3 ([Hagemann-Jensen et al. 2020](https://doi.org/10.1038/s41587-020-0497-0))) sort each cell into a well by FACS and read the full length of each transcript, so isoforms and genetic variants become visible; they suit deep profiling of a few hundred rare cells. **Microwell** systems (BD Rhapsody) let cells settle into hundreds of thousands of tiny wells together with barcoded beads. **Split-pool** or combinatorial indexing (Parse Evercode, based on SPLiT-seq ([Rosenberg et al. 2018](https://doi.org/10.1126/science.aam8999))) never isolates cells: fixed cells are split across wells, each well adds a barcode, cells are pooled and split again, and after three or four rounds the number of barcode combinations is so large that almost every cell carries a unique one. This scales to millions of cells and underlies large perturbation datasets such as Tahoe-100M ([Zhang et al. 2025](https://doi.org/10.1101/2025.02.20.639398)). **Long-read** methods sequence barcoded full-length cDNA to study isoforms per cell.

### 2.4 Library structure, barcodes and UMIs

Figure 9 shows a 3' library molecule and the part read by each read. Read 1 (28 nt) reads the cell barcode (16 nt) and the UMI (12 nt); Read 2 (about 90 nt) reads the cDNA, which identifies the gene. Because cDNA is primed from the poly(A) tail and then fragmented, Read 2 covers only a few hundred bases near the 3' end of the transcript: this kind of data counts genes well but sees almost nothing of exon structure far from the 3' end.

{{< figure src="images/library.png" caption="**Figure 9.** Oligo structure and the sequenced parts in three library types: Chromium 3' (A), Visium with poly(A) capture (B), and probe-based assays (C). Barcode, UMI and read lengths follow 10x documentation. draw.io diagram." >}}

**Cell barcodes** are matched against a vendor-supplied list of valid barcodes (the **whitelist**); a barcode one base away from exactly one valid barcode is corrected to it.

**UMIs** (unique molecular identifiers) are random sequences attached to each molecule before PCR amplification. All PCR copies of an original molecule share its UMI, so counting distinct UMIs (for one cell barcode and one gene) counts original molecules and removes PCR duplication bias. A sequencing error can turn one UMI into an apparently new UMI one base away; counting tools handle this by merging nearby UMIs.

> **Worked example: merging UMIs with the directional rule**
>
> For one cell barcode and one gene we see UMI `ACGTACGTACGT` in 50 reads and UMI `ACGTACGTACGA` (one base different) in 3 reads. The directional rule of UMI-tools ([Smith et al. 2017](https://doi.org/10.1101/gr.209601.116)) merges UMI B into UMI A when they differ by one base and $n_A \ge 2 n_B - 1$. Here $50 \ge 2 \times 3 - 1 = 5$, so B is treated as a sequencing error of A: 53 reads, 1 molecule. If B had 40 reads, $50 < 79$, the two UMIs would be kept apart and counted as 2 molecules.

**Sequencing saturation** measures how often we re-read molecules already seen:

$$
\text{saturation} = 1 - \frac{\text{number of distinct (barcode, UMI, gene) combinations}}{\text{number of valid reads}}.
$$

If 100 reads yield 40 distinct molecules, saturation is 0.6: of every 10 additional reads, only about 4 carry new information. Low saturation means deeper sequencing will still find new molecules; high saturation means that more information requires more cells, not more reads.

> **Caution: what UMIs cannot fix**
>
> UMIs remove PCR duplicates, but they cannot tell whether a molecule came from the cell in the droplet or from free-floating RNA in the suspension (**ambient RNA**), and they cannot tell whether the droplet held one cell or two. Both sources of noise are handled during QC (Section 7), not during counting.

### 2.5 Modalities beyond RNA

All of the assays below reuse the idea of a cell barcode; what differs is the form of the matrix and its noise model, so each modality has its own tools.

| Assay | What it measures | Data | Typical tools |
|---|---|---|---|
| scATAC-seq | Open chromatin (Tn5 inserts adapters) | Cell × peak, nearly binary, sparser than RNA | ArchR, Signac, SnapATAC2, PeakVI |
| Multiome | RNA and ATAC in the same nucleus | Two matrices sharing barcodes | WNN (Seurat), MultiVI, GLUE |
| CITE-seq | Surface proteins via oligo-tagged antibodies (ADT) | Cell × protein (tens to hundreds), with non-specific background | dsb, totalVI |
| scTCR/BCR-seq | V(D)J sequences of immune receptors | Clonotype per cell | scirpy, scRepertoire |
| Perturb-seq, CROP-seq | CRISPR guide RNA plus transcriptome | Cell × gene with a perturbation label | pertpy, Mixscape |
| scDNA-seq | Copy number, point mutations | Cell × bin or cell × variant | Platform-specific |
| snmC-seq, scBS-seq | DNA methylation | Cell × region, methylation fraction | ALLCools |

Three are worth remembering for later sections. **CITE-seq** ([Stoeckius et al. 2017](https://doi.org/10.1038/nmeth.4380)) gives protein and RNA in the same cells. **scATAC-seq** ([Buenrostro et al. 2015](https://doi.org/10.1038/nature14590)) shows which regulatory regions are open, linking single-cell data to the non-coding variants found by GWAS. **Perturb-seq** ([Dixit et al. 2016](https://doi.org/10.1016/j.cell.2016.11.038)) pairs each cell with the genetic perturbation it received and is the data behind perturbation-prediction models.

## 3. Spatial transcriptomics: three families and sample preparation

Spatial transcriptomics answers the question that scRNA-seq leaves open: which cell sits next to which, and how does expression change with position in the tissue? There are dozens of platforms, but all belong to three families with three kinds of trade-off. Once these are clear, the specification sheet of any new product is quick to read.

### 3.1 Three families

{{< figure src="images/taxonomy.png" caption="**Figure 10.** The three families of spatial transcriptomics, representative platforms, and the property each family shares. Spot sizes and pitches follow vendor documentation and the original papers. draw.io diagram." >}}

**Sequencing-based (sST).** The slide is covered with oligos carrying a **spatial barcode**: each position on the slide has a barcode of known coordinates. RNA (or probes hybridised to RNA) from the tissue section is captured in place and tagged with the barcode of that position, and everything is then sequenced as an ordinary library. Coordinates are recovered by looking up the barcode. The great advantage is that the whole transcriptome is measured with no gene preselection. The drawback is that the measurement unit is set by the slide and does not follow cell boundaries: a Visium spot covers several cells, while a 2 µm square in Visium HD is a fragment of one cell.

**Imaging-based (iST).** RNA never leaves the tissue. Fluorescent probes hybridise to target RNAs in the section, a microscope images many rounds, and each gene is recognised by an optical code across the rounds. The result is the coordinates of each RNA molecule with sub-micrometre precision. The traditional limits are a preselected gene panel (hundreds to a few thousand genes) and the need to draw cell boundaries on the image (**cell segmentation**) to obtain a cell × gene matrix, a step with errors of its own. In 2025–2026, CosMx WTx and Atera extended this family to the whole transcriptome.

**ROI-based.** The user selects a few regions of interest on the section and each region yields a deep profile, like a small bulk sample with an address. GeoMx DSP is the main example. It suits questions in which the regions to compare are already known (tumour core versus margin) but gives no continuous map.

Four quantities always trade off against each other: the number of genes measured, the spatial resolution, the sensitivity (the fraction of real molecules detected) and the tissue area measured per run. No platform maximises all four.

### 3.2 Real sizes: spots, grid squares and cells

A typical mammalian cell is about 10 µm across (lymphocytes are smaller, hepatocytes and neurons larger). Figure 11 draws three kinds of measurement on the same simulated tissue, to scale.

{{< figure src="images/scale-geometry.png" caption="**Figure 11.** Three ways of measuring the same simulated tissue of 10 µm cells of three types, drawn to scale. **a**, Visium spots of 55 µm diameter on a hexagonal lattice with 100 µm centre spacing; the red box is enlarged in b and c. **b**, the Visium HD grid: 2 µm squares (thin lines) and 8 µm bins (bold lines). **c**, Xenium-like data: single transcripts (dots, coloured by gene) inside cell boundaries. Cell and transcript positions are simulated; spot size, pitch and grid follow vendor specifications." >}}

> **Worked example: how much of the tissue does Visium measure?**
>
> Spots sit on a hexagonal lattice with centre spacing $d = 100$ µm. Each spot "owns" a hexagonal cell of area $\frac{\sqrt{3}}{2} d^2 = 0.866 \times 10{,}000 = 8{,}660$ µm². The spot itself is a circle of diameter 55 µm, area $\pi \times 27.5^2 \approx 2{,}376$ µm². Coverage is $2{,}376 / 8{,}660 \approx 27\%$, so about 73% of the tissue lies between spots and is not measured. Visium HD removes the gaps with a continuous grid of squares.

> **Worked example: how many Visium HD squares make one cell?**
>
> A 10 µm cell has a cross-section of $\pi \times 5^2 \approx 78.5$ µm². A 2 µm square has an area of 4 µm², so the cell covers about $78.5 / 4 \approx 20$ squares. An 8 µm bin has an area of 64 µm², roughly one cell, but the grid is not aligned to cells: a bin usually contains parts of two or three neighbouring cells. The 8 µm bin is therefore a convenient unit for a first look; cell-level data require grouping the 2 µm squares by cell boundaries (Sections 4.3 and 10.3).

### 3.3 Sample preparation for spatial assays

A spatial sample is a thin tissue section on a glass slide. There are two ways to preserve tissue, and the choice decides which chemistry can be used.

**Fresh frozen (FF).** Fresh tissue is snap-frozen, embedded in OCT and cut on a cryostat, usually at 10 µm. RNA is relatively intact, so poly(A)-capture chemistry works. RNA quality is checked by the RNA integrity number (RIN); a common recommendation for poly(A) chemistry is a RIN of 7 or higher.

**FFPE.** Tissue is fixed in formalin and embedded in paraffin, cut at about 5 µm, then deparaffinised and **decrosslinked** before the assay. FFPE is the standard archival format in hospitals, which opens very large retrospective clinical cohorts. RNA in FFPE is fragmented, so quality is measured by DV200, the percentage of RNA fragments longer than 200 nucleotides; a commonly used threshold is above about 30%. Because the RNA is fragmented, FFPE assays use short probes that hybridise directly to the RNA instead of capturing poly(A) tails.

Several practical points directly affect analysis.

- **Histology images.** The section is usually stained (H&E or fluorescence) and imaged before or after the assay. The image is used to register coordinates, for pathologist annotation, and increasingly to segment nuclei or to train models that predict expression from morphology.
- **Tissue microarrays (TMAs).** Many small tissue cores from many patients are arrayed on one slide. This is how sample numbers are increased on platforms priced per slide, and a natural way to spread comparison groups across one run.
- **Adjacent sections.** Two sections 5–10 µm apart cover almost the same tissue region but not the same cells. Running different platforms on adjacent sections (Visium HD next to Xenium, for example) is a common cross-validation design; aligning the two sections is discussed in Section 10.7.
- **A section is a 2D cut through 3D tissue.** A 5 µm section cuts through only part of each cell; one cell's nucleus can sit on top of another cell's cytoplasm. Every assignment of transcripts to cells is limited by this geometry.

> **Caution: a slide is a batch**
>
> Each slide and each instrument run is a batch. Putting all disease samples on slide A and all controls on slide B recreates exactly the confounded design of Figure 6. Spatial data add one more layer: position on the slide. Edge effects in the capture area, folded tissue and detached regions should be recorded at the bench so they can be excluded during analysis.

## 4. Visium and Visium HD

Visium from 10x Genomics is the most widely used sequencing-based spatial platform, and the data type for which most classical spatial methods were written. This section covers the standard version (55 µm spots), the HD version (2 µm grid), the Space Ranger pipeline and the limitations to keep in mind.

### 4.1 Principle: an oligo array with known coordinates

The original idea of Ståhl and colleagues ([Ståhl et al. 2016](https://doi.org/10.1126/science.aaf2403)) was to print on a glass slide an array of spots, each coated with oligos carrying a unique barcode of known position. A tissue section is placed on top; RNA diffuses down vertically and is captured by the oligos directly beneath. After sequencing, the barcode tells which spot each read came from. Figure 12 shows the Visium slide and the CytAssist workflow.

{{< figure src="images/visium.jpg" caption="**Figure 12.** Visium. **A**, a 6.5 × 6.5 mm capture area of 55 µm spots (100 µm centre to centre); each spot carries oligos with a Read 1 adapter, a 16 nt spatial barcode, a 12 nt UMI and poly(dT). **B**, the probe-based CytAssist workflow for FFPE: H&E imaging, probe hybridisation and ligation, transfer of the probes to the Visium slide, library preparation and sequencing, and mapping of reads back to spot positions. Created in BioRender; specifications from 10x documentation." >}}

### 4.2 Standard Visium

**Spot geometry.** A 6.5 × 6.5 mm capture area holds 4,992 spots (usually rounded to 5,000) on a hexagonal lattice, with a spot diameter of 55 µm and a centre spacing of 100 µm. The 11 × 11 mm capture area holds 14,336 spots ([10x Genomics: Visium sequencing](https://www.10xgenomics.com/support/cytassist-spatial-gene-expression/documentation/steps/sequencing/sequencing-requirements-for-visium-cyt-assist-spatial-gene-expression-for-ffpe)). Depending on cell density, a spot lies under one to more than ten cells. The consequence for analysis is that a spot profile is a mixture of several cells, possibly of different types, and the central problem of Visium data is **deconvolution** (Section 10.6).

**Two chemistries.** *Direct poly(A) capture* is the original form, for fresh frozen tissue. The section is placed directly on the Visium slide, the tissue is permeabilised so that mRNA escapes and binds the poly(dT) on the spots, and cDNA is synthesised on the slide. Permeabilisation time must be optimised for each tissue: too short captures little RNA, too long lets RNA diffuse sideways into neighbouring spots.

*Probe-based capture with the CytAssist instrument* is the current workflow for FFPE and also works on frozen tissue. The section sits on an ordinary glass slide. Pairs of probes (one or a few pairs per gene) hybridise to adjacent positions on the target RNA and are joined by a ligase; only pairs that hybridise side by side are ligated, which increases specificity. CytAssist then places the tissue slide face to face with the Visium slide, releases the ligated probes and lets them transfer onto the spot oligos. What is sequenced is the probe, not the transcript's cDNA (Figure 9C). Three consequences follow: only genes in the probe set are measured (the human and mouse probe sets cover nearly all protein-coding genes); isoforms and variants outside the probe region are invisible; and in exchange, fragmented RNA works and a good tissue region can be chosen on an ordinary slide before transfer.

**Images, fiducial frame and tissue detection.** Each capture area is surrounded by a frame of **fiducial** markers. Space Ranger finds this frame on the image to know exactly which spot lies at which pixel, separates tissue from background, and flags each spot as `in_tissue`. When automatic detection fails (pale tissue, bubbles, tissue covering the fiducials), alignment is done manually in Loupe Browser and fed back to the pipeline. Checking `aligned_fiducials.jpg` and `detected_tissue_image.jpg` is the first thing to do with every sample.

**Sequencing depth.** The vendor recommendation is expressed per tissue-covered spot: at least 25,000 read pairs per spot for the probe-based CytAssist workflow and 50,000 for direct poly(A) capture ([10x Genomics: Visium sequencing](https://www.10xgenomics.com/support/cytassist-spatial-gene-expression/documentation/steps/sequencing/sequencing-requirements-for-visium-cyt-assist-spatial-gene-expression-for-ffpe)). Read 1 is 28 nt (barcode and UMI); Read 2 is 50 nt for probe libraries.

> **Worked example: reads needed for one Visium FFPE sample**
>
> Tissue covers about 60% of a 6.5 mm capture area. Tissue-covered spots ≈ $0.6 \times 5{,}000 = 3{,}000$. Minimum read pairs $= 3{,}000 \times 25{,}000 = 75$ million. Four samples on one slide need about 300 million read pairs.

### 4.3 Visium HD

**From separate spots to a continuous grid.** Visium HD replaces the spot array with a continuous grid of 2 × 2 µm squares with no gaps. Each slide has two 6.5 × 6.5 mm capture areas; each holds $3{,}250 \times 3{,}250 \approx 10.6$ million squares (often rounded to 11 million), compared with about 5,000 spots in standard Visium ([Oliveira et al. 2025](https://doi.org/10.1038/s41588-025-02193-3)). The original version uses probes and CytAssist and measures the whole transcriptome of human and mouse on FFPE or frozen tissue. In 2025 the vendor added Visium HD 3', which captures poly(A) and is therefore species-independent, for frozen tissue ([SciLifeLab NGI: Visium HD 3'](https://ngisweden.scilifelab.se/methods/visium-hd-3-poly-a-based/)).

A single 2 µm square captures very few molecules, so the matrix at native resolution is extremely sparse. Space Ranger therefore aggregates squares into larger **bins**: 8 µm (4 × 4 = 16 squares, the recommended starting point) and 16 µm (64 squares). As computed in Section 3.2, an 8 µm bin is about the size of a cell but is not aligned to cells.

**From bins to cells.** Since Space Ranger v4.0 (mid-2025), when an H&E image is provided the pipeline segments nuclei on the image, expands each nucleus by a margin to approximate the cell boundary, and sums the counts of the 2 µm squares inside each mask into a cell × gene matrix ([10x Genomics: HD segmentation](https://www.10xgenomics.com/analysis-guides/segmentation-visium-hd)). The results are in `segmented_outputs`; the file `barcode_mappings.parquet` states which bin, nucleus and cell each 2 µm square belongs to. The area of a cell is estimated as 4 µm² times the number of squares in its mask ([OSTA book](https://bioconductor.org/books/release/OSTA/pages/seq-workflow-visium-hd-seg.html)). Community tools such as Bin2cell and ENACT do similar work with alternative segmentation models.

Three limitations of cell-level Visium HD data should be kept in mind. Segmentation is based on H&E-stained nuclei, so the cytoplasm is inferred. RNA or probes can diffuse sideways by a few micrometres before capture, so some counts of one cell land in its neighbour. And the H&E image and the grid must be registered very precisely: an offset of 2–3 µm at this scale is half a nucleus.

**Sequencing depth.** Because there are many more units, HD needs many more reads. The recommendation for FFPE is about 275 million read pairs times the fraction of the capture area covered by tissue ([Oliveira et al. 2025](https://doi.org/10.1038/s41588-025-02193-3)); for HD 3' the minimum is 550 million read pairs for a fully covered capture area ([SciLifeLab NGI: Visium HD 3'](https://ngisweden.scilifelab.se/methods/visium-hd-3-poly-a-based/)). One HD sample therefore consumes about as many reads as an scRNA-seq experiment of tens of thousands of cells.

### 4.4 Space Ranger: inputs, steps, outputs

Space Ranger takes FASTQ files, the tissue image (and the CytAssist image if any), the slide serial number and capture area, the reference genome and the probe set. The main steps are: extract barcode and UMI from Read 1; align Read 2 to the probe set (or to the genome with STAR for poly(A) libraries); align the fiducial frame and detect tissue on the image; count UMIs for each (spatial barcode, gene) pair; for HD, bin and segment; and finally run a quick primary analysis (PCA, clustering, DE).

```text
outs/
  web_summary.html                 # QC report: read this first
  metrics_summary.csv
  filtered_feature_bc_matrix.h5    # tissue-covered spots x genes
  raw_feature_bc_matrix.h5         # all spots x genes
  molecule_info.h5
  spatial/
    tissue_positions.csv           # barcode, in_tissue, array_row/col, pixel row/col
    scalefactors_json.json         # pixel scale factors between images
    tissue_hires_image.png, tissue_lowres_image.png
    aligned_fiducials.jpg, detected_tissue_image.jpg
  analysis/                        # primary PCA, clustering, DE
  cloupe.cloupe                    # open in Loupe Browser
  # ---- Visium HD only ----
  binned_outputs/
    square_002um/  square_008um/  square_016um/   # matrix + spatial/ at each level
  segmented_outputs/               # cell and nucleus segmentations (GeoJSON), cell x gene matrix
  barcode_mappings.parquet         # 2 um square -> bin, nucleus, cell
```

```python
# Python: standard Visium
import squidpy as sq
adata = sq.read.visium("sample/outs")          # AnnData: spots x genes, coordinates, images
adata.var_names_make_unique()
adata = adata[adata.obs["in_tissue"] == 1].copy()

# Python: Visium HD through SpatialData (8 um bins + images + polygons)
import spatialdata_io as sdio
sdata = sdio.visium_hd("sample_hd/outs", bin_size=8)

# R: Seurat v5
# obj <- Load10X_Spatial("sample/outs")                           # Visium
# hd  <- Load10X_Spatial("sample_hd/outs", bin.size = c(8, 16))   # Visium HD
```

### 4.5 Standard Visium and Visium HD compared

| | Visium (v2, CytAssist) | Visium HD |
|---|---|---|
| Unit | 55 µm spot, 100 µm centre spacing | Contiguous 2 µm squares; 8 and 16 µm bins |
| Units per 6.5 mm capture area | 4,992 spots | About 10.6 million squares (about 660,000 8 µm bins) |
| Tissue area measured | About 27% (under spots) | The whole capture area |
| Genes | Whole transcriptome by probes (human, mouse); poly(A) version for FF | Probes (human, mouse); HD 3': poly(A), any species, FF only |
| Minimum reads | 25,000 read pairs per tissue-covered spot | About 275 million × tissue fraction (FFPE) |
| Cells per unit | 1 to more than 10 | An 8 µm bin ≈ one cell in size, not aligned to cells |
| Central analysis problem | Deconvolution | Choice of unit (bin or cell), labelling, sparsity |

> **Caution: three common misreadings of Visium data**
>
> - **Treating a spot as a cell.** A cluster of Visium spots is a kind of *mixture* of cells, not a cell type. Two regions with the same cell types in different proportions split into two clusters.
> - **Forgetting the unmeasured tissue.** In standard Visium, 73% of the area lies between spots. A structure smaller than 100 µm (a small lymphoid follicle, a gland duct) can fall between spots.
> - **Comparing raw counts between regions of different cell density.** A dense tumour region has more cells under each spot than loose stroma, so total UMIs are higher for biological reasons. Normalising by total counts removes this signal, which is why normalisation of spatial data is still debated (Section 10.2).

## 5. Xenium

Xenium is the imaging platform of 10x Genomics. Instead of extracting RNA from the tissue for sequencing, Xenium labels each target RNA molecule inside the section, amplifies the signal in place and reads the gene identity through many rounds of fluorescence imaging. The native output is not a matrix but a table: each row is one transcript with coordinates $(x, y, z)$, a gene name and a quality score.

### 5.1 Chemistry: padlock probes, RCA and cyclic decoding

{{< figure src="images/xenium.jpg" caption="**Figure 13.** The Xenium workflow from tissue section to cell × gene matrix. Created in BioRender; steps after Janesick et al. and 10x documentation." >}}

Figure 13 summarises seven steps. Four ideas need to be understood in detail.

**Padlock probes.** Each probe is a single-stranded DNA molecule with two "arms" at its ends, designed to hybridise to two adjacent stretches of the target RNA. When both arms hybridise correctly, the two probe ends lie side by side and are joined by a ligase, turning the probe into a closed circle around the RNA. The body of the probe carries a gene-specific barcode sequence. Requiring both arms to bind correctly before ligation is the source of the method's specificity, the same logic as the probe pairs of Visium FFPE. The chemistry descends from the in situ sequencing of Ke and colleagues ([Ke et al. 2013](https://doi.org/10.1038/nmeth.2563)).

**Rolling circle amplification (RCA).** A polymerase runs around the closed probe and synthesises a long DNA strand of hundreds of tandem copies of the probe, which coils into a sub-micrometre "ball" sitting exactly where the original RNA was. One RNA molecule thus becomes a spot bright enough for the microscope.

**Cyclic decoding.** The instrument performs many rounds: fluorescent probes that bind the barcodes on the RCA products are flowed in, the tissue is imaged, and the probes are stripped. In each round a given RCA product is bright in one colour channel or dark. The bright/dark sequence across rounds forms a **codeword**, and each gene in the panel is assigned its own codeword. In the breast cancer study of Janesick and colleagues the process comprised 15 rounds of hybridisation and imaging ([Janesick et al. 2023](https://doi.org/10.1038/s41467-023-43458-x)). The number of distinguishable genes grows exponentially with the number of rounds, so a few dozen rounds suffice for thousands of genes.

**Q-score.** Each decoded transcript receives a Phred-like quality score:

$$
Q = -10 \log_{10} P(\text{decoding error}).
$$

$Q = 20$ corresponds to a 1% error probability and $Q = 30$ to 0.1%. The cell × gene matrix produced by the instrument counts only transcripts with $Q \ge 20$. Anyone used to base quality and mapping quality will recognise the same scale, applied to optical decoding.

### 5.2 Instrument and specifications

The Xenium Analyzer integrates fluidics, a fluorescence microscope and an analysis computer; the onboard software is Xenium Onboard Analysis (XOA).

| Item | Specification |
|---|---|
| Sample | FFPE (sections of about 5 µm) or fresh frozen (about 10 µm) on a Xenium slide |
| Slide area | Sample area 10.45 × 22.45 mm; maximum imageable area 12 × 24 mm |
| Slides per run | Up to 2 |
| Run time | From about 2 days with v1 panels; under 6 days with Prime 5K (vendor figures) |
| Predesigned v1 panels | 247–380 genes depending on panel (e.g. Human Breast 280, Human Multi-Tissue and Cancer 377, Mouse Brain 247); up to 100 add-on genes; fully custom panels up to 480 genes |
| Xenium Prime 5K | About 5,000 genes for human or mouse, plus up to 100 add-on genes |
| Xenium Protein | RNA and protein in the same cells and section, in one run (launched August 2025) |
| Negative controls in v1 panels | 40 negative-control codewords and 20 negative-control probes |

Sources: vendor documentation at the time of writing ([Xenium specifications](https://biotech.illinois.edu/wp-content/uploads/2025/03/Xenium-Specifications.pdf); [10x Genomics: Prime 5K](https://www.10xgenomics.com/products/xenium-5k-panel); [10x Genomics: Xenium Protein](https://www.prnewswire.com/news-releases/10x-genomics-launches-xenium-protein-advancing-spatial-biology-by-enabling-same-cell-rna-and-protein-analysis-302532774.html)).

After the run the section remains intact on the slide and can be stained with H&E or immunofluorescence and imaged again; this image registers to the transcript data because it is the same section. The vendor has also published a workflow running Visium HD on a section previously run on Xenium ([10x Genomics datasets](https://www.10xgenomics.com/datasets)).

### 5.3 Gene panels and negative controls

Because only panel genes are measured, panel design is part of study design. Three principles apply.

- **Enough markers to separate the cell types of interest.** The standard approach is to take an scRNA-seq dataset of the same tissue, find markers for each type, and check that the panel can distinguish those types.
- **Avoid extremely highly expressed genes.** When too many RCA products overlap in one region, the microscope cannot resolve individual spots (**optical crowding**), and decoding of other genes in that region also suffers.
- **Leave room for your own question.** Add-on genes are used for ligands, receptors, drug targets or genes specific to the study.

Panels include **negative controls**: a **negative-control probe** targets a sequence absent from the sample (measuring non-specific binding), and a **negative-control codeword** is a valid codeword assigned to no gene (measuring misdecoding). In the data they appear as "genes" named `NegControlProbe_…`, `NegControlCodeword_…` or `UnassignedCodeword_…`.

> **Worked example: estimating the false-detection rate from negative controls**
>
> Suppose a run with a 300-gene panel yields 12 million transcripts with $Q \ge 20$, of which 120 fall on the 40 negative-control codewords. Each negative codeword receives on average $120 / 40 = 3$ counts, whereas each real gene receives on average $12{,}000{,}000 / 300 = 40{,}000$ counts. If each gene also receives about 3 false counts from misdecoding, the average false fraction per gene is $3 / 40{,}000 = 0.0075\%$. This average hides lowly expressed genes: for a gene with only 30 counts, 3 false counts are 10%. Compare each gene's count with the distribution of control counts rather than looking only at the global rate. For reference, Janesick and colleagues reported decoding controls at 0.01–0.026% of counts with $Q \ge 20$ ([Janesick et al. 2023](https://doi.org/10.1038/s41467-023-43458-x)). The numbers in this example are made up to show the calculation.

> **Caution: off-target probes**
>
> Negative controls do not catch every error. A probe can hybridise to a related gene with a similar sequence. Hallinan and colleagues screened the Xenium v1 Human Breast panel and reported that at least 14 of 313 genes are likely affected by off-target binding; for example, the signal reported as *TUBB2B* also includes *TUBB2A* ([Hallinan et al. 2025](https://doi.org/10.7554/eLife.107070)). For genes in families with highly conserved sequences, check the probe sequences before interpreting the signal.

### 5.4 Cell segmentation

To turn the transcript table into a cell × gene matrix, each transcript must be assigned to a cell. XOA draws cell boundaries on the morphology image and assigns each transcript to the polygon that contains it.

In the first versions, boundaries were derived from nuclei: nuclei were segmented on the DAPI channel and expanded by a fixed distance or until they touched a neighbour. The Multimodal Cell Segmentation kit adds staining channels and uses them in the priority order of Figure 14: a membrane signal (antibodies against ATP1A1, E-cadherin and CD45) where available; otherwise an interior signal (18S rRNA); and only as a last resort a 5 µm nuclear expansion ([10x Genomics: Xenium segmentation](https://www.10xgenomics.com/support/software/xenium-onboard-analysis/latest/algorithms-overview/segmentation)).

{{< figure src="images/xenium-segmentation.png" caption="**Figure 14.** Priority order of multimodal cell segmentation on Xenium and the typical error to check for. After the 10x algorithm description. draw.io diagram." >}}

Segmentation is the largest source of error in imaging data. Boundaries that are too wide pull in transcripts of neighbouring cells; boundaries that are too narrow miss cytoplasmic transcripts. A section is a 2D cut through 3D tissue, so two cells stacked along $z$ can be called one. Typical symptoms in the data are "cells" that co-express mutually exclusive markers and "hybrid" clusters lying exactly at the boundary between two tissue regions. When in doubt, segmentation can be rerun with Xenium Ranger (`resegment`) or replaced by the output of external tools such as Cellpose, Baysor or ProSeg (`import-segmentation`); these methods are discussed in Section 10.3.

### 5.5 Xenium outputs

```text
xenium_bundle/
  experiment.xenium           # metadata; open in Xenium Explorer
  analysis_summary.html       # QC report: read this first
  metrics_summary.csv
  gene_panel.json
  transcripts.parquet         # one row per transcript: feature_name, x/y/z_location,
                              # qv, cell_id, overlaps_nucleus, fov_name, ...
  cells.parquet               # one row per cell: centroid, transcript_counts,
                              # control_probe_counts, cell_area, nucleus_area, ...
  cell_boundaries.parquet     # cell boundary polygons
  nucleus_boundaries.parquet  # nucleus boundary polygons
  cell_feature_matrix.h5      # cell x gene (only transcripts with Q >= 20)
  morphology.ome.tif          # morphology images (DAPI, stains)
  morphology_focus/
  analysis/                   # primary clustering, DE, PCA, UMAP
```

```python
import pandas as pd
import spatialdata_io as sdio

sdata = sdio.xenium("xenium_bundle/")       # images + polygons + transcripts + table
adata = sdata.tables["table"]               # AnnData: cells x genes

tx = pd.read_parquet("xenium_bundle/transcripts.parquet")
print("Fraction of transcripts with Q >= 20:", (tx["qv"] >= 20).mean())

good = tx[tx["qv"] >= 20]
is_ctrl = good["feature_name"].str.startswith(
    ("NegControlProbe_", "NegControlCodeword_", "UnassignedCodeword_"))
print("Fraction of counts on controls:", is_ctrl.mean())
print("Fraction of transcripts outside any cell:",
      (good["cell_id"] == "UNASSIGNED").mean())
# R: obj <- Seurat::LoadXenium("xenium_bundle/", fov = "fov")
```

Transcripts per cell in Xenium are far fewer than UMIs per cell in scRNA-seq, because only panel genes are counted. In a public 10x dataset of FFPE lung cancer, the median was 58 transcripts per cell with a v1 panel and 242 with Prime 5K ([10x Genomics datasets](https://www.10xgenomics.com/datasets)). Each cell therefore carries less information than an scRNA-seq cell, but the number of cells is very large (hundreds of thousands to millions per slide) and every cell has an address.

### 5.6 Xenium compared with scRNA-seq and other platforms

Three sources, with different degrees of independence:

- **The developers' paper.** Janesick and colleagues ran Xenium, Visium and Chromium on adjacent sections of the same FFPE breast tumour and reported Xenium sensitivity on shared genes about 1.4 times that of scFFPE-seq and about 8.4 times that of Visium, by per-gene medians ([Janesick et al. 2023](https://doi.org/10.1038/s41467-023-43458-x)). These are vendor data on one tissue.
- **An FFPE imaging benchmark.** Wang and colleagues compared Xenium, CosMx and MERSCOPE on TMAs of many tumour and normal tissues: on shared genes, Xenium gave the most transcripts per gene without loss of specificity; CosMx with its 2024 chemistry came close and gave more total transcripts thanks to a broader panel; MERSCOPE was the most sensitive to sample quality ([Wang et al. 2025](https://doi.org/10.1038/s41467-025-64990-y)).
- **SPATCH.** Ren and colleagues compared Stereo-seq, Visium HD FFPE, CosMx 6K and Xenium 5K on three cancer types, using CODEX and scRNA-seq as references. Xenium 5K was more sensitive than CosMx 6K in liver cancer but less so in ovarian cancer ([Ren et al. 2025](https://doi.org/10.1038/s41467-025-64292-3)).

The general lesson: rankings between platforms depend on the tissue, the chemistry version and the normalisation. A figure such as "platform A is X times more sensitive than B" should not be used outside the study that produced it.

## 6. Other platforms, comparison and choice

Visium and Xenium are the two most widespread platforms, but many of the field's core ideas come from others. This section goes through them briefly, stops at the error-correcting code of MERFISH because it is a fine example of coding theory applied to biology, and ends with a comparison table and a decision tree.

### 6.1 MERFISH and error-robust binary codes

The naive way to image many genes is one imaging round per gene: $N$ rounds measure $N$ genes. MERFISH ([Chen et al. 2015](https://doi.org/10.1126/science.aaa6090)) uses a combinatorial code: each gene is assigned an $N$-bit binary codeword, and each imaging round reads one bit (1 if the RNA molecule is bright in that round, 0 if dark). In principle $N$ rounds distinguish $2^N - 1$ genes, but then a single misread bit turns one gene into another. MERFISH gives up some capacity in exchange for error detection and correction through two constraints.

- **Minimum Hamming distance 4.** The Hamming distance between two codewords is the number of bit positions in which they differ. If every pair of codewords differs in at least 4 bits, a word with one misread bit is still 1 bit from the correct codeword and at least 3 bits from every other, so it is corrected. With two misread bits the word is 2 bits from the correct codeword and possibly 2 bits from another: the error is detected but cannot be corrected, so the molecule is discarded.
- **Hamming weight 4.** Every codeword has exactly four 1-bits. "1 to 0" errors (missing a bright spot) are more frequent than "0 to 1" errors, so keeping the number of 1-bits low and equal across genes makes error rates low and uniform.

With 16 bits there are $\binom{16}{4} = 1{,}820$ words with exactly four 1-bits, but only 140 satisfy the minimum-distance-4 constraint; the original design used this code for 140 genes. An alternative design relaxed the constraint to minimum distance 2 (error detection only, no correction) to measure about 1,000 genes.

> **Worked example: correcting a one-bit error**
>
> Gene C has codeword `1100 0011 0000 0000` (bits 1, 2, 7, 8 on). In round 2 the bright spot is missed, so the word read is `1000 0011 0000 0000`. Its Hamming distance to C's codeword is 1. To another gene in the code, such as gene H with codeword `1010 1010 0000 0000`, the distance is 3; to the remaining genes it is 5 (Figure 15b). The nearest codeword is unique, so the transcript is assigned to gene C.

{{< figure src="images/merfish-code.png" caption="**Figure 15.** A MERFISH-style error-robust code. **a**, a toy code for 8 genes: 16 bits, exactly four bits on per word, every pair of words at least 4 bits apart. **b**, when gene C loses one bit, its Hamming distance to C is 1 and to every other gene at least 3. The code was generated by greedy search with the parameters of the original design; it is not the published codebook." >}}

The same logic, in more general form, lies behind the codewords and Q-scores of Xenium and CosMx: design the code so that the most frequent optical errors do not turn one gene into another. The commercial version of MERFISH is MERSCOPE (Vizgen).

### 6.2 Other imaging platforms

**seqFISH+** uses "pseudocolours" combined with super-resolution microscopy to image about 10,000 genes in single cells ([Eng et al. 2019](https://doi.org/10.1038/s41586-019-1049-y)), showing that imaging can approach the whole transcriptome.

**CosMx SMI** (NanoString, now part of Bruker) hybridises ISH probes to RNA and reads them through rounds of fluorescent reporters attached by UV-cleavable linkers, without enzymatic amplification ([He et al. 2022b](https://doi.org/10.1038/s41587-022-01483-z)). Its panels have grown from about 1,000 genes to 6,000 and to the Whole Transcriptome version measuring 18,935 protein-coding genes, with optional protein measurement on the same section ([Bruker: CosMx WTx](https://www.nature.com/articles/d42473-026-00035-2)).

**Atera** is the whole-transcriptome imaging platform introduced by 10x in 2026. According to the vendor, it measures more than 18,000 genes with probes, images 625 mm² per slide, runs 1 to 4 slides per run and takes about 7 days for a whole-transcriptome run ([10x Genomics: Atera](https://www.10xgenomics.com/platforms/atera)). The vendor claims higher sensitivity than Xenium; at the time of writing there was no independent benchmark, so these numbers should be read as vendor specifications.

**STARmap** and other in situ sequencing methods (HybISS) share the padlock-probe chemistry of Xenium and were developed in academic settings.

### 6.3 Other sequencing-based platforms

**Stereo-seq** (BGI/STOmics) uses chips coated with barcoded DNA nanoballs: each spot is about 220 nm in diameter with centres 500 nm apart, a density many times higher than Visium HD ([Chen et al. 2022](https://doi.org/10.1016/j.cell.2022.04.003)). The standard chip is 1 × 1 cm, and very large chips cover whole embryo or organ sections. Because each spot captures very few molecules, data are always binned (for example bin50 = 50 × 50 spots = 25 µm) or grouped by cell after segmentation, the same problem as in Visium HD.

**Slide-seq and Slide-seqV2** scatter 10 µm barcoded beads randomly on a surface and determine each bead's barcode by in situ sequencing before the tissue is placed ([Rodriques et al. 2019](https://doi.org/10.1126/science.aaw1219)); the commercial version is Curio Seeker. **Slide-tags** reverses the idea: spatial barcodes are released from a bead array into the nuclei of the section; the nuclei are then isolated and run through ordinary snRNA-seq. The result is a true single-nucleus profile with coordinates for each nucleus ([Russell et al. 2024](https://doi.org/10.1038/s41586-023-06837-4)).

**DBiT-seq** applies barcodes through two perpendicular passes of microfluidic channels (rows, then columns), so each intersection becomes a pixel ([Liu et al. 2020](https://doi.org/10.1016/j.cell.2020.10.026)). The design extends easily to other molecular layers (protein, chromatin). **Open-ST** uses the flow cell of a sequencer as the capture array, with a fully open protocol.

### 6.4 ROI-based platforms and spatial proteomics

**GeoMx DSP** uses probes or antibodies attached to oligos through UV-cleavable linkers; the user draws regions of interest on a fluorescence image, the instrument shines UV on exactly those regions and aspirates the released oligos for counting. Each region gives a deep profile, without cellular resolution.

**Spatial proteomics** measures tens to more than a hundred proteins in place: CODEX/PhenoCycler uses DNA-barcoded antibodies read in cycles, whereas IMC and MIBI use metal-tagged antibodies read by mass spectrometry. The data are multichannel images, and analysis begins with segmentation, as in imaging transcriptomics. The current trend is RNA and protein on the same section (Xenium Protein, CosMx).

### 6.5 Comparison table

| Platform | Family | Unit | Genes | Sample | Note |
|---|---|---|---|---|---|
| Visium | sST | 55 µm spot, 100 µm spacing | Whole transcriptome (probes or poly(A)) | FFPE, FF | Several cells per spot; needs deconvolution |
| Visium HD | sST | Contiguous 2 µm squares; 8 µm bins | Whole transcriptome; HD 3' for any species | FFPE, FF | Cell level after H&E-based segmentation |
| Stereo-seq | sST | 220 nm spots, 500 nm spacing | Whole transcriptome (poly(A)) | FF | Large chips; binned or grouped by cell |
| Slide-seqV2 | sST | 10 µm beads | Whole transcriptome | FF | Low sensitivity per bead |
| Slide-tags | sST | Single nuclei (snRNA-seq with coordinates) | Whole transcriptome | FF | Recovers only part of the nuclei in the section |
| Xenium v1 | iST | Single transcripts | 247–480 | FFPE, FF | High sensitivity on shared genes in benchmarks |
| Xenium Prime 5K | iST | Single transcripts | About 5,000 | FFPE, FF | Longer runs than v1 |
| MERSCOPE | iST | Single transcripts | Hundreds to about 1,000 | FF, FFPE | Sensitive to FFPE sample quality |
| CosMx | iST | Single transcripts | 1,000; 6,000; 18,935 (WTx) | FFPE, FF | Protein on the same section |
| Atera | iST | Single transcripts | More than 18,000 | (vendor) | *Vendor specification, 2026* |
| GeoMx DSP | ROI | User-selected regions | Whole transcriptome or protein | FFPE, FF | Deep, no cell level |

### 6.6 Choosing a platform

There is no best platform, only a platform suited to the question. Figure 16 suggests a sequence of questions.

{{< figure src="images/decision.png" caption="**Figure 16.** A decision tree for choosing a spatial platform from the research question. Summarised from the platform properties in the comparison table. draw.io diagram." >}}

In practice, strong studies do not choose one platform but combine three layers of data from the same tissue block (Figure 17): scRNA-seq or Flex as the cell-type reference; a whole-transcriptome platform (Visium HD) for unbiased discovery; and an imaging platform (Xenium) on an adjacent section for cellular resolution and validation. The three-layer design of Janesick and colleagues ([Janesick et al. 2023](https://doi.org/10.1038/s41467-023-43458-x)) is the template for this approach.

{{< figure src="images/study-design.png" caption="**Figure 17.** An integrated three-layer design on one FFPE block. draw.io diagram." >}}

## 7. From FASTQ to a clean count matrix

The rest of the chapter presents the classical analysis in the order of a real analysis (Figure 18). This section covers the first row of the diagram: turning reads into a count matrix and removing every column that is not a single healthy cell. Errors here propagate into every later step, so it is worth going slowly and checking by eye.

{{< figure src="images/sc-pipeline.png" caption="**Figure 18.** The classical scRNA-seq workflow. Row 1 is Section 7, row 2 is Section 8, row 3 is Section 9. The order follows the published best-practice guides. draw.io diagram." >}}

Two ecosystems implement this workflow with the same logic: **Scanpy** ([Wolf et al. 2018](https://doi.org/10.1186/s13059-017-1382-0)) and the scverse family ([Virshup et al. 2023](https://doi.org/10.1038/s41587-023-01733-8)) in Python, and **Seurat** ([Hao et al. 2024](https://doi.org/10.1038/s41587-023-01767-y)) with Bioconductor ([Amezquita et al. 2020](https://doi.org/10.1038/s41592-019-0654-x)) in R. The best-practice reviews of Luecken and Theis ([Luecken & Theis 2019](https://doi.org/10.15252/msb.20188746)) and Heumos and colleagues ([Heumos et al. 2023](https://doi.org/10.1038/s41576-023-00586-w)) are the standard references for the defaults used below.

### 7.1 Alignment and counting

Four common tools do the same job with different trade-offs. **Cell Ranger** is the official 10x pipeline and aligns Read 2 to the genome with STAR. **STARsolo**, built into STAR, gives results almost identical to Cell Ranger and runs faster. **alevin-fry** ([He et al. 2022a](https://doi.org/10.1038/s41592-022-01408-3)) and **kallisto | bustools** ([Melsted et al. 2021](https://doi.org/10.1038/s41587-021-00870-2)) pseudoalign to the transcriptome and are much faster and lighter. Whatever the tool, the logical steps are the same:

1. Extract the cell barcode and UMI from Read 1; correct barcodes one base away from the whitelist.
2. Determine which gene Read 2 comes from. For nuclei, reads in introns must be counted; Cell Ranger counts introns by default for all samples since version 7.
3. Collapse UMIs for each (barcode, gene) pair, as in the example of Section 2.4.
4. Write the barcode × gene matrix. At this point the matrix still contains every barcode observed, including empty droplets.

The matrix is stored in sparse form. Common formats are the MEX directory (`matrix.mtx`, `barcodes.tsv`, `features.tsv`), the 10x HDF5 file (`.h5`), AnnData's `.h5ad` (Python), Seurat or SingleCellExperiment objects (R), and Zarr for very large or spatial data.

### 7.2 Cell calling: which barcodes are cells?

A droplet run produces hundreds of thousands of barcodes, most of them from empty droplets that contain only ambient RNA. The classical view is the **knee plot**: barcodes ranked by total UMIs in decreasing order on log–log axes (Figure 19). Cell-containing barcodes form a high plateau, empty droplets a low one, with a steep drop between.

{{< figure src="images/knee.png" caption="**Figure 19.** Knee plot of a simulated droplet run (5,000 cell-containing barcodes, 80,000 empty droplets). In real data the identity of each barcode is unknown and has to be inferred." >}}

A hard threshold at the "knee" misses small, RNA-poor cells (resting lymphocytes, platelets) whose total UMIs resemble those of empty droplets. **EmptyDrops** ([Lun et al. 2019](https://doi.org/10.1186/s13059-019-1662-y)) solves this with a test: estimate the ambient profile from barcodes with very low totals (certainly empty), then test whether each remaining barcode's gene profile differs significantly from ambient, with FDR control. A barcode with few UMIs but a composition clearly different from ambient is kept as a cell. Cell Ranger now uses a variant of this idea.

### 7.3 Ambient RNA

Cells that break during sample preparation release RNA into the suspension; this free RNA enters every droplet, including those with cells. As a result, every cell carries a few transcripts of the genes most highly expressed in the sample (haemoglobin in samples with red cells, pancreatic enzyme genes, markers of the dominant type). Untreated, these genes appear as false markers in cell types that do not express them.

> **Worked example: estimating ambient contamination the SoupX way**
>
> In the ambient profile (estimated from empty droplets), 5% of UMIs belong to *HBB*. T cells do not express *HBB*, so every *HBB* molecule seen in T cells comes from ambient RNA. A cluster of T cells has 2,000,000 UMIs in total, of which 10,000 are *HBB*, i.e. 0.5%. Let $\rho$ be the fraction of a cell's UMIs that come from ambient RNA: $\rho \times 5\% = 0.5\%$, so $\rho = 10\%$. **SoupX** ([Young & Behjati 2020](https://doi.org/10.1093/gigascience/giaa151)) estimates $\rho$ this way from many genes and subtracts the expected ambient contribution from each cluster's counts.

Three tools are common: **SoupX** (simple; needs a rough clustering), **DecontX** (a Bayesian mixture model) and **CellBender** ([Fleming et al. 2023](https://doi.org/10.1038/s41592-023-01943-7)) (a deep generative model that learns the ambient profile and the contamination fraction jointly, and also calls cells; needs a GPU). Nuclei preparations are usually more contaminated than whole-cell preparations.

### 7.4 Doublets

Section 2.3 showed that the doublet rate is about $\lambda / 2$. Doublet detectors share one trick: create **artificial doublets** by summing the counts of randomly chosen pairs of cells, embed real cells and artificial doublets in the same PCA space, and score each real cell by the fraction of artificial doublets among its nearest neighbours. **Scrublet** ([Wolock et al. 2019](https://doi.org/10.1016/j.cels.2018.11.005)), **DoubletFinder** ([McGinnis et al. 2019](https://doi.org/10.1016/j.cels.2019.03.003)) and **scDblFinder** ([Germain et al. 2021](https://doi.org/10.12688/f1000research.73600.2)) differ in the details of the classifier. Two limitations: homotypic doublets are nearly invisible to this approach, and the score threshold depends on the expected doublet rate supplied by the user. When the experiment is multiplexed by hashtags or genotypes, between-sample doublets are identified directly and make a good benchmark for the tools.

### 7.5 Per-cell QC

Three standard metrics per barcode are the total UMIs, the number of detected genes and the fraction of UMIs from mitochondrial genes (%mt). A cell with a damaged membrane loses cytoplasmic mRNA but keeps its mitochondria, so it has few UMIs, few genes and high %mt. Doublets show the opposite: unusually many UMIs and genes.

Rather than copying hard thresholds from other papers, the recommended practice is adaptive thresholds based on the **median absolute deviation** (MAD) within each sample ([Heumos et al. 2023](https://doi.org/10.1038/s41576-023-00586-w)):

$$
\mathrm{MAD} = \operatorname{median}_i \left| x_i - \operatorname{median}(x) \right|,
$$

with cells more than $k$ MADs from the median treated as outliers, $k$ usually 3 to 5, computed on the log scale for total UMIs and gene counts.

> **Worked example: a MAD threshold**
>
> Seven cells have $\log_{10}$ total UMIs of 3.5, 3.6, 3.7, 3.7, 3.8, 3.9 and 2.4. The median is 3.7. Absolute deviations from the median: 0.2, 0.1, 0, 0, 0.1, 0.2, 1.3; sorted: 0, 0, 0.1, 0.1, 0.2, 0.2, 1.3; their median is $\mathrm{MAD} = 0.1$. With $k = 5$, the lower threshold is $3.7 - 5 \times 0.1 = 3.2$, about 1,600 UMIs. The cell with $\log_{10}$ UMIs of 2.4 (about 250 UMIs) is removed; the other six are kept. (Some packages multiply the MAD by 1.4826 so that it matches the standard deviation under a normal distribution; thresholds are then correspondingly wider.)

> **Caution: QC can delete biology**
>
> A %mt threshold of 5% or 10% is not a law of nature. Cardiomyocytes, kidney tubule cells and hepatocytes have physiologically high mitochondrial content; neutrophils have very little RNA. Filtering everything with one threshold removes exactly these populations. Set thresholds per sample, look at the distributions before cutting, and check whether the removed cells are concentrated in one cell type.

```python
import numpy as np, scanpy as sc
from scipy.stats import median_abs_deviation as mad

adata = sc.read_10x_h5("filtered_feature_bc_matrix.h5")
adata.var_names_make_unique()
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], log1p=True, inplace=True)

def outlier(x, k=5):
    return np.abs(x - np.median(x)) > k * mad(x)

adata.obs["qc_fail"] = (outlier(adata.obs["log1p_total_counts"])
                        | outlier(adata.obs["log1p_n_genes_by_counts"])
                        | outlier(adata.obs["pct_counts_mt"], k=3))
sc.pp.scrublet(adata, batch_key="sample")      # adds doublet_score, predicted_doublet
adata = adata[~adata.obs["qc_fail"] & ~adata.obs["predicted_doublet"]].copy()
```

> **Bridge from statistical genetics: sample QC in GWAS and cell QC**
>
> The steps of this section map almost one-to-one onto sample QC in GWAS. Cell calling resembles filtering on call rate: remove "samples" with too little data. Doublet detection resembles detecting cross-contaminated samples from abnormal heterozygosity. Ambient RNA estimation resembles estimating foreign-DNA contamination from allele fractions. One important difference: in single-cell data an "outlier" may be a genuine rare population, so always ask whether it is a technical or a biological outlier before removing it.

## 8. Statistics of counts, normalisation, dimensionality reduction and clustering

This section is the backbone of the classical analysis. It goes from the probability model of a single count, through normalisation and gene selection, to PCA, neighbour graphs, clustering and 2D maps. Each step rests on an assumption that must be understood to know when it fails.

### 8.1 Where a count comes from

Consider gene $g$ in cell $i$. The cell contains a certain amount of mRNA of this gene; the experiment captures a small random fraction of those molecules. Sampling a small fraction at random from a large set gives approximately a Poisson count:

$$
x_{ig} \sim \operatorname{Poisson}(s_i\, \mu_g), \qquad \mathbb{E}[x_{ig}] = \operatorname{Var}(x_{ig}) = s_i\, \mu_g,
$$

where $\mu_g$ is the relative expression level of the gene and $s_i$ is the cell's **size factor**, which gathers every technical factor that makes this cell counted more or less (capture efficiency, sequencing depth).

The Poisson model describes only sampling noise. Cells of the same type also differ genuinely in expression (transcriptional bursting, cell cycle, cell size). If the true expression level varies around its mean according to a Gamma distribution and is then sampled by a Poisson process, the result is the **negative binomial** (NB) distribution:

$$
x \sim \operatorname{NB}(\mu, \theta): \qquad \mathbb{E}[x] = \mu, \qquad \operatorname{Var}(x) = \mu + \frac{\mu^2}{\theta}. \tag{3}
$$

The parameter $\theta$ measures **overdispersion**: as $\theta \to \infty$ the NB returns to the Poisson, and smaller $\theta$ means larger variance. (Some packages use $\phi = 1/\theta$; check the convention.) The term $\mu$ is sampling noise; the term $\mu^2 / \theta$ is the remaining biological plus technical variation.

> **Worked example: variance and the probability of zero**
>
> With $\mu = 5$, $\theta = 10$: $\operatorname{Var} = 5 + 25/10 = 7.5$, larger than the Poisson value of 5. The NB probability of a zero count is $\left(\frac{\theta}{\theta + \mu}\right)^{\theta} = (10/15)^{10} \approx 0.017$, compared with $e^{-5} \approx 0.007$ under the Poisson.
>
> For a lowly expressed gene with $\mu = 0.1$: the Poisson gives $P(0) = e^{-0.1} = 0.905$; the NB with $\theta = 10$ gives $(10/10.1)^{10} \approx 0.905$. More than 90% of cells have a zero count for this gene, and this is fully explained by sampling noise (Figure 20).

{{< figure src="images/mean-variance.png" caption="**Figure 20.** Count models. **a**, variance against mean under the Poisson and the negative binomial (equation 3); the models agree at small means and diverge at large means. **b**, probability of a zero count against the mean: for lowly expressed genes most counts are zero under both models. Curves computed directly from the formulas." >}}

The example touches an old debate. Early methods treated zeros in scRNA-seq as "dropouts", a separate technical phenomenon requiring **zero-inflated** models. Svensson showed that for droplet data with UMIs, the number of zeros matches what the NB predicts; no extra zero-inflation component is needed ([Svensson 2020](https://doi.org/10.1038/s41587-019-0379-5)). Most zeros mean "not sampled", not "gene off" and not "failed experiment". In practice: zeros need not be "filled in" before analysis, and the NB is a sound default for UMI data.

### 8.2 Normalisation

Two cells of the same type can differ several-fold in total UMIs for purely technical reasons. Normalisation removes this difference so that expression levels become comparable.

**Library-size normalisation followed by a log.** The simplest approach divides each cell's counts by a size factor $s_i$ proportional to its total UMIs, then takes $\log(1 + \cdot)$.

> **Worked example: size factors**
>
> Two cells have 2,000 and 8,000 total UMIs; the mean is 5,000. The size factors are $s_1 = 2{,}000 / 5{,}000 = 0.4$ and $s_2 = 8{,}000 / 5{,}000 = 1.6$. A gene has a count of 4 in cell 1 and 16 in cell 2. After normalisation: $4 / 0.4 = 10$ and $16 / 1.6 = 10$; the two cells have the same relative expression. Taking logs: $\ln(1 + 10) = 2.40$. (Scanpy scales to a total of 10,000 by default instead of the sample mean; this changes only a multiplicative constant before the log.)

The log does two things: it compresses large values so that a few very highly expressed genes do not dominate distances, and it makes the variance less dependent on the mean. It has two weaknesses: the added 1 (the pseudocount) is arbitrary, and for lowly expressed genes the transformation does not stabilise the variance.

**scran.** Total UMIs are a poor size-factor estimate when RNA composition differs strongly between cells. **scran** ([Lun et al. 2016](https://doi.org/10.1186/s13059-016-0947-7)) pools the counts of groups of cells to avoid zeros, estimates size factors for the pools, and deconvolves them into per-cell size factors.

**Pearson residuals.** Another approach abandons the log: fit an NB model for each gene and use standardised residuals. **sctransform** ([Hafemeister & Satija 2019](https://doi.org/10.1186/s13059-019-1874-1)) regresses $\log \mu_{ig} = \beta_{0g} + \beta_{1g} \log n_i$, where $n_i$ is the cell's total UMIs, smooths the parameters across genes, and computes

$$
r_{ig} = \frac{x_{ig} - \mu_{ig}}{\sqrt{\mu_{ig} + \mu_{ig}^2 / \theta_g}}. \tag{4}
$$

Lause and colleagues showed that the closed-form solution $\mu_{ig} = n_i\, p_g$, with $p_g$ the fraction of all UMIs in the data belonging to gene $g$, and a single shared $\theta$ (for example 100) give almost the same result ([Lause et al. 2021](https://doi.org/10.1186/s13059-021-02451-7)).

> **Worked example: one Pearson residual**
>
> A cell has $n_i = 2{,}000$ UMIs. Gene $g$ accounts for $p_g = 0.001$ of all UMIs in the data, so the expected count is $\mu = 2{,}000 \times 0.001 = 2$. The cell has $x = 8$. With $\theta = 100$: expected variance $2 + 4/100 = 2.04$, standard deviation 1.43, residual $r = (8 - 2) / 1.43 \approx 4.2$. The gene is more than four standard deviations above expectation in this cell: a strong signal. If $x = 2$, then $r = 0$, however deeply or shallowly the cell was sequenced.

Which is better? A broad benchmark by Ahlmann-Eltze and Huber concluded that the simple transformation $\log(x/s + 1)$ followed by PCA performs as well as or better than more complex methods on most criteria ([Ahlmann-Eltze & Huber 2023](https://doi.org/10.1038/s41592-023-01814-1)). The practical advice: start with log-normalisation, and try Pearson residuals when sequencing depth seems to drive the structure.

### 8.3 Highly variable genes

Most of the 20,000 genes do not distinguish cell types; keeping them only adds noise to distances. The **highly variable gene** (HVG) step keeps about 2,000–3,000 genes whose variance across cells exceeds what is expected for a gene with the same mean. The comparison must be against the mean-dependent expectation, because, as equation (3) shows, variance grows with the mean even with no biology at all. The `vst` method of Seurat v3 ([Stuart et al. 2019](https://doi.org/10.1016/j.cell.2019.05.031)) fits a smooth curve of log(variance) against log(mean) on raw counts, standardises each gene by the expected variance at its mean, and ranks genes by the standardised variance. With several batches, select HVGs within each batch and keep genes selected in many batches, to avoid choosing genes that only reflect batch.

### 8.4 PCA

After HVG selection and centring each gene to mean 0 (and usually scaling to variance 1), we have a matrix $Z$ of size $n \times p$. PCA finds the orthogonal directions in gene space along which the data vary most, through the decomposition

$$
Z = U \Sigma V^\top,
$$

where the columns of $V$ are the principal directions (gene loadings), $U\Sigma$ holds the cells' coordinates on the components, and $\sigma_k^2 / (n - 1)$ is the variance explained by component $k$.

> **Worked example: PCA on three cells and two genes**
>
> Three cells have (gene 1, gene 2) = (0, 0), (1, 1), (2, 2). Subtracting the mean (1, 1): $(-1, -1)$, $(0, 0)$, $(1, 1)$. The covariance matrix (dividing by $n - 1 = 2$) is $\begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix}$, with eigenvalues 2 and 0. The eigenvector for eigenvalue 2 is $(1, 1)/\sqrt{2}$: PC1 is the direction "both genes increase together" and explains 100% of the variance. The cells' coordinates on PC1 are $-\sqrt{2}$, 0 and $\sqrt{2}$. Two perfectly correlated genes are compressed into one axis with no loss of information. In real data, a programme of hundreds of co-varying genes (a cell type, the cell cycle) is compressed into a few PCs in the same way.

Keeping the first 30–50 PCs is a common choice; the elbow of the explained-variance plot can guide it, but keeping a few too many PCs does less harm than keeping too few. PCA plays three roles: it compresses sampling noise (independent noise across genes spreads evenly into the trailing PCs), it makes Euclidean distances more meaningful, and it reduces the computational cost of every later step.

> **Bridge from statistical genetics: familiar PCA, different role**
>
> In GWAS, PCA on the genotype matrix gives ancestry axes that are used as covariates against stratification. Here PCA on the expression matrix gives axes of cell type and cell state and serves as the space in which distances between cells are measured. Two shared lessons: the first PC captures the largest variation, not necessarily the most interesting one (here PC1 often correlates with total UMIs or the cell cycle), and a batch can occupy a whole PC if left untreated.

### 8.5 The nearest-neighbour graph

Modern clustering and 2D maps do not work on coordinates directly but on a graph: each cell is a node connected to its $k$ nearest cells in PCA space (the **kNN graph**, $k$ usually 15–30). The graph is often made more robust by weighting edges by shared neighbours (**shared nearest neighbour**, SNN): two cells whose neighbour sets overlap strongly (high Jaccard index) are strongly connected. Why a graph? In many dimensions absolute distances are unreliable, but the ranking of nearest neighbours is more stable; and a sparse graph allows computation on millions of cells.

### 8.6 Graph clustering

The task is to split the nodes into communities whose internal edges are denser than chance. The standard measure is **modularity**:

$$
Q = \frac{1}{2m} \sum_{i,j} \left[ A_{ij} - \gamma \frac{k_i k_j}{2m} \right] \delta(c_i, c_j) = \sum_c \left[ \frac{L_c}{m} - \gamma \left( \frac{d_c}{2m} \right)^2 \right], \tag{5}
$$

where $A_{ij}$ is the edge weight, $k_i$ the degree of node $i$, $m$ the total number of edges, $L_c$ the number of edges inside community $c$, $d_c$ the total degree of the nodes in $c$, and $\gamma$ the **resolution** parameter. The first term is the fraction of edges inside communities; the second is the fraction expected if edges were wired at random according to the degrees.

> **Worked example: the modularity of two triangles**
>
> A graph consists of two triangles (nodes 1-2-3 and 4-5-6) joined by the edge 3–4. The total number of edges is $m = 7$. Consider splitting it into two communities, one per triangle. Each community has $L_c = 3$ internal edges and total degree $d_c = 2 + 2 + 3 = 7$. With $\gamma = 1$:
>
> $$Q = 2 \times \left[ \frac{3}{7} - \left( \frac{7}{14} \right)^2 \right] = 2 \times (0.429 - 0.250) = 0.357.$$
>
> Putting all six nodes in one community gives $Q = 7/7 - 1 = 0$. The split into two triangles is better, as intuition says.

Increasing $\gamma$ penalises large communities more and gives more, smaller clusters; decreasing it gives fewer, larger clusters. The **Louvain** algorithm optimises $Q$ by moving nodes to neighbouring communities and then merging communities into super-nodes; **Leiden** ([Traag et al. 2019](https://doi.org/10.1038/s41598-019-41695-z)) adds a refinement step that guarantees every community is connected, fixing a known flaw of Louvain, and is the current default.

> **Caution: there is no "correct" number of clusters**
>
> Resolution is a dial, not a parameter estimated from the data. The same dataset can be valid at 8 clusters (major lineages) or 40 (subtypes and states). Three checks are worth doing: are clusters stable when the seed, $k$ and the number of PCs change; does each cluster have clear marker genes; and is any cluster just one donor or one batch? A cluster without markers that appears at only one resolution is a sign of over-splitting.

### 8.7 2D maps: t-SNE and UMAP

To look at the data, cells must be placed in the plane so that neighbours in PCA space remain neighbours in the picture.

**t-SNE** turns distances in the original space into probabilities "$j$ is a neighbour of $i$" using a Gaussian kernel with a per-point width (controlled by the **perplexity**, roughly the effective number of neighbours, usually about 30), does the same in the plane with a heavy-tailed Student-$t$ kernel, and moves the points to minimise the Kullback–Leibler divergence between the two sets of probabilities, $\mathrm{KL}(P \,\|\, Q) = \sum_{i \ne j} p_{ij} \log \frac{p_{ij}}{q_{ij}}$. This objective heavily penalises placing two nearby points far apart, but barely penalises placing two distant points close together, so local structure is preserved while distances between clusters carry no meaning.

**UMAP** builds a weighted neighbour graph in the original space and finds the 2D layout whose corresponding graph is most similar under cross-entropy. Its two main parameters are `n_neighbors` (small values emphasise local structure, large values keep more global structure) and `min_dist` (how tightly clusters pack in the picture). UMAP is faster and usually preserves global layout slightly better than t-SNE ([Becht et al. 2019](https://doi.org/10.1038/nbt.4314)), which made it the default.

> **Caution: UMAP is an illustration, not data**
>
> Chari and Pachter measured the distortion of 2D maps and showed that distances between points and the sizes and densities of clusters on UMAP and t-SNE are heavily distorted relative to the original space ([Chari & Pachter 2023](https://doi.org/10.1371/journal.pcbi.1011288)). Safe rules: do not read the distance between two clusters on a UMAP as biological similarity; do not cluster on UMAP coordinates; do not infer a "trajectory" because two clusters are joined by a band of points in the picture; and check every conclusion with a quantity computed in PCA space or on the expression matrix.

```python
import scanpy as sc

adata.layers["counts"] = adata.X.copy()            # keep raw counts for DE later
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=2000, flavor="seurat_v3",
                            layer="counts", batch_key="sample")
sc.pp.pca(adata, n_comps=50, mask_var="highly_variable")
sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30)   # kNN graph in PCA space
sc.tl.leiden(adata, resolution=1.0, flavor="igraph", n_iterations=2)
sc.tl.umap(adata)                                  # for looking only
sc.pl.umap(adata, color=["leiden", "sample", "total_counts", "pct_counts_mt"])
```

For millions of cells, the options are on-disk computation (BPCells in Seurat v5), representative subsampling ("sketching") or GPU computation (rapids-singlecell).

## 9. From clusters to biology

After Section 8 we have clusters and a map. This section answers the questions biologists actually ask: what are these cells, which genes differ between disease and control, does composition change, can samples be combined, and where are the cells heading? It is also where most of the field's statistical errors are concentrated.

### 9.1 Two different questions about differential expression

**Cluster markers.** Question: which genes distinguish this cluster from the rest? The usual tool is a Wilcoxon or $t$-test for each gene between cells inside and outside the cluster, and the result is used to name clusters. The p-values here have no strict statistical meaning: the clusters were defined from these genes and are then tested on the same genes (**double dipping**), so p-values are systematically inflated. Treat marker lists as descriptive, rank them by effect size, and for rigorous inference use data-splitting approaches such as count splitting ([Neufeld et al. 2024](https://doi.org/10.1093/biostatistics/kxac047)).

**Differential expression between conditions within a cell type.** Question: within T cells, which genes differ between patients and healthy donors? This is a population-level inference, and the replicate is the donor.

#### Pseudoreplication

If each cell enters the test as an independent observation, the sample size is inflated thousands of times. Cells from one person resemble each other more than cells from two different people (same genetic background, same environment, same processing batch): they are correlated within donor.

> **Worked example: the effective sample size**
>
> Each group has 3 donors with 1,000 T cells each, $N = 6{,}000$ cells in total. Let $\rho$ be the within-donor correlation of a gene's expression and $m$ the number of cells per donor. From the design effect of cluster sampling, the effective sample size is
>
> $$N_{\text{eff}} = \frac{N}{1 + (m - 1)\rho}.$$
>
> With $\rho = 0.05$: $N_{\text{eff}} = 6{,}000 / (1 + 999 \times 0.05) = 6{,}000 / 50.95 \approx 118$. With $\rho = 0.5$: $N_{\text{eff}} \approx 12$. Either way, this is far from the 6,000 that a cell-level Wilcoxon test implicitly assumes, and the real number of donors is only 6. The result is thousands of falsely "significant" genes.

Squair and colleagues showed on real data that cell-level methods produce many false discoveries and favour highly expressed genes, whereas **pseudobulk** methods come much closer to the truth ([Squair et al. 2021](https://doi.org/10.1038/s41467-021-25960-2)). Pseudobulk is simple: for each cell type, sum the counts of all cells from the same donor into one column, giving a gene × donor matrix, and analyse it with familiar bulk RNA-seq tools (edgeR ([Robinson et al. 2010](https://doi.org/10.1093/bioinformatics/btp616)), DESeq2 ([Love et al. 2014](https://doi.org/10.1186/s13059-014-0550-8)), limma-voom) with a design that includes covariates. The alternative is a mixed model with a random effect for donor (MAST with random effects, NEBULA), which keeps cell-level information at a higher computational cost ([Zimmerman et al. 2021](https://doi.org/10.1038/s41467-021-21038-1)).

```python
import scanpy as sc
pb = sc.get.aggregate(adata, by=["donor", "cell_type"], func="sum", layer="counts")
# pb.layers["sum"]: one row per (donor, cell_type); export one cell type at a time to R

# R, for one cell type: counts = gene x donor matrix, meta = donor table
# y <- edgeR::DGEList(counts, group = meta$condition)
# y <- y[edgeR::filterByExpr(y), , keep.lib.sizes = FALSE]
# y <- edgeR::calcNormFactors(y)
# design <- model.matrix(~ batch + sex + condition, meta)
# fit <- edgeR::glmQLFit(edgeR::estimateDisp(y, design), design)
# res <- edgeR::topTags(edgeR::glmQLFTest(fit, coef = "conditiondisease"), n = Inf)
```

> **Bridge from statistical genetics: the same mistake under another name**
>
> Pseudoreplication is a sibling of ignoring relatedness in GWAS: treating correlated observations as independent underestimates the variance of estimates and inflates test statistics. The two remedies are also parallel: aggregate to the independent unit (pseudobulk, like family-level analysis) or model the correlation with a random effect (a mixed model, like an LMM with a kinship matrix). And as in GWAS, after testing thousands of genes across many cell types, correct for multiple testing across all of them.

### 9.2 Differential abundance

Question: does the proportion of a cell type change between two groups? The trap is that the data are **compositional**: proportions sum to 1, so when one type increases, the others must decrease in proportion.

> **Worked example: a proportional decrease without a numerical decrease**
>
> A control sample has 500 type A cells and 500 type B cells (50% : 50%). In the disease sample, type A proliferates to 1,500 while type B stays at 500 (75% : 25%). The proportion of B "halves" although its absolute number is unchanged. scRNA-seq measures only proportions, because the number of cells captured per sample is set by the experiment.

**scCODA** ([Büttner et al. 2021](https://doi.org/10.1038/s41467-021-27150-6)) models this structure directly with a Bayesian Dirichlet-multinomial model and requires a reference cell type assumed to be unchanged. **Milo** ([Dann et al. 2022](https://doi.org/10.1038/s41587-021-01033-z)) avoids dependence on cluster boundaries: it defines overlapping neighbourhoods on the kNN graph, counts the cells of each sample in each neighbourhood, and tests with an NB model in which the donor is the replicate. Both need enough donors per group; with three donors per group only very large changes are detectable.

### 9.3 Annotation: naming clusters

Three approaches, usually combined:

- **Manually by markers.** Compare each cluster's markers with known biology (*CD3E* for T cells, *MS4A1* for B cells, *COL1A1* for fibroblasts). Slow, but the final check.
- **Reference-based.** Transfer labels from an annotated atlas to the new data. **SingleR** ([Aran et al. 2019](https://doi.org/10.1038/s41590-018-0276-y)) correlates each cell's profile with reference profiles; **Azimuth** and Seurat label transfer find "anchors" between datasets; **CellTypist** ([Domínguez Conde et al. 2022](https://doi.org/10.1126/science.abl5197)) uses pretrained logistic regression models; **scANVI** does this within a deep generative model (Section 9.5). The result is only as good as the reference: a cell type missing from the reference is forced into the nearest type.
- **With a language model.** Give a cluster's marker list to an LLM and ask for the cell type; Hou and Ji reported high agreement with manual annotation across many tissues ([Hou & Ji 2024](https://doi.org/10.1038/s41592-024-02235-4)). Use it as a quick suggestion and always check against markers.

Annotate hierarchically (major lineages first, subtypes second), use Cell Ontology names where possible, and accept an "unresolved" label rather than forcing a name.

### 9.4 Integration and batch correction

When several samples are combined, cells often separate by sample or batch instead of by cell type. Integration finds a shared representation in which cells of the same type from different batches lie together. Classical methods:

- **Mutual nearest neighbours (MNN)** ([Haghverdi et al. 2018](https://doi.org/10.1038/nbt.4091)): find pairs of cells in two batches that are each other's nearest neighbours, treat each pair as the same biological state, and use their differences as correction vectors.
- **Seurat anchors** (CCA or RPCA) ([Stuart et al. 2019](https://doi.org/10.1016/j.cell.2019.05.031)): extend the MNN idea in a shared space and score the reliability of each anchor.
- **Harmony** ([Korsunsky et al. 2019](https://doi.org/10.1038/s41592-019-0619-0)): works entirely in PCA space and iterates two steps. Step one soft-clusters the cells (each cell belongs to several clusters with weights), with a penalty that makes each cluster contain cells from every batch. Step two, within each cluster, estimates each batch's offset from the cluster centre and subtracts it from the cells' coordinates in proportion to their membership weights. The steps repeat until convergence. It is fast, has few parameters, and is a sensible default.
- **LIGER** (non-negative matrix factorisation with shared and dataset-specific factors), **Scanorama**, and **BBKNN** (which corrects only the kNN graph).

Evaluating integration requires two opposing groups of metrics: batch mixing and conservation of biology. The scIB benchmark used both ([Luecken et al. 2022](https://doi.org/10.1038/s41592-021-01336-8)): the first group includes kBET, iLISI and graph connectivity; the second includes ARI/NMI against cell-type labels, cLISI and trajectory conservation. Its conclusion was that no method wins everywhere: scANVI, Scanorama and scVI did well on complex tasks with many batches, Harmony on simpler ones.

> **Worked example: LISI measures batch mixing**
>
> The LISI (local inverse Simpson's index) of a cell is $1 / \sum_b p_b^2$, where $p_b$ is the fraction of its neighbours from batch $b$. With two batches: if the neighbours split 50–50, $\mathrm{LISI} = 1 / (0.25 + 0.25) = 2$, perfect mixing. If 90–10, $\mathrm{LISI} = 1 / (0.81 + 0.01) = 1.22$. If all neighbours share one batch, $\mathrm{LISI} = 1$. Computed over batches it is called iLISI (higher is better); computed over cell-type labels it is cLISI (close to 1 is better).

> **Caution: over-correction, and using corrected values for the wrong purpose**
>
> A method can achieve perfect batch mixing by erasing real biological differences, especially when batch partly coincides with condition or when a cell type exists in only one batch. Always check that known cell types remain separate after integration. And the corrected representation is for clustering and visualisation; differential expression must go back to raw counts with batch as a covariate in the model, never be tested on corrected values.

### 9.5 Deep generative models: scVI and its family

The classical pipeline makes separate choices for normalisation, batch correction and dimensionality reduction. **scVI** ([Lopez et al. 2018](https://doi.org/10.1038/s41592-018-0229-2)) replaces them with one probabilistic model, a variational autoencoder (VAE) ([Kingma & Welling 2013](https://doi.org/10.48550/arXiv.1312.6114)) whose likelihood is the negative binomial of Section 8.1 (Figure 21).

{{< figure src="images/scvi.png" caption="**Figure 21.** The scVI architecture. The encoder maps a cell's counts and batch to a distribution over a low-dimensional latent vector z; the decoder maps z and the batch to expression fractions ρ; counts are modelled as negative binomial with mean ℓ·ρ. Training maximises the evidence lower bound (ELBO). draw.io diagram." >}}

The generative model for cell $n$ and gene $g$ is

$$
z_n \sim \mathcal{N}(0, I), \qquad \rho_n = f_{\text{dec}}(z_n, s_n), \qquad x_{ng} \sim \operatorname{NB}(\ell_n \rho_{ng}, \theta_g),
$$

where $z_n$ is a latent vector of 10–30 dimensions, $s_n$ the batch, $\rho_n$ the fractions of the cell's expression assigned to each gene (summing to 1), and $\ell_n$ the library size. Because the batch enters the decoder, $z$ does not need to encode it: the latent space becomes a batch-corrected representation. Since the posterior $p(z \mid x)$ is intractable, an encoder network $q(z \mid x, s)$ approximates it, and training maximises the evidence lower bound:

$$
\log p(x) \ge \mathbb{E}_{q(z \mid x, s)}\left[ \log p(x \mid z, \ell, s) \right] - \mathrm{KL}\left( q(z \mid x, s) \,\|\, \mathcal{N}(0, I) \right).
$$

The first term rewards reconstructing the counts; the second keeps the encoder's distributions close to the prior so that the latent space stays smooth.

> **Worked example: the KL term in one dimension**
>
> For a Gaussian encoder output $\mathcal{N}(\mu, \sigma^2)$ against the prior $\mathcal{N}(0, 1)$, $\mathrm{KL} = \tfrac{1}{2}(\mu^2 + \sigma^2 - 1 - \ln \sigma^2)$. If the encoder outputs $\mu = 0$, $\sigma = 1$, the KL is $\tfrac{1}{2}(0 + 1 - 1 - 0) = 0$: the posterior equals the prior and carries no information about the cell. If $\mu = 1$, $\sigma = 0.5$: $\tfrac{1}{2}(1 + 0.25 - 1 + 1.386) = 0.818$. The KL is the "cost" in nats of storing information about the cell in $z$; the reconstruction term must pay for it.

The same template is extended across tasks in the **scvi-tools** library ([Gayoso et al. 2022](https://doi.org/10.1038/s41587-021-01206-w)): **scANVI** adds cell-type labels for semi-supervised annotation ([Xu et al. 2021](https://doi.org/10.15252/msb.20209620)); **totalVI** models RNA and CITE-seq proteins jointly ([Gayoso et al. 2021](https://doi.org/10.1038/s41592-020-01050-x)); **scArches** maps new data onto a trained reference by fine-tuning only small batch-specific weights ([Lotfollahi et al. 2022](https://doi.org/10.1038/s41587-021-01001-7)); and **DestVI** deconvolves spatial spots. Two cautions remain. Deep models are not automatically better: on simple tasks a well-tuned PCA plus Harmony often matches them. And imputed or "denoised" expression values carry the model's correlation structure, which can create false gene–gene correlations if used as data ([Andrews & Hemberg 2018](https://doi.org/10.12688/f1000research.16613.2)).

### 9.6 Trajectories and RNA velocity

**Pseudotime.** When cells lie along a continuous process (differentiation, activation), they can be ordered along an axis called pseudotime, which measures progress through the process, not real time. **Monocle** ([Trapnell et al. 2014](https://doi.org/10.1038/nbt.2859)) started this line of work; **Slingshot** fits curves through clusters; **DPT** and **Palantir** use diffusion on the graph; **PAGA** summarises connectivity between clusters. Every method needs the user to specify a root, and every method assumes that similarity of expression reflects developmental relationship, an assumption that does not always hold.

**RNA velocity** ([La Manno et al. 2018](https://doi.org/10.1038/s41586-018-0414-6)) tries to infer direction from a static snapshot, using the ratio of unspliced ($u$) to spliced ($s$) RNA of each gene:

$$
\frac{du}{dt} = \alpha - \beta u, \qquad \frac{ds}{dt} = \beta u - \gamma s,
$$

where $\alpha$ is the transcription rate, $\beta$ the splicing rate and $\gamma$ the degradation rate. At steady state $ds/dt = 0$, so $u = (\gamma / \beta) s$: cells at steady state lie on a line in the $(s, u)$ plane. A cell above the line has more unspliced RNA than equilibrium, so the gene is being switched on; a cell below it is switching the gene off.

> **Worked example: the sign of velocity**
>
> Take $\beta = 1$ and $\gamma = 0.5$, estimated from cells at steady state. A cell has $s = 10$, $u = 8$. The equilibrium $u$ is $0.5 \times 10 = 5$. Velocity is $ds/dt = \beta u - \gamma s = 8 - 5 = +3$: mature RNA of this gene is increasing. Another cell with $s = 10$, $u = 2$ has velocity $2 - 5 = -3$: the gene is decreasing.

**scVelo** ([Bergen et al. 2020](https://doi.org/10.1038/s41587-020-0591-3)) drops the steady-state assumption by fitting the full kinetics of each gene; **CellRank** ([Lange et al. 2022](https://doi.org/10.1038/s41592-021-01346-6)) combines velocity with cell–cell similarity into a Markov chain to estimate fate probabilities. With several time points, Waddington-OT connects them by optimal transport ([Schiebinger et al. 2019](https://doi.org/10.1016/j.cell.2019.01.006)).

Velocity is one of the most over-interpreted analyses. Its assumptions (constant rates across cells, both induction and repression phases observed, correct counting of intronic reads) are often violated, and arrows projected on a UMAP inherit all of the UMAP's distortions. Treat velocity as a hypothesis to be checked against known biology, time-course data or lineage tracing.

### 9.7 Regulatory networks, cell–cell communication and copy number

**Gene regulatory networks.** **SCENIC** ([Aibar et al. 2017](https://doi.org/10.1038/nmeth.4463)) works in three steps: find genes co-expressed with each transcription factor; keep those with the factor's binding motif in their regulatory region (a **regulon**); and score each regulon's activity in each cell. The motif filter is what distinguishes it from a plain correlation analysis.

**Cell–cell communication.** Given a database of ligand–receptor pairs, these tools ask whether cluster A expresses a ligand and cluster B its receptor more than expected by chance. **CellPhoneDB** ([Efremova et al. 2020](https://doi.org/10.1038/s41596-020-0292-x)) uses a permutation test on cluster labels; **CellChat** ([Jin et al. 2021](https://doi.org/10.1038/s41467-021-21246-9)) models the interaction by mass action and aggregates by pathway; **NicheNet** ([Browaeys et al. 2020](https://doi.org/10.1038/s41592-019-0667-5)) goes a step further and asks which ligands best explain the target genes changing in the receiving cells; **LIANA** ([Dimitrov et al. 2022](https://doi.org/10.1038/s41467-022-30755-0)) runs several methods and takes a consensus. Three shared limitations: mRNA is not protein; expression of a ligand and its receptor does not prove signalling; and scRNA-seq does not know whether the two cells are near each other. The last limitation is why spatially constrained methods exist (Section 10.8).

**Copy number from expression.** In tumours, malignant cells often carry large chromosomal gains or losses. **inferCNV** and **CopyKAT** compute moving averages of expression along chromosomes relative to normal reference cells: a long stretch of uniformly lower expression suggests a deletion. This is the usual way to separate malignant cells from normal epithelium.

> **Bridge from statistical genetics: Numbat calls copy number with haplotypes**
>
> **Numbat** ([Gao et al. 2023](https://doi.org/10.1038/s41587-022-01468-y)) adds allelic signal to copy-number calling: if a chromosome segment loses one copy, the heterozygous SNPs in that segment become strongly imbalanced towards one haplotype. Because each cell has only a few reads per SNP, Numbat phases SNPs with a population reference panel and sums the signal along haplotypes. Phasing and imputation skills apply directly here.

## 10. Analysis of spatial data

Spatial data inherit all the tools of scRNA-seq and add three new things: coordinates, images and boundaries. This section follows Figure 22: the upper part differs by platform (how to obtain clean measurement units with cell-type labels), the lower part is shared (spatially variable genes, tissue domains, neighbourhoods, cell–cell communication).

{{< figure src="images/spatial-pipeline.png" caption="**Figure 22.** Analysis workflows for three kinds of spatial data and the shared steps. draw.io diagram." >}}

### 10.1 Data structures

A spatial experiment consists of several kinds of object in one coordinate system: **images** (H&E, DAPI, fluorescence channels, at several resolutions), raster **labels** (each pixel carries a cell label), **points** (single transcripts with coordinates and gene names), **shapes** (cell polygons, spot circles, grid squares) and **tables** (the unit × gene matrix as AnnData, with annotations). **SpatialData** ([Marconato et al. 2025](https://doi.org/10.1038/s41592-024-02212-x)) from scverse holds all five in one on-disk Zarr object with the coordinate transformations between them, and has readers for most platforms. **Squidpy** ([Palla et al. 2022](https://doi.org/10.1038/s41592-021-01358-2)) provides analyses on the spatial graph. In R, Seurat, Giotto and SpatialExperiment play the same roles.

The central concept of every analysis is the **spatial graph**: each unit is a node connected to the units near it in the tissue. For Visium these are the 6 adjacent spots on the hexagonal lattice; for cell-level data, the usual choices are Delaunay triangulation, the $k$ nearest neighbours, or all cells within a radius. This graph differs from the kNN graph of Section 8.5: there, neighbours are cells with similar expression; here, cells close in position. Many spatial methods are, in essence, ways of combining the two graphs.

### 10.2 QC and normalisation specific to spatial data

**Visium.** Keep spots under tissue; remove spots with too few UMIs or genes (MAD thresholds as in Section 7.5); look at the distribution of total UMIs on the image to find detached or folded tissue. A specific artefact is **spot swapping**: lateral RNA diffusion makes spots outside the tissue receive counts, and very highly expressed genes "bleed" into neighbouring regions; **SpotClean** ([Ni et al. 2022](https://doi.org/10.1038/s41467-022-30587-y)) models and corrects it.

**Xenium and imaging data in general.** Check the fraction of transcripts with $Q \ge 20$, the counts on negative controls, the fraction of transcripts not assigned to any cell, and the distributions of transcripts per cell and of cell area. Remove "cells" with too few transcripts (the threshold depends on panel and tissue) or abnormal area (debris or merged cells), and map these metrics on the tissue to detect errors tied to individual fields of view.

**Normalisation.** In scRNA-seq, dividing by total counts is reasonable because the total mostly reflects technical factors. In spatial data this is less certain. The total count of a Visium spot depends on how many cells lie under it. The total count of a Xenium cell depends on whether the panel contains many genes of that cell's type, and on how much of the cell's volume lies in the section. The two common choices are normalisation by total counts (convenient for clustering) and by cell area; there is no consensus. The practical advice: use total-count normalisation for clustering and labelling, and when comparing expression between cell types or regions, check that the conclusion holds under both.

### 10.3 Cell segmentation

**Image-based.** The classical approach thresholds the nuclear channel, splits touching nuclei by watershed, and expands the boundaries. Deep-learning models have replaced this: **Cellpose** ([Stringer et al. 2021](https://doi.org/10.1038/s41592-020-01018-x)) predicts a vector field pointing to cell centres and groups pixels by following the flow, and generalises well across image types; **StarDist** represents each nucleus as a star-convex polygon; **Mesmer** ([Greenwald et al. 2022](https://doi.org/10.1038/s41587-021-01094-0)) was trained on the TissueNet collection of tissue images. Newer versions build on the Segment Anything foundation model.

**Using the transcripts themselves.** Images are not the only source of information: transcripts from one cell lie close together and have a consistent gene composition. **Baysor** ([Petukhov et al. 2022](https://doi.org/10.1038/s41587-021-01044-w)) models each cell as a component of a mixture model over (position, gene), optionally with the image as a prior. **ProSeg** and **BIDCell** follow similar ideas with other models. These methods usually reduce misassigned transcripts clearly compared with plain nuclear expansion.

**No segmentation.** Another route skips cells and analyses transcript density directly on a fine pixel grid (SSAM, FICTURE), useful when cell boundaries cannot be determined reliably.

> **Worked example: measuring misassignment with mutually exclusive markers**
>
> *PTPRC* (CD45) is expressed only in immune cells and *EPCAM* only in epithelial cells. In a tumour sample, take the cells labelled as T cells and count: 20,000 T cells, of which 2,400 have at least 2 *EPCAM* transcripts. This 12% is not biology; it measures how many transcripts of adjacent epithelial cells were assigned to T cells. Rerunning with another segmentation method and seeing the fraction fall to 3% is direct evidence that segmentation improved. This measurement needs no ground truth and should be done for every imaging dataset. (The numbers are made up for illustration.)

### 10.4 Spatially variable genes

A **spatially variable gene** (SVG) is a gene whose expression is not randomly distributed across the tissue. The classical statistic is Moran's $I$:

$$
I = \frac{N}{W} \cdot \frac{\sum_i \sum_j w_{ij} z_i z_j}{\sum_i z_i^2}, \qquad z_i = x_i - \bar{x}, \quad W = \sum_i \sum_j w_{ij}, \tag{6}
$$

with $w_{ij} = 1$ if $i$ and $j$ are neighbours on the spatial graph and 0 otherwise. $I$ is a correlation between the value at a location and the values at its neighbours: positive when similar values cluster together, negative when high and low alternate, and approximately $-1/(N - 1)$ when there is no structure.

> **Worked example: Moran's I on a 3 × 3 grid**
>
> On a 3 × 3 grid, the left column has value 1 and the other two columns 0; neighbours share an edge. $N = 9$, $\bar{x} = 3/9 = 1/3$. So $z = 2/3$ in the three left cells and $z = -1/3$ in the other six; $\sum z_i^2 = 3 \times \frac{4}{9} + 6 \times \frac{1}{9} = 2$.
>
> The grid has 12 edges (6 vertical, 6 horizontal), each counted in both directions, so $W = 24$. Products $z_i z_j$ by group of edges:
>
> - 2 vertical edges in the left column: $\frac{2}{3} \cdot \frac{2}{3} = \frac{4}{9}$ each, total $\frac{8}{9}$;
> - 4 vertical edges in the other two columns: $\frac{1}{9}$ each, total $\frac{4}{9}$;
> - 3 horizontal edges between the left and middle columns: $\frac{2}{3} \cdot (-\frac{1}{3}) = -\frac{2}{9}$ each, total $-\frac{6}{9}$;
> - 3 horizontal edges between the middle and right columns: $\frac{1}{9}$ each, total $\frac{3}{9}$.
>
> The sum over the 12 edges is $\frac{8 + 4 - 6 + 3}{9} = 1$; counting both directions gives 2. So $I = \frac{9}{24} \times \frac{2}{2} = 0.375$, well above the value expected without structure, $-1/8 = -0.125$: the gene has positive spatial autocorrelation. Figure 23 shows three more patterns.

{{< figure src="images/moran.png" caption="**Figure 23.** Moran's I for four patterns on a grid, with edge-sharing neighbours. **a**, the worked example in the text. **b**, two blocks give a large positive I. **c**, a checkerboard gives I = −1. **d**, a random pattern gives I close to the expected value −1/(N−1). I computed with equation (6)." >}}

The significance of $I$ is usually assessed by permutation: shuffle the values across locations many times and see where the observed $I$ falls in the resulting distribution. Model-based methods go further. **SpatialDE** ([Svensson et al. 2018](https://doi.org/10.1038/nmeth.4636)) models a gene's expression with a Gaussian process, $y \sim \mathcal{N}(\mu \mathbf{1}, \sigma_s^2 K + \sigma_n^2 I)$, where $K$ is a kernel matrix computed from distances between locations; a gene is an SVG if the spatial component $\sigma_s^2$ is significantly non-zero. **SPARK** ([Sun et al. 2020](https://doi.org/10.1038/s41592-019-0701-7)) works directly on counts with several kernels; **SPARK-X** is a non-parametric version that scales to hundreds of thousands of locations; **nnSVG** ([Weber et al. 2023](https://doi.org/10.1038/s41467-023-39748-z)) uses nearest-neighbour Gaussian processes to keep the model while remaining scalable.

> **Caution: SVGs are often just cell-type markers**
>
> If T cells cluster in one region, every T-cell marker is an SVG. A raw SVG list therefore largely repeats the marker list. The more valuable question is: *within one cell type*, which genes change with position? That requires testing SVGs within each type, or including cell-type composition in the model. SVG benchmarks also disagree on the best method, so for an important question run two methods and take the intersection.

> **Bridge from statistical genetics: spatial autocorrelation and LD**
>
> Nearby spots are correlated, just as nearby variants are in LD. The consequences are the same too: the effective number of independent observations is smaller than the number of spots, and a test that treats spots as independent gives p-values that are too small. When two tissue regions are compared within one section, thousands of spots are not thousands of replicates; the replicate is still the section from a different patient.

### 10.5 Tissue domains and niches

Clustering by expression groups units with similar profiles wherever they are. A **spatial domain** is a contiguous tissue region with consistent composition and expression (cortical layers, tumour, stroma); a **niche** is a recurring microenvironment around a cell. Domain-finding methods add positional information to clustering in four ways:

- **A spatial prior.** **BayesSpace** ([Zhao et al. 2021](https://doi.org/10.1038/s41587-021-00935-2)) places a Potts-type prior that encourages adjacent spots to share a label, and can split each Visium spot into sub-spots to increase resolution.
- **Graph neural networks.** **SpaGCN**, **STAGATE** ([Dong & Zhang 2022](https://doi.org/10.1038/s41467-022-29439-6)) and **GraphST** learn a representation of each spot by passing messages along the spatial graph.
- **Neighbourhood-augmented features.** **BANKSY** ([Singhal et al. 2024](https://doi.org/10.1038/s41588-024-01664-3)) appends the mean expression of each cell's neighbours to its own expression vector with a weight $\lambda$: small $\lambda$ (about 0.2) gives results close to cell typing, large $\lambda$ (about 0.8) gives domains. PCA and Leiden then run as usual. **CellCharter** ([Varrone et al. 2024](https://doi.org/10.1038/s41588-023-01588-4)) aggregates features over several rings of neighbours and clusters with a Gaussian mixture model, scaling to millions of cells.
- **By cell composition.** With cell-type labels, describe each cell by the proportions of cell types in its neighbourhood and cluster these vectors; this is the most direct definition of a niche.

With cell-type labels and a spatial graph, neighbourhood measures are easy to compute. **Neighbourhood enrichment** counts edges between type A and type B and compares the count with its distribution under label permutation, giving a z-score: positive means the two types are adjacent more often than chance. **Co-occurrence** and Ripley's functions measure the same thing as a function of distance.

```python
import squidpy as sq

# Cell-level data: Delaunay triangulation. Visium: coord_type="grid", n_neighs=6
sq.gr.spatial_neighbors(adata, coord_type="generic", delaunay=True)

sq.gr.spatial_autocorr(adata, mode="moran", n_perms=100)   # results in adata.uns["moranI"]
sq.gr.nhood_enrichment(adata, cluster_key="cell_type")     # z-scores between type pairs
sq.gr.co_occurrence(adata, cluster_key="cell_type")
sq.pl.nhood_enrichment(adata, cluster_key="cell_type")
```

### 10.6 Deconvolution of spot-based data

Each Visium spot is a small bulk sample. Equation (1) becomes the model of the problem: the expected count of gene $g$ at spot $s$ is a non-negative linear combination of reference profiles,

$$
\mathbb{E}[y_{sg}] = m_s \sum_k \beta_{sk} \mu_{kg}, \qquad \beta_{sk} \ge 0, \tag{7}
$$

with $\mu_{kg}$ the profile of cell type $k$ learned from scRNA-seq, $\beta_{sk}$ the contribution of type $k$ at spot $s$ (the unknown), and $m_s$ a spot-specific scale factor. Figure 24 illustrates the idea.

{{< figure src="images/deconvolution.jpg" caption="**Figure 24.** Deconvolution: reference profiles from scRNA-seq (left), the mixed profile observed at a spot (middle), and the estimated cell-type proportions per spot (right). Created in BioRender." >}}

> **Worked example: deconvolution with two cell types and two genes**
>
> Reference profiles (expected counts per cell) for two genes: T cell $= (10, 1)$, B cell $= (1, 10)$. A spot has observed counts $(6, 5)$. Find $a, b \ge 0$ with $a(10, 1) + b(1, 10) = (6, 5)$:
>
> $$10a + b = 6, \qquad a + 10b = 5.$$
>
> From the first equation $b = 6 - 10a$; substituting into the second, $a + 60 - 100a = 5$, so $a = 55/99 = 0.556$ and $b = 0.444$. Normalised to sum to 1, the spot is about 56% T cells and 44% B cells. With 20,000 genes and dozens of cell types, the problem becomes an overdetermined non-negative regression, and the methods differ in the noise model placed on top of it.

- **RCTD** ([Cable et al. 2022b](https://doi.org/10.1038/s41587-021-00830-w)): a Poisson likelihood with log-normal noise and a per-gene term absorbing differences between the spatial platform and the reference platform. Its "doublet" mode restricts each unit to one or two types, which suits small units.
- **cell2location** ([Kleshchevnikov et al. 2022](https://doi.org/10.1038/s41587-021-01139-4)): a hierarchical Bayesian model with an NB likelihood that estimates absolute cell numbers of each type per spot, sharing information across spots and sections.
- **CARD** ([Ma & Zhou 2022](https://doi.org/10.1038/s41587-022-01273-7)): adds a conditional autoregressive prior so that adjacent spots have similar compositions.
- **Tangram** ([Biancalani et al. 2021](https://doi.org/10.1038/s41592-021-01264-7)): instead of estimating proportions, learns a mapping of each scRNA-seq cell to locations such that the reconstructed expression matches the measured expression.
- **STdeconvolve**: reference-free, uses a topic model (LDA) to find "topics" corresponding to cell types.
- **DestVI**: a deep generative model estimating both proportions and continuous states within each type.

In the benchmark of Li and colleagues across many datasets, cell2location, SpatialDWLS and RCTD were in the top group for estimating composition, whereas Tangram, gimVI and SpaGE were in the top group for predicting the spatial distribution of transcripts ([Li et al. 2022](https://doi.org/10.1038/s41592-022-01480-9)). More important than the choice of method is the quality of the reference: it must come from the same tissue, contain every cell type present in the section, and be annotated at the level of detail the spatial data can resolve. A type missing from the reference does not disappear; its signal is wrongly distributed among the types that are present.

```r
library(spacexr)
ref   <- Reference(sc_counts, cell_types, nUMI_sc)     # scRNA-seq reference
query <- SpatialRNA(coords, st_counts, nUMI_st)        # spot x gene + coordinates
rctd  <- create.RCTD(query, ref, max_cores = 8)
rctd  <- run.RCTD(rctd, doublet_mode = "full")         # "doublet" for small units
weights <- normalize_weights(rctd@results$weights)     # spot x cell type, rows sum to 1
```

### 10.7 Integration with scRNA-seq and alignment of sections

**Labelling cell-level data.** For Xenium or segmented Visium HD, each unit is a cell, so label transfer as in Section 9.3 works, with the reference restricted to panel genes. Because each cell has few transcripts, label at a coarse level first; and because segmentation is imperfect, methods that allow a unit to carry two types (RCTD doublet mode) often give cleaner results.

**Predicting genes not in the panel.** Tangram, gimVI or SpaGE can "fill in" unmeasured genes by borrowing from scRNA-seq. The result is a model prediction carrying the correlation structure of the reference, not of the tissue at hand; it should not be used as measured data to test hypotheses.

**Aligning sections.** To compare two adjacent sections or two platforms, they must be brought into one coordinate system. **PASTE** ([Zeira et al. 2022](https://doi.org/10.1038/s41592-022-01459-6)) uses optimal transport combining expression similarity and spatial distance; **STalign** ([Clifton et al. 2023](https://doi.org/10.1038/s41467-023-43915-7)) aligns by smooth deformation of density images and handles non-linear stretching of tissue. Aligning many consecutive sections is the first step towards 3D models.

### 10.8 Spatially constrained communication and comparisons between conditions

With coordinates, ligand–receptor analysis can require sender and receiver cells to be close enough. **COMMOT** ([Cang et al. 2023](https://doi.org/10.1038/s41592-022-01728-4)) uses optimal transport with a distance limit to distribute signal from where the ligand is to where the receptor is, accounting for competition between pairs. Other approaches model the receiving cell's expression as a function of its neighbourhood composition (NCEM, MISTy).

When the question is a difference between conditions, every principle of Section 9 still holds, with one more layer: comparisons should be made within the same cell type and the same kind of tissue region. **C-SIDE** ([Cable et al. 2022a](https://doi.org/10.1038/s41592-022-01575-3)) tests cell-type-specific differential expression in spot-based data while accounting for mixing; a more general approach is pseudobulk by (sample, region, cell type) followed by bulk tools. In every case, the replicate is the patient or the section, never the spot or the cell.

## 11. Ten common mistakes

1. **Batch confounded with condition.** It cannot be fixed afterwards.
2. **Pseudoreplication.** Testing differential expression with cells or spots as replicates.
3. **Double dipping.** Treating p-values of cluster markers as evidence.
4. **Reading UMAP as data.** Interpreting distances and cluster sizes on a 2D map.
5. **Over-correction.** Integration that erases real biology, and testing on corrected values.
6. **Ignoring ambient RNA and doublets.** False markers and "hybrid" cell types.
7. **Copying QC thresholds.** Removing cells with physiologically high %mt or little RNA.
8. **Treating a Visium spot as a cell.** Forgetting that spots are mixtures and that 73% of the tissue is unmeasured.
9. **Not checking segmentation.** Mutually exclusive markers in one cell are the warning sign.
10. **No baseline.** Not comparing a sophisticated method or foundation model with PCA plus Harmony, or with a linear model.

## 12. Check your understanding

Try each question before opening the answer.

1. With $\lambda = 0.05$ cells per droplet, what fraction of droplets is empty, and what is the multiplet rate among occupied droplets?
<details><summary>Answer</summary>

$e^{-0.05} = 0.9512$, so 95.1% of droplets are empty. One cell: $0.05 \times 0.9512 = 0.0476$; two or more: $1 - 0.9512 - 0.0476 = 0.0012$. Multiplet rate among occupied droplets: $0.0012 / 0.0488 \approx 2.5\%$, close to $\lambda/2$.
</details>

2. A library has 500 million valid reads and 150 million distinct (barcode, UMI, gene) combinations. What is the sequencing saturation, and should you sequence deeper or add cells?
<details><summary>Answer</summary>

Saturation $= 1 - 150/500 = 0.70$. Only about 3 of every 10 extra reads would find a new molecule; for more information, adding cells is usually the better use of budget.
</details>

3. UMI A has 12 reads; UMI B, one base away, has 7 reads. How many molecules does the directional rule count?
<details><summary>Answer</summary>

$2 \times 7 - 1 = 13 > 12$, so B is not merged into A: 2 molecules.
</details>

4. A Visium HD FFPE sample covers 45% of the capture area. About how many read pairs does it need? How many 16 µm bins fit in a 6.5 mm capture area?
<details><summary>Answer</summary>

$275 \times 0.45 \approx 124$ million read pairs. $6{,}500 / 16 \approx 406$, so about $406^2 \approx 165{,}000$ bins of 16 µm, each made of $8 \times 8 = 64$ squares of 2 µm.
</details>

5. A Xenium transcript has $Q = 13$. What is its decoding error probability?
<details><summary>Answer</summary>

$10^{-1.3} \approx 0.05$, i.e. 5%, five times the 1% error allowed at the default threshold $Q = 20$.
</details>

6. How far apart are the codewords `1100 1100 0000 0000` and `1100 0011 0000 0000`? If the read word is `1100 0100 0000 0000`, which codeword is it assigned to?
<details><summary>Answer</summary>

They differ at bits 5, 6, 7 and 8: distance 4. The read word has bits 1, 2 and 6 on; it is 1 bit from the first codeword (bit 5 missing) and 3 bits from the second (bit 6 extra, bits 7 and 8 missing), so it is assigned to the first.
</details>

7. In the ambient profile, 2% of UMIs are *INS*. An endothelial cluster (which does not express *INS*) has 0.3% *INS* UMIs. Estimate the contamination fraction.
<details><summary>Answer</summary>

$\rho \times 2\% = 0.3\%$, so $\rho = 15\%$.
</details>

8. %mt values of five cells are 2, 3, 3, 4 and 20. Compute the median, the MAD and the cells beyond 3 MADs.
<details><summary>Answer</summary>

Median 3; absolute deviations 1, 0, 0, 1, 17; sorted 0, 0, 1, 1, 17; MAD = 1. The upper threshold is $3 + 3 \times 1 = 6$, so the cell with 20% is flagged.
</details>

9. A cell has 5,000 UMIs; gene $g$ has $p_g = 0.0004$ and an observed count of 0. Compute the Pearson residual with $\theta = 100$.
<details><summary>Answer</summary>

$\mu = 5{,}000 \times 0.0004 = 2$; variance $2 + 4/100 = 2.04$; standard deviation 1.43; $r = (0 - 2)/1.43 \approx -1.40$.
</details>

10. Two squares (4 nodes and 4 edges each) are joined by one edge. Compute the modularity of the split into the two squares with $\gamma = 1$.
<details><summary>Answer</summary>

$m = 9$. Each square has $L_c = 4$ and $d_c = 2 + 2 + 2 + 3 = 9$. $Q = 2 \times [4/9 - (9/18)^2] = 2 \times (0.444 - 0.25) = 0.389$.
</details>

11. Each group has 5 donors with 400 cells each, and $\rho = 0.1$. What is the effective sample size across both groups?
<details><summary>Answer</summary>

$N = 4{,}000$, $m = 400$: $N_{\text{eff}} = 4{,}000 / (1 + 399 \times 0.1) = 4{,}000 / 40.9 \approx 98$, against 10 real donors.
</details>

12. A cell's neighbours are 60% batch 1, 30% batch 2 and 10% batch 3. What is its LISI, and what is the maximum possible?
<details><summary>Answer</summary>

$1 / (0.36 + 0.09 + 0.01) = 1/0.46 \approx 2.17$. The maximum with three batches is 3.
</details>

13. With $\beta = 1$ and $\gamma = 0.25$, a cell has $s = 20$ and $u = 3$. Is the gene being switched on or off?
<details><summary>Answer</summary>

Equilibrium $u = 0.25 \times 20 = 5$; velocity $= 3 - 5 = -2$: the gene is being switched off.
</details>

14. On a 2 × 2 grid with values (1, 0) in the top row and (0, 1) in the bottom row, edge-sharing neighbours, compute Moran's I.
<details><summary>Answer</summary>

$\bar{x} = 0.5$, $z = \pm 0.5$, $\sum z^2 = 1$. All 4 edges join a 1 and a 0, each product $-0.25$; both directions give a sum of $-2$ with $W = 8$. $I = (4/8) \times (-2/1) = -1$: perfect alternation, like a checkerboard.
</details>

15. Reference profiles are type A $= (8, 2)$ and type B $= (2, 8)$; a spot has $(5, 5)$. What are the proportions?
<details><summary>Answer</summary>

$8a + 2b = 5$ and $2a + 8b = 5$ give $a = b = 0.5$: 50% each.
</details>

16. A tissue region has 25 µm hepatocytes. How many 2 µm squares and 8 µm bins does one hepatocyte cover?
<details><summary>Answer</summary>

Area $\pi \times 12.5^2 \approx 491$ µm²: about 123 squares of 2 µm and about 7.7 bins of 8 µm.
</details>

## References

Papers were checked against their OpenAlex records (DOI, title, authors). They are summarised here from abstracts, bibliographic records and vendor documentation rather than read in full (marked †); check exact numbers against the original before reusing them. Vendor specifications are not independent benchmarks. Web sources accessed December 2026.

### Papers

1. Ahlmann-Eltze C, Huber W (2023). Comparison of transformations for single-cell RNA-seq data. *Nat Methods*. [doi:10.1038/s41592-023-01814-1](https://doi.org/10.1038/s41592-023-01814-1) †
1. Aibar S et al. (2017). SCENIC: single-cell regulatory network inference and clustering. *Nat Methods*. [doi:10.1038/nmeth.4463](https://doi.org/10.1038/nmeth.4463) †
1. Amezquita RA et al. (2020). Orchestrating single-cell analysis with Bioconductor. *Nat Methods*. [doi:10.1038/s41592-019-0654-x](https://doi.org/10.1038/s41592-019-0654-x) †
1. Andrews TS, Hemberg M (2018). False signals induced by single-cell imputation. *F1000Research*. [doi:10.12688/f1000research.16613.2](https://doi.org/10.12688/f1000research.16613.2) †
1. Aran D et al. (2019). Reference-based analysis of lung single-cell sequencing reveals a transitional profibrotic macrophage. *Nat Immunol*. [doi:10.1038/s41590-018-0276-y](https://doi.org/10.1038/s41590-018-0276-y) †
1. Becht E et al. (2019). Dimensionality reduction for visualizing single-cell data using UMAP. *Nat Biotechnol*. [doi:10.1038/nbt.4314](https://doi.org/10.1038/nbt.4314) †
1. Bergen V, Lange M, Peidli S, Wolf FA, Theis FJ (2020). Generalizing RNA velocity to transient cell states through dynamical modeling. *Nat Biotechnol*. [doi:10.1038/s41587-020-0591-3](https://doi.org/10.1038/s41587-020-0591-3) †
1. Biancalani T et al. (2021). Deep learning and alignment of spatially resolved single-cell transcriptomes with Tangram. *Nat Methods*. [doi:10.1038/s41592-021-01264-7](https://doi.org/10.1038/s41592-021-01264-7) †
1. Browaeys R, Saelens W, Saeys Y (2020). NicheNet: modeling intercellular communication by linking ligands to target genes. *Nat Methods*. [doi:10.1038/s41592-019-0667-5](https://doi.org/10.1038/s41592-019-0667-5) †
1. Buenrostro JD et al. (2015). Single-cell chromatin accessibility reveals principles of regulatory variation. *Nature*. [doi:10.1038/nature14590](https://doi.org/10.1038/nature14590) †
1. Büttner M, Ostner J, Müller CL, Theis FJ, Schubert B (2021). scCODA is a Bayesian model for compositional single-cell data analysis. *Nat Commun*. [doi:10.1038/s41467-021-27150-6](https://doi.org/10.1038/s41467-021-27150-6) †
1. Cable DM et al. (2022b). Robust decomposition of cell type mixtures in spatial transcriptomics. *Nat Biotechnol*. [doi:10.1038/s41587-021-00830-w](https://doi.org/10.1038/s41587-021-00830-w) †
1. Cable DM et al. (2022a). Cell type-specific inference of differential expression in spatial transcriptomics. *Nat Methods*. [doi:10.1038/s41592-022-01575-3](https://doi.org/10.1038/s41592-022-01575-3) †
1. Cang Z et al. (2023). Screening cell--cell communication in spatial transcriptomics via collective optimal transport. *Nat Methods*. [doi:10.1038/s41592-022-01728-4](https://doi.org/10.1038/s41592-022-01728-4) †
1. Cao J et al. (2017). Comprehensive single-cell transcriptional profiling of a multicellular organism. *Science*. [doi:10.1126/science.aam8940](https://doi.org/10.1126/science.aam8940) †
1. Chari T, Pachter L (2023). The specious art of single-cell genomics. *PLoS Comput Biol*. [doi:10.1371/journal.pcbi.1011288](https://doi.org/10.1371/journal.pcbi.1011288) †
1. Chen A et al. (2022). Spatiotemporal transcriptomic atlas of mouse organogenesis using DNA nanoball-patterned arrays. *Cell*. [doi:10.1016/j.cell.2022.04.003](https://doi.org/10.1016/j.cell.2022.04.003) †
1. Chen KH, Boettiger AN, Moffitt JR, Wang S, Zhuang X (2015). Spatially resolved, highly multiplexed RNA profiling in single cells. *Science*. [doi:10.1126/science.aaa6090](https://doi.org/10.1126/science.aaa6090) †
1. Clifton K et al. (2023). STalign: alignment of spatial transcriptomics data using diffeomorphic metric mapping. *Nat Commun*. [doi:10.1038/s41467-023-43915-7](https://doi.org/10.1038/s41467-023-43915-7) †
1. Dann E, Henderson NC, Teichmann SA, Morgan MD, Marioni JC (2022). Differential abundance testing on single-cell data using k-nearest neighbor graphs. *Nat Biotechnol*. [doi:10.1038/s41587-021-01033-z](https://doi.org/10.1038/s41587-021-01033-z) †
1. Dimitrov D et al. (2022). Comparison of methods and resources for cell-cell communication inference from single-cell RNA-Seq data. *Nat Commun*. [doi:10.1038/s41467-022-30755-0](https://doi.org/10.1038/s41467-022-30755-0) †
1. Dixit A et al. (2016). Perturb-Seq: dissecting molecular circuits with scalable single-cell RNA profiling of pooled genetic screens. *Cell*. [doi:10.1016/j.cell.2016.11.038](https://doi.org/10.1016/j.cell.2016.11.038) †
1. Domínguez Conde C et al. (2022). Cross-tissue immune cell analysis reveals tissue-specific features in humans. *Science*. [doi:10.1126/science.abl5197](https://doi.org/10.1126/science.abl5197) †
1. Dong K, Zhang S (2022). Deciphering spatial domains from spatially resolved transcriptomics with an adaptive graph attention auto-encoder. *Nat Commun*. [doi:10.1038/s41467-022-29439-6](https://doi.org/10.1038/s41467-022-29439-6) †
1. Efremova M, Vento-Tormo M, Teichmann SA, Vento-Tormo R (2020). CellPhoneDB: inferring cell--cell communication from combined expression of multi-subunit ligand--receptor complexes. *Nat Protoc*. [doi:10.1038/s41596-020-0292-x](https://doi.org/10.1038/s41596-020-0292-x) †
1. Eng C-HL et al. (2019). Transcriptome-scale super-resolved imaging in tissues by RNA seqFISH+. *Nature*. [doi:10.1038/s41586-019-1049-y](https://doi.org/10.1038/s41586-019-1049-y) †
1. Fleming SJ et al. (2023). Unsupervised removal of systematic background noise from droplet-based single-cell experiments using CellBender. *Nat Methods*. [doi:10.1038/s41592-023-01943-7](https://doi.org/10.1038/s41592-023-01943-7) †
1. Gao T et al. (2023). Haplotype-aware analysis of somatic copy number variations from single-cell transcriptomes. *Nat Biotechnol*. [doi:10.1038/s41587-022-01468-y](https://doi.org/10.1038/s41587-022-01468-y) †
1. Gayoso A et al. (2021). Joint probabilistic modeling of single-cell multi-omic data with totalVI. *Nat Methods*. [doi:10.1038/s41592-020-01050-x](https://doi.org/10.1038/s41592-020-01050-x) †
1. Gayoso A et al. (2022). A Python library for probabilistic analysis of single-cell omics data. *Nat Biotechnol*. [doi:10.1038/s41587-021-01206-w](https://doi.org/10.1038/s41587-021-01206-w) †
1. Germain P-L et al. (2021). Doublet identification in single-cell sequencing data using scDblFinder. *F1000Research*. [doi:10.12688/f1000research.73600.2](https://doi.org/10.12688/f1000research.73600.2) †
1. Greenwald NF et al. (2022). Whole-cell segmentation of tissue images with human-level performance using large-scale data annotation and deep learning. *Nat Biotechnol*. [doi:10.1038/s41587-021-01094-0](https://doi.org/10.1038/s41587-021-01094-0) †
1. Hafemeister C, Satija R (2019). Normalization and variance stabilization of single-cell RNA-seq data using regularized negative binomial regression. *Genome Biol*. [doi:10.1186/s13059-019-1874-1](https://doi.org/10.1186/s13059-019-1874-1) †
1. Hagemann-Jensen M et al. (2020). Single-cell RNA counting at allele and isoform resolution using Smart-seq3. *Nat Biotechnol*. [doi:10.1038/s41587-020-0497-0](https://doi.org/10.1038/s41587-020-0497-0) †
1. Haghverdi L, Lun ATL, Morgan MD, Marioni JC (2018). Batch effects in single-cell RNA-sequencing data are corrected by matching mutual nearest neighbors. *Nat Biotechnol*. [doi:10.1038/nbt.4091](https://doi.org/10.1038/nbt.4091) †
1. Hallinan C, Ji HJ, Tsou E, Salzberg SL, Fan J (2025). Evidence of off-target probe binding affecting 10x Genomics Xenium gene panels compromise accuracy of spatial transcriptomic profiling. *eLife (version of record 2026)*. [doi:10.7554/eLife.107070](https://doi.org/10.7554/eLife.107070) †
1. Hao Y et al. (2024). Dictionary learning for integrative, multimodal and scalable single-cell analysis. *Nat Biotechnol*. [doi:10.1038/s41587-023-01767-y](https://doi.org/10.1038/s41587-023-01767-y) †
1. Hashimshony T, Wagner F, Sher N, Yanai I (2012). CEL-Seq: single-cell RNA-Seq by multiplexed linear amplification. *Cell Rep*. [doi:10.1016/j.celrep.2012.08.003](https://doi.org/10.1016/j.celrep.2012.08.003) †
1. He D et al. (2022a). Alevin-fry unlocks rapid, accurate and memory-frugal quantification of single-cell RNA-seq data. *Nat Methods*. [doi:10.1038/s41592-022-01408-3](https://doi.org/10.1038/s41592-022-01408-3) †
1. He S et al. (2022b). High-plex imaging of RNA and proteins at subcellular resolution in fixed tissue by spatial molecular imaging. *Nat Biotechnol*. [doi:10.1038/s41587-022-01483-z](https://doi.org/10.1038/s41587-022-01483-z) †
1. Heaton H et al. (2020). Souporcell: robust clustering of single-cell RNA-seq data by genotype without reference genotypes. *Nat Methods*. [doi:10.1038/s41592-020-0820-1](https://doi.org/10.1038/s41592-020-0820-1) †
1. Heumos L et al. (2023). Best practices for single-cell analysis across modalities. *Nat Rev Genet*. [doi:10.1038/s41576-023-00586-w](https://doi.org/10.1038/s41576-023-00586-w) †
1. Hou W, Ji Z (2024). Assessing GPT-4 for cell type annotation in single-cell RNA-seq analysis. *Nat Methods*. [doi:10.1038/s41592-024-02235-4](https://doi.org/10.1038/s41592-024-02235-4) †
1. Jaitin DA et al. (2014). Massively parallel single-cell RNA-seq for marker-free decomposition of tissues into cell types. *Science*. [doi:10.1126/science.1247651](https://doi.org/10.1126/science.1247651) †
1. Janesick A et al. (2023). High resolution mapping of the tumor microenvironment using integrated single-cell, spatial and in situ analysis. *Nat Commun*. [doi:10.1038/s41467-023-43458-x](https://doi.org/10.1038/s41467-023-43458-x) †
1. Jin S et al. (2021). Inference and analysis of cell-cell communication using CellChat. *Nat Commun*. [doi:10.1038/s41467-021-21246-9](https://doi.org/10.1038/s41467-021-21246-9) †
1. Kang HM et al. (2018). Multiplexed droplet single-cell RNA-sequencing using natural genetic variation. *Nat Biotechnol*. [doi:10.1038/nbt.4042](https://doi.org/10.1038/nbt.4042) †
1. Ke R et al. (2013). In situ sequencing for RNA analysis in preserved tissue and cells. *Nat Methods*. [doi:10.1038/nmeth.2563](https://doi.org/10.1038/nmeth.2563) †
1. Kingma DP, Welling M (2013). Auto-encoding variational Bayes. *arXiv:1312.6114*. [doi:10.48550/arXiv.1312.6114](https://doi.org/10.48550/arXiv.1312.6114) †
1. Klein AM et al. (2015). Droplet barcoding for single-cell transcriptomics applied to embryonic stem cells. *Cell*. [doi:10.1016/j.cell.2015.04.044](https://doi.org/10.1016/j.cell.2015.04.044) †
1. Kleshchevnikov V et al. (2022). Cell2location maps fine-grained cell types in spatial transcriptomics. *Nat Biotechnol*. [doi:10.1038/s41587-021-01139-4](https://doi.org/10.1038/s41587-021-01139-4) †
1. Korsunsky I et al. (2019). Fast, sensitive and accurate integration of single-cell data with Harmony. *Nat Methods*. [doi:10.1038/s41592-019-0619-0](https://doi.org/10.1038/s41592-019-0619-0) †
1. La Manno G et al. (2018). RNA velocity of single cells. *Nature*. [doi:10.1038/s41586-018-0414-6](https://doi.org/10.1038/s41586-018-0414-6) †
1. Lange M et al. (2022). CellRank for directed single-cell fate mapping. *Nat Methods*. [doi:10.1038/s41592-021-01346-6](https://doi.org/10.1038/s41592-021-01346-6) †
1. Lause J, Berens P, Kobak D (2021). Analytic Pearson residuals for normalization of single-cell RNA-seq UMI data. *Genome Biol*. [doi:10.1186/s13059-021-02451-7](https://doi.org/10.1186/s13059-021-02451-7) †
1. Li B et al. (2022). Benchmarking spatial and single-cell transcriptomics integration methods for transcript distribution prediction and cell type deconvolution. *Nat Methods*. [doi:10.1038/s41592-022-01480-9](https://doi.org/10.1038/s41592-022-01480-9) †
1. Liu Y et al. (2020). High-spatial-resolution multi-omics sequencing via deterministic barcoding in tissue. *Cell*. [doi:10.1016/j.cell.2020.10.026](https://doi.org/10.1016/j.cell.2020.10.026) †
1. Lopez R, Regier J, Cole MB, Jordan MI, Yosef N (2018). Deep generative modeling for single-cell transcriptomics. *Nat Methods*. [doi:10.1038/s41592-018-0229-2](https://doi.org/10.1038/s41592-018-0229-2) †
1. Lotfollahi M et al. (2022). Mapping single-cell data to reference atlases by transfer learning. *Nat Biotechnol*. [doi:10.1038/s41587-021-01001-7](https://doi.org/10.1038/s41587-021-01001-7) †
1. Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biol*. [doi:10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8) †
1. Luecken MD et al. (2022). Benchmarking atlas-level data integration in single-cell genomics. *Nat Methods*. [doi:10.1038/s41592-021-01336-8](https://doi.org/10.1038/s41592-021-01336-8) †
1. Luecken MD, Theis FJ (2019). Current best practices in single-cell RNA-seq analysis: a tutorial. *Mol Syst Biol*. [doi:10.15252/msb.20188746](https://doi.org/10.15252/msb.20188746) †
1. Lun ATL et al. (2019). EmptyDrops: distinguishing cells from empty droplets in droplet-based single-cell RNA sequencing data. *Genome Biol*. [doi:10.1186/s13059-019-1662-y](https://doi.org/10.1186/s13059-019-1662-y) †
1. Lun ATL, Bach K, Marioni JC (2016). Pooling across cells to normalize single-cell RNA sequencing data with many zero counts. *Genome Biol*. [doi:10.1186/s13059-016-0947-7](https://doi.org/10.1186/s13059-016-0947-7) †
1. Ma Y, Zhou X (2022). Spatially informed cell-type deconvolution for spatial transcriptomics. *Nat Biotechnol*. [doi:10.1038/s41587-022-01273-7](https://doi.org/10.1038/s41587-022-01273-7) †
1. Macosko EZ et al. (2015). Highly parallel genome-wide expression profiling of individual cells using nanoliter droplets. *Cell*. [doi:10.1016/j.cell.2015.05.002](https://doi.org/10.1016/j.cell.2015.05.002) †
1. Marconato L et al. (2025). SpatialData: an open and universal data framework for spatial omics. *Nat Methods*. [doi:10.1038/s41592-024-02212-x](https://doi.org/10.1038/s41592-024-02212-x) †
1. Marx V (2021). Method of the Year: spatially resolved transcriptomics. *Nat Methods*. [doi:10.1038/s41592-020-01033-y](https://doi.org/10.1038/s41592-020-01033-y) †
1. McGinnis CS, Murrow LM, Gartner ZJ (2019). DoubletFinder: doublet detection in single-cell RNA sequencing data using artificial nearest neighbors. *Cell Syst*. [doi:10.1016/j.cels.2019.03.003](https://doi.org/10.1016/j.cels.2019.03.003) †
1. Melsted P et al. (2021). Modular, efficient and constant-memory single-cell RNA-seq preprocessing. *Nat Biotechnol*. [doi:10.1038/s41587-021-00870-2](https://doi.org/10.1038/s41587-021-00870-2) †
1. Neufeld A, Gao LL, Popp J, Battle A, Witten D (2024). Inference after latent variable estimation for single-cell RNA sequencing data. *Biostatistics*. [doi:10.1093/biostatistics/kxac047](https://doi.org/10.1093/biostatistics/kxac047) †
1. Ni Z et al. (2022). SpotClean adjusts for spot swapping in spatial transcriptomics data. *Nat Commun*. [doi:10.1038/s41467-022-30587-y](https://doi.org/10.1038/s41467-022-30587-y) †
1. Oliveira MF et al. (2025). High-definition spatial transcriptomic profiling of immune cell populations in colorectal cancer. *Nat Genet*. [doi:10.1038/s41588-025-02193-3](https://doi.org/10.1038/s41588-025-02193-3) †
1. Palla G et al. (2022). Squidpy: a scalable framework for spatial omics analysis. *Nat Methods*. [doi:10.1038/s41592-021-01358-2](https://doi.org/10.1038/s41592-021-01358-2) †
1. Petukhov V et al. (2022). Cell segmentation in imaging-based spatial transcriptomics. *Nat Biotechnol*. [doi:10.1038/s41587-021-01044-w](https://doi.org/10.1038/s41587-021-01044-w) †
1. Picelli S et al. (2013). Smart-seq2 for sensitive full-length transcriptome profiling in single cells. *Nat Methods*. [doi:10.1038/nmeth.2639](https://doi.org/10.1038/nmeth.2639) †
1. Ren P et al. (2025). Systematic benchmarking of high-throughput subcellular spatial transcriptomics platforms across human tumors. *Nat Commun*. [doi:10.1038/s41467-025-64292-3](https://doi.org/10.1038/s41467-025-64292-3) †
1. Robinson MD, McCarthy DJ, Smyth GK (2010). edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. *Bioinformatics*. [doi:10.1093/bioinformatics/btp616](https://doi.org/10.1093/bioinformatics/btp616) †
1. Rodriques SG et al. (2019). Slide-seq: a scalable technology for measuring genome-wide expression at high spatial resolution. *Science*. [doi:10.1126/science.aaw1219](https://doi.org/10.1126/science.aaw1219) †
1. Rosenberg AB et al. (2018). Single-cell profiling of the developing mouse brain and spinal cord with split-pool barcoding. *Science*. [doi:10.1126/science.aam8999](https://doi.org/10.1126/science.aam8999) †
1. Russell AJC et al. (2024). Slide-tags enables single-nucleus barcoding for multimodal spatial genomics. *Nature*. [doi:10.1038/s41586-023-06837-4](https://doi.org/10.1038/s41586-023-06837-4) †
1. Schiebinger G et al. (2019). Optimal-transport analysis of single-cell gene expression identifies developmental trajectories in reprogramming. *Cell*. [doi:10.1016/j.cell.2019.01.006](https://doi.org/10.1016/j.cell.2019.01.006) †
1. Singhal V et al. (2024). BANKSY unifies cell typing and tissue domain segmentation for scalable spatial omics data analysis. *Nat Genet*. [doi:10.1038/s41588-024-01664-3](https://doi.org/10.1038/s41588-024-01664-3) †
1. Smith T, Heger A, Sudbery I (2017). UMI-tools: modeling sequencing errors in Unique Molecular Identifiers to improve quantification accuracy. *Genome Res*. [doi:10.1101/gr.209601.116](https://doi.org/10.1101/gr.209601.116) †
1. Squair JW et al. (2021). Confronting false discoveries in single-cell differential expression. *Nat Commun*. [doi:10.1038/s41467-021-25960-2](https://doi.org/10.1038/s41467-021-25960-2) †
1. Stoeckius M et al. (2017). Simultaneous epitope and transcriptome measurement in single cells. *Nat Methods*. [doi:10.1038/nmeth.4380](https://doi.org/10.1038/nmeth.4380) †
1. Stoeckius M et al. (2018). Cell Hashing with barcoded antibodies enables multiplexing and doublet detection for single cell genomics. *Genome Biol*. [doi:10.1186/s13059-018-1603-1](https://doi.org/10.1186/s13059-018-1603-1) †
1. Stringer C, Wang T, Michaelos M, Pachitariu M (2021). Cellpose: a generalist algorithm for cellular segmentation. *Nat Methods*. [doi:10.1038/s41592-020-01018-x](https://doi.org/10.1038/s41592-020-01018-x) †
1. Stuart T et al. (2019). Comprehensive integration of single-cell data. *Cell*. [doi:10.1016/j.cell.2019.05.031](https://doi.org/10.1016/j.cell.2019.05.031) †
1. Ståhl PL et al. (2016). Visualization and analysis of gene expression in tissue sections by spatial transcriptomics. *Science*. [doi:10.1126/science.aaf2403](https://doi.org/10.1126/science.aaf2403) †
1. Sun S, Zhu J, Zhou X (2020). Statistical analysis of spatial expression patterns for spatially resolved transcriptomic studies. *Nat Methods*. [doi:10.1038/s41592-019-0701-7](https://doi.org/10.1038/s41592-019-0701-7) †
1. Svensson V (2020). Droplet scRNA-seq is not zero-inflated. *Nat Biotechnol*. [doi:10.1038/s41587-019-0379-5](https://doi.org/10.1038/s41587-019-0379-5) †
1. Svensson V, Teichmann SA, Stegle O (2018). SpatialDE: identification of spatially variable genes. *Nat Methods*. [doi:10.1038/nmeth.4636](https://doi.org/10.1038/nmeth.4636) †
1. Tang F et al. (2009). mRNA-Seq whole-transcriptome analysis of a single cell. *Nat Methods*. [doi:10.1038/nmeth.1315](https://doi.org/10.1038/nmeth.1315) †
1. Traag VA, Waltman L, van Eck NJ (2019). From Louvain to Leiden: guaranteeing well-connected communities. *Sci Rep*. [doi:10.1038/s41598-019-41695-z](https://doi.org/10.1038/s41598-019-41695-z) †
1. Trapnell C et al. (2014). The dynamics and regulators of cell fate decisions are revealed by pseudotemporal ordering of single cells. *Nat Biotechnol*. [doi:10.1038/nbt.2859](https://doi.org/10.1038/nbt.2859) †
1. van den Brink SC et al. (2017). Single-cell sequencing reveals dissociation-induced gene expression in tissue subpopulations. *Nat Methods*. [doi:10.1038/nmeth.4437](https://doi.org/10.1038/nmeth.4437) †
1. Varrone M, Tavernari D, Santamaria-Martínez A, Walsh LA, Ciriello G (2024). CellCharter reveals spatial cell niches associated with tissue remodeling and cell plasticity. *Nat Genet*. [doi:10.1038/s41588-023-01588-4](https://doi.org/10.1038/s41588-023-01588-4) †
1. Virshup I et al. (2023). The scverse project provides a computational ecosystem for single-cell omics data analysis. *Nat Biotechnol*. [doi:10.1038/s41587-023-01733-8](https://doi.org/10.1038/s41587-023-01733-8) †
1. Wang H et al. (2025). Systematic benchmarking of imaging spatial transcriptomics platforms in FFPE tissues. *Nat Commun*. [doi:10.1038/s41467-025-64990-y](https://doi.org/10.1038/s41467-025-64990-y) †
1. Weber LM, Saha A, Datta A, Hansen KD, Hicks SC (2023). nnSVG for the scalable identification of spatially variable genes using nearest-neighbor Gaussian processes. *Nat Commun*. [doi:10.1038/s41467-023-39748-z](https://doi.org/10.1038/s41467-023-39748-z) †
1. Wolf FA, Angerer P, Theis FJ (2018). SCANPY: large-scale single-cell gene expression data analysis. *Genome Biol*. [doi:10.1186/s13059-017-1382-0](https://doi.org/10.1186/s13059-017-1382-0) †
1. Wolock SL, Lopez R, Klein AM (2019). Scrublet: computational identification of cell doublets in single-cell transcriptomic data. *Cell Syst*. [doi:10.1016/j.cels.2018.11.005](https://doi.org/10.1016/j.cels.2018.11.005) †
1. Xu C et al. (2021). Probabilistic harmonization and annotation of single-cell transcriptomics data with deep generative models. *Mol Syst Biol*. [doi:10.15252/msb.20209620](https://doi.org/10.15252/msb.20209620) †
1. Young MD, Behjati S (2020). SoupX removes ambient RNA contamination from droplet-based single-cell RNA sequencing data. *GigaScience*. [doi:10.1093/gigascience/giaa151](https://doi.org/10.1093/gigascience/giaa151) †
1. Zeira R, Land M, Strzalkowski A, Raphael BJ (2022). Alignment and integration of spatial transcriptomics data. *Nat Methods*. [doi:10.1038/s41592-022-01459-6](https://doi.org/10.1038/s41592-022-01459-6) †
1. Zhang J et al. (2025). Tahoe-100M: a giga-scale single-cell perturbation atlas for context-dependent gene function and cellular modeling. *bioRxiv*. [doi:10.1101/2025.02.20.639398](https://doi.org/10.1101/2025.02.20.639398) †
1. Zhao E et al. (2021). Spatial transcriptomics at subspot resolution with BayesSpace. *Nat Biotechnol*. [doi:10.1038/s41587-021-00935-2](https://doi.org/10.1038/s41587-021-00935-2) †
1. Zheng GXY et al. (2017). Massively parallel digital transcriptional profiling of single cells. *Nat Commun*. [doi:10.1038/ncomms14049](https://doi.org/10.1038/ncomms14049) †
1. Zimmerman KD, Espeland MA, Langefeld CD (2021). A practical solution to pseudoreplication bias in single-cell studies. *Nat Commun*. [doi:10.1038/s41467-021-21038-1](https://doi.org/10.1038/s41467-021-21038-1) †

### Vendor documentation and other web sources

1. 10x Genomics (2026). Public datasets, including the Xenium v1 versus Prime 5K FFPE lung cancer technical note. <https://www.10xgenomics.com/datasets> · <https://www.10xgenomics.com/datasets/xenium-human-lung-cancer-post-xenium-technote>
1. 10x Genomics (2026). Atera platform page; GEN news report of its launch at AACR 2026. <https://www.10xgenomics.com/platforms/atera> · <https://www.genengnews.com/topics/omics/10x-genomics-unveils-atera-spatial-platform-at-aacr-meeting/>
1. 10x Genomics (2026). Chromium platform page and product comparison. <https://www.10xgenomics.com/platforms/chromium> · <https://www.10xgenomics.com/products/chromium-compare>
1. Bruker Spatial Biology (2026). CosMx Whole Transcriptome: sponsored feature on nature.com and bioRxiv preprint. <https://www.nature.com/articles/d42473-026-00035-2> · <https://doi.org/10.1101/2024.11.27.625536>
1. 10x Genomics (2025). Press release: next generation of Chromium Flex (PR Newswire, October 2025). <https://www.prnewswire.com/news-releases/10x-genomics-launches-the-next-generation-of-chromium-flex-to-empower-scientists-to-massively-scale-single-cell-research-302597705.html>
1. SciLifeLab NGI (2026). Visium HD 3' (poly(A)-based): method description. <https://ngisweden.scilifelab.se/methods/visium-hd-3-poly-a-based/>
1. OSTA (2026). Orchestrating Spatial Transcriptomics Analysis with Bioconductor: segmented Visium HD workflow. <https://bioconductor.org/books/release/OSTA/pages/seq-workflow-visium-hd-seg.html>
1. 10x Genomics (2026). Segmentation in Visium HD (analysis guide) and Space Ranger segmented outputs. <https://www.10xgenomics.com/analysis-guides/segmentation-visium-hd> · <https://www.10xgenomics.com/support/software/space-ranger/latest/analysis/outputs/segmented-outputs>
1. 10x Genomics (2026). Sequencing requirements for Visium CytAssist Spatial Gene Expression for FFPE. <https://www.10xgenomics.com/support/cytassist-spatial-gene-expression/documentation/steps/sequencing/sequencing-requirements-for-visium-cyt-assist-spatial-gene-expression-for-ffpe>
1. 10x Genomics (2026). Xenium Prime 5K panel. <https://www.10xgenomics.com/products/xenium-5k-panel>
1. 10x Genomics (2025). Press release: Xenium Protein (PR Newswire, August 2025). <https://www.prnewswire.com/news-releases/10x-genomics-launches-xenium-protein-advancing-spatial-biology-by-enabling-same-cell-rna-and-protein-analysis-302532774.html>
1. 10x Genomics (2026). Xenium Onboard Analysis segmentation algorithms; multimodal cell segmentation guide. <https://www.10xgenomics.com/support/software/xenium-onboard-analysis/latest/algorithms-overview/segmentation> · <https://www.10xgenomics.com/analysis-guides/unveiling-xenium-multimodal-cell-segmentation>
1. 10x Genomics / UIUC (2025). Xenium specifications summary and predesigned Xenium v1 panels. <https://biotech.illinois.edu/wp-content/uploads/2025/03/Xenium-Specifications.pdf> · <https://www.10xgenomics.com/support/software/xenium-panel-designer/latest/tutorials/pre-designed-xenium-v1>

---

Figures marked "Created in BioRender" were made in BioRender; diagrams were drawn in draw.io; computed figures were drawn in Python from the formulas and simulated data described in their captions.
