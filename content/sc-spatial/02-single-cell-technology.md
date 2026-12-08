---
title: "2. Single-cell technology: from tissue to reads"
linkTitle: "2. Single-cell technology"
weight: 2
math: true
prev: /sc-spatial/01-foundations
next: /sc-spatial/03-spatial-overview
---

A computational scientist does not need to mix buffers, but does need to know what each bench decision leaves in the count matrix. This section follows the sample: from a block of tissue to a cell suspension, through barcoding, to the structure of the reads.

## 2.1 From tissue to a suspension

Figure 5 summarises the four standard routes of sample preparation. The first three lead to single-cell assays; the fourth leads to spatial assays (Section [3]({{< relref "/sc-spatial/03-spatial-overview.md" >}})).

{{< figure src="images/sc-spatial/sample-prep.jpg" caption="**Fig. 5 | Sample preparation determines the assay.** Row 1, fresh tissue is minced, dissociated enzymatically and mechanically, filtered and checked for viability, giving a live single-cell suspension for scRNA-seq. Row 2, frozen tissue is lysed and homogenised, and nuclei are isolated for snRNA-seq. Row 3, curls cut from an FFPE block are deparaffinised and dissociated into fixed cells for probe-based profiling (Flex). Row 4, tissue frozen in OCT or embedded in paraffin is sectioned (about 10 µm by cryostat, about 5 µm by microtome) onto a glass slide for spatial assays (Visium, Xenium). Created in BioRender." >}}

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

## 2.2 Experimental design

Three principles matter more than any later choice of algorithm.

**The replicate is the donor.** Ten thousand cells from one patient are $n = 1$ when the question is "how does disease differ from control". The statistical power of a between-group comparison depends first on the number of donors per group and only second on the number of cells per donor (Section [9.1]({{< relref "/sc-spatial/09-downstream.md#91-two-different-questions-about-differential-expression" >}})).

**Never let batch coincide with condition.** If all disease samples are processed on day one and all controls on day two, the measured difference is the sum of biology and batch, and no algorithm can separate them (Fig. 6). The remedy is to spread every group across every run, chip and slide.

{{< figure src="images/sc-spatial/design.png" caption="**Fig. 6 | Confounded and balanced designs.** **a**, Batch coincides with condition: every disease sample is in batch 1 and every control in batch 2, so the group difference is biology plus batch and no algorithm can separate them. **b**, Every batch holds both groups, so the batch effect can be estimated within each group; the replicate is the donor, not the cell. Schematic." >}}

**Multiplex samples to reduce batch effects and cost.** Several samples are labelled and pooled into one run. The label can be an oligo-tagged antibody (**cell hashing** with hashtag oligos, HTOs ([Stoeckius et al. 2018](https://doi.org/10.1186/s13059-018-1603-1))), an oligo-tagged lipid (MULTI-seq), a sample barcode in the probes (Flex), or the donor's own genotype.

> [!TIP] Bridge from statistical genetics: genetic demultiplexing
>
> When cells from several people are pooled in one run, the reads still carry the SNPs that fall in transcribed regions. These SNPs assign each cell to its donor: **demuxlet** uses known genotypes ([Kang et al. 2018](https://doi.org/10.1038/nbt.4042)), while **souporcell** ([Heaton et al. 2020](https://doi.org/10.1038/s41592-020-0820-1)) and **vireo** cluster cells by their alleles without prior genotypes. A droplet carrying the alleles of two people is a doublet, so the method detects between-donor doublets at the same time. The whole problem is genotype calling at extremely low coverage followed by a mixture model, which makes it the most natural entry point for someone used to VCF files.

On sequencing depth, the usual recommendation for 3' gene expression on Chromium is at least about 20,000 read pairs per cell; deeper sequencing helps until the sequencing saturation (Section [2.4]({{< relref "/sc-spatial/02-single-cell-technology.md#24-library-structure-barcodes-and-umis" >}})) approaches 1. With a fixed budget, most designs gain more from additional donors and cells than from additional depth.

## 2.3 Platform families

Every single-cell platform solves the same problem: make sure that every cDNA molecule from one cell carries the same label, the **cell barcode**. They differ in how cells are isolated.

| Family | Examples | Part of the transcript read | Cells per run | Strengths and weaknesses |
|---|---|---|---|---|
| Plate | Smart-seq2, Smart-seq3, FLASH-seq | Full length | $10^2$–$10^3$ | Isoforms and SNVs visible; sensitive; expensive per cell |
| Droplet | 10x Chromium (GEM-X 3'/5', Flex), inDrop, Drop-seq | 3' or 5' end, or probe | $10^3$–$10^5$ | The common standard; doublets and ambient RNA |
| Microwell | BD Rhapsody, Seq-Well, HIVE | 3' end or targeted panel | $10^4$–$10^5$ | Gentle on cells; wells can be inspected |
| Split-pool | Parse Evercode, Scale Bio, sci-RNA-seq3 | 3' end | $10^5$–$10^7$ | No dedicated instrument; scales easily; needs many input cells |
| Templated emulsion | PIPseq (Fluent, now part of Illumina) | 3' end | $10^3$–$10^5$ | Emulsion made by vortexing, no chip |
| Long-read | PacBio Kinnex, Oxford Nanopore on barcoded cDNA | Full-length cDNA | As the source library | Isoforms and fusions; fewer reads |

### Droplets and Chromium

In a droplet system, a microfluidic chip brings together three streams: barcoded gel beads, cells in reverse-transcription mix, and oil. Each aqueous droplet in oil is what 10x calls a GEM (Gel bead-in-EMulsion). Figure 7 shows a GEM and the oligo on the bead.

{{< figure src="images/sc-spatial/gem.jpg" caption="**Fig. 7 | Droplet-based scRNA-seq.** **a**, Barcoded gel beads, single cells with reverse-transcription reagents, and partitioning oil meet at a microfluidic junction to form gel bead-in-emulsions (GEMs), ideally one bead and one cell each. **b**, Each oligonucleotide on a bead carries a Read 1 adapter, a 16-nt cell barcode (identical on one bead), a 12-nt unique molecular identifier (UMI; different between oligonucleotides) and a poly(dT) tail that captures polyadenylated mRNA. **c**, Steps after GEM formation: cell lysis inside the GEM, reverse transcription to barcoded cDNA, breaking of the emulsion and pooling, cDNA amplification and library construction, and sequencing (Read 1, cell barcode and UMI; Read 2, cDNA). Created in BioRender." >}}

Each gel bead carries millions of oligos with the same cell barcode. When the cell is lysed inside the droplet, its mRNA binds the poly(dT) tails and is reverse-transcribed, so every cDNA molecule made in that droplet carries the same barcode. The emulsion is then broken, all cDNA is pooled, and the remaining steps (amplification, fragmentation, adapter ligation, sequencing) are those of an ordinary RNA-seq library.

The hardware consists of a microfluidic controller (Chromium Controller, iX or X) and single-use chips; libraries are sequenced on a short-read instrument, most often Illumina. GEM-X chemistry (from 2024) is the current generation for the 3' and 5' kits; the 5' kit is used when T-cell or B-cell receptor V(D)J sequences are also needed.

### Poisson loading: why most droplets are empty and why doublets exist

Cells fall into droplets at random, so the number of cells in a droplet approximately follows a Poisson distribution with mean $\lambda$:

$$
P(K = k) = \frac{\lambda^k e^{-\lambda}}{k!}.
$$

To make it rare for two cells to share a droplet, cells are loaded dilutely (small $\lambda$), accepting that most droplets are empty. Among droplets that contain at least one cell, the multiplet fraction is

$$
P(K \ge 2 \mid K \ge 1) = \frac{1 - e^{-\lambda} - \lambda e^{-\lambda}}{1 - e^{-\lambda}} \approx \frac{\lambda}{2} \quad \text{for small } \lambda. \tag{2}
$$

> [!NOTE] Worked example: the doublet rate at λ = 0.1
>
> $e^{-0.1} = 0.9048$. The probability of an empty droplet is 0.9048; of exactly one cell, $0.1 \times 0.9048 = 0.0905$; of two or more, $1 - 0.9048 - 0.0905 = 0.0047$. Among occupied droplets, the multiplet fraction is $0.0047 / (1 - 0.9048) = 0.0047 / 0.0952 \approx 4.9\%$, close to the approximation $\lambda / 2 = 5\%$. Doubling the load ($\lambda = 0.2$) gives about 9.7%: the doublet rate grows almost linearly with the number of cells loaded (Fig. 8).

{{< figure src="images/sc-spatial/poisson-loading.png" caption="**Fig. 8 | Poisson loading of cells into droplets.** **a**, Probability that a droplet is empty, holds one cell or holds two or more cells, as a function of the mean number of cells per droplet, λ. **b**, Multiplet rate among occupied droplets from equation (2) (solid) and its approximation λ/2 (dashed); at λ = 0.1 the rate is 4.9%. Curves computed from the Poisson distribution." >}}

In practice, the rule of thumb for Next GEM chemistry was about 0.8% multiplets per 1,000 cells recovered, and the vendor states that GEM-X roughly halves this ([10x Genomics: Chromium](https://www.10xgenomics.com/platforms/chromium)). A doublet of two different cell types (**heterotypic**) creates a false "hybrid cell type" and must be removed during QC (Section [7.4]({{< relref "/sc-spatial/07-fastq-to-counts.md#74-doublets" >}})); a doublet of two cells of the same type (**homotypic**) is harder to detect but also less harmful.

### The other families in brief

**Plate-based** methods (Smart-seq2 ([Picelli et al. 2013](https://doi.org/10.1038/nmeth.2639)), Smart-seq3 ([Hagemann-Jensen et al. 2020](https://doi.org/10.1038/s41587-020-0497-0))) sort each cell into a well by FACS and read the full length of each transcript, so isoforms and genetic variants become visible; they suit deep profiling of a few hundred rare cells. **Microwell** systems (BD Rhapsody) let cells settle into hundreds of thousands of tiny wells together with barcoded beads. **Split-pool** or combinatorial indexing (Parse Evercode, based on SPLiT-seq ([Rosenberg et al. 2018](https://doi.org/10.1126/science.aam8999))) never isolates cells: fixed cells are split across wells, each well adds a barcode, cells are pooled and split again, and after three or four rounds the number of barcode combinations is so large that almost every cell carries a unique one. This scales to millions of cells and underlies large perturbation datasets such as Tahoe-100M ([Zhang et al. 2025](https://doi.org/10.1101/2025.02.20.639398)). **Long-read** methods sequence barcoded full-length cDNA to study isoforms per cell.

## 2.4 Library structure, barcodes and UMIs

Figure 9 shows a 3' library molecule and the part read by each read. Read 1 (28 nt) reads the cell barcode (16 nt) and the UMI (12 nt); Read 2 (about 90 nt) reads the cDNA, which identifies the gene. Because cDNA is primed from the poly(A) tail and then fragmented, Read 2 covers only a few hundred bases near the 3' end of the transcript: this kind of data counts genes well but sees almost nothing of exon structure far from the 3' end.

{{< figure src="images/sc-spatial/library.png" caption="**Fig. 9 | Oligonucleotide structure and sequenced regions in three library types.** **a**, Chromium 3′ gene expression (poly(dT) capture): Read 1 reads 28 nt (16-nt cell barcode plus 12-nt UMI) and Read 2 reads about 90 nt of cDNA, which identifies the gene. **b**, Visium with poly(A) capture on fresh-frozen tissue: the oligonucleotide on each spot carries a 16-nt spatial barcode (spot position), a 12-nt UMI (molecule count) and a 30-nt poly(dT). **c**, Probe-based assays (Flex, Visium FFPE and CytAssist, Visium HD): left- and right-hand 25-nt probes hybridise to the target RNA and are ligated; the 50-nt probe pair is captured by a barcoded oligonucleotide and read instead of cDNA, so isoforms and SNPs outside the probe are invisible. Barcode, UMI and read lengths follow 10x Genomics documentation. Schematic." >}}

**Cell barcodes** are matched against a vendor-supplied list of valid barcodes (the **whitelist**); a barcode one base away from exactly one valid barcode is corrected to it.

**UMIs** (unique molecular identifiers) are random sequences attached to each molecule before PCR amplification. All PCR copies of an original molecule share its UMI, so counting distinct UMIs (for one cell barcode and one gene) counts original molecules and removes PCR duplication bias. A sequencing error can turn one UMI into an apparently new UMI one base away; counting tools handle this by merging nearby UMIs.

> [!NOTE] Worked example: merging UMIs with the directional rule
>
> For one cell barcode and one gene we see UMI `ACGTACGTACGT` in 50 reads and UMI `ACGTACGTACGA` (one base different) in 3 reads. The directional rule of UMI-tools ([Smith et al. 2017](https://doi.org/10.1101/gr.209601.116)) merges UMI B into UMI A when they differ by one base and $n_A \ge 2 n_B - 1$. Here $50 \ge 2 \times 3 - 1 = 5$, so B is treated as a sequencing error of A: 53 reads, 1 molecule. If B had 40 reads, $50 < 79$, the two UMIs would be kept apart and counted as 2 molecules.

**Sequencing saturation** measures how often we re-read molecules already seen:

$$
\text{saturation} = 1 - \frac{\text{number of distinct (barcode, UMI, gene) combinations}}{\text{number of valid reads}}.
$$

If 100 reads yield 40 distinct molecules, saturation is 0.6: of every 10 additional reads, only about 4 carry new information. Low saturation means deeper sequencing will still find new molecules; high saturation means that more information requires more cells, not more reads.

> [!WARNING] Caution: what UMIs cannot fix
>
> UMIs remove PCR duplicates, but they cannot tell whether a molecule came from the cell in the droplet or from free-floating RNA in the suspension (**ambient RNA**), and they cannot tell whether the droplet held one cell or two. Both sources of noise are handled during QC (Section [7]({{< relref "/sc-spatial/07-fastq-to-counts.md" >}})), not during counting.

## 2.5 Modalities beyond RNA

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
