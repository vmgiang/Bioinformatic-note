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

{{< figure src="images/sc-spatial/sample-prep.jpg" caption="**Fig. 5 | Sample preparation determines the assay.** Row 1, fresh tissue is minced, dissociated enzymatically and mechanically, filtered and checked for viability, giving a live single-cell suspension for scRNA-seq. Row 2, frozen tissue is lysed and homogenised, and nuclei are isolated for snRNA-seq. Row 3, curls cut from an FFPE block are deparaffinised and dissociated into fixed cells for probe-based profiling (Flex). Row 4, tissue frozen in OCT or embedded in paraffin is sectioned (about 10 µm by cryostat, about 5 µm by microtome) onto a glass slide for spatial assays (Visium, Xenium)." >}}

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

#### Fixed-RNA profiling (Flex) in detail

Standard 3' chemistry needs intact poly(A) tails, which formalin fixation and decades of storage destroy. Fixed-RNA profiling replaces "capture the tail" with "read a short sequence that is still there".

1. **Fix.** Fresh tissue is fixed with formaldehyde, or an archival FFPE block is cut into curls, deparaffinised and dissociated into cells or nuclei (Fig. 5). Fixation also freezes the transcriptome at the moment of fixing, so fixed samples can be collected over weeks and run together, which removes a source of batch effect.
2. **Hybridise probe pairs.** For every targeted gene, the probe set contains pairs of 25-nt probes that bind adjacent sites on the same transcript (Fig. 9c). The pair needs only about 50 contiguous nucleotides, so a degraded, fragmented transcript is still detectable as long as that stretch survives.
3. **Ligate.** Only pairs bound side by side are joined by ligase. A probe that bound alone, or to an off-target site, is not ligated and is not amplified: this ligation step is the main source of specificity.
4. **Barcode.** Ligated probes are captured on the gel bead (or equivalent) oligo, which adds the cell barcode and UMI. A sample-level probe barcode, added at hybridisation, tells the samples apart after pooling. Pooled samples then share one GEM well and one library, with the pipeline splitting reads by probe barcode ([10x Genomics: Flex overview](https://www.10xgenomics.com/support/software/cell-ranger/7.2/getting-started/cr-flex-what-is-frp)).
5. **Count ligation events.** The sequenced molecule is the synthetic probe product, not cDNA. Counts are built from ligation events assigned to probes and genes, so the unit counted is a probe event, and a gene with several probe pairs is summed across them. Per the vendor, this data is processed with `cellranger multi` only (Cell Ranger 7.0 or later), and probes are designed to avoid known SNPs.

**What you gain.** Usable data from FFPE and shipped fixed samples; no 3' bias, because the readout does not depend on the transcript end; built-in sample multiplexing without antibodies; and, because only targeted genes are read, no reads wasted on ribosomal RNA or on genes outside the panel.

**What you lose.** Everything outside the probe set: isoforms, SNVs and fusions, unannotated transcripts, species without a probe set, and any gene the vendor did not target. Variant calling from Flex data is not meaningful, and a variant under a probe can reduce binding. Per-cell UMI counts are usually lower than in fresh-frozen 3' data: in 12 matched FFPE and frozen tumour pairs, frozen tissue gave higher median UMIs and genes per cell, yet the same cell types were found in both ([Yan et al. 2026](https://doi.org/10.3389/fgene.2026.1755978)). In patient-matched fresh and FFPE lung cancer tissue, fresh and FFPE maps integrated into a common embedding and pathway-level signatures correlated, although single-gene expression varied between technologies ([Trinks et al. 2024](https://doi.org/10.1007/s13402-024-00922-0)).

**Decision rules.**

- Use Flex when samples are FFPE, when they must be fixed on site and shipped, when you want to collect samples over time and sequence them together, or when you need many samples per run.
- Use 3' or 5' poly(A) chemistry when you need isoforms, variants, V(D)J (5'), a species or genes outside the probe set, or the highest sensitivity from fresh cells.
- Do not integrate Flex and 3' datasets without first restricting both to the genes in the probe set: a gene that is absent from the panel is not "zero", it is unmeasured. Read the probe-set file shipped with the pipeline and record its version in the project metadata.
- Do not use percent mitochondrial reads as a QC filter before checking whether mitochondrial genes are in the panel and how they behave in your tissue.

**Alternatives for FFPE.** Nuclei isolated from FFPE and profiled with Flex are sometimes called scFFPE-seq ([Liu et al. 2026](https://doi.org/10.3390/ijms27031605)); snPATHO-seq is a related FFPE single-nucleus workflow that was benchmarked against 10x 3' and Flex assays ([Wang et al. 2024](https://doi.org/10.1038/s42003-024-07043-2)).

#### Cells versus nuclei: where the biases come from

The table above lists the differences; the mechanisms matter for design.

- **Composition.** Two studies compared dissociation and storage workflows on the same tissue. In adult mouse kidney, digestion on ice avoided the stress response seen with 37 °C digestion, and some cell types were more abundant in cold or in warm digestion, so each protocol sampled a different mixture ([Denisenko et al. 2020](https://doi.org/10.1186/s13059-020-02048-6)). A cold-active protease reduced collagenase-associated stress signatures in solid tumours ([O'Flanagan et al. 2019](https://doi.org/10.1186/s13059-019-1830-0)). A cross-platform comparison of single-cell and single-nucleus protocols is in [Ding et al. 2020](https://doi.org/10.1038/s41587-020-0465-8).
- **Content.** A nucleus holds only the nuclear fraction of the RNA, which is enriched for unspliced transcripts. Pipelines must therefore count intronic reads (check whether your version of the pipeline does by default), and gene lists such as mitochondrial and ribosomal genes behave differently: they are nearly absent in nuclei, so the same QC threshold cannot be reused across the two preparations.
- **Ambient RNA.** Lysing cells to release nuclei floods the suspension with cytoplasmic RNA; this makes ambient correction (SoupX, CellBender) more important for nuclei.
- **Biological signal.** Genes whose regulation is mostly post-transcriptional, or whose transcripts are exported quickly, can look different in nuclei. Compare cell-type proportions and marker genes with a reference before assuming that nuclei and cell datasets can be pooled; if they must be, treat preparation type as a batch covariate that is crossed with condition (Fig. 6).
- **Decision rule.** Prefer nuclei for frozen archives, brain, muscle, fat and fibrotic tissue; prefer whole cells when fresh tissue dissociates well and when cytoplasmic RNA or surface protein (CITE-seq) is needed. Whichever you choose, use the same preparation for all groups.

## 2.2 Experimental design

Three principles matter more than any later choice of algorithm.

**The replicate is the donor.** Ten thousand cells from one patient are $n = 1$ when the question is "how does disease differ from control". The statistical power of a between-group comparison depends first on the number of donors per group and only second on the number of cells per donor (Section [9.1]({{< relref "/sc-spatial/09-downstream.md#91-two-different-questions-about-differential-expression" >}})).

**Never let batch coincide with condition.** If all disease samples are processed on day one and all controls on day two, the measured difference is the sum of biology and batch, and no algorithm can separate them (Fig. 6). The remedy is to spread every group across every run, chip and slide.

{{< figure src="images/sc-spatial/design.png" caption="**Fig. 6 | Confounded and balanced designs.** **a**, Batch coincides with condition: every disease sample is in batch 1 and every control in batch 2, so the group difference is biology plus batch and no algorithm can separate them. **b**, Every batch holds both groups, so the batch effect can be estimated within each group; the replicate is the donor, not the cell. Schematic." >}}

**Multiplex samples to reduce batch effects and cost.** Several samples are labelled and pooled into one run. The label can be an oligo-tagged antibody (**cell hashing** with hashtag oligos, HTOs ([Stoeckius et al. 2018](https://doi.org/10.1186/s13059-018-1603-1))), an oligo-tagged lipid (MULTI-seq), a sample barcode in the probes (Flex), or the donor's own genotype.

> [!TIP] Bridge from statistical genetics: genetic demultiplexing
>
> When cells from several people are pooled in one run, the reads still carry the SNPs that fall in transcribed regions. These SNPs assign each cell to its donor: **demuxlet** uses known genotypes ([Kang et al. 2018](https://doi.org/10.1038/nbt.4042)), while **souporcell** ([Heaton et al. 2020](https://doi.org/10.1038/s41592-020-0820-1)) and **vireo** cluster cells by their alleles without prior genotypes. A droplet carrying the alleles of two people is a doublet, so the method detects between-donor doublets at the same time. The whole problem is genotype calling at extremely low coverage followed by a mixture model, which makes it the most natural entry point for someone used to VCF files.

#### Cell hashing versus genetic demultiplexing

Both approaches assign each cell barcode in a pooled run to its sample, and both detect doublets that mix two samples. They differ in what supplies the label.

| | Cell hashing (HTO) | MULTI-seq | Genetic demultiplexing |
|---|---|---|---|
| Label | Oligo-tagged antibody to a ubiquitous surface protein ([Stoeckius et al. 2018](https://doi.org/10.1186/s13059-018-1603-1)) | Lipid-modified oligo anchored in the membrane ([McGinnis et al. 2019](https://doi.org/10.1038/s41592-019-0433-8)) | The donor's own SNPs in the reads |
| Wet-lab step | Staining and washing per sample | Labelling per sample | None |
| Needs genotypes | No | No | Yes for demuxlet; no for souporcell and vireo ([Kang et al. 2018](https://doi.org/10.1038/nbt.4042); [Heaton et al. 2020](https://doi.org/10.1038/s41592-020-0820-1); [Huang et al. 2019](https://doi.org/10.1186/s13059-019-1865-2)) |
| Separates two samples of one donor | Yes | Yes | No |
| Typical failure | Weak or uneven staining; background hashtag counts | Labelling efficiency differs between cell types | Related donors; low SNP coverage (nuclei, shallow data) |
| Extra output | None | None | Donor identity linked to a genotype, which is useful for eQTL work |

**Decision rules.** Use genetic demultiplexing when the pooled samples come from different, unrelated people and you want the cheapest design; it adds no reagent and, when reference genotypes exist (for example from a GWAS array), it also links every cell to the donor's genotype. Use hashing or MULTI-seq when the same donor appears more than once in the pool (before and after treatment, or two tissues), when donors are related, or when SNP coverage is poor. The two can be combined: the hash resolves the sample, the genotype resolves the donor, and disagreement between them flags barcode swapping or doublets. Population-scale studies used pooled loading with genetic demultiplexing to scale to hundreds of donors ([Yazar et al. 2022](https://doi.org/10.1126/science.abf3041); [Perez et al. 2022](https://doi.org/10.1126/science.abf1970)).

> [!NOTE] Worked example: super-loading a pool of 8 donors
>
> *Doublets between donors can be found; doublets within a donor cannot.* In a pool of $D = 8$ donors in equal proportions, two cells in one droplet come from the same donor with probability $1/D = 1/8 = 12.5\%$, so $1 - 1/8 = 87.5\%$ of multiplets are visible as mixtures. This is an upper bound on what is missed, because droplets with three or more cells are even less likely to be single-donor.
>
> Compare two loadings with Poisson occupancy (equation 2).
>
> | Loading | Multiplets among occupied droplets | Undetected multiplets, $D = 1$ | Undetected multiplets, $D = 8$ | Single-cell droplets per droplet |
> |---|---|---|---|---|
> | $\lambda = 0.1$ | 4.9% | 4.9% | 0.61% | 9.05% |
> | $\lambda = 0.4$ | 18.7% | 18.7% | 2.33% | 26.8% |
>
> Loading four times as many cells yields $26.8 / 9.05 = 2.96$ times as many usable single-cell droplets per droplet formed, while the residual undetected multiplet rate (2.33% of occupied droplets) stays below the 4.9% of an unpooled standard run. This is why pooling donors both lowers cost per cell and, counter-intuitively, can lower the contaminating doublet rate. The price is that every flagged multiplet is discarded, and that the design is only valid if donors are genetically distinct.

> [!NOTE] Worked example: how confident is a SNP-based assignment?
>
> Donor A is homozygous reference and donor B homozygous alternative at a SNP covered by reads. Allow a combined sequencing and ambient error rate of $\varepsilon = 0.01$. One read that carries the alternative allele has likelihood $1 - \varepsilon = 0.99$ under B and $\varepsilon = 0.01$ under A, a likelihood ratio of 99 for B. Reads are treated as independent, so five such reads give $99^5 \approx 9.5 \times 10^9$ (about $10^{10}$), enough to overwhelm any reasonable prior. At a SNP where A is heterozygous and B is homozygous reference, an alternative read has probability about 0.5 under A and $\varepsilon = 0.01$ under B: a ratio of 50, weaker, because heterozygous sites only half the time show the alternative allele. A doublet of A and B is recognised when reads support both: with 5 reads for each donor's own allele, the likelihood of a 50:50 mixture against the singlet-A model is $(0.5/0.99)^5 \times (0.5/0.01)^5 \approx 1.0 \times 10^7$. Real tools do this over thousands of SNPs and handle uncertain genotypes (vireo, souporcell) or known ones (demuxlet), but the arithmetic is the same.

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

{{< figure src="images/sc-spatial/gem.jpg" caption="**Fig. 7 | Droplet-based scRNA-seq.** **a**, Barcoded gel beads, single cells with reverse-transcription reagents, and partitioning oil meet at a microfluidic junction to form gel bead-in-emulsions (GEMs), ideally one bead and one cell each. **b**, Each oligonucleotide on a bead carries a Read 1 adapter, a 16-nt cell barcode (identical on one bead), a 12-nt unique molecular identifier (UMI; different between oligonucleotides) and a poly(dT) tail that captures polyadenylated mRNA. **c**, Steps after GEM formation: cell lysis inside the GEM, reverse transcription to barcoded cDNA, breaking of the emulsion and pooling, cDNA amplification and library construction, and sequencing (Read 1, cell barcode and UMI; Read 2, cDNA)." >}}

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

**Code: equation (2) numerically.** The same calculation for a range of loads, using the Poisson distribution from scipy. Run with scipy 1.18; the output reproduces the 4.9% and 9.7% of the worked example.

```python
from scipy.stats import poisson

for lam in (0.05, 0.1, 0.2, 0.4):
    p0, p1 = poisson.pmf(0, lam), poisson.pmf(1, lam)
    multiplet = (1 - p0 - p1) / (1 - p0)            # P(K >= 2 | K >= 1)
    print(f"lambda={lam}: empty={p0:.3f} single={p1:.3f} multiplet={multiplet:.3f} approx={lam/2:.3f}")
# lambda=0.1: empty=0.905 single=0.090 multiplet=0.049 approx=0.050
# lambda=0.2: empty=0.819 single=0.164 multiplet=0.097 approx=0.100
# lambda=0.4: empty=0.670 single=0.268 multiplet=0.187 approx=0.200
```


{{< figure src="images/sc-spatial/poisson-loading.png" caption="**Fig. 8 | Poisson loading of cells into droplets.** **a**, Probability that a droplet is empty, holds one cell or holds two or more cells, as a function of the mean number of cells per droplet, λ. **b**, Multiplet rate among occupied droplets from equation (2) (solid) and its approximation λ/2 (dashed); at λ = 0.1 the rate is 4.9%. Curves computed from the Poisson distribution." >}}

In practice, the rule of thumb for Next GEM chemistry was about 0.8% multiplets per 1,000 cells recovered, and the vendor states that GEM-X roughly halves this ([10x Genomics: Chromium](https://www.10xgenomics.com/platforms/chromium)). A doublet of two different cell types (**heterotypic**) creates a false "hybrid cell type" and must be removed during QC (Section [7.4]({{< relref "/sc-spatial/07-fastq-to-counts.md#74-doublets" >}})); a doublet of two cells of the same type (**homotypic**) is harder to detect but also less harmful.

### The other families in brief

**Plate-based** methods (Smart-seq2 ([Picelli et al. 2013](https://doi.org/10.1038/nmeth.2639)), Smart-seq3 ([Hagemann-Jensen et al. 2020](https://doi.org/10.1038/s41587-020-0497-0))) sort each cell into a well by FACS and read the full length of each transcript, so isoforms and genetic variants become visible; they suit deep profiling of a few hundred rare cells. **Microwell** systems (BD Rhapsody) let cells settle into hundreds of thousands of tiny wells together with barcoded beads. **Split-pool** or combinatorial indexing (Parse Evercode, based on SPLiT-seq ([Rosenberg et al. 2018](https://doi.org/10.1126/science.aam8999))) never isolates cells: fixed cells are split across wells, each well adds a barcode, cells are pooled and split again, and after three or four rounds the number of barcode combinations is so large that almost every cell carries a unique one. This scales to millions of cells and underlies large perturbation datasets such as Tahoe-100M ([Zhang et al. 2025](https://doi.org/10.1101/2025.02.20.639398)). **Long-read** methods sequence barcoded full-length cDNA to study isoforms per cell.

#### Combinatorial indexing at million-cell scale

Droplet systems isolate each cell physically, so throughput is limited by the number of droplets a chip can make. Split-pool methods isolate cells chemically: the cell itself is the reaction vessel, and a label is built round by round.

1. **Fix** cells or nuclei so that RNA stays inside them.
2. **Round 1.** Distribute fixed cells into wells; in each well, in-cell reverse transcription adds a well-specific barcode. Because round 1 happens before mixing, it can also record which sample each cell came from, so sample multiplexing is free.
3. **Pool and split.** Mix all wells, then redistribute at random into new wells.
4. **Rounds 2 and 3.** Ligate a second and then a third well-specific barcode. Pool and split between rounds.
5. **Lyse and split into sublibraries.** Each sublibrary receives its own PCR index. A cell is identified by the whole path: round 1 + round 2 + round 3 + sublibrary index.

SPLiT-seq used 48, 96 and 96 wells in the three rounds and 8 sublibrary indices, giving $48 \times 96 \times 96 = 442{,}368$ combinations before the sublibrary index and $442{,}368 \times 8 = 3{,}538{,}944$ with it ([library structure](https://scg-lib-structs.readthedocs.io/en/latest/ge/SPLiT-seq.html); [Rosenberg et al. 2018](https://doi.org/10.1126/science.aam8999)), and was applied to 156,049 nuclei from mouse brain and spinal cord. The three-level sci-RNA-seq3 design used nuclei and profiled around two million cells from mouse embryos ([Cao et al. 2019](https://doi.org/10.1038/s41586-019-0969-x)). Commercial kits such as Parse Evercode and Scale Bio are derived from these designs; check each kit's current barcode counts and minimum input in its documentation.

**The collision problem.** A droplet has a physical doublet rate set by Poisson loading. A split-pool run has no droplets, so the multiplet rate is a **barcode collision**: two different cells follow the same path and receive the same combination. If $N$ cells are assigned independently and uniformly to $B$ combinations, the chance that a given cell shares its barcode with at least one other cell is

$$
P(\text{collision}) = 1 - \left(1 - \frac{1}{B}\right)^{N-1} \approx 1 - e^{-(N-1)/B} \approx \frac{N-1}{B} \quad \text{for } N \ll B. \tag{3}
$$

> [!NOTE] Worked example: collisions in a 442,368-barcode design
>
> Take $B = 442{,}368$ (three rounds only). Applying equation (3):
>
> | Cells $N$ | $P(\text{collision})$ per cell | Expected colliding pairs $N(N-1)/(2B)$ |
> |---|---|---|
> | 1,000 | 0.23% | 1.1 |
> | 10,000 | 2.23% | 113 |
> | 100,000 | 20.2% | 11,303 |
> | 1,000,000 | 89.6% | 1,130,280 |
>
> With 1,000 cells, the chance that *some* pair collides is $1 - e^{-1000 \times 999 / (2 \times 442368)} = 67.7\%$ (a birthday-problem effect), but only 0.23% of cells are involved. A 5% collision rate is reached at $N = -\ln(0.95) \times B \approx 22{,}691$ cells, and 1% at about 4,446 cells.
>
> How do these designs reach a million cells, then? The sublibrary index. If 100,000 cells are divided over 8 sublibraries, each holds 12,500 cells and the collision rate is $1 - e^{-12499/442368} = 2.79\%$; with all 3,538,944 combinations, 1,000,000 cells would give $1 - e^{-999999 / 3538944} = 24.6\%$. A fourth ligation round of 96 wells would raise $B$ to $48 \times 96^3 = 42{,}467{,}328$, and 1,000,000 cells would then collide at 2.33%. In practice, kits sequence only a fraction of the fixed cells in each sublibrary, so the cells in the library are far fewer than the cells that were fixed.

**Practical consequences.** Colliding cells look like doublets with about twice the usual UMIs; flag them with a doublet detector (Section [7.4]({{< relref "/sc-spatial/07-fastq-to-counts.md#74-doublets" >}})). Equation (3) assumes uniform usage of barcodes; unequal well loading makes the real rate higher. Split-pool libraries usually give fewer UMIs per cell than droplets, so check the knee plot before choosing a threshold. Choose split-pool when you need more than about $10^5$ cells, many samples or conditions, or fixed material, and when you can afford to lose the cells that never enter the library; choose droplets for small, precious or fresh samples, where $10^3$ to $10^4$ cells are enough.

#### Cost per cell

The cost per cell is $(C_{\text{prep}} + C_{\text{seq}}) / N_{\text{cells}}$, where sequencing cost is $N_{\text{cells}} \times d \times c$ for depth $d$ (read pairs per cell) and price $c$ per read pair. Prices vary by laboratory, kit and year, so the numbers below are illustrative assumptions, not quotes: replace them with your own.

> [!NOTE] Worked example: cost per cell and per donor (illustrative prices)
>
> Assume sequencing at 4 USD per million read pairs.
>
> **Droplet run.** Library kit 1,000 USD for 10,000 recovered cells at 20,000 read pairs per cell: sequencing $10{,}000 \times 20{,}000 / 10^6 \times 4 = 800$ USD; total 1,800 USD; **0.18 USD per cell**.
>
> **Split-pool run.** Kit 8,000 USD for 100,000 cells at 5,000 read pairs per cell: sequencing $100{,}000 \times 5{,}000 / 10^6 \times 4 = 2{,}000$ USD; total 10,000 USD; **0.10 USD per cell**.
>
> Per cell, split-pool is cheaper, but per cell is the wrong denominator. If the study needs 1,000 cells per donor, one 20,000 USD budget buys $20{,}000 / 0.18 / 1{,}000 \approx 111$ donors on droplets or $20{,}000 / 0.10 / 1{,}000 = 200$ donors on split-pool, before counting the cost of pooling, hashing, sequencing at the lower depth and the lower sensitivity per cell. If instead the biology needs 5,000 cells per donor (rare cell types), the figure falls to about 22 donors on droplets. The right comparison is cost per *donor at the required power*, with depth chosen to detect the genes that matter, not the cheapest cost per cell.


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

## 2.6 Analysis models

The wet-lab choices of this section each correspond to a simple probabilistic model, which is what lets us predict doublet rates, assign donors and set depth before spending money.

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Poisson loading | Cells enter droplets independently at random with mean $\lambda$ | Empty, single and multiplet fractions; choosing the cell load | Equation (2); vendor calculators | Cell clumps and bead variation break independence; real multiplet rate is higher when samples clump |
| Birthday / collision model | Cells take barcode combinations independently and uniformly | Multiplet rate in split-pool; choosing cells per sublibrary | Equation (3) | Unequal well loading raises the rate |
| Directional UMI network | Sequencing errors are rare single-base changes of a high-count UMI | Collapsing UMIs to molecules | UMI-tools ([Smith et al. 2017](https://doi.org/10.1101/gr.209601.116)), Cell Ranger | Very short UMIs or very deep data cause real collisions |
| Library complexity extrapolation | Reads sample a finite pool of molecules; new molecules appear at a decaying rate | Predicting returns from deeper sequencing | Sequencing saturation; preseq ([Daley and Smith 2013](https://doi.org/10.1038/nmeth.2375)) | Saturation hides cell-to-cell differences in complexity |
| Ambient RNA mixture | Each droplet's counts are the cell's own plus a contamination profile from the supernatant | Removing ambient RNA | SoupX ([Young and Behjati 2020](https://doi.org/10.1093/gigascience/giaa151)), CellBender ([Fleming et al. 2023](https://doi.org/10.1038/s41592-023-01943-7)) | Estimated from empty droplets, which may not represent the contaminant; can over-correct |
| Simulated-doublet classifier | A doublet resembles the average of two real cells | Doublet detection from expression | Scrublet ([Wolock et al. 2019](https://doi.org/10.1016/j.cels.2018.11.005)), DoubletFinder ([McGinnis et al. 2019](https://doi.org/10.1016/j.cels.2019.03.003)) | Homotypic doublets are missed; rate must be set |
| Genotype mixture model | Each cell is a singlet or doublet of donors with known or latent genotypes; alt-read counts are binomial given genotype and error rate | Donor assignment and cross-donor doublets in pooled runs | demuxlet, souporcell, vireo | Needs genetically distinct donors and enough SNP reads |
| Hashtag classification | Each hash has a bimodal count distribution: high in labelled cells, low in background | Sample assignment from HTO or MULTI-seq counts | HTODemux, MULTIseq demultiplexing | Needs clean separation; misses same-sample doublets |

**Which to choose.** Predict first, then correct. Use the Poisson and collision models before the run to set the load and the number of cells per sublibrary. After the run, expect the data to carry three kinds of noise: ambient RNA (correct with a mixture model), doublets (use the genotype or hashtag label if the design has one, because it is the strongest evidence, and a simulated-doublet classifier if not) and sequencing duplicates (UMI collapsing). Use library complexity extrapolation to decide whether to sequence deeper or load more cells.

**Code: MAD-based QC and a simulated-doublet score.** Flag cells whose total counts, detected genes or top-gene share lie more than 5 median absolute deviations (MADs) from the median, and whose mitochondrial fraction lies more than 3 MADs above it, following the scverse best-practice convention; then score doublets with scanpy's Scrublet implementation. Run on the 10x 1k PBMC matrix of Section 2.10 with scanpy 1.13 (about 1 minute on 2 cores): 188 of 1,222 cells were flagged by the MAD rules, and Scrublet with `expected_doublet_rate=0.01` labelled 12 cells as predicted doublets. The first number shows how strict a fixed-MAD rule can be on a dataset with a high median mitochondrial fraction (10.3% here); inspect the distributions before filtering.

```python
import numpy as np, scanpy as sc
from scipy.stats import median_abs_deviation

adata = sc.read_10x_h5("pbmc_1k_v3_filtered_feature_bc_matrix.h5"); adata.var_names_make_unique()
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=[20], log1p=True, inplace=True)

def is_outlier(adata, metric, nmads):
    x = adata.obs[metric]; d = median_abs_deviation(x)
    return (x < np.median(x) - nmads * d) | (x > np.median(x) + nmads * d)

adata.obs["outlier"] = (is_outlier(adata, "log1p_total_counts", 5)
                        | is_outlier(adata, "log1p_n_genes_by_counts", 5)
                        | is_outlier(adata, "pct_counts_in_top_20_genes", 5))
adata.obs["mt_outlier"] = is_outlier(adata, "pct_counts_mt", 3)
print(adata.obs["outlier"].sum(), adata.obs["mt_outlier"].sum(), (adata.obs["outlier"] | adata.obs["mt_outlier"]).sum())

sc.pp.scrublet(adata, expected_doublet_rate=0.01)   # adds doublet_score and predicted_doublet to adata.obs
print(adata.obs["predicted_doublet"].sum())
```


## 2.7 Research directions and applications

### 2.7.1 Research directions

- **Fixed RNA at larger scale.** The vendor reports that the Flex Apex release multiplexes up to 384 samples per plate (Section 2.1); independent benchmarks of this version against 3' data from the same specimens are still limited.
- **Matched-sample benchmarks.** Studies of paired FFPE and fresh or frozen tissue are establishing which signals transfer and which do not (cell types and pathway scores transfer well; single-gene levels and UMI yield differ) ([Trinks et al. 2024](https://doi.org/10.1007/s13402-024-00922-0); [Yan et al. 2026](https://doi.org/10.3389/fgene.2026.1755978)).
- **Perturbation at scale.** Split-pool and fixed-cell chemistries underlie very large perturbation atlases such as Tahoe-100M ([Zhang et al. 2025](https://doi.org/10.1101/2025.02.20.639398), *preprint*).
- **Population-scale pooled designs.** Hundreds of donors per study are now achieved by pooling and genetic demultiplexing, which couples single-cell data to genotype ([Yazar et al. 2022](https://doi.org/10.1126/science.abf3041); [Perez et al. 2022](https://doi.org/10.1126/science.abf1970)); the Asian Immune Diversity Atlas extends this to 619 donors in 5 Asian countries ([Kock et al. 2025](https://doi.org/10.1016/j.cell.2025.02.017)).
- **Standardised reporting.** The preparation (cells or nuclei, fresh, frozen or FFPE, dissociation temperature, chemistry and probe-set version) should be recorded for every sample, since each leaves a signature in the matrix.

### 2.7.2 Applications

- **Retrospective clinical cohorts.** FFPE blocks come with years of outcome follow-up. Fixed-RNA profiling allows single-cell analysis of such blocks, for instance across disease stages of one tumour type.
- **Vietnam.** A Vietnam–Japan group profiled 40,401 cells across treatment-naive, post-chemotherapy, recurrent and lung-metastatic osteosarcoma with Flex, and reported a metastasis-enriched tumour subpopulation and a macrophage state specific to metastasis ([Nguyen et al. 2026](https://doi.org/10.1016/j.jbo.2026.100781)). It illustrates how a fixed-RNA design lets a hospital collect samples across clinical stages and process them together.
- **Pooled cohort studies.** Pooling genetically distinct donors cuts cost and batch effects in cell-type-specific eQTL and case-control studies.

## 2.8 Exercises

<details>
<summary>Exercise 2.1. Poisson loading (computation)</summary>

At a mean load of $\lambda = 0.05$ cells per droplet, what fraction of occupied droplets are multiplets?

**Answer.** $e^{-0.05} = 0.9512$; one cell: $0.05 \times 0.9512 = 0.0476$; two or more: $1 - 0.9512 - 0.0476 = 0.0012$. Occupied: $1 - 0.9512 = 0.0488$. Multiplet fraction $= 0.0012 / 0.0488 \approx 2.5\%$, close to $\lambda / 2 = 2.5\%$. Halving the load halves the multiplet rate but also halves the number of cells recovered per droplet.

</details>

<details>
<summary>Exercise 2.2. Barcode collisions (computation and design)</summary>

A split-pool run uses 48, 96 and 96 wells in three rounds. (a) What fraction of cells collide if 50,000 cells are in one sublibrary? (b) How many cells per sublibrary keep the collision rate at or below 1%? (c) With 8 sublibraries, how many cells in total can be loaded at this limit?

**Answer.** (a) $B = 442{,}368$; $1 - e^{-49999/442368} = 10.7\%$. (b) $N \approx -\ln(0.99) \times B \approx 4{,}446$. (c) $8 \times 4{,}446 \approx 35{,}568$ cells, about 35,000 in total. Halving the target collision rate requires halving the cells per sublibrary or adding a fourth barcoding round.

</details>

<details>
<summary>Exercise 2.3. Pool design with genetic demultiplexing (design)</summary>

A lab pools 12 unrelated donors and super-loads a chip to $\lambda = 0.4$. (a) What fraction of multiplets will be invisible to genetic demultiplexing, and what share of occupied droplets is that? (b) A reviewer asks you to include a before-treatment and an after-treatment sample from each donor in the same pool. What must you change?

**Answer.** (a) Multiplet fraction among occupied droplets at $\lambda = 0.4$ is 18.7% (Section 2.3). Same-donor pairs are $1/12 = 8.3\%$ of multiplets, giving $18.7\% / 12 \approx 1.56\%$ of occupied droplets that remain undetected, an upper bound. (b) Genotype cannot separate two samples from the same donor. Add a second label, such as hashtag oligos or MULTI-seq barcodes for treatment, or pool before and after samples in separate lanes. The hash resolves the sample and the genotype resolves the donor.

</details>

<details>
<summary>Exercise 2.4. Choosing a chemistry (decision)</summary>

You have 40 archival FFPE tumour blocks with 5-year follow-up and want to compare the immune compartment between responders and non-responders. Which prep and chemistry do you choose, and what two controls do you include?

**Answer.** Fixed-RNA (Flex) chemistry on cells or nuclei isolated from FFPE curls, because poly(A) capture fails on cross-linked, fragmented RNA. Pool samples with probe barcodes and spread responders and non-responders over every run (never let batch coincide with response, Fig. 6). Controls: (i) at least a few matched fresh or frozen samples, to check which signals transfer; (ii) the probe-set gene list, so that every analysis is restricted to genes that are actually measured. Treat the patient, not the cell, as the replicate (Section 1.2).

</details>


## 2.9 Public datasets for single-cell technology

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| 10x Genomics 1k PBMCs, v3 chemistry | Files `pbmc_1k_v3_*` on `cf.10xgenomics.com` | One healthy donor, 3' v3 chemistry; Cell Ranger 3.0.0 reports 1,222 cells, 54,502 mean reads per cell, median 1,919 genes and 6,628 UMIs per cell | 5.4 MB filtered matrix; 130 MB raw matrix; 5.5 GB FASTQ | Raw versus filtered matrices, ambient RNA, QC thresholds, rerunning Cell Ranger |
| 10x Genomics 3k PBMCs | `pbmc3k_filtered_gene_bc_matrices.tar.gz`; scanpy `sc.datasets.pbmc3k()` | About 2,700 cells from a healthy donor, older v1 chemistry | 7.6 MB | Teaching; comparison with v3 depth |
| Cell hashing (Stoeckius et al.) | GEO GSE108313 | Eight samples labelled with oligo-tagged antibody pools and run together; includes super-loaded runs | 60 MB RAW archive | Hashtag demultiplexing and multiplet identification |
| Multiplexed lupus PBMC (Kang et al.) | GEO GSE96583 | Pools of donors separated by genotype (demuxlet), control versus stimulated | 73 MB RAW archive | Genetic demultiplexing labels; donor effects |
| Mouse organogenesis, sci-RNA-seq3 (Cao et al.) | GEO GSE119945 | About 2 million cells from 61 embryos, combinatorial indexing | 3.7 GB count file; 101 MB cell annotation | Cost per cell and scale (Section 2.3); needs a large-memory machine for the full matrix |

## 2.10 Try it on real data

**Question.** What do the raw and filtered matrices of a standard 3' run look like, and how many UMIs sit outside the cells called? This covers Sections 2.3 and 2.4 on real data.

**Dataset.** 10x Genomics "1k PBMCs from a Healthy Donor, v3 chemistry" (Cell Ranger 3.0.0, human GRCh38; 33,538 features in this release). Downloads: 5.4 MB filtered matrix, 130 MB raw matrix, 0.7 KB metrics file.

```bash
B=https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_1k_v3
wget $B/pbmc_1k_v3_filtered_feature_bc_matrix.h5 $B/pbmc_1k_v3_raw_feature_bc_matrix.h5 $B/pbmc_1k_v3_metrics_summary.csv
```

**Step 1: count UMIs inside and outside the called cells.** Python 3.13, scanpy 1.13; about 1 minute on 2 cores, under 4 GB (the raw matrix has 6.8 million barcode columns).

```python
import numpy as np, scanpy as sc

raw = sc.read_10x_h5("pbmc_1k_v3_raw_feature_bc_matrix.h5")
filt = sc.read_10x_h5("pbmc_1k_v3_filtered_feature_bc_matrix.h5")
tot = np.asarray(raw.X.sum(1)).ravel()                       # UMIs per barcode
is_cell = raw.obs_names.isin(filt.obs_names)
print(raw.n_obs, int((tot > 0).sum()), filt.n_obs)
print("UMI fraction in called cells:", round(tot[is_cell].sum() / tot.sum(), 3))
print("min UMIs in a called cell:", int(tot[is_cell].min()))
amb = np.asarray(raw.X[(~is_cell) & (tot > 0) & (tot < 100)].sum(0)).ravel()   # likely ambient barcodes
print(list(raw.var_names[np.argsort(-amb)[:6]]))
```

**Sanity check.** Expected output: 6,794,880 barcodes in the raw matrix, 234,600 with at least one UMI, 1,222 called cells; 90.6% of UMIs in called cells (the vendor's separate metric is 94.9% of reads in cells); the smallest called cell has 503 UMIs; and the most abundant genes in low-count barcodes are `MALAT1`, `MT-CO3`, `MT-CO1`, `MT-CO2`, `MT-ATP6`, `EEF1A1`: the ambient profile, which is what SoupX and CellBender model (Section 2.6). Then compare the median of `filt.X.sum(1)` with the vendor's 6,628 UMIs per cell.

**Step 2 (optional, not executed here): rerun Cell Ranger from FASTQ.** Needs the 5.5 GB FASTQ archive and the 11.4 GB GRCh38-2020-A reference; Cell Ranger runs on a Linux server; 16 cores and 64 GB (the values in the command) is a typical setting, and a run of this size should take on the order of an hour (an estimate, not measured). Expect the cell count and medians to be close to, not identical with, the 2019 release because the reference and algorithm have changed.

```bash
wget https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_1k_v3/pbmc_1k_v3_fastqs.tar && tar xf pbmc_1k_v3_fastqs.tar
wget https://cf.10xgenomics.com/supp/cell-exp/refdata-gex-GRCh38-2020-A.tar.gz && tar xzf refdata-gex-GRCh38-2020-A.tar.gz
# not executed here
cellranger count --id=pbmc1k --transcriptome=refdata-gex-GRCh38-2020-A \
    --fastqs=pbmc_1k_v3_fastqs --sample=pbmc_1k_v3 --create-bam=false --localcores=16 --localmem=64
```

The sample name `pbmc_1k_v3` is the FASTQ file prefix used in the vendor's release (not checked here: confirm it with `ls pbmc_1k_v3_fastqs`).
