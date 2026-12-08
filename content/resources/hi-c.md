---
title: "8. Hi-C and the 3D genome"
linkTitle: "8. Hi-C & 3D genome"
weight: 8
math: true
---

How chromosomes fold: compartments, domains and loops, from bulk and single-cell contact maps, and how contact data connect non-coding GWAS variants to their target genes.

## 1. Beginner

### 1.1 What is measured

{{< figure src="images/guide/g8_hic.jpg" caption="**Fig. 8.1 | Hi-C and the levels of genome folding.** **a**, Hi-C workflow. Formaldehyde crosslinking fixes contacts in the nucleus; restriction digestion cuts the chromatin; ends are filled in with biotin and joined by proximity ligation, so that loci close in 3D space form chimeric fragments; after shearing, streptavidin pull-down keeps the junctions for paired-end sequencing. **b**, Levels of organisation seen in the data: chromosome territories, A/B compartments, topologically associating domains (TADs) and chromatin loops anchored by CTCF and cohesin. Created in BioRender." >}}

Hi-C ([Lieberman-Aiden et al. 2009](https://doi.org/10.1126/science.1181369)) turns 3D proximity into sequence. Each valid read pair says "these two loci were near each other in some cell"; a library is a population average over millions of cells. Variants:

| Assay | Change from Hi-C | What it adds |
|---|---|---|
| in situ Hi-C ([Rao et al. 2014](https://doi.org/10.1016/j.cell.2014.11.021)) | Ligation inside intact nuclei; 4-cutter enzyme | Fewer random ligations; kilobase maps and loops |
| Micro-C ([Krietenstein et al. 2020](https://doi.org/10.1016/j.molcel.2020.03.003)) | MNase digestion | Nucleosome resolution; sharper loops and stripes |
| Multi-enzyme Hi-C | Several restriction enzymes | More even coverage ([Akgol Oksuz et al. 2021](https://doi.org/10.1038/s41592-021-01248-7) compared protocols systematically) |
| Pore-C ([Deshpande et al. 2022](https://doi.org/10.1038/s41587-022-01289-z)) | Long reads through whole ligation concatemers | Several loci that meet at once (multi-way contacts) |
| Capture Hi-C, HiChIP | Enrich for promoters or a bound protein | Depth where it matters, at lower cost |

### 1.2 Three levels of structure

| Structure | Scale | Signature in the map | Mechanism |
|---|---|---|---|
| A/B compartments | Megabases | Checkerboard: active (A) regions contact other A regions, inactive (B) contact B | Phase separation of active and inactive chromatin |
| TADs | 100 kb – 1 Mb | Squares along the diagonal: more contacts inside than across | Loop extrusion by cohesin, stopped at CTCF |
| Loops | Points | Dots off the diagonal, usually between convergent CTCF motifs | Same, at the stopping points |

Loop extrusion ([Sanborn et al. 2015](https://doi.org/10.1073/pnas.1518552112); [Fudenberg et al. 2016](https://doi.org/10.1016/j.celrep.2016.04.085)) explains why loop anchors have CTCF motifs pointing at each other: cohesin reels in chromatin until it meets CTCF bound in the blocking orientation. The experiments agree: removing cohesin erases loops and TADs within hours while compartments remain, and even strengthen ([Rao et al. 2017](https://doi.org/10.1016/j.cell.2017.09.026)); degrading CTCF erases most TAD boundaries ([Nora et al. 2017](https://doi.org/10.1016/j.cell.2017.05.004)). So TADs and compartments are made by different processes.

### 1.3 Files

`.pairs` (one line per contact) → binned matrices in `.cool`/`.mcool` (cooler, [Abdennur and Mirny 2020](https://doi.org/10.1093/bioinformatics/btz540)) or `.hic` (Juicer, [Durand et al. 2016](https://doi.org/10.1016/j.cels.2016.07.002)). An `.mcool` stores the same data at several bin sizes. Resolution is the bin size you can trust, and it follows depth.

> **Worked example: how deep for 5 kb bins?** The human genome at 5 kb has $3.1 \times 10^9 / 5000 = 620{,}000$ bins. Rao et al. called a resolution usable when about 80% of bins have at least 1,000 contacts. Each contact touches two bins, so the minimum is about $620{,}000 \times 1000 / 2 = 3.1 \times 10^8$ valid contacts, and uneven coverage pushes the real number higher. Loop calling at kilobase resolution needs billions of contacts; compartments at 100 kb need tens of millions.

### 1.4 Worked example: matrix balancing (ICE)

Some bins are sequenced more than others (GC content, mappability, enzyme sites). Iterative correction ([Imakaev et al. 2012](https://doi.org/10.1038/nmeth.2148)) assumes every bin should be equally "visible". Take

$$
O = \begin{pmatrix} 0 & 4 & 2 \\ 4 & 0 & 6 \\ 2 & 6 & 0 \end{pmatrix},
\qquad \text{row sums} = (6, 10, 8),\ \text{mean} = 8 .
$$

Step 1. Biases $b = (6/8,\ 10/8,\ 8/8) = (0.75,\ 1.25,\ 1.00)$.

Step 2. Divide each entry by the product of its two biases: $O_{12} = 4/(0.75 \times 1.25) = 4.27$, $O_{13} = 2/0.75 = 2.67$, $O_{23} = 6/1.25 = 4.80$.

Step 3. Recompute row sums (6.94, 9.07, 7.47) and repeat until they are equal. Juicer's KR balancing reaches the same fixed point by a faster solver.

### 1.5 Worked example: distance decay P(s)

{{< figure src="images/guide/g8_contact.png" caption="**Fig. 8.2 | Contact frequency falls with genomic distance.** **a**, Contact map (log₁₀ counts) with TADs as squares on the diagonal, loops as dots at TAD corners and a weak compartment pattern. **b**, Mean contact frequency as a function of genomic distance, *P*(*s*), on log–log axes; dashed line, slope −1. Data are simulated (240 bins of 10 kb; Poisson counts)." >}}

Contacts fall steeply with distance. If loci 50 kb apart have 200 contacts on average and loci 500 kb apart have 20,

$$
\text{slope} = \frac{\log_{10}(20/200)}{\log_{10}(500/50)} = \frac{-1}{1} = -1 .
$$

A slope near −1 was the first evidence for a "fractal globule" model ([Lieberman-Aiden et al. 2009](https://doi.org/10.1126/science.1181369)); an unknotted equilibrium polymer predicts −1.5. In practice P(s) is a QC and a phenotype: mitotic chromosomes, cohesin loss and differentiation all change its shape.

Because distance dominates every map, analyses use **observed/expected**: each balanced entry divided by the mean at its distance. In Fig. 8.2a the TADs and loops only become obvious features against this expectation.

### 1.6 Worked example: compartments from the eigenvector

Take four 1-Mb bins whose observed/expected values (diagonal set to 1) alternate:

$$
\begin{pmatrix} 1 & 0.6 & 1.4 & 0.6 \\ 0.6 & 1 & 0.6 & 1.4 \\ 1.4 & 0.6 & 1 & 0.6 \\ 0.6 & 1.4 & 0.6 & 1 \end{pmatrix}.
$$

Rows 1 and 3 rise and fall together (Pearson $r = 0.64$); rows 1 and 2 move oppositely ($r = -0.82$). The first eigenvector of this correlation matrix is $(+\tfrac12, -\tfrac12, +\tfrac12, -\tfrac12)$: bins 1 and 3 form one compartment and bins 2 and 4 the other. The sign is arbitrary, so it is flipped to make the gene-rich, GC-rich group positive, called A. Compartments are computed per chromosome arm at 50–250 kb resolution.

### 1.7 Worked example: insulation score for TAD boundaries

Slide a square of, say, 10 bins along the diagonal and sum the contacts it covers; at a boundary the square spans two domains and catches few contacts ([Crane et al. 2015](https://doi.org/10.1038/nature14450)). For four positions with sums 120, 118, 40 and 115 (mean 98.25), the normalised score $\log_2(\text{sum}/\text{mean})$ is

$$
(0.29,\ 0.26,\ -1.30,\ 0.23).
$$

The local minimum at the third position is a boundary; its depth (here about 1.5 units below its neighbours) is the boundary strength. Insulation depends on the window: small windows find small domains, large windows find large ones, which is one reason TAD callers disagree.

### 1.8 Worked example: is a loop real? (APA)

Aggregate peak analysis stacks the 21 × 21-pixel neighbourhoods of all called loops and compares the centre pixel with the lower-left corner (pixels nearer the diagonal, outside the loop). If the summed centre is 50 and the lower-left mean is 20, then APA = 50/20 = 2.5. Values well above 1 mean the set of loops is enriched as a whole; individual loops can still be false.

## 2. Intermediate: the workflow

{{< figure src="images/guide/g8_workflow.png" caption="**Fig. 8.3 | Hi-C processing from read pairs to features.** The two ends of each read pair are aligned separately because the halves of a chimeric fragment come from different loci; pairtools then parses, deduplicates and filters pairs before binning (.cool/.mcool) and balancing (ICE or KR). Observed/expected matrices are used to call compartments (eigenvector, 100 kb), TADs (insulation, Arrowhead) and loops (HiCCUPS, Mustache); the same contacts support SV detection, phasing and scaffolding. Quality control: valid pairs, cis/trans ratio, fraction of cis contacts > 20 kb and duplication rate; usable resolution follows sequencing depth. Schematic." >}}

| Step | Tools | Notes |
|---|---|---|
| Align | bwa mem (`-SP5M`), chromap | Align read ends separately; keep chimeric alignments |
| Parse and filter | pairtools ([Open2C et al. 2024](https://doi.org/10.1371/journal.pcbi.1012164)); HiC-Pro; Juicer | Remove duplicates, dangling ends, self-circles, low MAPQ |
| Bin and balance | cooler, Juicer KR | |
| Expected, compartments, insulation, dots | cooltools ([Open2C et al. 2024](https://doi.org/10.1371/journal.pcbi.1012067)) | One library for most downstream steps |
| TADs | Insulation score, Arrowhead, SpectralTAD, OnTAD | |
| Loops | HiCCUPS, Mustache ([Roayaei Ardakany et al. 2020](https://doi.org/10.1186/s13059-020-02167-0)), Chromosight, Peakachu | |
| Pipelines | nf-core/hic, 4DN distiller | |

> **Worked example: QC from a library summary.** 200 M read pairs; 160 M with both ends uniquely mapped; 140 M valid pairs after removing dangling ends and self-circles; 12% duplicates leave 123 M unique contacts. Of these, 18% are trans (between chromosomes) and 45% are cis contacts farther apart than 20 kb. High trans fractions mean random ligation (poor nuclei integrity); few long-range cis contacts mean undigested or unligated fragments. Compare each number with libraries of the same protocol, and look at the duplication rate as you sequence deeper: it tells you when the library is exhausted.

**Pitfalls.** Comparing samples of different depth (downsample to equal valid pairs first); differential Hi-C at single pixels without replicates (use tools that model replicates, such as diffHic or multiHiCcompare); calling loops on a map that is too shallow for the bin size; reading a translocation as a "long-range interaction" (it appears as a block of trans contacts with a sharp edge).

## 3. Advanced

### 3.1 Benchmarks

- **TAD callers** disagree: [Forcato et al. 2017](https://doi.org/10.1038/nmeth.4325) found poor concordance among callers. A 2024 comparison of hierarchical callers ([Nat Commun 2024](https://doi.org/10.1038/s41467-024-48593-7)) found SpectralTAD, OnTAD and Arrowhead among the most reproducible. Report the caller and parameters, and treat TAD boundaries as probabilistic.
- **Loop callers**: in a comparison of 11 callers ([Chowdhury et al. 2024](https://doi.org/10.1186/s12859-024-05713-w)), Mustache gave stable loop counts across depths and HiCCUPS, Mustache and Peakachu were among the fastest.

### 3.2 Hi-C beyond folding

Contact frequency is highest between neighbours on the same molecule, so the same data:

- **Scaffold assemblies** (every T2T and HPRC assembly uses Hi-C or a relative), and separate the two parental haplotypes in trio-free assemblies.
- **Detect SVs**: translocations and large inversions produce block-shaped signals off the diagonal (hic_breakfinder, [Dixon et al. 2018](https://doi.org/10.1038/s41588-018-0195-8)); see [structural variants](../genetic-variation/#38-structural-variants).
- **Phase** heterozygous SNPs over megabases.

### 3.3 Disease through broken domains

Deleting or inverting a TAD boundary lets an enhancer reach a gene it normally cannot: at the *EPHA4* locus this causes limb malformations ([Lupiáñez et al. 2015](https://doi.org/10.1016/j.cell.2015.04.004)). In *IDH*-mutant gliomas, hypermethylation of a CTCF site weakens a boundary and activates *PDGFRA* ([Flavahan et al. 2016](https://doi.org/10.1038/nature16490)), a direct link between [DNA methylation](../dna-methylation/) and folding. Interpreting a non-coding SV therefore means asking which boundaries it moves.

### 3.4 Single-cell Hi-C

A single cell gives only thousands to a few hundred thousand contacts, so maps are imputed or embedded.

| Tool | Approach | Status |
|---|---|---|
| scHiCluster ([Zhou et al. 2019](https://doi.org/10.1073/pnas.1901423116)) | Convolution and random-walk imputation, then clustering | — |
| Higashi ([Zhang et al. 2022](https://doi.org/10.1038/s41587-021-01034-y)) | Hypergraph neural network | Active |
| Fast-Higashi ([2022](https://doi.org/10.1016/j.cels.2022.09.004)) | Tensor decomposition | No release since 2022 |

The most complete benchmark ([Plummer et al. 2025](https://doi.org/10.1038/s41467-025-64186-4)) ran 13 pipelines on 10 datasets: Higashi and Va3DE performed best overall, a generic SnapATAC2-style embedding came close at a fraction of the compute cost, no tool won on every dataset, and preprocessing choices mattered as much as the method.

Joint assays measure folding and expression in the same cell: HiRES ([Liu et al. 2023](https://doi.org/10.1126/science.adg3797)) and GAGE-seq ([Zhou et al. 2024](https://doi.org/10.1038/s41588-024-01745-3)).

### 3.5 Predicting folding from sequence

Akita ([Fudenberg et al. 2020](https://doi.org/10.1038/s41592-020-0958-x)) predicts a contact map from 1 Mb of sequence and can score the effect of a variant or deletion on folding, *in silico*. Such models are useful for ranking candidate SVs, not for proving an effect.

## 4. Future directions (2024–2026)

- Multi-way contacts from long reads (Pore-C), which show which three or more loci meet at once.
- Combined imaging and sequencing of 3D structure in single cells.
- Pangenome-aware Hi-C mapping, which matters at SVs and segmental duplications.
- Caution about deep-learning "enhancement" of low-depth maps: recent benchmarks report that enhanced maps rarely recover loops better than simpler baselines once depths differ from training data.

## 5. Bridge to statistical genetics

Most GWAS variants are non-coding and act on genes that are not the nearest one. Contact data link enhancers to promoters. The Activity-by-Contact model ([Fulco et al. 2019](https://doi.org/10.1038/s41588-019-0538-0); [Nasser et al. 2021](https://doi.org/10.1038/s41586-021-03446-x)) scores each enhancer–gene pair as

$$
\text{ABC}_{E,G} = \frac{A_E \times C_{E,G}}{\sum_{e} A_e \times C_{e,G}},
$$

where $A$ is enhancer activity (geometric mean of ATAC or DNase and H3K27ac signal) and $C$ is contact frequency with the gene's promoter, summed over all elements within 5 Mb.

> **Worked example.** Gene G has three candidate enhancers: E1 (activity 10, contact 0.05), E2 (4, 0.20), E3 (2, 0.10). Products are 0.5, 0.8 and 0.2, total 1.5, so the scores are 0.33, 0.53 and 0.13. E2 is the strongest regulator even though E1 is more active, because E2 is in closer contact. A GWAS credible SNP in E2 points to G even if another gene is nearer.

ABC is one of the better single predictors of the causal gene at a GWAS locus, and it works with an average Hi-C map when cell-type Hi-C is missing, since contact frequency is more conserved across cell types than activity.

## 6. Exercises

<details>
<summary>1. A map has 1.5 × 10⁸ valid contacts. Is 5 kb resolution realistic for the human genome?</summary>

No: 1.5 × 10⁸ × 2 / 620,000 ≈ 480 contacts per 5-kb bin on average, below the ~1,000 target, and many bins will have fewer. 10–25 kb is more realistic.
</details>

<details>
<summary>2. Contacts at 20 kb average 300 and at 200 kb average 15. What is the P(s) slope?</summary>

$\log_{10}(15/300)/\log_{10}(10) = \log_{10}(0.05) = -1.30$.
</details>

<details>
<summary>3. A heterozygous 300-kb deletion removes a TAD boundary next to a developmental gene. What would you look for in the patient's Hi-C or in an Akita prediction?</summary>

Loss of insulation at the deleted boundary and new contacts between the gene's promoter and enhancers in the neighbouring domain (a merged TAD). Then check whether those enhancers are active in the relevant tissue.
</details>

<details>
<summary>4. Why do cohesin depletion experiments separate TADs from compartments?</summary>

Removing cohesin abolishes loops and TADs but leaves compartments (they even sharpen), so compartments do not need loop extrusion and arise from a different mechanism.
</details>
