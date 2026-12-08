---
title: "1. Beginner"
linkTitle: "Beginner"
weight: 1
math: true
---

## 1.1 What is measured

{{< figure src="images/guide/g8_hic.jpg" caption="**Fig. 8.1 | Hi-C and the levels of genome folding.** **a**, Hi-C workflow. Formaldehyde crosslinking fixes contacts in the nucleus; restriction digestion cuts the chromatin; ends are filled in with biotin and joined by proximity ligation, so that loci close in 3D space form chimeric fragments; after shearing, streptavidin pull-down keeps the junctions for paired-end sequencing. **b**, Levels of organisation seen in the data: chromosome territories, A/B compartments, topologically associating domains (TADs) and chromatin loops anchored by CTCF and cohesin." >}}

Hi-C ([Lieberman-Aiden et al. 2009](https://doi.org/10.1126/science.1181369)) turns 3D proximity into sequence. Each valid read pair says "these two loci were near each other in some cell"; a library is a population average over millions of cells. Variants:

| Assay | Change from Hi-C | What it adds |
|---|---|---|
| in situ Hi-C ([Rao et al. 2014](https://doi.org/10.1016/j.cell.2014.11.021)) | Ligation inside intact nuclei; 4-cutter enzyme | Fewer random ligations; kilobase maps and loops |
| Micro-C ([Krietenstein et al. 2020](https://doi.org/10.1016/j.molcel.2020.03.003)) | MNase digestion | Nucleosome resolution; sharper loops and stripes |
| Multi-enzyme Hi-C | Several restriction enzymes | More even coverage ([Akgol Oksuz et al. 2021](https://doi.org/10.1038/s41592-021-01248-7) compared protocols systematically) |
| Pore-C ([Deshpande et al. 2022](https://doi.org/10.1038/s41587-022-01289-z)) | Long reads through whole ligation concatemers | Several loci that meet at once (multi-way contacts) |
| Capture Hi-C, HiChIP | Enrich for promoters or a bound protein | Depth where it matters, at lower cost |

## 1.2 Three levels of structure

| Structure | Scale | Signature in the map | Mechanism |
|---|---|---|---|
| A/B compartments | Megabases | Checkerboard: active (A) regions contact other A regions, inactive (B) contact B | Phase separation of active and inactive chromatin |
| TADs | 100 kb – 1 Mb | Squares along the diagonal: more contacts inside than across | Loop extrusion by cohesin, stopped at CTCF |
| Loops | Points | Dots off the diagonal, usually between convergent CTCF motifs | Same, at the stopping points |

Loop extrusion ([Sanborn et al. 2015](https://doi.org/10.1073/pnas.1518552112); [Fudenberg et al. 2016](https://doi.org/10.1016/j.celrep.2016.04.085)) explains why loop anchors have CTCF motifs pointing at each other: cohesin reels in chromatin until it meets CTCF bound in the blocking orientation. The experiments agree: removing cohesin erases loops and TADs within hours while compartments remain, and even strengthen ([Rao et al. 2017](https://doi.org/10.1016/j.cell.2017.09.026)); degrading CTCF erases most TAD boundaries ([Nora et al. 2017](https://doi.org/10.1016/j.cell.2017.05.004)). So TADs and compartments are made by different processes.

## 1.3 Files

`.pairs` (one line per contact) → binned matrices in `.cool`/`.mcool` (cooler, [Abdennur and Mirny 2020](https://doi.org/10.1093/bioinformatics/btz540)) or `.hic` (Juicer, [Durand et al. 2016](https://doi.org/10.1016/j.cels.2016.07.002)). An `.mcool` stores the same data at several bin sizes. Resolution is the bin size you can trust, and it follows depth.

> **Worked example: how deep for 5 kb bins?** The human genome at 5 kb has $3.1 \times 10^9 / 5000 = 620{,}000$ bins. Rao et al. called a resolution usable when about 80% of bins have at least 1,000 contacts. Each contact touches two bins, so the minimum is about $620{,}000 \times 1000 / 2 = 3.1 \times 10^8$ valid contacts, and uneven coverage pushes the real number higher. Loop calling at kilobase resolution needs billions of contacts; compartments at 100 kb need tens of millions.

## 1.4 Worked example: matrix balancing (ICE)

Some bins are sequenced more than others (GC content, mappability, enzyme sites). Iterative correction ([Imakaev et al. 2012](https://doi.org/10.1038/nmeth.2148)) assumes every bin should be equally "visible". Take

$$
O = \begin{pmatrix} 0 & 4 & 2 \\ 4 & 0 & 6 \\ 2 & 6 & 0 \end{pmatrix},
\qquad \text{row sums} = (6, 10, 8),\ \text{mean} = 8 .
$$

Step 1. Biases $b = (6/8,\ 10/8,\ 8/8) = (0.75,\ 1.25,\ 1.00)$.

Step 2. Divide each entry by the product of its two biases: $O_{12} = 4/(0.75 \times 1.25) = 4.27$, $O_{13} = 2/0.75 = 2.67$, $O_{23} = 6/1.25 = 4.80$.

Step 3. Recompute row sums (6.94, 9.07, 7.47) and repeat until they are equal. Juicer's KR balancing reaches the same fixed point by a faster solver.

## 1.5 Worked example: distance decay P(s)

{{< figure src="images/guide/g8_contact.png" caption="**Fig. 8.2 | Contact frequency falls with genomic distance.** **a**, Contact map (log₁₀ counts) with TADs as squares on the diagonal, loops as dots at TAD corners and a weak compartment pattern. **b**, Mean contact frequency as a function of genomic distance, *P*(*s*), on log–log axes; dashed line, slope −1. Data are simulated (240 bins of 10 kb; Poisson counts)." >}}

Contacts fall steeply with distance. If loci 50 kb apart have 200 contacts on average and loci 500 kb apart have 20,

$$
\text{slope} = \frac{\log_{10}(20/200)}{\log_{10}(500/50)} = \frac{-1}{1} = -1 .
$$

A slope near −1 was the first evidence for a "fractal globule" model ([Lieberman-Aiden et al. 2009](https://doi.org/10.1126/science.1181369)); an unknotted equilibrium polymer predicts −1.5. In practice P(s) is a QC and a phenotype: mitotic chromosomes, cohesin loss and differentiation all change its shape.

Because distance dominates every map, analyses use **observed/expected**: each balanced entry divided by the mean at its distance. In Fig. 8.2a the TADs and loops only become obvious features against this expectation.

## 1.6 Worked example: compartments from the eigenvector

Take four 1-Mb bins whose observed/expected values (diagonal set to 1) alternate:

$$
\begin{pmatrix} 1 & 0.6 & 1.4 & 0.6 \\ 0.6 & 1 & 0.6 & 1.4 \\ 1.4 & 0.6 & 1 & 0.6 \\ 0.6 & 1.4 & 0.6 & 1 \end{pmatrix}.
$$

Rows 1 and 3 rise and fall together (Pearson $r = 0.64$); rows 1 and 2 move oppositely ($r = -0.82$). The first eigenvector of this correlation matrix is $(+\tfrac12, -\tfrac12, +\tfrac12, -\tfrac12)$: bins 1 and 3 form one compartment and bins 2 and 4 the other. The sign is arbitrary, so it is flipped to make the gene-rich, GC-rich group positive, called A. Compartments are computed per chromosome arm at 50–250 kb resolution.

## 1.7 Worked example: insulation score for TAD boundaries

Slide a square of, say, 10 bins along the diagonal and sum the contacts it covers; at a boundary the square spans two domains and catches few contacts ([Crane et al. 2015](https://doi.org/10.1038/nature14450)). For four positions with sums 120, 118, 40 and 115 (mean 98.25), the normalised score $\log_2(\text{sum}/\text{mean})$ is

$$
(0.29,\ 0.26,\ -1.30,\ 0.23).
$$

The local minimum at the third position is a boundary; its depth (here about 1.5 units below its neighbours) is the boundary strength. Insulation depends on the window: small windows find small domains, large windows find large ones, which is one reason TAD callers disagree.

## 1.8 Worked example: is a loop real? (APA)

Aggregate peak analysis stacks the 21 × 21-pixel neighbourhoods of all called loops and compares the centre pixel with the lower-left corner (pixels nearer the diagonal, outside the loop). If the summed centre is 50 and the lower-left mean is 20, then APA = 50/20 = 2.5. Values well above 1 mean the set of loops is enriched as a whole; individual loops can still be false.

## 1.9 Public datasets to practise on

Sizes are the download sizes reported by the host at the time of checking (December 2026). The first five rows are ready-made binned matrices; GM12878 is the only one that starts from reads.

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| HFF Micro-C (test set) | cooltools test data `HFF_MicroC`, [OSF 3h9js](https://osf.io/3h9js/) | Micro-C from human foreskin fibroblasts, chr2 and chr17 only, hg38, `.mcool` with 1 kb to 1 Mb bins; subset of [Krietenstein et al. 2020](https://doi.org/10.1016/j.molcel.2020.03.003) | 152 MB | Everything in section 2.1: balancing, P(s), compartments, insulation, dots |
| hESC Micro-C (test set) | cooltools test data `hESC_MicroC`, [OSF 3kdyj](https://osf.io/3kdyj/) | Micro-C from human embryonic stem cells, two chromosomes, hg38 | 191 MB | Cell-type comparison against HFF (differential compartments and boundaries) |
| mESC cohesin degradation | cooltools test data `mESC_dRAD21_UT` ([OSF u75pd](https://osf.io/u75pd/)) and `mESC_dRAD21_IAA` ([OSF 5xaut](https://osf.io/5xaut/)) | Micro-C in mouse ES cells, three chromosomes, mm10, untreated and after auxin-induced RAD21 loss; [Hsieh et al. 2022](https://doi.org/10.1038/s41588-022-01223-8) | 102 MB and 296 MB | Seeing TADs and loops weaken when cohesin is removed; paired-condition analysis |
| HFF CTCF ChIP-seq | cooltools test data `HFF_CTCF_fc` ([OSF w92u3](https://osf.io/w92u3/)); ENCODE ENCSR000DWQ | CTCF fold-change bigWig for HFF, hg38 | 621 MB | Overlaying CTCF on boundaries and loop anchors, section 3.7 |
| H1-hESC Micro-C | 4DN [4DNFI9GMP2J8](https://data.4dnucleome.org/files-processed/4DNFI9GMP2J8/) | Whole-genome merged-replicate `.mcool` from the 4DN Micro-C dataset on H1 and HFF cells | 13.1 GB | Kilobase-resolution loops genome-wide when disk and time allow |
| GM12878 in situ Hi-C | [GSE63525](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63525), run SRR1658581 (GSM1551559, "HIC010") | In situ Hi-C of the GM12878 B-lymphoblastoid line from [Rao et al. 2014](https://doi.org/10.1016/j.cell.2014.11.021): 55.8 M read pairs | 8.7 GB FASTQ (4.2 + 4.5 GB) | Running the read-level pipeline (alignment, pairtools, cooler) on a subsample |
