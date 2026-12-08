---
title: "8. Hi-C and the 3D genome"
linkTitle: "8. Hi-C & 3D genome"
weight: 8
math: true
---

How chromosomes fold: compartments, domains and loops, from bulk and single-cell contact maps.

## 1. Beginner

### 1.1 What is measured

Hi-C ([Lieberman-Aiden et al. 2009](https://doi.org/10.1126/science.1181369)) crosslinks chromatin, cuts it with a restriction enzyme, marks the ends with biotin, ligates ends that are close in 3D space, and sequences the chimeric junctions. Each read pair says "these two loci were near each other in some cell". Micro-C ([Krietenstein et al. 2020](https://doi.org/10.1016/j.molcel.2020.03.003)) cuts with MNase instead and reaches nucleosome resolution.

Three levels of structure appear in a contact map:

| Structure | Scale | Signature |
|---|---|---|
| A/B compartments | Megabases | Checkerboard: active (A) contacts A, inactive (B) contacts B |
| TADs | 100 kb – 1 Mb | Squares along the diagonal: more contacts inside than across |
| Loops | Points | Dots off the diagonal, often between CTCF sites |

### 1.2 Files

`.pairs` (one line per contact) → binned matrices in `.cool`/`.mcool` (cooler, [Abdennur and Mirny 2020](https://doi.org/10.1093/bioinformatics/btz540)) or `.hic` (Juicer, [Durand et al. 2016](https://doi.org/10.1016/j.cels.2016.07.002)). Resolution is the bin size (for example 10 kb); usable resolution depends on depth.

### 1.3 Worked example: matrix balancing (ICE)

Some bins are sequenced more than others (GC content, mappability, enzyme sites). Iterative correction ([Imakaev et al. 2012](https://doi.org/10.1038/nmeth.2148)) assumes every bin should be equally "visible". Take

$$
O = \begin{pmatrix} 0 & 4 & 2 \\ 4 & 0 & 6 \\ 2 & 6 & 0 \end{pmatrix},
\qquad \text{row sums} = (6, 10, 8),\ \text{mean} = 8 .
$$

Step 1. Biases $b = (6/8,\ 10/8,\ 8/8) = (0.75,\ 1.25,\ 1.00)$.

Step 2. Divide each entry by the product of its two biases: $O_{12} = 4/(0.75 \times 1.25) = 4.27$, $O_{13} = 2/0.75 = 2.67$, $O_{23} = 6/1.25 = 4.80$.

Step 3. Recompute row sums (6.94, 9.07, 7.47) and repeat until they are equal.

Next, **observed/expected**: divide each balanced entry by the mean contact frequency at that genomic distance, which removes the strong decay with distance. The first eigenvector of the correlation matrix of observed/expected values gives A/B compartments; its sign is set so that A aligns with gene density or GC content.

## 2. Intermediate: the workflow

| Step | Tools | Notes |
|---|---|---|
| Align and parse | bwa mem, pairtools; HiC-Pro; Juicer | Align read ends separately |
| Filter | Remove duplicates, dangling ends, self-circles | |
| Bin and balance | cooler, Juicer KR | |
| Compartments | Eigenvector (cooltools) | |
| TADs | Insulation score, Arrowhead | |
| Loops | HiCCUPS, Mustache ([Roayaei Ardakany et al. 2020](https://doi.org/10.1186/s13059-020-02167-0)), Chromosight, Peakachu | |
| Pipelines | nf-core/hic, 4DN distiller | |

QC: fraction of valid pairs, cis/trans ratio, and the fraction of cis contacts longer than 20 kb (higher is better; short-range cis contacts are mostly undigested or unligated fragments).

## 3. Advanced

### 3.1 Benchmarks

- **TAD callers** disagree: [Forcato et al. 2017](https://doi.org/10.1038/nmeth.4325) found poor concordance among callers. A 2024 comparison of hierarchical callers ([Nat Commun 2024](https://doi.org/10.1038/s41467-024-48593-7)) found SpectralTAD, OnTAD and Arrowhead among the most reproducible. Report the caller and parameters, and treat TAD boundaries as probabilistic.
- **Loop callers**: in a comparison of 11 callers ([Chowdhury et al. 2024](https://doi.org/10.1186/s12859-024-05713-w)), Mustache gave stable loop counts across depths and HiCCUPS, Mustache and Peakachu were among the fastest.

### 3.2 Hi-C beyond folding

Hi-C contacts link sequences that are close on a chromosome, so the data also scaffold assemblies (every T2T assembly uses them), phase haplotypes and detect translocations and other large SVs (hic_breakfinder, [Dixon et al. 2018](https://doi.org/10.1038/s41588-018-0195-8)).

### 3.3 Single-cell Hi-C

A single cell gives only thousands to a few hundred thousand contacts, so maps are imputed or embedded.

| Tool | Approach | Status |
|---|---|---|
| scHiCluster ([Zhou et al. 2019](https://doi.org/10.1073/pnas.1901423116)) | Convolution and random-walk imputation, then clustering | — |
| Higashi ([Zhang et al. 2022](https://doi.org/10.1038/s41587-021-01034-y)) | Hypergraph neural network | Active |
| Fast-Higashi ([2022](https://doi.org/10.1016/j.cels.2022.09.004)) | Tensor decomposition | No release since 2022 |

The most complete benchmark ([Plummer et al. 2025](https://doi.org/10.1038/s41467-025-64186-4)) ran 13 pipelines on 10 datasets: Higashi and Va3DE performed best overall, a generic SnapATAC2-style embedding came close at a fraction of the compute cost, no tool won on every dataset, and preprocessing choices mattered as much as the method.

Joint assays measure folding and expression in the same cell: HiRES ([Liu et al. 2023](https://doi.org/10.1126/science.adg3797)) and GAGE-seq ([Zhou et al. 2024](https://doi.org/10.1038/s41588-024-01745-3)).

## 4. Future directions (2024–2026)

- Multi-way contacts from long reads (Pore-C), which show which three or more loci meet at once.
- Combined imaging and sequencing of 3D structure in single cells.
- Pangenome-aware Hi-C mapping, which matters at SVs and segmental duplications.
- Caution about deep-learning "enhancement" of low-depth maps: recent benchmarks report that enhanced maps rarely recover loops better than simpler baselines once depths differ from training data.

## 5. Bridge to statistical genetics

Most GWAS variants are non-coding and act on genes that are not the nearest one. Contact data link enhancers to promoters: the Activity-by-Contact model ([Fulco et al. 2019](https://doi.org/10.1038/s41588-019-0538-0); [Nasser et al. 2021](https://doi.org/10.1038/s41586-021-03446-x)) multiplies enhancer activity by contact frequency to predict target genes, and is one of the better single predictors of the causal gene at a GWAS locus.
