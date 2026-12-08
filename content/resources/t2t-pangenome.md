---
title: "2. T2T genomes and pangenomes"
linkTitle: "2. T2T & pangenomes"
weight: 2
math: true
---

A telomere-to-telomere (T2T) assembly has no gaps. A pangenome stores many such assemblies in one graph. Together they replace the idea of a single linear reference, and they change variant calling, association and clinical interpretation.

## 1. Beginner

### 1.1 What changed with CHM13

T2T-CHM13 is a complete 3.055 Gb sequence of a haploid cell line ([Nurk et al. 2022](https://doi.org/10.1126/science.abj6987)). Compared with GRCh38 it adds nearly 200 Mb, mostly centromeric satellites, rDNA arrays, segmental duplications and the short arms of the acrocentric chromosomes, with 1,956 new gene predictions (99 predicted protein-coding). It also removes false duplications present in GRCh38. The Y chromosome followed in 2023 ([Rhie et al. 2023](https://doi.org/10.1038/s41586-023-06457-y)), and [Aganezov et al. 2022](https://doi.org/10.1126/science.abl3533) showed that re-analysing the 1000 Genomes samples on CHM13 removes many false-positive variants.

### 1.2 What a pangenome graph is

A **pangenome graph** stores sequence in nodes; each haplotype is a **path** through the nodes. Variation appears as a "bubble": two or more alternative routes between the same flanking nodes. The file format is **GFA** (segments `S`, links `L`, paths `P` or walks `W`). Haplotypes are named with **PanSN** (`sample#haplotype#contig`).

> **Worked example: a three-haplotype graph.**
> H1 = `ACGTTGCA`, H2 = `ACGATGCA` (SNP T→A at position 4), H3 = `ACGTTGCCCA` (2 bp insertion).
>
> Nodes: 1 = `ACG`, 2 = `T`, 3 = `A`, 4 = `TG`, 5 = `CC`, 6 = `CA`.
>
> Paths: H1 = 1→2→4→6; H2 = 1→3→4→6; H3 = 1→2→4→5→6.
>
> The bubble 1→{2 or 3}→4 is the SNP; the bubble 4→(5 or nothing)→6 is the insertion. A read from H3 that spans `GCCCA` aligns along 4→5→6 without a gap, whereas on the linear reference H1 it would need a 2 bp insertion, and an aligner may clip or misplace it.

### 1.3 Worked example: reference bias

At a heterozygous site, expect half of the reads to carry each allele. Suppose 100 reads carry REF and 100 carry ALT, but the ALT allele sits next to an indel, so 15% of ALT reads fail to map:

$$
\text{observed ALT fraction} = \frac{0.85 \times 100}{100 + 0.85 \times 100} = \frac{85}{185} = 0.459.
$$

A shift from 0.50 to 0.46 is small at one site, but it is systematic. It biases allele-specific expression, can push a heterozygote below a genotype caller's threshold at low depth, and accumulates in QTL studies. Aligning to a graph that already contains the ALT haplotype restores symmetry.

## 2. Intermediate: tools

| Tool | Role | Notes |
|---|---|---|
| minigraph ([Li et al. 2020](https://doi.org/10.1186/s13059-020-02168-z)) | Builds an SV-level graph by adding assemblies to a reference | Fast; small variants are not in the graph |
| Minigraph-Cactus ([Hickey et al. 2024](https://doi.org/10.1038/s41587-023-01793-w)) | Reference-anchored base-level graph | The HPRC graph used for read mapping |
| PGGB ([Garrison et al. 2024](https://doi.org/10.1038/s41592-024-02430-3)) | All-to-all alignment (wfmash) → graph induction (seqwish) → normalisation (smoothxg) | Reference-free; good for evolutionary and structural analysis |
| vg toolkit ([Garrison et al. 2018](https://doi.org/10.1038/nbt.4227)) | Graph construction, mapping, variant calling | `vg deconstruct` writes graph bubbles as VCF |
| vg Giraffe ([Sirén et al. 2021](https://doi.org/10.1126/science.abg8871)) | Fast short-read mapping to a haplotype-aware graph | A long-read mode appeared in 2025 *(preprint)* |
| PanGenie ([Ebler et al. 2022](https://doi.org/10.1038/s41588-022-01043-w)) | Genotypes known SVs from short-read k-mers using the panel's haplotypes | No alignment needed |
| odgi ([Guarracino et al. 2022](https://doi.org/10.1093/bioinformatics/btac308)) | Graph statistics, sorting and 1D/2D visualisation | Companion to PGGB |

**Which graph for what.** Use a Minigraph-Cactus graph (frequency-filtered, or haplotype-sampled per sample) for Giraffe mapping and DeepVariant calling; use PGGB when no sequence should be privileged, for example to compare assemblies or study complex SVs. In PGGB, the key choices are the mapping identity (`-p`), which must match the divergence between haplotypes, and the segment length (`-s`), which controls the smallest homology wfmash will find.

## 3. Advanced

### 3.1 Human Pangenome Reference Consortium

- **Release 1** ([Liao et al. 2023](https://doi.org/10.1038/s41586-023-05896-x)): 47 individuals, phased diploid assemblies; mapping to the graph reduced small-variant errors and found many more SVs per sample than GRCh38-based calling.
- **Release 2** ([Lucas et al. 2026](https://doi.org/10.64898/2026.07.21.739710), *preprint*): 232 individuals, with near-complete coverage of common variation, a long-read pantranscriptome, a paired long-read epigenome, and the first assemblies from international partners.
- **Ancestry-specific graphs**: the Chinese Pangenome Consortium ([Gao et al. 2023](https://doi.org/10.1038/s41586-023-06173-7)) and the pangenome-informed **VN1K** Vietnamese resource ([Tran et al. 2026](https://doi.org/10.1038/s41467-026-75375-0)).

### 3.2 Calling variants against a pangenome

1. Map short reads with Giraffe to a haplotype-sampled graph.
2. Project alignments to a linear coordinate system (`vg surject`) for tools that need BAM.
3. Call small variants with DeepVariant; a pangenome-aware DeepVariant that uses the panel haplotypes directly reduces errors further ([Asri et al. 2025](https://doi.org/10.1101/2025.06.05.657102), *preprint*).
4. Genotype SVs from the panel with PanGenie or `vg call`.

### 3.3 Other complete genomes

- Mouse: [Liu et al. 2024](https://doi.org/10.1126/science.adq8191).
- Great apes: [Yoo et al. 2025](https://doi.org/10.1038/s41586-025-08816-3) and the ape sex chromosomes of [Makova et al. 2024](https://doi.org/10.1038/s41586-024-07473-2).
- Segmental duplications in the complete human genome: [Vollger et al. 2022](https://doi.org/10.1126/science.abj6965).
- Large GRCh38–CHM13 differences: [Yang et al. 2023](https://doi.org/10.1186/s13059-023-02995-w).
- Assembly quality without a reference: Merqury ([Rhie et al. 2020](https://doi.org/10.1186/s13059-020-02134-9); see the [k-mer chapter](../liftover-kmers/)).

### 3.4 Clinical relevance

GRCh38 falsely duplicates parts of chromosome 21 that contain medically relevant genes such as *CBS* and *KCNE1*; reads split between the two copies and variants are missed ([Aganezov et al. 2022](https://doi.org/10.1126/science.abl3533)). [Cherchi et al. 2026](https://doi.org/10.1016/j.isci.2026.117283) report lower mapping bias and better alignment around disease-associated variants on CHM13. A practical compromise for clinical pipelines is to call on CHM13 or a graph and lift results to GRCh38 for annotation (see [liftover](../liftover-kmers/)).

## 4. Future directions (2024–2026)

- HPRC Release 3 and more ancestry-specific graphs, including Southeast Asian haplotypes.
- Pangenome-native coordinates and gene annotation, so that results do not have to be projected onto one linear sequence.
- Association testing on graph-derived variants, including SVs and tandem repeats.
- Pangenome-aware callers becoming the default in production pipelines.

## 5. Bridge to statistical genetics

Graph genotyping turns SVs that were invisible in short-read GWAS into testable variants. Reference bias at heterozygous sites matters most for allele-specific expression and QTL mapping; for GWAS of common SNVs the gain is modest, but for SVs, tandem repeats and segmental duplications it can be decisive.
