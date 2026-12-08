---
title: "2. T2T genomes and pangenomes"
linkTitle: "2. T2T & pangenomes"
weight: 2
math: true
---

A telomere-to-telomere (T2T) assembly has no gaps. A pangenome stores many such assemblies in one graph. Together they replace the idea of a single linear reference, and they change variant calling, association and clinical interpretation.

{{< figure src="images/guide/g2_reference.png" caption="**Fig. 2.1 | Three representations of a human chromosome.** GRCh38 (top) leaves the short arms of acrocentric chromosomes and other repeats as gaps (dark) and models centromeres rather than assembling them. T2T-CHM13 (middle) resolves every base, including telomeres (tel, green), the rDNA array on the acrocentric short arm (orange), centromeric satellites (cen, purple) and segmental duplications (SD, red). A pangenome graph (bottom) stores haplotypes H1–H3 as paths through shared and alternative nodes; the bubbles are an SNV (T or A) and an insertion carried only by H3. Schematic; not to scale." >}}

## 1. Beginner

### 1.1 Why GRCh38 has gaps

Short reads cannot be placed uniquely in sequence that repeats over distances longer than the read. GRCh38 was built mostly from BAC clones and short reads, so it left about 150 Mb unresolved or modelled: the **centromeres** (arrays of a 171-bp alpha-satellite monomer organised into multi-kilobase higher-order repeats), the **short arms of the five acrocentric chromosomes** (13, 14, 15, 21, 22), which carry the ribosomal DNA arrays, large **segmental duplications** (SDs, ≥ 1 kb copies with ≥ 90% identity), and other satellite blocks. GRCh38 is also a mosaic of many people, so a few regions carry rare alleles or a false duplication.

### 1.2 What changed with CHM13

T2T-CHM13 is a complete 3.055 Gb sequence of a haploid cell line ([Nurk et al. 2022](https://doi.org/10.1126/science.abj6987)). Two technologies made it possible: PacBio HiFi reads (15–20 kb, > 99.9% accurate) to resolve near-identical repeats, and ultra-long ONT reads (> 100 kb) to span them. Compared with GRCh38 it adds nearly 200 Mb, with 1,956 new gene predictions (99 predicted protein-coding), and removes false duplications. The Y chromosome followed in 2023 ([Rhie et al. 2023](https://doi.org/10.1038/s41586-023-06457-y)), and centromeres were mapped completely, with their methylation, by [Altemose et al. 2022](https://doi.org/10.1126/science.abl4178).

Because CHM13 comes from a complete hydatidiform mole (two copies of one paternal genome), it is effectively haploid, which avoids having to separate two haplotypes during assembly. Diploid T2T assembly of ordinary people uses trio data or Hi-C to phase, with assemblers such as hifiasm ([Cheng et al. 2021](https://doi.org/10.1038/s41592-020-01056-5)) and Verkko ([Rautiainen et al. 2023](https://doi.org/10.1038/s41587-023-01662-6)).

### 1.3 What a pangenome graph is

A **pangenome graph** stores sequence in nodes; each haplotype is a **path** through the nodes. Variation appears as a **bubble**: two or more alternative routes between the same flanking nodes. The file format is **GFA**:

```text
S  1  ACG                    # segment (node) 1 and its sequence
S  2  T
S  3  A
S  4  TG
S  5  CC
S  6  CA
L  1  +  2  +  0M            # link: end of node 1 joins start of node 2
L  1  +  3  +  0M
...
P  H1  1+,2+,4+,6+     *     # path of haplotype H1
P  H2  1+,3+,4+,6+     *
P  H3  1+,2+,4+,5+,6+  *
```

Haplotype names follow **PanSN**: `sample#haplotype#contig`, for example `HG002#1#chr1`.

> **Worked example: a three-haplotype graph.**
> H1 = `ACGTTGCA`, H2 = `ACGATGCA` (SNP T→A at position 4), H3 = `ACGTTGCCCA` (2 bp insertion).
>
> Nodes: 1 = `ACG`, 2 = `T`, 3 = `A`, 4 = `TG`, 5 = `CC`, 6 = `CA`.
>
> Paths: H1 = 1→2→4→6 spells ACG·T·TG·CA = `ACGTTGCA`; H2 = 1→3→4→6; H3 = 1→2→4→5→6.
>
> The bubble 1→{2 or 3}→4 is the SNP; the bubble 4→(5 or nothing)→6 is the insertion. A read from H3 spanning `GCCCA` aligns along 4→5→6 without a gap, whereas on the linear reference H1 it needs a 2 bp insertion, and an aligner may clip it instead.

### 1.4 Worked example: reference bias

At a heterozygous site, expect half of the reads to carry each allele. Suppose 100 reads carry REF and 100 carry ALT, but the ALT allele sits next to an indel, so 15% of ALT reads fail to map:

$$
\text{observed ALT fraction} = \frac{0.85 \times 100}{100 + 0.85 \times 100} = \frac{85}{185} = 0.459 .
$$

A shift from 0.50 to 0.46 is small at one site, but it is systematic, and it adds up across thousands of sites.

{{< figure src="images/guide/g2_refbias.png" caption="**Fig. 2.2 | Reference bias in allele balance and its removal by a pangenome graph.** Fraction of reads supporting the alternative (ALT) allele at 5,000 simulated heterozygous sites (depth ≈ 30). **a**, SNVs aligned to a linear reference, with 2% of ALT reads lost. **b**, Sites next to an indel, with 15% of ALT reads lost; the distribution shifts below 0.5 and more sites fail a binomial test against 0.5. **c**, Alignment to a graph that contains the ALT haplotype, with no loss. Red line, mean; dotted line, 0.5. Insets give the mean and the fraction of sites with *P* < 0.05. Data are simulated." >}}

Reference bias matters most for allele-specific expression, binding QTLs and low-depth genotype calls, where a test against 0.5 is the whole analysis.

## 2. Intermediate: building and using graphs

{{< figure src="images/guide/g2_build.png" caption="**Fig. 2.3 | Two pipelines for building a human pangenome graph from phased assemblies.** Minigraph-Cactus (top) anchors on a reference: minigraph builds an SV-level graph, Cactus adds base-level alignment, and the graph is filtered by allele frequency or haplotype-sampled for read mapping with Giraffe. PGGB (bottom) aligns all assemblies to each other (wfmash), induces the graph (seqwish) and normalises it (smoothxg), favouring no sequence. In PGGB, the mapping identity (-p) must match haplotype divergence and the segment length (-s) sets the smallest homology found. Schematic." >}}

| Tool | Role | Notes |
|---|---|---|
| minigraph ([Li et al. 2020](https://doi.org/10.1186/s13059-020-02168-z)) | SV-level graph by adding assemblies to a reference | Fast; variants under ~50 bp are not in the graph |
| Minigraph-Cactus ([Hickey et al. 2023](https://doi.org/10.1038/s41587-023-01793-w)) | Reference-anchored base-level graph | The HPRC graph used for read mapping |
| PGGB ([Garrison et al. 2024](https://doi.org/10.1038/s41592-024-02430-3)) | wfmash (all-to-all) → seqwish (induction) → smoothxg (normalisation) | Reference-free; good for evolutionary and structural analysis |
| vg toolkit ([Garrison et al. 2018](https://doi.org/10.1038/nbt.4227)) | Construction, mapping, calling | `vg deconstruct` writes bubbles as VCF |
| vg Giraffe ([Sirén et al. 2021](https://doi.org/10.1126/science.abg8871)) | Fast short-read mapping to a haplotype-aware graph | A long-read mode appeared in 2025 *(preprint)* |
| PanGenie ([Ebler et al. 2022](https://doi.org/10.1038/s41588-022-01043-w)) | Genotypes known variants from read k-mers and panel haplotypes | No alignment needed |
| odgi ([Guarracino et al. 2022](https://doi.org/10.1093/bioinformatics/btac308)) | Statistics, sorting, 1D/2D visualisation | Companion to PGGB |

**Practical points for PGGB.**

- The mapping identity (`-p`) must be low enough to align the most divergent haplotypes, or homologous segments are not aligned and the graph splits into parallel paths. For human haplotypes 90–95% is typical.
- The segment length (`-s`) sets the smallest homology that wfmash reports; shorter segments find more alignments in repeats but cost more time and can collapse paralogues.
- Run per chromosome (or per community found by partitioning), then check the graph with `odgi stats` and a 1D visualisation for collapsed or exploded regions.
- `vg deconstruct` reports bubbles relative to one path; nested bubbles produce complex, overlapping records. Flatten or decompose them (for example with vcfbub and `bcftools norm`) before comparing with a linear call set.

**Practical points for Minigraph-Cactus.**

- The full graph contains every rare allele, which can mislead a short-read mapper. Use a frequency-filtered graph, or Giraffe's haplotype sampling, which builds a personal graph from the haplotypes closest to the sample's k-mers.
- Output comes as GFA, vg's GBZ (for Giraffe) and a VCF of bubbles relative to the reference path.

### 2.1 Calling variants against a pangenome

{{< figure src="images/guide/g2_calling.png" caption="**Fig. 2.4 | Two routes from short reads to pangenome-based variant calls.** Top, reads are mapped to a haplotype-sampled graph with vg Giraffe, projected onto a linear reference (CHM13 or GRCh38) with vg surject, and called with a pangenome-aware DeepVariant model. Bottom, *k*-mer counts of the sample are used by PanGenie to genotype structural variants known from the panel haplotypes. The two call sets are merged into one set of SNVs, indels and SVs. Schematic." >}}

1. Map short reads with Giraffe to a haplotype-sampled graph.
2. Project alignments onto a linear coordinate system (`vg surject`) for tools that need BAM.
3. Call small variants with DeepVariant. A pangenome-aware DeepVariant that sees the panel haplotypes as extra pileup rows reduces errors further ([Asri et al. 2025](https://doi.org/10.1101/2025.06.05.657102), *preprint*).
4. Genotype SVs from the panel with PanGenie or `vg call`, and merge.

## 3. Advanced

### 3.1 Human Pangenome Reference Consortium

- **Release 1** ([Liao et al. 2023](https://doi.org/10.1038/s41586-023-05896-x)): 47 individuals, phased diploid assemblies. Against GRCh38-based calling, using the graph reduced small-variant discovery errors by 34% and increased the structural variants detected per haplotype by 104%.
- **Release 2** ([Lucas et al. 2026](https://doi.org/10.64898/2026.07.21.739710), *preprint*): 232 individuals, with near-complete coverage of common variation, a long-read pantranscriptome, a paired long-read epigenome, and assemblies from international partners.
- **Ancestry-specific graphs**: the Chinese Pangenome Consortium ([Gao et al. 2023](https://doi.org/10.1038/s41586-023-06173-7)), and the pangenome-informed **VN1K** Vietnamese resource ([Tran et al. 2026](https://doi.org/10.1038/s41467-026-75375-0)).
- **HGSVC3** ([Logsdon et al. 2025](https://doi.org/10.1038/s41586-025-09140-6)): near-complete diploid genomes used to resolve complex SVs and inversions.

### 3.2 Coordinates and annotation

A graph has no single coordinate system. Most pipelines keep a reference path (CHM13 or GRCh38) and express everything relative to it, which reintroduces reference dependence at the reporting step. Variants inside sequence absent from the reference (an insertion carried by 30% of people, say) have no reference coordinate at all, and current annotation databases (ClinVar, gnomAD, GTEx) cannot describe them. This is the main obstacle to clinical use.

### 3.3 Other complete genomes

- Mouse: [Liu et al. 2024](https://doi.org/10.1126/science.adq8191).
- Great apes: [Yoo et al. 2025](https://doi.org/10.1038/s41586-025-08816-3); ape sex chromosomes: [Makova et al. 2024](https://doi.org/10.1038/s41586-024-07473-2).
- Segmental duplications in the complete human genome: [Vollger et al. 2022](https://doi.org/10.1126/science.abj6965).
- Large GRCh38–CHM13 differences: [Yang et al. 2023](https://doi.org/10.1186/s13059-023-02995-w).
- Assembly quality without a reference: Merqury ([Rhie et al. 2020](https://doi.org/10.1186/s13059-020-02134-9); worked QV example in the [k-mer chapter](../liftover-kmers/)).

### 3.4 Clinical relevance

GRCh38 falsely duplicates parts of chromosome 21 that contain medically relevant genes such as *CBS* and *KCNE1*; reads split between the two copies, mapping quality drops to zero and variants are missed. Re-analysing the 1000 Genomes samples on CHM13 removed many false-positive variants ([Aganezov et al. 2022](https://doi.org/10.1126/science.abl3533)). [Cherchi et al. 2026](https://doi.org/10.1016/j.isci.2026.117283) report lower mapping bias and better alignment around disease-associated variants on CHM13. A practical compromise for clinical pipelines is to call on CHM13 or a graph and lift results to GRCh38 for annotation (see [liftover](../liftover-kmers/)).

## 4. Future directions (2024–2026)

- HPRC Release 3 and more ancestry-specific graphs, including Southeast Asian haplotypes.
- Pangenome-native coordinates and gene annotation, so that results need not be projected onto one linear sequence.
- Association testing on graph-derived variants, including SVs and tandem repeats.
- Pangenome-aware callers becoming the default in production pipelines.

## 5. Bridge to statistical genetics

Graph genotyping turns SVs that were invisible in short-read GWAS into testable variants, and graph-based imputation panels can carry them into array cohorts. Reference bias at heterozygous sites matters most for allele-specific expression and QTL mapping; for GWAS of common SNVs the gain is modest, but for SVs, tandem repeats and segmental duplications it can decide whether a locus is seen at all.

## 6. Exercises

<details>
<summary>1. In the GFA above, which nodes does a read spelling "CGATG" traverse?</summary>

`ACG` (1) → `A` (3) → `TG` (4): the read comes from H2 and supports the A allele of the SNP bubble.
</details>

<details>
<summary>2. At a heterozygous site with 40 REF and 40 ALT reads, 25% of ALT reads fail to map. What ALT fraction is observed?</summary>

$30/(40+30) = 0.43$.
</details>

<details>
<summary>3. Why might a full Minigraph-Cactus graph make short-read mapping worse?</summary>

It contains every rare allele in the panel, so a read can match a rare path by chance and be placed wrongly or with low mapping quality. Frequency filtering or haplotype sampling keeps only the paths relevant to the sample.
</details>

<details>
<summary>4. You build a PGGB graph with -p 98 from assemblies that differ by up to 4% in some regions. What happens there?</summary>

wfmash does not report the homology, the haplotypes are not aligned in those regions, and they appear as separate parallel paths instead of bubbles. Lower `-p` below the maximum divergence.
</details>
