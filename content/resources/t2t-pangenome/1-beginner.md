---
title: "1. Beginner"
linkTitle: "Beginner"
weight: 1
math: true
---

## 1.1 Why GRCh38 has gaps

Short reads cannot be placed uniquely in sequence that repeats over distances longer than the read. GRCh38 was built mostly from BAC clones and short reads, so it left about 150 Mb unresolved or modelled: the **centromeres** (arrays of a 171-bp alpha-satellite monomer organised into multi-kilobase higher-order repeats), the **short arms of the five acrocentric chromosomes** (13, 14, 15, 21, 22), which carry the ribosomal DNA arrays, large **segmental duplications** (SDs, ≥ 1 kb copies with ≥ 90% identity), and other satellite blocks. GRCh38 is also a mosaic of many people, so a few regions carry rare alleles or a false duplication.

## 1.2 What changed with CHM13

T2T-CHM13 is a complete 3.055 Gb sequence of a haploid cell line ([Nurk et al. 2022](https://doi.org/10.1126/science.abj6987)). Two technologies made it possible: PacBio HiFi reads (15–20 kb, > 99.9% accurate) to resolve near-identical repeats, and ultra-long ONT reads (> 100 kb) to span them. Compared with GRCh38 it adds nearly 200 Mb, with 1,956 new gene predictions (99 predicted protein-coding), and removes false duplications. The Y chromosome followed in 2023 ([Rhie et al. 2023](https://doi.org/10.1038/s41586-023-06457-y)), and centromeres were mapped completely, with their methylation, by [Altemose et al. 2022](https://doi.org/10.1126/science.abl4178).

Because CHM13 comes from a complete hydatidiform mole (two copies of one paternal genome), it is effectively haploid, which avoids having to separate two haplotypes during assembly. Diploid T2T assembly of ordinary people uses trio data or Hi-C to phase, with assemblers such as hifiasm ([Cheng et al. 2021](https://doi.org/10.1038/s41592-020-01056-5)) and Verkko ([Rautiainen et al. 2023](https://doi.org/10.1038/s41587-023-01662-6)).

## 1.3 What a pangenome graph is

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

## 1.4 Worked example: reference bias

At a heterozygous site, expect half of the reads to carry each allele. Suppose 100 reads carry REF and 100 carry ALT, but the ALT allele sits next to an indel, so 15% of ALT reads fail to map:

$$
\text{observed ALT fraction} = \frac{0.85 \times 100}{100 + 0.85 \times 100} = \frac{85}{185} = 0.459 .
$$

A shift from 0.50 to 0.46 is small at one site, but it is systematic, and it adds up across thousands of sites.

{{< figure src="images/guide/g2_refbias.png" caption="**Fig. 2.2 | Reference bias in allele balance and its removal by a pangenome graph.** Fraction of reads supporting the alternative (ALT) allele at 5,000 simulated heterozygous sites (depth ≈ 30). **a**, SNVs aligned to a linear reference, with 2% of ALT reads lost. **b**, Sites next to an indel, with 15% of ALT reads lost; the distribution shifts below 0.5 and more sites fail a binomial test against 0.5. **c**, Alignment to a graph that contains the ALT haplotype, with no loss. Red line, mean; dotted line, 0.5. Insets give the mean and the fraction of sites with *P* < 0.05. Data are simulated." >}}

Reference bias matters most for allele-specific expression, binding QTLs and low-depth genotype calls, where a test against 0.5 is the whole analysis.

## 1.5 File formats and coordinates

A graph is only useful if you can store it, name its haplotypes and say *where* a variant is. Four conventions do this work.

**GFA (Graphical Fragment Assembly)** ([GFA 1 specification](https://github.com/GFA-spec/GFA-spec/blob/master/GFA1.md)) is a tab-separated text format; the first letter of each line gives its type.

| Line | Meaning | Example |
|---|---|---|
| `S` | segment (node): id and sequence | `S 4 TG` |
| `L` | link (edge): from-node, orientation, to-node, orientation, overlap | `L 1 + 2 + 0M` |
| `P` | path: a named, ordered list of oriented segments | `P H3 1+,2+,4+,5+,6+ *` |
| `W` | walk (GFA 1.1): a haplotype as a sample, haplotype index, contig, interval and orientation string | `W HG002 1 chr1 0 10 >1>2>4>5>6` |

Orientation matters because DNA has two strands: `1+` means "read node 1 forwards", `1-` means "read it as its reverse complement". In a `W` line the same information is written `>` (forward) and `<` (reverse). `W` lines (GFA 1.1) carry sample, haplotype index, contig and interval as separate fields, which is how haplotype-resolved graphs are normally written.

**PanSN (pangenome sequence naming)** ([PanSN specification](https://github.com/pangenome/PanSN-spec)) is the naming convention `sample#haplotype#contig`. By convention a haploid reference gets haplotype `0` (for example `CHM13#0#chr1`) and a phased diploid sample gets `1` and `2` (`HG002#1#chr1`, `HG002#2#chr1`). Tools such as odgi, PGGB and vg split on `#` to subset by sample or chromosome, so a contig named without the two separators silently breaks them.

**rGFA (reference GFA)** is the dialect written by minigraph. Every segment carries three tags: `SN:Z:` (the name of the *stable sequence* it comes from), `SO:i:` (its offset on that sequence) and `SR:i:` (its *rank*; 0 is the reference backbone, 1 is sequence added by the first non-reference assembly, and so on). Stable coordinates are the answer to "where is this node?": a node of rank 0 has a real linear coordinate, and a node of rank ≥ 1 is addressed through the contig that contributed it ([Li et al. 2020](https://doi.org/10.1186/s13059-020-02168-z)).

**GBZ** ([Sirén and Paten 2022](https://doi.org/10.1093/bioinformatics/btac656)) is vg's compressed single-file graph: the node sequences plus a **GBWT** index of the haplotype paths. The GBWT stores each haplotype as a string of oriented node identifiers and can answer "which haplotypes contain this walk?" quickly, which is what Giraffe and haplotype sampling need. Plain GFA is for exchange and inspection; GBZ is for mapping.

> **Worked example: walking the three-haplotype GFA with offsets.**
> Node lengths: node 1 = 3 bp, 2 = 1, 3 = 1, 4 = 2, 5 = 2, 6 = 2. The offset of a node on a path is the sum of the lengths of the nodes before it.
>
> | Path | Walk | Offsets (0-based, half-open) | Length |
> |---|---|---|---|
> | H1 | 1→2→4→6 | node 1 [0,3), node 2 [3,4), node 4 [4,6), node 6 [6,8) | 3+1+2+2 = 8 bp |
> | H2 | 1→3→4→6 | node 1 [0,3), node 3 [3,4), node 4 [4,6), node 6 [6,8) | 8 bp |
> | H3 | 1→2→4→5→6 | node 1 [0,3), node 2 [3,4), node 4 [4,6), node 5 [6,8), node 6 [8,10) | 3+1+2+2+2 = 10 bp |
>
> Node 6 starts at 6 on H1 and H2 but at 8 on H3: the 2 bp insertion shifts everything downstream by +2. A coordinate on H3 is therefore not a coordinate on H1, which is the reason a graph needs either a reference path to project onto or stable (SN/SO) coordinates. Check: reading H3 node by node gives `ACG`+`T`+`TG`+`CC`+`CA` = `ACGTTGCCCA`, 10 characters.

Fig. 2.3 puts the three conventions side by side for one small bubble: the GFA text, the graph it describes, and the VCF record that `vg deconstruct` reports on the reference path (Section 2.2).

{{< figure src="images/guide/g2_pansn.png" caption="**Fig. 2.3 | One bubble in three representations.** **a**, GFA text: segments (S), links (L) and paths (P), with path names in PanSN form (sample#haplotype#contig). **b**, The same graph drawn: CHM13#0 and HG002#2 pass through node 2 (T), HG002#1 through node 3 (A). **c**, The bubble exported by vg deconstruct as one VCF record on the CHM13 reference path: position 5 is the first base after node 1, and HG002 is genotyped 1|0. Schematic." >}}

## 1.6 Public datasets for pangenome work

Sizes are as served in December 2026 (S3 object sizes were read from the bucket listing; assembly statistics from the NCBI Datasets API).

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| T2T-CHM13v2.0 | GCF_009914755.1 (RefSeq), GCA_009914755.4 (GenBank) | Complete haploid human assembly: 3,117,275,501 bp, contig N50 150.6 Mb | `chm13v2.0.fa.gz` 981 MB | Linear reference, liftover target, base of the CHM13-anchored graphs |
| GRCh38.p14 | GCF_000001405.40 | Current GRCh38 patch release: 3,099,441,038 bp | `hg38.fa.gz` (UCSC) 984 MB | The reference most legacy call sets use; second reference path in HPRC graphs |
| HPRC assemblies | PRJNA730822 (ENA/NCBI project "HPRC Assembly") | Phased assemblies of the Human Pangenome Reference Consortium samples | About 3 Gbp per haplotype | Building your own graph with PGGB or Minigraph-Cactus |
| HPRC sequencing reads | PRJNA701308 (project "HPRC Genome Sequencing") | PacBio HiFi, Oxford Nanopore and Hi-C/Omni-C reads behind the assemblies | Varies by sample and data type | Testing mapping, haplotype sampling and calling on real reads |
| HPRC Release 2, Minigraph-Cactus, CHM13-based, chrM graph | `s3://human-pangenomics/pangenomes/freeze/release2/minigraph-cactus/v2.0/hprc-v2.0-mc-chm13/hprc-v2.0-mc-chm13.chroms/chrM.vg` | 233 paths (CHM13, GRCh38 and one haplotype per sample) over 18,176 bp of graph sequence | 6.0 MB | A complete, real graph that fits in memory on a laptop; used in section 2.3 |
| HPRC Release 2, same release, whole-genome VCF | `.../hprc-v2.0-mc-chm13/hprc-v2.0-mc-chm13.vcf.gz` (+ `.tbi`) | Bubbles of the whole-genome graph as VCF on the CHM13 reference path | 7.8 GB, region-sliceable over HTTPS | Reading graph variation without downloading the graph |
| HPRC Release 1.1, Minigraph-Cactus, CHM13-based, whole-genome GBZ | `s3://human-pangenomics/pangenomes/freeze/freeze1/minigraph-cactus/hprc-v1.1-mc-chm13/hprc-v1.1-mc-chm13.gbz` | The Release 1 graph (47 individuals) in GBZ form | 3.6 GB (its minimizer index is a further 37.7 GB) | Whole-genome Giraffe on a server |

The bucket is public and needs no credentials: add `--no-sign-request` to `aws s3 cp`, or use `https://human-pangenomics.s3.amazonaws.com/<key>` with `curl` or `wget`.
