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

### 1.5 File formats and coordinates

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

### 1.6 Public datasets for pangenome work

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

## 2. Intermediate: building and using graphs

{{< figure src="images/guide/g2_build.png" caption="**Fig. 2.4 | Two pipelines for building a human pangenome graph from phased assemblies.** Minigraph-Cactus (top) anchors on a reference: minigraph builds an SV-level graph, Cactus adds base-level alignment, and the graph is filtered by allele frequency or haplotype-sampled for read mapping with Giraffe. PGGB (bottom) aligns all assemblies to each other (wfmash), induces the graph (seqwish) and normalises it (smoothxg), favouring no sequence. In PGGB, the mapping identity (-p) must match haplotype divergence and the segment length (-s) sets the smallest homology found. Schematic." >}}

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

{{< figure src="images/guide/g2_calling.png" caption="**Fig. 2.5 | Two routes from short reads to pangenome-based variant calls.** Top, reads are mapped to a haplotype-sampled graph with vg Giraffe, projected onto a linear reference (CHM13 or GRCh38) with vg surject, and called with a pangenome-aware DeepVariant model. Bottom, *k*-mer counts of the sample are used by PanGenie to genotype structural variants known from the panel haplotypes. The two call sets are merged into one set of SNVs, indels and SVs. Schematic." >}}

1. Map short reads with Giraffe to a haplotype-sampled graph.
2. Project alignments onto a linear coordinate system (`vg surject`) for tools that need BAM.
3. Call small variants with DeepVariant. A pangenome-aware DeepVariant that sees the panel haplotypes as extra pileup rows reduces errors further ([Asri et al. 2025](https://doi.org/10.1101/2025.06.05.657102), *preprint*).
4. Genotype SVs from the panel with PanGenie or `vg call`, and merge.

### 2.2 Reporting a bubble as VCF (`vg deconstruct`)

Downstream tools (annotation, GWAS software, bcftools) expect VCF, so a graph is usually exported by `vg deconstruct`. The tool finds **snarls** (bubbles with a defined entry and exit node), then, for each snarl, lists the distinct **allele traversals** taken by the haplotype paths. The traversal followed by the reference path is allele 0; the others are ALT alleles, and each haplotype's genotype is the index of the traversal it takes.

> **Worked example: the three-haplotype graph as VCF** (reference path = H1, positions 1-based).
>
> | CHROM | POS | REF | ALT | H1 | H2 | H3 | Derivation |
> |---|---|---|---|---|---|---|---|
> | H1 | 4 | T | A | 0 | 1 | 0 | Snarl 1→{2\|3}→4: allele 0 is node 2 (`T`), allele 1 is node 3 (`A`). Node 2 starts at 0-based offset 3, so POS = 4. |
> | H1 | 6 | G | GCC | 0 | 0 | 1 | Snarl 4→{direct\|5}→6: the reference traversal is empty. VCF cannot write an empty REF, so the last base of node 4 (`G`, 1-based position 6) is added as an anchor on both alleles. |
>
> The allele frequency over the three haplotypes is 1/3 for each record. Real output also carries an `AT` field (the node walk of each allele) so that the VCF record can be traced back to the graph.

**Nested (complex) bubbles.** Real human graphs contain bubbles inside bubbles: an insertion carried by some haplotypes can itself contain an SNP or a smaller indel. `vg deconstruct` reports every level, tagging each record with `LV` (nesting level, 0 for a top-level snarl on the reference path) and `PS` (the identifier of the parent snarl).

> **Worked example: an SNP nested inside an insertion.** Four haplotypes. H1 and H4 skip the insertion (path 1→9). H2 takes the insertion with a `G` at one position (1→2→3→5→9), and H3 takes it with a `T` (1→2→4→5→9).
> - Top-level record (LV=0): REF is the anchor base, ALT1 = anchor + insertion(G), ALT2 = anchor + insertion(T). Genotypes: H1 0, H2 1, H3 2, H4 0. This is a *multiallelic* insertion whose two ALT alleles differ by one base.
> - Nested record (LV=1, PS = the top-level record): alleles G and T, with genotypes H1 `.`, H2 0 or 1, H3 the other allele, H4 `.`. The missing genotype is correct: H1 and H4 never enter the inner bubble. The inner site has no reference coordinate, so it is reported at the position of its enclosing record.

Practical rules:

- For comparison with a linear call set, keep top-level records only (for example with vcfbub, filtering on `LV=0` and a maximum allele length) and then split multiallelic records (`bcftools norm -m -any`). Keep all levels when you want to study haplotype structure inside an SV.
- Allele frequencies in the VCF are over the *panel*, not the population, and a frequency-filtered graph (section 2) changes which alleles exist at all.
- A genotype of `.` at a nested site means "did not traverse", not "unknown"; analysis tools that treat `.` as missing will reduce the apparent sample size at nested sites.

### 2.3 Try it on real data

**Goal.** Take a real HPRC graph, inspect it, build the Giraffe indexes, map reads, call variants and compare with the variants the graph itself contains. The whole-genome graph needs a server; the mitochondrial chromosome of the same release is a genuine HPRC Minigraph-Cactus graph of 6 MB, so every command below runs on a laptop.

**Dataset.** HPRC Release 2, Minigraph-Cactus, CHM13-based (`hprc-v2.0-mc-chm13`), chromosome M. The graph holds 4,393 nodes, 6,017 edges, 18,176 bp of sequence and 233 paths. Two are references (`CHM13#0#chrM`, `GRCh38#0#chrM`) and the rest are one haplotype per sample. Reads are *simulated* from the HG002 path of the graph (this is a leave-in test: the true haplotype is in the graph, so it shows that the pipeline is wired correctly, not how accurate it is on a new individual).

**Assumed software.** vg 1.76.1, odgi 0.9.4, gfatools 0.4, KMC 3.2.4, bcftools 1.25 and samtools 1.25, installed from Bioconda (`micromamba create -n pg -c conda-forge -c bioconda vg odgi gfatools kmc bcftools samtools`). **Machine.** 2 cores, 8 GB; about 2 minutes in total.

**Step 1: download and convert.**

```bash
B=https://human-pangenomics.s3.amazonaws.com/pangenomes/freeze/release2/minigraph-cactus/v2.0/hprc-v2.0-mc-chm13
curl -O $B/hprc-v2.0-mc-chm13.chroms/chrM.vg          # 6.0 MB
vg stats -lz chrM.vg                                  # nodes 4393, edges 6017, length 18176
vg convert -f chrM.vg > chrM.gfa                      # GFA 1.1, haplotypes as W lines
gfatools stat chrM.gfa | head -4                      # segments 4393, links 6017
```

**Step 2: graph statistics with odgi.** The node identifiers in HPRC graphs are large (about $2\times10^8$), and `odgi build` on this file was killed for lack of memory on an 8 GB machine until the identifiers were compacted. Compact them and write paths as `P` lines first.

```bash
vg ids -c chrM.vg > chrM.c.vg                         # renumber nodes 1..N
vg convert -f -W chrM.c.vg > chrM.c.gfa               # -W: P lines instead of W lines
odgi build -g chrM.c.gfa -o chrM.og
odgi stats -i chrM.og -S                              # length 18176, nodes 4393, edges 6017, paths 233, steps 675477
```

**Step 3: index, simulate, map.**

```bash
mkdir -p idx
vg autoindex --workflow giraffe -g chrM.gfa -p idx/chrM -t 2     # 4 s: GBZ, distance index, minimizers, zipcodes
G=idx/chrM.giraffe.gbz
vg sim -x $G -P 'HG002#2#2chrM#0' -n 3300 -l 150 -e 0.001 -i 0.0002 -s 1 -q > hg002.fq   # 3,300 reads, about 30x
vg giraffe -Z $G -m idx/chrM.shortread.withzip.min -d idx/chrM.dist \
    -z idx/chrM.shortread.zipcodes -f hg002.fq -o gam -t 2 > aln.gam
vg stats -a aln.gam | head -4                                    # Total alignments: 3300, Total aligned: 3300
```

**Step 4: call on the CHM13 path and compare with the graph.**

```bash
vg pack -x $G -g aln.gam -o aln.pack -Q 5
vg call $G -k aln.pack -p CHM13#0#chrM -s HG002 > called.vcf     # 3 s
vg deconstruct $G -P CHM13 > truth.vcf                           # 38 s; every bubble, one column per sample
bcftools view -s HG002 -H truth.vcf | cut -f10 | sort | uniq -c  # 1358 .|0 and 11 .|1
bcftools query -f '%POS\n' called.vcf | tr '\n' ' '
```

**Sanity checks.** `odgi stats` must report 233 paths and 675,477 steps. `vg call` should report 11 variants in `chrM` (positions 750, 1438, 3106, 4336, 4769, 6800, 8557, 8860, 15175, 15326 and 16304), and `vg deconstruct` lists the same 11 positions as the alternative alleles of HG002 (genotype `.|1`: only one HG002 haplotype of chrM is in the graph, so the first slot is missing). If `vg call` returns none, the usual cause is `-p` naming a path that is not a reference path of the GBZ (list them with `vg paths -x idx/chrM.giraffe.gbz -L`).

**Reading a large graph without downloading it.** The whole-genome VCF has a tabix index, so a region can be fetched over HTTPS with a range request. In this test a 100 kb slice of chr22 took 4 s and 90 KB, and returned 1,524 top-level records (`LV=0`; 1,344 SNVs, 150 indels, the rest MNPs and complex sites).

```bash
U=$B/hprc-v2.0-mc-chm13.vcf.gz
bcftools view -r chr22:20000000-20100000 $U -Oz -o chr22_100kb.vcf.gz
bcftools index -t chr22_100kb.vcf.gz
bcftools view -H chr22_100kb.vcf.gz | wc -l                      # 1524
bcftools query -f '%TYPE\n' chr22_100kb.vcf.gz | sort | uniq -c  # SNP 1344, INDEL 150, ...
```

For the whole-genome Release 1.1 graph (section 1.6) the same commands apply per chromosome, but `vg autoindex` and haplotype sampling then need a machine with at least 64 GB of memory (not tested here).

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

### 3.5 HPRC Release 2 in detail

The HPRC announced the second data release on 12 May 2025 and describes it as **232 individuals** ([humanpangenome.org release 2 page](https://humanpangenome.org/hprc-data-release-2/), checked December 2026). The accompanying paper is a preprint ([Lucas et al. 2026](https://doi.org/10.64898/2026.07.21.739710), *preprint*), whose abstract says that:

- Samples were chosen by an algorithm that prioritises coverage of common variation: the **460 haplotypes** it contributes together capture over 99% of the common variation observed in a large, diversely recruited reference cohort. (232 individuals × 2 = 464; the small difference from 460 comes from how the sources count haplotypes, so use the paper's tables, not mental arithmetic, when you need an exact figure.)
- The release is about a fivefold expansion over Release 1 (47 individuals), with thousands of T2T chromosomes, and roughly half as many structurally unreliable regions and base errors per haplotype as Release 1.
- It adds whole-genome multiple alignments, gene annotation, local-ancestry estimates along every genome, and "formal pangenome coordinate systems" for variants that have no position on a linear reference. The authors report more than one hundred thousand variants per individual genome that are not succinctly described relative to existing references.

Practical consequence: when a paper says "HPRC graph", check whether it means Release 1 (47 samples) or Release 2, because sample ancestry coverage and the number of rare paths differ.

### 3.6 Pantranscriptome and panepigenome directions

A linear transcriptome annotation inherits the reference's gene models. HPRC2 reports the first *matched long-read pantranscriptome and panepigenome at this scale* ([Lucas et al. 2026](https://doi.org/10.64898/2026.07.21.739710), *preprint*): the same individuals have assemblies, full-length RNA isoform data and long-read base-modification calls (the Release 2 page notes that both HiFi and ONT data include 5-methylcytosine predictions, and that PacBio Kinnex RNA isoform data support the annotations). Two ideas follow.

- **Pantranscriptome**: isoforms are aligned to the haplotype that produced them, so isoforms from haplotype-specific exons, inserted genes or paralogues are not forced onto the wrong reference copy.
- **Panepigenome**: methylation is stored per haplotype, so allele-specific methylation can be tested in sequence that the reference lacks, and CpG sites created or destroyed by a variant are not misread as methylation change.

The open problem is a shared coordinate system: a QTL or differential-methylation call has to be reported against nodes or stable coordinates, and no mainstream QTL software yet works on graph coordinates natively.

### 3.7 Clinical use of graphs and remaining tooling gaps

The clinical case for graphs rests on **difficult, medically relevant genes**: those in segmental duplications, with paralogues or with complex structural haplotypes (for example *SMN1/SMN2*, *KIR*, *HLA*, *CYP2D6* and *GBA1*). [Wagner et al. 2022](https://doi.org/10.1038/s41587-021-01158-1) curated variation benchmarks for challenging medically relevant autosomal genes, extending benchmarking to loci that genome-wide truth sets handle poorly. A Japanese graph of 20 near-complete haplotypes reconstructed complete haplotypes in 91.2% of 30 segmentally duplicated complex regions, against 46.8% and 52.8% in two earlier graphs, and recovered minor *KIR* and *SMN* haplotypes absent from those graphs ([Suzuki et al. 2026](https://doi.org/10.1038/s41467-026-73461-x)).

Gaps that still block routine clinical use:

1. **Annotation**: ClinVar, gnomAD, dbSNP and ACMG-style classifiers are keyed to linear coordinates; an allele with no reference position cannot be looked up (section 3.2).
2. **Reporting**: HGVS nomenclature has no accepted way to name a variant relative to a graph node.
3. **Validation**: clinical laboratories need truth sets and accredited workflows; graph benchmarking is still method-comparison work ([Li et al. 2023](https://doi.org/10.1186/s13059-023-03098-2) compare ways of constructing and representing human graphs).
4. **Cost and speed**: haplotype sampling ([Sirén et al. 2024](https://doi.org/10.1038/s41592-024-02407-2)) builds a personalised graph per sample, which adds a step to every pipeline.
5. **Population coverage**: a graph carries the haplotypes it was built from; ancestries with few assemblies get less benefit (next section).

### 3.8 Population pangenomes in Asia

Only items that could be verified against their publications are listed.

| Resource | What it is | Key reported facts |
|---|---|---|
| Chinese Pangenome Consortium, phase 1 ([Gao et al. 2023](https://doi.org/10.1038/s41586-023-06173-7)) | 116 phased assemblies from 58 core samples of 36 minority ethnic groups | Average N50 above 35.63 Mb; the assemblies add 189 Mb of euchromatic polymorphic sequence and 1,367 protein-coding gene duplications to GRCh38; 15.9 million small variants and 78,072 SVs, of which 5.9 million and 34,223 were not in an earlier pangenome reference |
| JaSaPaGe ([Kulmanov et al. 2025](https://doi.org/10.1038/s41597-025-05652-y)) | Graph from phased diploid assemblies of 9 Saudi and 10 Japanese individuals | Found more variants in Japanese and Saudi samples with population-specific graphs; performance comparable to the HPRC graph |
| Japanese 20-haplotype graph ([Suzuki et al. 2026](https://doi.org/10.1038/s41467-026-73461-x)) | 20 near-complete haplotypes from 10 Japanese males | Gapless-contig N50 above 100 Mb; resolves complex SD regions (see 3.7) |
| Kinh Vietnamese assembly VHG1.2 ([Le et al. 2025](https://doi.org/10.3390/genes16050536)) | De novo assembly from PacBio long reads and Bionano optical maps, polished with Kinh short reads | 3.22 Gbp, QV 48, BUSCO 92%, 295 super-scaffolds, super-scaffold N50 50 kbp; many variants differ when called against VHG1.2 rather than hg38 |
| VN1K ([Tran et al. 2026](https://doi.org/10.1038/s41467-026-75375-0)) | 1,011 unrelated Vietnamese individuals; pangenome-graph-based variant detection, imputation panel | About 42 million variants, 7 million indels, 90 thousand SVs |

Note the difference in kind: VHG1.2 is a single, scaffold-level, hybrid assembly (not T2T and not phased), whereas the Chinese, Japanese and Saudi resources are haplotype-resolved assemblies that feed a graph. A Vietnamese T2T-level, phased, multi-sample graph had not been published as of December 2026, as far as could be verified.

### 3.9 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Minimizer seeding + chaining | True alignments contain a collinear chain of shared minimizers along one graph path | Read mapping to graphs; SV-level graph construction | vg Giraffe, minigraph, GraphAligner ([Rautiainen and Marschall 2020](https://doi.org/10.1186/s13059-020-02157-2)) | Repeats produce many spurious seeds; chaining scores seeds, not base-level fit; seeds shorter than a variant are lost |
| Partial-order alignment (sequence-to-graph DP) | An alignment is a path through a directed acyclic graph with additive scores ([Lee et al. 2002](https://doi.org/10.1093/bioinformatics/18.3.452)) | Base-level alignment inside a seeded region; consensus and graph polishing | vg (gapless/banded extension), GraphAligner, abPOA-style tools | Cost grows with read length × graph size; cycles (tandem repeats, inversions) need special handling |
| Li–Stephens haplotype copying | A new haplotype is a mosaic of panel haplotypes, switching with probability $\rho$ and mismatching with probability $\epsilon$ ([Li and Stephens 2003](https://doi.org/10.1093/genetics/165.4.2213)) | Phasing, imputation, haplotype-aware genotyping | Beagle, minimac4, PanGenie (HMM over panel haplotypes) | Needs a representative panel; cost scales with panel size; rare haplotypes are under-represented |
| k-mer count likelihood | Counts of k-mers unique to an allele are Poisson-like around a mean set by copy number and sequencing depth | Alignment-free genotyping of SNVs, indels and SVs known from the panel | PanGenie ([Ebler et al. 2022](https://doi.org/10.1038/s41588-022-01043-w)) | Only genotypes variants already in the panel; fails where no allele-specific k-mer is unique |
| Pileup-based genotype likelihood / neural caller | Read evidence at a site, after projection, is informative about the genotype | Small-variant calling after mapping to a graph | `vg call`, DeepVariant (pangenome-aware, *preprint*) | Projection to a linear reference discards graph context unless the caller is told about it |

**Which to choose.** For short-read cohorts of thousands of samples, use Giraffe with haplotype sampling for SNVs and indels, and add PanGenie for SVs known from the panel: both are fast and need no new assemblies. For long reads or assemblies, use seed-chain-extend graph aligners (GraphAligner, minigraph) because alignment cost dominates. Reach for a Li–Stephens-type model whenever the question is *which panel haplotype is this sample closest to* (imputation, haplotype sampling, local ancestry), and reach for k-mer likelihoods when mapping ambiguity is the problem (segmental duplications).

> **Worked example: k-mer genotype likelihood.** A biallelic SV has an ALT-specific unique k-mer and a REF-specific unique k-mer. Sample depth gives about 15 copies per allele copy (30× diploid), and a background error mean of 0.5 is assumed for an absent allele. Observed counts: ALT-specific 14, REF-specific 17. Model counts as Poisson, $P(x\mid\lambda)=e^{-\lambda}\lambda^x/x!$.
> - 0/0: expected (ALT, REF) = (0.5, 30): $P(14\mid 0.5)\,P(17\mid 30)=4.25\times10^{-16}\times3.40\times10^{-3}=1.44\times10^{-18}$.
> - 0/1: expected (15, 15): $0.1024\times0.0847=8.68\times10^{-3}$.
> - 1/1: expected (30, 0.5): $5.13\times10^{-4}\times1.30\times10^{-20}=6.68\times10^{-24}$.
>
> With a uniform prior the posterior probability of 0/1 is essentially 1 (the other two are of order $10^{-16}$ and $10^{-22}$). A weak signal changes this: for counts (4, 24) the likelihoods are 6.73×10⁻⁵ (0/0), 5.36×10⁻⁶ (0/1) and 1.84×10⁻⁴⁰ (1/1), so the posterior is 0.926 for 0/0 and 0.074 for 0/1: four ALT k-mers are better explained by errors than by a het allele at 30×. PanGenie's real model also uses local coverage and the panel haplotype HMM, so this is the core idea, not the full tool.

The same calculation in Python (`scipy.stats.poisson`; run here, it reproduces the numbers above):

```python
from scipy.stats import poisson

def kmer_posterior(alt, ref, depth=15.0, err=0.5):
    """Genotype posterior from the counts of one ALT-specific and one REF-specific k-mer."""
    expect = {"0/0": (err, 2 * depth), "0/1": (depth, depth), "1/1": (2 * depth, err)}
    lik = {g: poisson.pmf(alt, a) * poisson.pmf(ref, r) for g, (a, r) in expect.items()}
    z = sum(lik.values())
    return {g: v / z for g, v in lik.items()}

print(kmer_posterior(14, 17))   # 0/1 posterior ~ 1.0
print(kmer_posterior(4, 24))    # 0/0 about 0.926, 0/1 about 0.074
```

> **Worked example: one Li–Stephens forward pass.** Four panel haplotypes over three sites: P1 = 0 0 0, P2 = 0 1 1, P3 = 1 1 0, P4 = 1 0 1. The target is 0 1 1. Use mismatch $\epsilon = 0.01$ and switch probability $\rho = 0.1$ per step; each haplotype starts with prior 1/4. Forward value: $\alpha_{t+1}(k) = \big[(1-\rho)\,\alpha_t(k) + (\rho/4)\sum_j \alpha_t(j)\big]\,e_k$, where $e_k = 1-\epsilon$ for a match and $\epsilon$ for a mismatch.
> - Site 1 (target 0): $\alpha = 0.25\times0.99 = 0.2475$ for P1 and P2; $0.25\times0.01 = 0.0025$ for P3 and P4. Sum 0.5.
> - Site 2 (target 1): P2 gives $(0.9\times0.2475+0.025\times0.5)\times0.99=0.2329$; P1 gives $(0.9\times0.2475+0.0125)\times0.01=0.0024$; P3 gives $(0.9\times0.0025+0.0125)\times0.99=0.0146$; P4 gives $(0.9\times0.0025+0.0125)\times0.01=1.5\times10^{-4}$.
> - Site 3 (target 1) leaves P2 at 0.2137, P4 at 0.0063, P3 at 1.9×10⁻⁴ and P1 at 8.4×10⁻⁵. Normalising, the posterior that the target currently copies P2 is 0.970, P4 0.029. P2 is the only panel haplotype that matches at all three sites, so it dominates; P4 gets weight because one switch there explains the last site.

The forward pass as code (NumPy; run here, it gives the posterior 0.970 for P2 and 0.029 for P4):

```python
import numpy as np

panel = np.array([[0, 0, 0], [0, 1, 1], [1, 1, 0], [1, 0, 1]])   # rows: panel haplotypes P1..P4
target = np.array([0, 1, 1])
eps, rho = 0.01, 0.1
K = panel.shape[0]
emit = np.where(panel == target, 1 - eps, eps)                    # K x sites
alpha = emit[:, 0] / K                                            # uniform prior, first site
for t in range(1, panel.shape[1]):
    alpha = ((1 - rho) * alpha + rho / K * alpha.sum()) * emit[:, t]
print(alpha / alpha.sum())                                        # [~0, 0.970, 0.001, 0.029]
```

**Haplotype sampling and k-mer genotyping on the command line.** Giraffe's haplotype sampling selects the panel haplotypes closest to the sample's k-mers (a Li–Stephens-style choice, made on k-mer counts instead of genotypes). It needs a GBZ, a distance index, an r-index, a `.hapl` file built once per graph, and a KFF k-mer count of the reads (k = 29, to match the minimizer index). Run on the chrM graph from section 2.3 (about 2 s):

```bash
G=idx/chrM.giraffe.gbz
vg gbwt -r idx/chrM.giraffe.ri -Z $G                                    # r-index
vg haplotypes -d idx/chrM.dist -r idx/chrM.giraffe.ri -H chrM.hapl $G   # haplotype information, once per graph
mkdir -p ktmp && kmc -k29 -m2 -okff -t2 -fq hg002.fq hg002 ktmp         # reads -> hg002.kff
vg haplotypes -i chrM.hapl -k hg002.kff -g chrM.sampled.gbz \
    --num-haplotypes 4 --include-reference -d idx/chrM.dist $G
vg gbwt -Z chrM.sampled.gbz -c                                          # 6 paths: CHM13, GRCh38 and 4 sampled haplotypes
```

For a diploid human sample add `--diploid-sampling` (then `--num-haplotypes` counts candidates, 32 by default). Giraffe can also do the sampling itself and map to the personalised graph in one step; on the chrM test this took 10 s and aligned 3,300 of 3,300 reads:

```bash
vg giraffe -Z $G --haplotype-name chrM.hapl --kff-name hg002.kff -f hg002.fq -o gam -t 2 > sampled.gam
```

PanGenie genotypes known variants from read k-mers and the panel haplotypes, without alignment. Both the reference FASTA and the panel VCF must be uncompressed and the reads must not be compressed; the panel must be a phased multi-sample VCF. This command was not executed here (the flags are those of PanGenie 4.2.1 `--help`):

```bash
# not executed here
PanGenie -i reads.fq -r chm13v2.0.fa -v panel.vcf -j 8 -t 8 -s SAMPLE -o sample_pangenie
# the output VCF name starts with the -o prefix
```

## 4. Future directions (2024–2026)

- HPRC Release 3 and more ancestry-specific graphs, including Southeast Asian haplotypes.
- Pangenome-native coordinates and gene annotation, so that results need not be projected onto one linear sequence.
- Association testing on graph-derived variants, including SVs and tandem repeats.
- Pangenome-aware callers becoming the default in production pipelines.

### 4.1 Research directions

- **Graph-native coordinates and annotation**: HPRC2 proposes formal coordinate systems for off-reference variation ([Lucas et al. 2026](https://doi.org/10.64898/2026.07.21.739710), *preprint*). The open question is whether ClinVar, gnomAD and HGVS adopt them or keep projecting onto GRCh38/CHM13.
- **Association on graph variants**: GWAS and QTL pipelines that accept multiallelic SVs and nested bubbles without flattening them, and handle LD between a nested allele and flanking SNPs.
- **Pantranscriptome and panepigenome QTLs**: isoform- and methylation-QTL mapping per haplotype (section 3.6).
- **Better small-variant callers on graphs**, and long-read modes of Giraffe, so that the same graph serves short- and long-read cohorts.
- **Diverse, ancestry-matched graphs**: Southeast Asian assemblies are the clearest gap; Vietnam currently has a scaffold-level Kinh assembly (VHG1.2) and a graph-aware short-read resource (VN1K), but no phased T2T-level graph.

### 4.2 Applications

- **Clinical genomics of difficult genes**: lower false positives in falsely duplicated regions ([Aganezov et al. 2022](https://doi.org/10.1126/science.abl3533)), and complete haplotypes at *KIR*, *SMN* and similar loci ([Suzuki et al. 2026](https://doi.org/10.1038/s41467-026-73461-x)). A pragmatic route today is to call on a graph or CHM13 and report on GRCh38 (see [liftover](../liftover-kmers/)).
- **Population reference building**: population-specific graphs recover more variants in the population they represent (Japanese and Saudi graphs, [Kulmanov et al. 2025](https://doi.org/10.1038/s41597-025-05652-y); VN1K, [Tran et al. 2026](https://doi.org/10.1038/s41467-026-75375-0)).
- **Pharmacogenomics and immunogenetics**: haplotype-resolved *CYP2D6*, *HLA* and *KIR* calling where short-read callers fail because of paralogues.
- **Imputation panels with SVs**: graph genotyping of SVs in a reference cohort, then imputation into array cohorts (section 5).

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

<details>
<summary>5. Split the PanSN name `HG002#2#chr1` and say what each field means. What goes wrong if a graph is built from contigs named `chr1` only?</summary>

Sample `HG002`, haplotype `2` (the second haplotype of a phased diploid assembly), contig `chr1`. With bare `chr1` names, two haplotypes of one sample (and different samples) share a contig name; tools that subset by sample or haplotype (odgi, vg, PGGB's partitioning) cannot tell them apart, and paths are collapsed or rejected.
</details>

<details>
<summary>6. A haplotype H4 = ACGTCA is added to the three-haplotype graph (reference path H1 = ACGTTGCA). Write its walk and the left-normalised VCF record against H1.</summary>

H4 skips node 4 (`TG`): walk 1→2→6 spells ACG·T·CA = `ACGTCA`. Against H1 the deleted sequence is `TG`. VCF needs an anchor base: POS 4, REF `TTG`, ALT `T` (anchor `T` is the base at 1-based position 4; `TG` at positions 5–6 is deleted).
</details>

<details>
<summary>7. At 30× diploid depth a unique ALT k-mer is seen 4 times and the unique REF k-mer 24 times. Using the Poisson model in section 3.9 (error mean 0.5), which genotype is most likely, and what would you do next?</summary>

Likelihoods: 0/0 = 6.73×10⁻⁵, 0/1 = 5.36×10⁻⁶, 1/1 ≈ 1.8×10⁻⁴⁰; with a uniform prior P(0/0) = 0.926. Genotype 0/0. Because 4 is not zero, check whether the k-mer is genuinely unique (repeat copies or mapping errors inflate counts) and whether local coverage is lower than 30×; the real tool combines k-mers with the panel HMM and a prior from allele frequency.
</details>
