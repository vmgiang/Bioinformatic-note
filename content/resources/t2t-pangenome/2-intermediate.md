---
title: "2. Intermediate: building and using graphs"
linkTitle: "Intermediate"
weight: 2
math: true
---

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

## 2.1 Calling variants against a pangenome

{{< figure src="images/guide/g2_calling.png" caption="**Fig. 2.5 | Two routes from short reads to pangenome-based variant calls.** Top, reads are mapped to a haplotype-sampled graph with vg Giraffe, projected onto a linear reference (CHM13 or GRCh38) with vg surject, and called with a pangenome-aware DeepVariant model. Bottom, *k*-mer counts of the sample are used by PanGenie to genotype structural variants known from the panel haplotypes. The two call sets are merged into one set of SNVs, indels and SVs. Schematic." >}}

1. Map short reads with Giraffe to a haplotype-sampled graph.
2. Project alignments onto a linear coordinate system (`vg surject`) for tools that need BAM.
3. Call small variants with DeepVariant. A pangenome-aware DeepVariant that sees the panel haplotypes as extra pileup rows reduces errors further ([Asri et al. 2025](https://doi.org/10.1101/2025.06.05.657102), *preprint*).
4. Genotype SVs from the panel with PanGenie or `vg call`, and merge.

## 2.2 Reporting a bubble as VCF (`vg deconstruct`)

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

## 2.3 Try it on real data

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
