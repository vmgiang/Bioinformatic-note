---
title: "1. Beginner"
linkTitle: "Beginner"
weight: 1
math: true
---

## 1.1 How liftover works

{{< figure src="images/guide/g11_chain.png" caption="**Fig. 11.1 | How a chain file maps coordinates between assemblies.** Aligned blocks link the old build (top) to the new build (bottom). Inside a block, liftover adds a constant offset: position 3,000 in block 1 (1,000–4,999) maps to 4,300 (offset +1,300). A position in a gap (5,030) has no target; a position in a block duplicated in the new build (dup) has two targets and is ambiguous; sequence present only in the new build (ins) has no source position. Schematic." >}}

A **chain file** lists aligned blocks between two assemblies: "positions 1,000–4,999 on build A correspond to 2,300–6,299 on build B", then a gap, then the next block. Liftover maps a position through the block that contains it, by adding that block's offset.

> **Worked example.** Block 1 runs 1,000–4,999 on the old build and 2,300–6,299 on the new one, so the offset is $2300 - 1000 = +1300$ and position 3,000 lifts to 4,300. Position 5,030 falls in the gap between blocks and fails. A position inside a region duplicated in the new build maps to two places, and a strict tool drops it rather than choose.

Every liftover therefore loses records, and the loss is not random: it concentrates in segmental duplications, centromeres and regions that differ between builds — exactly the regions where [T2T and pangenome references](../../t2t-pangenome/) changed the most. Reporting an overall "99% lifted" hides that the missing 1% is systematically the hard part of the genome.

Two further traps:

- **Strand flips.** A block can map in reverse orientation; alleles then need reverse-complementing. For a VCF, REF and ALT must be re-checked against the new reference.
- **REF/ALT swaps.** If the new assembly carries what used to be the ALT allele, a naive lift produces a record whose REF does not match the FASTA. BCFtools `+liftover` handles this by swapping the alleles and flipping the allele frequency and genotypes.

## 1.2 k-mers

A **k-mer** is a substring of length $k$. `ACGTAC` with $k = 3$ has the k-mers `ACG`, `CGT`, `GTA`, `TAC` — a sequence of length $L$ has $L - k + 1$ of them. Because DNA has two strands, tools usually count **canonical** k-mers: the lexicographically smaller of a k-mer and its reverse complement.

**Choosing k.** The number of possible k-mers is $4^k$. For a genome of $3 \times 10^9$ bases, a random sequence would need $4^k \gg 3 \times 10^9$ for k-mers to be mostly unique; $4^{16} = 4.3 \times 10^9$ is already comparable, and $k = 21$ ($4.4 \times 10^{12}$) leaves a wide margin, which is why 21 and 31 are the usual choices. Smaller $k$ is more tolerant of errors and divergence (useful for distant species); larger $k$ is more specific but more sensitive to sequencing errors.

## 1.3 Worked example: Mash distance

Mash ([Ondov et al. 2016](https://doi.org/10.1186/s13059-016-0997-x)) estimates the Jaccard index $j$ between two k-mer sets from small sketches (MinHash), then converts it into an approximate mutation rate:

$$
D = -\frac{1}{k}\ln\frac{2j}{1+j}.
$$

For $j = 0.5$ and $k = 21$: $2j/(1+j) = 0.667$, $\ln 0.667 = -0.405$, so $D = 0.405/21 = 0.019$, about 1.9% sequence divergence. The logic: a single substitution destroys up to $k$ k-mers, so a small divergence removes many shared k-mers.

{{< figure src="images/guide/g11_kmer.png" caption="**Fig. 11.2 | *k*-mer spectra and Mash distance.** **a**, Count histogram of 21-mers from reads of a diploid genome at 30× *k*-mer coverage. Error *k*-mers accumulate at low counts (off scale), heterozygous *k*-mers peak near half coverage (15×), homozygous *k*-mers at full coverage (30×) and two-copy repeats near 60×. **b**, Mash distance *D* = −(1/*k*) ln[2*j*/(1 + *j*)] as a function of the Jaccard index *j* for *k* = 15, 21 and 31; the point marks the worked example (*j* = 0.5, *k* = 21, *D* = 1.9%). Data in **a** are simulated." >}}

## 1.4 Worked example: reading a k-mer spectrum

In Fig. 11.2a the homozygous peak sits at coverage 30 and the heterozygous peak at 15. From such a histogram GenomeScope reads off:

- **Genome size**: total k-mers in the reads, excluding the error peak, divided by the homozygous coverage. With $6 \times 10^{10}$ non-error k-mers and coverage 30, the estimate is $2 \times 10^9$ bases.
- **Heterozygosity**: from the area of the heterozygous peak relative to the homozygous one.
- **Repeats**: the shoulder near twice the homozygous coverage, here at 60, holds two-copy sequence.

This is how genome size and heterozygosity are estimated before any assembly is attempted, and why an unexpected second peak is the first sign of contamination or of an unexpected ploidy.

## 1.5 Public datasets for liftover and k-mer work

Sizes are the bytes served by the hosting site in December 2026.

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| UCSC chain hg38 → CHM13 | `hg38ToHs1.over.chain.gz` ([UCSC liftOver directory](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/)) | Chain file from GRCh38 to T2T-CHM13v2.0 (UCSC name `hs1`) | 2.7 MB | Lifting GRCh38 BED, VCF and summary statistics to CHM13 |
| UCSC chain CHM13 → hg38 | `hs1ToHg38.over.chain.gz` ([hs1 liftOver directory](https://hgdownload.soe.ucsc.edu/goldenPath/hs1/liftOver/)) | The reverse direction | 2.9 MB | Returning CHM13 results to GRCh38 annotation |
| UCSC chain hg19 → hg38 | `hg19ToHg38.over.chain.gz` ([hg19 liftOver directory](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/)) | Chain file from GRCh37 to GRCh38 | 0.23 MB | The common legacy step; a useful contrast with the harder CHM13 lift |
| 1000 Genomes high-coverage phased panel, chr21 | `1kGP_high_coverage_Illumina.chr21.filtered.SNV_INDEL_SV_phased_panel.vcf.gz` under `ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/` ([Byrska-Bishop et al. 2022](https://doi.org/10.1016/j.cell.2022.08.004)) | 3,202 samples on GRCh38, tabix-indexed | 427 MB per chromosome (region slices are a few MB) | A real GRCh38 VCF to lift; used in section 2.2 |
| *E. coli* B REL606 reads | SRR2584863 (BioProject PRJNA295606) | Illumina HiSeq 2500 paired reads, 1,553,259 pairs, 466 Mb | 183 MB + 191 MB gzipped FASTQ | k-mer counting, GenomeScope, Mash, Merqury (section 3) |
| *E. coli* B REL606 genome | GCF_000017985.1 (NC_012967.1) | Complete genome, 4,629,812 bp | 1.4 MB gzipped FASTA | Reference for Mash distance and Merqury QV |

The ENA record lists the strain of SRR2584863 as REL7179B, a clone derived from REL606, so genuine differences from the REL606 genome are expected; they lower the apparent QV of the reference and are worth remembering when reading the Merqury output in section 3.

Download used by the k-mer examples in section 3 (single-end use of read 1: 1,553,259 reads, about 50x of the 4.6 Mb genome):

```bash
mkdir -p ecoli && cd ecoli
curl -O https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR258/003/SRR2584863/SRR2584863_1.fastq.gz     # 183 MB
curl -L -o ref.fna.gz https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/017/985/GCF_000017985.1_ASM1798v1/GCF_000017985.1_ASM1798v1_genomic.fna.gz
zcat SRR2584863_1.fastq.gz > r1.fq        # 571 MB; Jellyfish and Mash read plain FASTQ
zcat ref.fna.gz > ref.fa                  # 4.7 MB, one record NC_012967.1
```
