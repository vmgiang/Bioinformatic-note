---
title: "2. Intermediate: liftover tools"
linkTitle: "Intermediate"
weight: 2
math: true
---

| Data | Tools | Notes |
|---|---|---|
| Intervals, BED, BAM | UCSC liftOver, CrossMap ([Zhao et al. 2014](https://doi.org/10.1093/bioinformatics/btt730)) | CrossMap is actively maintained |
| VCF (SNVs, indels) | **BCFtools +liftover** ([Genovese et al. 2024](https://doi.org/10.1093/bioinformatics/btae038)), Picard LiftoverVcf | BCFtools had the lowest drop rate and was fastest; it swaps REF/ALT when the new reference carries the old ALT allele |
| Annotations (GFF/GTF) | Liftoff ([Shumate and Salzberg 2021](https://doi.org/10.1093/bioinformatics/btaa1016)) | Aligns genes, not coordinates |
| Reads | Re-align | Faster than it sounds, and exact |
| Chromatin contacts | HiCLift ([Wang and Yue 2023](https://doi.org/10.1093/bioinformatics/btad389)) | For pairs and matrices |
| Epigenomic data | Benchmark: [Luu et al. 2020](https://doi.org/10.1093/nargab/lqaa054) | Six tools on CpG sites and WGBS |

**Rules of thumb.** Re-align raw data whenever possible; use liftover for summary statistics and legacy call sets. Report how many records failed, and where. For GRCh38 → CHM13, use the UCSC `hg38ToHs1` chain. After lifting a VCF, re-check REF alleles against the new FASTA and normalise indels (`bcftools norm -f ref.fa -m -any`).

**Lifting GWAS summary statistics** deserves its own care: positions move, but so can strand and the identity of the effect allele. Carry the effect allele explicitly, flip the sign of the effect when alleles are swapped, and drop palindromic (A/T, C/G) variants whose strand cannot be resolved from the alleles alone.

## 2.1 GRCh38 → T2T-CHM13: what fails and why

Lifting to [T2T-CHM13](../../t2t-pangenome/) is harder than the usual GRCh37 → GRCh38 step, because the new assembly is not a patched version of the old one. [Aganezov et al. 2022](https://doi.org/10.1126/science.abl3533) describe CHM13 as adding nearly 200 Mb of sequence and correcting thousands of structural errors, and [Yang et al. 2023](https://doi.org/10.1186/s13059-023-02995-w) found 67 additional large discrepant regions (about 21.6 Mb, excluding telomeres and centromeres) beyond the previously reported non-syntenic regions. Failures fall into five groups.

| Failure | Mechanism | What you see | What to do |
|---|---|---|---|
| Newly resolved sequence | CHM13 has bases (centromeric satellites, acrocentric short arms, some SDs) with no GRCh38 counterpart | Nothing lifts *into* these regions; lifting CHM13 → GRCh38 fails there | Call variants natively on CHM13 if you need them; never infer absence of variants from a failed lift |
| Modelled GRCh38 sequence | GRCh38 centromeres are sequence-based models ([Schneider et al. 2017](https://doi.org/10.1101/gr.213611.116)), not the real arrays | Variants called inside the model lift to arbitrary satellite positions or fail | Mask GRCh38 centromere models before lifting |
| False duplication in GRCh38 | Two GRCh38 loci correspond to one true locus (for example parts of chr21 including *CBS* and *KCNE1*, see [chapter 2](../../t2t-pangenome/)) | Two records collapse onto one CHM13 position (many-to-one); duplicated or conflicting rows after the lift | Detect duplicate CHROM/POS/REF/ALT after lifting and merge or drop on purpose |
| Collapsed repeat in GRCh38 | One GRCh38 locus corresponds to two or more CHM13 copies | One record maps to several targets (one-to-many); strict tools discard it | Re-align reads; do not guess a copy |
| Allele or strand differences | Block lies on the opposite strand, or CHM13 carries the old ALT allele | REF does not match the new FASTA | Complement alleles on a flip, swap REF and ALT when ALT matches, update AC, AF and genotypes |

**Coordinate-dependent annotations** do not move with a variant. Gene models should be re-derived with Liftoff (gene alignment), not by lifting exons one base at a time. Frequency and interpretation resources keyed to GRCh38 coordinates (gnomAD, ClinVar, GWAS Catalog, dbSNP, ENCODE peaks, mappability and blacklist tracks, PRS weight files, LD reference panels) either need a coordinate-matched version or a lift with the failures counted. A resource keyed only to rsID survives better than one keyed to position, but an rsID can map to more than one CHM13 locus after a duplication is resolved.

> **Worked example: one VCF record with a strand flip and a REF/ALT swap.** A chain block maps GRCh38 `chr1:10,000–12,000` to CHM13 `chr1:48,000–50,000` on the **minus** strand. The record is `chr1 10500 . A G`, with `AC=6;AN=20;AF=0.30` and ten samples (five 0/0, four 0/1, one 1/1).
> 1. *Coordinate.* On a minus-strand block the offset runs backwards: new position = 50,000 − (10,500 − 10,000) = **49,500**.
> 2. *Strand.* Complement the alleles: A → T, G → C, so the record reads REF T, ALT C.
> 3. *Check against the new FASTA.* Suppose CHM13 has `C` at chr1:49,500. REF `T` does not match, but `C` matches the (complemented) ALT. The new assembly carries what was the ALT allele, so this is a REF/ALT swap: REF = C, ALT = T.
> 4. *Update fields.* Allele counts swap: AC' = AN − AC = 20 − 6 = 14, AF' = 14/20 = 0.70. Genotype indices swap: 0/0 → 1/1 (five samples), 0/1 → 0/1 (four), 1/1 → 0/0 (one). Check: AC' = 5×2 + 4×1 + 0 = 14.
> 5. *If the base were neither C nor T*, the record is dropped: the assemblies disagree at that site beyond a simple swap.
>
> A palindromic SNP (A/T or C/G) shows why strand matters: after complementing, A/T is still A/T, so the genome cannot say whether the strand flipped or the alleles swapped. With AF near 0.5 the two cases are indistinguishable from frequencies, which is why GWAS lifting drops palindromic variants with ambiguous frequency.

> **Worked example: why "98% lifted" is not enough.** Hypothetical audit of 100,000 variants. Of these, 5,000 lie in segmental duplications and 95,000 do not; 2,000 variants fail to lift. If 600 failures fall in the 5,000 SD variants, the SD failure rate is 600/5,000 = 12.0%, versus 1,400/95,000 = 1.47% elsewhere, an 8.1-fold enrichment, even though the overall rate looks like a harmless 2.0%. Always stratify the failure rate by region class (SD, centromere, low mappability, gene of interest).

## 2.2 Try it on real data

**Goal.** Lift a real GRCh38 VCF to T2T-CHM13 with three tools and compare how many records each keeps. The result is a clear demonstration of why the REF/ALT swap in section 2.1 matters.

**Dataset.** A 500 kb slice (`chr21:20,000,000-20,500,000`) of the 1000 Genomes high-coverage phased panel on GRCh38 ([Byrska-Bishop et al. 2022](https://doi.org/10.1016/j.cell.2022.08.004); file listed in section 1.5), reduced to three samples (HG00096, HG00097, NA12878) and to the 1,782 SNVs and indels that vary among them. The chain is UCSC `hg38ToHs1.over.chain.gz`. Only chromosome 21 of each assembly is needed as FASTA.

**Assumed software.** bcftools 1.25, CrossMap 0.7.3 (`pip install CrossMap`), UCSC `liftOver` and `twoBitToFa` (Bioconda `ucsc-liftover`, `ucsc-twobittofa`), and the `+liftover` plugin of bcftools. The plugin is distributed separately ([freeseek/score](https://github.com/freeseek/score), version 2026-02-06 tested): copy `liftover.c` into the `plugins/` directory of the bcftools 1.25 source tree and run `make HTSDIR=../htslib-1.25 plugins/liftover.so`, then set `BCFTOOLS_PLUGINS` to that directory. **Machine.** 2 cores, 8 GB. CrossMap took 60 s and 0.3 GB (most of it reading the chain); `liftOver` 1 s and 70 MB; `bcftools +liftover` under 1 s.

**Step 1: data.**

```bash
U=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr21.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
bcftools view -r chr21:20000000-20500000 -s HG00096,HG00097,NA12878 -c 1 -i 'TYPE!="other"' $U \
  | bcftools annotate -x INFO,FORMAT/PS -Oz -o hg38_chr21_500kb.vcf.gz      # about 20 s, 17 KB
bcftools index -t hg38_chr21_500kb.vcf.gz
curl -O https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHs1.over.chain.gz
curl -O https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr21.fa.gz && gunzip -c chr21.fa.gz > hg38.chr21.fa
twoBitToFa https://hgdownload.soe.ucsc.edu/goldenPath/hs1/bigZips/hs1.2bit:chr21 hs1.chr21.fa   # fetches only chr21
samtools faidx hg38.chr21.fa; samtools faidx hs1.chr21.fa
```

**Step 2: three lifts.**

```bash
# (a) CrossMap: does not swap REF/ALT; sites where CHM13 carries the old ALT are dropped
CrossMap vcf hg38ToHs1.over.chain.gz hg38_chr21_500kb.vcf.gz hs1.chr21.fa lifted_crossmap.vcf

# (b) UCSC liftOver on intervals (BED, 0-based half-open)
bcftools query -f '%CHROM\t%POS0\t%END\t%ID\n' hg38_chr21_500kb.vcf.gz > sites.hg38.bed
liftOver sites.hg38.bed hg38ToHs1.over.chain.gz sites.hs1.bed sites.unmapped.bed

# (c) bcftools +liftover: swaps alleles, flips strand, fixes genotypes and tags
export BCFTOOLS_PLUGINS=/path/to/bcftools-1.25/plugins
bcftools +liftover --no-version -Ou hg38_chr21_500kb.vcf.gz -- \
    -s hg38.chr21.fa -f hs1.chr21.fa -c hg38ToHs1.over.chain.gz \
    --reject rejected.vcf -O v --write-reject --fix-tags \
  | bcftools sort -Oz -o lifted_bcftools.vcf.gz
bcftools index -t lifted_bcftools.vcf.gz
```

**Step 3: audit.**

```bash
grep -vc '^#' lifted_crossmap.vcf lifted_crossmap.vcf.unmap     # records written, records failed
awk '!/^#/{print $NF}' lifted_crossmap.vcf.unmap | sort | uniq -c
grep -vc '^#' sites.hs1.bed sites.unmapped.bed
bcftools view -H lifted_bcftools.vcf.gz | wc -l; grep -vc '^#' rejected.vcf
bcftools query -f '%INFO/SWAP\n' lifted_bcftools.vcf.gz | sort | uniq -c
bcftools norm -f hs1.chr21.fa --check-ref w -m -any lifted_bcftools.vcf.gz -Ov -o /dev/null   # REF check against CHM13
```

**What you should see (December 2026 run).**

| Tool | Input records | Lifted | Not lifted | Notes |
|---|---|---|---|---|
| CrossMap `vcf` | 1,782 | 818 | 964 | 954 `Fail(REF==ALT)` (CHM13 carries the GRCh38 ALT allele), 10 `Fail(Unmap)` |
| UCSC `liftOver` (BED, one interval per variant) | 1,782 | 1,713 | 69 | 6 SNVs and 63 indels; reasons are `Deleted in new` (9) and `Partially deleted in new` (60). Coordinates only: no alleles are checked |
| `bcftools +liftover` | 1,782 | 1,779 | 3 | 920 records swapped (`SWAP=1`), 79 with the CHM13 base added as a new REF (`SWAP=-1`), 3 rejected as `UnmappedAnchors` |

The `bcftools +liftover` header line reads `Lines total/swapped/reference added/rejected: 1782/920/79/3`. `bcftools norm --check-ref w` should print no REF mismatch warning for its output. A swapped record shows the genotype change directly: the first record, `chr21:20001109 C>T` with genotypes `1|1 1|1 1|1` on GRCh38, becomes `chr21:18361729 T>C` with `0|0 0|0 0|0` on CHM13, because the three people carry the allele that CHM13 has as its reference base.

**Why the gap.** In this slice most of the chosen sites differ from GRCh38 in all three people, which suggests that GRCh38 carries the minor allele there and CHM13 the common one. CrossMap lifts the position, sees that the new REF equals the old ALT and drops the record (`Fail(REF==ALT)`); in this test `--no-comp-alleles` still gave 964 failures. For GWAS summary statistics or a variant list this is a silent loss of exactly the sites that differ between the two references. Among the 818 records that both CrossMap and `bcftools +liftover` lifted, 808 have the same CHM13 position. The other 10 are all indels in short repeats, where the two tools place the indel differently (`bcftools +liftover` left-aligns it against the CHM13 sequence).
