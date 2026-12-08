---
title: "1. Beginner"
linkTitle: "Beginner"
weight: 1
math: true
---

## 1.1 What a variant is

A **variant** is a position where a genome differs from the reference sequence.

| Class | Size | Example | Typical frequency in one genome |
|---|---|---|---|
| SNV (single-nucleotide variant) | 1 bp | A → G | ~4–5 million per genome |
| Indel | 1–49 bp | `CAG` → `C` | ~0.5–0.6 million |
| Structural variant (SV) | ≥ 50 bp | deletion, insertion, inversion, duplication, translocation | ~20,000–25,000 with long reads |
| Copy-number variant (CNV) | usually kb–Mb | an SV that changes dosage | dozens of large ones |
| Tandem repeat expansion | variable | `(CAG)n` | thousands of polymorphic loci |

A **SNP** is an SNV common enough to be polymorphic in a population (by convention minor allele frequency ≥ 1%). Most variants in any one person are common; most variants in a population are rare.

## 1.2 Three ways to measure them

| Platform | What you get | Cost per sample | Typical use |
|---|---|---|---|
| SNP array | 0.5–2 million chosen sites, genotype from probe intensity | Lowest | Large cohorts; GWAS after imputation |
| Low-pass WGS (0.5–4×) | Genotype likelihoods at all sites, completed by imputation | Low | Alternative to arrays, better for rare and population-specific variants |
| Short-read WGS (30×) | All accessible SNVs and indels; SVs only partly | Medium | Clinical genomes, population cohorts |
| Long-read WGS (HiFi, ONT) | SVs, repeats, phasing and methylation in one run | Highest | SV catalogues, assemblies, difficult genes |

An array only sees what it was designed to see. It was usually designed on European data, so a population-specific variant common in Vietnam may simply be absent from the chip. Imputation (Section 2.4) fills part of that gap, but only if the reference panel contains the variant.

## 1.3 File formats

**VCF** (Variant Call Format) is the common language. One header block, then one line per site:

```text
#CHROM  POS      ID  REF  ALT  QUAL  FILTER  INFO       FORMAT          SAMPLE1
chr1    1234567  .   A    G    812   PASS    AC=1;AN=2  GT:AD:DP:GQ:PL  0/1:6,4:10:50:50,0,90
```

Read the sample column against `FORMAT`:

- `GT = 0/1`: heterozygous (one REF, one ALT allele). `0|1` would mean phased: REF on the first haplotype, ALT on the second.
- `AD = 6,4`: six reads support REF, four support ALT.
- `DP = 10`: total depth.
- `PL = 50,0,90`: Phred-scaled likelihoods of the genotypes REF/REF, REF/ALT, ALT/ALT, normalised so that the best is 0 (worked out in Section 1.4).
- `GQ = 50`: genotype quality, the difference between the best and second-best PL.

Other formats:

- **gVCF** adds "reference blocks" for non-variant stretches, so that many samples can be jointly genotyped later without re-reading BAMs.
- **PLINK 1** (`.bed/.bim/.fam`) stores hard calls in 2 bits per genotype; **PLINK 2** (`.pgen/.pvar/.psam`) also stores dosages.
- **BGEN** stores genotype probabilities compactly and is the usual format for imputed dosages in large cohorts.

**Coordinates.** VCF is 1-based; BED is 0-based and half-open, so the first base of a chromosome is `chr1 0 1` in BED and `chr1 1` in VCF. Always record the build (GRCh37, GRCh38 or T2T-CHM13): the same position number means a different base in each.

## 1.4 Worked example: genotype likelihoods

The caller asks: given the reads, how likely is each genotype? Take the site above: 10 reads, 6 show A (REF) and 4 show G (ALT), and every base has an error probability $\varepsilon = 0.01$.

- If the true genotype is **AA**, each A read is correct with probability $0.99$ and each G read is an error with probability $0.01$:
$$ L(AA) = 0.99^6 \times 0.01^4 = 9.4 \times 10^{-9}. $$
- If the genotype is **AG**, each read comes from either chromosome with probability ½, so every read has probability ½ whatever it shows:
$$ L(AG) = 0.5^{10} = 9.77 \times 10^{-4}. $$
- If the genotype is **GG**:
$$ L(GG) = 0.01^6 \times 0.99^4 = 9.6 \times 10^{-13}. $$

Phred-scale each relative to the best, $\mathrm{PL} = -10\log_{10}\!\big(L/L_{\max}\big)$:

$$
\mathrm{PL}_{AA} = -10\log_{10}\frac{9.4\times10^{-9}}{9.77\times10^{-4}} = 50,\qquad
\mathrm{PL}_{AG} = 0,\qquad
\mathrm{PL}_{GG} = 90 .
$$

So `PL = 50,0,90`, and the genotype quality is the gap to the runner-up, `GQ = 50`: AG is $10^{5}$ times more likely than AA. With only 4 reads (3 A, 1 G) the same calculation gives a much smaller gap, which is why low-depth calls need imputation or joint calling to be reliable.

## 1.5 Worked example: allele frequency and Hardy–Weinberg

Genotype counts in 1,000 people: AA = 380, Aa = 440, aa = 180.

$$
p = \frac{2 \times 380 + 440}{2 \times 1000} = 0.6, \qquad q = 0.4.
$$

Under Hardy–Weinberg equilibrium the expected counts are $p^2 n = 360$, $2pq\,n = 480$ and $q^2 n = 160$:

$$
\chi^2 = \frac{(380-360)^2}{360} + \frac{(440-480)^2}{480} + \frac{(180-160)^2}{160} = 1.11 + 3.33 + 2.50 = 6.94,
$$

with 1 degree of freedom, so $p \approx 0.008$. A deficit of heterozygotes like this passes a GWAS QC threshold of $10^{-6}$, but on an array it can point to a probe that fails to detect one allele, and in a cohort it can reflect population structure (two subpopulations with different frequencies, the Wahlund effect). In large samples use the exact test.

## 1.6 Worked example: linkage disequilibrium

Two biallelic sites with $p_A = 0.6$, $p_B = 0.5$ and observed haplotype frequency $p_{AB} = 0.4$.

$$
D = p_{AB} - p_A p_B = 0.4 - 0.3 = 0.1
$$

$$
r^2 = \frac{D^2}{p_A(1-p_A)\,p_B(1-p_B)} = \frac{0.01}{0.06} = 0.167
$$

For $D > 0$, $D_{\max} = \min\{p_A(1-p_B),\,(1-p_A)p_B\} = \min\{0.30, 0.20\} = 0.20$, so $D' = 0.5$.

$r^2$ is what matters for tagging and imputation. A test at a tag SNP with $r^2 = 0.167$ to the causal variant has the non-centrality of the causal test multiplied by $r^2$, so it needs about six times the sample size for the same power.

LD exists because haplotypes are inherited in blocks that recombination breaks down over generations. The expected $r^2$ between two loci depends on the product of effective population size $N_e$ and recombination rate $c$ ([Hill and Weir 1988](https://doi.org/10.1016/0040-5809%2888%2990004-4)): small or bottlenecked populations keep LD over longer distances (Fig. 1.2). This is why the same GWAS needs more SNPs in African-ancestry samples, and why an LD reference from one population fits another poorly.

{{< figure src="images/guide/g1_ld_decay.png" caption="**Fig. 1.2 | Linkage disequilibrium decays with distance, more slowly in smaller populations.** Expected *r*² between two SNPs as a function of physical distance under the Hill–Weir formula, with *C* = 4*N*<sub>e</sub>*c*, a recombination rate of 1 cM per Mb and a sample size of 500, for *N*<sub>e</sub> = 3,000 (orange) and 20,000 (blue). Curves are model expectations, not data." >}}

## 1.7 Worked example: F<sub>ST</sub>

F<sub>ST</sub> measures how much of the genetic variation lies between populations. Hudson's estimator, recommended by [Bhatia et al. 2013](https://doi.org/10.1101/gr.154831.113), for allele frequencies $p_1 = 0.2$ and $p_2 = 0.6$:

$$
H_W = \tfrac{1}{2}\big[2(0.2)(0.8) + 2(0.6)(0.4)\big] = 0.40, \qquad
H_B = 0.2 \times 0.4 + 0.6 \times 0.8 = 0.56
$$

$$
F_{ST} = 1 - \frac{H_W}{H_B} = 1 - \frac{0.40}{0.56} = 0.286
$$

Across many SNPs, sum the numerators and denominators separately (a ratio of averages), not the per-SNP ratios. For orientation, F<sub>ST</sub> between continental groups is around 0.1, and between neighbouring East and Southeast Asian populations it is often below 0.01, small but enough to bias imputation of rare variants.

## 1.8 Worked example: one GWAS test

For a quantitative trait, regress the phenotype on genotype dosage (0, 1, 2) plus covariates (age, sex, principal components):

$$
y_i = \beta_0 + \beta\, x_i + \gamma^\top c_i + \varepsilon_i .
$$

Suppose $\hat\beta = 0.05$ and $\mathrm{SE} = 0.008$:

$$
z = \frac{0.05}{0.008} = 6.25, \qquad p = 2\,\Phi(-6.25) \approx 4 \times 10^{-10}.
$$

The conventional genome-wide threshold, $5 \times 10^{-8}$, is a Bonferroni correction of 0.05 for about one million independent common-variant tests in European-ancestry LD. African-ancestry samples, with shorter LD, contain more independent tests, and a stricter threshold is defensible. For a binary trait the model is logistic, and $\hat\beta$ is a log odds ratio.

## 1.9 Public datasets for human variation

Every dataset below is open and can be downloaded without an access agreement. The 1000 Genomes call sets are the usual teaching and reference data for population structure, imputation panels and allele frequencies; the Genome in a Bottle (GIAB) files are the usual truth for judging a variant caller.

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| 1000 Genomes, NYGC 30× phased panel, GRCh38 ([Byrska-Bishop et al. 2022](https://doi.org/10.1016/j.cell.2022.08.004)) | ENA PRJEB31736 (2,504 samples), PRJEB55077 (3,202 samples with 602 trios) | Illumina 30× whole genomes of 26 populations; SNVs, indels and SVs, jointly called and statistically phased | chr22 VCF 425 MiB (3,202 samples, 1,066,557 records) | PCA, QC, GWAS on simulated traits, imputation reference, ancestry-specific allele frequencies |
| 1000 Genomes Phase 3, GRCh37 ([Auton et al. 2015](https://doi.org/10.1038/nature15393)) | ENA PRJEB6930 | Low-coverage genomes plus exomes of 2,504 samples; the legacy panel behind many published imputation servers and GWAS | chr22 VCF 196 MiB | Lift-over checks, reproducing older analyses, GRCh37 pipelines |
| GIAB HG002 small-variant benchmark v4.2.1, GRCh38 ([Zook et al. 2019](https://doi.org/10.1038/s41587-019-0074-6)) | Coriell NA24385; BioSample SAMN03283347; BioProject PRJNA200694 | Truth VCF and confident-region BED for one well-characterised genome (HG002, Ashkenazi son) | VCF 149 MiB, BED 11 MB | Precision and recall of any caller, using hap.py or similar |
| GIAB genome stratifications v3.6, GRCh38 ([Krusche et al. 2019](https://doi.org/10.1038/s41587-019-0054-x)) | BioProject PRJNA200694 (same consortium) | BED files that split the genome into easy and difficult regions (segmental duplications, low mappability, low complexity, GC extremes) | 1.3 GB tarball; single files from 17 KB (for example the segmental-duplication set, 64 KB) | Reporting accuracy per region type instead of one global number |
| GATK resource bundle, GRCh38 | Public bucket `gcp-public-data--broad-references/hg38/v0` | Reference-associated resources: dbSNP build 138, Mills and 1000 Genomes indels, HapMap and Omni sites for VQSR | dbSNP 138 VCF about 10.2 GiB; the reference FASTA and known-indel files are far smaller | Base-quality recalibration, variant recalibration, rsID annotation |

The 1000 Genomes and GIAB files are also mirrored in the AWS Open Data registry ([1000 Genomes](https://registry.opendata.aws/1000-genomes/), [GIAB](https://registry.opendata.aws/giab/)), which is the faster route from inside AWS. Section 2.7 uses the first, second and third rows end to end.
