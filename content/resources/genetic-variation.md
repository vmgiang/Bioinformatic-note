---
title: "1. Human genetic variation"
linkTitle: "1. Genetic variation"
weight: 1
math: true
---

From a blood sample to genotypes, from genotypes to association, and from association to causal variants, heritability and polygenic scores. This is the flagship chapter of the guide. The beginner part assumes only basic statistics; the advanced part is written for someone who already runs GWAS.

{{< figure src="images/guide/g1_genotyping.jpg" caption="**Fig. 1.1 | Three ways to genotype the same DNA sample.** Genomic DNA from one blood sample (left) can be read in three ways. **a**, A SNP array reads about 700,000 preselected sites from the fluorescence of allele-specific probes. **b**, Short-read whole-genome sequencing (WGS; 30×) reads ~400-bp fragments as 150-bp paired-end reads aligned to a reference genome, and calls SNVs and small indels genome-wide. **c**, Long-read WGS (Oxford Nanopore or PacBio HiFi) reads molecules of 15–100 kb, so single reads span structural variants and carry phase and methylation." >}}

## 1. Beginner

### 1.1 What a variant is

A **variant** is a position where a genome differs from the reference sequence.

| Class | Size | Example | Typical frequency in one genome |
|---|---|---|---|
| SNV (single-nucleotide variant) | 1 bp | A → G | ~4–5 million per genome |
| Indel | 1–49 bp | `CAG` → `C` | ~0.5–0.6 million |
| Structural variant (SV) | ≥ 50 bp | deletion, insertion, inversion, duplication, translocation | ~20,000–25,000 with long reads |
| Copy-number variant (CNV) | usually kb–Mb | an SV that changes dosage | dozens of large ones |
| Tandem repeat expansion | variable | `(CAG)n` | thousands of polymorphic loci |

A **SNP** is an SNV common enough to be polymorphic in a population (by convention minor allele frequency ≥ 1%). Most variants in any one person are common; most variants in a population are rare.

### 1.2 Three ways to measure them

| Platform | What you get | Cost per sample | Typical use |
|---|---|---|---|
| SNP array | 0.5–2 million chosen sites, genotype from probe intensity | Lowest | Large cohorts; GWAS after imputation |
| Low-pass WGS (0.5–4×) | Genotype likelihoods at all sites, completed by imputation | Low | Alternative to arrays, better for rare and population-specific variants |
| Short-read WGS (30×) | All accessible SNVs and indels; SVs only partly | Medium | Clinical genomes, population cohorts |
| Long-read WGS (HiFi, ONT) | SVs, repeats, phasing and methylation in one run | Highest | SV catalogues, assemblies, difficult genes |

An array only sees what it was designed to see. It was usually designed on European data, so a population-specific variant common in Vietnam may simply be absent from the chip. Imputation (Section 2.4) fills part of that gap, but only if the reference panel contains the variant.

### 1.3 File formats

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

### 1.4 Worked example: genotype likelihoods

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

### 1.5 Worked example: allele frequency and Hardy–Weinberg

Genotype counts in 1,000 people: AA = 380, Aa = 440, aa = 180.

$$
p = \frac{2 \times 380 + 440}{2 \times 1000} = 0.6, \qquad q = 0.4.
$$

Under Hardy–Weinberg equilibrium the expected counts are $p^2 n = 360$, $2pq\,n = 480$ and $q^2 n = 160$:

$$
\chi^2 = \frac{(380-360)^2}{360} + \frac{(440-480)^2}{480} + \frac{(180-160)^2}{160} = 1.11 + 3.33 + 2.50 = 6.94,
$$

with 1 degree of freedom, so $p \approx 0.008$. A deficit of heterozygotes like this passes a GWAS QC threshold of $10^{-6}$, but on an array it can point to a probe that fails to detect one allele, and in a cohort it can reflect population structure (two subpopulations with different frequencies, the Wahlund effect). In large samples use the exact test.

### 1.6 Worked example: linkage disequilibrium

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

### 1.7 Worked example: F<sub>ST</sub>

F<sub>ST</sub> measures how much of the genetic variation lies between populations. Hudson's estimator, recommended by [Bhatia et al. 2013](https://doi.org/10.1101/gr.154831.113), for allele frequencies $p_1 = 0.2$ and $p_2 = 0.6$:

$$
H_W = \tfrac{1}{2}\big[2(0.2)(0.8) + 2(0.6)(0.4)\big] = 0.40, \qquad
H_B = 0.2 \times 0.4 + 0.6 \times 0.8 = 0.56
$$

$$
F_{ST} = 1 - \frac{H_W}{H_B} = 1 - \frac{0.40}{0.56} = 0.286
$$

Across many SNPs, sum the numerators and denominators separately (a ratio of averages), not the per-SNP ratios. For orientation, F<sub>ST</sub> between continental groups is around 0.1, and between neighbouring East and Southeast Asian populations it is often below 0.01, small but enough to bias imputation of rare variants.

### 1.8 Worked example: one GWAS test

For a quantitative trait, regress the phenotype on genotype dosage (0, 1, 2) plus covariates (age, sex, principal components):

$$
y_i = \beta_0 + \beta\, x_i + \gamma^\top c_i + \varepsilon_i .
$$

Suppose $\hat\beta = 0.05$ and $\mathrm{SE} = 0.008$:

$$
z = \frac{0.05}{0.008} = 6.25, \qquad p = 2\,\Phi(-6.25) \approx 4 \times 10^{-10}.
$$

The conventional genome-wide threshold, $5 \times 10^{-8}$, is a Bonferroni correction of 0.05 for about one million independent common-variant tests in European-ancestry LD. African-ancestry samples, with shorter LD, contain more independent tests, and a stricter threshold is defensible. For a binary trait the model is logistic, and $\hat\beta$ is a log odds ratio.

### 1.9 Public datasets for human variation

Every dataset below is open and can be downloaded without an access agreement. The 1000 Genomes call sets are the usual teaching and reference data for population structure, imputation panels and allele frequencies; the Genome in a Bottle (GIAB) files are the usual truth for judging a variant caller.

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| 1000 Genomes, NYGC 30× phased panel, GRCh38 ([Byrska-Bishop et al. 2022](https://doi.org/10.1016/j.cell.2022.08.004)) | ENA PRJEB31736 (2,504 samples), PRJEB55077 (3,202 samples with 602 trios) | Illumina 30× whole genomes of 26 populations; SNVs, indels and SVs, jointly called and statistically phased | chr22 VCF 425 MiB (3,202 samples, 1,066,557 records) | PCA, QC, GWAS on simulated traits, imputation reference, ancestry-specific allele frequencies |
| 1000 Genomes Phase 3, GRCh37 ([Auton et al. 2015](https://doi.org/10.1038/nature15393)) | ENA PRJEB6930 | Low-coverage genomes plus exomes of 2,504 samples; the legacy panel behind many published imputation servers and GWAS | chr22 VCF 196 MiB | Lift-over checks, reproducing older analyses, GRCh37 pipelines |
| GIAB HG002 small-variant benchmark v4.2.1, GRCh38 ([Zook et al. 2019](https://doi.org/10.1038/s41587-019-0074-6)) | Coriell NA24385; BioSample SAMN03283347; BioProject PRJNA200694 | Truth VCF and confident-region BED for one well-characterised genome (HG002, Ashkenazi son) | VCF 149 MiB, BED 11 MB | Precision and recall of any caller, using hap.py or similar |
| GIAB genome stratifications v3.6, GRCh38 ([Krusche et al. 2019](https://doi.org/10.1038/s41587-019-0054-x)) | BioProject PRJNA200694 (same consortium) | BED files that split the genome into easy and difficult regions (segmental duplications, low mappability, low complexity, GC extremes) | 1.3 GB tarball; single files from 17 KB (for example the segmental-duplication set, 64 KB) | Reporting accuracy per region type instead of one global number |
| GATK resource bundle, GRCh38 | Public bucket `gcp-public-data--broad-references/hg38/v0` | Reference-associated resources: dbSNP build 138, Mills and 1000 Genomes indels, HapMap and Omni sites for VQSR | dbSNP 138 VCF about 10.2 GiB; the reference FASTA and known-indel files are far smaller | Base-quality recalibration, variant recalibration, rsID annotation |

The 1000 Genomes and GIAB files are also mirrored in the AWS Open Data registry ([1000 Genomes](https://registry.opendata.aws/1000-genomes/), [GIAB](https://registry.opendata.aws/giab/)), which is the faster route from inside AWS. Section 2.7 uses the first, second and third rows end to end.

## 2. Intermediate: the standard workflow

{{< figure src="images/guide/g1_workflow.png" caption="**Fig. 1.3 | From samples to summary statistics.** The array route (top) and the sequencing route (middle) converge on association testing, whose summary statistics feed fine-mapping, heritability and genetic correlation, colocalisation and polygenic scores (bottom). Quality control is applied at every step: call rate, Hardy–Weinberg equilibrium, heterozygosity, relatedness, ancestry PCA, imputation *R*², genomic inflation (λ) and the LDSC intercept. Schematic." >}}

### 2.1 From reads to a joint call set

| Step | Tools | Why |
|---|---|---|
| Align | BWA-MEM2 (short reads), minimap2 or pbmm2 (long reads) | Place reads on the reference |
| Mark duplicates, recalibrate | GATK MarkDuplicates, BQSR | Remove PCR copies; correct systematic quality errors |
| Per-sample calling | GATK4 HaplotypeCaller in gVCF mode ([DePristo et al. 2011](https://doi.org/10.1038/ng.806)); DeepVariant ([Poplin et al. 2018](https://doi.org/10.1038/nbt.4235)) | HaplotypeCaller reassembles active regions; DeepVariant classifies pileup images with a CNN |
| Joint genotyping | GATK GenotypeGVCFs, GLnexus | Consistent genotypes and missing-data handling across samples |
| Filter | VQSR or hard filters | Remove artefacts; DeepVariant needs fewer filters |
| Benchmark | GIAB truth sets with hap.py | Precision and recall per region type |

Benchmark on Genome in a Bottle samples, including the medically relevant gene set of [Wagner et al. 2022](https://doi.org/10.1038/s41587-021-01158-1) and the T2T-based HG002 truth. Report precision and recall separately for easy regions and for segmental duplications, where most errors hide.

**Sample-level QC for WGS**

| Metric | Expected | A deviation suggests |
|---|---|---|
| Ti/Tv (transition/transversion ratio) | ~2.0–2.1 genome-wide; ~3.0 in exomes | Many false SNVs (random errors give ~0.5) |
| Het/hom-alt ratio | ~1.5–2, higher in African ancestry | Contamination (too high) or inbreeding (too low) |
| Contamination (VerifyBamID, [Jun et al. 2012](https://doi.org/10.1016/j.ajhg.2012.09.004)) | < 2–3% | Mixed samples |
| Mean coverage, % genome ≥ 20× | as designed | Under-sequencing |
| Sex from X heterozygosity and Y coverage | matches records | Sample swap |
| Concordance with array genotypes | > 99% | Sample swap |

### 2.2 Array and sample QC

The thresholds most protocols use ([Anderson et al. 2010](https://doi.org/10.1038/nprot.2010.116); [Marees et al. 2018](https://doi.org/10.1002/mpr.1608)):

| Check | Typical threshold |
|---|---|
| SNP call rate | > 98% |
| Sample call rate | > 98% |
| Hardy–Weinberg | $p > 10^{-6}$ in controls (or all samples for quantitative traits) |
| Heterozygosity | within ±3 SD of the mean |
| Sex check | reported sex matches X heterozygosity |
| Relatedness (KING kinship) | see below |
| Ancestry | PCA projected onto a reference panel |

**Relatedness.** The kinship coefficient $\phi$ is the probability that two alleles, one drawn at random from each person, are identical by descent. Expected values are 0.5 for duplicates or monozygotic twins, 0.25 for parent–offspring and full siblings, 0.125 for second-degree and 0.0625 for third-degree relatives. KING ([Manichaikul et al. 2010](https://doi.org/10.1093/bioinformatics/btq559)) estimates $\phi$ robustly to population structure, and classifies pairs at the geometric midpoints between those values: > 0.354 duplicate; 0.177–0.354 first degree; 0.088–0.177 second degree; 0.044–0.088 third degree. Parent–offspring and siblings are separated by the fraction of sites where the pair shares no allele (IBS0): near zero for parent–offspring.

### 2.3 Population structure and PCA

Allele frequencies differ between ancestries, and so do many traits for non-genetic reasons. A SNP that differs in frequency between two groups will then look associated with any trait that also differs between them. The standard correction ([Price et al. 2006](https://doi.org/10.1038/ng1847)) is to compute principal components of the standardised genotype matrix and include the top ones as covariates.

{{< figure src="images/guide/g1_pca.png" caption="**Fig. 1.4 | Admixed individuals lie between their source populations in genotype PCA.** First two principal components of 5,000 simulated SNPs in three populations of 200 individuals each, drawn from a common ancestor under the Balding–Nichols model (*F*<sub>ST</sub> = 0.02, 0.05 and 0.10 from the ancestor), and 150 individuals admixed between populations 1 and 2 in random proportions. Axis labels give the variance explained by each component. Data are simulated." >}}

Practical points:

- Compute PCs on LD-pruned, common SNPs, after removing long-range LD regions (MHC, inversions on 8p23 and 17q21), or the PCs capture those regions instead of ancestry.
- Project your samples onto a reference (1000 Genomes, HGDP) to label ancestry; do not let a few outliers define the axes.
- PCs correct broad structure; fine-scale structure and relatedness are handled by mixed models (Section 2.5).

### 2.4 Phasing and imputation

**Phasing** assigns each allele to one of the two chromosomes. **Imputation** fills in untyped sites by recognising, along each phased haplotype, which reference haplotypes it most resembles.

{{< figure src="images/guide/g1_imputation.png" caption="**Fig. 1.5 | Genotype imputation copies alleles from matching reference haplotypes.** A target haplotype typed at four of eight sites is compared with five reference haplotypes (H1–H5). It matches H2 over sites 1–5 and H4 over sites 6–8, and its untyped alleles are filled in from those segments; the switch between them corresponds to a historical recombination. Imputation software uses a hidden Markov model over all reference haplotypes and returns allele probabilities rather than a single path. Schematic." >}}

The model behind almost every tool is the Li–Stephens hidden Markov model ([Li and Stephens 2003](https://doi.org/10.1093/genetics/165.4.2213)): the hidden state is "which reference haplotype am I copying", transitions between states happen at a rate set by the recombination map, and emissions allow a small mismatch probability for mutation and error. The posterior over states gives, at each untyped site, the probability of each allele.

| Task | Current tool | Superseded |
|---|---|---|
| Phasing | SHAPEIT5 ([Hofmeister et al. 2023](https://doi.org/10.1038/s41588-023-01415-w)), Beagle 5 | SHAPEIT4, Eagle2 |
| Imputation | Beagle 5 ([Browning et al. 2018](https://doi.org/10.1016/j.ajhg.2018.07.015)), IMPUTE5 ([Rubinacci et al. 2020](https://doi.org/10.1371/journal.pgen.1009049)), Minimac4 | IMPUTE2, Minimac3 |
| Low-pass WGS | GLIMPSE2 ([Rubinacci et al. 2023](https://doi.org/10.1038/s41588-023-01438-3)) | GLIMPSE1 |
| Servers | Michigan and TOPMed ([Taliun et al. 2021](https://doi.org/10.1038/s41586-021-03205-y)) | — |

> **Worked example: dosage and $R^2$.** Imputation returns genotype probabilities. If $P(0) = 0.1$, $P(1) = 0.3$, $P(2) = 0.6$, the expected allele count is
> $$ \text{dosage} = 0 \times 0.1 + 1 \times 0.3 + 2 \times 0.6 = 1.5 . $$
> Use dosages in association tests rather than rounding to hard calls. The quality score (Minimac $R^2$, IMPUTE INFO) compares the variance of the dosages with the variance expected for perfectly known genotypes, $2p(1-p)$. If dosages at a site with $p = 0.2$ have variance $0.16$, then $R^2 \approx 0.16 / (2 \times 0.2 \times 0.8) = 0.5$: the imputed SNP carries about half the information of a typed one, equivalent to halving the sample size. Filter at 0.3 for discovery and 0.8 or higher for polygenic scores.

**Choosing a panel.** Accuracy depends on how many reference haplotypes share the target's ancestry, more than on the total size of the panel. For rare variants, ancestry match is decisive. Merging a population-specific panel with a large global one usually beats either alone (Section 3.8).

### 2.5 Association testing

{{< figure src="images/guide/g1_manhattan_qq.png" caption="**Fig. 1.6 | A simulated genome-wide association study.** 300,000 SNPs with six associated loci and mild genome-wide inflation (*z* scores scaled by √1.06). **a**, Manhattan plot; dashed line, genome-wide significance (*P* = 5 × 10⁻⁸). **b**, Quantile–quantile plot of observed against expected −log₁₀*P*, with the 95% band expected under the null (grey); λ<sub>GC</sub> = 1.06. The early departure from the diagonal reflects inflation; the tail reflects the associated loci. Data are simulated." >}}

**Mixed models.** Relatedness and fine structure are absorbed by a random effect with covariance proportional to the genetic relationship matrix (GRM):

$$
y = X\beta + g_j\,b_j + u + \varepsilon, \qquad u \sim N(0, \sigma_g^2 K), \qquad
K_{ik} = \frac{1}{M}\sum_{m=1}^{M} \frac{(x_{im} - 2p_m)(x_{km} - 2p_m)}{2p_m(1-p_m)} .
$$

The same model, fitted without the test SNP, estimates SNP heritability as $\sigma_g^2/(\sigma_g^2 + \sigma_e^2)$ ([Yang et al. 2011](https://doi.org/10.1016/j.ajhg.2010.11.011)).

| Tool | Model | When |
|---|---|---|
| REGENIE ([Mbatchou et al. 2021](https://doi.org/10.1038/s41588-021-00870-7)) | Step 1: whole-genome ridge regression gives leave-one-chromosome-out predictions; step 2: per-variant tests with Firth correction for rare binary traits | Very large cohorts, many traits, related samples |
| SAIGE ([Zhou et al. 2018](https://doi.org/10.1038/s41588-018-0184-y)) | Generalised mixed model with saddlepoint approximation | Binary traits with strong case–control imbalance |
| BOLT-LMM ([Loh et al. 2015](https://doi.org/10.1038/ng.3190)) | Bayesian mixed model with a mixture prior | Quantitative traits, large n |
| PLINK 2 | Linear or logistic regression | Unrelated samples, quick checks |

> **Worked example: genomic inflation.** Under the null, $\chi^2_1$ has median 0.4549. If the median observed $\chi^2$ is 0.52, then
> $$ \lambda_{GC} = 0.52 / 0.4549 = 1.14 . $$
> In a large sample this can be true polygenic signal, not confounding. LD score regression ([Bulik-Sullivan et al. 2015](https://doi.org/10.1038/ng.3211)) separates them: polygenic signal raises $\chi^2$ in proportion to a SNP's LD score, confounding raises it uniformly (the intercept). An intercept near 1 with $\lambda_{GC} = 1.14$ means the inflation is mostly signal.

### 2.6 Pitfalls

- Mixing builds (GRCh37 summary statistics with GRCh38 genotypes) or strand-ambiguous A/T and C/G SNPs between datasets.
- Imputing with a panel that does not match the target ancestry: rare variants impute badly and silently.
- Including related samples in a model that assumes independence.
- Reporting $\lambda_{GC}$ without the LDSC intercept.
- Calling "the lead SNP" causal. It rarely is (Section 3.2).

### 2.7 Try it on real data

This walk-through takes one chromosome of the 1000 Genomes NYGC 30× call set from a downloaded VCF to a PCA plot, a GWAS on a simulated trait, an LD query, a lift-over check, an imputation test and a look at the GIAB truth set. All numbers quoted below were produced on a machine with 2 vCPUs and 8 GB of memory (chr22, 3,202 samples); the whole sequence takes about 30 minutes plus download time, most of it in the PLINK 2 import (about 8 min) and the kinship step (about 4.5 min). Disk use is about 2.2 GB, of which 1 GB is the first `.pvar` file, because the INFO column is carried through.

**Data.** [1000 Genomes high-coverage phased panel](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/) (ENA PRJEB31736 and PRJEB55077): 3,202 samples, GRCh38, 1,066,557 records on chr22, 425 MiB. The panel is phased and has no missing genotypes, so `--geno` and `--mind` remove nothing; they are kept in the chain because real data need them.

**Tools assumed:** bcftools 1.21, PLINK v2.0.0-b.1.4, Beagle 5.5, UCSC `liftOver`, Python 3 with pandas, numpy, scipy and matplotlib.

**Step 0. Install and download (about 4 min on the test connection).**

```bash
micromamba create -n gv -c conda-forge -c bioconda bcftools=1.21 plink2 beagle ucsc-liftover
micromamba activate gv
mkdir -p gv/data gv/work && cd gv/data
B=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage
P=$B/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr22.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
curl -O $P -O $P.tbi -O $B/20130606_g1k_3202_samples_ped_population.txt
```

**Step 1. Look at the VCF with bcftools (about 2 min per pass over the file).**

```bash
cd ../work
V=../data/1kGP_high_coverage_Illumina.chr22.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
bcftools query -l $V | wc -l                       # 3202 samples
bcftools stats $V > stats.txt
grep -E "^SN|^TSTV" stats.txt | cut -f3-5          # counts and Ti/Tv
# SNVs common in East Asians (AF > 5%) and almost absent elsewhere (AF < 0.1%)
bcftools query -f '%ID\t%AF_EAS\t%AF_EUR\t%AF_AFR\n' \
  -i 'AF_EAS>0.05 && AF_EUR<0.001 && AF_AFR<0.001 && TYPE="snp"' $V | wc -l
```

Sanity check: 925,730 SNVs, 139,365 indels and 1,462 "other" records (the structural variants); Ti/Tv 2.24; 2,205 East-Asian-enriched SNVs. A warning that `AC` should be declared as `Number=A` comes from the panel header and is harmless. The chr22 Ti/Tv of 2.24 is a little above the genome-wide 2.0 to 2.1 of Section 2.1; a value near 0.5 would signal random errors.

**Step 2. Convert to PLINK 2 format.** Keep biallelic SNVs and give every variant a `chr:pos:ref:alt` ID. Add `--threads 2 --memory 5000` to match the test machine.

```bash
awk 'BEGIN{OFS="\t"; print "#FID","IID","PAT","MAT","SEX","POP","SUPERPOP"}
     NR>1{print $1,$2,$3,$4,$5,$6,$7}' \
     ../data/20130606_g1k_3202_samples_ped_population.txt > samples.psam
plink2 --vcf $V --psam samples.psam --max-alleles 2 --snps-only just-acgt \
  --set-all-var-ids '@:#:$r:$a' --new-id-max-allele-len 20 truncate \
  --make-pgen --out chr22_snv
```

Sanity check: `925730 variants remaining` and 3,202 samples (1,603 female, 1,599 male).

**Step 3. The QC chain.** Section 2.2 gives the thresholds. KING cutoff 0.0884 removes one of each pair at third degree or closer (Section 2.2).

```bash
plink2 --pfile chr22_snv --maf 0.01 --geno 0.02 --mind 0.02 --hwe 1e-6 midp \
  --make-pgen --out qc1                          # about 35 s
plink2 --pfile qc1 --king-cutoff 0.0884 --make-pgen --out qc2   # about 4.5 min
```

Sanity check: `--hwe` removes 46,668 variants (the five continental groups are pooled, so a Wahlund-type heterozygote deficit fails many sites), 735,002 variants fall below MAF 0.01, leaving 144,060; `--king-cutoff` keeps 2,477 of 3,202 samples (the rest are trio members and other relatives). The list of kept samples is in `qc2.king.cutoff.in.id`.

**Step 4. LD pruning, PCA and plot.**

```bash
plink2 --pfile qc2 --indep-pairwise 200 50 0.1 --out prune     # 15,293 variants kept
plink2 --pfile qc2 --extract prune.prune.in --pca 10 --out pca # about 1 min
```

```python
import pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

pcs = pd.read_csv("pca.eigenvec", sep="\t")
ped = pd.read_csv("samples.psam", sep="\t")
df = pcs.merge(ped[["IID", "SUPERPOP"]], on="IID")
ev = pd.read_csv("pca.eigenval", header=None)[0]
fig, ax = plt.subplots(figsize=(5, 4))
for pop, g in df.groupby("SUPERPOP"):
    ax.scatter(g.PC1, g.PC2, s=4, label=pop)
ax.set_xlabel(f"PC1 ({ev[0]/ev.sum()*100:.0f}% of top 10)")
ax.set_ylabel(f"PC2 ({ev[1]/ev.sum()*100:.0f}% of top 10)")
ax.legend(markerscale=3)
fig.savefig("pca.png", dpi=150, bbox_inches="tight")
```

Sanity check: the first three eigenvalues are 98.7, 45.9 and 20.3. The plot shows five clouds with the 665 African-ancestry samples separated from the rest on PC1 and East Asian (485) from European (500) samples on PC2; admixed American samples (327) spread between clouds. Component signs are arbitrary, so the picture may be mirrored.

**Step 5. GWAS on a simulated trait.** Three causal SNPs plus a confounder: the trait also shifts by 0.25 SD per SD of PC1, so ancestry alone creates false associations on the same chromosome. Effects are on the counted allele of the `.raw` file (the allele named in each column suffix), which is not always PLINK's `A1` (the ALT allele), so signs can be reversed in the GWAS output.

```bash
printf "22:16229252:T:C\n22:20201867:C:T\n22:43452418:T:C\n" > causal.txt
plink2 --pfile qc2 --extract causal.txt --export A --out causal
```

```python
import numpy as np, pandas as pd
rng = np.random.default_rng(2026)
raw = pd.read_csv("causal.raw", sep="\t")             # columns in position order
pcs = pd.read_csv("pca.eigenvec", sep="\t")
df = raw.merge(pcs[["IID", "PC1"]], on="IID")
g = df.filter(regex=":").values
pc1 = (df.PC1 - df.PC1.mean()) / df.PC1.std()
beta = np.array([0.25, 0.20, 0.20])                   # per-allele effects in trait SD
y = g @ beta + 0.25 * pc1 + rng.normal(size=len(df))  # 0.25 SD per SD of PC1: confounding
pd.DataFrame({"#FID": df.FID, "IID": df.IID, "y": (y - y.mean()) / y.std()}) \
  .to_csv("pheno.txt", sep="\t", index=False)
```

```bash
plink2 --pfile qc2 --pheno pheno.txt --glm allow-no-covars --out gwas_nocov
plink2 --pfile qc2 --pheno pheno.txt --covar pca.eigenvec --covar-col-nums 3-7 \
  --glm hide-covar --out gwas_pc
```

```python
import pandas as pd, numpy as np
from scipy import stats
for name in ["gwas_nocov", "gwas_pc"]:
    d = pd.read_csv(f"{name}.y.glm.linear", sep="\t").dropna(subset=["P"])
    lam = np.median(stats.chi2.isf(d.P, 1)) / stats.chi2.ppf(0.5, 1)
    print(name, len(d), f"lambda_GC={lam:.3f}", "hits:", (d.P < 5e-8).sum())
```

Sanity check: without covariates $\lambda_{GC} = 10.4$ with 3,799 variants past $5 \times 10^{-8}$; with the first five PCs $\lambda_{GC} = 1.006$ and 273 variants, all in three loci (Step 6 and Section 3.1). At 22:20201867 (simulated effect 0.20 on the REF allele) the covariate-adjusted estimate is $\hat\beta = -0.254$ ($P = 3 \times 10^{-17}$) for the ALT allele, within two standard errors of the simulated size. This is the failure that Section 2.3 describes, reproduced in about 5 s per model.

**Step 6. Linkage disequilibrium around the lead SNP.** `--r2-unphased` with a window reports every variant above an $r^2$ cutoff.

```bash
awk -F'\t' 'NR>1 && $7=="EUR"{print $1,$2}' qc2.psam > eur.keep
plink2 --pfile qc2 --keep eur.keep --ld-snp 22:20201867:C:T --ld-window-kb 500 \
  --ld-window-r2 0.8 --r2-unphased --out ld_eur
cut -f3,6,7 ld_eur.vcor | head -4
```

Sanity check: 11 variants within 500 kb have $r^2 \ge 0.8$ with the lead SNP in the 500 European-ancestry samples, the first two at $r^2 = 0.99$. Variants in near-perfect LD cannot be separated by association statistics alone, which is why Section 3.2 returns a credible set.

**Step 7. Lift a position from GRCh38 to GRCh37.** BED coordinates are 0-based half-open.

```bash
curl -O https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz
printf "chr22\t20201866\t20201867\tlead\n" > lead38.bed
liftOver lead38.bed hg38ToHg19.over.chain.gz lead19.bed unmapped.bed
cat lead19.bed        # chr22  20189389  20189390  lead
```

Cross-check against an independent GRCh37 call set (the Phase 3 file, queried by range over HTTPS; needs network access to the index):

```bash
bcftools view -H -r 22:20189390 \
  https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr22.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz \
  | cut -f1-5,8 | cut -c1-90
```

Sanity check: the GRCh37 record at 22:20189390 is C to T with AF = 0.326, against 0.327 for the GRCh38 variant. Same alleles and frequency confirm that the lift-over landed on the same base.

**Step 8. Impute a masked array (Section 2.4).** Hold out 100 East Asian samples, keep about 450 common SNVs per 2 Mb as a stand-in for array markers, impute the rest from the other 2,377 samples with Beagle, and compare with the known genotypes. Region chr22:20,000,000–22,000,000, about 5 min including region extraction.

```bash
awk -F'\t' 'NR>1 && $7=="EAS"{print $2}' qc2.psam | head -100 > targets.txt
awk -F'\t' 'NR>1{print $2}' qc2.psam | grep -vxFf targets.txt > ref.txt
R=chr22:20000000-22000000
bcftools view -r $R -S ref.txt -m2 -M2 -v snps -i 'MAC>=1' $V -Oz -o ref.vcf.gz
bcftools view -r $R -S targets.txt -m2 -M2 -v snps $V -Oz -o truth.vcf.gz
bcftools index -t ref.vcf.gz; bcftools index -t truth.vcf.gz
bcftools query -f '%CHROM\t%POS\t%INFO/AF\n' truth.vcf.gz | awk '$3>0.05 && $3<0.95' \
  | awk 'NR%10==0{print $1"\t"$2}' > array_sites.tsv        # about 450 "array" SNPs
bcftools view -T array_sites.tsv -m2 -M2 -v snps truth.vcf.gz -Oz -o array.vcf.gz
bcftools index -t array.vcf.gz
beagle gt=array.vcf.gz ref=ref.vcf.gz out=imputed nthreads=2 seed=1    # about 2 min
```

```bash
bcftools query -f '%POS\t%REF\t%ALT[\t%GT]\n' truth.vcf.gz > truth.tsv
bcftools query -f '%POS\t%REF\t%ALT[\t%DS]\n' imputed.vcf.gz > imp.tsv
```

```python
import numpy as np, pandas as pd
t = pd.read_csv("truth.tsv", sep="\t", header=None)
i = pd.read_csv("imp.tsv", sep="\t", header=None)
typed = set(pd.read_csv("array_sites.tsv", sep="\t", header=None)[1])
key = lambda d: d[0].astype(str) + d[1] + d[2]
t.index, i.index = key(t), key(i)
T = t.iloc[:, 3:].apply(lambda c: c.str.count("1")).astype(float)   # phased GT -> ALT count
D = i.iloc[:, 3:].astype(float)                                     # Beagle DS dosage
keep = [k for k in T.index.intersection(D.index) if t.loc[k, 0] not in typed]
T, D = T.loc[keep].values, D.loc[keep].values
maf = np.minimum(T.mean(1) / 2, 1 - T.mean(1) / 2)
for lo, hi in [(0.001, 0.01), (0.01, 0.05), (0.05, 0.5)]:
    m = (maf >= lo) & (maf < hi)
    print(f"MAF {lo}-{hi}: {m.sum()} variants, r2 = {np.corrcoef(T[m].ravel(), D[m].ravel())[0,1]**2:.3f}")
```

Sanity check: Beagle reports 45,430 reference markers and 459 study markers, and the squared correlation between imputed dosage and true genotype falls with allele frequency: 0.909 for MAF 0.05–0.5 (3,673 untyped variants), 0.770 for 0.01–0.05 (2,249) and 0.625 for the 0.001–0.01 bin (2,729; MAF measured in the 100 targets, so these are singletons to a handful of copies). Two caveats make this optimistic: the panel was phased with the target samples included, and the array is simulated. The point is the trend, which is Section 2.4's statement about rare variants.

**Step 9. Benchmark truth and difficult regions (GIAB).** Download about 170 MB.

```bash
G=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release
H=$G/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38
curl -O $H/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -O $H/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi
curl -O $H/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed
curl -O $G/genome-stratifications/v3.6/GRCh38@all/SegmentalDuplications/GRCh38_segdups.bed.gz
bcftools view -r chr22 HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -Oz -o hg002_chr22.vcf.gz
bcftools index -t hg002_chr22.vcf.gz
bcftools stats hg002_chr22.vcf.gz | grep -E "^SN|^TSTV" | cut -f3-5
bcftools view -H -T GRCh38_segdups.bed.gz hg002_chr22.vcf.gz | wc -l     # inside segdups
bcftools view -H -T ^GRCh38_segdups.bed.gz hg002_chr22.vcf.gz | wc -l    # outside
```

Sanity check: 50,284 benchmark records on chr22 (42,835 SNVs, 7,474 indels; Ti/Tv 2.41), of which 4,421 (8.8%) lie inside segmental duplications and 45,863 outside. The confident-region BED covers 30.7 Mb of chr22. Scoring a caller separately inside and outside such regions, for example with hap.py and the stratification BED files, replaces one global recall figure with a figure per region type.

## 3. Advanced

### 3.1 From loci to independent signals

A locus can hold more than one association. **Clumping** (PLINK `--clump`, for example $r^2 < 0.1$ within 250 kb) keeps the most significant SNP and removes those in LD with it; it is a heuristic. **Conditional analysis** asks whether a second SNP is still associated after adjusting for the first; GCTA-COJO ([Yang et al. 2012](https://doi.org/10.1038/ng.2213)) does this from summary statistics and an LD reference. Both depend on the LD reference matching the GWAS sample.

```bash
# clump the covariate-adjusted GWAS of Section 2.7 (LD taken from the same samples)
plink2 --pfile qc2 --clump gwas_pc.y.glm.linear \
  --clump-p1 5e-8 --clump-r2 0.1 --clump-kb 250 --out clump
cut -f1-5 clump.clumps
```

On the 2,477 unrelated samples of Section 2.7, `--clump` forms 3 clumps from 273 genome-wide-significant candidates; the index variants are 22:20201855 ($P = 3 \times 10^{-17}$), 22:16218885 ($P = 1.6 \times 10^{-16}$) and 22:43452418 ($P = 7.6 \times 10^{-10}$), one per simulated causal locus.

### 3.2 Fine-mapping

GWAS finds loci; fine-mapping asks which variant in a locus is causal. Under a single-causal-variant model, the posterior inclusion probability (PIP) of variant $i$ is its Bayes factor divided by the sum over the locus. Wakefield's approximate Bayes factor ([Wakefield 2009](https://doi.org/10.1002/gepi.20359)) needs only $z$ and its variance $V = \mathrm{SE}^2$, with a prior effect variance $W$:

$$
\mathrm{ABF}_i = \sqrt{\frac{V_i}{V_i + W}}\;\exp\!\left(\frac{z_i^2\,W}{2(V_i + W)}\right), \qquad
\mathrm{PIP}_i = \frac{\mathrm{ABF}_i}{\sum_j \mathrm{ABF}_j}.
$$

> **Worked example.** A SNP with $z = 6$, $\mathrm{SE} = 0.02$ ($V = 0.0004$) and prior $W = 0.2^2 = 0.04$: $\sqrt{0.0004/0.0404} = 0.0995$; the exponent is $36 \times 0.04 / 0.0808 = 17.8$; so $\mathrm{ABF} = 0.0995 \times e^{17.8} \approx 5.5 \times 10^6$.
>
> Now three variants with Bayes factors 1000, 300 and 2. The sum is 1302, so the PIPs are 0.768, 0.230 and 0.002. Sorting by PIP and adding until the total reaches 0.95 gives the **95% credible set** {variant 1, variant 2}.

{{< figure src="images/guide/g1_finemap.png" caption="**Fig. 1.7 | The lead SNP need not be the causal SNP.** Fine-mapping of one simulated locus (3,000 individuals; 120 SNPs in strong linkage disequilibrium; one causal SNP at index 60). **a**, Association −log₁₀*P* for each SNP, coloured by *r*² with the lead SNP (diamond, index 61); dashed line, *P* = 5 × 10⁻⁸. **b**, Posterior inclusion probabilities (PIP) assuming one causal variant. The 95% credible set (orange) contains three SNPs, including the causal SNP (dotted line), whose PIP is smaller than that of the lead SNP. Data are simulated." >}}

Figure 1.7 shows the lesson in one picture: the most significant SNP is a neighbour of the causal variant, carried up by LD and noise. Fine-mapping does not pick the causal SNP; it gives a set that contains it with stated probability.

The formula needs a few lines of Python. This applies it to the ±250 kb window around the chr22 signal simulated in Section 2.7, with a prior effect SD of 0.15 trait SD ($W = 0.15^2$):

```python
import numpy as np, pandas as pd
d = pd.read_csv("gwas_pc.y.glm.linear", sep="\t").dropna(subset=["P"])
loc = d[d.POS.between(20201867 - 250_000, 20201867 + 250_000)].copy()
V = loc.SE**2; z = loc.BETA / loc.SE; W = 0.15**2
loc["log_bf"] = 0.5 * np.log(V / (V + W)) + 0.5 * z**2 * W / (V + W)
bf = np.exp(loc.log_bf - loc.log_bf.max())            # subtract the maximum for stability
loc["PIP"] = bf / bf.sum()
loc = loc.sort_values("PIP", ascending=False)
n95 = int((loc.PIP.cumsum() < 0.95).sum()) + 1         # size of the 95% credible set
print(loc[["POS", "ID", "P", "PIP"]].head(5).to_string(index=False), n95, len(loc))
```

Result on that window (2,028 variants): the top PIP is only 0.11, shared exactly by three variants (22:20201855, 22:20201859 and 22:20201867) that have identical statistics because they are in near-perfect LD, and the 95% credible set holds 14 variants. A $P = 3 \times 10^{-17}$ signal still cannot name one variant, which is the point of Figure 1.7.


Methods:

- **SuSiE** ([Wang et al. 2020](https://doi.org/10.1111/rssb.12388)) models several causal variants as a sum of single effects, each with its own credible set; **SuSiE-RSS** ([Zou et al. 2022](https://doi.org/10.1371/journal.pgen.1010299)) works from summary statistics and an LD matrix.
- **FINEMAP** ([Benner et al. 2016](https://doi.org/10.1093/bioinformatics/btw018)) searches over causal configurations stochastically.
- **PolyFun** ([Weissbrod et al. 2020](https://doi.org/10.1038/s41588-020-00735-5)) sets each SNP's prior from functional annotations estimated genome-wide.

The usual failure is an LD matrix that does not match the GWAS sample: another ancestry, another imputation, or a meta-analysis with sample sizes differing by SNP. It produces confident, wrong credible sets. Use in-sample LD where possible, and run the SuSiE-RSS diagnostic that compares observed z-scores with those predicted from their neighbours.

### 3.3 Heritability and enrichment

LD score regression models the expected $\chi^2$ of SNP $j$ as

$$
E[\chi^2_j] = \frac{N h^2}{M}\,\ell_j + N a + 1,
$$

where $\ell_j$ is its LD score (sum of $r^2$ with all SNPs), $h^2$ the SNP heritability, $M$ the number of SNPs and $a$ the confounding term. Regressing $\chi^2$ on $\ell$ gives $h^2$ from the slope and confounding from the intercept. The bivariate version gives genetic correlation between two traits. **Stratified LDSC** ([Finucane et al. 2015](https://doi.org/10.1038/ng.3404)) splits $\ell_j$ by functional annotation and tests whether heritability is enriched, for example in the open chromatin of one cell type (see [chromatin accessibility](../chromatin-accessibility/)).

### 3.4 Colocalisation and causal inference

**Colocalisation** asks whether a GWAS signal and a QTL (expression, splicing, methylation, accessibility) share one causal variant; coloc reports the posterior for that hypothesis (PP.H4), and > 0.8 is a common threshold. Details are in the [bulk RNA-seq bridge](../bulk-rnaseq/#5-bridge-to-statistical-genetics). **Mendelian randomisation** uses variants associated with an exposure as instruments to estimate its causal effect on an outcome; it rests on assumptions (no pleiotropic path from the instrument to the outcome) that need sensitivity analyses.

### 3.5 Rare variants

Single-variant tests have no power for variants seen in a handful of people. Gene-based tests aggregate them:

- **Burden test**: add up qualifying rare alleles per person (for example predicted loss-of-function with MAF < 0.1%) and test the sum. Powerful when all variants push the trait the same way.
- **SKAT** ([Wu et al. 2011](https://doi.org/10.1016/j.ajhg.2011.05.029)): a variance-component test that allows effects in both directions.
- **ACAT** ([Liu et al. 2019](https://doi.org/10.1016/j.ajhg.2019.01.002)): combines p-values from several tests or masks with a Cauchy transformation, robust to correlation between them.

> **Worked example: burden.** A gene has three rare loss-of-function variants. Person 1 carries one of them (burden 1), person 2 none (0), person 3 two (2). The burden test regresses the trait on these scores (1, 0, 2, …) exactly as a single-variant test regresses on dosage. REGENIE and SAIGE-GENE run burden, SKAT and ACAT across masks of variant classes and frequency cut-offs.

### 3.6 Polygenic scores

A polygenic score is a weighted sum of dosages:

$$
\mathrm{PGS} = \sum_{i=1}^{M} \hat w_i \, x_i .
$$

> **Worked example.** Three SNPs with weights 0.10, −0.05 and 0.20 and an individual's dosages 2, 1 and 0.5: PGS $= 0.2 - 0.05 + 0.1 = 0.25$. On its own the number means nothing; it is compared with the distribution in an ancestry-matched reference sample and reported as a z-score or percentile.

{{< figure src="images/guide/g1_pgs.png" caption="**Fig. 1.8 | A polygenic score stratifies a population but predicts poorly for individuals.** Simulated score explaining 8% of liability for a disease with 10% prevalence (*n* = 100,000). **a**, Score distributions in cases and controls overlap heavily (AUC = 0.66). **b**, Prevalence by score decile, rising from 3.2% in the lowest to 20.9% in the highest; dashed line, population prevalence. Data are simulated." >}}

The weights are not the raw GWAS betas: methods shrink them using LD.

| Method | Idea |
|---|---|
| Clumping and thresholding | Keep independent lead SNPs below a p-value cut-off |
| LDpred2 ([Privé et al. 2020](https://doi.org/10.1093/bioinformatics/btaa1029)) | Bayesian shrinkage with a point-normal prior |
| PRS-CS ([Ge et al. 2019](https://doi.org/10.1038/s41467-019-09718-5)) | Continuous shrinkage prior, no tuning set needed |
| SBayesRC ([Zheng et al. 2024](https://doi.org/10.1038/s41588-024-01704-y)) | Mixture prior with functional annotations |
| PRS-CSx ([Ruan et al. 2022](https://doi.org/10.1038/s41588-022-01054-7)) | Couples GWAS from several ancestries |

> **Code: clumping and thresholding on held-out samples.** The chr22 data of Section 2.7 are split 1,700 / 777; the GWAS and clumping use training samples only, and the score is evaluated in the test samples.

```bash
awk 'NR>1{print $1,$2}' qc2.psam | shuf --random-source=<(yes) > all.ids
head -n 1700 all.ids > train.keep; tail -n +1701 all.ids > test.keep
plink2 --pfile qc2 --keep train.keep --pheno pheno.txt --covar pca.eigenvec \
  --covar-col-nums 3-7 --glm hide-covar --out gwas_train
plink2 --pfile qc2 --keep train.keep --clump gwas_train.y.glm.linear \
  --clump-p1 1e-4 --clump-r2 0.1 --clump-kb 250 --out clump_train
awk 'NR>1{print $3}' clump_train.clumps > lead.ids
awk 'NR==FNR{l[$1]=1; next} ($3 in l) && $10=="ADD"{print $3,$7,$12}' \
  lead.ids gwas_train.y.glm.linear > weights.txt          # ID, effect allele, BETA
plink2 --pfile qc2 --keep test.keep --score weights.txt 1 2 3 --out prs_test
```

```python
import pandas as pd, numpy as np
d = (pd.read_csv("prs_test.sscore", sep="\t")
       .merge(pd.read_csv("pheno.txt", sep="\t"), on="IID")
       .merge(pd.read_csv("pca.eigenvec", sep="\t"), on="IID"))
cov = ["PC1", "PC2", "PC3", "PC4", "PC5"]
def r2(X, y):
    X = np.column_stack([np.ones(len(X)), X]); b = np.linalg.lstsq(X, y, rcond=None)[0]
    return 1 - (y - X @ b).var() / y.var()
base = r2(d[cov].values, d.y.values)
full = r2(np.column_stack([d[cov].values, d.SCORE1_AVG.values]), d.y.values)
print(f"covariates R2={base:.3f}, with PGS R2={full:.3f}, incremental={full-base:.3f}")
```

With 10 clumped variants, the covariates alone give $R^2 = 0.066$, adding the score gives 0.103, and the incremental $R^2$ is 0.036 in the 777 test samples. Incremental $R^2$ over the covariates, in samples that played no part in training, is the quantity defined under "Evaluating a score" below.

**Evaluating a score.** Report incremental $R^2$ (or liability-scale $R^2$ for disease) over a covariate-only model, AUC, the odds ratio per standard deviation, and **calibration**: whether predicted absolute risk matches observed risk in each stratum. Evaluate in samples that played no part in training or tuning.

**Portability.** Accuracy falls with genetic distance from the training GWAS ([Martin et al. 2019](https://doi.org/10.1038/s41588-019-0379-x)), because LD, allele frequencies and sometimes effect sizes differ. The PGS-hub benchmark ([Chen et al. 2026](https://doi.org/10.1038/s41467-026-68599-7)) compared single- and multi-ancestry methods and found that no method wins everywhere, and that combining ancestry-specific scores is a strong, simple option. Publish scores to the PGS Catalog ([Lambert et al. 2021](https://doi.org/10.1038/s41588-021-00783-5)) with the ancestry of the evaluation sample.

### 3.7 Structural variants

{{< figure src="images/guide/g1_sv_types.png" caption="**Fig. 1.9 | Classes of structural variant and the evidence for each.** Deletion, tandem duplication, inversion, insertion and translocation, each drawn as reference and sample haplotypes, with the signature it leaves in short-read data (discordant read pairs, split reads, read depth, soft-clipping) and the way a single long read reveals it. Schematic." >}}

Short-read SV callers each use part of the evidence in Fig. 1.9 (discordant pairs, split reads, depth), so each sees a different subset. A common design runs several callers (Manta, DELLY, GRIDSS, CNVnator) and merges calls supported by at least two with SURVIVOR. Recall stays low for insertions longer than the read and for SVs in repeats.

Long reads change this:

- **Sniffles2** ([Smolka et al. 2024](https://doi.org/10.1038/s41587-023-02024-y)) calls SVs per sample and merges across a population, including mosaic SVs.
- **1,019 long-read genomes** from 26 populations ([Schloissnig et al. 2025](https://doi.org/10.1038/s41586-025-09290-7)) and the HGSVC3 near-complete assemblies ([Logsdon et al. 2025](https://doi.org/10.1038/s41586-025-09140-6)) are the current population SV references.
- To use those SVs in a short-read cohort, genotype them on a pangenome graph with PanGenie (see [pangenomes](../t2t-pangenome/)).

### 3.8 Asian and Vietnamese reference data

| Resource | Content |
|---|---|
| GenomeAsia 100K ([2019](https://doi.org/10.1038/s41586-019-1793-z)) | Pilot of 1,739 genomes across Asia |
| SG10K ([Wu et al. 2019](https://doi.org/10.1016/j.cell.2019.09.019)) | Singapore Chinese, Malay and Indian genomes |
| Vietnamese Genetic Variation Database ([Le et al. 2019](https://doi.org/10.1002/humu.23835)) | Early Kinh Vietnamese WGS and WES |
| Southeast Asian panel ([Cengnata et al. 2024](https://doi.org/10.1038/s41525-024-00435-7)) | Imputation panel for native Southeast Asians |
| **VN1K** ([Tran et al. 2026](https://doi.org/10.1038/s41467-026-75375-0)) | 1,011 unrelated Kinh Vietnamese genomes (about 42 million variants, 90 thousand SVs) with a pangenome graph, multi-omics and phenotypes |

In the VN1K evaluation on Vietnamese array data, a merged VN1K + SG10K panel imputed best, and VN1K-based panels also improved HLA imputation over 1000 Genomes alone. For Vietnamese GWAS, impute with a merged panel and fine-map with in-sample LD rather than an East Asian proxy.

### 3.9 Low-pass sequencing and imputation

**Principle.** Low-pass whole-genome sequencing (lpWGS, roughly 0.5–4× mean depth) reads each genome shallowly and recovers genotypes by imputation. At mean depth $c$ the number of reads covering a site is approximately Poisson($c$), so the fraction of sites with no read at all is $e^{-c}$: 61% at 0.5×, 37% at 1×, 1.8% at 4×. A single site is therefore almost uninformative, and the information comes from neighbours: the Li–Stephens model of Section 2.4 shares evidence across the reads that fall on the same haplotype segment and fills the rest from the reference panel. The input is a **genotype likelihood** (Section 1.4) for every site, not a hard call. The current tool is GLIMPSE2 ([Rubinacci et al. 2023](https://doi.org/10.1038/s41588-023-01438-3)), built to impute from a 150,119-genome reference panel and reported to keep high accuracy at rare variants and at very low coverage.

> **Worked example: a genotype posterior from two reads.** One biallelic site, alternative-allele frequency $p = 0.2$ in the panel, per-base error $\varepsilon = 0.01$. The prior under Hardy–Weinberg is $(0.64, 0.32, 0.04)$ for RR, RA, AA.
>
> *Case A, one ref and one alt read.* Likelihood of the reads under RR: $(1-\varepsilon)\,\varepsilon = 0.0099$; under RA: $0.5 \times 0.5 = 0.25$; under AA: $\varepsilon\,(1-\varepsilon) = 0.0099$. Products with the prior: $0.006336$, $0.08$, $0.000396$; their sum is $0.086732$. Posterior $= (0.073, 0.922, 0.005)$. Two reads of opposite alleles almost prove a heterozygote.
>
> *Case B, one alt read only.* Likelihoods: RR $= \varepsilon = 0.01$; RA $= 0.5$; AA $= 1-\varepsilon = 0.99$. Products: $0.0064$, $0.16$, $0.0396$; sum $0.206$. Posterior $= (0.031, 0.777, 0.192)$, dosage $= 0.777 + 2 \times 0.192 = 1.16$. A single read cannot separate RA from AA.
>
> *Case C, the same read with a haplotype-informed prior.* Suppose the neighbouring sites place this person on a haplotype segment where the panel gives prior $(0.90, 0.09, 0.01)$ at this site. The posterior becomes $(0.141, 0.704, 0.155)$. The reads were identical; the answer changed because the prior now carries the neighbours' information. This is what imputation adds, and it is why panel match matters more than depth below about 1×.
>
> *Data volume.* At 0.5× a 3.1 Gb genome needs $0.5 \times 3.1 = 1.55$ Gb of sequence, about 5.2 million 2 × 150 bp read pairs, against $30 \times 3.1 = 93$ Gb at 30×: a 60-fold difference in sequence per sample (library preparation and handling costs do not scale this way, so check actual per-sample quotes).

**Accuracy by minor allele frequency (MAF).** Common variants (MAF above about 5%) are imputed well from almost any depth if the panel matches the ancestry; accuracy then falls with MAF because fewer panel haplotypes carry the allele and a shallow read set rarely contains the allele itself. Empirical comparisons with arrays:

- [Li et al. 2021](https://doi.org/10.1101/gr.266486.120) sequenced 120 1000 Genomes samples at 0.5× and 1× and genotyped the same samples on the Illumina Global Screening Array (GSA). Imputed lpWGS gave more GWAS power than the imputed array and more accurate polygenic scores from effective coverage of about 0.5× upward.
- [Chat et al. 2022](https://doi.org/10.3389/fgene.2021.790445) sequenced 72 Europeans at 0.4× and compared them with the GSA-MD array against 30× truth: non-reference concordance was 0.90 versus 0.88 for SNPs and 0.86 versus 0.83 for indels, with mean imputation $R^2$ of 0.93 for SNPs.

**Decision rules.**

- Use lpWGS when a well-matched panel exists, when variants not on any array (indels, population-specific SNPs) matter, or when the same data will later be re-imputed against a larger panel. Higher depth (1× and above) improves rare-variant dosages; the comparisons above suggest about 0.5× already suffices for common-variant GWAS and polygenic scores.
- Use an array when the ancestry has no matched panel, when per-sample turnaround and a fixed marker set matter (clinical reporting), or when lab pipelines for the array already exist.
- Never convert to hard calls before testing: carry genotype probabilities or dosages into the association model.

**Pitfalls.** (1) Coverage that varies between batches changes imputation accuracy, so check that mean depth and the per-sample imputation INFO score are balanced between cases and controls. (2) Reference bias pulls low-coverage genotypes towards the reference allele; compare imputed allele frequencies with the panel and with any array-typed subset. (3) Do not estimate kinship or run PCA on raw low-pass genotypes without imputation. (4) The per-variant INFO score, not the average, is what to filter on.

### 3.10 Rare-variant association with unbalanced case–control data

**The problem.** Case–control phenotypes in large cohorts are often very unbalanced: a disease with 0.2% prevalence gives 200 cases in 100,000 people. The score test (the default in fast tools, Section 2.5) fits the null model once, then evaluates for each variant

$$
T = \sum_i g_i\,(y_i - \hat\mu_i), \qquad \mathrm{Var}(T) \approx \sum_i g_i^2\,\hat\mu_i(1-\hat\mu_i),
$$

where $g_i$ is the genotype or dosage and $\hat\mu_i$ the fitted probability under the null. It refers $T/\sqrt{\mathrm{Var}(T)}$ to a standard normal. That is fine when many carriers and many cases contribute, since $T$ is then a sum of many small independent terms. With rare variants *and* rare cases, $T$ is built from a handful of terms and is strongly skewed, and the normal approximation puts far too much probability in the tail. The result is inflated type I error, worst at the small-$P$ end that matters for genome-wide significance.

> **Worked example: normal approximation versus exact.** 100,000 people, 1,000 cases (prevalence 1%, so $\hat\mu = 0.01$ for everyone in an intercept-only null). A variant has minor allele count 10 in 10 different carriers. Under the null the number of cases among the carriers is Binomial(10, 0.01).
>
> 1. Observe one case among the 10 carriers. $T = 1 - 10 \times 0.01 = 0.9$.
> 2. $\mathrm{Var}(T) = 10 \times 0.01 \times 0.99 = 0.099$, so $z = 0.9/\sqrt{0.099} = 2.86$ and the normal one-sided $P = 0.0021$.
> 3. The exact probability of at least one case among 10 carriers is $1 - 0.99^{10} = 0.0956$.
> 4. The normal approximation reports a $P$ value 45 times too small. The skewness of $T$ is $(1-2\mu)/\sqrt{n\mu(1-\mu)} = 3.11$, far from the 0 that a normal assumes.
>
> **Saddlepoint approximation (SPA).** Instead of assuming normality, use the whole distribution of $T$ through its cumulant generating function $K(t) = 10\,[\ln(1-\mu+\mu e^{t}) - \mu t]$. Solve $K'(\hat t) = 0.9$, which gives $\hat t = 2.398$; then $w = \mathrm{sign}(\hat t)\sqrt{2(\hat t \cdot 0.9 - K(\hat t))} = 1.700$ and $v = \hat t \sqrt{K''(\hat t)} = 2.275$, and the Lugannani–Rice tail is $P \approx 1 - \Phi\!\left(w + \tfrac{1}{w}\ln\tfrac{v}{w}\right) = 0.031$. SPA is 3 times too small instead of 45 times: much better, but still anticonservative here because with only 10 carriers $T$ is discrete. This is why rare-variant pipelines also impose a minimum minor allele count.

**Firth correction.** Logistic regression of a rare binary trait on a rare variant suffers *separation*: if all carriers are cases the maximum-likelihood odds ratio is infinite. Firth's penalised likelihood ([Firth 1993](https://doi.org/10.1093/biomet/80.1.27); [Heinze and Schemper 2002](https://doi.org/10.1002/sim.1047)) adds a Jeffreys-prior penalty that keeps the estimate finite and removes first-order bias.

> **Worked example: Firth with a zero cell.** 500 cases and 49,500 controls. Three cases and no controls carry the variant, so the 2 × 2 table has carrier cases $a = 3$, carrier controls $b = 0$, non-carrier cases $c = 497$, non-carrier controls $d = 49{,}500$. The maximum-likelihood odds ratio $ad/(bc)$ divides by zero. For a single binary covariate the Firth estimate equals the odds ratio after adding 0.5 to every cell: $(3.5 \times 49{,}500.5)/(0.5 \times 497.5) = 696.5$, which matches a full iterative Firth fit ($\hat\beta = 6.546$, $e^{6.546} = 696.5$). The estimate is finite, and the likelihood-ratio or penalised-likelihood confidence interval, not the Wald interval, should be reported.

**How the tools combine them.**

- **SAIGE** applies SPA to the score statistic of a generalised linear mixed model, which was designed to control type I error under extreme case–control imbalance ([Zhou et al. 2018](https://doi.org/10.1038/s41588-018-0184-y); SPA for the score test was introduced by [Dey et al. 2017](https://doi.org/10.1016/j.ajhg.2017.05.014)). **SAIGE-GENE+** extends it to gene-based tests and fixes inflation seen in variance-component tests restricted to MAF at or below 0.1% ([Zhou et al. 2022](https://doi.org/10.1038/s41588-022-01178-w)).
- **REGENIE** runs a fast score test for every variant and re-tests with Firth regression those that pass a $P$-value threshold, so the slow step is only paid where it matters ([Mbatchou et al. 2021](https://doi.org/10.1038/s41588-021-00870-7)).

**Choosing.** Balanced case–control or quantitative traits and common variants: the plain score or Wald test is fine. Unbalanced binary traits with MAF above about 1%: SPA is enough. Very rare variants, very low case counts, or any zero cell: Firth (or exact methods), and aggregate into gene-based masks (Section 3.5) instead of testing single variants. Always check a QQ plot stratified by MAC bin; inflation concentrated in the lowest bin is the signature of a failing approximation.

### 3.11 Local ancestry and admixture-aware GWAS

**Global versus local ancestry.** *Global ancestry* is one set of proportions per person (for example 80% ancestry A, 20% ancestry B), estimated with ADMIXTURE or PCA (Section 2.3). *Local ancestry inference (LAI)* labels each chromosomal segment with the ancestry it came from. After admixture, recombination breaks chromosomes into tracts of alternating ancestry; the tracts get shorter every generation.

> **Worked example: expected tract length.** For a single admixture pulse $g$ generations ago in which ancestry A contributed a fraction $\alpha$, the mean length of an A tract is about $1/(g(1-\alpha))$ Morgans. With $g = 10$ and $\alpha = 0.8$: $1/(10 \times 0.2) = 0.5$ M = 50 cM. The minor ancestry ($\alpha = 0.2$) has tracts of $1/(10 \times 0.8) = 0.125$ M = 12.5 cM. Short tracts mean LAI needs dense, accurate phased data and reference haplotypes that resemble the true sources.

**Tools.** **RFMix** ([Maples et al. 2013](https://doi.org/10.1016/j.ajhg.2013.06.020)) classifies windows with random-forest classifiers inside a conditional random field. **FLARE** ([Browning et al. 2023](https://doi.org/10.1016/j.ajhg.2022.12.010)) is a Li–Stephens-type hidden Markov model that copies from ancestry-labelled reference haplotypes and is designed for large reference panels and many admixed samples. Both need phased input and a reference panel with labelled source populations; the usual failure is a missing or poorly matched source (for example an unsampled Southeast Asian component), which is assigned silently to the closest available label. Check the per-ancestry tract-length distribution against the expected value above.

**Admixture-aware GWAS (Tractor).** A standard GWAS treats an allele as the same regardless of which ancestry segment it sits on, which is wrong if LD, allele frequency or effect size differs by ancestry. **Tractor** ([Atkinson et al. 2021](https://doi.org/10.1038/s41588-020-00766-y)) first corrects phase switch errors, then splits each person's alternative-allele dosage by ancestry of origin and fits

$$
y = \beta_0 + \beta_A\,x_A + \beta_B\,x_B + \gamma\,L + \text{covariates},
$$

where $x_A$ and $x_B$ are the counts of the alternative allele sitting on A-ancestry and B-ancestry segments, and $L$ is the local ancestry dosage at that locus (which absorbs ancestry-driven phenotype differences). It reports ancestry-specific effects, and the original paper shows power gains in admixed cohorts. Use it when the cohort has at least two sizeable ancestry components, you have a matched LAI reference, and ancestry-specific effects or LD are plausible; otherwise a mixed model with global PCs (Section 2.5) is simpler and robust.

### 3.12 Ancestry-aware polygenic scores

**Why scores lose accuracy.** The expected squared correlation between score and trait in a target population depends on three things that all differ between populations: how well the score's SNPs tag the causal variants (LD), the allele frequencies of those variants (the variance they contribute), and the true effect sizes. [Martin et al. 2019](https://doi.org/10.1038/s41588-019-0379-x) showed the consequence at population level. [Ding et al. 2023](https://doi.org/10.1038/s41586-023-06079-4) showed that accuracy also falls individual by individual along the genetic-ancestry continuum: across 84 traits, genetic distance from the training data correlated with accuracy at $r = -0.95$ in two large cohorts, even inside labelled "homogeneous" groups. Treat ancestry as continuous, not as a categorical label. Fig. 1.10 shows the same pattern in a simulation in which the causal effect sizes are identical in every population, so only LD and allele frequency change.

{{< figure src="images/guide/g1_prs_portability.png" caption="**Fig. 1.10 | Polygenic score accuracy falls with genetic distance from the discovery population.** Simulated score built from 300 causal variants (heritability 0.5 in every population), each represented by a tag SNP with *r* = 0.95 in the discovery population and weights estimated from a GWAS of 100,000 people. In each target population, allele frequencies drift with genetic distance (Balding–Nichols model, *F*<sub>ST</sub> 0 to 0.15) and the tag–causal correlation weakens at random. **a**, Score *R*² in each target population (grey, 20 replicate draws; blue, mean). **b**, Accuracy relative to the discovery population. Effect sizes are the same in every population, so the whole loss comes from LD and allele frequency. Data are simulated." >}}

> **Worked example: how $R^2$ falls when LD and allele frequency differ.** One causal SNP with effect $\beta = 0.25$ trait SD per allele, and one tag SNP used in the score. Assume the trait has unit variance in both populations.
>
> *Source population:* causal allele frequency $p_S = 0.30$, so the causal SNP explains $v_S = 2 \times 0.30 \times 0.70 \times 0.25^2 = 0.02625$. The tag has $r^2_S = 0.9$ with the causal SNP, so the weight learned in the source gives $R^2_S = 0.9 \times 0.02625 = 0.0236$ (2.4%).
>
> *Target population:* causal allele frequency $p_T = 0.10$: $v_T = 2 \times 0.10 \times 0.90 \times 0.25^2 = 0.01125$. The tag has weaker LD, $r^2_T = 0.5$. Because the score uses the tag with the source-trained weight, its squared correlation with the trait is $R^2_T = r^2_T\,v_T = 0.5 \times 0.01125 = 0.0056$ (0.56%).
>
> *Decomposition:* $R^2_T/R^2_S = (r^2_T/r^2_S) \times (v_T/v_S) = 0.556 \times 0.429 = 0.238$. The score keeps 24% of its source accuracy: the LD factor retains 0.556 and the allele-frequency factor retains 0.429, and the two multiply. Differences in effect size would reduce it further. Methods that use several GWAS (PRS-CSx, [Ruan et al. 2022](https://doi.org/10.1038/s41588-022-01054-7)) or a target-ancestry GWAS recover the LD term; they cannot fix a variant that is not polymorphic in the target.

**Calibration across ancestries.** $R^2$ is unaffected by shifting or rescaling a score, but a clinical threshold is. If the score distribution in a target population is shifted, a cut-off set in the source flags the wrong fraction.

> **Worked example: flagging under a shift.** Suppose the score is approximately standard normal in the source and normal with the same variance but mean $+0.47$ SD in the target. The source top-20% cut-off is $z = 0.842$. In the target the fraction above it is $1 - \Phi(0.842 - 0.47) = 1 - \Phi(0.372) = 35.5\%$ instead of 20%. A shift of that size is not hypothetical: see the Vietnamese example in Section 4.2.

Practical rules: report scores as ancestry-adjusted z-scores (regress the score on genetic PCs, then standardise the residual by the PC-predicted variance) or within a matched reference; check calibration slope and intercept of predicted against observed risk in each ancestry stratum; and never apply a source-ancestry percentile threshold to another population without local recalibration.

**Reporting standards and sharing.** The polygenic risk score reporting standards (PRS-RS; [Wand et al. 2021](https://doi.org/10.1038/s41586-021-03243-6)) list what a paper must state: the GWAS and training data with ancestry and sample size, how variants were selected, the weights and the genome build, the validation sample and its ancestry, and the performance measures with confidence intervals. The PGS Catalog ([Lambert et al. 2021](https://doi.org/10.1038/s41588-021-00783-5)) stores scores in a harmonised format with that metadata, so you can apply published weights with PLINK 2 or pgsc_calc and report the ancestry of your evaluation sample. Check the genome build and the effect-allele column first: strand and allele mismatches are the commonest silent error in applying a catalogue score.

### 3.13 Privacy and federated analysis

**What can leak.** Individual genotypes identify people, and so, with enough SNPs, can aggregate statistics: [Homer et al. 2008](https://doi.org/10.1371/journal.pgen.1000167) showed that allele frequencies from a mixture or study group can reveal whether a known individual is in it. [Shringarpure and Bustamante 2015](https://doi.org/10.1016/j.ajhg.2015.09.010) showed that even the yes/no answers of a variant-presence Beacon can disclose membership after enough queries. The risk grows with the number of SNPs released, shrinks with group size, and is highest when a reference genome of the target is available. Practical consequences: release summary statistics, not genotype counts per variant, when the group is small; apply minimum-count thresholds; control access (data access committees, trusted research environments).

**Sharing summary statistics.** The standard currency is a per-variant file (chromosome, position, alleles, effect allele frequency, $\hat\beta$, SE, $P$, $N$) in a harmonised format. Fixed-effect inverse-variance meta-analysis ([METAL, Willer et al. 2010](https://doi.org/10.1093/bioinformatics/btq340)) combines cohorts without moving individual-level data:

$$
\hat\beta_{\text{meta}} = \frac{\sum_k w_k \hat\beta_k}{\sum_k w_k}, \qquad w_k = \frac{1}{\mathrm{SE}_k^2}, \qquad \mathrm{SE}_{\text{meta}} = \frac{1}{\sqrt{\sum_k w_k}} .
$$

> **Worked example: three-cohort meta-analysis.** Cohort estimates $(\hat\beta, \mathrm{SE})$: $(0.10, 0.04)$, $(0.06, 0.03)$, $(0.14, 0.05)$. Weights: $625$, $1111.1$, $400$; total $2136.1$. $\hat\beta_{\text{meta}} = (62.5 + 66.7 + 56.0)/2136.1 = 0.0867$; $\mathrm{SE}_{\text{meta}} = 1/\sqrt{2136.1} = 0.0216$; $z = 4.01$, $P = 6.2 \times 10^{-5}$. Heterogeneity: Cochran's $Q = \sum w_k(\hat\beta_k - \hat\beta_{\text{meta}})^2 = 2.04$ on 2 degrees of freedom, $I^2 = (Q-2)/Q = 1.9\%$: no evidence of heterogeneity. Meta-analysis of per-cohort linear-regression estimates approximates, but does not exactly equal, pooled analysis; the difference is small if the same covariates are used and cohorts are not tiny. Differences in ancestry and LD between cohorts argue for random-effects or ancestry-aware meta-analysis (Section 3.12).

**Federated and secure analysis.** When even summary statistics cannot leave a site, or when the analysis (for example PCA or a mixed model) needs individual-level data from all sites, cryptographic methods let sites compute jointly: secure multiparty computation for GWAS ([Cho et al. 2018](https://doi.org/10.1038/nbt.4108)), the sfkit toolkit that packages secure GWAS and PCA for non-specialists ([Mendelsohn et al. 2023](https://doi.org/10.1093/nar/gkad464)), and SF-GWAS, which supports PCA- and mixed-model-based pipelines and was demonstrated on a cohort of 410,000 individuals ([Cho et al. 2025](https://doi.org/10.1038/s41588-025-02109-1)). Federated analysis protects data location and gives formal guarantees about what is revealed; it does not remove the need for QC, harmonised phenotypes and matching genome builds at every site.

**GA4GH Beacon v2.** Beacon is a discovery protocol of the Global Alliance for Genomics and Health ([Rehm et al. 2021](https://doi.org/10.1016/j.xgen.2021.100029) describe the GA4GH standards). Version 1 answered one question with yes or no: "does this dataset contain this variant?". Version 2 ([Rambla et al. 2022](https://doi.org/10.1002/humu.24369)) is a REST API with a defined data model; queries can ask for a boolean, a count or records, filter on ontology terms and phenotypes, and return case-level information when permitted. Basic use: a client sends the assembly, reference name, position, and reference and alternate bases; each Beacon replies at the granularity its access policy allows; a Beacon network forwards one query to many sites. Because answers can be combined to infer membership, Beacons should rate-limit queries and set a minimum count.

### 3.14 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Linear / logistic regression | Independent samples; correct covariates; additive allele effect | Single-variant GWAS in unrelated people | PLINK 2, REGENIE step 2 | Confounded by relatedness; separation at low counts |
| Firth penalised logistic | Jeffreys-prior penalty reduces small-sample bias | Rare variants, zero cells, rare binary traits | PLINK 2, REGENIE, `logistf` | Slower; use for variants that pass a screen |
| Score test with SPA | Null model fitted once; tail from the exact cumulant function | Unbalanced case–control at very large scale | SAIGE, SAIGE-GENE+ | Still approximate at very small minor allele count |
| Linear mixed model (LMM) | Polygenic effect with covariance $\sigma_g^2 K$ | Relatedness and fine structure; $h^2$ | BOLT-LMM, REGENIE, GCTA | Needs large memory or a two-step approximation; proximal contamination if the test SNP is in $K$ |
| Li–Stephens hidden Markov model | Each haplotype is a mosaic of reference haplotypes with rare mutation | Phasing, imputation, local ancestry | SHAPEIT5, Beagle, GLIMPSE2, FLARE | Needs a matched panel; rare-variant accuracy depends on panel size |
| SuSiE / FINEMAP / ABF | One or few causal variants per locus; LD matrix correct | Credible sets and PIPs | SuSiE-RSS, FINEMAP, PolyFun | Wrong with mismatched LD; assumes causal variant is in the data |
| LD score regression | $E[\chi^2_j]$ increases linearly with LD score | $h^2$, genetic correlation, confounding, enrichment | LDSC, S-LDSC | Needs a matched LD reference; weak for small $N$ or small $h^2$; poor in admixed samples |
| Mendelian randomisation (IVW, MR-Egger, weighted median) | Instruments relevant, independent of confounders, no direct path to outcome | Causal effect of an exposure | TwoSampleMR, MendelianRandomization | IVW is biased by directional pleiotropy; Egger loses power; weighted median needs at least half the weight from valid instruments |
| Burden / SKAT / ACAT | Rare variants in a unit share direction (burden), vary in direction (SKAT), or are combined by Cauchy | Gene-based tests on sequence data | REGENIE, SAIGE-GENE+, SKAT, STAAR | Depend on mask definition; ACAT is one combined $P$ and gives no effect size |
| Bayesian shrinkage polygenic score | Effects drawn from a prior (point-normal, continuous shrinkage, annotation mixture) | Polygenic scores | LDpred2, PRS-CS, PRS-CSx, SBayesRC | Need a matched LD reference; weak portability across ancestries |
| Tractor ancestry-specific regression | Allele effects may differ by ancestry of origin | Admixed GWAS | Tractor | Needs accurate phasing and local ancestry |

For Mendelian randomisation, the inverse-variance-weighted (IVW) estimator ([Burgess et al. 2013](https://doi.org/10.1002/gepi.21758)) pools per-instrument ratio estimates; MR-Egger ([Bowden et al. 2015](https://doi.org/10.1093/ije/dyv080)) adds an intercept to detect directional pleiotropy; the weighted median ([Bowden et al. 2016](https://doi.org/10.1002/gepi.21965)) tolerates up to half the weight from invalid instruments.

> **Worked example: IVW from three instruments.** Instrument effects on exposure $\hat\beta_X$ = 0.10, 0.20, 0.15 and on outcome $\hat\beta_Y$ = 0.03, 0.05, 0.045 with outcome SEs 0.010, 0.012, 0.010. Wald ratios $\hat\beta_Y/\hat\beta_X$ = 0.30, 0.25, 0.30 with SEs $\mathrm{SE}_Y/|\hat\beta_X|$ = 0.100, 0.060, 0.067. Inverse-variance weights $1/\mathrm{SE}^2$ = 100, 278, 225; the IVW estimate is $0.277$ with SE $0.041$. The three ratios agree closely, which is what valid instruments should show; wide spread would suggest pleiotropy.

**Which model when.** Start from the data type and the failure you must avoid. For a quantitative trait in a related cohort use an LMM; for a binary trait with imbalance use SPA or Firth; for rare variants aggregate and then use a gene-based test; for a locus use fine-mapping with in-sample LD; for a genome-wide summary of architecture use LDSC; for prediction use a shrinkage score trained on the ancestry nearest the target. When two models disagree on a signal, suspect the assumption, not the software: check LD reference, relatedness, case–control imbalance and ancestry first.

## 4. Future directions (2024–2026)

- **Rare-variant tests on WGS** at cohort scale, extended to non-coding regulatory units.
- **Pangenome-based association**: HPRC Release 2 reports improved association when variants are called against the pangenome *(preprint)*.
- **Multi-ancestry fine-mapping** (SuSiEx, MESuSiE) that shares causal variants across populations while allowing different LD.
- **Calibrated absolute-risk PGS** for diverse ancestries, with reporting standards.
- **Long-read population panels** that let short-read cohorts impute SVs and tandem repeats.

### 4.1 Research directions

- **Low-pass sequencing as the default cohort assay.** GLIMPSE2 against a 150,119-genome reference panel ([Rubinacci et al. 2023](https://doi.org/10.1038/s41588-023-01438-3)) removed the compute barrier; the open questions are panels matched to under-represented ancestries and joint calling of rare variants and structural variants from shallow data.
- **Individual-level, continuous ancestry in prediction.** Ding et al. ([2023](https://doi.org/10.1038/s41586-023-06079-4)) show that accuracy varies along the ancestry continuum, which argues for scores and error bars that are functions of an individual's genetic distance from the training data, not of a population label.
- **Admixture-aware testing and scores.** Local ancestry (FLARE, RFMix) combined with ancestry-specific effects (Tractor) for GWAS, and local-ancestry-aware weights for polygenic scores, remain under development for cohorts with three or more source ancestries.
- **Rare-variant tests with calibrated tails.** SPA and Firth are approximations; extending set-based tests to non-coding units while keeping type I error controlled at MAC below 10 is unsolved at that scale.
- **Secure federation at cohort scale.** SF-GWAS ([Cho et al. 2025](https://doi.org/10.1038/s41588-025-02109-1)) ran PCA- and mixed-model-based GWAS on 410,000 individuals under secure computation; extending this to rare-variant tests, fine-mapping and polygenic-score training is the next step, together with Beacon v2 networks for discovery.

### 4.2 Applications

- **Population-specific resources in Vietnam.** VN1K ([Tran et al. 2026](https://doi.org/10.1038/s41467-026-75375-0)) reports high-depth short-read WGS of 1,011 unrelated Vietnamese people, about 42 million variants including 7 million short indels and 90 thousand structural variants, a pangenome-graph reference, a long-read methylation profile, an imputation panel with high accuracy for the Vietnamese population, and loci for hepatitis B infection, triglycerides, LDL-C, glucose, HbA1c, ALT and AST.
- **Polygenic risk in Vietnamese women.** In 892 breast-cancer patients and 735 controls, a score of 34 SNPs reached AUC 0.61 (95% CI 0.56–0.68); women in the top 1% had an odds ratio of 5.09 against 0.21 in the bottom 1% ([Vinh et al. 2024](https://doi.org/10.1038/s44276-024-00100-7)). The modest AUC and small training set show why local data are needed before screening recommendations.
- **Calibration of European scores in Southeast Asians** *(preprint)*. Four European-derived coronary-artery-disease scores from the PGS Catalog, applied to 1000 Genomes Vietnamese Kinh samples, were not consistently calibrated: the standardised score of the primary score was +0.47 SD above the European mean, and 22.2–57.6% of Kinh were flagged "high risk" by the European top-20% threshold, depending on the score ([Hoang et al. 2026](https://doi.org/10.64898/2026.07.10.26357796), *preprint*). This is the situation sketched in the worked example of Section 3.12; the authors stress that distribution shift bounds but does not quantify the loss in accuracy, which needs phenotyped data.
- **Polygenic plus transcriptional risk** *(preprint)*. In 550 Vietnamese samples across nine diseases, with VN1K controls, incremental liability $R^2$ of polygenic scores ranged from 1.8% (chronic kidney disease) to 8.3% (coronary artery disease), and adding transcriptional risk scores raised it for all nine ([Nguyen et al. 2025](https://doi.org/10.64898/2025.12.08.25341869), *preprint*).
- **Low-pass sequencing in practice.** Peer-reviewed comparisons of lpWGS and arrays are in European and mixed African–European samples ([Li et al. 2021](https://doi.org/10.1101/gr.266486.120); [Chat et al. 2022](https://doi.org/10.3389/fgene.2021.790445)); No peer-reviewed lpWGS-versus-array comparison in a Vietnamese cohort was found, so for Vietnamese studies treat the choice as something to benchmark on a pilot subset against the VN1K-based panel.

## 5. Bridge to the other chapters

Every functional assay in this guide becomes a quantitative trait: expression (eQTL), accessibility (caQTL), methylation (mQTL), splicing (sQTL). Colocalisation and stratified LDSC connect them to GWAS; the [bulk RNA-seq](../bulk-rnaseq/#5-bridge-to-statistical-genetics) and [chromatin](../chromatin-accessibility/) chapters give the details.

## 6. Exercises

<details>
<summary>1. Genotype counts AA = 490, Aa = 420, aa = 90. Is the site in Hardy–Weinberg equilibrium?</summary>

$p = (980 + 420)/2000 = 0.7$. Expected counts: $0.49 \times 1000 = 490$, $0.42 \times 1000 = 420$, $0.09 \times 1000 = 90$. They match exactly, so $\chi^2 = 0$.
</details>

<details>
<summary>2. Two SNPs with p<sub>A</sub> = p<sub>B</sub> = 0.5 and p<sub>AB</sub> = 0.35. What is r²?</summary>

$D = 0.35 - 0.25 = 0.10$; $r^2 = 0.01 / (0.5 \cdot 0.5 \cdot 0.5 \cdot 0.5) = 0.16$.
</details>

<details>
<summary>3. A GWAS has median χ² = 0.60. What is λ<sub>GC</sub>, and what do you check next?</summary>

$\lambda_{GC} = 0.60/0.4549 = 1.32$. Run LD score regression: if the intercept is near 1, the inflation is mostly polygenic signal; if it is well above 1, look for stratification, relatedness or batch effects.
</details>

<details>
<summary>4. Genotype probabilities (0.05, 0.15, 0.80). What dosage goes into the test?</summary>

$0 \times 0.05 + 1 \times 0.15 + 2 \times 0.80 = 1.75$.
</details>

<details>
<summary>5. Three SNPs have Bayes factors 50, 50 and 1. Give the PIPs and the 95% credible set.</summary>

Sum = 101. PIPs: 0.495, 0.495, 0.010. The first two sum to 0.99, so the 95% credible set is {SNP 1, SNP 2}: the data cannot tell them apart, typically because they are in near-perfect LD.
</details>

<details>
<summary>6. KING reports kinship 0.13 for a pair. How are they related?</summary>

0.13 lies between 0.088 and 0.177: second degree (half-siblings, grandparent–grandchild, avuncular). Keep one of the pair in an analysis that assumes unrelated samples, or use a mixed model.
</details>

<details>
<summary>7. At a site with alternative-allele frequency 0.2 and error rate 0.01, a low-pass sample has a single read showing the reference allele. Give the genotype posterior and the dosage.</summary>

Prior (0.64, 0.32, 0.04). Likelihoods: RR $= 0.99$, RA $= 0.5$, AA $= 0.01$. Products: $0.6336$, $0.16$, $0.0004$; sum $0.7940$. Posterior $= (0.798, 0.202, 0.0005)$; dosage $= 0.202 + 2 \times 0.0005 = 0.203$. One reference read raises the RR probability only from 0.64 to 0.80, because a heterozygote shows the reference allele half the time.
</details>

<details>
<summary>8. A rare variant has 4 carrier cases, 0 carrier controls, 96 non-carrier cases and 900 non-carrier controls. Why can the maximum-likelihood odds ratio not be used, and what is the Firth estimate?</summary>

The zero cell makes $ad/(bc) = (4 \times 900)/(0 \times 96)$ infinite (complete separation). For one binary covariate, the Firth estimate equals the odds ratio after adding 0.5 to each cell: $(4.5 \times 900.5)/(0.5 \times 96.5) = 84.0$. Report a penalised-likelihood confidence interval, not a Wald interval, and treat an estimate from four carrier cases as hypothesis-generating.
</details>

<details>
<summary>9. A causal SNP has effect 0.2 SD per allele. In the source population its frequency is 0.4 and the score tag has r² = 0.8 with it; in the target the frequency is 0.2 and r² = 0.4. By what factor does the score's R² fall? Assume unit trait variance.</summary>

Source: $v_S = 2 \times 0.4 \times 0.6 \times 0.2^2 = 0.0192$, $R^2_S = 0.8 \times 0.0192 = 0.01536$. Target: $v_T = 2 \times 0.2 \times 0.8 \times 0.2^2 = 0.0128$, $R^2_T = 0.4 \times 0.0128 = 0.00512$. The ratio is $0.00512/0.01536 = 0.333$, which equals the LD factor $0.4/0.8 = 0.5$ times the frequency factor $0.0128/0.0192 = 0.667$. The score keeps one third of its accuracy.
</details>
