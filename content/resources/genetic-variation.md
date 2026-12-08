---
title: "1. Human genetic variation"
linkTitle: "1. Genetic variation"
weight: 1
math: true
---

From sequencing reads to genotypes, from genotypes to association, and from association to causal variants and polygenic scores. This is the flagship chapter: the advanced level is written for someone who already runs GWAS.

## 1. Beginner

### 1.1 What is measured

A **variant** is a position where individuals differ from the reference: single-nucleotide variants (SNVs), short insertions and deletions (indels, under about 50 bp), and **structural variants** (SVs, 50 bp and larger: deletions, insertions, duplications, inversions, translocations). Copy-number variants (CNVs) are SVs that change dosage.

Three ways to measure them:

| Platform | What you get | Typical use |
|---|---|---|
| SNP array | 0.5–2 million pre-chosen sites, genotype from probe intensity | Cheap cohorts; GWAS after imputation |
| Short-read WGS (30×) | All accessible SNVs/indels; SVs only partly | Clinical genomes, biobanks |
| Low-pass WGS (0.5–4×) | Genotype likelihoods, completed by imputation | Cheap alternative to arrays |
| Long-read WGS (PacBio HiFi, ONT) | SVs, repeats, phasing, methylation in one run | SV catalogues, assemblies |

### 1.2 File formats

- **VCF/BCF.** One row per site. `GT` is the genotype (`0/1` unphased, `0|1` phased), `AD` the read depth per allele, `DP` the total depth, `GQ` the genotype quality, `PL` the Phred-scaled likelihood of each genotype. A **gVCF** adds reference blocks so that samples can be jointly genotyped later.
- **PLINK.** `.bed/.bim/.fam` (hard calls, PLINK 1) and `.pgen/.pvar/.psam` (PLINK 2, also stores dosages). **BGEN** stores genotype probabilities and is the UK Biobank format.
- **Coordinates.** VCF is 1-based; BED is 0-based half-open. Always record the build (GRCh37, GRCh38 or CHM13).

### 1.3 Worked example: allele frequency and Hardy–Weinberg

Genotype counts in 1,000 people: AA = 380, Aa = 440, aa = 180.

Allele frequency of A:

$$
p = \frac{2 \times 380 + 440}{2 \times 1000} = \frac{1200}{2000} = 0.6, \qquad q = 0.4.
$$

Under Hardy–Weinberg equilibrium the expected counts are $p^2 n = 360$, $2pq\,n = 480$, $q^2 n = 160$. The chi-square statistic is

$$
\chi^2 = \frac{(380-360)^2}{360} + \frac{(440-480)^2}{480} + \frac{(180-160)^2}{160} = 1.11 + 3.33 + 2.50 = 6.94,
$$

with 1 degree of freedom, so $p \approx 0.008$. The deficit of heterozygotes would be ignored at a GWAS QC threshold of $10^{-6}$, but on an array it can also point to a probe that misses one allele. In large samples use the exact test rather than chi-square.

### 1.4 Worked example: linkage disequilibrium

Two biallelic sites with $p_A = 0.6$, $p_B = 0.5$ and observed haplotype frequency $p_{AB} = 0.4$.

$$
D = p_{AB} - p_A p_B = 0.4 - 0.3 = 0.1
$$

$$
r^2 = \frac{D^2}{p_A(1-p_A)\,p_B(1-p_B)} = \frac{0.01}{0.6 \times 0.4 \times 0.5 \times 0.5} = \frac{0.01}{0.06} = 0.167
$$

For $D > 0$, $D_{\max} = \min\{p_A(1-p_B),\,(1-p_A)p_B\} = \min\{0.30, 0.20\} = 0.20$, so $D' = 0.1/0.2 = 0.5$.

$r^2$ is what matters for tagging and imputation: a tag SNP with $r^2 = 0.167$ to a causal variant carries only about 17% of its association signal, so you need about six times the sample size to detect the causal effect through the tag.

### 1.5 Worked example: F<sub>ST</sub>

Hudson's estimator (recommended by [Bhatia et al. 2013](https://doi.org/10.1101/gr.154831.113)) for allele frequencies $p_1 = 0.2$ and $p_2 = 0.6$ in two populations:

$$
H_W = \tfrac{1}{2}\big[2(0.2)(0.8) + 2(0.6)(0.4)\big] = \tfrac{1}{2}(0.32 + 0.48) = 0.40
$$

$$
H_B = p_1(1-p_2) + p_2(1-p_1) = 0.2 \times 0.4 + 0.6 \times 0.8 = 0.56
$$

$$
F_{ST} = 1 - \frac{H_W}{H_B} = 1 - \frac{0.40}{0.56} = 0.286
$$

Average over many SNPs as a *ratio of averages* (sum the numerators and denominators separately), not as an average of per-SNP ratios.

### 1.6 Worked example: a GWAS test

For a quantitative trait, regress the phenotype on genotype dosage (0, 1, 2) plus covariates (age, sex, principal components). Suppose $\hat\beta = 0.05$ and $\mathrm{SE} = 0.008$:

$$
z = \frac{0.05}{0.008} = 6.25, \qquad p = 2\,\Phi(-6.25) \approx 4 \times 10^{-10}.
$$

This passes the conventional genome-wide threshold of $5 \times 10^{-8}$, which is a Bonferroni correction of 0.05 for about one million independent common-variant tests in European-ancestry LD. In African-ancestry samples, with shorter LD, there are more independent tests and a stricter threshold is defensible.

## 2. Intermediate: the standard workflow

### 2.1 From reads to a joint call set

| Step | Tools | Why |
|---|---|---|
| Align | BWA-MEM2, minimap2 (long reads) | Place reads on the reference |
| Mark duplicates, recalibrate | GATK MarkDuplicates, BQSR | Remove PCR copies; fix quality scores |
| Per-sample calling | GATK4 HaplotypeCaller in gVCF mode ([DePristo et al. 2011](https://doi.org/10.1038/ng.806)); DeepVariant ([Poplin et al. 2018](https://doi.org/10.1038/nbt.4235)) | Local reassembly; DeepVariant classifies pileup images with a CNN |
| Joint genotyping | GATK GenotypeGVCFs, GLnexus | Consistent calls across samples |
| Filter | VQSR or hard filters; DeepVariant needs fewer filters | Remove artefacts |
| Benchmark | GIAB truth sets with hap.py | Measure precision and recall per region |

Benchmark on Genome in a Bottle samples, including the medically relevant gene set of [Wagner et al. 2022](https://doi.org/10.1038/s41587-021-01158-1) and the newer T2T-based HG002 truth set. Report precision and recall separately for easy regions and for segmental duplications.

### 2.2 Array and sample QC

The thresholds most protocols use ([Anderson et al. 2010](https://doi.org/10.1038/nprot.2010.116); [Marees et al. 2018](https://doi.org/10.1002/mpr.1608)):

| Check | Typical threshold |
|---|---|
| SNP call rate | > 98% |
| Sample call rate | > 98% |
| Hardy–Weinberg | $p > 10^{-6}$ in controls (or all samples for quantitative traits) |
| Heterozygosity | within ±3 SD of the mean |
| Sex check | reported sex matches X heterozygosity |
| Relatedness (KING kinship) | > 0.354 duplicate/MZ twin; 0.177–0.354 first degree; 0.088–0.177 second degree |
| Ancestry | PCA projected onto a reference panel |

### 2.3 Phasing and imputation

Phasing assigns alleles to the two haplotypes; imputation fills untyped sites by matching each haplotype to a reference panel.

| Task | Current tool | Superseded |
|---|---|---|
| Phasing | SHAPEIT5 ([Hofmeister et al. 2023](https://doi.org/10.1038/s41588-023-01415-w)), Beagle 5 | SHAPEIT4, Eagle2 |
| Imputation | Beagle 5 ([Browning et al. 2018](https://doi.org/10.1016/j.ajhg.2018.07.015)), IMPUTE5 ([Rubinacci et al. 2020](https://doi.org/10.1371/journal.pgen.1009049)), Minimac4 | IMPUTE2, Minimac3 |
| Low-pass WGS | GLIMPSE2 ([Rubinacci et al. 2023](https://doi.org/10.1038/s41588-023-01438-3)) | GLIMPSE1 |
| Servers | Michigan and TOPMed ([Taliun et al. 2021](https://doi.org/10.1038/s41586-021-03205-y)) | — |

> **Worked example: dosage.** Imputation returns genotype probabilities. If $P(0) = 0.1$, $P(1) = 0.3$, $P(2) = 0.6$, the expected allele count is
> $$ \text{dosage} = 0 \times 0.1 + 1 \times 0.3 + 2 \times 0.6 = 1.5. $$
> Use dosages in association tests rather than rounding to a hard call. The imputation quality score (Minimac $R^2$, IMPUTE INFO) is roughly the ratio of observed to expected dosage variance; filter at 0.3 for discovery and 0.8 or higher for polygenic scores.

### 2.4 Association testing

| Tool | Model | When |
|---|---|---|
| REGENIE ([Mbatchou et al. 2021](https://doi.org/10.1038/s41588-021-00870-7)) | Two-step: whole-genome ridge regression, then per-variant tests with Firth correction | Biobank scale, many traits |
| SAIGE ([Zhou et al. 2018](https://doi.org/10.1038/s41588-018-0184-y)) | Generalised mixed model with saddlepoint approximation | Binary traits with strong case-control imbalance |
| BOLT-LMM ([Loh et al. 2015](https://doi.org/10.1038/ng.3190)) | Bayesian linear mixed model | Quantitative traits, large n |
| PLINK 2 | Linear/logistic regression | Unrelated samples, quick checks |

> **Worked example: genomic inflation.** Under the null, $\chi^2_1$ has median 0.4549. If the median observed $\chi^2$ across all SNPs is 0.52, then
> $$ \lambda_{GC} = 0.52 / 0.4549 = 1.14. $$
> A $\lambda$ of 1.14 can mean population stratification *or* true polygenicity in a large sample. The LD score regression intercept ([Bulik-Sullivan et al. 2015](https://doi.org/10.1038/ng.3211)) separates them: polygenic signal raises the slope, confounding raises the intercept.

### 2.5 Pitfalls

- Mixing builds (GRCh37 summary statistics with GRCh38 genotypes) or strand-ambiguous A/T and C/G SNPs between datasets.
- Imputing with a panel that does not match the target ancestry: rare variants impute badly and silently.
- Including related samples in a model that assumes independence.
- Reporting $\lambda_{GC}$ without the LDSC intercept.

## 3. Advanced

### 3.1 Fine-mapping

GWAS finds loci; fine-mapping asks which variant in a locus is causal. Under a single-causal-variant model, the posterior inclusion probability of variant $i$ is its Bayes factor divided by the sum:

$$
\mathrm{PIP}_i = \frac{\mathrm{BF}_i}{\sum_j \mathrm{BF}_j}.
$$

> **Worked example.** Three variants with Bayes factors 1000, 300 and 2. The sum is 1302, so the PIPs are 0.768, 0.230 and 0.002. Sorting by PIP and adding until the total reaches 0.95 gives the **95% credible set** {variant 1, variant 2} (total 0.998).

Methods:

- **SuSiE** ([Wang et al. 2020](https://doi.org/10.1111/rssb.12388)) models several causal variants as a sum of single effects; **SuSiE-RSS** ([Zou et al. 2022](https://doi.org/10.1371/journal.pgen.1010299)) works from summary statistics and an LD matrix.
- **FINEMAP** ([Benner et al. 2016](https://doi.org/10.1093/bioinformatics/btw018)) uses shotgun stochastic search over causal configurations.
- **PolyFun** ([Weissbrod et al. 2020](https://doi.org/10.1038/s41588-020-00735-5)) adds functional priors estimated genome-wide.

The usual failure is an LD reference that does not match the GWAS sample: a reference panel from another ancestry, or a different imputation, creates false credible sets. Use in-sample LD where possible and run the SuSiE-RSS diagnostic that compares observed z-scores with those expected from the LD matrix.

### 3.2 Heritability and enrichment

LD score regression estimates SNP heritability and genetic correlation from summary statistics. **Stratified LDSC** partitions heritability by annotation, which is how cell-type-specific ATAC peaks or methylation regions are tested for enrichment (see the [chromatin](../chromatin-accessibility/) chapter).

### 3.3 Polygenic scores

A polygenic score is a weighted sum of dosages:

$$
\mathrm{PGS} = \sum_{i=1}^{M} \hat w_i \, x_i .
$$

> **Worked example.** Three SNPs with weights 0.10, −0.05 and 0.20 and an individual's dosages 2, 1 and 0.5: PGS $= 0.2 - 0.05 + 0.1 = 0.25$. On its own the number means nothing; it is compared with the distribution in an ancestry-matched reference sample and reported as a percentile or as a z-score.

The weights are not the raw GWAS betas: methods shrink them using LD.

| Method | Idea |
|---|---|
| Clumping and thresholding | Keep independent lead SNPs below a p-value cut-off |
| LDpred2 ([Privé et al. 2020](https://doi.org/10.1093/bioinformatics/btaa1029)) | Bayesian shrinkage with a point-normal prior |
| PRS-CS ([Ge et al. 2019](https://doi.org/10.1038/s41467-019-09718-5)) | Continuous shrinkage prior, no tuning set needed |
| SBayesRC ([Zheng et al. 2024](https://doi.org/10.1038/s41588-024-01704-y)) | Mixture prior with functional annotations |
| PRS-CSx ([Ruan et al. 2022](https://doi.org/10.1038/s41588-022-01054-7)) | Couples GWAS from several ancestries |

Accuracy falls with genetic distance from the training GWAS ([Martin et al. 2019](https://doi.org/10.1038/s41588-019-0379-x)). The PGS-hub benchmark ([2026](https://doi.org/10.1038/s41467-026-68599-7)) compared single- and multi-ancestry methods and found that no method wins everywhere and that combining ancestry-specific scores is a strong, simple option. Publish scores to the PGS Catalog ([Lambert et al. 2021](https://doi.org/10.1038/s41588-021-00783-5)) with the ancestry of the evaluation sample. Report discrimination (AUC, incremental $R^2$) *and* calibration; a clinical report needs absolute risk, not only a percentile.

### 3.4 Biobank scale

- **UK Biobank whole genomes** for about 490,000 participants ([2025](https://doi.org/10.1038/s41586-025-09272-9)).
- **All of Us** ([2024](https://doi.org/10.1038/s41586-023-06957-x)), with deliberately diverse recruitment.

At this scale the bottlenecks are I/O and memory, not statistics. Columnar or block formats (pgen, BGEN, Hail MatrixTables) and distributed engines (Hail on Spark) let a variant-level operation run in parallel across a cluster. Two-step methods such as REGENIE exist precisely because a full mixed model does not fit in memory at half a million samples.

### 3.5 Structural variants

Short-read SV calling relies on discordant pairs, split reads and depth, and each caller sees a different subset. A common design runs several callers (Manta, DELLY, GRIDSS, CNVnator) and merges calls supported by at least two with SURVIVOR; recall for insertions and SVs in repeats stays low.

Long reads change this:

- **Sniffles2** ([Smolka et al. 2024](https://doi.org/10.1038/s41587-023-02024-y)) calls SVs per sample and merges across a population.
- **1,019 long-read genomes** from 26 populations of the 1000 Genomes samples ([Schloissnig et al. 2025](https://doi.org/10.1038/s41586-025-09290-7)) and the **HGSVC3** haplotype-resolved assemblies ([Logsdon et al. 2025](https://doi.org/10.1038/s41586-025-09140-6)) are the current population SV references.
- To use those SVs in a short-read cohort, genotype them on a pangenome graph with PanGenie (see the [pangenome](../t2t-pangenome/) chapter).

### 3.6 Asian and Vietnamese reference data

| Resource | Content |
|---|---|
| GenomeAsia 100K ([2019](https://doi.org/10.1038/s41586-019-1793-z)) | Pilot of 1,739 genomes across Asia |
| SG10K ([Wu et al. 2019](https://doi.org/10.1016/j.cell.2019.11.017)) | Singapore Chinese, Malay and Indian genomes |
| Vietnamese Genetic Variation Database ([Le et al. 2019](https://doi.org/10.1002/humu.23835)) | Early Kinh Vietnamese WGS/WES |
| Southeast Asian panel ([Cengnata et al. 2024](https://doi.org/10.1038/s41525-024-00435-7)) | Native Southeast Asian imputation panel |
| **VN1K** ([Tran et al. 2026](https://doi.org/10.1038/s41467-026-75375-0)) | 1,011 Kinh Vietnamese genomes with a pangenome graph, multi-omics and phenotypes |

In the VN1K evaluation on Vietnamese array data, a merged VN1K + SG10K panel imputed best, and VN1K-based panels also improved HLA imputation over 1000 Genomes alone. For Vietnamese GWAS, impute with a merged panel and fine-map with in-sample LD rather than an East Asian proxy.

## 4. Future directions (2024–2026)

- **Rare-variant burden tests on WGS** at biobank scale, including non-coding regulatory units.
- **Pangenome-based association**: HPRC Release 2 reports improved trait association when variants are called against the pangenome *(preprint)*.
- **Multi-ancestry fine-mapping** (SuSiEx, MESuSiE) that shares causal variants across populations while allowing different LD.
- **Calibrated absolute-risk PGS** for diverse ancestries, with reporting standards.
- **Long-read population panels** that let short-read cohorts impute SVs and tandem repeats.

## 5. Bridge to the other chapters

Every functional assay in this guide becomes a quantitative trait: expression (eQTL), accessibility (caQTL), methylation (mQTL), splicing (sQTL). Colocalisation tests whether a GWAS signal and a QTL share a causal variant; the [bulk RNA-seq](../bulk-rnaseq/#5-bridge-to-statistical-genetics) and [chromatin](../chromatin-accessibility/) chapters give the details.
