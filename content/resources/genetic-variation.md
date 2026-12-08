---
title: "1. Human genetic variation"
linkTitle: "1. Genetic variation"
weight: 1
math: true
---

From a blood sample to genotypes, from genotypes to association, and from association to causal variants, heritability and polygenic scores. This is the flagship chapter of the guide. The beginner part assumes only basic statistics; the advanced part is written for someone who already runs GWAS.

{{< figure src="images/guide/g1_genotyping.jpg" caption="**Fig. 1.1 | Three ways to genotype the same DNA sample.** Genomic DNA from one blood sample (left) can be read in three ways. **a**, A SNP array reads about 700,000 preselected sites from the fluorescence of allele-specific probes. **b**, Short-read whole-genome sequencing (WGS; 30×) reads ~400-bp fragments as 150-bp paired-end reads aligned to a reference genome, and calls SNVs and small indels genome-wide. **c**, Long-read WGS (Oxford Nanopore or PacBio HiFi) reads molecules of 15–100 kb, so single reads span structural variants and carry phase and methylation. Created in BioRender." >}}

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
| Short-read WGS (30×) | All accessible SNVs and indels; SVs only partly | Medium | Clinical genomes, biobanks |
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
- **BGEN** stores genotype probabilities compactly; it is the UK Biobank imputation format.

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

**Choosing a panel.** Accuracy depends on how many reference haplotypes share the target's ancestry, more than on the total size of the panel. For rare variants, ancestry match is decisive. Merging a population-specific panel with a large global one usually beats either alone (Section 3.9).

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
| REGENIE ([Mbatchou et al. 2021](https://doi.org/10.1038/s41588-021-00870-7)) | Step 1: whole-genome ridge regression gives leave-one-chromosome-out predictions; step 2: per-variant tests with Firth correction for rare binary traits | Biobank scale, many traits, related samples |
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

## 3. Advanced

### 3.1 From loci to independent signals

A locus can hold more than one association. **Clumping** (PLINK `--clump`, for example $r^2 < 0.1$ within 250 kb) keeps the most significant SNP and removes those in LD with it; it is a heuristic. **Conditional analysis** asks whether a second SNP is still associated after adjusting for the first; GCTA-COJO ([Yang et al. 2012](https://doi.org/10.1038/ng.2213)) does this from summary statistics and an LD reference. Both depend on the LD reference matching the GWAS sample.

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

**Evaluating a score.** Report incremental $R^2$ (or liability-scale $R^2$ for disease) over a covariate-only model, AUC, the odds ratio per standard deviation, and **calibration**: whether predicted absolute risk matches observed risk in each stratum. Evaluate in samples that played no part in training or tuning.

**Portability.** Accuracy falls with genetic distance from the training GWAS ([Martin et al. 2019](https://doi.org/10.1038/s41588-019-0379-x)), because LD, allele frequencies and sometimes effect sizes differ. The PGS-hub benchmark ([Chen et al. 2026](https://doi.org/10.1038/s41467-026-68599-7)) compared single- and multi-ancestry methods and found that no method wins everywhere, and that combining ancestry-specific scores is a strong, simple option. Publish scores to the PGS Catalog ([Lambert et al. 2021](https://doi.org/10.1038/s41588-021-00783-5)) with the ancestry of the evaluation sample.

### 3.7 Biobank scale

- **UK Biobank whole genomes** for 490,640 participants ([UK Biobank WGS Consortium 2025](https://doi.org/10.1038/s41586-025-09272-9)).
- **All of Us** ([2024](https://doi.org/10.1038/s41586-023-06957-x)), with deliberately diverse recruitment.

At this scale the bottlenecks are I/O and memory, not statistics. Columnar or block formats (pgen, BGEN, Hail MatrixTables) and distributed engines (Hail on Spark) run variant-level operations in parallel across a cluster. Two-step methods such as REGENIE exist because a full mixed model does not fit in memory at half a million samples.

### 3.8 Structural variants

{{< figure src="images/guide/g1_sv_types.png" caption="**Fig. 1.9 | Classes of structural variant and the evidence for each.** Deletion, tandem duplication, inversion, insertion and translocation, each drawn as reference and sample haplotypes, with the signature it leaves in short-read data (discordant read pairs, split reads, read depth, soft-clipping) and the way a single long read reveals it. Schematic." >}}

Short-read SV callers each use part of the evidence in Fig. 1.9 (discordant pairs, split reads, depth), so each sees a different subset. A common design runs several callers (Manta, DELLY, GRIDSS, CNVnator) and merges calls supported by at least two with SURVIVOR. Recall stays low for insertions longer than the read and for SVs in repeats.

Long reads change this:

- **Sniffles2** ([Smolka et al. 2024](https://doi.org/10.1038/s41587-023-02024-y)) calls SVs per sample and merges across a population, including mosaic SVs.
- **1,019 long-read genomes** from 26 populations ([Schloissnig et al. 2025](https://doi.org/10.1038/s41586-025-09290-7)) and the HGSVC3 near-complete assemblies ([Logsdon et al. 2025](https://doi.org/10.1038/s41586-025-09140-6)) are the current population SV references.
- To use those SVs in a short-read cohort, genotype them on a pangenome graph with PanGenie (see [pangenomes](../t2t-pangenome/)).

### 3.9 Asian and Vietnamese reference data

| Resource | Content |
|---|---|
| GenomeAsia 100K ([2019](https://doi.org/10.1038/s41586-019-1793-z)) | Pilot of 1,739 genomes across Asia |
| SG10K ([Wu et al. 2019](https://doi.org/10.1016/j.cell.2019.09.019)) | Singapore Chinese, Malay and Indian genomes |
| Vietnamese Genetic Variation Database ([Le et al. 2019](https://doi.org/10.1002/humu.23835)) | Early Kinh Vietnamese WGS and WES |
| Southeast Asian panel ([Cengnata et al. 2024](https://doi.org/10.1038/s41525-024-00435-7)) | Imputation panel for native Southeast Asians |
| **VN1K** ([Tran et al. 2026](https://doi.org/10.1038/s41467-026-75375-0)) | 1,011 Kinh Vietnamese genomes with a pangenome graph, multi-omics and phenotypes |

In the VN1K evaluation on Vietnamese array data, a merged VN1K + SG10K panel imputed best, and VN1K-based panels also improved HLA imputation over 1000 Genomes alone. For Vietnamese GWAS, impute with a merged panel and fine-map with in-sample LD rather than an East Asian proxy.

## 4. Future directions (2024–2026)

- **Rare-variant tests on WGS** at biobank scale, extended to non-coding regulatory units.
- **Pangenome-based association**: HPRC Release 2 reports improved association when variants are called against the pangenome *(preprint)*.
- **Multi-ancestry fine-mapping** (SuSiEx, MESuSiE) that shares causal variants across populations while allowing different LD.
- **Calibrated absolute-risk PGS** for diverse ancestries, with reporting standards.
- **Long-read population panels** that let short-read cohorts impute SVs and tandem repeats.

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
