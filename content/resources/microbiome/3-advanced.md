---
title: "3. Advanced"
linkTitle: "Advanced"
weight: 3
math: true
---

## 3.1 Differential abundance: methods and what a benchmark showed

Differential abundance (DA) asks which taxa differ between groups. The methods fall into three families: count models borrowed from RNA-seq (DESeq2 ([Love et al. 2014](https://doi.org/10.1186/s13059-014-0550-8)), edgeR), compositional methods that work with log-ratios, and linear models on transformed data.

- **ALDEx2** ([Fernandes et al. 2014](https://doi.org/10.1186/2049-2618-2-15)): draws Monte Carlo instances from a Dirichlet distribution of the counts (which handles sampling uncertainty and zeros), applies CLR, and tests each taxon.
- **ANCOM-BC2** ([Lin and Peddada 2024](https://doi.org/10.1038/s41592-023-02092-7)): estimates and corrects the sample-specific sampling fraction (bias) with a log-linear model, supports covariates, repeated measures and multiple groups.
- **MaAsLin2** ([Mallick et al. 2021](https://doi.org/10.1371/journal.pcbi.1009442)) and **MaAsLin 3** ([Nickols et al.](https://doi.org/10.1038/s41592-025-02923-9)): flexible multivariable linear models; MaAsLin 3 adds tests of presence–absence (prevalence) alongside abundance and compositional corrections. (The Nature Methods paper is listed by OpenAlex as 2026; an earlier version circulated as a bioRxiv preprint.)
- **LinDA** ([Zhou et al. 2022](https://doi.org/10.1186/s13059-022-02655-5)): linear models on log counts, with a bias correction from the mode of the coefficient distribution, which is fast and handles many covariates.

The key benchmark is [Nearing et al. (2022)](https://doi.org/10.1038/s41467-022-28034-z): 14 DA methods on 38 16S datasets with two groups. The methods identified drastically different numbers and sets of significant ASVs; the number of hits correlated with sample size, depth and community-level effect size; results depended on pre-processing; and ALDEx2 and ANCOM-II gave the most consistent results across studies. The authors recommend a consensus across several methods. Two practical lessons follow: do not pick the method that gives the most hits, and report whether a finding is shared by at least two methods from different families.

Benchmark caveat: the Nearing study used 16S datasets, and real data have no ground truth, so it measured agreement and false-positive behaviour, not recovery of true effects. Simulations favour whichever model generated the data.

**In code: three differential-abundance methods on the MiSeq ASV table.** These run on `ps_miseq.rds` from section 2.6, comparing Late with Early (R 4.3.3, ALDEx2 1.34.0, Maaslin2 1.16.0; each took under 10 s). One caution about the data: all 19 samples come from a single mouse, so they are repeated measures and not independent replicates; the p-values show the mechanics and the relative behaviour of the methods, not a biological result. In a real design, put the subject in the model (`random_effects` in MaAsLin2, `rand_formula` in ANCOM-BC2).

ALDEx2 (Dirichlet Monte Carlo instances, CLR, Welch t-test with BH correction):

```r
library(phyloseq); library(ALDEx2)
ps <- readRDS("ps_miseq.rds")                            # ASV table from section 2.6
ps <- filter_taxa(ps, function(x) sum(x > 0) >= 4, TRUE) # prevalence filter: seen in >= 4 of 19 samples
counts <- t(as(otu_table(ps), "matrix"))                 # ALDEx2 wants features in rows
cond <- as.character(sample_data(ps)$When)
set.seed(1)
ax <- aldex(counts, cond, mc.samples = 128, test = "t", effect = TRUE, denom = "all")
ax$taxon <- rownames(ax)
res <- ax[order(ax$we.eBH), c("taxon", "diff.btw", "effect", "we.ep", "we.eBH", "wi.eBH")]
head(res, 5)                                             # diff.btw: median CLR difference (Late - Early)
sum(ax$we.eBH < 0.05)                                    # number of ASVs significant at BH q < 0.05
```

Expected: 24 ASVs at BH q < 0.05 (Welch). The top hit, ASV61, has `diff.btw` = +7.9 (higher in Late, absent from every Early sample); the next ones are lower in Late (`diff.btw` about −6.1 to −6.7).

MaAsLin2 (total-sum scaling, log transform, linear model; the output folder `maaslin2_out/` holds all results):

```r
library(phyloseq); library(Maaslin2)
ps <- readRDS("ps_miseq.rds")
dat  <- as.data.frame(as(otu_table(ps), "matrix"))       # samples x ASVs, raw counts
meta <- data.frame(sample_data(ps))
fit <- Maaslin2(input_data = dat, input_metadata = meta, output = "maaslin2_out",
                fixed_effects = "When", reference = "When,Early",
                normalization = "TSS", transform = "LOG", analysis_method = "LM",
                min_prevalence = 0.2, max_significance = 0.05, plot_heatmap = FALSE, plot_scatter = FALSE)
subset(fit$results, qval < 0.05)[1:5, c("feature", "coef", "pval", "qval")]
nrow(subset(fit$results, qval < 0.05))
```

Expected: 59 ASVs at q < 0.05; the top hit is ASV43 (coefficient −2.31, lower in Late). Coefficients are on the natural-log scale of the proportion, so they are not comparable with ALDEx2's `diff.btw`. Then take the consensus recommended by [Nearing et al. (2022)](https://doi.org/10.1038/s41467-022-28034-z); this block continues the same R session as the two above:

```r
# Consensus: keep ASVs called by both methods (different families, section 3.1)
both <- intersect(ax$taxon[ax$we.eBH < 0.05], subset(fit$results, qval < 0.05)$feature)
length(both)
as.data.frame(tax_table(ps))[both, c("Family", "Genus")][1:5, ]
```

Expected: 24, that is, every ALDEx2 hit is also a MaAsLin2 hit, while MaAsLin2 alone adds 35 more. The method with more hits is not the better method (section 3.1); the consensus set is the one to report.

ANCOM-BC2 (sampling-fraction bias correction, structural zeros). **Not executed here:** ANCOMBC 2.4.0 could not be installed in the test environment (its dependencies need a newer R and a long compile); the argument names and the result columns (`taxon`, `lfc_`, `se_`, `W_`, `p_`, `q_`, `diff_` plus the name of the coefficient) were checked against the package source, but the numbers were not.

```r
library(phyloseq); library(ANCOMBC)
ps <- readRDS("ps_miseq.rds")
set.seed(1)
out <- ancombc2(data = ps, fix_formula = "When", group = "When", p_adj_method = "BH",
                prv_cut = 0.2, lib_cut = 0, struc_zero = TRUE, neg_lb = TRUE, alpha = 0.05,
                global = FALSE, n_cl = 1, verbose = FALSE)
res <- out$res                                           # one row per taxon: lfc_, se_, W_, p_, q_, diff_
sig <- res[res$diff_WhenLate, c("taxon", "lfc_WhenLate", "q_WhenLate")]
nrow(sig); head(sig[order(sig$q_WhenLate), ], 5)         # lfc: log fold change Late vs Early
```

## 3.2 Worked example: Aitchison geometry

> **Worked example: Aitchison distance.** The Euclidean distance between CLR-transformed compositions is the Aitchison distance. Using the before and after compositions of section 1.3, CLR vectors are (0, 0, 0, 0) and (1.727, −0.576, −0.576, −0.576). The distance is $\sqrt{1.727^2 + 3 \times 0.576^2} = \sqrt{2.983 + 0.995} = 1.994$. Because $\ln 10 = 2.303$, this is $\ln 10 \times \sqrt{3}/2 \approx 1.994$: the distance depends only on the log-ratio of A to the others and does not change if every count is multiplied by a constant (scale invariance).

Aitchison distance followed by PERMANOVA or PCA is a standard compositional alternative to Bray–Curtis, with the zero problem inherited from the log.

**In code: Aitchison distance in vegan.** The `aitchison` method of `vegan::vegdist` adds a pseudocount, takes the CLR and computes Euclidean distance, exactly the construction of the worked example above. The second line of output checks it against `dist()` on CLR vectors computed by hand (R 4.3.3, vegan 2.6-4, on the section 2.6 object).

```r
library(phyloseq); library(vegan)
ps <- readRDS("ps_miseq.rds")
X <- as(otu_table(ps), "matrix"); meta <- data.frame(sample_data(ps))
da <- vegdist(X, method = "aitchison", pseudocount = 1)  # CLR after adding 1 to every count
# identical, written out: Euclidean distance between CLR vectors
clr <- function(m) { l <- log(m + 1); l - rowMeans(l) }
max(abs(as.matrix(da) - as.matrix(dist(clr(X)))))        # should be ~0
set.seed(1); adonis2(da ~ When, data = meta, permutations = 999)
```

Expected: a maximum difference of 0 (zero to rounding error), and PERMANOVA on Aitchison distance with $R^2 = 0.329$, pseudo-$F$ = 8.33, $p = 0.001$ (999 permutations, so $p$ cannot be below 0.001).

## 3.3 PERMANOVA and the dispersion caveat

PERMANOVA ([Anderson 2001](https://doi.org/10.1111/j.1442-9993.2001.01070.pp.x)) tests whether group centroids differ in the space defined by any distance. With $N$ samples, $a$ groups, total sum of squares $SS_T = \frac{1}{N}\sum_{i<j} d_{ij}^2$ and within-group $SS_W = \sum_g \frac{1}{n_g}\sum_{i<j \in g} d_{ij}^2$:

$$
F = \frac{SS_A/(a-1)}{SS_W/(N-a)}, \qquad SS_A = SS_T - SS_W .
$$

Significance comes from permuting group labels, not from an F table.

> **Worked example: a pseudo-F.** Six samples in two groups of three. Coordinates (illustrative, Euclidean distance): group 1 = (1, 1), (2, 1), (1.5, 2); group 2 = (4, 4), (5, 4), (4.5, 5).
> Squared distances inside group 1: 1, 1.25, 1.25 (sum 3.5); likewise 3.5 in group 2. $SS_W = 3.5/3 + 3.5/3 = 2.333$.
> Sum of all 15 squared pairwise distances = 176, so $SS_T = 176/6 = 29.333$; $SS_A = 29.333 - 2.333 = 27.0$.
> $F = (27.0/1)/(2.333/4) = 46.29$.
> Permutation: there are $\binom{6}{3} = 20$ ways to split the six samples into two labelled groups. Only the observed split and its mirror image give $F \ge 46.29$, so $p = 2/20 = 0.10$. With six samples no result can have $p$ below 0.1, which is why PERMANOVA needs enough samples for the permutation distribution to be fine-grained.

**The dispersion caveat.** PERMANOVA is sensitive to differences in spread (dispersion) as well as in centroid, particularly with unbalanced groups ([Anderson 2006](https://doi.org/10.1111/j.1541-0420.2005.00440.x); [Warton et al. 2012](https://doi.org/10.1111/j.2041-210X.2011.00127.x) for the mean–variance dependence of count data). A significant PERMANOVA therefore does not by itself show that the group *centres* differ. The remedy is `betadisper`: compute each sample's distance to its group centroid and test the groups' mean distances by ANOVA and permutation.

> **Worked example: equal centroids, unequal spread.** One-dimensional values: group A = 4.8, 5.0, 5.2; group B = 1, 5, 9. Both centroids are 5.0, so $SS_A = 0$ and the pseudo-F is 0: balanced PERMANOVA is blind here. But the mean distance to centroid is 0.133 for A and 2.667 for B, a twenty-fold difference that `betadisper` is built to detect. With unbalanced groups or a slight centroid difference the same spread difference can produce a spurious significant PERMANOVA. Always report both tests and plot an ordination with per-group ellipses. Fig. 18.3 draws both examples.

{{< figure src="images/guide/g18_permanova.png" caption="**Fig. 18.3 | PERMANOVA and its dispersion caveat.** Worked examples of this section. **a**, Six samples in two groups of three (crosses, group centroids). **b**, Exact permutation distribution: pseudo-*F* for all 20 labelled splits of the six samples; only the observed split and its mirror reach *F* = 46.29, so *P* = 0.10, the smallest value possible with six samples. **c**, Two groups with the same centroid (5.0) but a twenty-fold difference in mean distance to the centroid: PERMANOVA sees no difference in location, betadisper detects the difference in spread. Values computed from the example." >}}

**In code: PERMANOVA and betadisper in vegan.** The same Late versus Early contrast on Bray–Curtis distance after rarefying once to the smallest depth (2,519 reads; vegan warns that the smallest count is 2, which only says that DADA2 left no singletons). The seed fixes the rarefaction and the permutations.

```r
library(phyloseq); library(vegan)
ps <- readRDS("ps_miseq.rds")
X <- as(otu_table(ps), "matrix"); meta <- data.frame(sample_data(ps))
set.seed(1)
Xr <- rrarefy(X, min(rowSums(X)))                      # rarefy once to the smallest depth (2,519)
bc <- vegdist(Xr, method = "bray")
adonis2(bc ~ When, data = meta, permutations = 9999)   # PERMANOVA: centroid (and spread) differences
bd <- betadisper(bc, meta$When)                        # distance of each sample to its group centroid
permutest(bd, permutations = 9999)                     # test of equal dispersion
tapply(bd$distances, meta$When, mean)                  # mean distance to centroid per group
plot(bd, ellipse = TRUE, hull = FALSE)                 # ordination with per-group ellipses
```

Expected (seed 1): PERMANOVA $R^2 = 0.417$, pseudo-$F$ = 12.16, $p = 10^{-4}$ (the smallest value 9,999 permutations can give); `betadisper` $F$ = 9.01, $p = 0.0066$, with mean distance to centroid 0.227 in Early and 0.157 in Late. This is the situation of the dispersion caveat: the groups differ in centre (the PCoA of section 2.6 separates them on axis 1, 47.7% of variance, and the Aitchison PERMANOVA agrees) *and* in spread, so the PERMANOVA statistic alone would overstate a pure shift of the centroid. Report both tests, as the text above advises. With 19 samples from one animal, the permutation test also treats time points as exchangeable, which they are not; restrict permutations (`how()` in the permute package) when samples are serial.

## 3.4 Strain-level and genome-resolved analysis

Species hide strains that differ in gene content (toxins, antibiotic-resistance genes, glycan utilisation). Genome-resolved analysis (MAGs) captures gene content absent from references; marker-SNV methods (StrainPhlAn) track haplotypes; population-microdiversity methods (inStrain) use the within-sample spread of SNV frequencies to define shared strains. Long reads (PacBio HiFi and Nanopore) improve assembly contiguity of MAGs and resolve repeats and mobile elements; hybrid assembly still helps for low-abundance members. The reference catalogues of [Pasolli et al. (2019)](https://doi.org/10.1016/j.cell.2019.01.001) and [Almeida et al. (2021)](https://doi.org/10.1038/s41587-020-0603-3) show how many species in the human gut lack cultured representatives, which is why MAG recovery is part of a standard shotgun project and not an optional extra.

Full-length 16S amplicons with unique molecular identifiers on PacBio or Nanopore ([Karst et al. 2021](https://doi.org/10.1038/s41592-020-01041-y)) reach near-error-free sequences, giving species-level resolution at amplicon cost.

## 3.5 Batch effects and multi-cohort analysis

Technical variation (DNA extraction kit, primer set, sequencing run, storage) is usually larger than the effect of a disease. Host variables confound many case–control gut studies ([Vujkovic-Cvijin et al. 2020](https://doi.org/10.1038/s41586-020-2881-9)): medication, diet, transit time and age change the microbiome, and cases differ from controls on them.

[Gibbons et al. (2018)](https://doi.org/10.1371/journal.pcbi.1006102) compared batch-correction methods for case–control studies, and introduced percentile normalisation: convert each case value to its percentile among that study's controls before pooling. The method is model-free and works when every study has controls. For meta-analysis across cohorts, the common alternatives are: (i) per-cohort association followed by meta-analysis of the effect sizes (the design of the colorectal cancer meta-analysis of [Wirbel et al. 2019](https://doi.org/10.1038/s41591-019-0406-6), which pooled fecal metagenomes from several cohorts); (ii) pooled regression with cohort as a covariate or random effect; (iii) ComBat-style correction (use with caution when the batch is confounded with the outcome). Never correct a batch that is perfectly confounded with the outcome: the data cannot separate them, and no software will.

## 3.6 Host genetics and the microbiome: the bridge to GWAS

The microbiome is partly heritable, and host genotype can be treated as a predictor of microbial traits. **Microbiome GWAS (mbGWAS)** or **microbial QTL (mbQTL)** analysis tests each host SNP against each taxon or pathway abundance. The statistics are those of GWAS with three extra problems: the phenotype is compositional and zero-inflated, the multiple-testing burden multiplies (SNPs × taxa), and the environment (diet, antibiotics, household) contributes more than genotype for most taxa.

Landmarks, all with distinct designs:
- [Bonder et al. (2016)](https://doi.org/10.1038/ng.3663): an early study of host genetic effects on gut microbiome features.
- [Kurilshikov et al. (2021)](https://doi.org/10.1038/s41588-020-00763-1), MiBioGen: 18,340 individuals in 24 cohorts with 16S data; 31 loci at genome-wide significance (P < 5 × 10<sup>−8</sup>), of which the lactase (*LCT*) locus, with *Bifidobacterium*, was study-wide significant and age dependent; the abundance of only 9 of 410 genera exceeded 95% prevalence, illustrating heterogeneity across cohorts.
- [Rühlemann et al. (2021)](https://doi.org/10.1038/s41588-020-00747-1): a GWAS in 8,956 German individuals identifying an effect of ABO histo-blood groups on the gut microbiome.
- [Lopera-Maya et al. (2022)](https://doi.org/10.1038/s41588-021-00992-y): the Dutch Microbiome Project, 7,738 participants, on the effect of host genetics on the gut microbiome.
- [Qin et al. (2022)](https://doi.org/10.1038/s41588-021-00991-z): host genetics and diet together in a single Chinese population.
- [Sanna et al. (2019)](https://doi.org/10.1038/s41588-019-0350-x): Mendelian randomisation of gut microbiome, short-chain fatty acids and metabolic disease.

Mendelian randomisation (MR) uses host genotypes as instruments for a microbial trait to ask whether it causally affects disease. Instruments are weak (few loci, small effects), and instrument SNPs often act through diet-related genes (such as lactase persistence), which violates exclusion if diet affects disease directly. Treat microbiome MR as hypothesis-generating.

## 3.7 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Rarefaction + non-parametric tests (Wilcoxon, Kruskal–Wallis) | After subsampling, depth no longer matters | Alpha diversity comparisons | QIIME 2, vegan | Loses data; rank tests assume independence |
| PERMANOVA on a distance matrix | Exchangeability of samples under the null | Beta-diversity differences between groups | vegan `adonis2`, QIIME 2 | Confounds location and dispersion; needs betadisper |
| Count GLM (negative binomial) | Counts are overdispersed and depth is an offset | Differential abundance when normalised well | DESeq2, edgeR | Not compositional; inflated false positives with strong shifts of a few taxa |
| CLR + linear model | Log-ratios are approximately Gaussian | Association with covariates | MaAsLin2, LinDA | Zero handling; CLR of one taxon is not absolute |
| Monte Carlo Dirichlet + CLR | Counts carry sampling uncertainty | Group comparisons with small samples | ALDEx2 | Conservative; limited covariate support |
| Log-linear with sampling-fraction correction | Most taxa are not differential, or bias can be estimated | Differential abundance with covariates, multiple groups, repeated measures | ANCOM-BC2 | Slow in big data; structural zeros must be handled |
| Linear mixed model | Random effects capture repeated measures or cohorts | Longitudinal and multi-cohort data | MaAsLin 3, lme4 | Variance components unstable with few groups |
| Marker/reference-based profiling | Reads match the reference | Taxonomic and functional profiles | MetaPhlAn 4, HUMAnN 3, mOTUs3, Kraken2/Bracken | Unknown taxa are invisible or misassigned |
| Assembly + binning | Reads from one genome share composition and coverage | New genomes, gene content | MEGAHIT, metaSPAdes, MetaBAT2, CheckM2 | Strain mixtures, low coverage |
| mbQTL / mbGWAS | Linear additive host effect on a transformed trait | Host genetic control of microbial traits | PLINK2, REGENIE, MaAsLin-style covariates | Environment and cohort heterogeneity; weak MR instruments |

**Which to choose.** For community-level comparisons: rarefy to a fixed depth, report Shannon and Faith PD, test beta diversity with Bray–Curtis or Aitchison distance by PERMANOVA *and* betadisper. For taxon-level inference: run at least two methods from different families (for example ALDEx2 or ANCOM-BC2 plus MaAsLin2 or LinDA), keep only taxa that agree, and adjust for depth, batch and medication in the model. For longitudinal or multi-cohort designs: a mixed model with a random intercept per subject or cohort, or per-cohort estimates meta-analysed. For translation: confirm top hits in an independent cohort before any claim.
