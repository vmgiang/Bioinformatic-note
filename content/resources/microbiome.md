---
title: "18. Microbiome and metagenomics"
linkTitle: "18. Microbiome"
weight: 18
math: true
---

Counting the microbes in a sample from DNA or RNA, and why every number is a proportion that must be analysed as one.

## 1. Beginner

### 1.1 What is measured

A **microbiome** study asks which microbes are in a sample (stool, skin, soil, water, a swab) and how many of each. Three sequencing designs answer different questions.

| Design | What is sequenced | Answers | Resolution | Cost | Main weakness |
|---|---|---|---|---|---|
| Amplicon (16S rRNA gene for bacteria and archaea; ITS for fungi; 18S for eukaryotes) | One PCR-amplified marker gene | Who is there | Genus, sometimes species | Low | PCR bias, no function, no strains, 16S copy number varies between species |
| Shotgun metagenomics | All DNA, randomly fragmented | Who is there and what genes they carry | Species, strains, genes, genomes | Medium to high | Host DNA, depth, reference bias |
| Metatranscriptomics | RNA (usually rRNA-depleted) | Which genes are being expressed | Genes, pathways | High | RNA instability, needs matched DNA to interpret |

The word "abundance" hides a trap. A sequencer returns a fixed number of reads per sample, whatever the amount of DNA loaded. So the data are **relative abundances** (proportions that sum to 1), not counts of cells. Section 1.3 shows what that does to interpretation, and sections 3.1 to 3.3 show how the field has responded.

### 1.2 Vocabulary and data resources

- **OTU** (operational taxonomic unit): reads clustered at a fixed identity, classically 97%, into a pseudo-species.
- **ASV** (amplicon sequence variant), also called ESV or zOTU: an exact sequence inferred after modelling sequencing error. ASVs are reproducible across studies; OTUs depend on the dataset. [Callahan et al. 2017](https://doi.org/10.1038/ismej.2017.119) argued that exact sequence variants should replace OTUs.
- **Taxonomic reference**: [SILVA](https://doi.org/10.1093/nar/gks1219) (rRNA genes, the common choice for 16S), UNITE for fungal ITS ([Nilsson et al. 2019](https://doi.org/10.1093/nar/gky1022)), and the **GTDB** ([Parks et al. 2022](https://doi.org/10.1093/nar/gkab776)), a genome-based taxonomy normalised by phylogeny that renames many classical groups. Mixing databases changes taxon names, so the reference and release belong in the methods.
- **MAG** (metagenome-assembled genome): a genome reconstructed by assembling shotgun reads and grouping contigs ("binning"). **SGB** (species-level genome bin): a cluster of genomes at about species level used by MetaPhlAn.
- **Feature table**: samples × taxa (or genes) matrix. **Metadata**: one row per sample (host, diet, batch, extraction kit, sequencing run).

Files: FASTQ → feature table (BIOM, TSV) → phylogeny (Newick) for ASV-based trees → metadata TSV. Public archives are ENA/SRA; MGnify and curated resources such as [Pasolli et al. 2019](https://doi.org/10.1016/j.cell.2019.01.001) (over 150,000 genomes from metagenomes) and the [Unified Human Gastrointestinal Genome catalogue](https://doi.org/10.1038/s41587-020-0603-3) (204,938 genomes) supply reference genomes.

### 1.3 Worked example: why proportions mislead (compositionality and CLR)

Four taxa, each at $10^9$ cells per gram. Taxon A then grows ten-fold; B, C and D do not change (illustrative numbers).

| | A | B | C | D |
|---|---|---|---|---|
| Absolute, before | $10^9$ | $10^9$ | $10^9$ | $10^9$ |
| Absolute, after | $10^{10}$ | $10^9$ | $10^9$ | $10^9$ |
| Relative, before | 0.25 | 0.25 | 0.25 | 0.25 |
| Relative, after | 10/13 = 0.769 | 1/13 = 0.077 | 0.077 | 0.077 |

> **Worked example: the centred log-ratio (CLR).** At depth 10,000 the expected counts are 2,500 each before, and 7,692, 769, 769, 769 after. Naive reading: B, C and D fell by a factor 3.25, although none changed. The CLR of a composition $x = (x_1,\dots,x_D)$ is
>
> $$\mathrm{clr}(x)_i = \ln x_i - \frac{1}{D}\sum_{j=1}^{D}\ln x_j .$$
>
> Before: all four counts are equal, so every CLR value is 0. After: $\ln$ counts are 8.948, 6.645, 6.645, 6.645 with mean 7.221, so CLR = +1.727 for A and −0.576 for each of B, C, D. The *difference* in CLR between A and B is $1.727 - (-0.576) = 2.303 = \ln 10$: the ratio A/B recovers the true ten-fold change. The CLR of B is still negative, because the geometric-mean denominator is dragged up by A. Only log-ratios between taxa are safe; a single taxon's relative abundance, or its CLR, is not an absolute quantity.

{{< figure src="images/guide/g18_composition.png" caption="**Fig. 18.1 | Relative abundances mislead when one taxon changes.** Worked example of this section: four taxa at 10⁹ cells per gram; taxon A grows ten-fold and B, C and D do not change. **a**, Absolute abundance (log scale). **b**, Relative abundance: B, C and D appear to fall from 0.25 to 0.077. **c**, Centred log-ratio (CLR) of the expected counts at depth 10,000: the difference between A and any other taxon is ln 10, but each CLR value is relative to the geometric mean, so B, C and D are negative although unchanged. Values computed from the example." >}}

Fig. 18.1 shows the three views side by side. This is the heart of **compositional data analysis** ([Gloor et al. 2017](https://doi.org/10.3389/fmicb.2017.02224)): the sum constraint forces negative correlations between taxa and makes any one taxon's change depend on all the others. Methods that ignore it (plain Pearson correlation of proportions, t-tests on relative abundance) produce false positives. Zeros are the practical problem: $\ln 0$ is undefined, so a pseudocount, a model-based imputation or a zero-aware method is needed.

### 1.4 Worked example: alpha diversity

**Alpha diversity** summarises one sample. Counts for four taxa: 50, 30, 15, 5 (total 100), so $p = (0.50, 0.30, 0.15, 0.05)$.

> **Worked example: Shannon, Simpson and effective number.**
> Observed richness = 4.
> Shannon: $H = -\sum p_i \ln p_i = 0.3466 + 0.3612 + 0.2846 + 0.1498 = 1.142$ nats.
> Effective number of taxa: $e^{H} = 3.13$ (the number of equally abundant taxa that would give the same $H$).
> Simpson index: $D = \sum p_i^2 = 0.25 + 0.09 + 0.0225 + 0.0025 = 0.365$; Gini–Simpson $1 - D = 0.635$; inverse Simpson $1/D = 2.74$.
> For comparison, an even community of four taxa has $H = \ln 4 = 1.386$, $1-D = 0.75$.

Richness counts presence, Shannon weights by evenness with moderate emphasis on rare taxa, and Simpson emphasises the dominant ones. Because raw read depth changes how many rare taxa are seen (section 2.3), report more than one metric.

**Faith's phylogenetic diversity** ([Faith 1992](https://doi.org/10.1016/0006-3207%2892%2991201-3)) is the total branch length of the tree spanning the taxa in a sample, so two closely related taxa add less diversity than two distant ones.

> **Worked example: Faith's PD.** A tree has an internal node n1 joining A and B, and n2 joining C and D. Branch lengths: root–n1 = 0.5, root–n2 = 0.5, n1–A = 1, n1–B = 1, n2–C = 1, n2–D = 2. A sample containing A, B, C spans A (1) + B (1) + n1 (0.5) + C (1) + n2 (0.5) = 4.0. A sample containing only C and D spans 1 + 2 + 0.5 = 3.5. A sample containing A and B only spans 1 + 1 + 0.5 = 2.5, less than A and C (1 + 1 + 0.5 + 0.5 = 3.0), although both pairs have richness 2.

### 1.5 Worked example: beta diversity

**Beta diversity** compares two samples.

> **Worked example: Bray–Curtis.** Sample 1 = (50, 30, 15, 5, 0) and sample 2 = (20, 30, 10, 0, 40) over five taxa, each summing to 100. Shared abundance = sum of element-wise minima = 20 + 30 + 10 + 0 + 0 = 60.
> $$BC = 1 - \frac{2 \sum_i \min(x_i, y_i)}{\sum_i x_i + \sum_i y_i} = 1 - \frac{2 \times 60}{200} = 0.40 .$$
> 0 means identical, 1 means no shared taxa. Bray–Curtis is not a true metric (it breaks the triangle inequality) but is the field standard.

**UniFrac** ([Lozupone and Knight 2005](https://doi.org/10.1128/AEM.71.12.8228-8235.2005)) uses the tree: it is the fraction of branch length that is unique to one sample. The **weighted** version ([Lozupone et al. 2007](https://doi.org/10.1128/AEM.01996-06)) also weights each branch by abundance difference.

> **Worked example: UniFrac on the tree of section 1.4.** Sample 1 contains A, B, C and sample 2 contains C, D. Total branch length of the union = 6.0; shared branches = C (1) + n2 (0.5) = 1.5. Unique branch length = 6.0 − 1.5 = 4.5.
> Unweighted UniFrac = 4.5 / 6.0 = 0.75.
> Weighted (normalised): sample 1 has abundances A 0.5, B 0.3, C 0.2, D 0; sample 2 has C 0.4, D 0.6. The raw sum $\sum_i b_i |p_{1i} - p_{2i}|$ over branches is 0.4 (n1) + 0.4 (n2) + 0.5 (A) + 0.3 (B) + 0.2 (C) + 1.2 (D) = 3.0. Normalising by $\sum_j d_j (p_{1j} + p_{2j}) = 3.6$ (with root-to-tip distances 1.5, 1.5, 1.5, 2.5) gives 0.833.

{{< figure src="images/guide/g18_unifrac.png" caption="**Fig. 18.2 | Phylogenetic diversity and UniFrac on a four-taxon tree.** Tree of the worked examples (branch lengths shown). Sample 1 contains A, B and C; sample 2 contains C and D. Branches leading only to sample 1 taxa are blue, only to sample 2 taxa orange, and to both purple. Faith PD is the total length of the branches a sample spans; unweighted UniFrac is the unique branch length divided by the total branch length of the union. Schematic with computed values." >}}

The branches behind these numbers are coloured in Fig. 18.2. Unweighted metrics (Jaccard, unweighted UniFrac) are sensitive to rare taxa and to depth; weighted metrics are dominated by abundant taxa. They often answer different biological questions.

## 2. Intermediate: the workflow

### 2.1 Amplicon and shotgun pipelines

| Step | Tool | Why | Pitfall |
|---|---|---|---|
| Primer/adapter removal, quality filter | cutadapt, DADA2 `filterAndTrim` | Marker-gene reads must start at the primer | Overlap of paired reads must survive truncation |
| ASV inference | DADA2 ([Callahan et al. 2016](https://doi.org/10.1038/nmeth.3869)), Deblur, via QIIME 2 ([Caporaso et al. 2010](https://doi.org/10.1038/nmeth.f.303) describes the original QIIME) | Learns a run-specific error model; exact variants | Run each sequencing run separately, then merge |
| Chimera removal | DADA2 `removeBimeraDenovo` | PCR chimeras look like new taxa | |
| Taxonomy | Naive Bayes or exact-match classifier against SILVA, UNITE or GTDB | Names the ASVs | Database version changes names |
| Tree, filtering | MAFFT + FastTree/IQ-TREE; prevalence filter | Needed for Faith PD, UniFrac | Filter by prevalence, not by total abundance alone |
| Host removal (shotgun) | Bowtie2/minimap2 to human reference | Privacy and efficiency; stool is mostly microbial, tissue and saliva are not | Use a current reference, including the T2T genome ([Chapter 2](../t2t-pangenome/)) |
| Taxonomic profiling | Kraken2 + Bracken, MetaPhlAn 4, mOTUs3 | Species-level relative abundance | Different references give different answers |
| Functional profiling | HUMAnN 3 | Gene-family and pathway abundance, stratified by species | Depends on the database of pangenomes |
| Assembly and binning | MEGAHIT, metaSPAdes, MetaBAT2 | Recovers new genomes | Strain mixtures fragment assemblies |
| Genome quality, taxonomy | CheckM2, GTDB-Tk | Completeness and contamination; placement | See 2.2 |
| Strain tracking | StrainPhlAn, inStrain | Transmission, within-host evolution | Needs coverage |

### 2.2 Choosing a profiler and recovering genomes

- **Kraken2** ([Wood et al. 2019](https://doi.org/10.1186/s13059-019-1891-0)) assigns each read by matching k-mers to the lowest common ancestor in a database; it is fast but the output is read assignment, not abundance of organisms. **Bracken** ([Lu et al. 2017](https://doi.org/10.7717/peerj-cs.104)) redistributes reads from higher ranks to estimate species abundance.
- **MetaPhlAn 4** ([Blanco-Míguez et al. 2023](https://doi.org/10.1038/s41587-023-01688-w)) maps reads to clade-specific marker genes and includes species-level genome bins that have no cultured representative; it reports relative abundance of cells and is fast and conservative. **mOTUs3** ([Ruscheweyh et al. 2022](https://doi.org/10.1186/s40168-022-01410-z)) uses single-copy marker genes and likewise adds uncharacterised genomes.
- **HUMAnN 3**, part of bioBakery 3 ([Beghini et al. 2021](https://doi.org/10.7554/eLife.65088)), maps reads first to species pangenomes and then to a protein database, reporting gene families and pathways in total and stratified by species.

Rule of thumb: k-mer classifiers with a large database find more taxa but include more false positives at low abundance; marker-gene profilers are more precise but see only what their references contain. Use the same tool and database for every sample in a study, and filter on prevalence and abundance.

**Genome recovery.** Assemble each sample (or co-assemble) with MEGAHIT ([Li et al. 2015](https://doi.org/10.1093/bioinformatics/btv033)) or metaSPAdes ([Nurk et al. 2017](https://doi.org/10.1101/gr.213959.116)), map reads back to get per-contig coverage across samples, and bin contigs by tetranucleotide frequency and coverage with MetaBAT2 ([Kang et al. 2019](https://doi.org/10.7717/peerj.7359)). Assess each bin with CheckM2 ([Chklovski et al. 2023](https://doi.org/10.1038/s41592-023-01940-w)) and classify it with GTDB-Tk ([Chaumeil et al. 2022](https://doi.org/10.1093/bioinformatics/btac672)). The community standard for reporting is MIMAG ([Bowers et al. 2017](https://doi.org/10.1038/nbt.3893)), which defines high-quality drafts by high completeness and very low contamination (together with the presence of rRNA and tRNA genes); read the exact thresholds from the paper when you cite a quality tier.

**Strains.** StrainPhlAn ([Truong et al. 2017](https://doi.org/10.1101/gr.216242.116)) builds a phylogeny of one species from marker-gene SNVs across samples; inStrain ([Olm et al. 2021](https://doi.org/10.1038/s41587-020-00797-0)) compares samples by population microdiversity against a shared genome, and so detects shared strains between mother and infant, or before and after a treatment, with high sensitivity. Both need enough coverage of the species in each sample.

### 2.3 Depth, rarefying and what is lost

> **Worked example: depth and detection.** A taxon makes up 0.1% of a community. The chance of seeing at least one read at depth $n$ is $1 - (1 - 0.001)^n$: 63.2% at 1,000 reads, 99.3% at 5,000, essentially 100% at 50,000. For a taxon at 0.01% the chances are 9.5% (1,000), 39.4% (5,000) and 99.3% (50,000). Richness therefore rises with depth, and comparing samples sequenced at 5,000 and 50,000 reads compares depth, not biology.

**Rarefying** randomly subsamples each sample to a common depth. Rarefying a 50,000-read sample to 5,000 discards 90% of its reads. [McMurdie and Holmes (2014)](https://doi.org/10.1371/journal.pcbi.1003531) argued that rarefying is "inadmissible" for differential abundance because it throws away information and inflates variance, and recommended count-based mixture models. For *diversity* metrics the debate has since partly reversed: [Schloss (2024)](https://doi.org/10.1128/msphere.00354-23), in simulations based on 12 published datasets, found rarefaction the only approach that controlled for uneven sequencing effort in alpha and beta diversity, with the highest power. [Weiss et al. (2017)](https://doi.org/10.1186/s40168-017-0237-y) had earlier shown that no normalisation wins everywhere: performance depends on sample size, effect size and library-size variation. A defensible recipe is to rarefy (or rarefy repeatedly and average) for alpha and beta diversity, and not to rarefy before a model that can handle library size or compositionality for differential abundance. State the depth, and check that conclusions do not change with another depth.

### 2.4 Contamination and low-biomass samples

Reagents contain bacterial DNA. When the sample holds little DNA (blood, tissue, placenta, lung, a dilute swab), contaminant reads can dominate. [Salter et al. (2014)](https://doi.org/10.1186/s12915-014-0087-z) showed this with serial dilutions of a pure culture, where the contaminant share rose as input fell, and that contaminants differed between extraction-kit lots. [Eisenhofer et al. (2019)](https://doi.org/10.1016/j.tim.2018.11.003) give practical recommendations.

> **Worked example: why contaminant fraction rises as input falls (illustrative).** A kit adds a fixed 0.01 ng of contaminant DNA to every tube. Samples contain 10, 1, 0.1 and 0.01 ng of true DNA. Contaminant share = 0.01 / (0.01 + input) = 0.10%, 0.99%, 9.09% and 50%. The true community did not change; only the signal-to-contaminant ratio did. This inverse relation between a taxon's frequency and total DNA concentration is exactly what the frequency method of decontam tests for.

**decontam** ([Davis et al. 2018](https://doi.org/10.1186/s40168-018-0605-2)) flags taxa either by their inverse relation to DNA concentration (frequency) or by higher prevalence in negative controls than in true samples (prevalence). Practical rules: include extraction blanks and PCR (no-template) blanks on every plate; include a mock community of known composition; randomise sample order across plates; and never interpret a taxon present in the blanks without a decontam step. For stool (high biomass) contamination is rarely the main problem; batch effects are.

### 2.5 Decision rules

| Question | Do this |
|---|---|
| Low biomass sample? | Controls on every plate; decontam; report negative-control reads |
| Samples differ ten-fold in depth? | Rarefy for diversity; use compositional model for taxa |
| Many zeros? | Prevalence filter (for example keep taxa seen in at least 10% of samples; choose and justify the threshold before looking at the outcome), then pseudocount or zero-aware model |
| Strain-level question? | Shotgun with high depth; not 16S |
| Case–control across several cohorts? | Model cohort as a random or fixed effect, or meta-analyse per cohort (3.5) |
| Need absolute counts? | Add spike-in, quantitative PCR or flow cytometry |

## 3. Advanced

### 3.1 Differential abundance: methods and what a benchmark showed

Differential abundance (DA) asks which taxa differ between groups. The methods fall into three families: count models borrowed from RNA-seq (DESeq2 ([Love et al. 2014](https://doi.org/10.1186/s13059-014-0550-8)), edgeR), compositional methods that work with log-ratios, and linear models on transformed data.

- **ALDEx2** ([Fernandes et al. 2014](https://doi.org/10.1186/2049-2618-2-15)): draws Monte Carlo instances from a Dirichlet distribution of the counts (which handles sampling uncertainty and zeros), applies CLR, and tests each taxon.
- **ANCOM-BC2** ([Lin and Peddada 2024](https://doi.org/10.1038/s41592-023-02092-7)): estimates and corrects the sample-specific sampling fraction (bias) with a log-linear model, supports covariates, repeated measures and multiple groups.
- **MaAsLin2** ([Mallick et al. 2021](https://doi.org/10.1371/journal.pcbi.1009442)) and **MaAsLin 3** ([Nickols et al.](https://doi.org/10.1038/s41592-025-02923-9)): flexible multivariable linear models; MaAsLin 3 adds tests of presence–absence (prevalence) alongside abundance and compositional corrections. (The Nature Methods paper is listed by OpenAlex as 2026; an earlier version circulated as a bioRxiv preprint.)
- **LinDA** ([Zhou et al. 2022](https://doi.org/10.1186/s13059-022-02655-5)): linear models on log counts, with a bias correction from the mode of the coefficient distribution, which is fast and handles many covariates.

The key benchmark is [Nearing et al. (2022)](https://doi.org/10.1038/s41467-022-28034-z): 14 DA methods on 38 16S datasets with two groups. The methods identified drastically different numbers and sets of significant ASVs; the number of hits correlated with sample size, depth and community-level effect size; results depended on pre-processing; and ALDEx2 and ANCOM-II gave the most consistent results across studies. The authors recommend a consensus across several methods. Two practical lessons follow: do not pick the method that gives the most hits, and report whether a finding is shared by at least two methods from different families.

Benchmark caveat: the Nearing study used 16S datasets, and real data have no ground truth, so it measured agreement and false-positive behaviour, not recovery of true effects. Simulations favour whichever model generated the data.

### 3.2 Worked example: Aitchison geometry

> **Worked example: Aitchison distance.** The Euclidean distance between CLR-transformed compositions is the Aitchison distance. Using the before and after compositions of section 1.3, CLR vectors are (0, 0, 0, 0) and (1.727, −0.576, −0.576, −0.576). The distance is $\sqrt{1.727^2 + 3 \times 0.576^2} = \sqrt{2.983 + 0.995} = 1.994$. Because $\ln 10 = 2.303$, this is $\ln 10 \times \sqrt{3}/2 \approx 1.994$: the distance depends only on the log-ratio of A to the others and does not change if every count is multiplied by a constant (scale invariance).

Aitchison distance followed by PERMANOVA or PCA is a standard compositional alternative to Bray–Curtis, with the zero problem inherited from the log.

### 3.3 PERMANOVA and the dispersion caveat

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

### 3.4 Strain-level and genome-resolved analysis

Species hide strains that differ in gene content (toxins, antibiotic-resistance genes, glycan utilisation). Genome-resolved analysis (MAGs) captures gene content absent from references; marker-SNV methods (StrainPhlAn) track haplotypes; population-microdiversity methods (inStrain) use the within-sample spread of SNV frequencies to define shared strains. Long reads (PacBio HiFi and Nanopore) improve assembly contiguity of MAGs and resolve repeats and mobile elements; hybrid assembly still helps for low-abundance members. The reference catalogues of [Pasolli et al. (2019)](https://doi.org/10.1016/j.cell.2019.01.001) and [Almeida et al. (2021)](https://doi.org/10.1038/s41587-020-0603-3) show how many species in the human gut lack cultured representatives, which is why MAG recovery is part of a standard shotgun project and not an optional extra.

Full-length 16S amplicons with unique molecular identifiers on PacBio or Nanopore ([Karst et al. 2021](https://doi.org/10.1038/s41592-020-01041-y)) reach near-error-free sequences, giving species-level resolution at amplicon cost.

### 3.5 Batch effects and multi-cohort analysis

Technical variation (DNA extraction kit, primer set, sequencing run, storage) is usually larger than the effect of a disease. Host variables confound many case–control gut studies ([Vujkovic-Cvijin et al. 2020](https://doi.org/10.1038/s41586-020-2881-9)): medication, diet, transit time and age change the microbiome, and cases differ from controls on them.

[Gibbons et al. (2018)](https://doi.org/10.1371/journal.pcbi.1006102) compared batch-correction methods for case–control studies, and introduced percentile normalisation: convert each case value to its percentile among that study's controls before pooling. The method is model-free and works when every study has controls. For meta-analysis across cohorts, the common alternatives are: (i) per-cohort association followed by meta-analysis of the effect sizes (the design of the colorectal cancer meta-analysis of [Wirbel et al. 2019](https://doi.org/10.1038/s41591-019-0406-6), which pooled fecal metagenomes from several cohorts); (ii) pooled regression with cohort as a covariate or random effect; (iii) ComBat-style correction (use with caution when the batch is confounded with the outcome). Never correct a batch that is perfectly confounded with the outcome: the data cannot separate them, and no software will.

### 3.6 Host genetics and the microbiome: the bridge to GWAS

The microbiome is partly heritable, and host genotype can be treated as a predictor of microbial traits. **Microbiome GWAS (mbGWAS)** or **microbial QTL (mbQTL)** analysis tests each host SNP against each taxon or pathway abundance. The statistics are those of GWAS with three extra problems: the phenotype is compositional and zero-inflated, the multiple-testing burden multiplies (SNPs × taxa), and the environment (diet, antibiotics, household) contributes more than genotype for most taxa.

Landmarks, all with distinct designs:
- [Bonder et al. (2016)](https://doi.org/10.1038/ng.3663): an early study of host genetic effects on gut microbiome features.
- [Kurilshikov et al. (2021)](https://doi.org/10.1038/s41588-020-00763-1), MiBioGen: 18,340 individuals in 24 cohorts with 16S data; 31 loci at genome-wide significance (P < 5 × 10<sup>−8</sup>), of which the lactase (*LCT*) locus, with *Bifidobacterium*, was study-wide significant and age dependent; the abundance of only 9 of 410 genera exceeded 95% prevalence, illustrating heterogeneity across cohorts.
- [Rühlemann et al. (2021)](https://doi.org/10.1038/s41588-020-00747-1): a GWAS in 8,956 German individuals identifying an effect of ABO histo-blood groups on the gut microbiome.
- [Lopera-Maya et al. (2022)](https://doi.org/10.1038/s41588-021-00992-y): the Dutch Microbiome Project, 7,738 participants, on the effect of host genetics on the gut microbiome.
- [Qin et al. (2022)](https://doi.org/10.1038/s41588-021-00991-z): host genetics and diet together in a single Chinese population.
- [Sanna et al. (2019)](https://doi.org/10.1038/s41588-019-0350-x): Mendelian randomisation of gut microbiome, short-chain fatty acids and metabolic disease.

Mendelian randomisation (MR) uses host genotypes as instruments for a microbial trait to ask whether it causally affects disease. Instruments are weak (few loci, small effects), and instrument SNPs often act through diet-related genes (such as lactase persistence), which violates exclusion if diet affects disease directly. Treat microbiome MR as hypothesis-generating.

### 3.7 Analysis models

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

## 4. Future directions (2024–2026)

### 4.1 Research directions

- **Absolute abundance.** Spike-in standards, cell counting and quantitative PCR to anchor compositional data; models that jointly infer total microbial load.
- **Better references.** Larger genome catalogues, long-read MAGs and updated GTDB releases that reduce unclassified reads, with profilers that report uncertainty for novel species.
- **Strain- and gene-level epidemiology.** Tracking mobile resistance genes and strain sharing in households and hospitals, now possible at population scale.
- **Consensus DA.** Standardised pipelines that run several DA methods and report agreement, following the benchmark by Nearing et al.
- **Host–microbe genetics at scale.** Cross-ancestry mbGWAS, microbiome-aware polygenic scores, and gene–environment interaction models; the existing studies are mostly European or East Asian.
- **Multi-omic integration.** Matched metagenome, metatranscriptome and metabolome, with functional rather than taxonomic endpoints.

### 4.2 Applications

- **Disease signatures.** Meta-analyses of stool metagenomes (Wirbel et al. 2019 for colorectal cancer) show that disease signals replicate across cohorts only when study effects are modelled.
- **Antimicrobial resistance monitoring.** Shotgun sequencing of healthy-gut samples finds resistance genes before they appear in pathogens.
- **Cancer and the gut.** Microbiome profiling before and after treatment, with careful control for diet, antibiotics and surgery.
- **Vietnam.** Verified peer-reviewed studies exist: [Pereira-Dias et al. (2021)](https://doi.org/10.1093/infdis/jiab398) sequenced stool metagenomes from 42 healthy Vietnamese people (21 children, 21 adults), found a clear separation of young children from older children and adults, and identified 132 unique resistance genes, with macrolide–lincosamide–streptogramin and tetracycline resistance genes almost ubiquitous. [Nguyen et al. (2024)](https://doi.org/10.1200/go.23.00234) profiled the gut metagenome of 356 Vietnamese breast cancer patients (162 pre-surgery and 194 post-surgery samples) and reported lower alpha and beta diversity after surgery, and associations of diagnosis delay and fibre intake with diversity. Both are small to moderate cross-sectional studies; they are descriptive, and do not support disease-causation claims.
- **Japan.** [Nishijima et al. (2016)](https://doi.org/10.1093/dnares/dsw002) described the gut microbiome of healthy Japanese people and its microbial and functional uniqueness; [Qin et al. (2022)](https://doi.org/10.1038/s41588-021-00991-z) is a population study from China. Population-specific reference genomes matter because the same species can carry different strains and gene content across countries.

## 5. Bridge to statistical genetics

The microbiome is a phenotype of the host–environment pair. Three links to the rest of this guide:

1. **mbGWAS and mbQTL.** Treat a taxon or pathway as a quantitative trait: transform (CLR or rank-based inverse normal), adjust for age, sex, depth, batch and genetic principal components, and test each variant with a linear model as in a standard GWAS ([Chapter 1](../genetic-variation/)). The lactase locus and ABO are the reproducible examples. Heritability estimates for most taxa are low, so GWAS needs thousands of samples, and effect sizes for taxa depend on cohort diet.
2. **Ancestry and structure.** Microbiome composition correlates with geography, diet and household, which correlate with ancestry. A microbiome–genotype association that vanishes after adjusting for population structure and shared environment is confounded, not genetic.
3. **Normalisation parallels.** Library-size normalisation, compositional effects and mean–variance trends are the same issues met in bulk RNA-seq ([Chapter 3](../bulk-rnaseq/)). DESeq2-style size factors assume most features do not change; so does ANCOM-BC2. Mendelian randomisation of microbial traits shares the assumptions (relevance, independence, exclusion) of MR for any exposure, with weaker instruments. For cohorts such as VN1K, matched genotypes and stool metagenomes would allow population-specific mbQTL and the study of local strain diversity, but no published mbGWAS from a Vietnamese cohort was found (December 2026).

Pipelines for such work are workflow-managed (see [Chapter 12](../pipelines/)), for example the nf-core pipelines for amplicon and shotgun data.

## 6. Exercises

<details>
<summary>1. Counts are A = 80, B = 15, C = 5. What are the Shannon index (nats), effective number of taxa and Gini–Simpson index?</summary>

$p = (0.8, 0.15, 0.05)$. $H = -(0.8\ln 0.8 + 0.15\ln 0.15 + 0.05\ln 0.05) = 0.1785 + 0.2846 + 0.1498 = 0.613$. $e^H = 1.85$. $\sum p^2 = 0.64 + 0.0225 + 0.0025 = 0.665$, so $1 - D = 0.335$.
</details>

<details>
<summary>2. Samples x = (10, 0, 30) and y = (20, 10, 10). Compute Bray–Curtis dissimilarity.</summary>

Minima: 10, 0, 10, sum 20. Totals: 40 and 40. $BC = 1 - 2 \times 20/80 = 0.5$.
</details>

<details>
<summary>3. The counts (200, 100, 100) become (200, 100, 100) × 3 in a deeper sample. What are the CLR values, and how do they compare?</summary>

CLR is scale invariant. $\ln$ values: 5.298, 4.605, 4.605 with mean 4.836, so CLR = (0.462, −0.231, −0.231) for both samples. Multiplying by 3 adds $\ln 3$ to every log count and to the mean, which cancels.
</details>

<details>
<summary>4. A kit adds 0.02 ng of contaminant DNA per tube. What contaminant share do you expect at 2 ng and at 0.02 ng of real DNA input?</summary>

At 2 ng: $0.02/2.02 = 0.99\%$. At 0.02 ng: $0.02/0.04 = 50\%$. The share rises as input falls; this is the signature used by decontam's frequency method.
</details>

<details>
<summary>5. Why can a PERMANOVA with p = 0.001 still be misleading, and what test do you add?</summary>

PERMANOVA responds to differences in dispersion as well as in centroid, especially when group sizes differ. Run `betadisper` (distance to centroid, then ANOVA with permutation), and plot the ordination. If dispersion differs, a significant PERMANOVA cannot be read as a shift in the group centre.
</details>

<details>
<summary>6. A dataset has depths from 3,000 to 120,000 reads. You want to compare Shannon diversity across groups and also find differential taxa. What do you do for each?</summary>

Shannon: rarefy to a depth that retains most samples (for example 3,000 to 5,000, checking that diversity curves have plateaued), or rarefy many times and average; confirm with a second depth. Differential taxa: do not rarefy; use a compositional or count model that includes depth in the design (ANCOM-BC2, ALDEx2, LinDA, MaAsLin), and report the taxa found by at least two methods, following the consensus advice of Nearing et al.
</details>

<details>
<summary>7. A tree has three tips with root-to-node branches: n1 (0.5) holding A (1) and B (1), and C attached to the root with branch 2. What is Faith's PD for {A, C} and for {A, B}?</summary>

{A, C}: A (1) + n1 (0.5) + C (2) = 3.5. {A, B}: A (1) + B (1) + n1 (0.5) = 2.5. Faith PD rises more when the added taxon sits on a distant branch.
</details>
