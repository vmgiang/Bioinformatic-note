---
title: "1. Beginner"
linkTitle: "Beginner"
weight: 1
math: true
---

## 1.1 What is measured

A **microbiome** study asks which microbes are in a sample (stool, skin, soil, water, a swab) and how many of each. Three sequencing designs answer different questions.

| Design | What is sequenced | Answers | Resolution | Cost | Main weakness |
|---|---|---|---|---|---|
| Amplicon (16S rRNA gene for bacteria and archaea; ITS for fungi; 18S for eukaryotes) | One PCR-amplified marker gene | Who is there | Genus, sometimes species | Low | PCR bias, no function, no strains, 16S copy number varies between species |
| Shotgun metagenomics | All DNA, randomly fragmented | Who is there and what genes they carry | Species, strains, genes, genomes | Medium to high | Host DNA, depth, reference bias |
| Metatranscriptomics | RNA (usually rRNA-depleted) | Which genes are being expressed | Genes, pathways | High | RNA instability, needs matched DNA to interpret |

The word "abundance" hides a trap. A sequencer returns a fixed number of reads per sample, whatever the amount of DNA loaded. So the data are **relative abundances** (proportions that sum to 1), not counts of cells. Section 1.3 shows what that does to interpretation, and sections 3.1 to 3.3 show how the field has responded.

## 1.2 Vocabulary and data resources

- **OTU** (operational taxonomic unit): reads clustered at a fixed identity, classically 97%, into a pseudo-species.
- **ASV** (amplicon sequence variant), also called ESV or zOTU: an exact sequence inferred after modelling sequencing error. ASVs are reproducible across studies; OTUs depend on the dataset. [Callahan et al. 2017](https://doi.org/10.1038/ismej.2017.119) argued that exact sequence variants should replace OTUs.
- **Taxonomic reference**: [SILVA](https://doi.org/10.1093/nar/gks1219) (rRNA genes, the common choice for 16S), UNITE for fungal ITS ([Nilsson et al. 2019](https://doi.org/10.1093/nar/gky1022)), and the **GTDB** ([Parks et al. 2022](https://doi.org/10.1093/nar/gkab776)), a genome-based taxonomy normalised by phylogeny that renames many classical groups. Mixing databases changes taxon names, so the reference and release belong in the methods.
- **MAG** (metagenome-assembled genome): a genome reconstructed by assembling shotgun reads and grouping contigs ("binning"). **SGB** (species-level genome bin): a cluster of genomes at about species level used by MetaPhlAn.
- **Feature table**: samples × taxa (or genes) matrix. **Metadata**: one row per sample (host, diet, batch, extraction kit, sequencing run).

Files: FASTQ → feature table (BIOM, TSV) → phylogeny (Newick) for ASV-based trees → metadata TSV. Public archives are ENA/SRA; MGnify and curated resources such as [Pasolli et al. 2019](https://doi.org/10.1016/j.cell.2019.01.001) (over 150,000 genomes from metagenomes) and the [Unified Human Gastrointestinal Genome catalogue](https://doi.org/10.1038/s41587-020-0603-3) (204,938 genomes) supply reference genomes.

## 1.3 Worked example: why proportions mislead (compositionality and CLR)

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

## 1.4 Worked example: alpha diversity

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

## 1.5 Worked example: beta diversity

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

## 1.6 Public datasets to practise on

All of these are open. The MiSeq SOP set and the shotgun run are used in sections 2.6 and 3.1 to 3.3; the others are for further practice. Sizes were read from the servers in December 2026.

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| MiSeq SOP mouse gut ([Kozich et al. 2013](https://doi.org/10.1128/AEM.01043-13)) | `miseqsopdata.zip` on the mothur wiki (no archive accession verified) | 16S V4, Illumina MiSeq 2×250 paired reads: 19 faecal samples from one mouse (days 0–9 and 141–150 after weaning) plus one mock community | 37 MB zip, 164 MB unpacked | DADA2 from FASTQ to ASV table (2.6); Early versus Late contrasts (3.1 to 3.3) |
| QIIME 2 "moving pictures" ([Caporaso et al. 2011](https://doi.org/10.1186/gb-2011-12-5-r50)) | `data.qiime2.org/2024.10/tutorials/moving-pictures/` (metadata + `emp-single-end-sequences`) | 34 samples from 2 subjects and 4 body sites (gut 8, tongue 9, left palm 8, right palm 9); 302,581 multiplexed single-end reads of 152 nt | 25 MB reads + 3.8 MB barcodes | Demultiplexing, QIIME 2 workflow, body-site beta diversity |
| `GlobalPatterns` ([Caporaso et al. 2011](https://doi.org/10.1073/pnas.1000080107)) | R: `data(GlobalPatterns)` in the phyloseq package | 26 samples from 9 environments (faeces, soil, ocean, skin, tongue, mock and others), 19,216 OTUs with a phylogenetic tree | 10.5 MB in memory | Offline practice with alpha and beta diversity, UniFrac and ordination |
| Stool shotgun run | ENA `SRR12672290`, project `PRJNA660883` | Illumina HiSeq 4000, 2×150 bp, 2.29 M read pairs; stool metagenome from an acute COVID-19 study | 172 MB + 201 MB FASTQ | Kraken2 + Bracken, MetaPhlAn 4, HUMAnN (2.6) |
| `curatedMetagenomicData` ([Pasolli et al. 2017](https://doi.org/10.1038/nmeth.4468)) | Bioconductor package; for example `AsnicarF_2017.relative_abundance` | Uniformly processed shotgun profiles (MetaPhlAn 3 taxonomy, HUMAnN 3 pathways) of public human studies, one (Tree)SummarizedExperiment per study and data type | Per study, a few MB (AsnicarF_2017: 24 samples) | Differential abundance on shotgun data without running a pipeline |
| American Gut ([McDonald et al. 2018](https://doi.org/10.1128/mSystems.00031-18)) | ENA `PRJEB11419` | Citizen-science faecal, oral and skin samples, mostly 16S amplicon with some shotgun; 46,948 ENA run records | Large; take a subset by sample accession | Large-cohort amplicon analysis, confounding by diet and lifestyle |

The statistical cheat-sheet ([Chapter 19](../../statistical-models/)) uses simulated data with fixed seeds only, so it needs no download.
