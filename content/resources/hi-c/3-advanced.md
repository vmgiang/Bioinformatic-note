---
title: "3. Advanced"
linkTitle: "Advanced"
weight: 3
math: true
---

## 3.1 Benchmarks

- **TAD callers** disagree: [Forcato et al. 2017](https://doi.org/10.1038/nmeth.4325) found poor concordance among callers. A 2024 comparison of hierarchical callers ([Nat Commun 2024](https://doi.org/10.1038/s41467-024-48593-7)) found SpectralTAD, OnTAD and Arrowhead among the most reproducible. Report the caller and parameters, and treat TAD boundaries as probabilistic.
- **Loop callers**: in a comparison of 11 callers ([Chowdhury et al. 2024](https://doi.org/10.1186/s12859-024-05713-w)), Mustache gave stable loop counts across depths and HiCCUPS, Mustache and Peakachu were among the fastest.

## 3.2 Hi-C beyond folding

Contact frequency is highest between neighbours on the same molecule, so the same data:

- **Scaffold assemblies** (every T2T and HPRC assembly uses Hi-C or a relative), and separate the two parental haplotypes in trio-free assemblies.
- **Detect SVs**: translocations and large inversions produce block-shaped signals off the diagonal (hic_breakfinder, [Dixon et al. 2018](https://doi.org/10.1038/s41588-018-0195-8)); see [structural variants](../../genetic-variation/3-advanced/#37-structural-variants).
- **Phase** heterozygous SNPs over megabases.

## 3.3 Disease through broken domains

Deleting or inverting a TAD boundary lets an enhancer reach a gene it normally cannot: at the *EPHA4* locus this causes limb malformations ([Lupiáñez et al. 2015](https://doi.org/10.1016/j.cell.2015.04.004)). In *IDH*-mutant gliomas, hypermethylation of a CTCF site weakens a boundary and activates *PDGFRA* ([Flavahan et al. 2016](https://doi.org/10.1038/nature16490)), a direct link between [DNA methylation](../../dna-methylation/) and folding. Interpreting a non-coding SV therefore means asking which boundaries it moves.

## 3.4 Single-cell Hi-C

A single cell gives only thousands to a few hundred thousand contacts, so maps are imputed or embedded.

| Tool | Approach | Status |
|---|---|---|
| scHiCluster ([Zhou et al. 2019](https://doi.org/10.1073/pnas.1901423116)) | Convolution and random-walk imputation, then clustering | — |
| Higashi ([Zhang et al. 2022](https://doi.org/10.1038/s41587-021-01034-y)) | Hypergraph neural network | Active |
| Fast-Higashi ([2022](https://doi.org/10.1016/j.cels.2022.09.004)) | Tensor decomposition | No release since 2022 |

The most complete benchmark ([Plummer et al. 2025](https://doi.org/10.1038/s41467-025-64186-4)) ran 13 pipelines on 10 datasets: Higashi and Va3DE performed best overall, a generic SnapATAC2-style embedding came close at a fraction of the compute cost, no tool won on every dataset, and preprocessing choices mattered as much as the method.

Joint assays measure folding and expression in the same cell: HiRES ([Liu et al. 2023](https://doi.org/10.1126/science.adg3797)) and GAGE-seq ([Zhou et al. 2024](https://doi.org/10.1038/s41588-024-01745-3)).

## 3.5 Predicting folding from sequence

Akita ([Fudenberg et al. 2020](https://doi.org/10.1038/s41592-020-0958-x)) predicts a contact map from 1 Mb of sequence and can score the effect of a variant or deletion on folding, *in silico*. Such models are useful for ranking candidate SVs, not for proving an effect.

## 3.6 High-resolution and targeted assays

Genome-wide Hi-C at kilobase resolution needs billions of contacts (section 1.3), which most labs cannot afford for more than a few samples. Three strategies get depth where it matters:

- **Micro-C** replaces the restriction enzyme with MNase, so the fragment size is set by nucleosomes instead of by restriction sites; the human protocol ([Krietenstein et al. 2020](https://doi.org/10.1016/j.molcel.2020.03.003)) and the mouse protocol ([Hsieh et al. 2020](https://doi.org/10.1016/j.molcel.2020.03.002)) resolve sharper loops, stripes and fine enhancer-promoter contacts.
- **Region Capture Micro-C (RCMC)** ([Goel et al. 2023](https://doi.org/10.1038/s41588-023-01391-1)) combines MNase-based 3C with tiled capture of selected regions. In mouse embryonic stem cells it reached the genome-wide equivalent of about 317 billion unique contacts with modest sequencing, and revealed *microcompartments*: highly nested, focal contacts that often connect enhancers and promoters and are largely independent of loop extrusion. The cost is that the map covers only the captured megabase-scale regions, and the interpretation depends on which regions were chosen.
- **Capture Hi-C and HiChIP** enrich for promoters or a protein-bound fraction (section 1.1); the expected-contact model must then include capture or antibody bias, which is why dedicated tools such as HiC-DC+ ([Şahin et al. 2021](https://doi.org/10.1038/s41467-021-23749-x)) are used.

**Decision rule.** Use ordinary Hi-C at 10–25 kb for compartments, TADs and large-scale SVs; Micro-C when loops, stripes and promoter-level contacts are the question and you can afford billions of contacts; capture methods when a handful of loci (a GWAS locus, a developmental gene) are the target. Always report depth as unique valid pairs, not raw reads.

## 3.7 Loop calling: evaluation and a worked example

Loops are called by testing each pixel against a local expected value. The null is Poisson or negative binomial, with the expectation estimated from the pixel's neighbourhood and distance:

$$
P(X \ge k) = \sum_{j \ge k} \frac{e^{-\mu}\mu^{j}}{j!},
$$

where $\mu$ is the expected count in the "donut" (HiCCUPS) or the local background (Mustache, FitHiC2 ([Kaul et al. 2020](https://doi.org/10.1038/s41596-019-0273-0)) and HiC-DC+ use distance-aware models). Because millions of pixels are tested, multiple-testing control is essential.

> **Worked example: one pixel.** A pixel has 60 contacts; its donut background expects 25.
>
> Step 1. $P(X \ge 60 \mid \mu = 25) = 2.1 \times 10^{-9}$.
>
> Step 2. With about $2 \times 10^{6}$ candidate pixels at 1% error, the Bonferroni threshold is $0.01/(2 \times 10^{6}) = 5 \times 10^{-9}$. The pixel passes narrowly; with $\mu = 30$ it would not. Real callers use FDR and additional filters such as enrichment over several local neighbourhoods and a minimum distance.
>
> Step 3. The same call at half the depth would have 30 contacts against 12.5, so the p-value rises and the loop is lost: loop counts depend on depth, so compare callers and samples at matched valid-pair numbers.

**Evaluation by CTCF motif orientation.** Without ground truth, a loop set can be checked against structure: in the best human maps, more than 90% of loops with a single CTCF motif at each anchor have the motifs in a convergent orientation ([Rao et al. 2014](https://doi.org/10.1016/j.cell.2014.11.021)). If orientation is random, 25% of pairs are convergent, 50% tandem and 25% divergent.

> **Worked example: orientation enrichment.** Of 1,000 called loops with a unique motif at each anchor, 800 are convergent, 150 tandem and 50 divergent.
>
> Step 1. Convergent fraction $= 800/1000 = 0.80$.
>
> Step 2. Enrichment over random: $0.80/0.25 = 3.2$. A binomial test against 0.25 gives $p \lt 10^{-100}$.
>
> Step 3. Interpret: 0.80 is far from random but below the >90% of high-quality maps, so the set probably contains false positives or CTCF-independent loops. Lower values (near 0.25) would indicate the caller is mostly noise. This is a quality check, not a measure of truth: enhancer-promoter loops without CTCF are real, and a caller that only keeps CTCF loops will score perfectly while missing them. Combine it with APA (section 1.8), reproducibility between replicates, and overlap with ChIA-PET or HiChIP anchors.

```python
from scipy.stats import poisson, binomtest
print(poisson.sf(59, 25))            # 2.1e-09: P(X >= 60) with donut expectation 25 (sf(k) = P(X > k))
print(poisson.sf(59, 30))            # 9.3e-07: fails the Bonferroni threshold 0.01/2e6 = 5e-9
print(binomtest(800, 1000, 0.25, alternative="greater").pvalue)   # ~1.7e-291 for 800 convergent of 1000
```

```python
# not executed here: APA on the dots called in section 2.1 (cooltools.pileup stacks one window per loop)
import numpy as np, pandas as pd, cooltools
dots = pd.read_csv("chr17_dots.bedpe", sep="\t")
stack = cooltools.pileup(c10, dots, view_df=view17, expected_df=exp, flank=100_000)   # (n_loops, 21, 21)
apa = np.nanmean(stack, axis=0)                  # mean observed/expected around a loop
centre, corner = apa[10, 10], np.nanmean(apa[-6:, :6])   # lower-left corner lies nearer the diagonal
print("APA =", centre / corner)
```

## 3.8 Differential Hi-C with replicates

Comparing two conditions at a bin pair is a count-model problem: counts have biological variance beyond Poisson, depth differs between libraries, and the expected contact falls with distance. Packages such as diffHic ([Lun and Smyth 2015](https://doi.org/10.1186/s12859-015-0683-0), edgeR-based negative binomial models with distance-dependent filtering), HiCcompare ([Stansfield et al. 2018](https://doi.org/10.1186/s12859-018-2288-x), joint loess normalisation of two maps), multiHiCcompare ([Stansfield et al. 2019](https://doi.org/10.1093/bioinformatics/btz048), for several replicates) and HiC-DC+ handle these. Single-replicate comparisons give hypothesis tests that cannot distinguish biology from sampling noise.

> **Worked example: one bin pair, three replicates per condition.** Condition A has counts 30, 40, 35 from libraries of 100, 125, 110 million valid pairs; condition B has 80, 95, 70 from 105, 100, 95 million.
>
> Step 1. Normalise to counts per 100 million valid pairs. A: 30.0, 32.0, 31.8 (mean 31.3). B: 76.2, 95.0, 73.7 (mean 81.6).
>
> Step 2. $\log_2$ fold change $= \log_2(81.6/31.3) = 1.38$.
>
> Step 3. Use a negative binomial with dispersion $\phi = 0.1$ (variance $\mu + \phi\mu^2$). The log fold change in natural units is $0.959$, with approximate SE $\sqrt{(1/31.3 + 0.1)/3 + (1/81.6 + 0.1)/3} = 0.285$, so $z = 3.36$ and $p = 7.7 \times 10^{-4}$.
>
> Step 4. A Poisson model that ignores replicate variability gives $z = 7.9$: overconfident by more than a factor of two. This is why differential tests need replicates and a dispersion estimate. Then apply FDR across all tested bin pairs and require a minimum count so that sparse pairs are not tested.

```python
import numpy as np, statsmodels.api as sm
counts = np.array([30, 40, 35, 80, 95, 70])                    # one bin pair, three replicates per condition
depth = np.array([100, 125, 110, 105, 100, 95]) * 1e6          # valid pairs per library
X = sm.add_constant(np.repeat([0, 1], 3))                      # condition B versus A
nb = sm.GLM(counts, X, family=sm.families.NegativeBinomial(alpha=0.1), offset=np.log(depth / 1e8)).fit()
po = sm.GLM(counts, X, family=sm.families.Poisson(), offset=np.log(depth / 1e8)).fit()
print(nb.params[1] / np.log(2), nb.bse[1], nb.pvalues[1])      # log2FC 1.38, SE 0.283, p 7.2e-4 (the text's hand calculation rounds to 7.7e-4)
print(po.params[1] / po.bse[1], po.pvalues[1])                 # z about 8.2, p about 2e-16: overconfident compared with the negative binomial fit
```

## 3.9 Sequence-to-contact models: Akita, Orca, C.Origami and AlphaGenome

Section 3.5 introduced Akita. The family now has several members:

| Model | Input | Output | Notes |
|---|---|---|---|
| Akita ([Fudenberg et al. 2020](https://doi.org/10.1038/s41592-020-0958-x)) | 1 Mb of sequence | Contact map (several cell types) at kilobase bins | First sequence-only model; variant effects from in silico mutation |
| Orca ([Zhou 2022](https://doi.org/10.1038/s41588-022-01065-4)) | Sequence, multi-scale | Maps from kilobase to chromosome scale | Covers whole-chromosome structure and SVs of many megabases |
| C.Origami ([Tan et al. 2023](https://doi.org/10.1038/s41587-022-01612-8)) | Sequence plus CTCF ChIP-seq and chromatin accessibility | Cell-type-specific contact map | Uses experimental tracks as input, so it transfers to a new cell type with those two assays; in silico genetic screens |
| AlphaGenome ([Avsec et al. 2026](https://doi.org/10.1038/s41586-025-10014-0)) | 1 Mb of sequence | Many modalities at up to single-base resolution, **including chromatin contact maps** | One model for expression, accessibility, histone marks, TF binding, splicing and contacts; variant effects across all modalities at once |

AlphaGenome is therefore a unified model in which contact maps are one output among many, whereas Akita and Orca are dedicated to folding. For a non-coding SV the practical difference is that one AlphaGenome run scores the effect on contacts, accessibility and expression of nearby genes, while Akita or Orca scores folding only. The paper's head-to-head contact-map comparison with Akita and Orca is not summarised here; read the Nature paper's contact-map section before quoting a ranking.

**Pitfalls.** Sequence-only models predict the population-average structure for the training cell types, not a patient's; they were trained on reference-genome sequence, so variant effects are extrapolation; and the effect of a small SNV on a contact map is usually tiny. Validate any prediction with a Micro-C or capture experiment on the carrier.

## 3.10 Variant-to-gene methods using 3D contacts at scale

Linking a non-coding variant to a gene is the main use of 3D data in genetics (section 5). Evidence types:

| Evidence | Examples | Strength | Limit |
|---|---|---|---|
| Promoter-capture Hi-C | [Javierre et al. 2016](https://doi.org/10.1016/j.cell.2016.09.037); [Jung et al. 2019](https://doi.org/10.1038/s41588-019-0494-8) | Direct contacts at promoters, many primary cell types | Contact is not regulation; resolution of restriction fragments |
| ABC | [Fulco et al. 2019](https://doi.org/10.1038/s41588-019-0538-0); [Nasser et al. 2021](https://doi.org/10.1038/s41586-021-03446-x) | Enhancer-gene scores from activity and contact | Needs matching biosample; weak for very distant or CTCF-independent links |
| Pooled single-cell CRISPR | [Morris et al. 2023](https://doi.org/10.1126/science.adh7699) | Perturbs variants or elements and measures expression | Cell-line context and power per element |
| Combined linking strategies | [Gazal et al. 2022](https://doi.org/10.1038/s41588-022-01087-y) | Shows complementarity of strategies for heritability enrichment | Depends on trait and tissue |
| ENCODE-rE2G encyclopedia | [Gschwind et al. 2026](https://doi.org/10.1038/s41586-026-10781-4) | Over 92 million enhancer-gene interactions across 1,458 biosamples (369 cell types and tissues) | Predictive, benchmarked, not individually validated |

The ENCODE-rE2G study built a benchmark of 10,356 CRISPR-tested element-gene pairs, more than 30,000 fine-mapped eQTL and 569 fine-mapped GWAS variants with a probable causal gene, then trained a supervised model that integrates chromatin state, contacts and perturbation data. A single-cell variant, scE2G ([Sheth et al. 2026](https://doi.org/10.1038/s41588-026-02695-8)), extends this to single-cell ATAC or multiome data. Practical guidance: use at least two independent linking strategies, match the biosample to the GWAS trait, and report precision and recall.

> **Worked example: precision and recall of a linking method.** A method predicts 200 enhancer-gene links at a locus panel; CRISPR validates 120 of them; 300 enhancer-gene links are truly regulatory.
>
> Precision $= 120/200 = 0.60$. Recall $= 120/300 = 0.40$. $F_1 = 2 \times 0.60 \times 0.40/(0.60 + 0.40) = 0.48$. Raising the score threshold usually increases precision and lowers recall, so choose the threshold for the downstream task: high precision for choosing a drug target, high recall for variant triage. The numbers are an illustration, not those of any published model.

## 3.11 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Matrix balancing (ICE, KR) | Every bin should have equal total visibility (a rank-one bias per bin) | Removing bin-specific biases | cooler, Juicer | Poor in sparse bins and near CNVs; assumes uniform copy number |
| Distance-decay expectation | Mean contact depends on genomic distance (and chromosome arm) | Observed/expected maps; P(s) | cooltools | Averaging hides local structure; differs by cell type |
| PCA / eigenvector | The strongest axis of the correlation matrix separates A and B | Compartments | cooltools, FAN-C | Sign arbitrary; fails for small chromosomes or rearranged regions; use GC or gene density to orient |
| HMM / insulation | Boundaries are local minima; domains are hidden states | TAD boundaries | cooltools insulation, Arrowhead, directionality-index HMM ([Dixon et al. 2012](https://doi.org/10.1038/nature11082)) | Window and parameter dependent; hierarchy not unique |
| Poisson / negative-binomial local enrichment | Counts around a pixel follow a Poisson or NB with a local mean | Loop calling, significant interactions | HiCCUPS, Mustache, FitHiC2, HiC-DC+ | Depends on depth; dependence between neighbouring pixels violates independence |
| Negative-binomial GLM with dispersion | Counts are overdispersed with replicate-estimated variance | Differential contacts | diffHic, multiHiCcompare | Needs at least two replicates; loess normalisation assumes most pixels unchanged |
| CNN sequence-to-contact | Contact patterns can be learned from sequence in a 1 Mb window | Variant effect prediction, in silico screens | Akita, Orca, C.Origami, AlphaGenome | Cell-type specific; not trained on personal genomes; hard to verify |
| Graph or hypergraph neural net | Single-cell contacts are sparse samples of a shared structure | Single-cell embedding | Higashi | Computationally heavy; benchmark-dependent |

**Choosing.** Balance first, always. Use PCA for compartments at 100 kb, insulation for domain boundaries, and a local-enrichment model with FDR for loops. For differential analysis use a replicate-aware negative-binomial model, never a pixel-wise t-test on balanced values. Use a sequence-to-contact model to rank candidates, then confirm with a capture or Micro-C experiment.
