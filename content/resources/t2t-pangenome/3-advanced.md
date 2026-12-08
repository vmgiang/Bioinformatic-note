---
title: "3. Advanced"
linkTitle: "Advanced"
weight: 3
math: true
---

## 3.1 Human Pangenome Reference Consortium

- **Release 1** ([Liao et al. 2023](https://doi.org/10.1038/s41586-023-05896-x)): 47 individuals, phased diploid assemblies. Against GRCh38-based calling, using the graph reduced small-variant discovery errors by 34% and increased the structural variants detected per haplotype by 104%.
- **Release 2** ([Lucas et al. 2026](https://doi.org/10.64898/2026.07.21.739710), *preprint*): 232 individuals, with near-complete coverage of common variation, a long-read pantranscriptome, a paired long-read epigenome, and assemblies from international partners.
- **Ancestry-specific graphs**: the Chinese Pangenome Consortium ([Gao et al. 2023](https://doi.org/10.1038/s41586-023-06173-7)), and the pangenome-informed **VN1K** Vietnamese resource ([Tran et al. 2026](https://doi.org/10.1038/s41467-026-75375-0)).
- **HGSVC3** ([Logsdon et al. 2025](https://doi.org/10.1038/s41586-025-09140-6)): near-complete diploid genomes used to resolve complex SVs and inversions.

## 3.2 Coordinates and annotation

A graph has no single coordinate system. Most pipelines keep a reference path (CHM13 or GRCh38) and express everything relative to it, which reintroduces reference dependence at the reporting step. Variants inside sequence absent from the reference (an insertion carried by 30% of people, say) have no reference coordinate at all, and current annotation databases (ClinVar, gnomAD, GTEx) cannot describe them. This is the main obstacle to clinical use.

## 3.3 Other complete genomes

- Mouse: [Liu et al. 2024](https://doi.org/10.1126/science.adq8191).
- Great apes: [Yoo et al. 2025](https://doi.org/10.1038/s41586-025-08816-3); ape sex chromosomes: [Makova et al. 2024](https://doi.org/10.1038/s41586-024-07473-2).
- Segmental duplications in the complete human genome: [Vollger et al. 2022](https://doi.org/10.1126/science.abj6965).
- Large GRCh38–CHM13 differences: [Yang et al. 2023](https://doi.org/10.1186/s13059-023-02995-w).
- Assembly quality without a reference: Merqury ([Rhie et al. 2020](https://doi.org/10.1186/s13059-020-02134-9); worked QV example in the [k-mer chapter](../../liftover-kmers/)).

## 3.4 Clinical relevance

GRCh38 falsely duplicates parts of chromosome 21 that contain medically relevant genes such as *CBS* and *KCNE1*; reads split between the two copies, mapping quality drops to zero and variants are missed. Re-analysing the 1000 Genomes samples on CHM13 removed many false-positive variants ([Aganezov et al. 2022](https://doi.org/10.1126/science.abl3533)). [Cherchi et al. 2026](https://doi.org/10.1016/j.isci.2026.117283) report lower mapping bias and better alignment around disease-associated variants on CHM13. A practical compromise for clinical pipelines is to call on CHM13 or a graph and lift results to GRCh38 for annotation (see [liftover](../../liftover-kmers/)).

## 3.5 HPRC Release 2 in detail

The HPRC announced the second data release on 12 May 2025 and describes it as **232 individuals** ([humanpangenome.org release 2 page](https://humanpangenome.org/hprc-data-release-2/), checked December 2026). The accompanying paper is a preprint ([Lucas et al. 2026](https://doi.org/10.64898/2026.07.21.739710), *preprint*), whose abstract says that:

- Samples were chosen by an algorithm that prioritises coverage of common variation: the **460 haplotypes** it contributes together capture over 99% of the common variation observed in a large, diversely recruited reference cohort. (232 individuals × 2 = 464; the small difference from 460 comes from how the sources count haplotypes, so use the paper's tables, not mental arithmetic, when you need an exact figure.)
- The release is about a fivefold expansion over Release 1 (47 individuals), with thousands of T2T chromosomes, and roughly half as many structurally unreliable regions and base errors per haplotype as Release 1.
- It adds whole-genome multiple alignments, gene annotation, local-ancestry estimates along every genome, and "formal pangenome coordinate systems" for variants that have no position on a linear reference. The authors report more than one hundred thousand variants per individual genome that are not succinctly described relative to existing references.

Practical consequence: when a paper says "HPRC graph", check whether it means Release 1 (47 samples) or Release 2, because sample ancestry coverage and the number of rare paths differ.

## 3.6 Pantranscriptome and panepigenome directions

A linear transcriptome annotation inherits the reference's gene models. HPRC2 reports the first *matched long-read pantranscriptome and panepigenome at this scale* ([Lucas et al. 2026](https://doi.org/10.64898/2026.07.21.739710), *preprint*): the same individuals have assemblies, full-length RNA isoform data and long-read base-modification calls (the Release 2 page notes that both HiFi and ONT data include 5-methylcytosine predictions, and that PacBio Kinnex RNA isoform data support the annotations). Two ideas follow.

- **Pantranscriptome**: isoforms are aligned to the haplotype that produced them, so isoforms from haplotype-specific exons, inserted genes or paralogues are not forced onto the wrong reference copy.
- **Panepigenome**: methylation is stored per haplotype, so allele-specific methylation can be tested in sequence that the reference lacks, and CpG sites created or destroyed by a variant are not misread as methylation change.

The open problem is a shared coordinate system: a QTL or differential-methylation call has to be reported against nodes or stable coordinates, and no mainstream QTL software yet works on graph coordinates natively.

## 3.7 Clinical use of graphs and remaining tooling gaps

The clinical case for graphs rests on **difficult, medically relevant genes**: those in segmental duplications, with paralogues or with complex structural haplotypes (for example *SMN1/SMN2*, *KIR*, *HLA*, *CYP2D6* and *GBA1*). [Wagner et al. 2022](https://doi.org/10.1038/s41587-021-01158-1) curated variation benchmarks for challenging medically relevant autosomal genes, extending benchmarking to loci that genome-wide truth sets handle poorly. A Japanese graph of 20 near-complete haplotypes reconstructed complete haplotypes in 91.2% of 30 segmentally duplicated complex regions, against 46.8% and 52.8% in two earlier graphs, and recovered minor *KIR* and *SMN* haplotypes absent from those graphs ([Suzuki et al. 2026](https://doi.org/10.1038/s41467-026-73461-x)).

Gaps that still block routine clinical use:

1. **Annotation**: ClinVar, gnomAD, dbSNP and ACMG-style classifiers are keyed to linear coordinates; an allele with no reference position cannot be looked up (section 3.2).
2. **Reporting**: HGVS nomenclature has no accepted way to name a variant relative to a graph node.
3. **Validation**: clinical laboratories need truth sets and accredited workflows; graph benchmarking is still method-comparison work ([Li et al. 2023](https://doi.org/10.1186/s13059-023-03098-2) compare ways of constructing and representing human graphs).
4. **Cost and speed**: haplotype sampling ([Sirén et al. 2024](https://doi.org/10.1038/s41592-024-02407-2)) builds a personalised graph per sample, which adds a step to every pipeline.
5. **Population coverage**: a graph carries the haplotypes it was built from; ancestries with few assemblies get less benefit (next section).

## 3.8 Population pangenomes in Asia

Only items that could be verified against their publications are listed.

| Resource | What it is | Key reported facts |
|---|---|---|
| Chinese Pangenome Consortium, phase 1 ([Gao et al. 2023](https://doi.org/10.1038/s41586-023-06173-7)) | 116 phased assemblies from 58 core samples of 36 minority ethnic groups | Average N50 above 35.63 Mb; the assemblies add 189 Mb of euchromatic polymorphic sequence and 1,367 protein-coding gene duplications to GRCh38; 15.9 million small variants and 78,072 SVs, of which 5.9 million and 34,223 were not in an earlier pangenome reference |
| JaSaPaGe ([Kulmanov et al. 2025](https://doi.org/10.1038/s41597-025-05652-y)) | Graph from phased diploid assemblies of 9 Saudi and 10 Japanese individuals | Found more variants in Japanese and Saudi samples with population-specific graphs; performance comparable to the HPRC graph |
| Japanese 20-haplotype graph ([Suzuki et al. 2026](https://doi.org/10.1038/s41467-026-73461-x)) | 20 near-complete haplotypes from 10 Japanese males | Gapless-contig N50 above 100 Mb; resolves complex SD regions (see 3.7) |
| Kinh Vietnamese assembly VHG1.2 ([Le et al. 2025](https://doi.org/10.3390/genes16050536)) | De novo assembly from PacBio long reads and Bionano optical maps, polished with Kinh short reads | 3.22 Gbp, QV 48, BUSCO 92%, 295 super-scaffolds, super-scaffold N50 50 kbp; many variants differ when called against VHG1.2 rather than hg38 |
| VN1K ([Tran et al. 2026](https://doi.org/10.1038/s41467-026-75375-0)) | 1,011 unrelated Vietnamese individuals; pangenome-graph-based variant detection, imputation panel | About 42 million variants, 7 million indels, 90 thousand SVs |

Note the difference in kind: VHG1.2 is a single, scaffold-level, hybrid assembly (not T2T and not phased), whereas the Chinese, Japanese and Saudi resources are haplotype-resolved assemblies that feed a graph. A Vietnamese T2T-level, phased, multi-sample graph had not been published as of December 2026, as far as could be verified.

## 3.9 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Minimizer seeding + chaining | True alignments contain a collinear chain of shared minimizers along one graph path | Read mapping to graphs; SV-level graph construction | vg Giraffe, minigraph, GraphAligner ([Rautiainen and Marschall 2020](https://doi.org/10.1186/s13059-020-02157-2)) | Repeats produce many spurious seeds; chaining scores seeds, not base-level fit; seeds shorter than a variant are lost |
| Partial-order alignment (sequence-to-graph DP) | An alignment is a path through a directed acyclic graph with additive scores ([Lee et al. 2002](https://doi.org/10.1093/bioinformatics/18.3.452)) | Base-level alignment inside a seeded region; consensus and graph polishing | vg (gapless/banded extension), GraphAligner, abPOA-style tools | Cost grows with read length × graph size; cycles (tandem repeats, inversions) need special handling |
| Li–Stephens haplotype copying | A new haplotype is a mosaic of panel haplotypes, switching with probability $\rho$ and mismatching with probability $\epsilon$ ([Li and Stephens 2003](https://doi.org/10.1093/genetics/165.4.2213)) | Phasing, imputation, haplotype-aware genotyping | Beagle, minimac4, PanGenie (HMM over panel haplotypes) | Needs a representative panel; cost scales with panel size; rare haplotypes are under-represented |
| k-mer count likelihood | Counts of k-mers unique to an allele are Poisson-like around a mean set by copy number and sequencing depth | Alignment-free genotyping of SNVs, indels and SVs known from the panel | PanGenie ([Ebler et al. 2022](https://doi.org/10.1038/s41588-022-01043-w)) | Only genotypes variants already in the panel; fails where no allele-specific k-mer is unique |
| Pileup-based genotype likelihood / neural caller | Read evidence at a site, after projection, is informative about the genotype | Small-variant calling after mapping to a graph | `vg call`, DeepVariant (pangenome-aware, *preprint*) | Projection to a linear reference discards graph context unless the caller is told about it |

**Which to choose.** For short-read cohorts of thousands of samples, use Giraffe with haplotype sampling for SNVs and indels, and add PanGenie for SVs known from the panel: both are fast and need no new assemblies. For long reads or assemblies, use seed-chain-extend graph aligners (GraphAligner, minigraph) because alignment cost dominates. Reach for a Li–Stephens-type model whenever the question is *which panel haplotype is this sample closest to* (imputation, haplotype sampling, local ancestry), and reach for k-mer likelihoods when mapping ambiguity is the problem (segmental duplications).

> **Worked example: k-mer genotype likelihood.** A biallelic SV has an ALT-specific unique k-mer and a REF-specific unique k-mer. Sample depth gives about 15 copies per allele copy (30× diploid), and a background error mean of 0.5 is assumed for an absent allele. Observed counts: ALT-specific 14, REF-specific 17. Model counts as Poisson, $P(x\mid\lambda)=e^{-\lambda}\lambda^x/x!$.
> - 0/0: expected (ALT, REF) = (0.5, 30): $P(14\mid 0.5)\,P(17\mid 30)=4.25\times10^{-16}\times3.40\times10^{-3}=1.44\times10^{-18}$.
> - 0/1: expected (15, 15): $0.1024\times0.0847=8.68\times10^{-3}$.
> - 1/1: expected (30, 0.5): $5.13\times10^{-4}\times1.30\times10^{-20}=6.68\times10^{-24}$.
>
> With a uniform prior the posterior probability of 0/1 is essentially 1 (the other two are of order $10^{-16}$ and $10^{-22}$). A weak signal changes this: for counts (4, 24) the likelihoods are 6.73×10⁻⁵ (0/0), 5.36×10⁻⁶ (0/1) and 1.84×10⁻⁴⁰ (1/1), so the posterior is 0.926 for 0/0 and 0.074 for 0/1: four ALT k-mers are better explained by errors than by a het allele at 30×. PanGenie's real model also uses local coverage and the panel haplotype HMM, so this is the core idea, not the full tool.

The same calculation in Python (`scipy.stats.poisson`; run here, it reproduces the numbers above):

```python
from scipy.stats import poisson

def kmer_posterior(alt, ref, depth=15.0, err=0.5):
    """Genotype posterior from the counts of one ALT-specific and one REF-specific k-mer."""
    expect = {"0/0": (err, 2 * depth), "0/1": (depth, depth), "1/1": (2 * depth, err)}
    lik = {g: poisson.pmf(alt, a) * poisson.pmf(ref, r) for g, (a, r) in expect.items()}
    z = sum(lik.values())
    return {g: v / z for g, v in lik.items()}

print(kmer_posterior(14, 17))   # 0/1 posterior ~ 1.0
print(kmer_posterior(4, 24))    # 0/0 about 0.926, 0/1 about 0.074
```

> **Worked example: one Li–Stephens forward pass.** Four panel haplotypes over three sites: P1 = 0 0 0, P2 = 0 1 1, P3 = 1 1 0, P4 = 1 0 1. The target is 0 1 1. Use mismatch $\epsilon = 0.01$ and switch probability $\rho = 0.1$ per step; each haplotype starts with prior 1/4. Forward value: $\alpha_{t+1}(k) = \big[(1-\rho)\,\alpha_t(k) + (\rho/4)\sum_j \alpha_t(j)\big]\,e_k$, where $e_k = 1-\epsilon$ for a match and $\epsilon$ for a mismatch.
> - Site 1 (target 0): $\alpha = 0.25\times0.99 = 0.2475$ for P1 and P2; $0.25\times0.01 = 0.0025$ for P3 and P4. Sum 0.5.
> - Site 2 (target 1): P2 gives $(0.9\times0.2475+0.025\times0.5)\times0.99=0.2329$; P1 gives $(0.9\times0.2475+0.0125)\times0.01=0.0024$; P3 gives $(0.9\times0.0025+0.0125)\times0.99=0.0146$; P4 gives $(0.9\times0.0025+0.0125)\times0.01=1.5\times10^{-4}$.
> - Site 3 (target 1) leaves P2 at 0.2137, P4 at 0.0063, P3 at 1.9×10⁻⁴ and P1 at 8.4×10⁻⁵. Normalising, the posterior that the target currently copies P2 is 0.970, P4 0.029. P2 is the only panel haplotype that matches at all three sites, so it dominates; P4 gets weight because one switch there explains the last site.

The forward pass as code (NumPy; run here, it gives the posterior 0.970 for P2 and 0.029 for P4):

```python
import numpy as np

panel = np.array([[0, 0, 0], [0, 1, 1], [1, 1, 0], [1, 0, 1]])   # rows: panel haplotypes P1..P4
target = np.array([0, 1, 1])
eps, rho = 0.01, 0.1
K = panel.shape[0]
emit = np.where(panel == target, 1 - eps, eps)                    # K x sites
alpha = emit[:, 0] / K                                            # uniform prior, first site
for t in range(1, panel.shape[1]):
    alpha = ((1 - rho) * alpha + rho / K * alpha.sum()) * emit[:, t]
print(alpha / alpha.sum())                                        # [~0, 0.970, 0.001, 0.029]
```

**Haplotype sampling and k-mer genotyping on the command line.** Giraffe's haplotype sampling selects the panel haplotypes closest to the sample's k-mers (a Li–Stephens-style choice, made on k-mer counts instead of genotypes). It needs a GBZ, a distance index, an r-index, a `.hapl` file built once per graph, and a KFF k-mer count of the reads (k = 29, to match the minimizer index). Run on the chrM graph from section 2.3 (about 2 s):

```bash
G=idx/chrM.giraffe.gbz
vg gbwt -r idx/chrM.giraffe.ri -Z $G                                    # r-index
vg haplotypes -d idx/chrM.dist -r idx/chrM.giraffe.ri -H chrM.hapl $G   # haplotype information, once per graph
mkdir -p ktmp && kmc -k29 -m2 -okff -t2 -fq hg002.fq hg002 ktmp         # reads -> hg002.kff
vg haplotypes -i chrM.hapl -k hg002.kff -g chrM.sampled.gbz \
    --num-haplotypes 4 --include-reference -d idx/chrM.dist $G
vg gbwt -Z chrM.sampled.gbz -c                                          # 6 paths: CHM13, GRCh38 and 4 sampled haplotypes
```

For a diploid human sample add `--diploid-sampling` (then `--num-haplotypes` counts candidates, 32 by default). Giraffe can also do the sampling itself and map to the personalised graph in one step; on the chrM test this took 10 s and aligned 3,300 of 3,300 reads:

```bash
vg giraffe -Z $G --haplotype-name chrM.hapl --kff-name hg002.kff -f hg002.fq -o gam -t 2 > sampled.gam
```

PanGenie genotypes known variants from read k-mers and the panel haplotypes, without alignment. Both the reference FASTA and the panel VCF must be uncompressed and the reads must not be compressed; the panel must be a phased multi-sample VCF. This command was not executed here (the flags are those of PanGenie 4.2.1 `--help`):

```bash
# not executed here
PanGenie -i reads.fq -r chm13v2.0.fa -v panel.vcf -j 8 -t 8 -s SAMPLE -o sample_pangenie
# the output VCF name starts with the -o prefix
```
