---
title: "3. Advanced"
linkTitle: "Advanced"
weight: 3
math: true
---

## 3.1 Calling across technologies

DeepSomatic ([Park et al. 2025](https://doi.org/10.1038/s41587-025-02839-x)) extends DeepVariant to tumour–normal and tumour-only calling on Illumina, PacBio and ONT data, including FFPE. Rankings of somatic callers depend on purity, depth and region; benchmark on a truth set close to your samples. Calling on CHM13 reduces false-positive somatic SVs in regions that GRCh38 represents badly.

## 3.2 Clonal evolution

Cluster mutations by CCF to infer clones (PyClone-VI, [Gillis and Roth 2020](https://doi.org/10.1186/s12859-020-03919-2)), then order clones into a tree using the pigeonhole rule: a child clone's CCF cannot exceed its parent's, and two sibling clones' CCFs cannot sum to more than their parent's. Multi-region sequencing, as in TRACERx ([Jamal-Hanjani et al. 2017](https://doi.org/10.1056/NEJMoa1616288)), separates mutations shared by all regions (truncal) from regional ones. Pan-cancer whole genomes: PCAWG ([2020](https://doi.org/10.1038/s41586-020-1969-6)); timing of driver mutations and whole-genome doubling across PCAWG: [Gerstung et al. 2020](https://doi.org/10.1038/s41586-019-1907-7).

## 3.3 Actionability

Variants are tiered by clinical evidence using the AMP/ASCO/CAP guideline ([Li et al. 2017](https://doi.org/10.1016/j.jmoldx.2016.10.002)): tier I strong clinical significance, II potential, III unknown, IV benign or likely benign. Evidence comes from OncoKB ([Chakravarty et al. 2017](https://doi.org/10.1200/PO.17.00011)) and CIViC ([Griffith et al. 2017](https://doi.org/10.1038/ng.3774)). Germline findings in a tumour–normal pair need their own consent and reporting pathway.

## 3.4 Liquid biopsy

Tumour DNA circulates in plasma (ctDNA), often below 1% of cell-free DNA. Three families of methods:

- **Targeted mutation detection** with error suppression: CAPP-Seq ([Newman et al. 2014](https://doi.org/10.1038/nm.3519)) with unique molecular identifiers and consensus reads.
- **Fragmentomics**: fragment-size and position patterns genome-wide, as in DELFI ([Cristiano et al. 2019](https://doi.org/10.1038/s41586-019-1272-6)).
- **Methylation** of cfDNA, which also reveals tissue of origin (see [DNA methylation](../../dna-methylation/3-advanced/#34-reference-atlases-and-cfdna)).

> **Worked example: why minimal residual disease tests track many mutations.** 10 ng of cfDNA holds about $10\,\text{ng} / 3.3\,\text{pg} \approx 3{,}000$ haploid genome copies. At a tumour fraction of 0.1%, a heterozygous mutation is present on about $3000 \times 0.001 \times 0.5 = 1.5$ molecules, so with Poisson sampling there is a $e^{-1.5} = 22\%$ chance that not a single mutant molecule is in the tube, whatever the sequencing depth. Tracking 20 patient-specific mutations raises the expected count to 30 molecules and makes a complete miss essentially impossible. This is the logic of tumour-informed assays ([Reinert et al. 2019](https://doi.org/10.1001/jamaoncol.2019.0528)) and of integrating thousands of mutations genome-wide ([Zviran et al. 2020](https://doi.org/10.1038/s41591-020-0915-3)).

Sequence matched white blood cells to remove clonal haematopoiesis variants, which otherwise look like tumour mutations in plasma ([Razavi et al. 2019](https://doi.org/10.1038/s41591-019-0652-7)).

## 3.5 Long-read tumour genomes

Short reads (150 bp) cannot span most repeats, so somatic SVs in repetitive or highly rearranged regions are called from indirect evidence (split reads, read-pair distance, depth). A 15–30 kb PacBio HiFi or ONT read crosses a breakpoint together with the sequence on both sides, which brings four gains:

- **Breakpoint resolution and complex events.** Calling is done with tumour–normal-aware callers such as Sniffles2 in mosaic mode ([Smolka et al. 2024](https://doi.org/10.1038/s41587-023-02024-y)) and nanomonsv, which targets somatic SVs including insertions and retrotransposition ([Shiraishi et al. 2023](https://doi.org/10.1093/nar/gkad526)). A multi-platform benchmark of somatic SV calling in COLO829 gives a reference set and shows how much each platform misses ([Espejo Valle-Inclán et al. 2022](https://doi.org/10.1016/j.xgen.2022.100139)). Review of long-read SV detection in cancer: [Sakamoto et al. 2021](https://doi.org/10.1016/j.csbj.2021.07.030).
- **Chromothripsis.** Here one catastrophic event shatters a chromosome and rejoins the pieces at random ([Stephens et al. 2011](https://doi.org/10.1016/j.cell.2010.11.055)). The signature is tens to hundreds of clustered breakpoints with the copy number oscillating between two states. In PCAWG it was found in more than half of the tumours of several cancer types ([Cortés-Ciriano et al. 2020](https://doi.org/10.1038/s41588-019-0576-7)). Short reads give the breakpoints but not their order; long reads can link several breakpoints on one molecule and so order the fragments.
- **Phased methylation.** A single ONT or HiFi read carries both the SV and the 5mC calls, so methylation can be assigned to the tumour haplotype. In a nanopore cohort of 189 tumours with 41 matched normals, phasing exposed allele-specific methylation (including recurrent regions at *RET* and *CDKN2A*), germline *MLH1* promoter methylation in Lynch syndrome, and *BRCA1* or *RAD51C* promoter methylation as a likely route to homologous-recombination deficiency where no coding driver was found ([O'Neill et al. 2024](https://doi.org/10.1016/j.xgen.2024.100674)).
- **Extrachromosomal DNA (ecDNA).** Circular, acentric amplified DNA drives high-copy oncogene amplification, uneven segregation and rapid resistance. ecDNA-type amplifications are found in a large fraction of tumours across types and carry a worse prognosis ([Kim et al. 2020](https://doi.org/10.1038/s41588-020-0678-2)). AmpliconArchitect builds a breakpoint graph from short-read WGS and searches it for cyclic paths ([Deshpande et al. 2019](https://doi.org/10.1038/s41467-018-08200-y)); CoRAL does the same from long reads with quadratic programming and resolves structures that short reads leave ambiguous ([Zhu et al. 2024](https://doi.org/10.1101/gr.279131.124)). A circular structure is a hypothesis: confirm with a read that spans the head-to-tail junction, or with FISH or Circle-seq.

**Decision rule.** Use short reads for SNVs, indels and CNV at 60–100× in the tumour: long reads are still costlier per base and have a higher indel error rate. Add long reads when the question is an SV or rearrangement (a fusion, an amplicon, a suspected chromothripsis), phased methylation or haplotype, and the sample has enough high-molecular-weight DNA, which FFPE usually does not.

## 3.6 Single-cell copy number and spatial clonal maps

Bulk sequencing returns an average over cells, so a 20% subclone with a one-copy gain is a small shift in logR. Single cells resolve it directly.

- **Single-cell DNA (scDNA).** Shallow whole-genome sequencing of thousands of cells (about 0.01–0.1× each) gives copy number in bins of hundreds of kb ([Navin et al. 2011](https://doi.org/10.1038/nature09807)). Each cell is too sparse for SNVs, so cells are grouped by copy-number profile and clones are phased by tree building. With DLP+ and similar libraries, clone sizes can be tracked through time ([Salehi et al. 2021](https://doi.org/10.1038/s41586-021-03648-3); decomposition and replication state: [Laks et al. 2019](https://doi.org/10.1016/j.cell.2019.10.026)). The main artefacts are doublets (two cells look like a tumour with ploidy 4) and S-phase cells, whose partly replicated genome mimics gains.
- **Copy number from scRNA-seq.** inferCNV ([Tirosh et al. 2016](https://doi.org/10.1126/science.aad0501)) and CopyKAT ([Gao et al. 2021](https://doi.org/10.1038/s41587-020-00795-2)) smooth expression along chromosomal position and call runs of up- or down-regulation relative to normal cells (T cells, fibroblasts) as gains and losses. Numbat adds haplotype-aware allele counts, so that an allelic imbalance supports a copy-number call and copy-neutral LOH becomes visible ([Gao et al. 2022](https://doi.org/10.1038/s41587-022-01468-y)). Expression-only methods cannot call small events, copy-neutral LOH or low-amplitude changes, and a gene-dense region with strong expression programmes can mimic a gain: always include a diploid reference population and check against matched WGS where possible.
- **Spatial maps.** CalicoST infers allele-specific copy number from spatial transcriptomics spots and clusters spots into clones that can be drawn on the tissue ([Ma et al. 2024](https://doi.org/10.1038/s41592-024-02438-9)). Visium-type spots hold several cells, so the signal is a mixture, and the model must estimate spot purity too. The single-cell and spatial chapters cover the expression side.

## 3.7 Germline testing and microsatellite instability in tumour–normal workflows

A tumour–normal pair is also a germline test. About 8% of adults with cancer in a pan-cancer study of 10,389 tumours carried a pathogenic or likely pathogenic germline variant in a cancer-predisposition gene ([Huang et al. 2018](https://doi.org/10.1016/j.cell.2018.03.039)); *BRCA1/2*, *ATM*, *CHEK2*, *PALB2* and the mismatch-repair genes are the usual findings.

- **What to report.** Pathogenic variants in the ACMG secondary findings list (v3.3 is the current version, [Lee et al. 2025](https://doi.org/10.1016/j.gim.2025.101454); v3.2: [Miller et al. 2023](https://doi.org/10.1016/j.gim.2023.100866)) are returned only with consent. Variants in genes that guide treatment (*BRCA1/2* for PARP inhibitors) are reported as part of the clinical indication.
- **How to find them.** Call germline variants from the *normal* BAM (GATK HaplotypeCaller or DeepVariant) and classify with ACMG/AMP criteria. A somatic variant with VAF near 0.5 or 1.0 in both samples is germline; a "somatic" call in a gene with a known germline hotspot deserves a check of the normal.
- **Second hits.** Check the tumour for loss of the other allele (LOH or a somatic mutation). A germline *BRCA2* variant with biallelic loss in the tumour is a stronger biomarker than the variant alone, and the SBS3/HRDetect score gives independent support.
- **Lynch syndrome** (*MLH1*, *MSH2*, *MSH6*, *PMS2*) leaves microsatellite instability (MSI) in the tumour. Constitutional *MLH1* promoter methylation or tumour-only somatic *MLH1* hypermethylation can produce the same MSI pattern: the long-read cohort above saw germline promoter methylation directly.

**MSI calling.** Microsatellites (short tandem repeats) are copied by polymerase that slips; the mismatch-repair system fixes the slips. Without repair, repeat lengths in tumour reads become variable. MSIsensor-pro compares the distribution of repeat lengths at each homopolymer or short-repeat site against a baseline and works without a matched normal ([Jia et al. 2020](https://doi.org/10.1016/j.gpb.2020.02.001)).

> **Worked example: an MSI score.** A WES run evaluates 1,000 microsatellite sites with enough reads. 48 are flagged unstable. The score is the percentage of unstable sites: $48/1000 = 4.8\%$. A score is meaningful only against a threshold calibrated for your assay with IHC or PCR results on the same tumour type; do not borrow a cut-off from another capture kit. Low purity pushes the score down, because normal cells contribute stable repeat lengths, so report purity next to MSI.

## 3.8 Worked example: PPV and NPV of a multi-cancer early detection test

A multi-cancer early detection (MCED) test looks for ctDNA signals (methylation, fragment size) in the plasma of people without symptoms. Its value is set by the **positive predictive value** (PPV), the chance that a positive result is a cancer, and PPV depends strongly on how common cancer is in the tested group.

{{< figure src="images/guide/g9_mced_workflow.png" caption="**Fig. 9.4 | A multi-cancer early detection workflow.** **1**, Blood is drawn from an asymptomatic adult. **2**, Plasma is separated by centrifugation and cell-free DNA is extracted; the tumour-derived fraction (ctDNA) is a small minority of the total. **3**, Several signals are read from the same cell-free DNA: methylation patterns, the fragment-length distribution (the mode near 166 bp, with shorter tumour-derived fragments), copy-number changes and somatic mutations. **4**, A classifier trained on those features returns a cancer signal and, where one is detected, a predicted tissue of origin. **5**, A positive result is not a diagnosis: it sends the person to imaging and, if indicated, a tissue biopsy. Every quantity in the sections below describes the last arrow of this chain, and the positive predictive value of that arrow is set by prevalence in the population tested (Fig. 9.5). Schematic. Created in BioRender.com." >}}

Take the prospective Vietnamese study of the SPOT-MAS test, with 9,024 eligible asymptomatic adults aged 40 or over: sensitivity 70.83% and specificity 99.71%, with an observed PPV of 39.53% (17 of 43 positives had a cancer confirmed) and NPV of 99.92% ([Nguyen et al. 2025](https://doi.org/10.1186/s12916-025-03929-y)). Let $\mathrm{Se}$ be sensitivity, $\mathrm{Sp}$ specificity and $\pi$ prevalence. Bayes' rule gives

$$
\mathrm{PPV} = \frac{\mathrm{Se}\,\pi}{\mathrm{Se}\,\pi + (1-\mathrm{Sp})(1-\pi)}, \qquad
\mathrm{NPV} = \frac{\mathrm{Sp}\,(1-\pi)}{\mathrm{Sp}\,(1-\pi) + (1-\mathrm{Se})\,\pi}.
$$

For $\pi = 0.005$ (500 cancers per 100,000 people): true positives $= 0.7083 \times 0.005 = 0.003542$; false positives $= 0.0029 \times 0.995 = 0.002886$; PPV $= 0.003542/(0.003542 + 0.002886) = 0.551$. Per 100,000 people that is 354 true positives, 289 false positives and 146 missed cancers. Repeating the arithmetic across prevalences (computed in Python):

| Prevalence | PPV | NPV |
|---|---|---|
| 0.05% | 10.9% | 99.985% |
| 0.1% | 19.7% | 99.971% |
| 0.5% | 55.1% | 99.853% |
| 1% | 71.2% | 99.705% |
| 5% | 92.8% | 98.484% |

The false-positive count barely changes (about 275 to 290 per 100,000) because it is set by specificity, while the true-positive count rises with prevalence. The study's own PPV of 39.5% corresponds to roughly 0.27% prevalence (24 cancers in 9,024 people is implied by 17 detected out of a sensitivity of 70.83%), where the same formula returns 39.8%. Three cautions: sensitivity is much lower for stage I than for later stages in most MCED reports, and confidence intervals here are wide (sensitivity 95% CI 50.8–85.1% on 24 cancers); a positive MCED result needs imaging work-up, whose cost and harm count against the test; and tissue-of-origin accuracy was only 52.9% in this study, so a positive result does not say where to look. SPOT-MAS is a commercial test, and the conflict of interest is real: read the competing-interests statement of the paper and prefer independent replication before generalising. For a comparison with a methylation-based MCED test in a large case–control study, see [Klein et al. 2021](https://doi.org/10.1016/j.annonc.2021.05.806). Fig. 9.5 shows the whole curve and the split of results at 0.5% prevalence.

{{< figure src="images/guide/g9_mced_ppv.png" caption="**Fig. 9.5 | The positive predictive value of a screening test depends on prevalence.** Computed from Bayes' rule with sensitivity 70.83% (the SPOT-MAS value used in the worked example). **a**, PPV against cancer prevalence for four specificities; black point, the observed PPV of 39.5%, which corresponds to a prevalence of about 0.27% at specificity 99.71%. **b**, Expected results per 100,000 people tested at 0.5% prevalence and specificity 99.71%: 354 true positives, 289 false positives and 146 missed cancers (PPV 55.1%). Curves are computed from the formula, not simulated." >}}

## 3.9 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Binomial likelihood of ALT reads | Reads are independent draws with probability equal to VAF | Somatic SNV/indel detection, power calculations | Mutect2 (log-odds of somatic vs. error), VarScan | Real noise is overdispersed; the binomial is overconfident |
| Beta-binomial | VAF varies from site to site (Beta prior) | Error-aware SNV calls, panel-of-normals noise, CCF clustering | Mutect2 prior, PyClone-VI, SciClone | Needs a concentration parameter estimated from data |
| CNN on read pileups | Artefacts and true variants have learnable image patterns | Somatic SNV/indel calls across short and long reads | DeepSomatic, NeuSomatic | Training data must resemble your platform and purity |
| HMM or segmentation of logR/BAF | Copy number is piecewise constant between breakpoints | Allele-specific copy number | ASCAT, FACETS, TITAN, PURPLE, circular binary segmentation ([Olshen et al. 2004](https://doi.org/10.1093/biostatistics/kxh008); [Ha et al. 2014](https://doi.org/10.1101/gr.180281.114)) | Short segments, low purity, high ploidy |
| Non-negative matrix factorisation (NMF) | Spectra are non-negative sums of a few processes | De novo signature extraction ([Alexandrov et al. 2013](https://doi.org/10.1016/j.celrep.2012.12.008)); SigProfilerExtractor ([Islam et al. 2022](https://doi.org/10.1016/j.xgen.2022.100179)) | SigProfiler, SignatureAnalyzer | Needs many samples; rank selection is unstable |
| Dirichlet-process mixture (clustering of CCF) | Mutations fall into an unknown number of clones | Clonal architecture ([Roth et al. 2014](https://doi.org/10.1038/nmeth.2883)) | PyClone, PyClone-VI, SciClone | Depends on correct copy number and purity |
| Bayesian purity/ploidy fitting | Copy-number segments sit on integers once purity and ploidy are right | Joint purity/ploidy estimate | ASCAT, PURPLE, Battenberg ([Nik-Zainal et al. 2012](https://doi.org/10.1016/j.cell.2012.04.024)) | Multiple solutions; check with clonal VAF |

**Which to choose.** For SNV calling at low VAF use a beta-binomial or learned model (not a plain binomial); for clones, run a Dirichlet-process or variational mixture on CCFs after copy number is fixed; for signatures, use NMF only for discovery with at least dozens of samples and refit against COSMIC with non-negative least squares for single tumours.

> **Worked example: why the beta-binomial matters.** At depth 60 and a true error rate of 0.002, the chance of at least 3 ALT reads under a binomial is $2.5 \times 10^{-4}$. Allow the error rate to vary between sites as Beta(0.2, 99.8) (same mean 0.002, concentration 100), and the same probability becomes $5.9 \times 10^{-3}$, 24 times higher. Over a 30 Mb exome-sized target that is the difference between a handful and thousands of false candidates, which is why the panel of normals and an overdispersed noise model matter.

## 3.10 Code: cancer cell fraction with an explicit multiplicity

Section 1.2 gave $\mathrm{CCF} = \mathrm{VAF}\,[p\,CN_t + 2(1-p)]/(p\,m)$ and section 1.4 the multiplicity $m$ (copies carrying the mutation). In practice $m$ is unknown; a common choice is the integer $1 \le m \le CN_t$ whose expected VAF makes the observed ALT count most likely, with CCF then capped at 1. This runs as is (NumPy and SciPy).

```python
import numpy as np
from scipy.stats import binom

def expected_vaf(p, cn_t, m):
    return p * m / (p * cn_t + 2 * (1 - p))

def ccf_best_multiplicity(alt, depth, p, cn_t):
    ms = np.arange(1, max(cn_t, 1) + 1)
    loglik = binom.logpmf(alt, depth, expected_vaf(p, cn_t, ms))
    m = int(ms[np.argmax(loglik)])
    ccf = (alt / depth) * (p * cn_t + 2 * (1 - p)) / (p * m)
    return m, min(ccf, 1.0)

# purity 0.6, tumour copy number 4, 19 ALT reads of 100
print([round(expected_vaf(0.6, 4, m), 3) for m in (1, 2, 3)])   # [0.187, 0.375, 0.562]
print(ccf_best_multiplicity(19, 100, 0.6, 4))                   # (1, 1.0)
```

The expected VAFs for $m = 1, 2, 3$ match the 0.19, 0.38, 0.56 of section 1.4. An observed VAF of 0.19 at a 4-copy locus is best explained by one mutant copy, with CCF about 1: a clonal mutation that arose after the gain. Choosing $m$ by maximum likelihood is a point estimate; PyClone-VI instead keeps the uncertainty in $m$ and in CCF.

## 3.11 Code: why a plain binomial under-counts false candidates

The beta-binomial example in section 3.9 can be reproduced with SciPy. The mean error rate is 0.002 in both models; only the between-site spread differs.

```python
from scipy.stats import binom, betabinom

depth, err, conc = 60, 0.002, 100
p_binom = binom.sf(2, depth, err)                              # P(ALT >= 3)
p_bb = betabinom.sf(2, depth, err * conc, (1 - err) * conc)    # Beta(0.2, 99.8)
print(f"binomial {p_binom:.2e}  beta-binomial {p_bb:.2e}  ratio {p_bb / p_binom:.0f}")
# binomial 2.51e-04  beta-binomial 5.95e-03  ratio 24
```

Output (run, December 2026): $2.51\times10^{-4}$ and $5.95\times10^{-3}$, a ratio of 24, the same as the worked example in section 3.9.

## 3.12 Code: microsatellite instability with MSIsensor-pro

This is the workflow behind the MSI score of section 3.7. Flags follow the MSIsensor-pro documentation; not executed here, so confirm with `msisensor-pro --help` for your version.

```bash
# 1. list microsatellite sites once per reference (homopolymers and short repeats)
msisensor-pro scan -d GRCh38.d1.vd1.fa -o microsatellites.list

# 2a. tumour with matched normal
msisensor-pro msi -d microsatellites.list -n normal.bam -t tumor.bam -o msi_pair

# 2b. tumour only, against a baseline built from normals of the SAME assay
msisensor-pro baseline -d microsatellites.list -i normals_config.txt -o baseline_dir
msisensor-pro pro -d baseline_dir/microsatellites.list_baseline   # file name inside baseline_dir may differ by version -t tumor.bam -o msi_tonly
```

The first lines of the output file give the number of evaluated sites, the number of unstable sites and the percentage (the score of the worked example in 3.7). Interpret it only against a threshold calibrated on your capture kit, and report purity beside it.
