---
title: "3. Advanced"
linkTitle: "Advanced"
weight: 3
math: true
---

- **Class II is the weak point.** Accuracy is lowest for DRB1, DQA1 and DQB1 across benchmarks, because of paralogous genes (DRB3/4/5) and incomplete reference alleles. Long reads and graph-based HLA references are the fix.
- **Binding is not immunogenicity.** TESLA pooled predictions from many groups and validated them experimentally: binding affinity alone predicted poorly; presentation likelihood, peptide abundance and binding stability added most.
- **Tumours escape by losing HLA.** Loss of heterozygosity at HLA is common in lung cancer ([McGranahan et al. 2017](https://doi.org/10.1016/j.cell.2017.10.001)); a neoantigen predicted for a lost allele will not be presented. Check HLA copy number before ranking.
- **Deconvolution depends on the reference.** Accuracy changes as much with the signature matrix (which cell types, which tissue, which platform) as with the algorithm. Single-cell references from the same tissue help, and BayesPrism models tumour-specific expression explicitly.

## 3.1 TCR specificity prediction and its limits

The task: given a TCR (CDR3β, ideally also CDR3α, V/J genes) and a peptide–HLA complex, predict binding. Two regimes must be kept apart.

- **Seen epitopes.** The peptide–HLA appeared in the training data with many TCRs. Models reach useful accuracy here, because they mostly learn the motif shared by the known binders of that epitope.
- **Unseen epitopes.** The peptide–HLA never appeared in training. This is what a neoantigen or a new pathogen needs, and it is where models fail. The IMMREP23 challenge (53 teams, 398 submissions) found that most methods were close to random on unseen peptides, and also showed how test-set construction can leak information through biased negatives ([Nielsen et al. 2024](https://doi.org/10.1016/j.immuno.2024.100045); the earlier IMMREP22: [Meysman et al. 2023](https://doi.org/10.1016/j.immuno.2023.100024)). A 2025 assessment of 50 models on 21 datasets with 762 epitopes agreed: all struggled to generalise to unseen epitopes, and the choice of negative TCRs (for example, repertoires from healthy donors instead of non-binders for the same epitope) changed accuracy a lot ([Lu et al. 2025](https://doi.org/10.1038/s41592-025-02910-0)). A benchmark of 21 pre-trained models also found failure for less frequently observed epitopes ([Drost et al. 2025](https://doi.org/10.1016/j.xgen.2025.100946)); a perspective on the underlying data limits: [Hudson et al. 2023](https://doi.org/10.1038/s41577-023-00835-3).

Why it is hard: the CDR3 is one of six loops contacting the peptide–HLA; the same TCR can bind several peptides and one peptide is recognised by many different TCRs (degenerate recognition); public databases hold only a few hundred well-sampled epitopes, heavily biased to viral peptides and a few HLA alleles. **Practical rule:** treat a TCR–epitope score as a hypothesis for epitopes with abundant training data, and never as a ranking for a new neoantigen without a functional assay (tetramer, activation, ELISpot).

**Clustering in practice.** Unsupervised methods group TCRs that probably share a specificity without needing a labelled model.

- **TCRdist** computes a distance as a weighted sum of mismatch scores (a BLOSUM-derived substitution matrix) across the CDR1, CDR2, CDR2.5 and CDR3 loops, with extra weight on CDR3 ([Dash et al. 2017](https://doi.org/10.1038/nature22383)). tcrdist3 adds "meta-clonotypes", a centre plus a radius, which make public specificity groups usable for biomarker discovery ([Mayer-Blackwell et al. 2021](https://doi.org/10.7554/eLife.68605)).
- **GLIPH2** clusters CDR3β sequences that share an enriched local motif or differ by at most one amino acid at the same length, then tests each cluster for enrichment against a naive reference, expansion, shared V gene and HLA bias ([Huang et al. 2020](https://doi.org/10.1038/s41587-020-0505-4)).
- A 2025 benchmark on 190,670 human TCRs with known specificity for 2,313 epitopes found GLIPH2, ClusTCR and TCRMatch gave the purest clusters but retained fewer TCRs; DeepTCR retained and detected the most antigen-specific TCRs; GIANA and iSMART made smaller, antigen-specific clusters ([Jouannet et al. 2025](https://doi.org/10.1093/nargab/lqaf150)). Choose by the cost of errors: a purer, smaller cluster set for biomarker panels, a larger one for hypothesis generation.
- **Pitfalls.** Clusters are driven by generation probability: public, easy-to-make CDR3s cluster by chance, so always compare against a background of unrelated repertoires or against model probabilities (OLGA, [Sethna et al. 2019](https://doi.org/10.1093/bioinformatics/btz035); IGoR, [Marcou et al. 2018](https://doi.org/10.1038/s41467-018-02832-w)). A cluster is a candidate specificity group, not an identified epitope.

## 3.2 HLA typing from long reads and graph references; expression and LOH

- **Why short reads struggle.** HLA alleles differ by a few SNPs spread over 3–5 kb, and the genes have paralogues and pseudogenes, so a short read often fits several alleles and the phase between exons is lost. Typing at three or four fields therefore needs either a population-aware reference or phasing.
- **Graph references.** HLA\*LA maps reads onto a graph of known HLA haplotypes and chooses the best pair of paths, which keeps exons in phase and copes with alleles missing from a linear reference ([Dilthey et al. 2019](https://doi.org/10.1093/bioinformatics/btz235)).
- **Long reads.** A single 5–10 kb read can span a whole class I gene, so phase, introns and novel alleles come from one read. Targeted nanopore sequencing of RNA has been used to type 12 classical HLA genes ([Johansson et al. 2021](https://doi.org/10.3389/fgene.2021.635601)); amplicon or hybrid-capture long reads for DNA typing follow the same logic. The limit is the higher raw error rate of ONT: errors at a diagnostic SNP create false alleles, so require consensus from several reads per haplotype and validate against a reference typing.
- **Expression and LOH.** Typing does not tell you whether the allele is expressed. In tumours the HLA type must be combined with (i) allele-specific copy number (LOH, from LOHHLA; [McGranahan et al. 2017](https://doi.org/10.1016/j.cell.2017.10.001)) and (ii) allele-specific expression from RNA. Loss of expression of specific HLA-I alleles occurs across TCGA tumour types and, in basal-like pancreatic cancer, was associated with shorter survival; arcasHLA-quant estimates it from RNA and exome data ([Filip et al. 2023](https://doi.org/10.1186/s13073-023-01154-x)). A neoantigen presented by an allele that the tumour has lost or silenced is useless.

## 3.3 Pharmacogenomic HLA associations in Southeast Asia

HLA genotypes predict severe cutaneous adverse reactions (SCARs), the best-established clinical use of immunogenomics.

- **HLA-B\*15:02 and carbamazepine.** The association with Stevens–Johnson syndrome (SJS) and toxic epidermal necrolysis (TEN) was first shown in Han Chinese ([Chung et al. 2004](https://doi.org/10.1038/428486a)). A retrospective case–control study of 37 carbamazepine-treated patients in southern Vietnam found HLA-B\*15:02 raised the risk of SJS 12.5-fold (p = 0.017) with no effect on mild cutaneous reactions, and reported a number needed to test of two and a number needed to genotype of nine ([Nguyen et al. 2023](https://doi.org/10.3389/fphar.2023.1217516)). Treat that odds ratio with caution: 37 patients from one region, retrospective, so the confidence interval is wide; the authors themselves call for cost-effectiveness studies, and they add a meta-analysis of Vietnamese studies to validate the result. The variant is common in the region, so its frequency, not just its odds ratio, sets the screening benefit.
- **HLA-B\*58:01 and allopurinol.** A living systematic review of 24 case–control studies with 13,719 patients gave a pooled odds ratio of 117.6 (95% CI 70.3–196.8) for allopurinol SCARs, and a carrier prevalence of 12.9% in South and Southeast Asian populations against 2.3% in White populations in Europe ([Pham et al. 2025](https://doi.org/10.1038/s41598-025-16062-w)). Pre-treatment genotyping reduced allopurinol hypersensitivity in a national prospective cohort in Taiwan ([Ko et al. 2015](https://doi.org/10.1136/bmj.h4848)); for Asian-wide clinical use see [Sukasem et al. 2016](https://doi.org/10.3389/fphar.2016.00186).
- **Why a strong odds ratio is not enough.** Penetrance is low (most carriers never react), so a test has high negative predictive value but low positive predictive value, the same arithmetic as the PPV example in [chapter 9](../../cancer-genomics/3-advanced/#38-worked-example-ppv-and-npv-of-a-multi-cancer-early-detection-test). The decision to screen depends on carrier frequency, the cost of testing and the availability of an alternative drug.

## 3.4 Repertoire statistics: rarefaction, Hill numbers and overlap

A repertoire is an abundance vector $(n_1,\dots,n_S)$ of clone counts summing to $N$. Three tools turn it into comparable numbers.

**Hill numbers** of order $q$, with $p_i = n_i/N$:

$$
{}^{q}D = \Big(\sum_i p_i^{\,q}\Big)^{1/(1-q)} ,
$$

the "effective number of equally abundant clones". $q=0$ is richness (counts every clone), $q=1$ is $\exp(H)$, the exponential of Shannon entropy, and $q=2$ is the inverse Simpson index $1/\sum p_i^2$, which is dominated by the largest clones. Reporting several orders at once (a diversity profile) shows rank changes that a single index hides ([Greiff et al. 2015](https://doi.org/10.1186/s13073-015-0169-8) used such profiles to separate immune states).

**Rarefaction** computes the expected richness in a random subsample of $m$ cells:

$$
E[S_m] = \sum_{i=1}^{S}\Big[1 - \binom{N-n_i}{m}\Big/\binom{N}{m}\Big].
$$

It answers "what would this sample show at the depth of the smaller one?", and avoids the depth artefact noted in section 1.3.

**Morisita–Horn overlap** between samples $X$ and $Y$ compares abundances of shared clones:

$$
C_{MH} = \frac{2\sum_i p_{X,i}\,p_{Y,i}}{\sum_i p_{X,i}^2 + \sum_i p_{Y,i}^2}.
$$

It is 0 for no shared clones and 1 for identical frequencies, and it weights big clones heavily, unlike Jaccard (shared clones divided by clones in either sample), which counts a singleton the same as the dominant clone.

> **Worked example: two repertoires of 100 cells.** Sample A has clones of 50, 30 and 20 cells. Sample C has one clone of 70 cells and ten clones of 3 cells.
>
> | | A | C |
> |---|---|---|
> | $q=0$ | 3 | 11 |
> | $q=1$ | $\exp(1.030) = 2.80$ | $\exp(1.302) = 3.68$ |
> | $q=2$ | $1/(0.25+0.09+0.04) = 2.63$ | $1/(0.49 + 10 \times 0.0009) = 2.00$ |
>
> C has more clones at $q=0$ and $q=1$, but at $q=2$ it is less diverse than A, because the 70-cell clone dominates. The ranking flips with $q$, so one number would mislead. Rarefying to 10 cells gives expected richness 2.88 for A and 3.73 for C; at 20 cells it is 2.99 and 5.92. A is nearly saturated at 3 clones, and C keeps rising towards 11 as more cells are drawn: C's low-abundance tail is the part that depends on depth.

> **Worked example: overlap.** Four clone types seen in two samples. $X = (50, 30, 20, 0)$ and $Y = (10, 0, 40, 50)$ cells, so $p_X = (0.5, 0.3, 0.2, 0)$ and $p_Y = (0.1, 0, 0.4, 0.5)$. Cross term: $\sum p_X p_Y = 0.05 + 0 + 0.08 + 0 = 0.13$. Squares: $\sum p_X^2 = 0.38$ and $\sum p_Y^2 = 0.42$. So $C_{MH} = 2 \times 0.13/(0.38 + 0.42) = 0.325$. Jaccard counts the 2 shared of 4 clones, 0.50. The two indices differ because only a minor share of Y's cells belongs to clones also found in X, and Morisita–Horn sees that.

Always rarefy (or use coverage-based methods) before comparing overlap, because deeper samples share more rare clones by chance.

## 3.5 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Generative V(D)J model (probabilistic recombination) | Segment choice, trimming and insertions are independent random events | Generation probability of a CDR3, public vs. private clones, background for clustering | OLGA, IGoR | Needs a reference trained on non-productive sequences; excludes selection |
| Distance-based clustering (BLOSUM-weighted CDR distances) | Similar CDRs share specificity | Specificity groups, meta-clonotypes | TCRdist, tcrdist3, ClusTCR | Radius choice; false clusters from high-Pgen sequences |
| Motif enrichment with Fisher's exact test | A shared motif over-represented against a reference marks one specificity | Antigen-associated clusters | GLIPH2 | Reference choice; HLA effects confound |
| Neural nets on peptide–HLA | Binding rules transfer between peptides of one allele | Class I/II binding and presentation | NetMHCpan-4.1, NetMHCIIpan-4.0 | Binding is not immunogenicity |
| Deep sequence models of TCR–peptide pairs | Training epitopes cover the test space | TCR specificity for seen epitopes | ERGO-II, TITAN, many others | Near random on unseen epitopes (IMMREP23) |
| Non-negative or SVR deconvolution | Bulk = non-negative sum of cell-type profiles | Immune cell fractions | CIBERSORTx, quanTIseq | Depends on the signature matrix |
| Bayesian deconvolution | Cell-type reference plus tumour-specific expression | Tumour bulk RNA with scRNA reference | BayesPrism | Needs a matched single-cell reference |
| Attribute bagging (ensemble of classifiers over SNPs) | HLA alleles are tagged by nearby SNPs | HLA imputation from arrays | HIBAG | Needs an ancestry-matched reference panel |
| Hill-number and Chao estimators | Sampling is multinomial; unseen clones inferred from singletons and doubletons | Diversity, rarefaction, richness | Chao1, iNEXT, immunarch | Rare-clone estimates are unstable at low depth |

**Which to choose.** For a new neoantigen use binding or presentation predictors to shortlist peptides and an assay to test T-cell response, not a TCR–epitope model. For TCR specificity clusters use distance clustering with a Pgen-aware background. For diversity use Hill numbers at $q=0,1,2$ on rarefied data, plus an estimator such as Chao1 for richness. For deconvolution pick the method whose reference matches your tissue.

## 3.6 Code: diversity, rarefaction and overlap

The formulas of section 3.4 in NumPy and SciPy. This runs as is and reproduces the worked examples (A = 50, 30, 20 cells; C = one clone of 70 and ten of 3).

```python
import numpy as np
from scipy.special import comb

def hill(n, q):
    p = np.asarray(n, float) / np.sum(n); p = p[p > 0]
    return np.exp(-(p * np.log(p)).sum()) if q == 1 else (p ** q).sum() ** (1 / (1 - q))

def rarefy(n, m):                      # expected richness in a subsample of m cells
    n = np.asarray(n); N = n.sum()
    return (1 - comb(N - n, m) / comb(N, m)).sum()

def morisita_horn(x, y):
    px, py = np.asarray(x, float) / sum(x), np.asarray(y, float) / sum(y)
    return 2 * (px * py).sum() / ((px ** 2).sum() + (py ** 2).sum())

def chao1(n):
    n = np.asarray(n); f1, f2 = (n == 1).sum(), (n == 2).sum()
    return (n > 0).sum() + f1 ** 2 / (2 * f2)

A, C = [50, 30, 20], [70] + [3] * 10
print([(q, round(hill(A, q), 2), round(hill(C, q), 2)) for q in (0, 1, 2)])
print(round(rarefy(A, 10), 3), round(rarefy(C, 10), 3))
print(round(morisita_horn([50, 30, 20, 0], [10, 0, 40, 50]), 3))
print(chao1([1] * 500 + [2] * 100 + [5] * 200))
```

Output (run, December 2026): Hill numbers 3.0/11.0, 2.8/3.68 and 2.63/2.0 for $q = 0, 1, 2$ (the ranking flips at $q = 2$); rarefied richness at 10 cells 2.881 for A and 3.735 for C; Morisita–Horn 0.325; Chao1 2050.0 for 500 singletons, 100 doubletons and 200 larger clones (the example of section 1.3). For real repertoires the immunarch or iNEXT packages do the same with confidence intervals.

## 3.7 Code: neoantigen candidates with pVACseq

Two pieces: enumerate the mutant peptides (reproducing the count of section 1.5), then run pVACseq on a VEP-annotated VCF.

```python
def mutant_peptides(protein, pos, lengths=(8, 9, 10, 11)):   # pos is 0-based
    out = set()
    for L in lengths:
        for s in range(pos - L + 1, pos + 1):
            if s >= 0 and s + L <= len(protein):
                out.add(protein[s:s + L])
    return out

protein = "M" + "ACDEFGHIKLMNPQRSTVWY" * 3      # a toy 61-residue protein
n = len(mutant_peptides(protein, 30))
print(n, n * 6)                                  # 38 peptides, 228 peptide-allele pairs
```

```bash
# not executed here; requires VEP with the Frameshift and Wildtype plugins, pVACtools
# and a NetMHCpan installation or the IEDB tools (see the pVACtools documentation)
vep --input_file somatic.vcf --output_file somatic.vep.vcf --format vcf --vcf \
    --symbol --terms SO --tsl --hgvs --fasta GRCh38.fa --offline --cache \
    --plugin Frameshift --plugin Wildtype
pvacseq run somatic.vep.vcf TUMOR_SAMPLE "HLA-A*02:01,HLA-A*24:02,HLA-B*07:02,HLA-B*15:02,HLA-C*07:02,HLA-C*08:01" \
    NetMHCpan pvacseq_out -e1 8,9,10,11 -t 8 --normal-sample-name NORMAL_SAMPLE
```

The first block returns 38 peptides and 228 pairs, matching the worked example. In the pVACseq command the allele list must be the patient's own typing (section 2.1 C, from the normal sample), and the VCF needs tumour RNA coverage fields added (`vcf-expression-annotator`) if expression filtering is wanted. Check `pvacseq run --help` for the algorithm names accepted by your version; the HLA alleles above are placeholders, not a recommendation.

## 3.8 Code: deconvolution as non-negative least squares

The two-gene example of section 1.4 solved the way CIBERSORT-style methods do, with the non-negativity constraint (SciPy). It runs as is.

```python
import numpy as np
from scipy.optimize import nnls

S = np.array([[100, 10],      # gene X: T cell, B cell
              [20, 200]], float)   # gene Y
bulk = np.array([64, 92], float)
f, resid = nnls(S, bulk)
print(f.round(3), round(resid, 6))   # [0.6 0.4] 0.0
```

The solution is $f_T = 0.6$, $f_B = 0.4$ with zero residual, as derived by hand. With hundreds of genes the residual is no longer zero and the signature matrix dominates accuracy: change a row of `S` by 20% and watch the fractions move.
