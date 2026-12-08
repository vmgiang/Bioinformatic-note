---
title: "2. Intermediate: the workflow"
linkTitle: "Intermediate"
weight: 2
math: true
---

## 2.1 Pipeline

| Step | Tool | Why | Pitfall |
|---|---|---|---|
| 1. Genotypes | PLINK2, imputation panel matched to the cohort | Dosages for common variants (MAF at least 1% or a minor-allele-count floor) | Low-MAF variants with few carriers give unstable slopes; tests are dominated by outliers |
| 2. Expression or other phenotype | Salmon/STAR counts, TMM or size-factor scaling, then inverse-normal transform | Stable, comparable scale | Using TPM in a count model; skipping the per-gene rank transform |
| 3. Filter features | Expression thresholds (for example at least 6 reads and 0.1 TPM in at least 20% of samples; thresholds vary by study) | Remove genes with too little signal to test | Different filters make results non-comparable across studies |
| 4. Hidden factors | PEER ([Stegle et al. 2012](https://doi.org/10.1038/nprot.2011.457)) or principal components of expression | Remove batch, cell-composition and technical variation | Too many factors absorb real signal; PEER factors correlated with genotype can remove true eQTLs |
| 5. Known covariates | Genotype PCs (ancestry), sex, genotyping or sequencing batch, age, estimated cell proportions | Control confounding | Cell-type proportions are mediators of some effects; adjusting removes them |
| 6. Cis mapping | tensorQTL, FastQTL, QTLtools ([Delaneau et al. 2017](https://doi.org/10.1038/ncomms15452)) | Fast regression for every gene–SNP pair within 1 Mb of the TSS | Permutation schemes must keep covariates fixed and permute phenotypes only |
| 7. Gene-level significance | Permutation p-value or beta approximation, then Storey q-values | eGene list at FDR 5% | Forgetting the multiple-testing correction across genes, not just across SNPs |
| 8. Independent signals | Forward–backward conditional analysis (tensorQTL `cis_independent`) | Allelic heterogeneity | Each round needs a fresh nominal threshold per gene |
| 9. Fine-mapping | SuSiE (section 3.1) | Credible sets | LD reference must match the QTL sample |
| 10. Integrate with GWAS | coloc, SMR, TWAS, MR (section 3) | Link to disease | Ancestry mismatch, LD confounding |

**Covariates in practice.** GTEx v8 modelled each tissue with genotype principal components, sex, sequencing platform and protocol, and a number of PEER factors that increased with tissue sample size ([GTEx Consortium 2020](https://doi.org/10.1126/science.aaz1776)). As a rule, add factors while the number of eGenes keeps rising, and stop when it plateaus; always include genotype PCs even when the cohort looks homogeneous, because subtle structure creates false eQTLs at variants whose frequency differs by sub-population.

## 2.2 Cis and trans in the pipeline

Cis mapping is run per gene over a window and uses the permutation scheme above. **Trans mapping** tests all variants against all genes; the test count is roughly $10^6 \times 2 \times 10^4 = 2 \times 10^{10}$, so a Bonferroni threshold is about $0.05/(2 \times 10^{10}) = 2.5 \times 10^{-12}$, and trans analyses restrict the variants (for example to GWAS lead variants) to keep power. A trans signal is more believable when it is mediated by a cis-eQTL gene, replicates in single cells, or is not explained by a change in cell proportions ([Võsa et al. 2021](https://doi.org/10.1038/s41588-021-00913-z)).

## 2.3 Worked example: Storey q-values for eGenes

The beta-approximated gene-level p-values (one per gene) are the input. Suppose ten genes give $p = 0.0002, 0.0009, 0.004, 0.012, 0.03, 0.2, 0.35, 0.5, 0.7, 0.9$. Benjamini–Hochberg (BH) assumes every gene is null; Storey's q-value ([Storey & Tibshirani 2003](https://doi.org/10.1073/pnas.1530509100)) first estimates the **null proportion** $\pi_0$ from the flat right-hand part of the p-value histogram:

$$
\hat\pi_0(\lambda) = \frac{\#\{p_i \gt \lambda\}}{m\,(1 - \lambda)} .
$$

> **Worked example: q-values.** With $\lambda = 0.5$, two of the ten p-values (0.7 and 0.9) exceed 0.5, so $\hat\pi_0 = 2/(10 \times 0.5) = 0.4$. The q-value of the $i$-th smallest p-value is $\hat\pi_0\, m\, p_{(i)}/i$, made monotone from the largest p-value downwards:
>
> | Rank $i$ | $p_{(i)}$ | BH adjusted | Storey $q$ ($\hat\pi_0 = 0.4$) |
> |---|---|---|---|
> | 1 | 0.0002 | 0.0020 | 0.0008 |
> | 2 | 0.0009 | 0.0045 | 0.0018 |
> | 3 | 0.004 | 0.0133 | 0.0053 |
> | 4 | 0.012 | 0.030 | 0.012 |
> | 5 | 0.03 | 0.060 | 0.024 |
>
> At FDR 5% BH reports four eGenes and Storey five. The extra gene comes entirely from the estimate $\hat\pi_0 = 0.4$, which says that 40% of tested genes are null; that estimate is itself uncertain with ten genes (the numbers are illustrative), but with 20,000 genes it is stable. GTEx called eGenes at a q-value of at most 0.05, then set a per-gene nominal p-value threshold that corresponds to that FDR for declaring significant variant–gene pairs ([GTEx Consortium 2020](https://doi.org/10.1126/science.aaz1776)).

## 2.4 Conditional and independent signals

Many eGenes have more than one independent cis-eQTL. In the **forward–backward** scheme, the lead variant is added as a covariate, the window is re-scanned against a gene-specific significance threshold, and the next signal is added; a backward step then re-tests each earlier signal conditional on all the others. The signals are called by rank (primary, secondary, ...). Conditional analysis is a heuristic that depends on exact LD; fine-mapping (section 3.1) treats the same question probabilistically. See the [GWAS chapter](../../genetic-variation/3-advanced/#31-from-loci-to-independent-signals) for conditional analysis from summary statistics.

## 2.5 QC and decision rules

- **Sample size.** Cis-eQTL discovery rises steadily with sample size and has not plateaued even at tens of thousands of blood samples; a few tens of donors detect only the largest effects. Do not compare eGene counts across tissues without matching sample size.
- **Genomic inflation and calibration.** Plot the QQ plot of nominal p-values; calibrate gene-level p-values with permutations rather than relying on the parametric t-test alone.
- **Sample identity.** Check that genotype and expression belong to the same person (for example with variant calls from RNA-seq); mislabels reduce power silently.
- **Replication.** Replicate in an independent cohort or tissue; check that the effect direction agrees and that $\pi_1$ (the share of discovery eGenes that are real in the replication set) is high.
- **Allelic fold change.** Report effect sizes as allelic fold change (aFC) from the log2 ratio of expression between alleles rather than the slope of a rank-transformed phenotype, when the effect size matters (for example in MR).

## 2.6 Pitfalls

- **LD is not causality.** The lead eQTL may sit in LD with the causal variant; fine-mapping is the step that quantifies this.
- **Tissue and cell-type mismatch.** A QTL in blood may not exist in brain, and a bulk-blood QTL may reflect cell-composition differences.
- **Reference mismatch.** The LD in a European reference does not describe LD in an Asian or African cohort; this matters in every method that uses summary statistics (SuSiE-RSS, coloc-SuSiE, FUSION, SMR).
- **Mapping bias.** Reads carrying the alternative allele map less well and can produce false eQTLs; use WASP-style filtering or an alt-aware reference.
- **Probe and epitope effects.** Variants inside a microarray probe, a CpG probe or a protein's binding region change the measurement without changing the biology (section 3.7).

## 2.7 Try it on real data

Two small exercises: reading a published eGene list (no model fitting), then running a cis-eQTL scan yourself.

**A. GTEx v8 whole blood: how many eGenes?** The tar holds every tissue; extract only the two whole-blood files.

```bash
mkdir -p gtex_v8 && cd gtex_v8
curl -O https://storage.googleapis.com/adult-gtex/bulk-qtl/v8/single-tissue-cis-qtl/GTEx_Analysis_v8_eQTL.tar   # 1.56 GB
tar -xf GTEx_Analysis_v8_eQTL.tar \
  GTEx_Analysis_v8_eQTL/Whole_Blood.v8.egenes.txt.gz \
  GTEx_Analysis_v8_eQTL/Whole_Blood.v8.signif_variant_gene_pairs.txt.gz
python3 -c "
import pandas as pd
eg = pd.read_csv('GTEx_Analysis_v8_eQTL/Whole_Blood.v8.egenes.txt.gz', sep='\t')
print(len(eg), (eg['qval'] < 0.05).sum())"
```

Sanity check: the file has 20,315 tested genes and 12,360 with `qval` below 0.05 (checked December 2026). The download takes minutes on a normal connection; the rest is seconds.

**B. Geuvadis chromosome 18 with tensorQTL.** Dataset: the Geuvadis lymphoblastoid cell-line RNA-seq from 445 individuals with matching genotypes, as repackaged in the tensorQTL repository (the repository states that these files are for testing only, with no QC applied). Raw reads are ArrayExpress `E-GEUV-1`. Download:

```bash
B=https://raw.githubusercontent.com/broadinstitute/tensorqtl/master/example/data
P=GEUVADIS.445_samples.GRCh38.20170504.maf01.filtered.nodup.chr18
mkdir -p geuv && cd geuv
for f in $P.pgen $P.pvar $P.psam GEUVADIS.445_samples.expression.bed.gz GEUVADIS.445_samples.covariates.txt; do
  curl -sLO $B/$f; done                       # about 80 MB in total
```

Environment tested here: Python 3.13, `tensorqtl` 1.0.10, torch 2.15 (CPU build), pandas 2.3.3, numpy 2.2.6, on 2 shared CPU cores and 7 GB of memory, no GPU. Two installation traps were met: `tensorqtl` imports `pandas_plink` at start-up without installing it, and with pandas 3.x its BED reader failed the "positions must be sorted" assertion, so pin pandas below 3.

```bash
python3 -m venv qtl && source qtl/bin/activate
pip install torch --index-url https://download.pytorch.org/whl/cpu
pip install tensorqtl pandas-plink "pandas<3" "numpy<2.3"
```

Cis mapping with permutations on 30 chr18 genes (all 301 genes work the same way; the subset keeps the run short):

```python
import numpy as np, pandas as pd, tensorqtl
from tensorqtl import pgen, cis

P = "GEUVADIS.445_samples.GRCh38.20170504.maf01.filtered.nodup.chr18"
ph, pos = tensorqtl.read_phenotype_bed("GEUVADIS.445_samples.expression.bed.gz")
cov = pd.read_csv("GEUVADIS.445_samples.covariates.txt", sep="\t", index_col=0).T   # samples x covariates
pgr = pgen.PgenReader(P)
gt, var = pgr.load_genotypes(), pgr.variant_df

ids = pos.index[pos["chr"] == "chr18"][:30]            # drop [:30] for all 301 genes
cis_df = cis.map_cis(gt, var, ph.loc[ids], pos.loc[ids],
                     covariates_df=cov, nperm=1000, seed=123456)

# Storey q-values (section 2.3), lambda = 0.85; only meaningful when all genes are tested
p = cis_df["pval_beta"].to_numpy(); m = len(p)
pi0 = min(1.0, (p > 0.85).sum() / (m * 0.15))
o = np.argsort(p); q = np.empty(m)
q[o] = np.minimum(1.0, np.minimum.accumulate((pi0 * m * p[o] / np.arange(1, m + 1))[::-1])[::-1])
cis_df["qval"] = q
print(cis_df.sort_values("pval_nominal").head(3)[["variant_id", "slope", "pval_nominal", "pval_perm", "pval_beta", "qval"]])
```

Run time and memory: the permutation step took 1.8 min for 30 genes at `nperm=1000` (127 s including loading the genotype matrix); all 301 genes would take about 20 min on the same machine (extrapolated, not run), and the default `nperm=10000` roughly ten times longer on CPU. Peak memory was not measured; the run fitted in 7 GB. On a GPU the scan is far faster. tensorQTL's own `post.calculate_qvalues` needs R, the `qvalue` package and `rpy2`, which is why the snippet above computes the same quantity directly.

Sanity checks: `cis_df` has 30 rows and 16 columns; the strongest signal is `ENSG00000263006.6` with `chr18_112535_G_A_b38` (slope 0.73, nominal p = 4e-44); its permutation p-value is 0.000999, which is the floor $1/(1000+1)$ for 1,000 permutations (section 1.4), and the beta-approximated p-value (2e-37) is what resolves it further. In this subset 20 of 30 genes have a beta-approximated p-value below 0.05.

**C. Covariates: principal components instead of PEER.** The test set ships 26 covariates (5 genotype PCs, 20 inferred expression factors, sex). To build your own expression PCs from the same matrix:

```python
import numpy as np, pandas as pd
bed = pd.read_csv("GEUVADIS.445_samples.expression.bed.gz", sep="\t", index_col=3)
expr = bed.drop(columns=["#chr", "start", "end"])                    # genes x samples
Z = expr.sub(expr.mean(axis=1), axis=0).div(expr.std(axis=1), axis=0)
u, s, vt = np.linalg.svd(Z.values, full_matrices=False)
print((s**2 / (s**2).sum())[:5].round(3), ((s**2) / (s**2).sum())[:10].sum().round(3))
pcs = pd.DataFrame(vt[:10].T, index=expr.columns, columns=[f"expPC{i+1}" for i in range(10)])
```

Sanity check: the first five PCs explain 11.5, 8.8, 7.6, 4.8 and 4.4% of the variance and the first ten explain 50.5%; `expPC1` correlates at $|r| = 0.9998$ with the shipped `InferredCov1`, so the shipped factors are essentially expression PCs. Append the first few `pcs` columns to `cov` and re-run section B; stop adding when the eGene count stops rising (section 2.1). PEER itself is distributed as a C++/R package and was not run here.
