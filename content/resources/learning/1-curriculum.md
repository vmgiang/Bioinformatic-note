---
title: "1. A curriculum, beginner to advanced"
linkTitle: "curriculum, beginner to advanced"
weight: 1
math: true
---

{{< figure src="images/guide/g13_roadmap.png" caption="**Fig. 13.1 | A five-stage curriculum.** (1) Tools: Unix shell, Git, Python or R, conda and containers. (2) Statistics: distributions, testing, false discovery rate, generalised linear and mixed models, Bayesian methods. (3) One assay end to end, beginning by reproducing one published figure. (4) Statistical genetics: quality control, GWAS, linkage disequilibrium, imputation, fine-mapping, polygenic scores. (5) Engineering: workflows, cloud, Spark and Hail, testing, provenance. Each stage builds on the one before it. Schematic." >}}

| Stage | What to learn | Material |
|---|---|---|
| 1. Tools | Unix shell, Git, Python or R, reproducible environments | Software Carpentry ([Wilson et al. 2014](https://doi.org/10.1371/journal.pbio.1001745)); Rosalind problems |
| 2. Statistics | Distributions, testing and multiple testing, linear and generalised linear models, mixed models, Bayesian basics | *Modern Statistics for Modern Biology* (Holmes and Huber, free online); the worked examples in each chapter here |
| 3. One assay end to end | Pick the data type you work with and follow its chapter in this guide | Galaxy Training Network ([Hiltemann et al. 2023](https://doi.org/10.1371/journal.pcbi.1010752)); OSCA for single cell ([Amezquita et al. 2020](https://doi.org/10.1038/s41592-019-0654-x)); [Heumos et al. 2023](https://doi.org/10.1038/s41576-023-00586-w) |
| 4. Statistical genetics | GWAS QC, association, LD, imputation, fine-mapping, PGS | GWAS tutorial ([Marees et al. 2018](https://doi.org/10.1002/mpr.1608)); QC protocol ([Anderson et al. 2010](https://doi.org/10.1038/nprot.2010.116)); [chapter 1](../../genetic-variation/) |
| 5. Engineering | Workflow managers, containers, cloud, distributed computing | Nextflow training (updated for strict syntax), nf-core bytesize talks, Hail tutorials; [chapter 12](../../pipelines/) |

A rule that saves time at every stage: reproduce one published figure from its public data before building your own analysis.

## 1.1 The statistics that actually recur

Across the twelve preceding chapters the same handful of ideas does most of the work. If stage 2 feels open-ended, this is the finite list:

| Idea | Where it appears |
|---|---|
| Counts and overdispersion (Poisson, negative binomial) | RNA-seq dispersion, ChIP-seq peaks, Hi-C contacts, pseudobulk |
| Binomial sampling at a locus | Methylation levels, VAF and clonality, variant-calling power |
| Multiple testing (Bonferroni, BH, FDR) | GWAS thresholds, differential expression, peak calling |
| Linear and mixed models | Covariate adjustment, relatedness, batch |
| Regularised regression | Epigenetic clocks, polygenic scores, deconvolution |
| Dimension reduction (PCA) | Ancestry, batch structure, compartments (as an eigenvector) |
| Bayesian posteriors | Fine-mapping credible sets, imputation, clonal clustering |

> **Worked example: the one you will meet first.** Testing 1,000,000 SNPs at $\alpha = 0.05$ gives 50,000 false positives by chance. Bonferroni divides: $0.05/10^6 = 5 \times 10^{-8}$, the genome-wide threshold. Benjamini–Hochberg instead controls the expected *proportion* of false discoveries among the hits: sort p-values, find the largest $i$ with $p_{(i)} \le (i/m)\,q$. With $m = 20{,}000$ genes, $q = 0.05$ and the 400th smallest p-value equal to $9 \times 10^{-4}$, the threshold at that rank is $(400/20000) \times 0.05 = 10^{-3}$, so that gene and all 399 below it are called significant. The two procedures answer different questions, which is why one is used for GWAS and the other for expression.

## 1.2 How long each stage takes

Rough, and personal, but useful for planning: stage 1 a few weeks of daily use; stage 2 a few months, and it never really finishes; stage 3 one project; stage 4 one project plus the reading; stage 5 as needed, driven by a cohort that no longer fits on one machine. The common failure is skipping stage 2 and learning tool invocations instead — it works until the first result that needs defending.

## 1.3 Habits worth forming early

- Version control from the first script, not from the first paper.
- One environment file (conda, container) per project, pinned.
- Every number in a figure traceable to a command that produced it.
- Write the methods paragraph while doing the analysis; what you cannot write down, you cannot defend.
- Keep raw data read-only and derived data disposable.

## 1.4 A worked mini-project for each stage

Each plan is small enough to finish in days to a few weeks, has a checkable output, and uses public data. "Done" means the listed outputs exist and the repository re-runs from a clean clone.

| Stage | Mini-project | Data | Expected outputs | How you know it worked |
|---|---|---|---|---|
| 1. Tools | Count variants per chromosome-22 class (SNV, indel, multiallelic) from a public VCF, in a Git repository with a pinned environment | One chromosome of the 1000 Genomes high-coverage release (chr22 VCF, 446 MB; 3,202 samples, of which the 2,504 listed in the phase 3 panel file are used) | `environment.yml`, a script, a counts table, a README with the exact commands, at least five meaningful commits | A colleague clones the repository and reproduces the table in one command |
| 2. Statistics | Simulate 10,000 tests: 9,500 nulls and 500 true effects; compare raw, Bonferroni and BH calls | Simulated | A p-value histogram, a table of calls and false discoveries per method, a half-page explanation | Raw $p \lt 0.05$ gives about $9500 \times 0.05 = 475$ false positives from the nulls alone; Bonferroni at $0.05/10000 = 5 \times 10^{-6}$ gives an expected $9500 \times 5 \times 10^{-6} = 0.0475$ |
| 3. One assay | Reproduce the dexamethasone-treated airway smooth-muscle differential-expression result (eight samples, four treated and four untreated) from raw counts to MA plot | GEO series GSE52778 (16 samples) or the `airway` Bioconductor package (the 8 untreated and dexamethasone samples) | A PCA plot, a differential-expression table, an MA plot, a list of the top genes | Known glucocorticoid-responsive genes (DUSP1, KLF15, PER1, TSC22D3) appear among the strongest up-regulated genes; if they do not, a sample label or a size-factor step is wrong |
| 4. Statistical genetics | Run a GWAS on chromosome 22 with a *simulated* phenotype so the truth is known | The same chr22 VCF plus a phenotype you simulate with one causal variant explaining 1% of variance | QC log (per-step counts removed), PCA of ancestry, Manhattan and QQ plots, genomic inflation $\lambda_{GC}$, lead-SNP table | $\lambda_{GC}$ close to 1.0 with PCs included; the lead SNP is the causal variant or in high LD with it; you can state the power |
| 5. Engineering | Wrap the stage 4 analysis as a Nextflow workflow with a container, a test profile, nf-test, and a scatter by chromosome | Same | A tagged release, a passing CI run, a params file, an RO-Crate or at least a software-versions file | A second person runs `-profile test` successfully on a machine that is not yours |

> **Worked example: the power calculation behind the stage 4 project.** With $n = 2{,}504$ samples and a causal variant explaining $h^2_{SNP} = 1\%$ of phenotypic variance, the non-centrality of the 1-degree-of-freedom association test is approximately $n\,h^2/(1-h^2) = 2504 \times 0.01/0.99 = 25.3$. The genome-wide threshold $p = 5 \times 10^{-8}$ corresponds to $\chi^2_1 = 29.7$. The chance that a non-central $\chi^2_1$ with parameter 25.3 exceeds 29.7 is about 0.34, so you would detect this variant in roughly one run in three. If the variant explained 2%, the non-centrality is $2504 \times 0.02/0.98 = 51.1$ and the power is about 0.96. Knowing this beforehand tells you that a "null" GWAS in a few thousand samples is expected, not a failure, and that you should simulate several effect sizes rather than one.

**Choosing the next project.** Move up a stage only when you can explain the previous project's output without looking at the code: why $\lambda_{GC}$ was what it was, why a gene was or was not called, which step removed the most samples. Repeat a stage with different data (a second chromosome, a second assay) before moving on if you cannot.

## 1.5 Data and commands for each mini-project

Each block below is the shortest path from the public data to the output listed in the table. Machine assumed: 8 cores, 16 GB, Linux. Nothing here was executed in the environment used to write it unless stated; run times are estimates, not measurements. Tool versions: bcftools 1.25, PLINK 2.00a5.10 (both on Bioconda), Python 3.12 with numpy, scipy, pandas, statsmodels and matplotlib, R 4.6 with Bioconductor 3.24.

**Stage 1: variant classes on chromosome 22.** The file is the phased high-coverage panel of the 1000 Genomes Project (3,202 samples, 446 MB for chromosome 22, hg38). The 2,504 unrelated samples of the original release are listed in the phase 3 panel file.

```bash
F=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV
P=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel
wget $F/1kGP_high_coverage_Illumina.chr22.filtered.SNV_INDEL_SV_phased_panel.vcf.gz{,.tbi}
wget $P && tail -n +2 integrated_call_samples_v3.20130502.ALL.panel | cut -f1 > samples.txt
wc -l samples.txt                                   # 2504

bcftools view -S samples.txt --min-ac 1 -Ou \
    1kGP_high_coverage_Illumina.chr22.filtered.SNV_INDEL_SV_phased_panel.vcf.gz \
  | bcftools query -f '%POS\t%REF\t%ALT\n' \
  | awk -F'\t' '{ pos[$1]++
                  t = ($3 ~ /^</) ? "SV" : (length($2)==1 && length($3)==1) ? "SNV" : "indel"
                  n[t]++ }
                END { for (k in n) print k, n[k]
                      for (p in pos) if (pos[p] > 1) m++
                      print "positions_with_>1_record", m+0 }' > counts.tsv
cat counts.tsv
```

The file stores each alternative allele as its own record, so a multiallelic site shows up as one position with several records, which is what the last line counts. Sanity checks: the three class counts add up to `bcftools view -H -S samples.txt --min-ac 1 <vcf> | wc -l`; SNVs are the large majority (in the first 9,000 records of the file, 92.5% were SNVs, 7.3% indels and 12 were symbolic SV records). About 5 to 10 minutes. Put `bcftools=1.25` in `environment.yml` with `channels: [conda-forge, bioconda]`.

**Stage 2: 9,500 nulls and 500 true effects.** No download. This ran in the environment used to write this page (numpy 2.x, scipy, statsmodels, seed 1):

```python
import numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests

rng = np.random.default_rng(1)
m0, m1 = 9500, 500
z = np.concatenate([rng.normal(0, 1, m0), rng.normal(3, 1, m1)])   # true effects shifted by 3 SD
p = 2 * stats.norm.sf(np.abs(z))
truth = np.r_[np.zeros(m0, bool), np.ones(m1, bool)]
calls = {"raw p<0.05": p < 0.05,
         "Bonferroni": p < 0.05 / len(p),
         "BH q<0.05": multipletests(p, alpha=0.05, method="fdr_bh")[0]}
for k, c in calls.items():
    print(f"{k:12s} calls={c.sum():4d} false={np.sum(c & ~truth):4d} true={np.sum(c & truth):4d}")
```

Output with this seed: raw 879 calls (456 false, 423 true); Bonferroni 25 calls (0 false, 25 true); BH 216 calls (14 false, 202 true). The raw false count of 456 sits close to the expected 475; Bonferroni is almost never wrong but finds only 5% of the 500 true effects at this effect size; BH accepts a few false calls (about 6.5% of its calls here, close to the 5% target) for 8 times as many true ones. A histogram of `p` shows a flat floor from the nulls and a spike near zero.

**Stage 3: the airway experiment.** GEO series [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778) has four primary human airway smooth-muscle cell lines under four treatments (16 samples); the Bioconductor `airway` package (version 1.34.0 in Bioconductor 3.24) ships read counts for the eight untreated and dexamethasone-treated samples, which is the design in the table. Not executed here (DESeq2 was not installed).

```r
BiocManager::install(c("DESeq2", "airway", "apeglm"))
library(DESeq2); library(airway)
data(airway)
airway$dex <- relevel(airway$dex, ref = "untrt")
dds <- DESeqDataSet(airway, design = ~ cell + dex)
dds <- dds[rowSums(counts(dds)) > 1, ]
dds <- DESeq(dds)
res <- results(dds, contrast = c("dex", "trt", "untrt"), alpha = 0.05)
resLFC <- lfcShrink(dds, coef = "dex_trt_vs_untrt", type = "apeglm")
plotMA(resLFC, ylim = c(-5, 5))
plotPCA(vst(dds, blind = FALSE), intgroup = c("dex", "cell"))
hits <- c(DUSP1 = "ENSG00000120129", KLF15 = "ENSG00000163884",
          PER1 = "ENSG00000179094", TSC22D3 = "ENSG00000157514")
res[hits, c("log2FoldChange", "padj")]
head(res[order(res$padj), ], 10)
```

Sanity checks: the PCA separates treated from untreated on one axis and cell line on another (the design includes `cell` for this reason); the four glucocorticoid-responsive genes have positive `log2FoldChange` and `padj` below 0.05. The four Ensembl identifiers were checked against Ensembl; a negative sign for all four points to a flipped reference level. Under a minute for the analysis.

**Stage 4: a GWAS with a simulated phenotype.** Reuse the stage 1 download. Estimated 10 to 20 minutes, mostly the VCF import.

```bash
# 1. QC and import: biallelic SNVs, unrelated samples; every step logs what it removes
printf '#IID\n' > keep.txt; cat samples.txt >> keep.txt
plink2 --vcf 1kGP_high_coverage_Illumina.chr22.filtered.SNV_INDEL_SV_phased_panel.vcf.gz \
       --double-id --keep keep.txt --max-alleles 2 --snps-only just-acgt \
       --maf 0.01 --geno 0.02 --hwe 1e-6 --make-pgen --out chr22_qc
# 2. Ancestry PCs from pruned variants
plink2 --pfile chr22_qc --indep-pairwise 200 50 0.2 --out prune
plink2 --pfile chr22_qc --extract prune.prune.in --pca 10 --out pcs
plink2 --pfile chr22_qc --freq --out chr22_qc
```

```python
# 3. Choose one causal variant (ALT frequency 0.3-0.4) and simulate y with h2 = 1%
import numpy as np, pandas as pd, subprocess
af = pd.read_csv("chr22_qc.afreq", sep="\t").rename(columns={"#CHROM": "CHROM"})
causal = af.loc[af.ALT_FREQS.between(0.3, 0.4), "ID"].sample(1, random_state=7).iloc[0]
subprocess.run(["plink2", "--pfile", "chr22_qc", "--snp", causal,
                "--export", "A", "--out", "causal"], check=True)
g = pd.read_csv("causal.raw", sep=r"\s+")          # columns: FID IID PAT MAT SEX PHENOTYPE <variant>_<ALT>
dosage = g.iloc[:, -1].fillna(g.iloc[:, -1].mean()).to_numpy(float)
rng = np.random.default_rng(7)
h2 = 0.01
y = np.sqrt(h2) * (dosage - dosage.mean()) / dosage.std() + np.sqrt(1 - h2) * rng.normal(size=len(g))
pd.DataFrame({"#FID": g.iloc[:, 0], "IID": g.iloc[:, 1], "y": y}).to_csv("pheno.txt", sep="\t", index=False)
print("causal variant:", causal)
```

```bash
# 4. Association with 10 PCs as covariates
plink2 --pfile chr22_qc --pheno pheno.txt --pheno-name y \
       --covar pcs.eigenvec --covar-name PC1-PC10 --glm hide-covar --out gwas
```

```python
# 5. lambda_GC, lead SNP and QQ plot from gwas.y.glm.linear
import numpy as np, pandas as pd
from scipy import stats
d = pd.read_csv("gwas.y.glm.linear", sep="\t").dropna(subset=["P"])
chisq = stats.chi2.isf(d.P.clip(lower=1e-300), 1)
print("lambda_GC =", np.median(chisq) / stats.chi2.ppf(0.5, 1))   # 0.4549 is the median of chi2(1)
print(d.nsmallest(5, "P")[["ID", "POS", "P"]])
```

Sanity checks: $\lambda_{GC}$ between about 0.95 and 1.10 with the PCs included (chromosome 22 alone is about 1.6% of the genome, so this is a weaker ancestry correction than a genome-wide PCA; interpret a value of 1.1 to 1.2 with that in mind). With the power worked out above (about 0.34 at 1% variance explained), the causal variant, or a variant in high LD with it, reaches $5 \times 10^{-8}$ in only about one run in three; change `random_state` and `h2` (0.02 gives power near 0.96) to see the rate. The power figures reproduce in Python: `stats.ncx2.sf(stats.chi2.isf(5e-8, 1), 1, 2504*0.01/0.99)` returns 0.336, and 0.955 for 2% (executed).

**Stage 5: the same analysis as a Nextflow workflow, scattered by chromosome.** Put the download and steps 1 to 5 above into `bin/run_gwas.sh CHROM` (replace `chr22` by `chr${1}` in file names, use `--out gwas_chr${1}`, and pass the chromosome to the Python steps as an argument), then wrap it. The chromosome 21 file exists at the same address (checked: 427 MB), so the scatter can be tested with `channel.of(21, 22)`.

```groovy
process GWAS_CHR {
    conda "${projectDir}/environment.yml"
    cpus 4
    memory 16.GB

    input:
    val chrom

    output:
    tuple val(chrom), path("gwas_chr${chrom}.y.glm.linear"), path("chr${chrom}_qc.log")

    script:
    """
    bash ${projectDir}/bin/run_gwas.sh ${chrom}
    """
}

workflow {
    main:
    GWAS_CHR(channel.of(21, 22))

    publish:
    gwas = GWAS_CHR.out
}

output {
    gwas {
        path 'gwas'
        mode 'copy'
    }
}
```

Add `tests/` with a down-sampled VCF (for example the first 50,000 lines of chromosome 22 re-compressed with `bgzip`) for the `test` profile and an nf-test file as in [chapter 12](../../pipelines/3-advanced/#31-provenance-and-reproducibility-in-practice). Sanity check: the two chromosomes' results are independent runs of one process, and a second run with `-resume` skips both.
