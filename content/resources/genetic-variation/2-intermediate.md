---
title: "2. Intermediate: the standard workflow"
linkTitle: "Intermediate"
weight: 2
math: true
---

{{< figure src="images/guide/g1_workflow.png" caption="**Fig. 1.3 | From samples to summary statistics.** The array route (top) and the sequencing route (middle) converge on association testing, whose summary statistics feed fine-mapping, heritability and genetic correlation, colocalisation and polygenic scores (bottom). Quality control is applied at every step: call rate, Hardy–Weinberg equilibrium, heterozygosity, relatedness, ancestry PCA, imputation *R*², genomic inflation (λ) and the LDSC intercept. Schematic." >}}

## 2.1 From reads to a joint call set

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

## 2.2 Array and sample QC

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

## 2.3 Population structure and PCA

Allele frequencies differ between ancestries, and so do many traits for non-genetic reasons. A SNP that differs in frequency between two groups will then look associated with any trait that also differs between them. The standard correction ([Price et al. 2006](https://doi.org/10.1038/ng1847)) is to compute principal components of the standardised genotype matrix and include the top ones as covariates.

{{< figure src="images/guide/g1_pca.png" caption="**Fig. 1.4 | Admixed individuals lie between their source populations in genotype PCA.** First two principal components of 5,000 simulated SNPs in three populations of 200 individuals each, drawn from a common ancestor under the Balding–Nichols model (*F*<sub>ST</sub> = 0.02, 0.05 and 0.10 from the ancestor), and 150 individuals admixed between populations 1 and 2 in random proportions. Axis labels give the variance explained by each component. Data are simulated." >}}

Practical points:

- Compute PCs on LD-pruned, common SNPs, after removing long-range LD regions (MHC, inversions on 8p23 and 17q21), or the PCs capture those regions instead of ancestry.
- Project your samples onto a reference (1000 Genomes, HGDP) to label ancestry; do not let a few outliers define the axes.
- PCs correct broad structure; fine-scale structure and relatedness are handled by mixed models (Section 2.5).

## 2.4 Phasing and imputation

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

**Choosing a panel.** Accuracy depends on how many reference haplotypes share the target's ancestry, more than on the total size of the panel. For rare variants, ancestry match is decisive. Merging a population-specific panel with a large global one usually beats either alone (Section 3.8).

## 2.5 Association testing

{{< figure src="images/guide/g1_manhattan_qq.png" caption="**Fig. 1.6 | A simulated genome-wide association study.** 300,000 SNPs with six associated loci and mild genome-wide inflation (*z* scores scaled by √1.06). **a**, Manhattan plot; dashed line, genome-wide significance (*P* = 5 × 10⁻⁸). **b**, Quantile–quantile plot of observed against expected −log₁₀*P*, with the 95% band expected under the null (grey); λ<sub>GC</sub> = 1.06. The early departure from the diagonal reflects inflation; the tail reflects the associated loci. Data are simulated." >}}

**Mixed models.** Relatedness and fine structure are absorbed by a random effect with covariance proportional to the genetic relationship matrix (GRM):

$$
y = X\beta + g_j\,b_j + u + \varepsilon, \qquad u \sim N(0, \sigma_g^2 K), \qquad
K_{ik} = \frac{1}{M}\sum_{m=1}^{M} \frac{(x_{im} - 2p_m)(x_{km} - 2p_m)}{2p_m(1-p_m)} .
$$

The same model, fitted without the test SNP, estimates SNP heritability as $\sigma_g^2/(\sigma_g^2 + \sigma_e^2)$ ([Yang et al. 2011](https://doi.org/10.1016/j.ajhg.2010.11.011)).

| Tool | Model | When |
|---|---|---|
| REGENIE ([Mbatchou et al. 2021](https://doi.org/10.1038/s41588-021-00870-7)) | Step 1: whole-genome ridge regression gives leave-one-chromosome-out predictions; step 2: per-variant tests with Firth correction for rare binary traits | Very large cohorts, many traits, related samples |
| SAIGE ([Zhou et al. 2018](https://doi.org/10.1038/s41588-018-0184-y)) | Generalised mixed model with saddlepoint approximation | Binary traits with strong case–control imbalance |
| BOLT-LMM ([Loh et al. 2015](https://doi.org/10.1038/ng.3190)) | Bayesian mixed model with a mixture prior | Quantitative traits, large n |
| PLINK 2 | Linear or logistic regression | Unrelated samples, quick checks |

> **Worked example: genomic inflation.** Under the null, $\chi^2_1$ has median 0.4549. If the median observed $\chi^2$ is 0.52, then
> $$ \lambda_{GC} = 0.52 / 0.4549 = 1.14 . $$
> In a large sample this can be true polygenic signal, not confounding. LD score regression ([Bulik-Sullivan et al. 2015](https://doi.org/10.1038/ng.3211)) separates them: polygenic signal raises $\chi^2$ in proportion to a SNP's LD score, confounding raises it uniformly (the intercept). An intercept near 1 with $\lambda_{GC} = 1.14$ means the inflation is mostly signal.

## 2.6 Pitfalls

- Mixing builds (GRCh37 summary statistics with GRCh38 genotypes) or strand-ambiguous A/T and C/G SNPs between datasets.
- Imputing with a panel that does not match the target ancestry: rare variants impute badly and silently.
- Including related samples in a model that assumes independence.
- Reporting $\lambda_{GC}$ without the LDSC intercept.
- Calling "the lead SNP" causal. It rarely is (Section 3.2).

## 2.7 Try it on real data

This walk-through takes one chromosome of the 1000 Genomes NYGC 30× call set from a downloaded VCF to a PCA plot, a GWAS on a simulated trait, an LD query, a lift-over check, an imputation test and a look at the GIAB truth set. All numbers quoted below were produced on a machine with 2 vCPUs and 8 GB of memory (chr22, 3,202 samples); the whole sequence takes about 30 minutes plus download time, most of it in the PLINK 2 import (about 8 min) and the kinship step (about 4.5 min). Disk use is about 2.2 GB, of which 1 GB is the first `.pvar` file, because the INFO column is carried through.

**Data.** [1000 Genomes high-coverage phased panel](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/) (ENA PRJEB31736 and PRJEB55077): 3,202 samples, GRCh38, 1,066,557 records on chr22, 425 MiB. The panel is phased and has no missing genotypes, so `--geno` and `--mind` remove nothing; they are kept in the chain because real data need them.

**Tools assumed:** bcftools 1.21, PLINK v2.0.0-b.1.4, Beagle 5.5, UCSC `liftOver`, Python 3 with pandas, numpy, scipy and matplotlib.

**Step 0. Install and download (about 4 min on the test connection).**

```bash
micromamba create -n gv -c conda-forge -c bioconda bcftools=1.21 plink2 beagle ucsc-liftover
micromamba activate gv
mkdir -p gv/data gv/work && cd gv/data
B=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage
P=$B/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr22.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
curl -O $P -O $P.tbi -O $B/20130606_g1k_3202_samples_ped_population.txt
```

**Step 1. Look at the VCF with bcftools (about 2 min per pass over the file).**

```bash
cd ../work
V=../data/1kGP_high_coverage_Illumina.chr22.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
bcftools query -l $V | wc -l                       # 3202 samples
bcftools stats $V > stats.txt
grep -E "^SN|^TSTV" stats.txt | cut -f3-5          # counts and Ti/Tv
# SNVs common in East Asians (AF > 5%) and almost absent elsewhere (AF < 0.1%)
bcftools query -f '%ID\t%AF_EAS\t%AF_EUR\t%AF_AFR\n' \
  -i 'AF_EAS>0.05 && AF_EUR<0.001 && AF_AFR<0.001 && TYPE="snp"' $V | wc -l
```

Sanity check: 925,730 SNVs, 139,365 indels and 1,462 "other" records (the structural variants); Ti/Tv 2.24; 2,205 East-Asian-enriched SNVs. A warning that `AC` should be declared as `Number=A` comes from the panel header and is harmless. The chr22 Ti/Tv of 2.24 is a little above the genome-wide 2.0 to 2.1 of Section 2.1; a value near 0.5 would signal random errors.

**Step 2. Convert to PLINK 2 format.** Keep biallelic SNVs and give every variant a `chr:pos:ref:alt` ID. Add `--threads 2 --memory 5000` to match the test machine.

```bash
awk 'BEGIN{OFS="\t"; print "#FID","IID","PAT","MAT","SEX","POP","SUPERPOP"}
     NR>1{print $1,$2,$3,$4,$5,$6,$7}' \
     ../data/20130606_g1k_3202_samples_ped_population.txt > samples.psam
plink2 --vcf $V --psam samples.psam --max-alleles 2 --snps-only just-acgt \
  --set-all-var-ids '@:#:$r:$a' --new-id-max-allele-len 20 truncate \
  --make-pgen --out chr22_snv
```

Sanity check: `925730 variants remaining` and 3,202 samples (1,603 female, 1,599 male).

**Step 3. The QC chain.** Section 2.2 gives the thresholds. KING cutoff 0.0884 removes one of each pair at third degree or closer (Section 2.2).

```bash
plink2 --pfile chr22_snv --maf 0.01 --geno 0.02 --mind 0.02 --hwe 1e-6 midp \
  --make-pgen --out qc1                          # about 35 s
plink2 --pfile qc1 --king-cutoff 0.0884 --make-pgen --out qc2   # about 4.5 min
```

Sanity check: `--hwe` removes 46,668 variants (the five continental groups are pooled, so a Wahlund-type heterozygote deficit fails many sites), 735,002 variants fall below MAF 0.01, leaving 144,060; `--king-cutoff` keeps 2,477 of 3,202 samples (the rest are trio members and other relatives). The list of kept samples is in `qc2.king.cutoff.in.id`.

**Step 4. LD pruning, PCA and plot.**

```bash
plink2 --pfile qc2 --indep-pairwise 200 50 0.1 --out prune     # 15,293 variants kept
plink2 --pfile qc2 --extract prune.prune.in --pca 10 --out pca # about 1 min
```

```python
import pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

pcs = pd.read_csv("pca.eigenvec", sep="\t")
ped = pd.read_csv("samples.psam", sep="\t")
df = pcs.merge(ped[["IID", "SUPERPOP"]], on="IID")
ev = pd.read_csv("pca.eigenval", header=None)[0]
fig, ax = plt.subplots(figsize=(5, 4))
for pop, g in df.groupby("SUPERPOP"):
    ax.scatter(g.PC1, g.PC2, s=4, label=pop)
ax.set_xlabel(f"PC1 ({ev[0]/ev.sum()*100:.0f}% of top 10)")
ax.set_ylabel(f"PC2 ({ev[1]/ev.sum()*100:.0f}% of top 10)")
ax.legend(markerscale=3)
fig.savefig("pca.png", dpi=150, bbox_inches="tight")
```

Sanity check: the first three eigenvalues are 98.7, 45.9 and 20.3. The plot shows five clouds with the 665 African-ancestry samples separated from the rest on PC1 and East Asian (485) from European (500) samples on PC2; admixed American samples (327) spread between clouds. Component signs are arbitrary, so the picture may be mirrored.

**Step 5. GWAS on a simulated trait.** Three causal SNPs plus a confounder: the trait also shifts by 0.25 SD per SD of PC1, so ancestry alone creates false associations on the same chromosome. Effects are on the counted allele of the `.raw` file (the allele named in each column suffix), which is not always PLINK's `A1` (the ALT allele), so signs can be reversed in the GWAS output.

```bash
printf "22:16229252:T:C\n22:20201867:C:T\n22:43452418:T:C\n" > causal.txt
plink2 --pfile qc2 --extract causal.txt --export A --out causal
```

```python
import numpy as np, pandas as pd
rng = np.random.default_rng(2026)
raw = pd.read_csv("causal.raw", sep="\t")             # columns in position order
pcs = pd.read_csv("pca.eigenvec", sep="\t")
df = raw.merge(pcs[["IID", "PC1"]], on="IID")
g = df.filter(regex=":").values
pc1 = (df.PC1 - df.PC1.mean()) / df.PC1.std()
beta = np.array([0.25, 0.20, 0.20])                   # per-allele effects in trait SD
y = g @ beta + 0.25 * pc1 + rng.normal(size=len(df))  # 0.25 SD per SD of PC1: confounding
pd.DataFrame({"#FID": df.FID, "IID": df.IID, "y": (y - y.mean()) / y.std()}) \
  .to_csv("pheno.txt", sep="\t", index=False)
```

```bash
plink2 --pfile qc2 --pheno pheno.txt --glm allow-no-covars --out gwas_nocov
plink2 --pfile qc2 --pheno pheno.txt --covar pca.eigenvec --covar-col-nums 3-7 \
  --glm hide-covar --out gwas_pc
```

```python
import pandas as pd, numpy as np
from scipy import stats
for name in ["gwas_nocov", "gwas_pc"]:
    d = pd.read_csv(f"{name}.y.glm.linear", sep="\t").dropna(subset=["P"])
    lam = np.median(stats.chi2.isf(d.P, 1)) / stats.chi2.ppf(0.5, 1)
    print(name, len(d), f"lambda_GC={lam:.3f}", "hits:", (d.P < 5e-8).sum())
```

Sanity check: without covariates $\lambda_{GC} = 10.4$ with 3,799 variants past $5 \times 10^{-8}$; with the first five PCs $\lambda_{GC} = 1.006$ and 273 variants, all in three loci (Step 6 and Section 3.1). At 22:20201867 (simulated effect 0.20 on the REF allele) the covariate-adjusted estimate is $\hat\beta = -0.254$ ($P = 3 \times 10^{-17}$) for the ALT allele, within two standard errors of the simulated size. This is the failure that Section 2.3 describes, reproduced in about 5 s per model.

**Step 6. Linkage disequilibrium around the lead SNP.** `--r2-unphased` with a window reports every variant above an $r^2$ cutoff.

```bash
awk -F'\t' 'NR>1 && $7=="EUR"{print $1,$2}' qc2.psam > eur.keep
plink2 --pfile qc2 --keep eur.keep --ld-snp 22:20201867:C:T --ld-window-kb 500 \
  --ld-window-r2 0.8 --r2-unphased --out ld_eur
cut -f3,6,7 ld_eur.vcor | head -4
```

Sanity check: 11 variants within 500 kb have $r^2 \ge 0.8$ with the lead SNP in the 500 European-ancestry samples, the first two at $r^2 = 0.99$. Variants in near-perfect LD cannot be separated by association statistics alone, which is why Section 3.2 returns a credible set.

**Step 7. Lift a position from GRCh38 to GRCh37.** BED coordinates are 0-based half-open.

```bash
curl -O https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz
printf "chr22\t20201866\t20201867\tlead\n" > lead38.bed
liftOver lead38.bed hg38ToHg19.over.chain.gz lead19.bed unmapped.bed
cat lead19.bed        # chr22  20189389  20189390  lead
```

Cross-check against an independent GRCh37 call set (the Phase 3 file, queried by range over HTTPS; needs network access to the index):

```bash
bcftools view -H -r 22:20189390 \
  https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr22.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz \
  | cut -f1-5,8 | cut -c1-90
```

Sanity check: the GRCh37 record at 22:20189390 is C to T with AF = 0.326, against 0.327 for the GRCh38 variant. Same alleles and frequency confirm that the lift-over landed on the same base.

**Step 8. Impute a masked array (Section 2.4).** Hold out 100 East Asian samples, keep about 450 common SNVs per 2 Mb as a stand-in for array markers, impute the rest from the other 2,377 samples with Beagle, and compare with the known genotypes. Region chr22:20,000,000–22,000,000, about 5 min including region extraction.

```bash
awk -F'\t' 'NR>1 && $7=="EAS"{print $2}' qc2.psam | head -100 > targets.txt
awk -F'\t' 'NR>1{print $2}' qc2.psam | grep -vxFf targets.txt > ref.txt
R=chr22:20000000-22000000
bcftools view -r $R -S ref.txt -m2 -M2 -v snps -i 'MAC>=1' $V -Oz -o ref.vcf.gz
bcftools view -r $R -S targets.txt -m2 -M2 -v snps $V -Oz -o truth.vcf.gz
bcftools index -t ref.vcf.gz; bcftools index -t truth.vcf.gz
bcftools query -f '%CHROM\t%POS\t%INFO/AF\n' truth.vcf.gz | awk '$3>0.05 && $3<0.95' \
  | awk 'NR%10==0{print $1"\t"$2}' > array_sites.tsv        # about 450 "array" SNPs
bcftools view -T array_sites.tsv -m2 -M2 -v snps truth.vcf.gz -Oz -o array.vcf.gz
bcftools index -t array.vcf.gz
beagle gt=array.vcf.gz ref=ref.vcf.gz out=imputed nthreads=2 seed=1    # about 2 min
```

```bash
bcftools query -f '%POS\t%REF\t%ALT[\t%GT]\n' truth.vcf.gz > truth.tsv
bcftools query -f '%POS\t%REF\t%ALT[\t%DS]\n' imputed.vcf.gz > imp.tsv
```

```python
import numpy as np, pandas as pd
t = pd.read_csv("truth.tsv", sep="\t", header=None)
i = pd.read_csv("imp.tsv", sep="\t", header=None)
typed = set(pd.read_csv("array_sites.tsv", sep="\t", header=None)[1])
key = lambda d: d[0].astype(str) + d[1] + d[2]
t.index, i.index = key(t), key(i)
T = t.iloc[:, 3:].apply(lambda c: c.str.count("1")).astype(float)   # phased GT -> ALT count
D = i.iloc[:, 3:].astype(float)                                     # Beagle DS dosage
keep = [k for k in T.index.intersection(D.index) if t.loc[k, 0] not in typed]
T, D = T.loc[keep].values, D.loc[keep].values
maf = np.minimum(T.mean(1) / 2, 1 - T.mean(1) / 2)
for lo, hi in [(0.001, 0.01), (0.01, 0.05), (0.05, 0.5)]:
    m = (maf >= lo) & (maf < hi)
    print(f"MAF {lo}-{hi}: {m.sum()} variants, r2 = {np.corrcoef(T[m].ravel(), D[m].ravel())[0,1]**2:.3f}")
```

Sanity check: Beagle reports 45,430 reference markers and 459 study markers, and the squared correlation between imputed dosage and true genotype falls with allele frequency: 0.909 for MAF 0.05–0.5 (3,673 untyped variants), 0.770 for 0.01–0.05 (2,249) and 0.625 for the 0.001–0.01 bin (2,729; MAF measured in the 100 targets, so these are singletons to a handful of copies). Two caveats make this optimistic: the panel was phased with the target samples included, and the array is simulated. The point is the trend, which is Section 2.4's statement about rare variants.

**Step 9. Benchmark truth and difficult regions (GIAB).** Download about 170 MB.

```bash
G=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release
H=$G/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38
curl -O $H/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -O $H/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi
curl -O $H/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed
curl -O $G/genome-stratifications/v3.6/GRCh38@all/SegmentalDuplications/GRCh38_segdups.bed.gz
bcftools view -r chr22 HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -Oz -o hg002_chr22.vcf.gz
bcftools index -t hg002_chr22.vcf.gz
bcftools stats hg002_chr22.vcf.gz | grep -E "^SN|^TSTV" | cut -f3-5
bcftools view -H -T GRCh38_segdups.bed.gz hg002_chr22.vcf.gz | wc -l     # inside segdups
bcftools view -H -T ^GRCh38_segdups.bed.gz hg002_chr22.vcf.gz | wc -l    # outside
```

Sanity check: 50,284 benchmark records on chr22 (42,835 SNVs, 7,474 indels; Ti/Tv 2.41), of which 4,421 (8.8%) lie inside segmental duplications and 45,863 outside. The confident-region BED covers 30.7 Mb of chr22. Scoring a caller separately inside and outside such regions, for example with hap.py and the stratification BED files, replaces one global recall figure with a figure per region type.
