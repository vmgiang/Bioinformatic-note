---
title: "2. Intermediate: workflows by platform"
linkTitle: "Intermediate"
weight: 2
math: true
---

{{< figure src="images/guide/g7_platforms.png" caption="**Fig. 7.3 | Processing routes for four methylation platforms.** EPIC v2 arrays (IDAT intensities; SeSAMe or minfi with pOOBAH detection and dye-bias correction; β and M values per probe); WGBS and EM-seq (Bismark or bwa-meth on in silico converted genomes; M-bias trimming; CpG calls from C/T counts); Oxford Nanopore (POD5 signal; Dorado with a modified-base model to modBAM; modkit pileup); and PacBio HiFi (polymerase kinetics in HiFi BAM; Jasmine for 5mC, 5hmC and 6mA; MethBat, which replaces pb-CpG-tools). All converge on differentially methylated regions, cell-type deconvolution, epigenetic clocks, mQTL mapping and epigenome-wide association studies. Schematic." >}}

| Platform | Pipeline | QC |
|---|---|---|
| EPIC v2 array | SeSAMe ([Zhou et al. 2018](https://doi.org/10.1093/nar/gky691)), minfi ([Aryee et al. 2014](https://doi.org/10.1093/bioinformatics/btu049)) | Detection p-value (pOOBAH) < 0.05; sample call rate; sex and SNP-probe genotype checks |
| WGBS / EM-seq | Bismark ([Krueger and Andrews 2011](https://doi.org/10.1093/bioinformatics/btr167)), bwa-meth; nf-core/methylseq | Conversion > 99%; trim positions with methylation bias (M-bias plots) |
| Nanopore | Dorado with a modified-base model → modBAM (`MM`/`ML` tags) → modkit pileup | Read-level probability thresholds |
| PacBio HiFi | Jasmine → **MethBat** | pb-CpG-tools is deprecated in favour of MethBat |

[Kaur et al. 2023](https://doi.org/10.1186/s43682-023-00021-5) evaluated EPIC v2: new probes are enriched in enhancers, some CpG-island probes were removed, a set of probes targets known somatic mutations, and some CpGs are measured by replicate probes, which must be collapsed before analysis.

**Pitfalls.** Probes overlapping common SNPs read genotype as methylation, and the SNPs differ by ancestry: use a population-aware mask for East Asian samples. Cross-reactive probes map to several places. Batch (chip, row) effects are strong; randomise samples across chips.

## 2.1 Differentially methylated regions

Single CpGs are noisy and correlated with their neighbours, so most analyses test regions:

- **DSS** ([Feng et al. 2014](https://doi.org/10.1093/nar/gku154)) models counts with a beta-binomial and smooths across neighbouring CpGs.
- **methylKit** ([Akalin et al. 2012](https://doi.org/10.1186/gb-2012-13-10-r87)) tests CpGs or tiles with logistic regression.
- **dmrseq** ([Korthauer et al. 2019](https://doi.org/10.1093/biostatistics/kxy007)) finds candidate regions and assesses them by permutation, controlling FDR at the region level.
- For arrays, DMRcate and bumphunter play the same role.

## 2.2 Try it on real data

Three small routes, one per platform family. Versions assumed: R 4.6 with Bioconductor 3.24 (minfi, GEOquery), Bismark 0.24, Bowtie 2, Trim Galore, samtools 1.2x, pandas 2.x. Commands marked `# not executed here` were written from the tools' documentation and the file listings of the hosts, not run end to end.

**A. EPIC array, from IDATs to β values** (GSE110554, 49 arrays; estimate: 4 cores, 16 GB, about 15 min; the 892 MB download dominates).

```bash
mkdir -p gse110554 && cd gse110554
wget -q https://ftp.ncbi.nlm.nih.gov/geo/series/GSE110nnn/GSE110554/suppl/GSE110554_RAW.tar
tar -xf GSE110554_RAW.tar     # 98 *_Grn/_Red.idat.gz files plus the EPIC manifest csv.gz
```

```r
# not executed here
library(minfi); library(GEOquery)
base <- sub("_Grn.idat.gz$", "", list.files(".", pattern = "_Grn.idat.gz$"))
rgSet <- read.metharray(base, force = TRUE)            # array type is read from the IDATs
pd <- pData(getGEO("GSE110554", GSEMatrix = TRUE)[[1]]) # cell type, Sex and age are in the characteristics
det <- detectionP(rgSet)
cat("sample call rate:", range(colMeans(det < 0.01)), "\n")
mSet <- preprocessNoob(rgSet)                          # Noob background and dye-bias correction
beta <- getBeta(mSet)
print(table(predictedSex = getSex(mapToGenome(mSet))$predictedSex))
top <- order(apply(beta, 1, var, na.rm = TRUE), decreasing = TRUE)[1:50000]
pc <- prcomp(t(na.omit(beta[top, ])))                  # colour PC1 vs PC2 by the cell-type field in pd
```

Sanity checks: every sample should have a call rate near 1 (a sample far below the others is a failed array); the predicted sex should match the `Sex` field of the sample sheet; and the first principal components should separate myeloid cells (neutrophils, monocytes) from lymphocytes, because cell type is the strongest axis of variation in blood methylation. SeSAMe alternative: `sesame::openSesame(idat_dir)` returns a β matrix with its default preparation pipeline.

**B. Bisulfite sequencing, from FASTQ to CpG calls** (SRR13377240, restricted to chr21 so that the index is small; estimate: 8 cores, 16 GB, 1 to 2 h for 10 M pairs).

```bash
# not executed here (the FASTQ host was not reachable from the authoring environment)
mkdir -p ref && curl -sL https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr21.fa.gz | gunzip > ref/chr21.fa
bismark_genome_preparation --bowtie2 ref/
for r in 1 2; do
  curl -sL https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR133/040/SRR13377240/SRR13377240_${r}.fastq.gz | zcat | head -n 40000000 | gzip > r${r}.fq.gz
done                                          # first 10 M read pairs
trim_galore --paired --cores 4 r1.fq.gz r2.fq.gz
bismark --genome ref/ --parallel 2 -1 r1_val_1.fq.gz -2 r2_val_2.fq.gz -o bam/
deduplicate_bismark --paired --bam --output_dir bam/ bam/r1_val_1_bismark_bt2_pe.bam
bismark_methylation_extractor --paired-end --comprehensive --ignore_r2 2 --bedGraph \
  --cytosine_report --genome_folder ref/ -o meth/ bam/r1_val_1_bismark_bt2_pe.deduplicated.bam
zcat meth/*.bismark.cov.gz | awk '{m+=$5; u+=$6} END {printf "CpG methylation %.3f over %d calls\n", m/(m+u), m+u}'
```

Sanity checks: mapping efficiency in the Bismark report will be low (a few percent) because only chr21, about 1.5% of the genome, is in the index; the methylation of cytosines in CHG and CHH context (in the splitting report) should be 1% or less, the bisulfite non-conversion proxy; and CpG methylation of a human blood cell should be well above 50% genome-wide. The library is assumed to be directional; if the mapping efficiency is near zero, check the strand-specific alignment counts for a PBAT-type protocol. The bwa-meth route replaces the aligner and caller with `bwameth.py index ref/chr21.fa`, `bwameth.py --reference ref/chr21.fa -t 8 r1_val_1.fq.gz r2_val_2.fq.gz | samtools sort -o bm.bam -`, `MethylDackel mbias ref/chr21.fa bm.bam bm_mbias` (plot M-bias, then pass the suggested `--OT`/`--OB` trim limits) and `MethylDackel extract --mergeContext ref/chr21.fa bm.bam`.

**C. Nanopore 5mC and 5hmC from a bedMethyl file** (265 MB; 8 GB RAM; the file was read in chunks, which takes a few minutes).

```bash
wget -q https://ont-open-data.s3.amazonaws.com/giab_2025.01/analysis/wf-human-variation/sup/HG002/PAW70337/output/SAMPLE.wf_mods.ungrouped.bedmethyl.gz -O bm.gz
```

```python
import pandas as pd
from collections import defaultdict
cols = ["chrom", "start", "code", "depth", "pct"]      # bedMethyl columns 1, 2, 4, 10, 11
tot = defaultdict(lambda: [0.0, 0])
for ch in pd.read_csv("bm.gz", sep="\t", header=None, usecols=[0, 1, 3, 9, 10],
                      names=cols, chunksize=5_000_000):
    ch = ch[(ch.depth >= 10) & ~ch.chrom.str.contains("_|chrM|chrEBV", regex=True)]
    for code, g in ch.groupby("code"):                 # m = 5mC, h = 5hmC, a = 6mA
        tot[code][0] += g.pct.sum(); tot[code][1] += len(g)
for code, (s, n) in tot.items():
    print(code, "sites", n, "mean percent modified", round(s / n, 2))
```

Result of this run: 4,748,770 CpG positions with depth of at least 10 in each of the `m` and `h` rows, mean 5mC of 64.96% and mean 5hmC of 0.95%, plus 22,675 `a` (6mA) rows with mean 1.93%. 6mA calls in a human genome are best read as a noise floor of the model, not as a measured adenine methylation level. Sanity check: 5mC should be tens of percent and 5hmC should be a few percent or less; the opposite means the columns were misread. Note that the depth filter keeps only the best-covered sites, so these means describe that subset and not the genome as a whole.
