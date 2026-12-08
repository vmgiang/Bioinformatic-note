---
title: "2. Intermediate: the workflow"
linkTitle: "Intermediate"
weight: 2
math: true
---

{{< figure src="images/guide/g5_workflow.png" caption="**Fig. 5.3 | Bulk and single-cell ATAC-seq workflows.** Top, bulk: trimming and alignment (Bowtie2); removal of mitochondrial reads, duplicates and blacklisted regions; Tn5 shift correction (+4/−5); peak calling (MACS3); reproducible peaks (IDR or consensus) and differential accessibility (DiffBind). Bottom, single cell: fragment files; cell quality control (TSS enrichment, fragments per cell, FRiP); a cell × tile or peak matrix; latent semantic indexing (TF-IDF and SVD) or spectral embedding; clustering with chromVAR motif deviations; and peak–gene links, including from multiome data. Tools: nf-core/atacseq (bulk); ArchR, Signac and SnapATAC2 (single cell). Schematic." >}}

| Step | Tools | Notes |
|---|---|---|
| Trim, align | fastp or Trim Galore; Bowtie2 or BWA-MEM2 | Paired-end |
| Filter | Remove mitochondrial reads, duplicates, ENCODE blacklist regions ([Amemiya et al. 2019](https://doi.org/10.1038/s41598-019-45839-z)) | Mito reads can be half the library |
| Tn5 shift | +4 bp on the + strand, −5 bp on the − strand | Centres the insertion |
| Peak calling | MACS3 (successor of MACS2), Genrich | Either call on whole fragments (`-f BAMPE`) or on cut sites (`--nomodel --shift -75 --extsize 150`) |
| Reproducibility | IDR or consensus peaks across replicates | See the [ChIP-seq chapter](../../chip-seq/3-advanced/#31-how-idr-works) |
| Differential accessibility | DiffBind, DESeq2/edgeR on peak counts | Same count models as RNA-seq |
| Footprinting | TOBIAS ([Bentsen et al. 2020](https://doi.org/10.1038/s41467-020-18035-1)) | A bound factor protects its site from Tn5 |
| Pipeline | nf-core/atacseq | — |

**Consensus peaks.** Peaks called separately per sample have different boundaries. Merge them into one set (for example, peaks found in at least two samples, resized to a fixed width around the summit) before counting, or the count matrix compares different regions across samples.

## 2.1 Try it on real data

**Dataset.** ENCODE experiment [ENCSR095QNB](https://www.encodeproject.org/experiments/ENCSR095QNB/): ATAC-seq on GM12878 cells, paired-end 2 × 100 bp. Replicate 1 is ENCFF411MVZ (read 1, 2.2 GB) and ENCFF736ZWY (read 2, 2.4 GB). The recipe uses only the first 10 million read pairs of each file, which is enough to see the full signature of a good library and keeps the run short. (A head-of-file subset is not a random sample, because reads are ordered by flow-cell position; use the whole file for any real analysis.)

**Assumed:** Linux, 8 cores, 32 GB RAM, 25 GB free disk; fastp 0.23, Bowtie2 2.5, samtools 1.20, deepTools 3.5, MACS3 3.0, bedtools 2.31, pyBigWig. Expected time is about 45–60 minutes, most of it in Bowtie2 (about 5 GB RAM). None of the commands below was executed for this page (`# not executed here`); the accessions and URLs were checked, the run times are estimates.

**Step 1. Download a subset and the references.**

```bash
# not executed here
mkdir -p atac/{raw,ref,out} && cd atac
E=https://www.encodeproject.org/files
curl -sL $E/ENCFF411MVZ/@@download/ENCFF411MVZ.fastq.gz | zcat | head -n 40000000 | gzip > raw/rep1_R1.fastq.gz
curl -sL $E/ENCFF736ZWY/@@download/ENCFF736ZWY.fastq.gz | zcat | head -n 40000000 | gzip > raw/rep1_R2.fastq.gz
# Bowtie2 index (GRCh38, no ALT contigs, chr-prefixed names; 3.7 GB), blacklist v2, annotation, FASTA
curl -sL https://genome-idx.s3.amazonaws.com/bt/GRCh38_noalt_as.zip -o ref/idx.zip && unzip -q ref/idx.zip -d ref/idx
curl -sL https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/hg38-blacklist.v2.bed.gz | zcat > ref/hg38-blacklist.v2.bed
curl -sL https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.basic.annotation.gtf.gz | zcat > ref/gencode.gtf
```

`head` closes the pipe early, so curl may print a "write error" message; it is harmless. The blacklist file should have 636 lines.

**Step 2. Trim, align, filter.**

```bash
# not executed here
fastp -i raw/rep1_R1.fastq.gz -I raw/rep1_R2.fastq.gz -o out/R1.fq.gz -O out/R2.fq.gz \
      --detect_adapter_for_pe -w 8 -j out/fastp.json -h out/fastp.html
bowtie2 -x ref/idx/GRCh38_noalt_as --very-sensitive -X 2000 --no-mixed --no-discordant \
        -p 8 -1 out/R1.fq.gz -2 out/R2.fq.gz 2> out/bowtie2.log \
 | samtools view -u -q 30 -f 2 -F 1804 - \
 | samtools sort -n -u -@ 4 - \
 | samtools fixmate -m -u - - \
 | samtools sort -u -@ 4 - \
 | samtools markdup -r -@ 4 - out/rep1.rmdup.bam
samtools index out/rep1.rmdup.bam
samtools idxstats out/rep1.rmdup.bam | awk '{t+=$3} $1=="chrM"{m=$3} END{print "chrM fraction:", m/t}'
samtools view -b -o out/rep1.noM.bam out/rep1.rmdup.bam $(samtools idxstats out/rep1.rmdup.bam | cut -f1 | grep -v -e '^chrM$' -e '^\*$')
samtools index out/rep1.noM.bam
```

`-F 1804` drops unmapped, mate-unmapped, secondary, QC-fail and duplicate reads; `-f 2` keeps properly paired reads. `fixmate -m` adds the mate-score tags that `markdup` needs, which is why the BAM is name-sorted first and coordinate-sorted afterwards.

**Step 3. Tn5 shift, blacklist, peaks.**

```bash
# not executed here
alignmentSieve -b out/rep1.noM.bam -o out/rep1.shift.unsorted.bam --ATACshift \
               --blackListFileName ref/hg38-blacklist.v2.bed -p 8
samtools sort -@ 4 -o out/rep1.shift.bam out/rep1.shift.unsorted.bam && samtools index out/rep1.shift.bam
macs3 callpeak -t out/rep1.shift.bam -f BAMPE -g hs -n rep1 --outdir out/peaks -q 0.01 --keep-dup all
wc -l out/peaks/rep1_peaks.narrowPeak
```

Duplicates were already removed with `samtools markdup`, hence `--keep-dup all`. MACS3 with `-f BAMPE` uses each real fragment instead of modelling a fragment size.

**Step 4. QC: fragment sizes, TSS enrichment, FRiP.**

```bash
# not executed here
bamPEFragmentSize -b out/rep1.noM.bam --histogram out/fragsize.png --maxFragmentLength 1000 -p 8
bamCoverage -b out/rep1.shift.bam -o out/rep1.insertions.bw --Offset 1 --binSize 1 --normalizeUsing CPM -p 8
awk -F'\t' '$3=="transcript" && $1 ~ /^chr([0-9]+|X)$/ {t=($7=="+")?$4-1:$5; print $1"\t"t"\t"t+1}' ref/gencode.gtf | sort -u > out/tss.bed
samtools view -c -L out/peaks/rep1_peaks.narrowPeak out/rep1.shift.bam | awk -v n=$(samtools view -c out/rep1.shift.bam) '{print "FRiP:", $1/n}'
```

```python
# not executed here: TSS enrichment = smoothed centre / mean of the outer 100 bp on each side (±2 kb window)
import numpy as np, pyBigWig
bw = pyBigWig.open("out/rep1.insertions.bw")
tss = [l.split("\t")[:2] for l in open("out/tss.bed")][::5]            # every 5th TSS is plenty
prof = []
for chrom, pos in tss:
    pos = int(pos)
    if pos >= 2000 and pos + 2000 <= bw.chroms().get(chrom, 0):
        prof.append(np.nan_to_num(np.array(bw.values(chrom, pos - 2000, pos + 2000))))
prof = np.mean(prof, axis=0)
smooth = np.convolve(prof, np.ones(51) / 51, mode="same")
print("TSS enrichment:", smooth[1900:2100].max() / np.r_[prof[:100], prof[-100:]].mean())
```

**Sanity checks.** (1) The fragment-length histogram should show a sharp nucleosome-free peak below 100 bp and a shoulder or peak near 200 bp (Fig. 5.2a). (2) TSS enrichment should exceed about 7 and FRiP about 0.2–0.3 (table in section 1.3); `bowtie2.log` should report an overall alignment rate above 90%, and the chrM fraction should be well below 50%. (3) `rep1_peaks.narrowPeak` should hold tens of thousands of peaks. A useful cross-check is to download the ENCODE IDR peaks of the same experiment (`curl -sL $E/ENCFF945SYZ/@@download/ENCFF945SYZ.bed.gz -o ref/encode_idr.bed.gz`, GRCh38) and count how many are recovered: `bedtools intersect -u -a ref/encode_idr.bed.gz -b out/peaks/rep1_peaks.narrowPeak | wc -l`, against `zcat ref/encode_idr.bed.gz | wc -l`. Most ENCODE peaks should also be found by a 10-million-pair subset (a rule of thumb, not a tested figure); a very low overlap points to a wrong genome build or a failed step.
