---
title: "2. Intermediate: the workflow"
linkTitle: "Intermediate"
weight: 2
math: true
---

{{< figure src="images/guide/g6_workflow.png" caption="**Fig. 6.2 | ChIP-seq and CUT&Tag analysis workflow.** After alignment and filtering (Bowtie2; blacklisted regions removed), the shape of the target decides the peak-calling mode: narrow for transcription factors, H3K4me3 and H3K27ac (MACS3); broad for H3K27me3, H3K36me3 and H3K9me3 (MACS3 in broad mode, SICER). CUT&RUN and CUT&Tag use SEACR or MACS3 with spike-in scaling. Replicates decide reproducibility (IDR < 0.05 or consensus peaks), and differential binding uses count models (DiffBind, csaw). Quality control: NRF, PBC1, NSC, RSC and FRiP (ENCODE), fingerprint plots, and input or IgG controls for ChIP. Schematic." >}}

| Step | Tools | Notes |
|---|---|---|
| Align, filter | Bowtie2 or BWA; remove duplicates for ChIP; blacklist | CUT&Tag has many true duplicates at low input: be cautious with deduplication |
| Peak calling | MACS3 narrow mode; broad mode or SICER-type callers for broad marks; SEACR for CUT&RUN/CUT&Tag ([Meers et al. 2019](https://doi.org/10.1186/s13072-019-0287-4)) | SEACR works without an input control |
| Replicates | IDR ([Li et al. 2011](https://doi.org/10.1214/11-AOAS466)) | ENCODE uses IDR < 0.05 |
| Normalisation | Library size; spike-in (*Drosophila* chromatin for ChIP, carry-over *E. coli* DNA for CUT&Tag) | Spike-in when global levels may change |
| Annotation | ChIPseeker ([Yu et al. 2015](https://doi.org/10.1093/bioinformatics/btv145)) | Distance to TSS, genomic features |
| Motifs | HOMER ([Heinz et al. 2010](https://doi.org/10.1016/j.molcel.2010.05.004)), MEME-ChIP ([Machanick and Bailey 2011](https://doi.org/10.1093/bioinformatics/btr189)) | De novo and known motifs at peak summits |
| Pipelines | nf-core/chipseq, nf-core/cutandrun | — |

**ENCODE quality metrics** ([Landt et al. 2012](https://doi.org/10.1101/gr.136184.111)):

| Metric | Meaning | Good |
|---|---|---|
| NRF | Non-redundant fraction | > 0.9 |
| PBC1 | One-read positions / occupied positions | > 0.9 |
| NSC | Normalised strand cross-correlation (fragment peak / minimum) | > 1.05 |
| RSC | Relative strand cross-correlation (fragment peak vs read-length "phantom" peak) | > 0.8 |
| FRiP | Fraction of reads in peaks | ≥ 1% for TFs; higher for histone marks |

{{< figure src="images/guide/g6_qc.png" caption="**Fig. 6.3 | Strand cross-correlation and peak shape.** **a**, Correlation between plus- and minus-strand read coverage of a simulated transcription-factor ChIP as a function of strand shift. Plus-strand reads mark fragment starts and minus-strand reads mark fragment ends, so the correlation peaks at the fragment length (200 bp; dotted line); NSC and RSC measure the height of this peak relative to background. **b**,**c**, A narrow transcription-factor peak (**b**) and a broad H3K27me3 domain (**c**) need different peak-calling modes; coverage is scaled to its maximum. Data are simulated." >}}

In real data, a second "phantom" peak appears at the read length, caused by mappability; RSC compares the fragment peak with it. A failed ChIP shows a phantom peak but no fragment peak.

## 2.1 Try it on real data

**Dataset.** ENCODE CTCF ChIP-seq in GM12878 cells, [ENCSR000DZN](https://www.encodeproject.org/experiments/ENCSR000DZN/): two biological replicates (FASTQ ENCFF000VUW and ENCFF000VUU, single-end 36 bp, 975 MB and 499 MB) and the matched input control from [ENCSR000EYX](https://www.encodeproject.org/experiments/ENCSR000EYX/) (ENCFF000VWV, 345 MB). Total download about 1.8 GB. CTCF is a good first target: a sharp, strong motif and tens of thousands of peaks.

**Assumed:** Linux, 8 cores, 32 GB RAM, 20 GB free disk; Bowtie2 2.5, samtools 1.20, bedtools 2.31, MACS3 3.0, idr 2.0.4, deepTools 3.5, HOMER 4.11 with the hg38 genome installed. Expected time about 1 hour, mostly alignment (about 5 GB RAM). Not executed here (`# not executed here`); accessions and URLs were checked, run times are estimates.

**Step 1. Download and align** (the Bowtie2 index and blacklist are those of section 2.1 of the [chromatin accessibility chapter](../../chromatin-accessibility/2-intermediate/#21-try-it-on-real-data)).

```bash
# not executed here
mkdir -p chip/{raw,ref,out} && cd chip
E=https://www.encodeproject.org/files
for p in ENCFF000VUW:rep1 ENCFF000VUU:rep2 ENCFF000VWV:input; do
  curl -sL -o raw/${p#*:}.fastq.gz $E/${p%%:*}/@@download/${p%%:*}.fastq.gz
done
curl -sL https://genome-idx.s3.amazonaws.com/bt/GRCh38_noalt_as.zip -o ref/idx.zip && unzip -q ref/idx.zip -d ref/idx
curl -sL https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/hg38-blacklist.v2.bed.gz | zcat > ref/hg38-blacklist.v2.bed
for s in rep1 rep2 input; do
  bowtie2 -x ref/idx/GRCh38_noalt_as -U raw/$s.fastq.gz -p 8 --very-sensitive 2> out/$s.bowtie2.log \
   | samtools view -u -q 30 -F 1804 - | samtools sort -@ 4 -u - | samtools markdup -r -@ 4 - out/$s.dedup.bam
  bedtools intersect -v -a out/$s.dedup.bam -b ref/hg38-blacklist.v2.bed > out/$s.bam && samtools index out/$s.bam
done
```

**Step 2. Call peaks per replicate and apply IDR.** A permissive threshold (`-p 1e-2`) is deliberate: IDR needs noise peaks in the tail to model them.

```bash
# not executed here
mkdir -p out/peaks out/idr
for s in rep1 rep2; do
  macs3 callpeak -t out/$s.bam -c out/input.bam -f BAM -g hs -n $s -p 1e-2 --keep-dup all --outdir out/peaks
  sort -k8,8nr out/peaks/${s}_peaks.narrowPeak > out/peaks/$s.sorted.narrowPeak
done
idr --samples out/peaks/rep1.sorted.narrowPeak out/peaks/rep2.sorted.narrowPeak \
    --input-file-type narrowPeak --rank p.value --idr-threshold 0.05 \
    --output-file out/idr/ctcf.idr --plot --log-output-file out/idr/idr.log
wc -l out/idr/ctcf.idr
```

**Step 3. Signal tracks and a heatmap.**

```bash
# not executed here
for s in rep1 rep2; do
  bamCompare -b1 out/$s.bam -b2 out/input.bam --operation log2 --scaleFactorsMethod readCount \
             --extendReads 200 --binSize 50 -p 8 -o out/$s.log2.bw
done
cut -f1-3 out/idr/ctcf.idr > out/idr/ctcf.bed
computeMatrix reference-point --referencePoint center -b 2000 -a 2000 -R out/idr/ctcf.bed \
              -S out/rep1.log2.bw out/rep2.log2.bw --skipZeros -p 8 -o out/ctcf.mat.gz
plotHeatmap -m out/ctcf.mat.gz -o out/ctcf_heatmap.png --colorMap RdBu_r --sortUsing max
```

**Step 4. Motif enrichment with HOMER.**

```bash
# not executed here
awk 'BEGIN{OFS="\t"} {print $1,$2,$3,"peak"NR,0,"+"}' out/idr/ctcf.idr > out/idr/ctcf.homer.bed
findMotifsGenome.pl out/idr/ctcf.homer.bed hg38 out/homer -size 200 -mask -p 8
head -5 out/homer/knownResults.txt | cut -f1-6
```

**Sanity checks.** (1) `idr.log` and the IDR plot should show a large block of reproducible peaks, `ctcf.idr` should hold tens of thousands of lines, and the peaks should largely overlap the ENCODE set ENCFF960ZGP (`bedtools intersect -u -a ENCFF960ZGP.bed.gz -b out/idr/ctcf.bed | wc -l`; download it from `$E/ENCFF960ZGP/@@download/ENCFF960ZGP.bed.gz`). (2) The heatmap should show a narrow band of enrichment exactly at the peak centre in both replicates and none in the flanks. (3) The top row of `knownResults.txt` should be the CTCF motif with a very small p-value; if it is not, the peaks, the genome build or the antibody are wrong. The ENCODE thresholds for replicate concordance are listed in section 3.4.
