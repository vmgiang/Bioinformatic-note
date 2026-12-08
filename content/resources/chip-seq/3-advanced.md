---
title: "3. Advanced"
linkTitle: "Advanced"
weight: 3
math: true
---

## 3.1 How IDR works

Rank peaks in each replicate by signal. True peaks tend to rank high in both replicates; noise peaks rank randomly. IDR fits a two-component copula mixture (reproducible versus irreproducible) to the paired ranks and gives each peak the probability of belonging to the irreproducible component. Keeping peaks with IDR below 0.05 keeps the reproducible set without choosing an arbitrary p-value threshold per replicate. Call peaks permissively (for example p < 0.01, a few hundred thousand peaks) before IDR, so that the model sees the noise component.

## 3.2 Spike-in normalisation

When a treatment changes a mark genome-wide (for example, an EZH2 inhibitor removing H3K27me3), library-size or TMM normalisation hides the effect, because both assume most regions do not change. A fixed amount of foreign chromatin per cell solves this.

> **Worked example.** Control and treated libraries each have 10 million human reads. Equal amounts of *Drosophila* chromatin were added per cell; the control gives 0.2 million fly reads and the treated sample 0.4 million. Relative to the spike-in, the treated sample has half as much human (target) signal per cell. Scaling factors proportional to 1/spike-in reads are 1/0.2 = 5 and 1/0.4 = 2.5, so the treated track is scaled to half the control. Without the spike-in, both tracks would look equal.

## 3.3 Differential binding

[Eder and Grebien 2022](https://doi.org/10.1186/s13059-022-02686-y) benchmarked 33 tools and found that performance depends on peak shape (narrow versus broad) and on the regulation scenario (balanced changes versus global loss). DiffBind and csaw ([Lun and Smyth 2016](https://doi.org/10.1093/nar/gkv1191)) were among the most robust. Use a consensus peak set, count reads per peak in every sample, and test with DESeq2 or edgeR; for broad marks, window-based tests (csaw) avoid depending on peak boundaries.

## 3.4 ENCODE4 standards and the blacklist

ENCODE4 sets per-target standards that are worth using as default cut-offs even outside ENCODE (see its [ChIP-seq standards pages](https://www.encodeproject.org/chip-seq/histone/)):

| Item | Standard (ENCODE4) |
|---|---|
| Replicates | Two biological replicates per experiment |
| Control | One input control per experiment, matched in run type and read length |
| Library complexity | NRF > 0.9, PBC1 > 0.9, PBC2 > 10 (preferred) |
| Depth, narrow histone marks | About 20 million usable fragments per replicate |
| Depth, broad histone marks | About 45 million usable fragments per replicate (H3K9me3 is an exception, counted as total mapped reads, because most of it lies in repeats) |
| Depth, transcription factors | About 20 million usable fragments per replicate; 10–20 million is flagged as low depth |
| TF replicate concordance | IDR-based rescue and self-consistency ratios both below 2 |

"Usable fragments" are those left after filtering for mapping quality, mitochondrial reads and duplicates. A run that fails depth by a little but passes complexity can still be informative; a run that passes depth but fails complexity (low NRF) contains many copies of few fragments and does not.

**Blacklist v2.** The ENCODE blacklist ([Amemiya et al. 2019](https://doi.org/10.1038/s41598-019-45839-z)) lists regions that attract high signal in nearly every assay regardless of antibody, mostly satellite repeats, centromeres, telomeres and other high-copy or poorly assembled sequence. Remove these from reads or peaks before computing FRiP or comparing replicates; otherwise a handful of artefact peaks dominate the top of every ranked list. Use the list that matches your genome build, and add your own mask for sample-specific copy-number gains in cancer lines, because the standard list does not know about them.

## 3.5 CUT&RUN and CUT&Tag: what is different

1. **Low background changes the statistics.** Reads are concentrated at the target and the rest of the genome is almost empty. MACS-style local-background estimates then approach zero, so tiny read clusters become "significant". **SEACR** ([Meers et al. 2019](https://doi.org/10.1186/s13072-019-0287-4)) therefore takes contiguous blocks of signal, ranks them by area under the curve, and sets the threshold either from an IgG track or from a user-chosen top fraction of blocks; *stringent* mode applies the more conservative cut-off and *relaxed* mode the less conservative one. A common choice is stringent for transcription factors and relaxed for histone marks, where you accept more false positives to keep weak domains.
2. **Fragment size carries information.** In CUT&RUN, factors bound to DNA release short fragments (roughly 120 bp or less) while nucleosome-bound marks release nucleosome-sized ones, so size selection can sharpen a TF profile.
3. **Duplicates are not PCR duplicates.** The same cut sites are reused at low input; keep duplicates or use UMIs (see exercise 2).
4. **IgG is the control.** It reports non-specific tethering of the nuclease or Tn5, and sets the SEACR threshold.
5. **Carry-over *E. coli* DNA as spike-in.** The recombinant protein A–MNase or protein A/G–Tn5 is produced in *E. coli* and drags in a small, roughly constant amount of bacterial DNA per reaction, which is tagged along with the sample ([Meers et al. 2019](https://doi.org/10.7554/eLife.46314), and see [Kaya-Okur et al. 2019](https://doi.org/10.1038/s41467-019-09982-5)). Because the amount depends on enzyme and cell number, not on the antibody target, the *E. coli* read count can serve as an internal reference, provided that cell numbers, enzyme amounts and incubation are matched across samples. If you do not match them, add a defined amount of a foreign genome instead (the logic of [Orlando et al. 2014](https://doi.org/10.1016/j.celrep.2014.10.018)).

> **Worked example: spike-in scaling factor.** Following the usual convention, scaling factor $= C / N_{\text{spike}}$, with an arbitrary constant $C = 10{,}000$ chosen only to give convenient numbers. The control has 10,000,000 human reads and 20,000 *E. coli* reads; the treated sample has 12,000,000 human reads and 60,000 *E. coli* reads.
>
> - Control: $10{,}000 / 20{,}000 = 0.5$. Scaled human reads $= 10{,}000{,}000 \times 0.5 = 5{,}000{,}000$.
> - Treated: $10{,}000 / 60{,}000 = 0.1667$. Scaled human reads $= 12{,}000{,}000 \times 0.1667 = 2{,}000{,}000$.
> - Ratio treated/control $= 2.0/5.0 = 0.40$.
>
> The treated sample has more reads in total but, relative to the reference, only 40% of the control's target signal. Library-size normalisation would call them 1.2:1. Check that the spike-in itself behaves: if replicates of the same condition differ in spike-in fraction by more than about 2-fold, the reference is unreliable and the scaled result should not be trusted.

**SEACR on public CUT&Tag data.** The K562 H3K27me3 CUT&Tag library (GSM3536515, run SRR8383511, 4.2 million read pairs, 174 MB) and the K562 IgG control (GSM3560264, run SRR8435051, 1.9 million pairs, 77 MB) from [GSE124557](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE124557) are small enough for a laptop-scale run of a few minutes. Alignment settings follow the CUT&Tag data-processing protocol of the Henikoff lab; SEACR is the script `SEACR_1.3.sh` from its [GitHub repository](https://github.com/FredHutch/SEACR) (needs R). Not executed here.

```bash
# not executed here
B=ftp.sra.ebi.ac.uk/vol1/fastq
curl -sO https://$B/SRR838/001/SRR8383511/SRR8383511_1.fastq.gz -O https://$B/SRR838/001/SRR8383511/SRR8383511_2.fastq.gz
curl -sO https://$B/SRR843/001/SRR8435051/SRR8435051_1.fastq.gz -O https://$B/SRR843/001/SRR8435051/SRR8435051_2.fastq.gz
curl -sL https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes -o hg38.chrom.sizes
for s in SRR8383511:k27me3 SRR8435051:igg; do
  r=${s%%:*}; n=${s##*:}
  bowtie2 --end-to-end --very-sensitive --no-mixed --no-discordant --phred33 -I 10 -X 700 -p 8 \
          -x ref/idx/GRCh38_noalt_as -1 ${r}_1.fastq.gz -2 ${r}_2.fastq.gz 2> $n.log \
   | samtools view -u -q 10 - | samtools sort -n -o $n.nsort.bam -
  bedtools bamtobed -bedpe -i $n.nsort.bam | awk '$1==$4 && $6-$2 < 1000 {print $1"\t"$2"\t"$6}' \
   | sort -k1,1 -k2,2n > $n.fragments.bed
  bedtools genomecov -bg -i $n.fragments.bed -g hg38.chrom.sizes > $n.bedgraph
done
bash SEACR_1.3.sh k27me3.bedgraph igg.bedgraph norm relaxed k27me3     # writes k27me3.relaxed.bed
```

SEACR's arguments are the target bedGraph, the control bedGraph (or a top-fraction number such as `0.01` instead of a control), `norm` or `non` for normalising the control to the target, `stringent` or `relaxed`, and an output prefix. `relaxed` is the usual starting point for broad marks such as H3K27me3. Check: the output BED should hold regions of several kilobases (`awk '{print $3-$2}' k27me3.relaxed.bed | sort -n | awk '{a[NR]=$1} END{print a[int(NR/2)+1]}'` prints the median width), and the fragment-length histogram from `awk '{print $3-$2}' k27me3.fragments.bed` should show a mono-nucleosome peak near 150–200 bp.

## 3.6 Broad marks and domain calling

Broad marks (H3K27me3, H3K36me3, H3K9me3) are better described as **domains** than peaks: signal is low but extended, and narrow-peak callers fragment a domain into pieces or miss it altogether.

- **SICER** ([Zang et al. 2009](https://doi.org/10.1093/bioinformatics/btp340)) divides the genome into windows (200 bp by default), keeps windows whose counts are significant, merges them across a gap of a few windows, and scores each merged island against the control. **epic2** ([Stovner and Sætrom 2020](https://doi.org/10.1093/bioinformatics/btz232)) is a fast reimplementation of the SICER algorithm with a corrected statistical test; use it where SICER was previously used.
- **MACS3 `--broad`** links nearby narrow peaks into broad regions; it is the simplest choice and works well in nf-core pipelines.
- **ChromHMM** ([Ernst and Kellis 2012](https://doi.org/10.1038/nmeth.1906)) is not a peak caller: it segments the genome into chromatin states from the combination of several marks, and is the standard way to summarise many marks together.

Tune and report the gap size and window size, because they decide whether neighbouring H3K27me3 domains are merged; two groups using different values will not agree on "the number of domains".

**Differential binding with csaw windows.** [Lun and Smyth 2016](https://doi.org/10.1093/nar/gkv1191) count reads in sliding windows (width about the fragment size for sharp marks, wider for broad marks), keep windows with enough signal over the background, test the counts with edgeR's negative-binomial quasi-likelihood model, and merge adjacent significant windows into regions, combining their p-values (Simes) so that the false-discovery rate is controlled for *regions*, not windows. For composition bias, estimate TMM normalisation factors from large bins (for example 10 kb) rather than from windows near peaks; this prevents a real global change from being normalised away, unless you also supply spike-in factors.

**Narrow versus broad calls on the same data.** ENCODE H3K27me3 ChIP-seq in GM12878 (ENCSR000DRX, replicate 1 = ENCFF001EXM) against its input (ENCFF001HID), aligned as in section 2.1. Not executed here.

```bash
# not executed here
macs3 callpeak -t h3k27me3.bam -c input.bam -f BAM -g hs -n k27_narrow -q 0.05 --keep-dup all --outdir calls
macs3 callpeak -t h3k27me3.bam -c input.bam -f BAM -g hs -n k27_broad --broad --broad-cutoff 0.1 \
               -q 0.05 --keep-dup all --outdir calls
for f in calls/k27_narrow_peaks.narrowPeak calls/k27_broad_peaks.broadPeak; do
  echo $f $(wc -l < $f) "median width:" $(awk '{print $3-$2}' $f | sort -n | awk '{a[NR]=$1} END{print a[int(NR/2)+1]}')
done
```

`--broad` links nearby narrow-peak windows into one region, tested at `--broad-cutoff` (default 0.1), while `-q` is the cut-off for the seed peaks. On a broad mark the broad call should give fewer, much wider regions than the narrow call, which breaks each domain into pieces; for a narrow mark such as H3K4me3 (ENCSR000DRY) the two should be similar.

## 3.7 Motif enrichment

HOMER and MEME-ChIP ask whether a sequence motif is more common at peaks than at matched background sequence, and whether a *new* motif can be found de novo. Take sequences of fixed length (typically 200 bp for TFs, centred on the summit; use 500 bp or more for broad marks) and a background matched for GC content, because GC-rich promoters otherwise score every GC-rich motif.

> **Worked example: HOMER's hypergeometric test.** There are 1,000 target peaks and 10,000 background sequences. A motif occurs in 220 targets (22%) and in 1,000 backgrounds (10%). Fold enrichment is $22\%/10\% = 2.2$. The 11,000 sequences together contain 1,220 motif hits. The probability of seeing at least 220 hits among the 1,000 targets by chance is $P = \sum_{k \ge 220} \binom{1220}{k}\binom{9780}{1000-k} / \binom{11000}{1000} = 8.8 \times 10^{-26}$ (hypergeometric tail). The p-value is extremely small, but it does not say the motif is *the* regulator: families share motifs (for example the AP-1 family), so check which paralogue is expressed, and look at motif position relative to the summit: true binding motifs peak sharply at the centre, contaminants are spread out.

The hypergeometric test of the worked example above, as code (run, and it reproduces $8.8 \times 10^{-26}$):

```python
from scipy.stats import hypergeom

n_target, n_bg, hits_target, hits_bg = 1000, 10000, 220, 1000
N, K = n_target + n_bg, hits_target + hits_bg           # all sequences, all sequences with the motif
p = hypergeom.sf(hits_target - 1, N, K, n_target)       # P(X >= 220) when drawing 1,000 of 11,000
print(f"fold enrichment {(hits_target/n_target)/(hits_bg/n_bg):.1f}, p = {p:.2e}")   # 2.2, 8.77e-26
```

**MEME-ChIP on peak summits.** Take 200 bp centred on the summit of the CTCF IDR peaks from section 2.1 (column 10 of the IDR output is the summit offset from the peak start) and test them against JASPAR 2024 (`JASPAR2024_CORE_vertebrates_non-redundant_pfms_meme.txt`). Not executed here; MEME Suite 5.5 and a GRCh38 FASTA with `chr` names (for example the GENCODE primary assembly) assumed.

```bash
# not executed here
awk 'BEGIN{OFS="\t"} {s=$2+$10; print $1, s-100, s+100}' out/idr/ctcf.idr > out/idr/ctcf.summits.bed
bedtools getfasta -fi GRCh38.primary_assembly.genome.fa -bed out/idr/ctcf.summits.bed -fo out/idr/ctcf.summits.fa
meme-chip -oc out/memechip -db JASPAR2024_CORE_vertebrates_non-redundant_pfms_meme.txt \
          -meme-nmotifs 3 -meme-maxw 20 out/idr/ctcf.summits.fa
```

Open `out/memechip/index.html`: the top de novo motif should match CTCF, and CentriMo (part of MEME-ChIP) should show it concentrated at the centre of the sequences rather than spread across them.

## 3.8 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Poisson with local background | Reads in a window are Poisson around a local rate estimated from the control and surrounding windows | Narrow peak calling | MACS3 | Overdispersed in real data; unstable when the background is near zero (CUT&Tag) |
| AUC-block thresholding | Target signal blocks exceed those from IgG or from a top-fraction cut | CUT&RUN / CUT&Tag peaks | SEACR | Sensitive to depth and normalisation choice |
| Window-based enrichment against a gap-tolerant background | Domain scores follow a Poisson-like background over merged windows | Broad domains | SICER, epic2, MACS3 broad | Result depends on window and gap settings |
| Irreproducible Discovery Rate (copula mixture) | Reproducible peaks have consistent ranks in replicates; noise peaks are random | Reproducible peak sets | IDR | Needs two replicates and permissive input; not for global changes |
| Negative-binomial GLM | Counts have variance $\mu + \phi\mu^2$; dispersion shrunk | Differential binding | DiffBind, csaw (edgeR), DESeq2 | Normalisation assumptions fail with global change unless spike-in used |
| Hidden Markov model | Chromatin state is a hidden label that emits mark combinations | Chromatin-state maps | ChromHMM | Needs several marks; state number is a choice |
| Hypergeometric or binomial test | Motif hits are drawn without replacement from a matched background | Motif enrichment | HOMER, MEME-ChIP | Background choice determines the result |
| CNN on sequence | Binding is a learnable function of local sequence | Binding prediction, variant effects | BPNet and relatives | Cell-type specific; bias in ChIP signal can be learned |

**Which to choose.** Narrow marks with a control: MACS3, then IDR with replicates. CUT&RUN/CUT&Tag: SEACR or MACS3 with an IgG, and spike-in only when the sample-to-sample amounts of enzyme and cells are matched. Broad marks: epic2 or MACS3 broad, then csaw windows for differential tests. When you expect a global change in a mark, use spike-in factors for edgeR/DESeq2 rather than relying on TMM. For motif work, use HOMER for a quick known-motif scan and MEME-ChIP for de novo discovery at summits, with matched background in both.
