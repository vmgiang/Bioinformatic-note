---
title: "2. Intermediate: the standard workflow"
linkTitle: "Intermediate"
weight: 2
math: true
---

{{< figure src="images/guide/g3_workflow.png" caption="**Fig. 3.2 | A standard bulk RNA-seq workflow.** After trimming and quality control (fastp, FastQC), reads are either aligned with STAR, giving BAM files for quality control (RSeQC, Qualimap) and for splicing, variant and allele-specific analyses, or quantified directly with Salmon. Transcript estimates are summarised to genes with tximport, modelled with DESeq2, edgeR or limma-voom, and followed by MA and volcano plots with shrunken fold changes and gene-set analysis. nf-core/rnaseq runs STAR and Salmon together and collects all quality control in one MultiQC report. Schematic." >}}

| Step | Tools | Notes |
|---|---|---|
| Read QC, trimming | FastQC, fastp | Adapter content, base quality |
| Alignment | STAR ([Dobin et al. 2013](https://doi.org/10.1093/bioinformatics/bts635)) | Spliced alignment; BAMs for QC, splicing and variant calling |
| Quantification | Salmon ([Patro et al. 2017](https://doi.org/10.1038/nmeth.4197)), kallisto ([Bray et al. 2016](https://doi.org/10.1038/nbt.3519)) | Models reads that map to several isoforms |
| Import | tximport | Sums transcript estimates to genes with an offset for length |
| Differential expression | DESeq2 ([Love et al. 2014](https://doi.org/10.1186/s13059-014-0550-8)), edgeR ([Robinson and Oshlack 2010](https://doi.org/10.1186/gb-2010-11-3-r25)), limma-voom ([Law et al. 2014](https://doi.org/10.1186/gb-2014-15-2-r29)) | Section 3 |
| Pipeline | nf-core/rnaseq | Runs STAR and Salmon together; the sensible default |

## 2.1 Quality control

| Metric | Typical good value (human, poly(A)) | A bad value suggests |
|---|---|---|
| Uniquely mapped reads | > 70–80% | Contamination, wrong species, degraded RNA |
| rRNA fraction | < 5% | Failed selection or depletion |
| Exonic fraction | > 60% for poly(A); lower for total RNA | Genomic DNA contamination, pre-mRNA |
| Gene-body coverage | even from 5′ to 3′ | Strong 3′ bias = degraded RNA (low RIN) |
| Strandedness | > 90% of reads on the expected strand | Wrong kit setting or unstranded library |
| Sample PCA | groups by condition | Groups by batch or RIN: confounding |

Duplication is high in RNA-seq for a good reason (highly expressed genes); do not remove duplicates without UMIs.

## 2.2 Design

{{< figure src="images/guide/g3_design.png" caption="**Fig. 3.3 | Batch must not coincide with condition.** **a**, A confounded design: all six control samples are in batch 1 and all six treated samples in batch 2, so batch and condition are the same variable and no model can separate them. **b**, A balanced design with three samples of each condition in each batch; a model of the form ~ batch + condition estimates both effects. Schematic." >}}

**Replicates.** [Schurch et al. 2016](https://doi.org/10.1261/rna.053959.115) sequenced 48 replicates per condition in yeast and recommended at least six biological replicates per group, and at least twelve when changes of every size matter. Three replicates detect only large fold changes. Depth beyond 20–30 million reads per sample adds less than another replicate.

**Pitfalls.**

- Batch confounded with condition (all controls sequenced in one run).
- Treating technical replicates as biological replicates.
- Filtering genes with a rule that depends on the condition labels.

## 2.3 Quantification in depth

**Two ways to count.** *Alignment-based counting* aligns reads to the genome with a splice-aware aligner (STAR), then assigns each read to a gene with featureCounts ([Liao et al. 2013](https://doi.org/10.1093/bioinformatics/btt656)) or HTSeq ([Anders et al. 2014](https://doi.org/10.1093/bioinformatics/btu638)). Each read is a whole integer count for one gene; reads overlapping two genes or several isoforms are either dropped as ambiguous or assigned by a rule. This is simple, robust and gives a BAM, but it cannot say *which isoform* a read came from. *Selective alignment* (Salmon; kallisto uses pseudoalignment) maps reads to the transcriptome only, keeps every compatible transcript for each read and then estimates abundances statistically. [Srivastava et al. 2020](https://doi.org/10.1186/s13059-020-02151-8) showed that the mapping method itself changes transcript abundance estimates, which is why Salmon's selective alignment (with decoy sequences from the genome) is preferred to naive transcriptome mapping.

| | featureCounts / HTSeq | Salmon / kallisto |
|---|---|---|
| Input | Genome BAM (STAR) | FASTQ (or transcriptome BAM) |
| Unit counted | Reads per gene | Estimated fragments per transcript |
| Multi-isoform reads | Dropped or assigned by rule | Shared by an EM algorithm |
| Gives transcript-level estimates | No | Yes (needed for DTU, isoform switching) |
| Outputs useful for QC, variants | Yes (BAM) | No |
| Typical use | Gene-level DE with BAM-based QC | Gene- or transcript-level DE, fast, low memory |

Use both only through nf-core/rnaseq (STAR then Salmon): you get BAM-based QC and the better estimates.

**Equivalence classes.** Many reads are compatible with exactly the same set of transcripts. Salmon groups them: all reads compatible with {A} form one class, those compatible with {A, B} another. The EM algorithm then works on a few class counts rather than millions of reads. Each class $c$ has a count $n_c$ and a set of compatible transcripts. The EM iterates two steps: (E) divide each class count among its transcripts in proportion to the current abundance per base, $\alpha_t / \ell_t$; (M) sum the shares to give new transcript read estimates $\alpha_t$. Here $\ell_t$ is the *effective length* (transcript length minus the mean fragment length, so a transcript is penalised for positions where a fragment cannot start). The real Salmon likelihood also includes fragment-length, positional and GC bias terms; the example below keeps only length.

> **Worked example: one EM step for two transcripts sharing reads.** Transcript A has effective length $\ell_A = 900$ and B has $\ell_B = 1900$. There are 120 fragments in three classes: 60 compatible only with A, 20 only with B, and 40 compatible with both. Start with $\alpha_A = \alpha_B = 60$.
>
> 1. Rates: $\alpha_A/\ell_A = 60/900 = 0.0667$ and $\alpha_B/\ell_B = 60/1900 = 0.0316$.
> 2. E step for the shared class: A gets $0.0667/(0.0667+0.0316) = 0.679$ of the 40 fragments (27.14) and B gets 0.321 (12.86).
> 3. M step: $\alpha_A = 60 + 27.14 = 87.14$ and $\alpha_B = 20 + 12.86 = 32.86$.
> 4. Repeat. After iteration 2: 93.94 and 26.06; iteration 3: 95.35 and 24.65; iteration 5: 95.69 and 24.31. The fixed point is $\alpha_A = 95.71$, $\alpha_B = 24.29$.
>
> The shared reads end up mostly on A because A is the shorter transcript with more unique evidence, so a given read is more likely to come from it. Counting unique reads only would give 60 and 20; splitting shared reads evenly would give 80 and 40. Converting to TPM (rate $\alpha_t/\ell_t$, rescaled to sum to $10^6$) gives 892,670 for A and 107,330 for B.

**tximport and the length offset.** Transcript-level estimates are summed to genes with tximport ([Soneson et al. 2015](https://doi.org/10.12688/f1000research.7563.2)). The problem it solves is that a gene's average transcript length changes between samples when isoform usage changes, so raw summed counts confound expression with length. tximport therefore supplies the DESeq2 or edgeR model with a gene-by-sample **offset** built from the average transcript length per sample, divided by its geometric mean across samples.

> **Worked example: why the offset matters.** A gene has isoform 1 (1,000 bp) and isoform 2 (3,000 bp). In sample 1 the abundance fractions are 80% and 20%; in sample 2 they are 20% and 80%. Both samples have 1,000 counts for the gene.
>
> 1. Average length: sample 1 = $0.8 \times 1000 + 0.2 \times 3000 = 1400$ bp; sample 2 = $0.2 \times 1000 + 0.8 \times 3000 = 2600$ bp.
> 2. Geometric mean: $\sqrt{1400 \times 2600} = 1907.9$ bp. Offsets (length / geometric mean): 0.734 and 1.363.
> 3. Length-aware expression is count / length: $1000/1400 = 0.714$ and $1000/2600 = 0.385$, a 1.86-fold decrease ($\log_2 = 0.89$) in sample 2.
>
> A model on raw counts sees no change. With the offset, DESeq2 correctly reports a decrease of roughly 1.86-fold: the same number of reads came from a longer transcript, so fewer molecules were present. This is the case for using tximport rather than rounding TPM or counts yourself.

**Decision rule.** Use alignment-based counts when a BAM is needed anyway (variant calling, allele-specific expression, fusion calling) and isoforms do not matter. Use Salmon plus tximport as the default for DE, and always for transcript-level questions. Check strandedness (Salmon `--libType A` infers it; featureCounts needs `-s 0/1/2` set correctly, and a wrong value silently halves or empties counts).

## 2.4 Try it on real data

**Dataset.** GSE52778 (SRA project SRP033351; [Himes et al. 2014](https://doi.org/10.1371/journal.pone.0099625)): primary human airway smooth muscle cells from four donors, each left untreated or treated for 18 hours with dexamethasone (a glucocorticoid), albuterol, or both. There are 16 paired-end Illumina HiSeq 2000 runs (63-base reads in the ENA FASTQ files), 31.9 GB of FASTQ in total. The exercise uses the eight untreated and dexamethasone runs and the first 2 million read pairs of each, about 1.7 GB to download. The design is paired by donor (`~ cell + dex`). Dexamethasone gives a built-in positive control: CRISPLD2 (the gene in the paper's title), DUSP1, KLF15, FKBP5, PER1, TSC22D3 and ZBTB16 are all listed as significant in the authors' own Cufflinks table (GEO supplementary file `GSE52778_Dex_vs_Untreated_gene_exp.diff.gz`, checked December 2026) and should be strongly up-regulated in your result.

| Run | Donor (`cell`) | `dex` |
|---|---|---|
| SRR1039508, SRR1039509 | N61311 | untrt, trt |
| SRR1039512, SRR1039513 | N052611 | untrt, trt |
| SRR1039516, SRR1039517 | N080611 | untrt, trt |
| SRR1039520, SRR1039521 | N061011 | untrt, trt |

**Machine and versions.** Linux, 8 cores, 32 GB RAM, about 10 GB of disk. fastp 0.23 or later, Salmon 1.10, R 4.3 or later with Bioconductor DESeq2 1.42, tximport 1.30, airway, fgsea and msigdbr. Fast route: skip to Step 4b, which needs only R and takes minutes. Full route: Steps 1 to 4a.

**Step 1. Download the subset** (streams the first 8 million FASTQ lines, i.e. 2 million read pairs, of each mate and retries if the connection drops).

```bash
mkdir -p airway_demo/fastq && cd airway_demo
for run in SRR1039508 SRR1039509 SRR1039512 SRR1039513 SRR1039516 SRR1039517 SRR1039520 SRR1039521; do
  for mate in 1 2; do
    f=fastq/${run}_${mate}.fastq.gz
    until [ "$(zcat $f 2>/dev/null | wc -l)" -eq 8000000 ]; do   # retry until complete
      curl -s --retry 3 "https://ftp.sra.ebi.ac.uk/vol1/fastq/${run:0:6}/00${run: -1}/$run/${run}_${mate}.fastq.gz" \
        | zcat 2>/dev/null | head -n 8000000 | gzip > $f
    done
  done
done
```

**Step 2. Trim and QC** (fastp, about 5 minutes on 8 cores, estimated).

```bash
mkdir -p trimmed
for run in SRR1039508 SRR1039509 SRR1039512 SRR1039513 SRR1039516 SRR1039517 SRR1039520 SRR1039521; do
  fastp -i fastq/${run}_1.fastq.gz -I fastq/${run}_2.fastq.gz \
        -o trimmed/${run}_1.fq.gz -O trimmed/${run}_2.fq.gz \
        -w 8 -j trimmed/${run}.fastp.json -h trimmed/${run}.fastp.html
done
```

**Step 3. Reference and quantification** (GENCODE release 46, GRCh38; any recent release works). The decoy-aware index follows the Salmon documentation: genome sequences are appended to the transcriptome so that reads from unannotated genomic loci are not forced onto a transcript.

```bash
base=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46
wget -q $base/gencode.v46.transcripts.fa.gz $base/GRCh38.primary_assembly.genome.fa.gz
grep '^>' <(zcat GRCh38.primary_assembly.genome.fa.gz) | cut -d ' ' -f 1 | sed 's/>//' > decoys.txt
cat gencode.v46.transcripts.fa.gz GRCh38.primary_assembly.genome.fa.gz > gentrome.fa.gz
salmon index -t gentrome.fa.gz -d decoys.txt -i salmon_idx --gencode -p 8   # not executed here

# transcript -> gene -> symbol table from the FASTA headers (ENST|ENSG|...|symbol|...)
zcat gencode.v46.transcripts.fa.gz | grep '^>' \
  | awk -F'|' '{sub(">","",$1); print $1"\t"$2"\t"$6}' > tx2gene_sym.tsv
cut -f1,2 tx2gene_sym.tsv > tx2gene.tsv

for run in SRR1039508 SRR1039509 SRR1039512 SRR1039513 SRR1039516 SRR1039517 SRR1039520 SRR1039521; do
  salmon quant -i salmon_idx -l A -p 8 --gcBias --seqBias \
    -1 trimmed/${run}_1.fq.gz -2 trimmed/${run}_2.fq.gz -o quants/$run
done
```

**Step 4a. Gene-level counts and DESeq2** (from the Salmon output of Step 3).

```r
library(tximport); library(DESeq2)
runs <- data.frame(
  run  = c("SRR1039508","SRR1039509","SRR1039512","SRR1039513","SRR1039516","SRR1039517","SRR1039520","SRR1039521"),
  cell = rep(c("N61311","N052611","N080611","N061011"), each = 2),
  dex  = rep(c("untrt","trt"), times = 4))
files <- setNames(file.path("quants", runs$run, "quant.sf"), runs$run)
tx2gene <- read.delim("tx2gene.tsv", header = FALSE, col.names = c("tx", "gene"))
txi <- tximport(files, type = "salmon", tx2gene = tx2gene)        # gene counts + length offset
dds <- DESeqDataSetFromTximport(txi, colData = runs, design = ~ cell + dex)
dds$dex <- relevel(factor(dds$dex), ref = "untrt")
dds <- dds[rowSums(counts(dds) >= 10) >= 4, ]                     # keep genes with >= 10 reads in >= 4 samples
dds <- DESeq(dds)
res <- results(dds, contrast = c("dex", "trt", "untrt"), alpha = 0.05)
summary(res)
```

**Step 4b. Fast route: the same model on the full-depth counts shipped with the `airway` package.** (executed here with R 4.3.3, DESeq2 1.42.0, airway 1.22.0)

```r
library(DESeq2); library(airway)
data(airway)                                   # RangedSummarizedExperiment, 8 samples
dds <- DESeqDataSet(airway, design = ~ cell + dex)
dds$dex <- relevel(dds$dex, ref = "untrt")
dds <- dds[rowSums(counts(dds) >= 10) >= 4, ]
dds <- DESeq(dds)
res <- results(dds, contrast = c("dex", "trt", "untrt"), alpha = 0.05)
summary(res)
vsd <- vst(dds, blind = TRUE)
plotPCA(vsd, intgroup = c("dex", "cell"))      # PC1 should separate dex from untreated
```

**Sanity checks.** With the `airway` counts (Step 4b) the filter keeps 16,139 genes, and `summary(res)` reports 2,190 genes up (14%) and 1,891 down (12%) at an adjusted *P* below 0.05, 4,081 genes in total, with no outliers and 313 genes (1.9%) removed by independent filtering. PC1 of the variance-stabilised data explains about 40% of the variance and separates treated from untreated samples; PC2 (23%) tracks donor, mainly N080611. Positive controls: DUSP1 has a log₂ fold change of 2.9, KLF15 4.5, PER1 3.2, FKBP5 4.0, CRISPLD2 2.6 and ZBTB16 7.3, all with adjusted *P* below 10⁻²⁵. In the 2-million-pair subset (Step 4a) expect the same genes at the top with fewer significant genes overall, because each sample keeps only 5 to 9% of its reads; if the top hits are not glucocorticoid genes, check the sample table first (a swapped `dex` label is the usual cause). Salmon should report the library type `IU` (unstranded, paired-end, inward) in `quants/<run>/lib_format_counts.json`; another type, or a low mapping rate, points to the wrong reads or the wrong index.

> **Tested here (December 2026).** Executed: Step 4b end to end (about 2 minutes on a shared 2-core container); the airway-based code of Sections 3.1 to 3.5; and, on the first 0.5 million read pairs of SRR1039508, fastp 1.4.0 (980,414 of 1,000,000 reads kept, 98.0%), `salmon index --gencode` on a one-sixth subset of the GENCODE v46 transcripts (42,532 sequences, 6 minutes), `salmon quant -l A --gcBias --seqBias` with Salmon 1.10.0 (3 minutes; 305,844 of 490,207 fragments, 62%, mapped to that partial index; library type `IU`) and `tximport` on the result (25,037 genes). Not executed here: the full decoy-aware index, and Step 4a on all eight subsets. The download loop was exercised on one run and needed several retries on the test network, which is why Step 1 checks the line count.
