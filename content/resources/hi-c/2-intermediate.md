---
title: "2. Intermediate: the workflow"
linkTitle: "Intermediate"
weight: 2
math: true
---

{{< figure src="images/guide/g8_workflow.png" caption="**Fig. 8.3 | Hi-C processing from read pairs to features.** The two ends of each read pair are aligned separately because the halves of a chimeric fragment come from different loci; pairtools then parses, deduplicates and filters pairs before binning (.cool/.mcool) and balancing (ICE or KR). Observed/expected matrices are used to call compartments (eigenvector, 100 kb), TADs (insulation, Arrowhead) and loops (HiCCUPS, Mustache); the same contacts support SV detection, phasing and scaffolding. Quality control: valid pairs, cis/trans ratio, fraction of cis contacts > 20 kb and duplication rate; usable resolution follows sequencing depth. Schematic." >}}

| Step | Tools | Notes |
|---|---|---|
| Align | bwa mem (`-SP5M`), chromap | Align read ends separately; keep chimeric alignments |
| Parse and filter | pairtools ([Open2C et al. 2024](https://doi.org/10.1371/journal.pcbi.1012164)); HiC-Pro; Juicer | Remove duplicates, dangling ends, self-circles, low MAPQ |
| Bin and balance | cooler, Juicer KR | |
| Expected, compartments, insulation, dots | cooltools ([Open2C et al. 2024](https://doi.org/10.1371/journal.pcbi.1012067)) | One library for most downstream steps |
| TADs | Insulation score, Arrowhead, SpectralTAD, OnTAD | |
| Loops | HiCCUPS, Mustache ([Roayaei Ardakany et al. 2020](https://doi.org/10.1186/s13059-020-02167-0)), Chromosight, Peakachu | |
| Pipelines | nf-core/hic, 4DN distiller | |

> **Worked example: QC from a library summary.** 200 M read pairs; 160 M with both ends uniquely mapped; 140 M valid pairs after removing dangling ends and self-circles; 12% duplicates leave 123 M unique contacts. Of these, 18% are trans (between chromosomes) and 45% are cis contacts farther apart than 20 kb. High trans fractions mean random ligation (poor nuclei integrity); few long-range cis contacts mean undigested or unligated fragments. Compare each number with libraries of the same protocol, and look at the duplication rate as you sequence deeper: it tells you when the library is exhausted.

**Pitfalls.** Comparing samples of different depth (downsample to equal valid pairs first); differential Hi-C at single pixels without replicates (use tools that model replicates, such as diffHic or multiHiCcompare); calling loops on a map that is too shallow for the bin size; reading a translocation as a "long-range interaction" (it appears as a block of trans contacts with a sharp edge).

## 2.1 Try it on real data

The HFF Micro-C test set is a real, public contact map reduced to two chromosomes, so the whole downstream workflow runs in minutes. Versions that worked together: Python 3.13, cooltools 0.7.1, cooler 0.10.4, bioframe 0.8.0, pandas 2.3, pysam. Two pitfalls found while testing: cooltools 0.7.1 with cooler 0.12.1 fails with `AttributeError: 'Cooler' object has no attribute '_load_attrs'`, and `cooltools.dots` fails with `Encountered all NA values` under pandas 3, so pin `cooler<0.11` and `pandas<3`. Machine used: 4 cores and a shared 8 GB container; the steps below took about 1 to 2 min each.

```bash
pip install "cooltools==0.7.1" "cooler>=0.10,<0.11" "pandas<3" bioframe pysam
curl -L -o test.mcool https://osf.io/download/3h9js/        # 152 MB
md5sum test.mcool                                           # e4a0fc25c8dc3d38e9065fd74c565dd1
cooler ls test.mcool                                        # resolutions 1000, 10000, 100000, 1000000
for c in chr2 chr17; do curl -sL https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/$c.fa.gz; done | gunzip > hg38_chr2_chr17.fa
```

**Compartments (100 kb) and insulation (10 kb).** Both steps ran on this dataset.

```python
import cooler, cooltools, bioframe, pandas as pd, numpy as np
mc = "test.mcool"
clr = cooler.Cooler(f"{mc}::resolutions/100000")
view = pd.DataFrame({"chrom": clr.chromnames, "start": 0, "end": clr.chromsizes.values, "name": clr.chromnames})
gc = bioframe.frac_gc(clr.bins()[:][["chrom", "start", "end"]], bioframe.load_fasta("hg38_chr2_chr17.fa"))
eigvals, eigvecs = cooltools.eigs_cis(clr, gc, view_df=view, n_eigs=3)   # E1 is oriented to correlate with GC
for ch in clr.chromnames:
    s = eigvecs[eigvecs.chrom == ch]; g = gc[gc.chrom == ch]["GC"].values
    ok = s["E1"].notna().values & ~np.isnan(g)
    print(ch, "corr(E1, GC) =", round(np.corrcoef(g[ok], s["E1"].values[ok])[0, 1], 3))

c10 = cooler.Cooler(f"{mc}::resolutions/10000")
view10 = pd.DataFrame({"chrom": c10.chromnames, "start": 0, "end": c10.chromsizes.values, "name": c10.chromnames})
ins = cooltools.insulation(c10, [50_000, 100_000], view_df=view10, ignore_diags=2)
print(ins[ins.is_boundary_50000].groupby("chrom").size())              # boundaries per chromosome
```

Observed here: the first eigenvalue is 1228 for chr2 and 363 for chr17, E1 correlates with GC content at 0.49 on chr2 and 0.49 on chr17 (positive, so positive E1 is the gene-rich A compartment), and 60% of valid chr2 bins and 66% of chr17 bins have E1 above 0. At 10 kb with a 50 kb window the insulation track marks 1,003 local minima on chr2 and 436 on chr17; 768 and 363 of them have boundary strength of at least 0.5. Sanity checks: E1 should alternate in domains of a few Mb, not change sign every bin, and plotting `log2_insulation_score_50000` under the matrix should show minima at the corners of the squares.

**Expected, loops and APA** (the steps of section 3.7, run on chr17 only to save memory):

```python
# not executed here: the expected step finished in about 1 min on chr17, the dots step was killed by a
# memory limit on the shared 8 GB container and was not completed
view17 = view10[view10.chrom == "chr17"]
exp = cooltools.expected_cis(c10, view_df=view17, nproc=1)
dots = cooltools.dots(c10, expected=exp, view_df=view17, nproc=1)   # donut-style kernels by default
print(len(dots))
dots[["chrom1", "start1", "end1", "chrom2", "start2", "end2"]].to_csv("chr17_dots.bedpe", sep="\t", index=False)
```

The number of dots called on chr17 was not verified here; the table has one row per clustered pixel, with the coordinates of both anchors in `chrom1,start1,end1,chrom2,start2,end2`.

**From reads** (GSM1551559, first 10 M pairs; estimate: 8 cores, 32 GB, 1 to 2 h including the bwa index of hg38). The FASTQ host was not reachable from the authoring environment, so this chain is `# not executed here`.

```bash
# not executed here
curl -sL https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR165/001/SRR1658581/SRR1658581_1.fastq.gz | zcat | head -n 40000000 > r1.fq
curl -sL https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR165/001/SRR1658581/SRR1658581_2.fastq.gz | zcat | head -n 40000000 > r2.fq
bwa index hg38.fa && samtools faidx hg38.fa && cut -f1,2 hg38.fa.fai > hg38.chrom.sizes
bwa mem -SP5M -t 8 hg38.fa r1.fq r2.fq \
 | pairtools parse --chroms-path hg38.chrom.sizes --min-mapq 40 --walks-policy 5unique --drop-sam \
     --output-stats parse.stats | pairtools sort --nproc 8 \
 | pairtools dedup --max-mismatch 1 --output-stats dedup.stats \
 | pairtools split --output-pairs gm12878.pairs.gz
cooler cload pairs -c1 2 -p1 3 -c2 4 -p2 5 hg38.chrom.sizes:10000 gm12878.pairs.gz gm12878.10k.cool
cooler zoomify --balance -p 8 -r 10000,25000,100000,1000000 -o gm12878.mcool gm12878.10k.cool
```

Sanity checks: `pairtools stats`-style output (`dedup.stats`) should show a cis fraction well above the trans fraction and a low duplicate fraction at this subsample size (section 2 gives the QC rules); the 10 M pairs support compartments at 100 kb and are too shallow for loops at 10 kb. Then repeat the Python block on `gm12878.mcool` with the genome-wide fasta.
