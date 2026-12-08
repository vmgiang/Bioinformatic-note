---
title: "8. Hi-C and the 3D genome"
linkTitle: "8. Hi-C & 3D genome"
weight: 8
math: true
---

How chromosomes fold: compartments, domains and loops, from bulk and single-cell contact maps, and how contact data connect non-coding GWAS variants to their target genes.

## 1. Beginner

### 1.1 What is measured

{{< figure src="images/guide/g8_hic.jpg" caption="**Fig. 8.1 | Hi-C and the levels of genome folding.** **a**, Hi-C workflow. Formaldehyde crosslinking fixes contacts in the nucleus; restriction digestion cuts the chromatin; ends are filled in with biotin and joined by proximity ligation, so that loci close in 3D space form chimeric fragments; after shearing, streptavidin pull-down keeps the junctions for paired-end sequencing. **b**, Levels of organisation seen in the data: chromosome territories, A/B compartments, topologically associating domains (TADs) and chromatin loops anchored by CTCF and cohesin." >}}

Hi-C ([Lieberman-Aiden et al. 2009](https://doi.org/10.1126/science.1181369)) turns 3D proximity into sequence. Each valid read pair says "these two loci were near each other in some cell"; a library is a population average over millions of cells. Variants:

| Assay | Change from Hi-C | What it adds |
|---|---|---|
| in situ Hi-C ([Rao et al. 2014](https://doi.org/10.1016/j.cell.2014.11.021)) | Ligation inside intact nuclei; 4-cutter enzyme | Fewer random ligations; kilobase maps and loops |
| Micro-C ([Krietenstein et al. 2020](https://doi.org/10.1016/j.molcel.2020.03.003)) | MNase digestion | Nucleosome resolution; sharper loops and stripes |
| Multi-enzyme Hi-C | Several restriction enzymes | More even coverage ([Akgol Oksuz et al. 2021](https://doi.org/10.1038/s41592-021-01248-7) compared protocols systematically) |
| Pore-C ([Deshpande et al. 2022](https://doi.org/10.1038/s41587-022-01289-z)) | Long reads through whole ligation concatemers | Several loci that meet at once (multi-way contacts) |
| Capture Hi-C, HiChIP | Enrich for promoters or a bound protein | Depth where it matters, at lower cost |

### 1.2 Three levels of structure

| Structure | Scale | Signature in the map | Mechanism |
|---|---|---|---|
| A/B compartments | Megabases | Checkerboard: active (A) regions contact other A regions, inactive (B) contact B | Phase separation of active and inactive chromatin |
| TADs | 100 kb – 1 Mb | Squares along the diagonal: more contacts inside than across | Loop extrusion by cohesin, stopped at CTCF |
| Loops | Points | Dots off the diagonal, usually between convergent CTCF motifs | Same, at the stopping points |

Loop extrusion ([Sanborn et al. 2015](https://doi.org/10.1073/pnas.1518552112); [Fudenberg et al. 2016](https://doi.org/10.1016/j.celrep.2016.04.085)) explains why loop anchors have CTCF motifs pointing at each other: cohesin reels in chromatin until it meets CTCF bound in the blocking orientation. The experiments agree: removing cohesin erases loops and TADs within hours while compartments remain, and even strengthen ([Rao et al. 2017](https://doi.org/10.1016/j.cell.2017.09.026)); degrading CTCF erases most TAD boundaries ([Nora et al. 2017](https://doi.org/10.1016/j.cell.2017.05.004)). So TADs and compartments are made by different processes.

### 1.3 Files

`.pairs` (one line per contact) → binned matrices in `.cool`/`.mcool` (cooler, [Abdennur and Mirny 2020](https://doi.org/10.1093/bioinformatics/btz540)) or `.hic` (Juicer, [Durand et al. 2016](https://doi.org/10.1016/j.cels.2016.07.002)). An `.mcool` stores the same data at several bin sizes. Resolution is the bin size you can trust, and it follows depth.

> **Worked example: how deep for 5 kb bins?** The human genome at 5 kb has $3.1 \times 10^9 / 5000 = 620{,}000$ bins. Rao et al. called a resolution usable when about 80% of bins have at least 1,000 contacts. Each contact touches two bins, so the minimum is about $620{,}000 \times 1000 / 2 = 3.1 \times 10^8$ valid contacts, and uneven coverage pushes the real number higher. Loop calling at kilobase resolution needs billions of contacts; compartments at 100 kb need tens of millions.

### 1.4 Worked example: matrix balancing (ICE)

Some bins are sequenced more than others (GC content, mappability, enzyme sites). Iterative correction ([Imakaev et al. 2012](https://doi.org/10.1038/nmeth.2148)) assumes every bin should be equally "visible". Take

$$
O = \begin{pmatrix} 0 & 4 & 2 \\ 4 & 0 & 6 \\ 2 & 6 & 0 \end{pmatrix},
\qquad \text{row sums} = (6, 10, 8),\ \text{mean} = 8 .
$$

Step 1. Biases $b = (6/8,\ 10/8,\ 8/8) = (0.75,\ 1.25,\ 1.00)$.

Step 2. Divide each entry by the product of its two biases: $O_{12} = 4/(0.75 \times 1.25) = 4.27$, $O_{13} = 2/0.75 = 2.67$, $O_{23} = 6/1.25 = 4.80$.

Step 3. Recompute row sums (6.94, 9.07, 7.47) and repeat until they are equal. Juicer's KR balancing reaches the same fixed point by a faster solver.

### 1.5 Worked example: distance decay P(s)

{{< figure src="images/guide/g8_contact.png" caption="**Fig. 8.2 | Contact frequency falls with genomic distance.** **a**, Contact map (log₁₀ counts) with TADs as squares on the diagonal, loops as dots at TAD corners and a weak compartment pattern. **b**, Mean contact frequency as a function of genomic distance, *P*(*s*), on log–log axes; dashed line, slope −1. Data are simulated (240 bins of 10 kb; Poisson counts)." >}}

Contacts fall steeply with distance. If loci 50 kb apart have 200 contacts on average and loci 500 kb apart have 20,

$$
\text{slope} = \frac{\log_{10}(20/200)}{\log_{10}(500/50)} = \frac{-1}{1} = -1 .
$$

A slope near −1 was the first evidence for a "fractal globule" model ([Lieberman-Aiden et al. 2009](https://doi.org/10.1126/science.1181369)); an unknotted equilibrium polymer predicts −1.5. In practice P(s) is a QC and a phenotype: mitotic chromosomes, cohesin loss and differentiation all change its shape.

Because distance dominates every map, analyses use **observed/expected**: each balanced entry divided by the mean at its distance. In Fig. 8.2a the TADs and loops only become obvious features against this expectation.

### 1.6 Worked example: compartments from the eigenvector

Take four 1-Mb bins whose observed/expected values (diagonal set to 1) alternate:

$$
\begin{pmatrix} 1 & 0.6 & 1.4 & 0.6 \\ 0.6 & 1 & 0.6 & 1.4 \\ 1.4 & 0.6 & 1 & 0.6 \\ 0.6 & 1.4 & 0.6 & 1 \end{pmatrix}.
$$

Rows 1 and 3 rise and fall together (Pearson $r = 0.64$); rows 1 and 2 move oppositely ($r = -0.82$). The first eigenvector of this correlation matrix is $(+\tfrac12, -\tfrac12, +\tfrac12, -\tfrac12)$: bins 1 and 3 form one compartment and bins 2 and 4 the other. The sign is arbitrary, so it is flipped to make the gene-rich, GC-rich group positive, called A. Compartments are computed per chromosome arm at 50–250 kb resolution.

### 1.7 Worked example: insulation score for TAD boundaries

Slide a square of, say, 10 bins along the diagonal and sum the contacts it covers; at a boundary the square spans two domains and catches few contacts ([Crane et al. 2015](https://doi.org/10.1038/nature14450)). For four positions with sums 120, 118, 40 and 115 (mean 98.25), the normalised score $\log_2(\text{sum}/\text{mean})$ is

$$
(0.29,\ 0.26,\ -1.30,\ 0.23).
$$

The local minimum at the third position is a boundary; its depth (here about 1.5 units below its neighbours) is the boundary strength. Insulation depends on the window: small windows find small domains, large windows find large ones, which is one reason TAD callers disagree.

### 1.8 Worked example: is a loop real? (APA)

Aggregate peak analysis stacks the 21 × 21-pixel neighbourhoods of all called loops and compares the centre pixel with the lower-left corner (pixels nearer the diagonal, outside the loop). If the summed centre is 50 and the lower-left mean is 20, then APA = 50/20 = 2.5. Values well above 1 mean the set of loops is enriched as a whole; individual loops can still be false.

### 1.9 Public datasets to practise on

Sizes are the download sizes reported by the host at the time of checking (December 2026). The first five rows are ready-made binned matrices; GM12878 is the only one that starts from reads.

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| HFF Micro-C (test set) | cooltools test data `HFF_MicroC`, [OSF 3h9js](https://osf.io/3h9js/) | Micro-C from human foreskin fibroblasts, chr2 and chr17 only, hg38, `.mcool` with 1 kb to 1 Mb bins; subset of [Krietenstein et al. 2020](https://doi.org/10.1016/j.molcel.2020.03.003) | 152 MB | Everything in section 2.1: balancing, P(s), compartments, insulation, dots |
| hESC Micro-C (test set) | cooltools test data `hESC_MicroC`, [OSF 3kdyj](https://osf.io/3kdyj/) | Micro-C from human embryonic stem cells, two chromosomes, hg38 | 191 MB | Cell-type comparison against HFF (differential compartments and boundaries) |
| mESC cohesin degradation | cooltools test data `mESC_dRAD21_UT` ([OSF u75pd](https://osf.io/u75pd/)) and `mESC_dRAD21_IAA` ([OSF 5xaut](https://osf.io/5xaut/)) | Micro-C in mouse ES cells, three chromosomes, mm10, untreated and after auxin-induced RAD21 loss; [Hsieh et al. 2022](https://doi.org/10.1038/s41588-022-01223-8) | 102 MB and 296 MB | Seeing TADs and loops weaken when cohesin is removed; paired-condition analysis |
| HFF CTCF ChIP-seq | cooltools test data `HFF_CTCF_fc` ([OSF w92u3](https://osf.io/w92u3/)); ENCODE ENCSR000DWQ | CTCF fold-change bigWig for HFF, hg38 | 621 MB | Overlaying CTCF on boundaries and loop anchors, section 3.7 |
| H1-hESC Micro-C | 4DN [4DNFI9GMP2J8](https://data.4dnucleome.org/files-processed/4DNFI9GMP2J8/) | Whole-genome merged-replicate `.mcool` from the 4DN Micro-C dataset on H1 and HFF cells | 13.1 GB | Kilobase-resolution loops genome-wide when disk and time allow |
| GM12878 in situ Hi-C | [GSE63525](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63525), run SRR1658581 (GSM1551559, "HIC010") | In situ Hi-C of the GM12878 B-lymphoblastoid line from [Rao et al. 2014](https://doi.org/10.1016/j.cell.2014.11.021): 55.8 M read pairs | 8.7 GB FASTQ (4.2 + 4.5 GB) | Running the read-level pipeline (alignment, pairtools, cooler) on a subsample |

## 2. Intermediate: the workflow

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

### 2.1 Try it on real data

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

## 3. Advanced

### 3.1 Benchmarks

- **TAD callers** disagree: [Forcato et al. 2017](https://doi.org/10.1038/nmeth.4325) found poor concordance among callers. A 2024 comparison of hierarchical callers ([Nat Commun 2024](https://doi.org/10.1038/s41467-024-48593-7)) found SpectralTAD, OnTAD and Arrowhead among the most reproducible. Report the caller and parameters, and treat TAD boundaries as probabilistic.
- **Loop callers**: in a comparison of 11 callers ([Chowdhury et al. 2024](https://doi.org/10.1186/s12859-024-05713-w)), Mustache gave stable loop counts across depths and HiCCUPS, Mustache and Peakachu were among the fastest.

### 3.2 Hi-C beyond folding

Contact frequency is highest between neighbours on the same molecule, so the same data:

- **Scaffold assemblies** (every T2T and HPRC assembly uses Hi-C or a relative), and separate the two parental haplotypes in trio-free assemblies.
- **Detect SVs**: translocations and large inversions produce block-shaped signals off the diagonal (hic_breakfinder, [Dixon et al. 2018](https://doi.org/10.1038/s41588-018-0195-8)); see [structural variants](../genetic-variation/#37-structural-variants).
- **Phase** heterozygous SNPs over megabases.

### 3.3 Disease through broken domains

Deleting or inverting a TAD boundary lets an enhancer reach a gene it normally cannot: at the *EPHA4* locus this causes limb malformations ([Lupiáñez et al. 2015](https://doi.org/10.1016/j.cell.2015.04.004)). In *IDH*-mutant gliomas, hypermethylation of a CTCF site weakens a boundary and activates *PDGFRA* ([Flavahan et al. 2016](https://doi.org/10.1038/nature16490)), a direct link between [DNA methylation](../dna-methylation/) and folding. Interpreting a non-coding SV therefore means asking which boundaries it moves.

### 3.4 Single-cell Hi-C

A single cell gives only thousands to a few hundred thousand contacts, so maps are imputed or embedded.

| Tool | Approach | Status |
|---|---|---|
| scHiCluster ([Zhou et al. 2019](https://doi.org/10.1073/pnas.1901423116)) | Convolution and random-walk imputation, then clustering | — |
| Higashi ([Zhang et al. 2022](https://doi.org/10.1038/s41587-021-01034-y)) | Hypergraph neural network | Active |
| Fast-Higashi ([2022](https://doi.org/10.1016/j.cels.2022.09.004)) | Tensor decomposition | No release since 2022 |

The most complete benchmark ([Plummer et al. 2025](https://doi.org/10.1038/s41467-025-64186-4)) ran 13 pipelines on 10 datasets: Higashi and Va3DE performed best overall, a generic SnapATAC2-style embedding came close at a fraction of the compute cost, no tool won on every dataset, and preprocessing choices mattered as much as the method.

Joint assays measure folding and expression in the same cell: HiRES ([Liu et al. 2023](https://doi.org/10.1126/science.adg3797)) and GAGE-seq ([Zhou et al. 2024](https://doi.org/10.1038/s41588-024-01745-3)).

### 3.5 Predicting folding from sequence

Akita ([Fudenberg et al. 2020](https://doi.org/10.1038/s41592-020-0958-x)) predicts a contact map from 1 Mb of sequence and can score the effect of a variant or deletion on folding, *in silico*. Such models are useful for ranking candidate SVs, not for proving an effect.

### 3.6 High-resolution and targeted assays

Genome-wide Hi-C at kilobase resolution needs billions of contacts (section 1.3), which most labs cannot afford for more than a few samples. Three strategies get depth where it matters:

- **Micro-C** replaces the restriction enzyme with MNase, so the fragment size is set by nucleosomes instead of by restriction sites; the human protocol ([Krietenstein et al. 2020](https://doi.org/10.1016/j.molcel.2020.03.003)) and the mouse protocol ([Hsieh et al. 2020](https://doi.org/10.1016/j.molcel.2020.03.002)) resolve sharper loops, stripes and fine enhancer-promoter contacts.
- **Region Capture Micro-C (RCMC)** ([Goel et al. 2023](https://doi.org/10.1038/s41588-023-01391-1)) combines MNase-based 3C with tiled capture of selected regions. In mouse embryonic stem cells it reached the genome-wide equivalent of about 317 billion unique contacts with modest sequencing, and revealed *microcompartments*: highly nested, focal contacts that often connect enhancers and promoters and are largely independent of loop extrusion. The cost is that the map covers only the captured megabase-scale regions, and the interpretation depends on which regions were chosen.
- **Capture Hi-C and HiChIP** enrich for promoters or a protein-bound fraction (section 1.1); the expected-contact model must then include capture or antibody bias, which is why dedicated tools such as HiC-DC+ ([Şahin et al. 2021](https://doi.org/10.1038/s41467-021-23749-x)) are used.

**Decision rule.** Use ordinary Hi-C at 10–25 kb for compartments, TADs and large-scale SVs; Micro-C when loops, stripes and promoter-level contacts are the question and you can afford billions of contacts; capture methods when a handful of loci (a GWAS locus, a developmental gene) are the target. Always report depth as unique valid pairs, not raw reads.

### 3.7 Loop calling: evaluation and a worked example

Loops are called by testing each pixel against a local expected value. The null is Poisson or negative binomial, with the expectation estimated from the pixel's neighbourhood and distance:

$$
P(X \ge k) = \sum_{j \ge k} \frac{e^{-\mu}\mu^{j}}{j!},
$$

where $\mu$ is the expected count in the "donut" (HiCCUPS) or the local background (Mustache, FitHiC2 ([Kaul et al. 2020](https://doi.org/10.1038/s41596-019-0273-0)) and HiC-DC+ use distance-aware models). Because millions of pixels are tested, multiple-testing control is essential.

> **Worked example: one pixel.** A pixel has 60 contacts; its donut background expects 25.
>
> Step 1. $P(X \ge 60 \mid \mu = 25) = 2.1 \times 10^{-9}$.
>
> Step 2. With about $2 \times 10^{6}$ candidate pixels at 1% error, the Bonferroni threshold is $0.01/(2 \times 10^{6}) = 5 \times 10^{-9}$. The pixel passes narrowly; with $\mu = 30$ it would not. Real callers use FDR and additional filters such as enrichment over several local neighbourhoods and a minimum distance.
>
> Step 3. The same call at half the depth would have 30 contacts against 12.5, so the p-value rises and the loop is lost: loop counts depend on depth, so compare callers and samples at matched valid-pair numbers.

**Evaluation by CTCF motif orientation.** Without ground truth, a loop set can be checked against structure: in the best human maps, more than 90% of loops with a single CTCF motif at each anchor have the motifs in a convergent orientation ([Rao et al. 2014](https://doi.org/10.1016/j.cell.2014.11.021)). If orientation is random, 25% of pairs are convergent, 50% tandem and 25% divergent.

> **Worked example: orientation enrichment.** Of 1,000 called loops with a unique motif at each anchor, 800 are convergent, 150 tandem and 50 divergent.
>
> Step 1. Convergent fraction $= 800/1000 = 0.80$.
>
> Step 2. Enrichment over random: $0.80/0.25 = 3.2$. A binomial test against 0.25 gives $p \lt 10^{-100}$.
>
> Step 3. Interpret: 0.80 is far from random but below the >90% of high-quality maps, so the set probably contains false positives or CTCF-independent loops. Lower values (near 0.25) would indicate the caller is mostly noise. This is a quality check, not a measure of truth: enhancer-promoter loops without CTCF are real, and a caller that only keeps CTCF loops will score perfectly while missing them. Combine it with APA (section 1.8), reproducibility between replicates, and overlap with ChIA-PET or HiChIP anchors.

```python
from scipy.stats import poisson, binomtest
print(poisson.sf(59, 25))            # 2.1e-09: P(X >= 60) with donut expectation 25 (sf(k) = P(X > k))
print(poisson.sf(59, 30))            # 9.3e-07: fails the Bonferroni threshold 0.01/2e6 = 5e-9
print(binomtest(800, 1000, 0.25, alternative="greater").pvalue)   # ~1.7e-291 for 800 convergent of 1000
```

```python
# not executed here: APA on the dots called in section 2.1 (cooltools.pileup stacks one window per loop)
import numpy as np, pandas as pd, cooltools
dots = pd.read_csv("chr17_dots.bedpe", sep="\t")
stack = cooltools.pileup(c10, dots, view_df=view17, expected_df=exp, flank=100_000)   # (n_loops, 21, 21)
apa = np.nanmean(stack, axis=0)                  # mean observed/expected around a loop
centre, corner = apa[10, 10], np.nanmean(apa[-6:, :6])   # lower-left corner lies nearer the diagonal
print("APA =", centre / corner)
```

### 3.8 Differential Hi-C with replicates

Comparing two conditions at a bin pair is a count-model problem: counts have biological variance beyond Poisson, depth differs between libraries, and the expected contact falls with distance. Packages such as diffHic ([Lun and Smyth 2015](https://doi.org/10.1186/s12859-015-0683-0), edgeR-based negative binomial models with distance-dependent filtering), HiCcompare ([Stansfield et al. 2018](https://doi.org/10.1186/s12859-018-2288-x), joint loess normalisation of two maps), multiHiCcompare ([Stansfield et al. 2019](https://doi.org/10.1093/bioinformatics/btz048), for several replicates) and HiC-DC+ handle these. Single-replicate comparisons give hypothesis tests that cannot distinguish biology from sampling noise.

> **Worked example: one bin pair, three replicates per condition.** Condition A has counts 30, 40, 35 from libraries of 100, 125, 110 million valid pairs; condition B has 80, 95, 70 from 105, 100, 95 million.
>
> Step 1. Normalise to counts per 100 million valid pairs. A: 30.0, 32.0, 31.8 (mean 31.3). B: 76.2, 95.0, 73.7 (mean 81.6).
>
> Step 2. $\log_2$ fold change $= \log_2(81.6/31.3) = 1.38$.
>
> Step 3. Use a negative binomial with dispersion $\phi = 0.1$ (variance $\mu + \phi\mu^2$). The log fold change in natural units is $0.959$, with approximate SE $\sqrt{(1/31.3 + 0.1)/3 + (1/81.6 + 0.1)/3} = 0.285$, so $z = 3.36$ and $p = 7.7 \times 10^{-4}$.
>
> Step 4. A Poisson model that ignores replicate variability gives $z = 7.9$: overconfident by more than a factor of two. This is why differential tests need replicates and a dispersion estimate. Then apply FDR across all tested bin pairs and require a minimum count so that sparse pairs are not tested.

```python
import numpy as np, statsmodels.api as sm
counts = np.array([30, 40, 35, 80, 95, 70])                    # one bin pair, three replicates per condition
depth = np.array([100, 125, 110, 105, 100, 95]) * 1e6          # valid pairs per library
X = sm.add_constant(np.repeat([0, 1], 3))                      # condition B versus A
nb = sm.GLM(counts, X, family=sm.families.NegativeBinomial(alpha=0.1), offset=np.log(depth / 1e8)).fit()
po = sm.GLM(counts, X, family=sm.families.Poisson(), offset=np.log(depth / 1e8)).fit()
print(nb.params[1] / np.log(2), nb.bse[1], nb.pvalues[1])      # log2FC 1.38, SE 0.283, p 7.2e-4 (the text's hand calculation rounds to 7.7e-4)
print(po.params[1] / po.bse[1], po.pvalues[1])                 # z about 8.2, p about 2e-16: overconfident compared with the negative binomial fit
```

### 3.9 Sequence-to-contact models: Akita, Orca, C.Origami and AlphaGenome

Section 3.5 introduced Akita. The family now has several members:

| Model | Input | Output | Notes |
|---|---|---|---|
| Akita ([Fudenberg et al. 2020](https://doi.org/10.1038/s41592-020-0958-x)) | 1 Mb of sequence | Contact map (several cell types) at kilobase bins | First sequence-only model; variant effects from in silico mutation |
| Orca ([Zhou 2022](https://doi.org/10.1038/s41588-022-01065-4)) | Sequence, multi-scale | Maps from kilobase to chromosome scale | Covers whole-chromosome structure and SVs of many megabases |
| C.Origami ([Tan et al. 2023](https://doi.org/10.1038/s41587-022-01612-8)) | Sequence plus CTCF ChIP-seq and chromatin accessibility | Cell-type-specific contact map | Uses experimental tracks as input, so it transfers to a new cell type with those two assays; in silico genetic screens |
| AlphaGenome ([Avsec et al. 2026](https://doi.org/10.1038/s41586-025-10014-0)) | 1 Mb of sequence | Many modalities at up to single-base resolution, **including chromatin contact maps** | One model for expression, accessibility, histone marks, TF binding, splicing and contacts; variant effects across all modalities at once |

AlphaGenome is therefore a unified model in which contact maps are one output among many, whereas Akita and Orca are dedicated to folding. For a non-coding SV the practical difference is that one AlphaGenome run scores the effect on contacts, accessibility and expression of nearby genes, while Akita or Orca scores folding only. The paper's head-to-head contact-map comparison with Akita and Orca is not summarised here; read the Nature paper's contact-map section before quoting a ranking.

**Pitfalls.** Sequence-only models predict the population-average structure for the training cell types, not a patient's; they were trained on reference-genome sequence, so variant effects are extrapolation; and the effect of a small SNV on a contact map is usually tiny. Validate any prediction with a Micro-C or capture experiment on the carrier.

### 3.10 Variant-to-gene methods using 3D contacts at scale

Linking a non-coding variant to a gene is the main use of 3D data in genetics (section 5). Evidence types:

| Evidence | Examples | Strength | Limit |
|---|---|---|---|
| Promoter-capture Hi-C | [Javierre et al. 2016](https://doi.org/10.1016/j.cell.2016.09.037); [Jung et al. 2019](https://doi.org/10.1038/s41588-019-0494-8) | Direct contacts at promoters, many primary cell types | Contact is not regulation; resolution of restriction fragments |
| ABC | [Fulco et al. 2019](https://doi.org/10.1038/s41588-019-0538-0); [Nasser et al. 2021](https://doi.org/10.1038/s41586-021-03446-x) | Enhancer-gene scores from activity and contact | Needs matching biosample; weak for very distant or CTCF-independent links |
| Pooled single-cell CRISPR | [Morris et al. 2023](https://doi.org/10.1126/science.adh7699) | Perturbs variants or elements and measures expression | Cell-line context and power per element |
| Combined linking strategies | [Gazal et al. 2022](https://doi.org/10.1038/s41588-022-01087-y) | Shows complementarity of strategies for heritability enrichment | Depends on trait and tissue |
| ENCODE-rE2G encyclopedia | [Gschwind et al. 2026](https://doi.org/10.1038/s41586-026-10781-4) | Over 92 million enhancer-gene interactions across 1,458 biosamples (369 cell types and tissues) | Predictive, benchmarked, not individually validated |

The ENCODE-rE2G study built a benchmark of 10,356 CRISPR-tested element-gene pairs, more than 30,000 fine-mapped eQTL and 569 fine-mapped GWAS variants with a probable causal gene, then trained a supervised model that integrates chromatin state, contacts and perturbation data. A single-cell variant, scE2G ([Sheth et al. 2026](https://doi.org/10.1038/s41588-026-02695-8)), extends this to single-cell ATAC or multiome data. Practical guidance: use at least two independent linking strategies, match the biosample to the GWAS trait, and report precision and recall.

> **Worked example: precision and recall of a linking method.** A method predicts 200 enhancer-gene links at a locus panel; CRISPR validates 120 of them; 300 enhancer-gene links are truly regulatory.
>
> Precision $= 120/200 = 0.60$. Recall $= 120/300 = 0.40$. $F_1 = 2 \times 0.60 \times 0.40/(0.60 + 0.40) = 0.48$. Raising the score threshold usually increases precision and lowers recall, so choose the threshold for the downstream task: high precision for choosing a drug target, high recall for variant triage. The numbers are an illustration, not those of any published model.

### 3.11 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Matrix balancing (ICE, KR) | Every bin should have equal total visibility (a rank-one bias per bin) | Removing bin-specific biases | cooler, Juicer | Poor in sparse bins and near CNVs; assumes uniform copy number |
| Distance-decay expectation | Mean contact depends on genomic distance (and chromosome arm) | Observed/expected maps; P(s) | cooltools | Averaging hides local structure; differs by cell type |
| PCA / eigenvector | The strongest axis of the correlation matrix separates A and B | Compartments | cooltools, FAN-C | Sign arbitrary; fails for small chromosomes or rearranged regions; use GC or gene density to orient |
| HMM / insulation | Boundaries are local minima; domains are hidden states | TAD boundaries | cooltools insulation, Arrowhead, directionality-index HMM ([Dixon et al. 2012](https://doi.org/10.1038/nature11082)) | Window and parameter dependent; hierarchy not unique |
| Poisson / negative-binomial local enrichment | Counts around a pixel follow a Poisson or NB with a local mean | Loop calling, significant interactions | HiCCUPS, Mustache, FitHiC2, HiC-DC+ | Depends on depth; dependence between neighbouring pixels violates independence |
| Negative-binomial GLM with dispersion | Counts are overdispersed with replicate-estimated variance | Differential contacts | diffHic, multiHiCcompare | Needs at least two replicates; loess normalisation assumes most pixels unchanged |
| CNN sequence-to-contact | Contact patterns can be learned from sequence in a 1 Mb window | Variant effect prediction, in silico screens | Akita, Orca, C.Origami, AlphaGenome | Cell-type specific; not trained on personal genomes; hard to verify |
| Graph or hypergraph neural net | Single-cell contacts are sparse samples of a shared structure | Single-cell embedding | Higashi | Computationally heavy; benchmark-dependent |

**Choosing.** Balance first, always. Use PCA for compartments at 100 kb, insulation for domain boundaries, and a local-enrichment model with FDR for loops. For differential analysis use a replicate-aware negative-binomial model, never a pixel-wise t-test on balanced values. Use a sequence-to-contact model to rank candidates, then confirm with a capture or Micro-C experiment.

## 4. Future directions (2024–2026)

- Multi-way contacts from long reads (Pore-C), which show which three or more loci meet at once.
- Combined imaging and sequencing of 3D structure in single cells.
- Pangenome-aware Hi-C mapping, which matters at SVs and segmental duplications.
- Caution about deep-learning "enhancement" of low-depth maps: recent benchmarks report that enhanced maps rarely recover loops better than simpler baselines once depths differ from training data.

### 4.1 Research directions

- Targeted deep assays (RCMC, capture Micro-C) at GWAS loci in disease-relevant primary cells, so that each locus has a verified enhancer-promoter contact instead of a prediction.
- Benchmarks that evaluate loop callers against orientation-aware and perturbation-validated sets, not only against each other, and that report depth-matched results.
- Replicate-aware differential methods for single-cell and sparse data, where dispersion estimation is hardest.
- Unified sequence models (AlphaGenome) that predict folding together with expression and accessibility, evaluated on contact maps in cell types and ancestries they were not trained on.
- Population-scale 3D genome data: heritability of contacts and contact QTLs, which require hundreds of samples and low-cost assays.

### 4.2 Applications

- **Non-coding GWAS interpretation.** Linking variants to genes with contact-aware maps such as ENCODE-rE2G ([Gschwind et al. 2026](https://doi.org/10.1038/s41586-026-10781-4)) and ABC ([Nasser et al. 2021](https://doi.org/10.1038/s41586-021-03446-x)).
- **Rare disease with structural variants.** Boundary-disrupting SVs and enhancer hijacking explain unsolved developmental disorders and some cancers (section 3.3); Hi-C or sequence-to-contact predictions prioritise candidates.
- **Cancer genomics.** Rearrangements that move an enhancer to an oncogene are detectable as off-diagonal blocks (section 3.2).
- **Asia and Southeast Asia.** No published Hi-C resource specific to Southeast Asian or Vietnamese populations could be verified (December 2026); contact maps and ABC links are mostly from European-ancestry or cell-line samples. A VN1K-based GWAS locus is a natural place to apply capture Hi-C or Micro-C; that would be new work, not an existing result.

## 5. Bridge to statistical genetics

Most GWAS variants are non-coding and act on genes that are not the nearest one. Contact data link enhancers to promoters. The Activity-by-Contact model ([Fulco et al. 2019](https://doi.org/10.1038/s41588-019-0538-0); [Nasser et al. 2021](https://doi.org/10.1038/s41586-021-03446-x)) scores each enhancer–gene pair as

$$
\text{ABC}_{E,G} = \frac{A_E \times C_{E,G}}{\sum_{e} A_e \times C_{e,G}},
$$

where $A$ is enhancer activity (geometric mean of ATAC or DNase and H3K27ac signal) and $C$ is contact frequency with the gene's promoter, summed over all elements within 5 Mb.

> **Worked example.** Gene G has three candidate enhancers: E1 (activity 10, contact 0.05), E2 (4, 0.20), E3 (2, 0.10). Products are 0.5, 0.8 and 0.2, total 1.5, so the scores are 0.33, 0.53 and 0.13. E2 is the strongest regulator even though E1 is more active, because E2 is in closer contact. A GWAS credible SNP in E2 points to G even if another gene is nearer.

ABC is one of the better single predictors of the causal gene at a GWAS locus, and it works with an average Hi-C map when cell-type Hi-C is missing, since contact frequency is more conserved across cell types than activity.

## 6. Exercises

<details>
<summary>1. A map has 1.5 × 10⁸ valid contacts. Is 5 kb resolution realistic for the human genome?</summary>

No: 1.5 × 10⁸ × 2 / 620,000 ≈ 480 contacts per 5-kb bin on average, below the ~1,000 target, and many bins will have fewer. 10–25 kb is more realistic.
</details>

<details>
<summary>2. Contacts at 20 kb average 300 and at 200 kb average 15. What is the P(s) slope?</summary>

$\log_{10}(15/300)/\log_{10}(10) = \log_{10}(0.05) = -1.30$.
</details>

<details>
<summary>3. A heterozygous 300-kb deletion removes a TAD boundary next to a developmental gene. What would you look for in the patient's Hi-C or in an Akita prediction?</summary>

Loss of insulation at the deleted boundary and new contacts between the gene's promoter and enhancers in the neighbouring domain (a merged TAD). Then check whether those enhancers are active in the relevant tissue.
</details>

<details>
<summary>4. Why do cohesin depletion experiments separate TADs from compartments?</summary>

Removing cohesin abolishes loops and TADs but leaves compartments (they even sharpen), so compartments do not need loop extrusion and arise from a different mechanism.
</details>

<details>
<summary>5. A pixel has 45 contacts and the local background expects 20. Write P(X ≥ 45) approximately and say whether it passes a Bonferroni threshold for 10⁶ tests at 1%.</summary>

Compute the Poisson tail: P(X ≥ 45 | μ = 20) is about 1.1 × 10⁻⁶ (check with `scipy.stats.poisson.sf(44, 20)`). The Bonferroni threshold is 0.01/10⁶ = 10⁻⁸, so the pixel does not pass.
</details>

<details>
<summary>6. A loop set has 600 convergent, 250 tandem and 150 divergent motif pairs. Is it close to the >90% convergent benchmark? What does it suggest?</summary>

600/1000 = 0.60 convergent, enrichment 2.4 over the random 0.25 but well below 0.90. The set is probably mixed: some real CTCF loops plus false positives or CTCF-independent loops. Check APA and replicate reproducibility.
</details>

<details>
<summary>7. Why is a pixel-wise t-test on balanced contact values a poor way to find differential loops?</summary>

Counts are discrete and overdispersed with a mean-dependent variance, depth differs between libraries, expected contacts depend on distance, and millions of pixels are tested. A negative-binomial model with replicate-estimated dispersion, normalisation and FDR handles all four.
</details>
