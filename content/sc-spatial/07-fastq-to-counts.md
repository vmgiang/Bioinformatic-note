---
title: "7. From FASTQ to a clean count matrix"
linkTitle: "7. From FASTQ to counts"
weight: 7
math: true
prev: /sc-spatial/06-other-platforms
next: /sc-spatial/08-count-statistics
---

The rest of the chapter presents the classical analysis in the order of a real analysis (Fig. 18). This section covers the first row of the diagram: turning reads into a count matrix and removing every column that is not a single healthy cell. Errors here propagate into every later step, so it is worth going slowly and checking by eye.

{{< figure src="images/sc-spatial/sc-pipeline.png" caption="**Fig. 18 | The classical scRNA-seq workflow.** (1) From reads to a clean matrix: alignment and UMI counting, cell calling, removal of ambient RNA and doublets, and cell filtering (Section 7). (2) A low-dimensional representation: normalisation, selection of highly variable genes, PCA, integration if there are batches, and a nearest-neighbour graph; together with Leiden clustering, this is Section 8 (integration is treated in Section 9.4). (3) Biological interpretation: UMAP visualisation, annotation, differential expression between conditions by pseudobulk per donor, differential abundance, and trajectory, gene-regulatory-network and cell–cell communication analyses (Section 9). The order follows published best-practice guides. Schematic." >}}

Two ecosystems implement this workflow with the same logic: **Scanpy** ([Wolf et al. 2018](https://doi.org/10.1186/s13059-017-1382-0)) and the scverse family ([Virshup et al. 2023](https://doi.org/10.1038/s41587-023-01733-8)) in Python, and **Seurat** ([Hao et al. 2024](https://doi.org/10.1038/s41587-023-01767-y)) with Bioconductor ([Amezquita et al. 2020](https://doi.org/10.1038/s41592-019-0654-x)) in R. The best-practice reviews of Luecken and Theis ([Luecken & Theis 2019](https://doi.org/10.15252/msb.20188746)) and Heumos and colleagues ([Heumos et al. 2023](https://doi.org/10.1038/s41576-023-00586-w)) are the standard references for the defaults used below.

## 7.1 Alignment and counting

Four common tools do the same job with different trade-offs. **Cell Ranger** is the official 10x pipeline and aligns Read 2 to the genome with STAR. **STARsolo**, built into STAR, gives results almost identical to Cell Ranger and runs faster. **alevin-fry** ([He et al. 2022a](https://doi.org/10.1038/s41592-022-01408-3)) and **kallisto | bustools** ([Melsted et al. 2021](https://doi.org/10.1038/s41587-021-00870-2)) pseudoalign to the transcriptome and are much faster and lighter. Whatever the tool, the logical steps are the same:

1. Extract the cell barcode and UMI from Read 1; correct barcodes one base away from the whitelist.
2. Determine which gene Read 2 comes from. For nuclei, reads in introns must be counted; Cell Ranger counts introns by default for all samples since version 7.
3. Collapse UMIs for each (barcode, gene) pair, as in the example of Section [2.4]({{< relref "/sc-spatial/02-single-cell-technology.md#24-library-structure-barcodes-and-umis" >}}).
4. Write the barcode × gene matrix. At this point the matrix still contains every barcode observed, including empty droplets.

#### How the four tools differ

| Tool | Reference and mapping | Intronic reads | Reads that map to several genes | Speed and memory |
|---|---|---|---|---|
| Cell Ranger | STAR alignment to the genome | Counted by default since v7 (an option in earlier versions) | Discarded: only reads that map to one gene are counted | Slowest of the four; large memory footprint |
| STARsolo | Same STAR aligner, run inside one command | Optional: `--soloFeatures Gene` counts exonic reads, `GeneFull` counts exonic plus intronic reads | Option `--soloMultiMappers` (for example `Uniform`, `PropUnique`, `EM`) redistributes them; the default drops them, as Cell Ranger does | Faster than Cell Ranger with near-identical counts when run in its Cell-Ranger-compatible modes ([Kaminow et al. 2021](https://doi.org/10.1101/2021.05.05.442755), *preprint*) |
| alevin-fry | Selective alignment to a transcriptome that can include introns (a "splici" reference: spliced transcripts plus intronic sequence) | Counted if the reference includes them | Resolved by a user-chosen strategy (`cr-like`, `cr-like-em`, `parsimony`, `parsimony-em`); the EM variants share ambiguous UMIs between genes by likelihood | Fast and light enough for a laptop ([He et al. 2022a](https://doi.org/10.1038/s41592-022-01408-3)) |
| kallisto-bustools (`kb count`) | Pseudoalignment to a transcriptome index | Spliced and unspliced (nascent) counts are available through the `nac` workflow of kb-python | Reads compatible with several genes are not assigned to one gene by default | Fast and light ([Sullivan et al. 2024](https://doi.org/10.1038/s41596-024-01057-0)) |

The practical differences are small for whole-cell 3\' data and larger in three situations. (i) **Single nuclei**: nuclear RNA is rich in unspliced transcripts, so a pipeline that ignores introns loses a large share of the signal; always count introns, and report which setting was used. (ii) **Overlapping genes and multi-mapping reads**: dropping them undercounts members of gene families and antisense overlaps; an EM-based strategy recovers them but the extra counts are model-based, not observed. (iii) **RNA velocity and nascent-RNA analyses** need separate spliced and unspliced matrices, which alevin-fry (splici reference), STARsolo (`Velocyto` feature) and kb-python (`nac`) all produce. Decision rule: use Cell Ranger when a facility or a regulatory workflow requires the vendor output; use STARsolo when genome alignments (BAM) are needed, for example for variant calling or genotype demultiplexing; use alevin-fry or kb-python when many samples must be processed cheaply. Whichever tool is chosen, do not mix tools across the samples of one comparison, because small systematic differences in gene assignment can look like batch effects.

The matrix is stored in sparse form. Common formats are the MEX directory (`matrix.mtx`, `barcodes.tsv`, `features.tsv`), the 10x HDF5 file (`.h5`), AnnData's `.h5ad` (Python), Seurat or SingleCellExperiment objects (R), and Zarr for very large or spatial data.

## 7.2 Cell calling: which barcodes are cells?

A droplet run produces hundreds of thousands of barcodes, most of them from empty droplets that contain only ambient RNA. The classical view is the **knee plot**: barcodes ranked by total UMIs in decreasing order on log–log axes (Fig. 19). Cell-containing barcodes form a high plateau, empty droplets a low one, with a steep drop between.

{{< figure src="images/sc-spatial/knee.png" caption="**Fig. 19 | Knee plot of a droplet run.** Total UMIs per barcode against barcode rank on log–log axes for a simulated run with 5,000 cell-containing barcodes and 80,000 empty droplets that contain only ambient RNA. The sharp drop (the knee) separates the two populations; in real data the identity of each barcode is unknown and has to be inferred. Data are simulated." >}}

A hard threshold at the "knee" misses small, RNA-poor cells (resting lymphocytes, platelets) whose total UMIs resemble those of empty droplets. **EmptyDrops** ([Lun et al. 2019](https://doi.org/10.1186/s13059-019-1662-y)) solves this with a test: estimate the ambient profile from barcodes with very low totals (certainly empty), then test whether each remaining barcode's gene profile differs significantly from ambient, with FDR control. A barcode with few UMIs but a composition clearly different from ambient is kept as a cell. Cell Ranger now uses a variant of this idea.

**How the EmptyDrops test works.** (1) Barcodes with at most `lower` UMIs (default 100) are assumed to be empty; their summed counts give the ambient profile, with Good–Turing smoothing so that genes never seen in the ambient pool still get a small non-zero probability. (2) Barcodes above the knee (`retain`) are cells without testing. (3) Every barcode between the two is tested. Under the null hypothesis "this barcode is ambient", its gene counts are a multinomial draw from the ambient profile; because the profile is itself estimated, the proportions are given a Dirichlet prior, so the null is a **Dirichlet-multinomial**. The test statistic is the log-likelihood of the observed counts under the null, and the p-value is the fraction of simulated null barcodes with the same total UMIs whose log-likelihood is as low as, or lower than, the observed one (Monte Carlo, 10,000 iterations by default). (4) p-values are corrected by Benjamini–Hochberg (BH), and barcodes below an FDR threshold (0.001 is typical) are kept.

> [!NOTE] Worked example: one EmptyDrops test (plain multinomial limit)
>
> Take three gene groups with ambient proportions $p = (0.5, 0.3, 0.2)$. Barcode A has 20 UMIs distributed as $(4, 2, 14)$, barcode B has 20 UMIs distributed as $(11, 5, 4)$.
>
> Log-likelihood without the constant multinomial coefficient: $\ell_A = 4 \ln 0.5 + 2 \ln 0.3 + 14 \ln 0.2 = -2.773 - 2.408 - 22.532 = -27.71$; $\ell_B = 11 \ln 0.5 + 5 \ln 0.3 + 4 \ln 0.2 = -20.08$. Barcode B looks like ambient; barcode A is dominated by the rarest group.
>
> Enumerating all 231 possible outcomes of 20 UMIs in 3 groups and summing the multinomial probability of every outcome with $\ell \le \ell_A$ gives $p_A = 9.1 \times 10^{-6}$; for B, $p_B = 0.64$. (A Dirichlet-multinomial null would give larger p-values, because it allows more spread.)
>
> With 10,000 Monte Carlo draws the smallest reportable p-value is $1/10{,}001 \approx 1.0 \times 10^{-4}$, so $p_A$ would be reported as $1.0 \times 10^{-4}$. Suppose five barcodes have p-values $10^{-4}, 4 \times 10^{-4}, 0.003, 0.04, 0.2$. BH multiplies each p-value by $m / \text{rank}$ with $m = 5$: $5 \times 10^{-4}, 10^{-3}, 5 \times 10^{-3}, 0.05, 0.2$. At an FDR of 0.001 the first two barcodes are cells; at 0.01 the first three are.

Two consequences follow. Because the minimum p-value is $1/(\text{iterations} + 1)$, the number of iterations must be large enough for BH to reject at the chosen FDR when thousands of barcodes are tested; EmptyDrops reports a `Limited` flag when the limit is binding. And the test finds barcodes whose composition differs from ambient, so it cannot rescue a cell whose type resembles the dominant ambient signal (for example a red blood cell in a haemoglobin-rich suspension) or a barcode that contains only debris of a dominant cell type. CellBender (Section 7.3) takes the opposite route and learns the ambient profile and the cell probability jointly.

**EmptyDrops in practice (R, DropletUtils; not executed here).** The test needs the raw matrix, which for a typical run holds millions of barcodes of which most have no UMI; dropping the empty columns first keeps memory low without changing the test, because a barcode with zero UMIs adds nothing to the ambient profile and is never tested.

```r
library(DropletUtils)                       # Bioconductor
sce <- read10xCounts("pbmc_1k_v3_raw_feature_bc_matrix.h5", col.names = TRUE)
sce <- sce[, Matrix::colSums(counts(sce)) > 0]        # 6.8 million barcodes -> about 235,000

set.seed(100)
e.out <- emptyDrops(counts(sce), lower = 100, niters = 10000)   # Monte Carlo p-values, BH FDR
is.cell <- which(e.out$FDR <= 0.001)                  # NA (not tested) rows drop out here
table(Limited = e.out$Limited[is.cell])               # TRUE means niters caps the p-value
br <- barcodeRanks(counts(sce))                       # knee and inflection for the knee plot
c(knee = br$knee, inflection = br$inflection, cells = length(is.cell))
```

On this dataset a plain count of barcodes with at least 500 UMIs already gives 1,241 (and 1,174 with at least 1,000), against the 1,222 cells in Cell Ranger's filtered matrix (Section 7.10); EmptyDrops can additionally rescue barcodes with fewer UMIs whose profile differs from ambient, so compare its count with both numbers and check the `Limited` column.

## 7.3 Ambient RNA

Cells that break during sample preparation release RNA into the suspension; this free RNA enters every droplet, including those with cells. As a result, every cell carries a few transcripts of the genes most highly expressed in the sample (haemoglobin in samples with red cells, pancreatic enzyme genes, markers of the dominant type). Untreated, these genes appear as false markers in cell types that do not express them.

> [!NOTE] Worked example: estimating ambient contamination the SoupX way
>
> In the ambient profile (estimated from empty droplets), 5% of UMIs belong to *HBB*. T cells do not express *HBB*, so every *HBB* molecule seen in T cells comes from ambient RNA. A cluster of T cells has 2,000,000 UMIs in total, of which 10,000 are *HBB*, i.e. 0.5%. Let $\rho$ be the fraction of a cell's UMIs that come from ambient RNA: $\rho \times 5\% = 0.5\%$, so $\rho = 10\%$. **SoupX** ([Young & Behjati 2020](https://doi.org/10.1093/gigascience/giaa151)) estimates $\rho$ this way from many genes and subtracts the expected ambient contribution from each cluster's counts.

Three tools are common: **SoupX** (simple; needs a rough clustering), **DecontX** (a Bayesian mixture model) and **CellBender** ([Fleming et al. 2023](https://doi.org/10.1038/s41592-023-01943-7)) (a deep generative model that learns the ambient profile and the contamination fraction jointly, and also calls cells; needs a GPU). Nuclei preparations are usually more contaminated than whole-cell preparations.

**Assumptions and how to check them.**

- **SoupX** assumes (i) that the ambient profile can be estimated from empty droplets (this needs the raw matrix, not only the filtered one) and is the same in every droplet of the sample, and (ii) that some genes are known not to be expressed in some clusters ("non-expressed" genes such as *HBB* in T cells, or immunoglobulin genes in non-B cells), so that $\rho$ can be read off them. It subtracts a fraction $\rho$ of the ambient profile from each cluster. If no clean marker set exists, or if the clustering itself is driven by ambient RNA, $\rho$ is mis-estimated. Quick check: after correction the ambient marker (*HBB*) should drop to near zero in clusters that cannot express it.
- **DecontX** needs no empty droplets: it models every cell as a mixture of its own cluster's profile and the profile of all other clusters (a Bayesian mixture model fitted to the filtered matrix), so it assumes that cluster labels are right and that contamination comes from other clusters of the same run ([Yang et al. 2020](https://doi.org/10.1186/s13059-020-1950-6)).
- **CellBender** (`remove-background`) learns, with a variational autoencoder, the true expression of each cell, the ambient profile (from the empty droplets) and a per-cell contamination fraction, together with the probability that each barcode is a cell. It assumes the empty droplets in the run are representative of the ambient RNA that entered the cell droplets, needs a sensible expected cell number and total droplets to be supplied, and a GPU for practical run times. It outputs a corrected count matrix ([Fleming et al. 2023](https://doi.org/10.1038/s41592-023-01943-7)).

Decision rule: with a run of at least a few thousand cells, a GPU and no reliable marker set, CellBender; for a quick, transparent correction with a known marker such as *HBB*, SoupX; when only a filtered matrix is available, DecontX. When the estimated contamination is only a few percent, correction changes little and can remove true low-level expression; compare marker analyses before and after correction to see the effect. Do not apply two correction tools in sequence.

**SoupX on a Cell Ranger output (R; not executed here).** SoupX needs the raw and the filtered matrix side by side and, ideally, the clustering that Cell Ranger writes. `load10X` reads all three from the `outs` directory.

```r
library(SoupX)
sc <- load10X("pbmc1k/outs")      # raw_feature_bc_matrix/, filtered_feature_bc_matrix/, analysis/clustering/
sc <- autoEstCont(sc)             # estimates the contamination fraction rho from marker genes
head(sc$metaData)                 # rho per cell
out <- adjustCounts(sc)           # sparse matrix of corrected counts, same shape as the filtered matrix
sum(out) / sum(sc$toc)            # fraction of UMIs kept (1 - mean contamination)
```

If `autoEstCont` warns that too few clusters or marker genes were found, set the fraction by hand with `setContaminationFraction(sc, 0.05)` and report the value.

## 7.4 Doublets

Section [2.3]({{< relref "/sc-spatial/02-single-cell-technology.md#23-platform-families" >}}) showed that the doublet rate is about $\lambda / 2$. Doublet detectors share one trick: create **artificial doublets** by summing the counts of randomly chosen pairs of cells, embed real cells and artificial doublets in the same PCA space, and score each real cell by the fraction of artificial doublets among its nearest neighbours. **Scrublet** ([Wolock et al. 2019](https://doi.org/10.1016/j.cels.2018.11.005)), **DoubletFinder** ([McGinnis et al. 2019](https://doi.org/10.1016/j.cels.2019.03.003)) and **scDblFinder** ([Germain et al. 2021](https://doi.org/10.12688/f1000research.73600.2)) differ in the details of the classifier. Two limitations: homotypic doublets are nearly invisible to this approach, and the score threshold depends on the expected doublet rate supplied by the user. When the experiment is multiplexed by hashtags or genotypes, between-sample doublets are identified directly and make a good benchmark for the tools.

**Expected doublet rate and what a score means.** The rate grows linearly with the number of recovered cells because the chance that two cells share a droplet is proportional to the cell concentration. As a planning figure, assume about 0.8% per 1,000 recovered cells (check the user guide of the chemistry in use; it differs between kits and versions). Doublet scores are not probabilities: they rank cells, and the user (or the tool) chooses a cut-off so that the expected number of doublets is removed. **scDblFinder** simulates artificial doublets, builds a kNN graph over real and artificial cells, and trains a gradient-boosted classifier on the kNN-derived features (the artificial-doublet fraction among neighbours, the library size, co-expression of features and others); it derives the threshold from the expected rate and the score distribution, and it processes samples separately when the sample of each cell is supplied ([Germain et al. 2021](https://doi.org/10.12688/f1000research.73600.2)). A benchmark of nine methods on real and simulated data ([Xi & Li 2021](https://doi.org/10.1016/j.cels.2020.11.008)) is the standard comparison; method rankings depend on the dataset and on the evaluation metric, so compare two methods on your own data and check them against hashtag or genotype labels when these exist.

> [!NOTE] Worked example: how many doublets can be found?
>
> A run recovers 10,000 barcodes. At 0.8% per 1,000 cells the expected doublet rate is $10 \times 0.8\% = 8\%$, i.e. 800 doublets and 9,200 singlets. Three cell types have proportions 0.6, 0.3 and 0.1. A doublet is homotypic if both cells are of the same type: probability $0.6^2 + 0.3^2 + 0.1^2 = 0.46$. So about $800 \times 0.46 = 368$ doublets are homotypic and nearly invisible to artificial-doublet methods, and $800 \times 0.54 = 432$ heterotypic doublets are detectable in principle. After removing every detected doublet, up to 368 remain; they inflate UMIs and genes by about twofold and are partly caught by the QC thresholds of Section 7.5. A rarer type makes the problem milder, because homotypic pairs are less likely.

**Demultiplexing with genotypes or hashtags.** When several donors are pooled in one run, each cell can be assigned to a donor from the SNPs in its reads: **demuxlet** uses known donor genotypes ([Kang et al. 2017](https://doi.org/10.1038/nbt.4042)), while **Vireo** ([Huang et al. 2019](https://doi.org/10.1186/s13059-019-1865-2)) and **souporcell** ([Heaton et al. 2020](https://doi.org/10.1038/s41592-020-0820-1)) work without reference genotypes. A cell with alleles from two donors is a heterotypic-by-donor doublet, which makes the donor-based doublet calls a ground truth for the artificial-doublet tools. Doublets of two cells from the same donor remain invisible; the fraction visible is roughly $1 - 1/D$ for $D$ equal donors, so pooling more donors makes genotype-based detection more complete. **Cell hashing** ([Stoeckius et al. 2018](https://doi.org/10.1186/s13059-018-1603-1)) achieves the same with antibody-barcoded sample tags. For a population-genomics group, the genotype route is attractive because pooled donors already carry known genotypes and the demultiplexed labels also serve as sample IDs for pseudobulk analyses and eQTL mapping. It needs reads aligned to the genome (BAM), which favours Cell Ranger or STARsolo for such runs.

**scDblFinder (R; not executed here).** The artificial-doublet score of Section 7.4 is one call on a `SingleCellExperiment`; clusters are found internally, and for several samples the `samples` argument keeps the artificial doublets within each sample.

```r
library(scDblFinder); library(DropletUtils)
sce <- read10xCounts("pbmc_1k_v3_filtered_feature_bc_matrix.h5", col.names = TRUE)
set.seed(1)
sce <- scDblFinder(sce)                       # adds scDblFinder.score and scDblFinder.class
table(sce$scDblFinder.class)                  # singlet / doublet
# for a pooled run: scDblFinder(sce, samples = "sample_id")
```

The Python counterpart used in Section 7.5 is `sc.pp.scrublet`. On the same 1,222 PBMCs it flags 14 barcodes (1.1%); the planning figure of Section 7.4, 0.8% per 1,000 recovered cells, gives about 1% for this run, so the two are consistent. Treat both as rough: neither can see doublets of two cells of the same type.

## 7.5 Per-cell QC

Three standard metrics per barcode are the total UMIs, the number of detected genes and the fraction of UMIs from mitochondrial genes (%mt). A cell with a damaged membrane loses cytoplasmic mRNA but keeps its mitochondria, so it has few UMIs, few genes and high %mt. Doublets show the opposite: unusually many UMIs and genes.

Rather than copying hard thresholds from other papers, the recommended practice is adaptive thresholds based on the **median absolute deviation** (MAD) within each sample ([Heumos et al. 2023](https://doi.org/10.1038/s41576-023-00586-w)):

$$
\mathrm{MAD} = \operatorname{median}_i \left| x_i - \operatorname{median}(x) \right|,
$$

with cells more than $k$ MADs from the median treated as outliers, $k$ usually 3 to 5, computed on the log scale for total UMIs and gene counts.

> [!NOTE] Worked example: a MAD threshold
>
> Seven cells have $\log_{10}$ total UMIs of 3.5, 3.6, 3.7, 3.7, 3.8, 3.9 and 2.4. The median is 3.7. Absolute deviations from the median: 0.2, 0.1, 0, 0, 0.1, 0.2, 1.3; sorted: 0, 0, 0.1, 0.1, 0.2, 0.2, 1.3; their median is $\mathrm{MAD} = 0.1$. With $k = 5$, the lower threshold is $3.7 - 5 \times 0.1 = 3.2$, about 1,600 UMIs. The cell with $\log_{10}$ UMIs of 2.4 (about 250 UMIs) is removed; the other six are kept. (Some packages multiply the MAD by 1.4826 so that it matches the standard deviation under a normal distribution; thresholds are then correspondingly wider.)

> [!NOTE] Worked example: a MAD threshold on %mt, with and without the 1.4826 factor
>
> Nine cells have %mt of 2.1, 2.4, 2.6, 2.8, 3.0, 3.1, 3.3, 3.6 and 14.5. The median is 3.0. Absolute deviations: 0.9, 0.6, 0.4, 0.2, 0, 0.1, 0.3, 0.6, 11.5; sorted: 0, 0.1, 0.2, 0.3, 0.4, 0.6, 0.6, 0.9, 11.5; the median of these is $\mathrm{MAD} = 0.4$. Scaled MAD: $1.4826 \times 0.4 = 0.593$. Upper threshold at $k = 3$: with the scaled MAD, $3.0 + 3 \times 0.593 = 4.78\%$; with the raw MAD, $3.0 + 3 \times 0.4 = 4.2\%$. Both remove the cell at 14.5% and keep the other eight. The conclusion is the same here, but with a wider spread the two conventions differ; note that `scipy.stats.median_abs_deviation` returns the raw MAD unless `scale="normal"` is passed, so the code below with $k = 3$ is stricter than the same $k$ in a package that uses the scaled MAD. The median and MAD ignore the outlier at 14.5%, which is why they are preferred to the mean and standard deviation, which the outlier would inflate (here the mean is 4.2% and the standard deviation 3.9%, so a mean + 3 SD rule would put the threshold at 15.9% and keep the damaged cell).

> [!WARNING] Caution: QC can delete biology
>
> A %mt threshold of 5% or 10% is not a law of nature. Cardiomyocytes, kidney tubule cells and hepatocytes have physiologically high mitochondrial content; neutrophils have very little RNA. Filtering everything with one threshold removes exactly these populations. Set thresholds per sample, look at the distributions before cutting, and check whether the removed cells are concentrated in one cell type.

```python
import numpy as np, scanpy as sc
from scipy.stats import median_abs_deviation as mad

adata = sc.read_10x_h5("filtered_feature_bc_matrix.h5")
adata.var_names_make_unique()
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], log1p=True, inplace=True)

def outlier(x, k=5):
    return np.abs(x - np.median(x)) > k * mad(x)

adata.obs["qc_fail"] = (outlier(adata.obs["log1p_total_counts"])
                        | outlier(adata.obs["log1p_n_genes_by_counts"])
                        | outlier(adata.obs["pct_counts_mt"], k=3))
sc.pp.scrublet(adata)                          # adds doublet_score, predicted_doublet
# with several samples in one object, pass batch_key="<your batch column>" so that
# the simulated doublets are built within each sample rather than across samples
adata = adata[~adata.obs["qc_fail"] & ~adata.obs["predicted_doublet"]].copy()
```

> [!TIP] Bridge from statistical genetics: sample QC in GWAS and cell QC
>
> The steps of this section map almost one-to-one onto sample QC in GWAS. Cell calling resembles filtering on call rate: remove "samples" with too little data. Doublet detection resembles detecting cross-contaminated samples from abnormal heterozygosity. Ambient RNA estimation resembles estimating foreign-DNA contamination from allele fractions. One important difference: in single-cell data an "outlier" may be a genuine rare population, so always ask whether it is a technical or a biological outlier before removing it.

## 7.6 Analysis models

Every step of this section hides a small statistical model. Knowing which one helps to choose a tool and to read its failure modes.

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Robust outlier rule (median and MAD) | The bulk of cells of one sample is unimodal on the log scale; outliers are rare | Per-cell QC on UMIs, genes, %mt | scanpy, scater/`isOutlier`, Seurat (manual) | Wrong when a real population is rare or has a different distribution (cardiomyocytes, neutrophils); one sample at a time |
| Dirichlet-multinomial test against the ambient profile | Empty droplets share one ambient profile; a cell's counts differ from it in composition | Cell calling, rescue of low-RNA cells | EmptyDrops (DropletUtils) | Cannot separate a cell that looks like the ambient profile; Monte Carlo p-values have a floor |
| Linear mixture of cell and soup profiles | Observed counts are $(1-\rho)$ of the cell's own profile plus $\rho$ of the soup profile with one $\rho$ per cell or cluster; some genes are absent from some clusters | Ambient RNA correction | SoupX | Needs the raw matrix and good clusters; assumes a uniform soup |
| Bayesian mixture over clusters | Contamination comes from the other clusters of the same run | Ambient RNA correction without empty droplets | DecontX (celda) | Depends on the clustering; weak when one cell type dominates |
| Deep generative model of cell, ambient and background | Counts are generated from a latent expression state plus ambient plus chip-level noise | Joint cell calling and denoising | CellBender | Needs a GPU and sensible parameters; the output is model-based, not observed |
| Artificial-doublet nearest-neighbour score / classifier | Real doublets resemble sums of two random cells | Doublet detection | Scrublet, DoubletFinder, scDblFinder | Misses homotypic doublets; threshold depends on the expected rate |
| Genotype-mixture likelihood | Each cell's SNP reads come from one donor (or two, for a doublet); donor genotypes known or inferred | Demultiplexing pooled donors and doublet detection | demuxlet, Vireo, souporcell | Needs informative SNPs and enough reads; same-donor doublets are invisible |
| EM over ambiguous UMIs | A UMI compatible with several genes came from one of them in proportion to the unique-UMI counts | Multi-gene reads in quantification | alevin-fry (`-em` modes), STARsolo (`EM`) | Counts become model-based; rarely matters for abundant genes |

Choice of model. For cell calling, start from the vendor's filtered matrix, and run EmptyDrops (or CellBender, which calls cells itself) only when the sample contains small cells or the knee is not sharp. For ambient RNA, use a marker-driven method (SoupX) when you can name genes that a cluster cannot express, and a learned model (CellBender) when you cannot; avoid stacking corrections. For doublets, use genotype or hashtag labels if the design has them and an artificial-doublet method otherwise, always per sample. For QC, MAD thresholds are the default and fixed thresholds are justified only when they are a property of the tissue (known %mt of the cell type) and are reported.

## 7.7 Research directions and applications

### 7.7.1 Research directions

- **Joint models of the noise sources.** Ambient RNA, barcode swapping, doublets and empty droplets are usually removed one after another by separate tools, although they interact: ambient RNA makes a doublet look more like a mixture, and a doublet inflates the apparent library size used to estimate $\rho$. Joint generative models (the CellBender line of work) are one answer; calibrated comparisons across tools on common benchmarks remain scarce.
- **Intron-aware, nascent-aware references as the default.** Nuclei assays and velocity analyses need spliced and unspliced counts, and the reference choices (splici, `GeneFull`, `nac`) change gene-level counts. A standard for reporting the reference and the multi-mapper rule, as for genome build in GWAS, would make cross-study comparison easier.
- **Genotype-aware pooling at population scale.** Pooling dozens of donors per run and assigning cells by genotype (demuxlet, Vireo, souporcell) lowers the cost and removes batch effects between donors, which is how single-cell eQTL studies in large cohorts are made feasible. Open questions are the effect of reference-panel ancestry on genotype-based assignment and the handling of low-coverage SNPs.
- **Quality control that knows the biology.** Tissue-specific %mt and UMI distributions, and models that label an outlier as damaged or as a true rare state, are still missing from the default tools.

### 7.7.2 Applications

- **Pooled-donor cohort studies.** Genotype demultiplexing assigns cells to donors, which then enter pseudobulk expression or eQTL models with the donors' genotypes, linking this chapter to GWAS-style analyses (the donor, not the cell, is the unit of replication; Section 9).
- **Clinical samples with high ambient RNA.** Blood (red-cell *HBB* and *HBA*), tumour (necrotic debris) and tissue digests from biopsies often have high ambient RNA; correcting it avoids false markers when cell types are matched to treatment response or to a clinical label.
- **Frozen archival tissue.** Single-nucleus protocols and intron-aware counting permit single-cell profiling of archival frozen tissue, where whole cells cannot be recovered.
- **Cohorts of under-represented ancestries.** Pooled-donor designs with genotyping are an efficient way to add donors from Southeast Asian populations to single-cell studies, because the genotypes needed for demultiplexing also serve eQTL and ancestry analyses; the ancestry composition of the donors should be reported with the data (Section 9).

## 7.8 Exercises

<details>
<summary><strong>Exercise 7.1</strong> An EmptyDrops-style test by hand. Ambient proportions for three gene groups are (0.6, 0.3, 0.1). Barcode A has 10 UMIs distributed as (6, 3, 1) and barcode B has 10 UMIs distributed as (1, 2, 7). Compute the log-likelihood of each under the ambient profile (ignore the multinomial coefficient) and say which barcode is more likely to be a cell. What is the smallest p-value that 10,000 Monte Carlo draws can give?</summary>

$\ell_A = 6 \ln 0.6 + 3 \ln 0.3 + 1 \ln 0.1 = -3.065 - 3.612 - 2.303 = -8.98$. $\ell_B = 1 \ln 0.6 + 2 \ln 0.3 + 7 \ln 0.1 = -0.511 - 2.408 - 16.118 = -19.04$. Barcode A matches the ambient composition. For B, enumerating all 66 outcomes of 10 UMIs in 3 groups and summing the probability of every outcome with log-likelihood $\le -19.04$ gives $p = 2.6 \times 10^{-6}$; for A, $p = 0.52$. So B is the likely cell: its composition is far from ambient, and A is indistinguishable from an empty droplet. With 10,000 draws the smallest reportable p-value is $1/10{,}001 \approx 1.0 \times 10^{-4}$, so B would be reported with that value, not $2.6 \times 10^{-6}$.

</details>

<details>
<summary><strong>Exercise 7.2</strong> A run recovers 12,000 barcodes. Assume 0.8% doublets per 1,000 recovered cells. Three cell types have proportions 0.5, 0.3 and 0.2. How many doublets are expected, how many are homotypic, and how many are heterotypic and therefore detectable by an artificial-doublet method? Why does demultiplexing four equal-sized donors by genotype find more doublets than the artificial-doublet method alone?</summary>

Rate $= 12 \times 0.8\% = 9.6\%$, so $12{,}000 \times 0.096 = 1{,}152$ doublets. Homotypic probability $= 0.5^2 + 0.3^2 + 0.2^2 = 0.38$: $1{,}152 \times 0.38 = 437.8 \approx 438$ homotypic and $1{,}152 \times 0.62 = 714.2 \approx 714$ heterotypic. Genotype demultiplexing identifies doublets by the presence of two donors' alleles, regardless of cell type; with four equal donors a doublet is cross-donor with probability $1 - 1/4 = 75\%$, so it finds 75% of all doublets including homotypic-in-type ones, as long as the two cells come from different donors. The remaining 25% (same donor) must be found by the artificial-doublet method, which, for this type mix, can see only the heterotypic ones.

</details>

<details>
<summary><strong>Exercise 7.3</strong> Seven cells have %mt of 3.2, 3.6, 3.9, 4.1, 4.4, 4.8 and 5.0. (a) Compute the median, the MAD and the scaled MAD. (b) What is the upper %mt threshold at <i>k</i> = 3 with the scaled MAD? (c) A cell with %mt of 19.0 is added: recompute the threshold and say whether the cell at 5.0 is still kept.</summary>

(a) Median 4.1; absolute deviations 0.9, 0.5, 0.2, 0, 0.3, 0.7, 0.9, sorted 0, 0.2, 0.3, 0.5, 0.7, 0.9, 0.9, so $\mathrm{MAD} = 0.5$ and the scaled MAD is $1.4826 \times 0.5 = 0.741$. (b) $4.1 + 3 \times 0.741 = 6.32\%$. (c) With eight values the median is 4.25; the absolute deviations are 1.05, 0.65, 0.35, 0.15, 0.15, 0.55, 0.75 and 14.75, and the MAD is 0.6 (scaled 0.890). The threshold is $4.25 + 3 \times 0.890 = 6.92\%$, so the cell at 19.0 is removed and the cell at 5.0 is kept. The outlier moved the threshold by only 0.6 percentage points, which is the point of using the median and MAD instead of the mean and standard deviation.

</details>

## 7.9 Public datasets for practising this chapter

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| 1k PBMCs, 3' v3 | 10x name `pbmc_1k_v3` | Healthy-donor PBMCs, Chromium 3' v3, 1,222 cells in the filtered matrix | FASTQ tar 5.5 GB; raw matrix 130 MB; filtered matrix 5.4 MB | The whole path from FASTQ to counts; EmptyDrops and SoupX need the raw matrix |
| 10k PBMCs, 3' v3 | 10x name `pbmc_10k_v3` | Healthy-donor PBMCs, Chromium 3' v3, 11,769 cells in the filtered matrix | FASTQ tar 51.7 GB; raw matrix 176 MB; filtered matrix 37 MB | Doublets and ambient RNA at a size where they matter; skip the FASTQs on a laptop |
| 5k PBMCs, 3' v3 | 10x name `5k_pbmc_v3` | Healthy-donor PBMCs, Chromium 3' v3 | FASTQ tar 29.3 GB | Benchmarking aligners at moderate depth |
| Human reference | 10x name `refdata-gex-GRCh38-2020-A` (also `-2024-A`) | GRCh38 genome and GENCODE annotation, prebuilt for Cell Ranger | 11.4 GB (2020-A), 11.5 GB (2024-A) | Cell Ranger; the genome and GTF inside can be reused for STARsolo and simpleaf |

All files are on `cf.10xgenomics.com/samples/cell-exp/3.0.0/<name>/` (`pbmc_1k_v3_fastqs.tar`, `..._raw_feature_bc_matrix.h5`, `..._filtered_feature_bc_matrix.h5`) and `cf.10xgenomics.com/supp/cell-exp/` for the references. The sizes were read from the server (December 2026). The Cell Ranger software itself is downloaded from the 10x website after accepting its licence, which is a step for the reader to do.

## 7.10 Try it on real data

**Dataset.** `pbmc_1k_v3`: about 1,000 PBMCs from a healthy donor, Chromium 3' v3, sequenced on two lanes. The FASTQ tar (5.5 GB) unpacks to `pbmc_1k_v3_fastqs/` with six files, `pbmc_1k_v3_S1_L00{1,2}_{I1,R1,R2}_001.fastq.gz`, so the sample name is `pbmc_1k_v3`. R1 holds the 16 bp barcode and 12 bp UMI, R2 the cDNA read.

```bash
mkdir -p pbmc1k && cd pbmc1k
B=https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_1k_v3
wget $B/pbmc_1k_v3_fastqs.tar && tar -xf pbmc_1k_v3_fastqs.tar            # 5.5 GB
wget $B/pbmc_1k_v3_raw_feature_bc_matrix.h5                              # 130 MB, for checks
wget $B/pbmc_1k_v3_filtered_feature_bc_matrix.h5                         # 5.4 MB, 10x's own call
wget https://cf.10xgenomics.com/supp/cell-exp/refdata-gex-GRCh38-2020-A.tar.gz && tar -xzf refdata-gex-GRCh38-2020-A.tar.gz
```

**Route 1: Cell Ranger (assumed v9.0; not executed here).** Plan for 8 cores and 32 GB; a 1k-cell run is typically a matter of tens of minutes to an hour, an estimate rather than a measurement.

```bash
cellranger count --id=pbmc1k_cr --transcriptome=refdata-gex-GRCh38-2020-A \
    --fastqs=pbmc_1k_v3_fastqs --sample=pbmc_1k_v3 \
    --create-bam=false --localcores=8 --localmem=32
# outputs: pbmc1k_cr/outs/{filtered,raw}_feature_bc_matrix/, web_summary.html, metrics_summary.csv
```

**Route 2: STARsolo (STAR 2.7.x; not executed here).** Building the human index needs roughly 30 GB of memory. The barcode whitelist `3M-february-2018.txt` for 3' v3 ships with Cell Ranger and must be unzipped; pass both lanes comma-separated, cDNA read first.

```bash
G=refdata-gex-GRCh38-2020-A
STAR --runMode genomeGenerate --runThreadN 8 --genomeDir star_idx \
     --genomeFastaFiles $G/fasta/genome.fa --sjdbGTFfile $G/genes/genes.gtf --sjdbOverhang 90
F=pbmc_1k_v3_fastqs/pbmc_1k_v3_S1
STAR --runThreadN 8 --genomeDir star_idx --readFilesCommand zcat \
     --readFilesIn ${F}_L001_R2_001.fastq.gz,${F}_L002_R2_001.fastq.gz \
                   ${F}_L001_R1_001.fastq.gz,${F}_L002_R1_001.fastq.gz \
     --soloType CB_UMI_Simple --soloCBwhitelist 3M-february-2018.txt --soloUMIlen 12 \
     --soloFeatures Gene GeneFull --soloCellFilter EmptyDrops_CR --soloMultiMappers EM \
     --outFileNamePrefix pbmc1k_star_
# raw matrices in pbmc1k_star_Solo.out/{Gene,GeneFull}/raw/ (EmptyDrops_CR also writes filtered/)
```

**Route 3: simpleaf (alevin-fry; simpleaf and piscem assumed current; not executed here).** The index is built from the genome and GTF; `--rlen 91` is the cDNA read length of this run. Check `simpleaf index --help` for the flags of your version.

```bash
simpleaf index --output af_idx --fasta $G/fasta/genome.fa --gtf $G/genes/genes.gtf \
               --rlen 91 --threads 8
R1=${F}_L001_R1_001.fastq.gz,${F}_L002_R1_001.fastq.gz
R2=${F}_L001_R2_001.fastq.gz,${F}_L002_R2_001.fastq.gz
simpleaf quant --index af_idx/index --chemistry 10xv3 --resolution cr-like \
               --expected-ori fw --unfiltered-pl --reads1 $R1 --reads2 $R2 \
               --threads 8 --output af_quant --anndata-out
```

**Check the matrix (executed; Python 3.13, scanpy 1.13, h5py).** The two numbers below compare 10x's own call with a plain UMI count on the raw matrix, and need only the two `.h5` files; they ran in a few seconds on 2 cores.

```python
import h5py, numpy as np, scanpy as sc

with h5py.File("pbmc_1k_v3_raw_feature_bc_matrix.h5") as f:      # CSC: one column per barcode
    indptr, data = f["matrix/indptr"][:], f["matrix/data"][:]
cs = np.concatenate([[0], np.cumsum(data, dtype=np.int64)])
umi = cs[indptr[1:]] - cs[indptr[:-1]]                            # total UMIs per barcode
print(len(umi), int((umi > 0).sum()), int((umi >= 500).sum()), np.sort(umi)[::-1][[0, 999, 1999]])

adata = sc.read_10x_h5("pbmc_1k_v3_filtered_feature_bc_matrix.h5")
sc.pp.calculate_qc_metrics(adata, inplace=True)
print(adata.shape, adata.obs["total_counts"].median(), adata.obs["n_genes_by_counts"].median())
```

**What you should see.** `6794880 234600 1241 [56884 4336 26]`: 6.8 million barcodes in the raw matrix, 234,600 with at least one UMI, 1,241 with at least 500 UMIs, and a drop from 4,336 UMIs at rank 1,000 to 26 at rank 2,000, which is the knee of Fig. 19. The filtered matrix is `(1222, 33538)` with a median of 6,628 UMIs and 1,919 genes per cell. A fresh Cell Ranger run with a current version gives a similar but not identical cell count, because the cell-calling algorithm has changed since the 2019 release that produced these files; STARsolo with `EmptyDrops_CR` and simpleaf should give a comparable number; a large gap is a reason to inspect the knee plot and the cell-calling settings. The QC chain of Section 7.5 on this matrix flags 186 barcodes as MAD outliers and 14 as doublets, leaving 1,023 cells.
