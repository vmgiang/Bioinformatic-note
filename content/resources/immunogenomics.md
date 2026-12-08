---
title: "10. Immunogenomics"
linkTitle: "10. Immunogenomics"
weight: 10
math: true
---

Immune receptor repertoires, HLA typing, neoantigen prediction and immune cell deconvolution.

## 1. Beginner

### 1.1 What is measured

- **T- and B-cell receptors** are assembled by V(D)J recombination, so every clone carries a distinct sequence. The **CDR3** region, where the segments join, is the usual clonotype identifier. Repertoires are sequenced from targeted amplicons, from single cells (paired chains) or extracted from ordinary RNA-seq.
- **HLA genes** (class I: HLA-A, -B, -C; class II: HLA-DR, -DQ, -DP) are the most polymorphic genes in the genome. Alleles are named by field, for example HLA-B\*15:02 (allele group 15, protein 02); more fields add synonymous and non-coding differences.
- **Neoantigens** are mutated peptides presented by a patient's HLA molecules and recognised by T cells.

### 1.2 How a receptor is built

{{< figure src="images/guide/g10_vdj.png" caption="**Fig. 10.1 | V(D)J recombination at the T-cell receptor β locus.** The germline TRB locus on chromosome 7q34 (simplified) has V segments followed by two D–J–C clusters. One D segment joins one J segment (here D1 to J1.2), then one V segment joins the DJ unit (V2 to D1–J1.2); the intervening DNA is excised, and nucleotides are trimmed and randomly added (N) at each junction. The rearranged gene carries exactly one V, one D and one J. CDR3, spanning the end of V, both N regions, D and the start of J, contacts the peptide–HLA complex and serves as the clonotype identifier. TCRα (TRA) has V and J segments only. Schematic." >}}

> **Worked example: where diversity comes from.** Using round numbers for functional TRB segments (about 50 V, 2 D, 13 J), a β chain has roughly $50 \times 2 \times 13 = 1{,}300$ segment combinations; α (about 45 V and 50 J, no D) adds about 2,250, and pairing gives some 3 million $\alpha\beta$ combinations. Trimming and N additions at three junctions multiply this by many orders of magnitude, to a theoretical repertoire far larger than the roughly $10^{11}$ T cells in a person. So two people rarely share a CDR3 by chance, except for short "public" sequences that recombination makes often.

B cells add a second layer: after antigen exposure, somatic hypermutation changes the receptor further, so B-cell clones form lineage trees that can be reconstructed from their sequences.

### 1.3 Worked example: repertoire diversity

A sample with three clones of 50, 30 and 20 cells (proportions 0.5, 0.3, 0.2).

$$
H = -\sum_i p_i \ln p_i = -(0.5\ln 0.5 + 0.3\ln 0.3 + 0.2\ln 0.2) = 0.347 + 0.361 + 0.322 = 1.030
$$

Pielou's evenness divides by the maximum possible, $\ln 3 = 1.099$: $J = 0.937$. **Clonality** $= 1 - J = 0.063$.

{{< figure src="images/guide/g10_diversity.png" caption="**Fig. 10.2 | Clonal expansion lowers repertoire evenness.** Two simulated repertoires of 5,000 cells each. **a**, Clone frequency against clone rank; in the oligoclonal repertoire (red), ten expanded clones hold 60% of cells. **b**, Shannon entropy (divided by 10), Pielou evenness and clonality (1 − evenness) of each repertoire. Data are simulated." >}}

A tumour-infiltrating repertoire dominated by a few expanded clones has high clonality (0.34 in the simulated oligoclonal sample of Fig. 10.2b, against 0.04 for the polyclonal one). Diversity estimates depend on sampling depth, so compare samples after downsampling to the same number of cells or reads.

> **Worked example: how many clonotypes were missed?** A sample shows 800 clonotypes, of which 500 were seen once ($f_1$) and 100 twice ($f_2$). The Chao1 estimate of total richness is $S_{\text{obs}} + f_1^2/(2 f_2) = 800 + 250{,}000/200 = 2{,}050$. Many singletons relative to doubletons means the sample is far from saturated.

### 1.4 Worked example: deconvolution

Bulk expression is a mixture of cell-type profiles. Two genes and two cell types:

| | T cell | B cell | Bulk sample |
|---|---|---|---|
| Gene X | 100 | 10 | 64 |
| Gene Y | 20 | 200 | 92 |

Solve $100 f_T + 10 f_B = 64$ and $20 f_T + 200 f_B = 92$. From the first, $f_T = 0.64 - 0.1 f_B$; substituting, $12.8 + 198 f_B = 92$, so $f_B = 0.40$ and $f_T = 0.60$. Real methods solve the same system over hundreds of marker genes with non-negativity constraints (non-negative least squares, or support-vector regression in CIBERSORT). It is the same algebra as methylation-based deconvolution in [chapter 7](../dna-methylation/).

### 1.5 From mutation to neoantigen

{{< figure src="images/guide/g10_neoantigen.jpg" caption="**Fig. 10.3 | From somatic mutation to T-cell recognition.** A somatic mutation changes a protein, which the proteasome degrades into peptides. HLA class I presents a mutant peptide on the tumour-cell surface, where the T-cell receptor of a CD8<sup>+</sup> T cell can recognise it." >}}

> **Worked example: how many peptides per mutation?** A missense mutation can sit at any position of an overlapping peptide, so it creates 8 eight-mers, 9 nine-mers, 10 ten-mers and 11 eleven-mers: 38 mutant peptides. With six class I alleles (two each of HLA-A, -B, -C), that is $38 \times 6 = 228$ binding predictions for one mutation. A tumour with 200 expressed missense mutations generates about 45,000 predictions, of which typically a small fraction pass a strong-binder cut-off.

**Agretopicity** compares the mutant peptide with its wild-type version: if the wild-type binds with IC50 2,000 nM and the mutant with 50 nM, the ratio is 40, and T cells are less likely to have been made tolerant to it in the thymus.

### 1.6 Public datasets for practice

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| MIRA / ImmuneCODE SARS-CoV-2 TCRβ | DOI 10.21417/ADPT2020COVID (resolves to the Adaptive Biotechnologies `covid-2020` data page); a per-epitope subset ships inside the `tcrdist3` 0.3 Python package | TCRβ sequences from T cells that responded to defined SARS-CoV-2 peptides, with V/J genes, donor HLA type and the epitope | The subset used below: 102 rows, about 60 kB | TCR clustering and specificity groups |
| Emerson et al. 2017 healthy-donor repertoires | DOI 10.21417/B7001Z (immuneACCESS; paper [Emerson et al. 2017](https://doi.org/10.1038/ng.3822)) | Deep TCRβ repertoires of several hundred healthy adults with HLA typing and CMV serostatus | Gigabytes in total; download per sample | Diversity, overlap, HLA effects on repertoires |
| VDJdb | `vdjdb.com` (TSV export from the site or from the project's release page) | Curated TCR sequences with known peptide and HLA | Tens of MB | Labelled TCR–epitope pairs, background for specificity models |
| IEDB T-cell assays | `https://www.iedb.org/downloader.php?file_name=doc/tcell_full_v3.zip` | Assay-level T-cell epitope records, all species | 45 MB zip, 1.4 GB CSV (checked December 2026) | Epitope and HLA restriction lookups |
| Racle et al. lymph-node RNA-seq | GEO GSE93722 | Bulk RNA-seq of lymph nodes from 4 melanoma patients (RSEM outputs) | 4.5 MB tar | Immune deconvolution |
| 1000 Genomes 30x, NA12878 | ENA run ERR3239334 (listed in the project's `1000G_2504_high_coverage.sequence.index`) | Illumina NovaSeq whole genome, 113.7 Gbases, CRAM against GRCh38 | CRAM of tens of GB; slice the MHC remotely | HLA typing from a public sample |

## 2. Intermediate: tools

{{< figure src="images/guide/g10_pipeline.png" caption="**Fig. 10.4 | A neoantigen prediction pipeline.** Somatic variants called from tumour and normal DNA (Mutect2, Strelka2) give mutant peptides (8–11-mers for class I). HLA alleles are typed from DNA or RNA (OptiType, HLA-HD), and binding or presentation is predicted for each peptide–allele pair (NetMHCpan-4.1; %Rank < 0.5 for strong binders). Tumour RNA-seq adds expression and allele-specific evidence. Candidates are filtered by expression, clonality (cancer cell fraction), agretopicity and stability before ranking (pVACtools). Schematic." >}}

| Task | Tools | Benchmark or standard |
|---|---|---|
| Repertoire assembly | MiXCR ([Bolotin et al. 2015](https://doi.org/10.1038/nmeth.3364)); TRUST4 from RNA-seq ([Song et al. 2021](https://doi.org/10.1038/s41592-021-01142-2)); Immcantation for BCRs | AIRR Community standards ([Rubelt et al. 2017](https://doi.org/10.1038/ni.3873)) |
| Single-cell TCR + RNA | Cell Ranger VDJ, then scirpy ([Sturm et al. 2020](https://doi.org/10.1093/bioinformatics/btaa611)) | Clonotype defined by both chains |
| Specificity groups | TCRdist ([Dash et al. 2017](https://doi.org/10.1038/nature22383)), GLIPH2 ([Huang et al. 2020](https://doi.org/10.1038/s41587-020-0505-4)) | — |
| HLA typing | OptiType ([Szolek et al. 2014](https://doi.org/10.1093/bioinformatics/btu548)), HLA\*LA ([Dilthey et al. 2019](https://doi.org/10.1093/bioinformatics/btz235)), arcasHLA from RNA ([Orenbuch et al. 2020](https://doi.org/10.1093/bioinformatics/btz474)), HLA-HD | [Claeys et al. 2023](https://doi.org/10.1186/s12864-023-09351-z) |
| Peptide–HLA binding | NetMHCpan-4.1 and NetMHCIIpan-4.0 ([Reynisson et al. 2020](https://doi.org/10.1093/nar/gkaa379)) | Class I strong binder %Rank < 0.5, weak < 2 |
| Neoantigen pipeline | pVACtools ([Hundal et al. 2020](https://doi.org/10.1158/2326-6066.CIR-19-0401)) | TESLA ([Wells et al. 2020](https://doi.org/10.1016/j.cell.2020.09.015)) |
| HLA loss in tumours | LOHHLA ([McGranahan et al. 2017](https://doi.org/10.1016/j.cell.2017.10.001)) | — |
| Immune deconvolution | CIBERSORTx ([Newman et al. 2019](https://doi.org/10.1038/s41587-019-0114-2)), quanTIseq ([Finotello et al. 2019](https://doi.org/10.1186/s13073-019-0638-6)), BayesPrism ([Chu et al. 2022](https://doi.org/10.1038/s43018-022-00356-3)) | [Sturm et al. 2019](https://doi.org/10.1093/bioinformatics/btz363) |

In the HLA typing benchmark of [Claeys et al. 2023](https://doi.org/10.1186/s12864-023-09351-z), OptiType was most accurate for class I and HLA-HD and HLA\*LA for class II; a consensus of several tools beat any single one.

**Why %Rank and not IC50.** Alleles differ in how strongly they bind peptides in general, so a fixed IC50 cut-off (such as 500 nM) selects many peptides for some alleles and few for others. %Rank compares a peptide's score with random natural peptides for the same allele and is comparable across alleles.

**Pitfalls.** Typing from tumour DNA can miss an allele lost in the tumour (type from the normal); RNA-based typing fails for unexpressed alleles; clonotypes defined by CDR3 amino acids alone merge distinct clones, and those defined by one chain merge cells that share a β chain but differ in α.

### 2.1 Try it on real data

Three short analyses on public data, from raw file to the chapter's outputs: TCR specificity clustering (run), immune deconvolution of bulk RNA-seq (not executed here) and HLA typing (not executed here). Assumed machine: 8 cores, 32 GB.

**A. TCRβ clustering with tcrdist3 on MIRA epitope-specific TCRs.** Dataset: the epitope NQKLIANQF file shipped in the `tcrdist3` 0.3 wheel (a subset of MIRA, DOI 10.21417/ADPT2020COVID). Install with `pip install tcrdist3` (Python 3.10 or later assumed; the run below used 3.13). Runtime a few seconds for 71 clones.

```python
import warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from pathlib import Path
import tcrdist
from tcrdist.repertoire import TCRrep

d = Path(tcrdist.__file__).parent / "data/covid19"
cols = ["subject", "cdr3_b_aa", "v_b_gene", "j_b_gene"]
spec = pd.read_csv(d / "mira_epitope_133_102_NQKLIANQF.tcrdist3.csv")
spec = spec[spec.cell_type == "PBMC"].dropna(subset=cols)[cols].drop_duplicates()
bkg = (pd.read_csv(d / "m60_bkgd_test_input.csv").assign(subject="bkg")
         .dropna(subset=cols)[cols].drop_duplicates())   # background set shipped with the package

def nn_frac(df, radius=50):
    tr = TCRrep(cell_df=df.assign(count=1), organism="human", chains=["beta"],
                db_file="alphabeta_gammadelta_db.tsv", compute_distances=True)
    D = tr.pw_beta.astype(float); np.fill_diagonal(D, np.inf)
    return (D.min(axis=1) <= radius).mean(), len(D)   # share of TCRs with a neighbour

print("epitope-specific", nn_frac(spec))
for seed in (1, 2, 3):
    print("background      ", nn_frac(bkg.sample(len(spec), random_state=seed)))
```

Sanity check. In the run (December 2026), 70% of the 71 epitope-specific clones had another clone within a TCRdist of 50, against 10–18% for three random background samples of the same size (the exact background figures depend on the seed). That gap is the signal that clustering exploits; a background-like sample showing 70% would point to an error in the input. The radius of 50 is illustrative: choose it by comparing against a background, as in section 3.1.

**B. Immune deconvolution of GSE93722 with quanTIseq.**

```bash
wget https://ftp.ncbi.nlm.nih.gov/geo/series/GSE93nnn/GSE93722/suppl/GSE93722_RAW.tar
tar xf GSE93722_RAW.tar          # four *.genes.results.txt.gz files (RSEM, Ensembl gene IDs)
```

```r
# not executed here; needs immunedeconv (install from its GitHub repository) and org.Hs.eg.db
library(immunedeconv); library(org.Hs.eg.db)
files <- list.files(".", pattern = "genes.results.txt.gz$")
tpm <- do.call(cbind, lapply(files, function(f) {
  x <- read.delim(f); setNames(x$TPM, x$gene_id) }))
colnames(tpm) <- sub("\\..*", "", sub("^GSM[0-9]+_", "", files))   # LAU125, LAU355, ...
sym <- mapIds(org.Hs.eg.db, rownames(tpm), "SYMBOL", "ENSEMBL")
tpm <- rowsum(tpm[!is.na(sym), ], sym[!is.na(sym)])      # sum Ensembl IDs per symbol
res <- deconvolute(as.data.frame(tpm), method = "quantiseq", tumor = TRUE)
print(res)
colSums(res[, -1])                                       # should be close to 1
```

Sanity check: quanTIseq fractions sum to about 1 in every sample (the remainder is an uncharacterised-cell fraction), and the four lymph nodes should be dominated by lymphocytes (T and B cells), not by neutrophils or macrophages. The sample names (LAU125, LAU355, LAU1255, LAU1314) come from the GEO file names.

**C. HLA typing with OptiType from a public genome.** Slice the MHC region (chr6:28–34 Mb) of NA12878 from the remote CRAM, convert to paired FASTQ and type. The CRAM is fetched region by region; samtools resolves the reference sequences from the EBI reference registry by checksum (needs internet). The slice is a few hundred MB and OptiType takes a few minutes.

```bash
U=https://ftp.sra.ebi.ac.uk/vol1/run/ERR323/ERR3239334/NA12878.final.cram
samtools view -b -X $U $U.crai chr6:28000000-34000000 \
  | samtools sort -n -@ 4 - \
  | samtools fastq -1 NA12878_1.fq -2 NA12878_2.fq -0 /dev/null -s /dev/null -n -
OptiTypePipeline.py -i NA12878_1.fq NA12878_2.fq --dna -v -o optitype -p NA12878
```

Sanity check: `optitype/*/NA12878_result.tsv` has one row with six alleles (A1, A2, B1, B2, C1, C2) at two-field resolution; a homozygous locus repeats the same allele. Compare against an independent typing of the same sample (for example from the benchmark of [Claeys et al. 2023](https://doi.org/10.1186/s12864-023-09351-z)) before trusting it. Slicing only the MHC region can drop reads that map elsewhere, so a locus with low read support deserves a re-run on the full BAM.

## 3. Advanced

- **Class II is the weak point.** Accuracy is lowest for DRB1, DQA1 and DQB1 across benchmarks, because of paralogous genes (DRB3/4/5) and incomplete reference alleles. Long reads and graph-based HLA references are the fix.
- **Binding is not immunogenicity.** TESLA pooled predictions from many groups and validated them experimentally: binding affinity alone predicted poorly; presentation likelihood, peptide abundance and binding stability added most.
- **Tumours escape by losing HLA.** Loss of heterozygosity at HLA is common in lung cancer ([McGranahan et al. 2017](https://doi.org/10.1016/j.cell.2017.10.001)); a neoantigen predicted for a lost allele will not be presented. Check HLA copy number before ranking.
- **Deconvolution depends on the reference.** Accuracy changes as much with the signature matrix (which cell types, which tissue, which platform) as with the algorithm. Single-cell references from the same tissue help, and BayesPrism models tumour-specific expression explicitly.

### 3.1 TCR specificity prediction and its limits

The task: given a TCR (CDR3β, ideally also CDR3α, V/J genes) and a peptide–HLA complex, predict binding. Two regimes must be kept apart.

- **Seen epitopes.** The peptide–HLA appeared in the training data with many TCRs. Models reach useful accuracy here, because they mostly learn the motif shared by the known binders of that epitope.
- **Unseen epitopes.** The peptide–HLA never appeared in training. This is what a neoantigen or a new pathogen needs, and it is where models fail. The IMMREP23 challenge (53 teams, 398 submissions) found that most methods were close to random on unseen peptides, and also showed how test-set construction can leak information through biased negatives ([Nielsen et al. 2024](https://doi.org/10.1016/j.immuno.2024.100045); the earlier IMMREP22: [Meysman et al. 2023](https://doi.org/10.1016/j.immuno.2023.100024)). A 2025 assessment of 50 models on 21 datasets with 762 epitopes agreed: all struggled to generalise to unseen epitopes, and the choice of negative TCRs (for example, repertoires from healthy donors instead of non-binders for the same epitope) changed accuracy a lot ([Lu et al. 2025](https://doi.org/10.1038/s41592-025-02910-0)). A benchmark of 21 pre-trained models also found failure for less frequently observed epitopes ([Drost et al. 2025](https://doi.org/10.1016/j.xgen.2025.100946)); a perspective on the underlying data limits: [Hudson et al. 2023](https://doi.org/10.1038/s41577-023-00835-3).

Why it is hard: the CDR3 is one of six loops contacting the peptide–HLA; the same TCR can bind several peptides and one peptide is recognised by many different TCRs (degenerate recognition); public databases hold only a few hundred well-sampled epitopes, heavily biased to viral peptides and a few HLA alleles. **Practical rule:** treat a TCR–epitope score as a hypothesis for epitopes with abundant training data, and never as a ranking for a new neoantigen without a functional assay (tetramer, activation, ELISpot).

**Clustering in practice.** Unsupervised methods group TCRs that probably share a specificity without needing a labelled model.

- **TCRdist** computes a distance as a weighted sum of mismatch scores (a BLOSUM-derived substitution matrix) across the CDR1, CDR2, CDR2.5 and CDR3 loops, with extra weight on CDR3 ([Dash et al. 2017](https://doi.org/10.1038/nature22383)). tcrdist3 adds "meta-clonotypes", a centre plus a radius, which make public specificity groups usable for biomarker discovery ([Mayer-Blackwell et al. 2021](https://doi.org/10.7554/eLife.68605)).
- **GLIPH2** clusters CDR3β sequences that share an enriched local motif or differ by at most one amino acid at the same length, then tests each cluster for enrichment against a naive reference, expansion, shared V gene and HLA bias ([Huang et al. 2020](https://doi.org/10.1038/s41587-020-0505-4)).
- A 2025 benchmark on 190,670 human TCRs with known specificity for 2,313 epitopes found GLIPH2, ClusTCR and TCRMatch gave the purest clusters but retained fewer TCRs; DeepTCR retained and detected the most antigen-specific TCRs; GIANA and iSMART made smaller, antigen-specific clusters ([Jouannet et al. 2025](https://doi.org/10.1093/nargab/lqaf150)). Choose by the cost of errors: a purer, smaller cluster set for biomarker panels, a larger one for hypothesis generation.
- **Pitfalls.** Clusters are driven by generation probability: public, easy-to-make CDR3s cluster by chance, so always compare against a background of unrelated repertoires or against model probabilities (OLGA, [Sethna et al. 2019](https://doi.org/10.1093/bioinformatics/btz035); IGoR, [Marcou et al. 2018](https://doi.org/10.1038/s41467-018-02832-w)). A cluster is a candidate specificity group, not an identified epitope.

### 3.2 HLA typing from long reads and graph references; expression and LOH

- **Why short reads struggle.** HLA alleles differ by a few SNPs spread over 3–5 kb, and the genes have paralogues and pseudogenes, so a short read often fits several alleles and the phase between exons is lost. Typing at three or four fields therefore needs either a population-aware reference or phasing.
- **Graph references.** HLA\*LA maps reads onto a graph of known HLA haplotypes and chooses the best pair of paths, which keeps exons in phase and copes with alleles missing from a linear reference ([Dilthey et al. 2019](https://doi.org/10.1093/bioinformatics/btz235)).
- **Long reads.** A single 5–10 kb read can span a whole class I gene, so phase, introns and novel alleles come from one read. Targeted nanopore sequencing of RNA has been used to type 12 classical HLA genes ([Johansson et al. 2021](https://doi.org/10.3389/fgene.2021.635601)); amplicon or hybrid-capture long reads for DNA typing follow the same logic. The limit is the higher raw error rate of ONT: errors at a diagnostic SNP create false alleles, so require consensus from several reads per haplotype and validate against a reference typing.
- **Expression and LOH.** Typing does not tell you whether the allele is expressed. In tumours the HLA type must be combined with (i) allele-specific copy number (LOH, from LOHHLA; [McGranahan et al. 2017](https://doi.org/10.1016/j.cell.2017.10.001)) and (ii) allele-specific expression from RNA. Loss of expression of specific HLA-I alleles occurs across TCGA tumour types and, in basal-like pancreatic cancer, was associated with shorter survival; arcasHLA-quant estimates it from RNA and exome data ([Filip et al. 2023](https://doi.org/10.1186/s13073-023-01154-x)). A neoantigen presented by an allele that the tumour has lost or silenced is useless.

### 3.3 Pharmacogenomic HLA associations in Southeast Asia

HLA genotypes predict severe cutaneous adverse reactions (SCARs), the best-established clinical use of immunogenomics.

- **HLA-B\*15:02 and carbamazepine.** The association with Stevens–Johnson syndrome (SJS) and toxic epidermal necrolysis (TEN) was first shown in Han Chinese ([Chung et al. 2004](https://doi.org/10.1038/428486a)). A retrospective case–control study of 37 carbamazepine-treated patients in southern Vietnam found HLA-B\*15:02 raised the risk of SJS 12.5-fold (p = 0.017) with no effect on mild cutaneous reactions, and reported a number needed to test of two and a number needed to genotype of nine ([Nguyen et al. 2023](https://doi.org/10.3389/fphar.2023.1217516)). Treat that odds ratio with caution: 37 patients from one region, retrospective, so the confidence interval is wide; the authors themselves call for cost-effectiveness studies, and they add a meta-analysis of Vietnamese studies to validate the result. The variant is common in the region, so its frequency, not just its odds ratio, sets the screening benefit.
- **HLA-B\*58:01 and allopurinol.** A living systematic review of 24 case–control studies with 13,719 patients gave a pooled odds ratio of 117.6 (95% CI 70.3–196.8) for allopurinol SCARs, and a carrier prevalence of 12.9% in South and Southeast Asian populations against 2.3% in White populations in Europe ([Pham et al. 2025](https://doi.org/10.1038/s41598-025-16062-w)). Pre-treatment genotyping reduced allopurinol hypersensitivity in a national prospective cohort in Taiwan ([Ko et al. 2015](https://doi.org/10.1136/bmj.h4848)); for Asian-wide clinical use see [Sukasem et al. 2016](https://doi.org/10.3389/fphar.2016.00186).
- **Why a strong odds ratio is not enough.** Penetrance is low (most carriers never react), so a test has high negative predictive value but low positive predictive value, the same arithmetic as the PPV example in [chapter 9](../cancer-genomics/#38-worked-example-ppv-and-npv-of-a-multi-cancer-early-detection-test). The decision to screen depends on carrier frequency, the cost of testing and the availability of an alternative drug.

### 3.4 Repertoire statistics: rarefaction, Hill numbers and overlap

A repertoire is an abundance vector $(n_1,\dots,n_S)$ of clone counts summing to $N$. Three tools turn it into comparable numbers.

**Hill numbers** of order $q$, with $p_i = n_i/N$:

$$
{}^{q}D = \Big(\sum_i p_i^{\,q}\Big)^{1/(1-q)} ,
$$

the "effective number of equally abundant clones". $q=0$ is richness (counts every clone), $q=1$ is $\exp(H)$, the exponential of Shannon entropy, and $q=2$ is the inverse Simpson index $1/\sum p_i^2$, which is dominated by the largest clones. Reporting several orders at once (a diversity profile) shows rank changes that a single index hides ([Greiff et al. 2015](https://doi.org/10.1186/s13073-015-0169-8) used such profiles to separate immune states).

**Rarefaction** computes the expected richness in a random subsample of $m$ cells:

$$
E[S_m] = \sum_{i=1}^{S}\Big[1 - \binom{N-n_i}{m}\Big/\binom{N}{m}\Big].
$$

It answers "what would this sample show at the depth of the smaller one?", and avoids the depth artefact noted in section 1.3.

**Morisita–Horn overlap** between samples $X$ and $Y$ compares abundances of shared clones:

$$
C_{MH} = \frac{2\sum_i p_{X,i}\,p_{Y,i}}{\sum_i p_{X,i}^2 + \sum_i p_{Y,i}^2}.
$$

It is 0 for no shared clones and 1 for identical frequencies, and it weights big clones heavily, unlike Jaccard (shared clones divided by clones in either sample), which counts a singleton the same as the dominant clone.

> **Worked example: two repertoires of 100 cells.** Sample A has clones of 50, 30 and 20 cells. Sample C has one clone of 70 cells and ten clones of 3 cells.
>
> | | A | C |
> |---|---|---|
> | $q=0$ | 3 | 11 |
> | $q=1$ | $\exp(1.030) = 2.80$ | $\exp(1.302) = 3.68$ |
> | $q=2$ | $1/(0.25+0.09+0.04) = 2.63$ | $1/(0.49 + 10 \times 0.0009) = 2.00$ |
>
> C has more clones at $q=0$ and $q=1$, but at $q=2$ it is less diverse than A, because the 70-cell clone dominates. The ranking flips with $q$, so one number would mislead. Rarefying to 10 cells gives expected richness 2.88 for A and 3.73 for C; at 20 cells it is 2.99 and 5.92. A is nearly saturated at 3 clones, and C keeps rising towards 11 as more cells are drawn: C's low-abundance tail is the part that depends on depth.

> **Worked example: overlap.** Four clone types seen in two samples. $X = (50, 30, 20, 0)$ and $Y = (10, 0, 40, 50)$ cells, so $p_X = (0.5, 0.3, 0.2, 0)$ and $p_Y = (0.1, 0, 0.4, 0.5)$. Cross term: $\sum p_X p_Y = 0.05 + 0 + 0.08 + 0 = 0.13$. Squares: $\sum p_X^2 = 0.38$ and $\sum p_Y^2 = 0.42$. So $C_{MH} = 2 \times 0.13/(0.38 + 0.42) = 0.325$. Jaccard counts the 2 shared of 4 clones, 0.50. The two indices differ because only a minor share of Y's cells belongs to clones also found in X, and Morisita–Horn sees that.

Always rarefy (or use coverage-based methods) before comparing overlap, because deeper samples share more rare clones by chance.

### 3.5 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Generative V(D)J model (probabilistic recombination) | Segment choice, trimming and insertions are independent random events | Generation probability of a CDR3, public vs. private clones, background for clustering | OLGA, IGoR | Needs a reference trained on non-productive sequences; excludes selection |
| Distance-based clustering (BLOSUM-weighted CDR distances) | Similar CDRs share specificity | Specificity groups, meta-clonotypes | TCRdist, tcrdist3, ClusTCR | Radius choice; false clusters from high-Pgen sequences |
| Motif enrichment with Fisher's exact test | A shared motif over-represented against a reference marks one specificity | Antigen-associated clusters | GLIPH2 | Reference choice; HLA effects confound |
| Neural nets on peptide–HLA | Binding rules transfer between peptides of one allele | Class I/II binding and presentation | NetMHCpan-4.1, NetMHCIIpan-4.0 | Binding is not immunogenicity |
| Deep sequence models of TCR–peptide pairs | Training epitopes cover the test space | TCR specificity for seen epitopes | ERGO-II, TITAN, many others | Near random on unseen epitopes (IMMREP23) |
| Non-negative or SVR deconvolution | Bulk = non-negative sum of cell-type profiles | Immune cell fractions | CIBERSORTx, quanTIseq | Depends on the signature matrix |
| Bayesian deconvolution | Cell-type reference plus tumour-specific expression | Tumour bulk RNA with scRNA reference | BayesPrism | Needs a matched single-cell reference |
| Attribute bagging (ensemble of classifiers over SNPs) | HLA alleles are tagged by nearby SNPs | HLA imputation from arrays | HIBAG | Needs an ancestry-matched reference panel |
| Hill-number and Chao estimators | Sampling is multinomial; unseen clones inferred from singletons and doubletons | Diversity, rarefaction, richness | Chao1, iNEXT, immunarch | Rare-clone estimates are unstable at low depth |

**Which to choose.** For a new neoantigen use binding or presentation predictors to shortlist peptides and an assay to test T-cell response, not a TCR–epitope model. For TCR specificity clusters use distance clustering with a Pgen-aware background. For diversity use Hill numbers at $q=0,1,2$ on rarefied data, plus an estimator such as Chao1 for richness. For deconvolution pick the method whose reference matches your tissue.

### 3.6 Code: diversity, rarefaction and overlap

The formulas of section 3.4 in NumPy and SciPy. This runs as is and reproduces the worked examples (A = 50, 30, 20 cells; C = one clone of 70 and ten of 3).

```python
import numpy as np
from scipy.special import comb

def hill(n, q):
    p = np.asarray(n, float) / np.sum(n); p = p[p > 0]
    return np.exp(-(p * np.log(p)).sum()) if q == 1 else (p ** q).sum() ** (1 / (1 - q))

def rarefy(n, m):                      # expected richness in a subsample of m cells
    n = np.asarray(n); N = n.sum()
    return (1 - comb(N - n, m) / comb(N, m)).sum()

def morisita_horn(x, y):
    px, py = np.asarray(x, float) / sum(x), np.asarray(y, float) / sum(y)
    return 2 * (px * py).sum() / ((px ** 2).sum() + (py ** 2).sum())

def chao1(n):
    n = np.asarray(n); f1, f2 = (n == 1).sum(), (n == 2).sum()
    return (n > 0).sum() + f1 ** 2 / (2 * f2)

A, C = [50, 30, 20], [70] + [3] * 10
print([(q, round(hill(A, q), 2), round(hill(C, q), 2)) for q in (0, 1, 2)])
print(round(rarefy(A, 10), 3), round(rarefy(C, 10), 3))
print(round(morisita_horn([50, 30, 20, 0], [10, 0, 40, 50]), 3))
print(chao1([1] * 500 + [2] * 100 + [5] * 200))
```

Output (run, December 2026): Hill numbers 3.0/11.0, 2.8/3.68 and 2.63/2.0 for $q = 0, 1, 2$ (the ranking flips at $q = 2$); rarefied richness at 10 cells 2.881 for A and 3.735 for C; Morisita–Horn 0.325; Chao1 2050.0 for 500 singletons, 100 doubletons and 200 larger clones (the example of section 1.3). For real repertoires the immunarch or iNEXT packages do the same with confidence intervals.

### 3.7 Code: neoantigen candidates with pVACseq

Two pieces: enumerate the mutant peptides (reproducing the count of section 1.5), then run pVACseq on a VEP-annotated VCF.

```python
def mutant_peptides(protein, pos, lengths=(8, 9, 10, 11)):   # pos is 0-based
    out = set()
    for L in lengths:
        for s in range(pos - L + 1, pos + 1):
            if s >= 0 and s + L <= len(protein):
                out.add(protein[s:s + L])
    return out

protein = "M" + "ACDEFGHIKLMNPQRSTVWY" * 3      # a toy 61-residue protein
n = len(mutant_peptides(protein, 30))
print(n, n * 6)                                  # 38 peptides, 228 peptide-allele pairs
```

```bash
# not executed here; requires VEP with the Frameshift and Wildtype plugins, pVACtools
# and a NetMHCpan installation or the IEDB tools (see the pVACtools documentation)
vep --input_file somatic.vcf --output_file somatic.vep.vcf --format vcf --vcf \
    --symbol --terms SO --tsl --hgvs --fasta GRCh38.fa --offline --cache \
    --plugin Frameshift --plugin Wildtype
pvacseq run somatic.vep.vcf TUMOR_SAMPLE "HLA-A*02:01,HLA-A*24:02,HLA-B*07:02,HLA-B*15:02,HLA-C*07:02,HLA-C*08:01" \
    NetMHCpan pvacseq_out -e1 8,9,10,11 -t 8 --normal-sample-name NORMAL_SAMPLE
```

The first block returns 38 peptides and 228 pairs, matching the worked example. In the pVACseq command the allele list must be the patient's own typing (section 2.1 C, from the normal sample), and the VCF needs tumour RNA coverage fields added (`vcf-expression-annotator`) if expression filtering is wanted. Check `pvacseq run --help` for the algorithm names accepted by your version; the HLA alleles above are placeholders, not a recommendation.

### 3.8 Code: deconvolution as non-negative least squares

The two-gene example of section 1.4 solved the way CIBERSORT-style methods do, with the non-negativity constraint (SciPy). It runs as is.

```python
import numpy as np
from scipy.optimize import nnls

S = np.array([[100, 10],      # gene X: T cell, B cell
              [20, 200]], float)   # gene Y
bulk = np.array([64, 92], float)
f, resid = nnls(S, bulk)
print(f.round(3), round(resid, 6))   # [0.6 0.4] 0.0
```

The solution is $f_T = 0.6$, $f_B = 0.4$ with zero residual, as derived by hand. With hundreds of genes the residual is no longer zero and the signature matrix dominates accuracy: change a row of `S` by 20% and watch the fractions move.

## 4. Future directions (2024–2026)

- Paired single-cell TCR + RNA atlases linking clonotype to cell state across diseases.
- Predicting which TCR binds which peptide–HLA: models still do little better than chance on epitopes not seen in training.
- Presentation models trained on immunopeptidomics (mass spectrometry of HLA-bound peptides).
- KIR and HLA haplotypes fully resolved by T2T assemblies and pangenome graphs.

### 4.1 Research directions

- Benchmarks that hold out entire epitopes and HLA alleles, with leakage-free negatives, so that "unseen-epitope" performance means what it says ([Nielsen et al. 2024](https://doi.org/10.1016/j.immuno.2024.100045); [Lu et al. 2025](https://doi.org/10.1038/s41592-025-02910-0)).
- Allele-specific HLA expression and copy number as routine inputs to neoantigen ranking ([Filip et al. 2023](https://doi.org/10.1186/s13073-023-01154-x)).
- Long-read HLA and KIR typing at three or four fields, with phased haplotypes in diverse Asian populations.
- Generation-probability-aware clustering, so that public sequences are not mistaken for antigen-specific groups.

### 4.2 Applications

- **Drug safety.** Pre-prescription HLA-B\*15:02 (carbamazepine) and HLA-B\*58:01 (allopurinol) genotyping in Southeast Asian populations (section 3.3). In Vietnam, a southern case–control study supports the carbamazepine association but is small ([Nguyen et al. 2023](https://doi.org/10.3389/fphar.2023.1217516)), and a meta-analysis that also searched Vietnamese-language articles supports the allopurinol association ([Pham et al. 2025](https://doi.org/10.1038/s41598-025-16062-w)).
- **Cancer immunotherapy.** Neoantigen selection for vaccines and cell therapy, with HLA LOH and expression filters; TCR clonality and clone tracking as response biomarkers.
- **Infection and vaccination.** Public TCR clusters (meta-clonotypes) as repertoire biomarkers of exposure ([Mayer-Blackwell et al. 2021](https://doi.org/10.7554/eLife.68605)).

## 5. Bridge to statistical genetics

HLA alleles can be imputed from SNP arrays (HIBAG, [Zheng et al. 2014](https://doi.org/10.1038/tpj.2013.18)), but accuracy depends on an ancestry-matched reference; VN1K reports better HLA imputation for Vietnamese samples with a Vietnamese panel (see [genetic variation](../genetic-variation/#38-asian-and-vietnamese-reference-data)). The clinical stakes are concrete in Southeast Asia: HLA-B\*15:02 is strongly associated with carbamazepine-induced Stevens–Johnson syndrome and toxic epidermal necrolysis ([Chung et al. 2004](https://doi.org/10.1038/428486a)) and is common in the region.

## 6. Exercises

<details>
<summary>1. A repertoire of 10,000 cells has one clone at 40% and the remaining 60% spread evenly over 2,000 clones. Is clonality high or low, and why does depth matter here?</summary>

Clonality is high: one clone holds a large share, so evenness is far below 1. Depth matters because the number of rare clones you observe, and therefore the maximum entropy $\ln S$, grows with sampling; compare samples only after downsampling to equal cell counts.
</details>

<details>
<summary>2. Why is %Rank preferred to a fixed IC50 threshold when comparing peptides across HLA alleles?</summary>

Alleles differ in their overall binding strength, so one fixed affinity cut-off selects many peptides for some alleles and almost none for others. %Rank normalises each peptide against random natural peptides for the same allele.
</details>

<details>
<summary>3. A patient's tumour has lost one HLA-A allele. What does this change in a neoantigen report?</summary>

Candidates predicted only for the lost allele cannot be presented and should be dropped or down-ranked; HLA copy number should be checked before ranking.
</details>

<details>
<summary>4. Compute Hill numbers <i>q</i>=0,1,2 for a repertoire of three clones with 60, 30 and 10 cells. Which one is most sensitive to the largest clone?</summary>

Proportions 0.6, 0.3, 0.1. $q=0$: 3. $q=1$: $H = -(0.6\ln 0.6 + 0.3\ln 0.3 + 0.1\ln 0.1) = 0.3065 + 0.3612 + 0.2303 = 0.898$, so $\exp(H) = 2.45$. $q=2$: $1/(0.36 + 0.09 + 0.01) = 1/0.46 = 2.17$. The $q=2$ value falls fastest as the largest clone grows, because squaring weights it most.
</details>

<details>
<summary>5. Two samples have <i>p</i><sub>X</sub> = (0.5, 0, 0.5) and <i>p</i><sub>Y</sub> = (0.5, 0.5, 0) over three clone types. Compute the Morisita–Horn overlap and the Jaccard overlap.</summary>

Cross term: $0.5 \times 0.5 = 0.25$. $\sum p_X^2 = 0.5$ and $\sum p_Y^2 = 0.5$. $C_{MH} = 2 \times 0.25/(0.5 + 0.5) = 0.5$. Jaccard: 1 shared clone out of 3, so 0.33.
</details>

<details>
<summary>6. A sample shows 500 clonotypes, with 300 singletons and 50 doubletons. Estimate total richness by Chao1, and say what could make it unreliable.</summary>

$500 + 300^2/(2 \times 50) = 500 + 900 = 1{,}400$. It is a lower bound and is unstable when the sample is far from saturated, when singletons include sequencing or PCR errors (which inflate $f_1$), or when clone sizes are very uneven.
</details>

<details>
<summary>7. A TCR–epitope model reaches high AUC on a random test split but near 0.5 on held-out epitopes. Explain, and say what you should do before using it on a new neoantigen.</summary>

A random split puts TCRs of the same epitope in training and test, so the model can score high by recognising the epitope's known motif. On held-out epitopes there is nothing to recognise and performance falls to chance, as seen in IMMREP23. For a new neoantigen use binding or presentation prediction to shortlist and confirm T-cell recognition with an assay.
</details>
