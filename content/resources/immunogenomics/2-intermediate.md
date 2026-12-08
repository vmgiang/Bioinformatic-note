---
title: "2. Intermediate: tools"
linkTitle: "Intermediate"
weight: 2
math: true
---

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

## 2.1 Try it on real data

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
