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

{{< figure src="images/guide/g10_neoantigen.jpg" caption="**Fig. 10.3 | From somatic mutation to T-cell recognition.** A somatic mutation changes a protein, which the proteasome degrades into peptides. HLA class I presents a mutant peptide on the tumour-cell surface, where the T-cell receptor of a CD8<sup>+</sup> T cell can recognise it. Created in BioRender." >}}

> **Worked example: how many peptides per mutation?** A missense mutation can sit at any position of an overlapping peptide, so it creates 8 eight-mers, 9 nine-mers, 10 ten-mers and 11 eleven-mers: 38 mutant peptides. With six class I alleles (two each of HLA-A, -B, -C), that is $38 \times 6 = 228$ binding predictions for one mutation. A tumour with 200 expressed missense mutations generates about 45,000 predictions, of which typically a small fraction pass a strong-binder cut-off.

**Agretopicity** compares the mutant peptide with its wild-type version: if the wild-type binds with IC50 2,000 nM and the mutant with 50 nM, the ratio is 40, and T cells are less likely to have been made tolerant to it in the thymus.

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

## 3. Advanced

- **Class II is the weak point.** Accuracy is lowest for DRB1, DQA1 and DQB1 across benchmarks, because of paralogous genes (DRB3/4/5) and incomplete reference alleles. Long reads and graph-based HLA references are the fix.
- **Binding is not immunogenicity.** TESLA pooled predictions from many groups and validated them experimentally: binding affinity alone predicted poorly; presentation likelihood, peptide abundance and binding stability added most.
- **Tumours escape by losing HLA.** Loss of heterozygosity at HLA is common in lung cancer ([McGranahan et al. 2017](https://doi.org/10.1016/j.cell.2017.10.001)); a neoantigen predicted for a lost allele will not be presented. Check HLA copy number before ranking.
- **Deconvolution depends on the reference.** Accuracy changes as much with the signature matrix (which cell types, which tissue, which platform) as with the algorithm. Single-cell references from the same tissue help, and BayesPrism models tumour-specific expression explicitly.

## 4. Future directions (2024–2026)

- Paired single-cell TCR + RNA atlases linking clonotype to cell state across diseases.
- Predicting which TCR binds which peptide–HLA: models still do little better than chance on epitopes not seen in training.
- Presentation models trained on immunopeptidomics (mass spectrometry of HLA-bound peptides).
- KIR and HLA haplotypes fully resolved by T2T assemblies and pangenome graphs.

## 5. Bridge to statistical genetics

HLA alleles can be imputed from SNP arrays (HIBAG, [Zheng et al. 2014](https://doi.org/10.1038/tpj.2013.18)), but accuracy depends on an ancestry-matched reference; VN1K reports better HLA imputation for Vietnamese samples with a Vietnamese panel (see [genetic variation](../genetic-variation/#39-asian-and-vietnamese-reference-data)). The clinical stakes are concrete in Southeast Asia: HLA-B\*15:02 is strongly associated with carbamazepine-induced Stevens–Johnson syndrome and toxic epidermal necrolysis ([Chung et al. 2004](https://doi.org/10.1038/428486a)) and is common in the region.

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
