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
- **HLA genes** (class I: HLA-A, -B, -C; class II: HLA-DR, -DQ, -DP) are the most polymorphic genes in the genome. Alleles are named by field, for example HLA-B\*15:02 (allele group 15, protein 02).
- **Neoantigens** are mutated peptides presented by a patient's HLA molecules and recognised by T cells.

### 1.2 Worked example: repertoire diversity

A sample with three clones of 50, 30 and 20 cells (proportions 0.5, 0.3, 0.2).

$$
H = -\sum_i p_i \ln p_i = -(0.5\ln 0.5 + 0.3\ln 0.3 + 0.2\ln 0.2) = 0.347 + 0.361 + 0.322 = 1.030
$$

Pielou's evenness divides by the maximum possible, $\ln 3 = 1.099$: $J = 0.937$. **Clonality** $= 1 - J = 0.063$. A tumour-infiltrating repertoire dominated by a few expanded clones would have clonality near 1. Diversity estimates depend on sampling depth, so compare samples after downsampling to the same number of cells or reads.

### 1.3 Worked example: deconvolution

Bulk expression is a mixture of cell-type profiles. Two genes and two cell types:

| | T cell | B cell | Bulk sample |
|---|---|---|---|
| Gene X | 100 | 10 | 64 |
| Gene Y | 20 | 200 | 92 |

Solve $100 f_T + 10 f_B = 64$ and $20 f_T + 200 f_B = 92$. From the first, $f_T = 0.64 - 0.1 f_B$; substituting, $12.8 + 198 f_B = 92$, so $f_B = 0.40$ and $f_T = 0.60$. Real methods solve the same system over hundreds of marker genes with non-negativity constraints (non-negative least squares, or support-vector regression in CIBERSORT).

## 2. Intermediate: tools

| Task | Tools | Benchmark or standard |
|---|---|---|
| Repertoire assembly | MiXCR ([Bolotin et al. 2015](https://doi.org/10.1038/nmeth.3364)); TRUST4 from RNA-seq ([Song et al. 2021](https://doi.org/10.1038/s41592-021-01142-2)); Immcantation for BCRs | AIRR Community standards ([Rubelt et al. 2017](https://doi.org/10.1038/ni.3873)) |
| Specificity groups | TCRdist ([Dash et al. 2017](https://doi.org/10.1038/nature22383)), GLIPH2 ([Huang et al. 2020](https://doi.org/10.1038/s41587-020-0505-4)) | — |
| HLA typing | OptiType ([Szolek et al. 2014](https://doi.org/10.1093/bioinformatics/btu548)), HLA\*LA ([Dilthey et al. 2019](https://doi.org/10.1093/bioinformatics/btz235)), arcasHLA from RNA ([Orenbuch et al. 2020](https://doi.org/10.1093/bioinformatics/btz474)), HLA-HD | [Claeys et al. 2023](https://doi.org/10.1186/s12864-023-09351-z) |
| Peptide–HLA binding | NetMHCpan-4.1 ([Reynisson et al. 2020](https://doi.org/10.1093/nar/gkaa379)) | Strong binder %Rank < 0.5, weak < 2 |
| Neoantigen pipeline | pVACtools ([Hundal et al. 2020](https://doi.org/10.1158/2326-6066.CIR-19-0401)) | TESLA ([Wells et al. 2020](https://doi.org/10.1016/j.cell.2020.09.015)) |
| Immune deconvolution | CIBERSORTx ([Newman et al. 2019](https://doi.org/10.1038/s41587-019-0114-2)), quanTIseq ([Finotello et al. 2019](https://doi.org/10.1186/s13073-019-0638-6)), BayesPrism ([Chu et al. 2022](https://doi.org/10.1038/s43018-022-00356-3)) | [Sturm et al. 2019](https://doi.org/10.1093/bioinformatics/btz363) |

In the HLA typing benchmark of [Claeys et al. 2023](https://doi.org/10.1186/s12864-023-09351-z), OptiType was most accurate for class I and HLA-HD and HLA\*LA for class II; a consensus of several tools beat any single one.

## 3. Advanced

- **Class II is the weak point.** Accuracy is lowest for DRB1, DQA1 and DQB1 across benchmarks, because of paralogous genes (DRB3/4/5) and incomplete reference alleles. Long reads and graph-based HLA references are the fix.
- **Binding is not immunogenicity.** TESLA pooled predictions from many groups and validated them experimentally: binding affinity alone predicted poorly; presentation likelihood, peptide abundance and binding stability added most.
- **Deconvolution depends on the reference.** Accuracy changes as much with the signature matrix (which cell types, which tissue, which platform) as with the algorithm. Single-cell references from the same tissue help, and BayesPrism models tumour-specific expression explicitly.

## 4. Future directions (2024–2026)

- Paired single-cell TCR + RNA atlases linking clonotype to cell state across diseases.
- Predicting which TCR binds which peptide–HLA: models still do little better than chance on epitopes not seen in training.
- Presentation models trained on immunopeptidomics (mass spectrometry of HLA-bound peptides).
- KIR and HLA haplotypes fully resolved by T2T assemblies and pangenome graphs.

## 5. Bridge to statistical genetics

HLA alleles can be imputed from SNP arrays (HIBAG, [Zheng et al. 2014](https://doi.org/10.1038/tpj.2013.18)), but accuracy depends on an ancestry-matched reference; VN1K reports better HLA imputation for Vietnamese samples with a Vietnamese panel (see [genetic variation](../genetic-variation/#36-asian-and-vietnamese-reference-data)). The clinical stakes are concrete in Southeast Asia: HLA-B\*15:02 is strongly associated with carbamazepine-induced Stevens–Johnson syndrome and toxic epidermal necrolysis ([Chung et al. 2004](https://doi.org/10.1038/428486a)) and is common in the region.
