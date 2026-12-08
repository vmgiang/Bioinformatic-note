---
title: "1. Beginner"
linkTitle: "Beginner"
weight: 1
math: true
---

## 1.1 What is measured

- **T- and B-cell receptors** are assembled by V(D)J recombination, so every clone carries a distinct sequence. The **CDR3** region, where the segments join, is the usual clonotype identifier. Repertoires are sequenced from targeted amplicons, from single cells (paired chains) or extracted from ordinary RNA-seq.
- **HLA genes** (class I: HLA-A, -B, -C; class II: HLA-DR, -DQ, -DP) are the most polymorphic genes in the genome. Alleles are named by field, for example HLA-B\*15:02 (allele group 15, protein 02); more fields add synonymous and non-coding differences.
- **Neoantigens** are mutated peptides presented by a patient's HLA molecules and recognised by T cells.

## 1.2 How a receptor is built

{{< figure src="images/guide/g10_vdj.png" caption="**Fig. 10.1 | V(D)J recombination at the T-cell receptor β locus.** The germline TRB locus on chromosome 7q34 (simplified) has V segments followed by two D–J–C clusters. One D segment joins one J segment (here D1 to J1.2), then one V segment joins the DJ unit (V2 to D1–J1.2); the intervening DNA is excised, and nucleotides are trimmed and randomly added (N) at each junction. The rearranged gene carries exactly one V, one D and one J. CDR3, spanning the end of V, both N regions, D and the start of J, contacts the peptide–HLA complex and serves as the clonotype identifier. TCRα (TRA) has V and J segments only. Schematic." >}}

> **Worked example: where diversity comes from.** Using round numbers for functional TRB segments (about 50 V, 2 D, 13 J), a β chain has roughly $50 \times 2 \times 13 = 1{,}300$ segment combinations; α (about 45 V and 50 J, no D) adds about 2,250, and pairing gives some 3 million $\alpha\beta$ combinations. Trimming and N additions at three junctions multiply this by many orders of magnitude, to a theoretical repertoire far larger than the roughly $10^{11}$ T cells in a person. So two people rarely share a CDR3 by chance, except for short "public" sequences that recombination makes often.

B cells add a second layer: after antigen exposure, somatic hypermutation changes the receptor further, so B-cell clones form lineage trees that can be reconstructed from their sequences.

## 1.3 Worked example: repertoire diversity

A sample with three clones of 50, 30 and 20 cells (proportions 0.5, 0.3, 0.2).

$$
H = -\sum_i p_i \ln p_i = -(0.5\ln 0.5 + 0.3\ln 0.3 + 0.2\ln 0.2) = 0.347 + 0.361 + 0.322 = 1.030
$$

Pielou's evenness divides by the maximum possible, $\ln 3 = 1.099$: $J = 0.937$. **Clonality** $= 1 - J = 0.063$.

{{< figure src="images/guide/g10_diversity.png" caption="**Fig. 10.2 | Clonal expansion lowers repertoire evenness.** Two simulated repertoires of 5,000 cells each. **a**, Clone frequency against clone rank; in the oligoclonal repertoire (red), ten expanded clones hold 60% of cells. **b**, Shannon entropy (divided by 10), Pielou evenness and clonality (1 − evenness) of each repertoire. Data are simulated." >}}

A tumour-infiltrating repertoire dominated by a few expanded clones has high clonality (0.34 in the simulated oligoclonal sample of Fig. 10.2b, against 0.04 for the polyclonal one). Diversity estimates depend on sampling depth, so compare samples after downsampling to the same number of cells or reads.

> **Worked example: how many clonotypes were missed?** A sample shows 800 clonotypes, of which 500 were seen once ($f_1$) and 100 twice ($f_2$). The Chao1 estimate of total richness is $S_{\text{obs}} + f_1^2/(2 f_2) = 800 + 250{,}000/200 = 2{,}050$. Many singletons relative to doubletons means the sample is far from saturated.

## 1.4 Worked example: deconvolution

Bulk expression is a mixture of cell-type profiles. Two genes and two cell types:

| | T cell | B cell | Bulk sample |
|---|---|---|---|
| Gene X | 100 | 10 | 64 |
| Gene Y | 20 | 200 | 92 |

Solve $100 f_T + 10 f_B = 64$ and $20 f_T + 200 f_B = 92$. From the first, $f_T = 0.64 - 0.1 f_B$; substituting, $12.8 + 198 f_B = 92$, so $f_B = 0.40$ and $f_T = 0.60$. Real methods solve the same system over hundreds of marker genes with non-negativity constraints (non-negative least squares, or support-vector regression in CIBERSORT). It is the same algebra as methylation-based deconvolution in [chapter 7](../../dna-methylation/).

## 1.5 From mutation to neoantigen

{{< figure src="images/guide/g10_neoantigen.jpg" caption="**Fig. 10.3 | From somatic mutation to T-cell recognition.** A somatic mutation changes a protein, which the proteasome degrades into peptides. HLA class I presents a mutant peptide on the tumour-cell surface, where the T-cell receptor of a CD8<sup>+</sup> T cell can recognise it." >}}

> **Worked example: how many peptides per mutation?** A missense mutation can sit at any position of an overlapping peptide, so it creates 8 eight-mers, 9 nine-mers, 10 ten-mers and 11 eleven-mers: 38 mutant peptides. With six class I alleles (two each of HLA-A, -B, -C), that is $38 \times 6 = 228$ binding predictions for one mutation. A tumour with 200 expressed missense mutations generates about 45,000 predictions, of which typically a small fraction pass a strong-binder cut-off.

**Agretopicity** compares the mutant peptide with its wild-type version: if the wild-type binds with IC50 2,000 nM and the mutant with 50 nM, the ratio is 40, and T cells are less likely to have been made tolerant to it in the thymus.

## 1.6 Public datasets for practice

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| MIRA / ImmuneCODE SARS-CoV-2 TCRβ | DOI 10.21417/ADPT2020COVID (resolves to the Adaptive Biotechnologies `covid-2020` data page); a per-epitope subset ships inside the `tcrdist3` 0.3 Python package | TCRβ sequences from T cells that responded to defined SARS-CoV-2 peptides, with V/J genes, donor HLA type and the epitope | The subset used below: 102 rows, about 60 kB | TCR clustering and specificity groups |
| Emerson et al. 2017 healthy-donor repertoires | DOI 10.21417/B7001Z (immuneACCESS; paper [Emerson et al. 2017](https://doi.org/10.1038/ng.3822)) | Deep TCRβ repertoires of several hundred healthy adults with HLA typing and CMV serostatus | Gigabytes in total; download per sample | Diversity, overlap, HLA effects on repertoires |
| VDJdb | `vdjdb.com` (TSV export from the site or from the project's release page) | Curated TCR sequences with known peptide and HLA | Tens of MB | Labelled TCR–epitope pairs, background for specificity models |
| IEDB T-cell assays | `https://www.iedb.org/downloader.php?file_name=doc/tcell_full_v3.zip` | Assay-level T-cell epitope records, all species | 45 MB zip, 1.4 GB CSV (checked December 2026) | Epitope and HLA restriction lookups |
| Racle et al. lymph-node RNA-seq | GEO GSE93722 | Bulk RNA-seq of lymph nodes from 4 melanoma patients (RSEM outputs) | 4.5 MB tar | Immune deconvolution |
| 1000 Genomes 30x, NA12878 | ENA run ERR3239334 (listed in the project's `1000G_2504_high_coverage.sequence.index`) | Illumina NovaSeq whole genome, 113.7 Gbases, CRAM against GRCh38 | CRAM of tens of GB; slice the MHC remotely | HLA typing from a public sample |
