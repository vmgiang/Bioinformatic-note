---
title: "6. Exercises"
linkTitle: "Exercises"
weight: 6
math: true
---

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
