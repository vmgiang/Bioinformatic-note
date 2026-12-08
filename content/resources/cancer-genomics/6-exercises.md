---
title: "6. Exercises"
linkTitle: "Exercises"
weight: 6
math: true
---

<details>
<summary>1. Purity 0.4, diploid region. What VAF do you expect for a clonal heterozygous mutation, and for one with CCF 0.5?</summary>

Clonal: $0.4/(0.8 + 1.2) = 0.20$. CCF 0.5: 0.10.
</details>

<details>
<summary>2. A segment has logR ≈ 0 and BAF bands at 0.25 and 0.75 in a tumour of purity 0.5. What is it?</summary>

Copy-neutral LOH: no change in total copies, but only normal cells keep both alleles, so BAF = 0.5 × 1 / 2 = 0.25 for the lost allele.
</details>

<details>
<summary>3. Why might a tumour-only panel report higher TMB for a Vietnamese patient than a tumour–normal assay would?</summary>

Rare germline variants not in the population databases used for filtering are counted as somatic. Fewer Vietnamese genomes in those databases means more such variants slip through.
</details>

<details>
<summary>4. Two subclones have CCF 0.6 and 0.5. Can they be siblings under the same clonal parent with CCF 1.0?</summary>

No: siblings must sum to at most their parent's CCF, and 0.6 + 0.5 = 1.1. One must descend from the other.
</details>

<details>
<summary>5. An MCED test has sensitivity 70.83% and specificity 99.71%. What is its PPV in a group with cancer prevalence 0.2%?</summary>

True positives $= 0.7083 \times 0.002 = 0.0014166$. False positives $= (1 - 0.9971) \times 0.998 = 0.0028942$. PPV $= 0.0014166/(0.0014166 + 0.0028942) = 0.329$, about 33%. Two out of three positives would be false.
</details>

<details>
<summary>6. A tumour-only WES run evaluates 900 microsatellite sites and flags 36 as unstable. What is the MSI score, and what two things must you know before calling the tumour MSI-high?</summary>

$36/900 = 4.0\%$. You need the assay-specific threshold, calibrated against IHC or PCR for this tumour type and capture kit, and the tumour purity, because low purity dilutes the instability signal and can turn a true MSI-high tumour into a score below the cut-off.
</details>

<details>
<summary>7. A scRNA-seq inferCNV plot shows a gain on chromosome 7 in all tumour cells, but matched WGS shows no gain. Give two explanations.</summary>

A highly expressed gene-dense region or a strong cell-state programme (for example a proliferation signature) can raise average expression along the chromosome without a copy-number change, and an unsuitable reference set (a cell type that expresses chromosome 7 genes less than the tumour's cell of origin) shifts the baseline. Checking haplotype-specific allele counts, as Numbat does, separates a true gain from an expression shift: a real gain unbalances the alleles.
</details>

<details>
<summary>8. Why is the false-positive count of a screening test roughly constant across prevalences, while PPV changes a lot?</summary>

False positives come from healthy people, $(1-\mathrm{Sp})(1-\pi)$, which changes little when $\pi$ is small. True positives are $\mathrm{Se}\,\pi$, and these scale with prevalence. PPV is the share of true positives among all positives, so it rises when $\pi$ rises even though the false-positive count stays about the same.
</details>
