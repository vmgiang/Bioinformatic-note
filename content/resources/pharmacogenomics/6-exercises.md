---
title: "6. Exercises"
linkTitle: "Exercises"
weight: 6
math: true
---

<details>
<summary>1. Give the CYP2D6 activity score and phenotype for &ast;1/&ast;5, &ast;10/&ast;10 and &ast;1x3/&ast;4.</summary>

\*1/\*5: $1 + 0 = 1.0$, intermediate. \*10/\*10: $0.25 + 0.25 = 0.5$, intermediate. \*1x3/\*4: $3 \times 1 + 0 = 3.0$, ultrarapid ($\mathrm{AS} \gt 2.25$). Under the old CPIC cut-offs AS 1.0 was normal; the consensus moved it to intermediate.
</details>

<details>
<summary>2. A population has CYP2C19 &ast;2 = 0.30 and &ast;3 = 0.05 and no &ast;17. What fraction are poor and intermediate metabolisers?</summary>

$q = 0.35$. PM $= q^2 = 0.1225$ (12.3%). IM $= 2q(1-q) = 2 \times 0.35 \times 0.65 = 0.455$ (45.5%). NM $= 0.65^2 = 0.4225$.
</details>

<details>
<summary>3. Using the IWPC equation, estimate the daily dose for a 50-year-old White patient, 170 cm, 70 kg, VKORC1 A/G, CYP2C9 &ast;1/&ast;2, no inducer or amiodarone.</summary>

$\sqrt{\text{weekly}} = 5.6044 - 0.2614 \times 5 + 0.0087 \times 170 + 0.0128 \times 70 - 0.8677 - 0.5211 = 5.2836$. Weekly dose $= 5.2836^2 = 27.9$ mg, so $27.9/7 = 4.0$ mg/day.
</details>

<details>
<summary>4. Carrier frequency of a risk allele is 20%, and 25 carriers must switch drug to prevent one adverse reaction. What is the number needed to genotype?</summary>

$\mathrm{NNG} = \mathrm{NNT}/(\text{actionable fraction}) = 25/0.20 = 125$. If the allele frequency is 0.1, the carrier frequency under Hardy–Weinberg is $1 - 0.9^2 = 0.19$ (not 0.20), a reminder to convert allele frequency to carrier frequency first.
</details>

<details>
<summary>5. What allele fraction of CYP2D6-type reads at a paralog-differentiating site do you expect for &ast;1/&ast;1x2, and why is that not enough to call a duplication?</summary>

Three CYP2D6 and two CYP2D7 copies give $3/5 = 0.60$. It is not enough alone because noise at one site (about 60 informative reads at 30×) overlaps neighbouring values, and a hybrid also changes the fraction; callers pool many sites and use total depth against a control region.
</details>

<details>
<summary>6. An array reports CYP2C19 &ast;1/&ast;1 for a Vietnamese patient and the clinic prescribes standard-dose clopidogrel. Name two reasons the call may be wrong.</summary>

First, the array may not probe a relevant variant (for example a rarer no-function allele), and variants that are not tested default silently to \*1. Second, a probe for \*2 or \*3 can fail quality control or be disturbed by a nearby variant, giving a missed call. Check which alleles were tested, and confirm with an independent assay when the decision is clinically important.
</details>

<details>
<summary>7. A test costs an extra EUR 300 per patient and adds 0.02 QALYs. What is the ICER, and what happens if the extra cost halves?</summary>

$\mathrm{ICER} = 300/0.02 = 15{,}000$ euros per QALY. With the extra cost halved to 150 euros (everything else unchanged) the ICER is $150/0.02 = 7{,}500$ euros per QALY.
</details>
