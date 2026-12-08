---
title: "12. Check your understanding"
linkTitle: "12. Check your understanding"
weight: 12
math: true
prev: /sc-spatial/11-common-mistakes
next: /sc-spatial/references
---

Try each question before opening the answer.

1. With $\lambda = 0.05$ cells per droplet, what fraction of droplets is empty, and what is the multiplet rate among occupied droplets?
<details><summary>Answer</summary>

$e^{-0.05} = 0.9512$, so 95.1% of droplets are empty. One cell: $0.05 \times 0.9512 = 0.0476$; two or more: $1 - 0.9512 - 0.0476 = 0.0012$. Multiplet rate among occupied droplets: $0.0012 / 0.0488 \approx 2.5\%$, close to $\lambda/2$.
</details>

2. A library has 500 million valid reads and 150 million distinct (barcode, UMI, gene) combinations. What is the sequencing saturation, and should you sequence deeper or add cells?
<details><summary>Answer</summary>

Saturation $= 1 - 150/500 = 0.70$. Only about 3 of every 10 extra reads would find a new molecule; for more information, adding cells is usually the better use of budget.
</details>

3. UMI A has 12 reads; UMI B, one base away, has 7 reads. How many molecules does the directional rule count?
<details><summary>Answer</summary>

$2 \times 7 - 1 = 13 > 12$, so B is not merged into A: 2 molecules.
</details>

4. A Visium HD FFPE sample covers 45% of the capture area. About how many read pairs does it need? How many 16 µm bins fit in a 6.5 mm capture area?
<details><summary>Answer</summary>

$275 \times 0.45 \approx 124$ million read pairs. $6{,}500 / 16 \approx 406$, so about $406^2 \approx 165{,}000$ bins of 16 µm, each made of $8 \times 8 = 64$ squares of 2 µm.
</details>

5. A Xenium transcript has $Q = 13$. What is its decoding error probability?
<details><summary>Answer</summary>

$10^{-1.3} \approx 0.05$, i.e. 5%, five times the 1% error allowed at the default threshold $Q = 20$.
</details>

6. How far apart are the codewords `1100 1100 0000 0000` and `1100 0011 0000 0000`? If the read word is `1100 0100 0000 0000`, which codeword is it assigned to?
<details><summary>Answer</summary>

They differ at bits 5, 6, 7 and 8: distance 4. The read word has bits 1, 2 and 6 on; it is 1 bit from the first codeword (bit 5 missing) and 3 bits from the second (bit 6 extra, bits 7 and 8 missing), so it is assigned to the first.
</details>

7. In the ambient profile, 2% of UMIs are *INS*. An endothelial cluster (which does not express *INS*) has 0.3% *INS* UMIs. Estimate the contamination fraction.
<details><summary>Answer</summary>

$\rho \times 2\% = 0.3\%$, so $\rho = 15\%$.
</details>

8. %mt values of five cells are 2, 3, 3, 4 and 20. Compute the median, the MAD and the cells beyond 3 MADs.
<details><summary>Answer</summary>

Median 3; absolute deviations 1, 0, 0, 1, 17; sorted 0, 0, 1, 1, 17; MAD = 1. The upper threshold is $3 + 3 \times 1 = 6$, so the cell with 20% is flagged.
</details>

9. A cell has 5,000 UMIs; gene $g$ has $p_g = 0.0004$ and an observed count of 0. Compute the Pearson residual with $\theta = 100$.
<details><summary>Answer</summary>

$\mu = 5{,}000 \times 0.0004 = 2$; variance $2 + 4/100 = 2.04$; standard deviation 1.43; $r = (0 - 2)/1.43 \approx -1.40$.
</details>

10. Two squares (4 nodes and 4 edges each) are joined by one edge. Compute the modularity of the split into the two squares with $\gamma = 1$.
<details><summary>Answer</summary>

$m = 9$. Each square has $L_c = 4$ and $d_c = 2 + 2 + 2 + 3 = 9$. $Q = 2 \times [4/9 - (9/18)^2] = 2 \times (0.444 - 0.25) = 0.389$.
</details>

11. Each group has 5 donors with 400 cells each, and $\rho = 0.1$. What is the effective sample size across both groups?
<details><summary>Answer</summary>

$N = 4{,}000$, $m = 400$: $N_{\text{eff}} = 4{,}000 / (1 + 399 \times 0.1) = 4{,}000 / 40.9 \approx 98$, against 10 real donors.
</details>

12. A cell's neighbours are 60% batch 1, 30% batch 2 and 10% batch 3. What is its LISI, and what is the maximum possible?
<details><summary>Answer</summary>

$1 / (0.36 + 0.09 + 0.01) = 1/0.46 \approx 2.17$. The maximum with three batches is 3.
</details>

13. With $\beta = 1$ and $\gamma = 0.25$, a cell has $s = 20$ and $u = 3$. Is the gene being switched on or off?
<details><summary>Answer</summary>

Equilibrium $u = 0.25 \times 20 = 5$; velocity $= 3 - 5 = -2$: the gene is being switched off.
</details>

14. On a 2 × 2 grid with values (1, 0) in the top row and (0, 1) in the bottom row, edge-sharing neighbours, compute Moran's I.
<details><summary>Answer</summary>

$\bar{x} = 0.5$, $z = \pm 0.5$, $\sum z^2 = 1$. All 4 edges join a 1 and a 0, each product $-0.25$; both directions give a sum of $-2$ with $W = 8$. $I = (4/8) \times (-2/1) = -1$: perfect alternation, like a checkerboard.
</details>

15. Reference profiles are type A $= (8, 2)$ and type B $= (2, 8)$; a spot has $(5, 5)$. What are the proportions?
<details><summary>Answer</summary>

$8a + 2b = 5$ and $2a + 8b = 5$ give $a = b = 0.5$: 50% each.
</details>

16. A tissue region has 25 µm hepatocytes. How many 2 µm squares and 8 µm bins does one hepatocyte cover?
<details><summary>Answer</summary>

Area $\pi \times 12.5^2 \approx 491$ µm²: about 123 squares of 2 µm and about 7.7 bins of 8 µm.
</details>
