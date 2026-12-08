---
title: "6. Exercises"
linkTitle: "Exercises"
weight: 6
math: true
---

<details>
<summary>1. Centre signal 36, flank signal 6. What is the TSS enrichment, and is it acceptable by ENCODE's GRCh38 guidance?</summary>

36/6 = 6: acceptable (5–7) but below the ideal of 7.
</details>

<details>
<summary>2. Why is a fragment of 180 bp informative even though it does not lie in a peak?</summary>

It spans one nucleosome between two Tn5 cuts, so it reports nucleosome positions; ratios of such fragments to nucleosome-free ones are a QC metric and are used for nucleosome positioning.
</details>

<details>
<summary>3. A cell has 300 fragments and a TSS enrichment of 2. Keep it?</summary>

No: too few fragments and poor enrichment; it is likely a dead cell, debris or an empty droplet with ambient DNA.
</details>

<details>
<summary>4. A motif shows a clear dip in raw insertions: core 20 per bp, flanks 40 per bp. The Tn5 bias model predicts core 30, flanks 40. What is the bias-corrected footprint depth, and is the footprint real?</summary>

Raw depth $= 1 - 20/40 = 0.50$. Expected from bias alone $= 1 - 30/40 = 0.25$. Corrected depth $= 1 - (20/30)/(40/40) = 1 - 0.667 = 0.33$. Half of the raw dip is explained by bias, but a corrected depth of 0.33 remains, so protection is still plausible; confirm with a matched ChIP or CUT&Tag dataset.
</details>

<details>
<summary>5. In a multiome experiment, 40,000 peak–gene pairs are tested and one pair has p = 3 × 10⁻⁵. Does it pass a Bonferroni threshold at 0.05? What else would you check?</summary>

Threshold $= 0.05/40{,}000 = 1.25\times10^{-6}$; $3\times10^{-5}$ is larger, so it does not pass. Prefer a background-matched test and FDR control; then check for a neighbouring peak with a stronger link, cell-type structure driving the correlation, and external evidence (contacts, caQTL, CRISPRi).
</details>

<details>
<summary>6. Why can a deep model trained on raw ATAC-seq signal "discover" a Tn5 motif that is not a transcription factor, and how does ChromBPNet avoid it?</summary>

Tn5 inserts preferentially at certain k-mers, so raw signal contains an enzyme-preference component that a flexible network will learn. ChromBPNet first fits a small bias model on GC-matched, non-accessible background, then trains the accessibility model on the part of the signal that the bias model cannot explain; only the accessibility model is used afterwards.
</details>
