---
title: "6. Exercises"
linkTitle: "Exercises"
weight: 6
math: true
---

<details>
<summary>1. λ<sub>local</sub> = 3 and a window has 12 reads. Is P(X ≥ 12) closer to 10⁻² or 10⁻⁴?</summary>

$P(X=12) = e^{-3}3^{12}/12! \approx 5.5\times10^{-5}$; adding the tail gives about $7\times10^{-5}$, so closer to $10^{-4}$.
</details>

<details>
<summary>2. A CUT&Tag run for H3K27me3 has FRiP 0.45 but you removed duplicates and lost 70% of reads. What might have gone wrong?</summary>

At low input, CUT&Tag produces many identical fragments from the same Tn5 insertion hot spots that are not PCR duplicates; aggressive deduplication discards real signal. Keep duplicates or deduplicate by UMI.
</details>

<details>
<summary>3. Why use IgG rather than input as the control for CUT&RUN?</summary>

CUT&RUN has no shearing or immunoprecipitation step from bulk chromatin, so input DNA does not model its background; IgG captures non-specific tethering of the nuclease.
</details>

<details>
<summary>4. Control: 8,000,000 human reads, 16,000 E. coli reads. Treated: 9,000,000 human reads, 54,000 E. coli reads. Using C = 10,000, what is the treated/control target signal ratio?</summary>

Control factor $10{,}000/16{,}000 = 0.625$, scaled $8{,}000{,}000 \times 0.625 = 5{,}000{,}000$. Treated factor $10{,}000/54{,}000 = 0.1852$, scaled $9{,}000{,}000 \times 0.1852 = 1{,}666{,}667$. Ratio $= 1.667/5.0 = 0.33$: the treated sample has one third of the control's target signal per reference, although it has more raw reads.
</details>

<details>
<summary>5. A motif is in 150 of 1,000 target peaks and in 500 of 10,000 background sequences. What is the fold enrichment, and why is a small p-value still not proof that this factor binds?</summary>

Targets 15%, background 5%, so fold enrichment $= 3.0$. With hundreds of peaks, almost any motif with a modest difference gives a tiny p-value. Related factors share motifs (paralogues), the background may not be matched for GC content, and the motif may not be centred at the summit; check expression of the factor, motif centrality and an independent ChIP or CUT&Tag for that factor.
</details>

<details>
<summary>6. Why does a narrow-peak caller on an H3K27me3 CUT&Tag sample give thousands of short peaks, and which settings would you change?</summary>

H3K27me3 forms domains of tens of kilobases with low signal per base. A narrow caller breaks a domain into fragments, splitting it at dips in coverage. Use a broad-mode caller (epic2, MACS3 `--broad`, or SEACR relaxed) with a gap size large enough to merge neighbours, and count differential signal in wide windows (csaw) rather than in the narrow peaks.
</details>
