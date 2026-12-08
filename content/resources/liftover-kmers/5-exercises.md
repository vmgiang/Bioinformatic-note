---
title: "5. Exercises"
linkTitle: "Exercises"
weight: 5
math: true
---

<details>
<summary>1. A chain block maps old 10,000–12,000 to new 25,500–27,500. Where does old position 11,200 land?</summary>

Offset $= 25{,}500 - 10{,}000 = +15{,}500$, so 11,200 → 26,700.
</details>

<details>
<summary>2. Two bacterial genomes share a Jaccard index of 0.2 at k = 21. What is the Mash distance?</summary>

$2j/(1+j) = 0.4/1.2 = 0.333$; $-\ln(0.333)/21 = 1.099/21 = 0.052$, about 5.2% divergence.
</details>

<details>
<summary>3. A k-mer spectrum from one sample shows two extra peaks at very low coverage. What would you check?</summary>

Contamination (another organism's k-mers at a different coverage), or adapter and error k-mers if the peaks sit at counts 1–3. Classify a sample of reads taxonomically before assembling.
</details>

<details>
<summary>4. Why is re-aligning reads preferable to lifting a BAM file?</summary>

Liftover moves coordinates but cannot re-evaluate the alignment, so reads that would now map elsewhere (or not at all) keep a stale position, and regions that changed between builds keep their old, wrong mappings.
</details>

<details>
<summary>5. GRCh38 `chr2:20,300 C>T` lies in a chain block mapping 20,000–22,000 to CHM13 5,000–7,000 on the minus strand. CHM13 has `A` at the lifted position, and the record has AF = 0.20. Give the lifted record.</summary>

Position: 7,000 − (20,300 − 20,000) = 6,700. Complement alleles: C → G, T → A, so REF G, ALT A. CHM13 has `A`, which equals the ALT allele, so swap: REF A, ALT G, and AF becomes 1 − 0.20 = 0.80 (genotype indices swap as well).
</details>

<details>
<summary>6. Choose k for a 120 Mb genome with the Merqury formula at ε = 0.001, and give the collision rate at that k.</summary>

$k = \log_4(1.2\times10^8\times0.999/0.001) = 18.40$, rounded up to 19. Collision rate $G/4^{19} = 1.2\times10^8/2.75\times10^{11} = 4.4\times10^{-4}$, below 0.001.
</details>

<details>
<summary>7. You store 10⁹ canonical k-mers in a Bloom filter with 8 bits per k-mer and 5 hash functions. How much memory is needed and what is the false-positive rate?</summary>

Memory: $10^9\times8/8 = 1.0$ GB. FPR $=(1-e^{-5/8})^5 = 0.0217$, about 2.2%. A 2% false-positive rate is acceptable for filtering singletons but would inflate "present" calls in a membership test; raise bits per k-mer to lower it.
</details>
