---
title: "6. Exercises"
linkTitle: "Exercises"
weight: 6
math: true
---

<details>
<summary>1. In the GFA above, which nodes does a read spelling "CGATG" traverse?</summary>

`ACG` (1) → `A` (3) → `TG` (4): the read comes from H2 and supports the A allele of the SNP bubble.
</details>

<details>
<summary>2. At a heterozygous site with 40 REF and 40 ALT reads, 25% of ALT reads fail to map. What ALT fraction is observed?</summary>

$30/(40+30) = 0.43$.
</details>

<details>
<summary>3. Why might a full Minigraph-Cactus graph make short-read mapping worse?</summary>

It contains every rare allele in the panel, so a read can match a rare path by chance and be placed wrongly or with low mapping quality. Frequency filtering or haplotype sampling keeps only the paths relevant to the sample.
</details>

<details>
<summary>4. You build a PGGB graph with -p 98 from assemblies that differ by up to 4% in some regions. What happens there?</summary>

wfmash does not report the homology, the haplotypes are not aligned in those regions, and they appear as separate parallel paths instead of bubbles. Lower `-p` below the maximum divergence.
</details>

<details>
<summary>5. Split the PanSN name `HG002#2#chr1` and say what each field means. What goes wrong if a graph is built from contigs named `chr1` only?</summary>

Sample `HG002`, haplotype `2` (the second haplotype of a phased diploid assembly), contig `chr1`. With bare `chr1` names, two haplotypes of one sample (and different samples) share a contig name; tools that subset by sample or haplotype (odgi, vg, PGGB's partitioning) cannot tell them apart, and paths are collapsed or rejected.
</details>

<details>
<summary>6. A haplotype H4 = ACGTCA is added to the three-haplotype graph (reference path H1 = ACGTTGCA). Write its walk and the left-normalised VCF record against H1.</summary>

H4 skips node 4 (`TG`): walk 1→2→6 spells ACG·T·CA = `ACGTCA`. Against H1 the deleted sequence is `TG`. VCF needs an anchor base: POS 4, REF `TTG`, ALT `T` (anchor `T` is the base at 1-based position 4; `TG` at positions 5–6 is deleted).
</details>

<details>
<summary>7. At 30× diploid depth a unique ALT k-mer is seen 4 times and the unique REF k-mer 24 times. Using the Poisson model in section 3.9 (error mean 0.5), which genotype is most likely, and what would you do next?</summary>

Likelihoods: 0/0 = 6.73×10⁻⁵, 0/1 = 5.36×10⁻⁶, 1/1 ≈ 1.8×10⁻⁴⁰; with a uniform prior P(0/0) = 0.926. Genotype 0/0. Because 4 is not zero, check whether the k-mer is genuinely unique (repeat copies or mapping errors inflate counts) and whether local coverage is lower than 30×; the real tool combines k-mers with the panel HMM and a prior from allele frequency.
</details>
