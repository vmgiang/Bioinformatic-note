---
title: "3. Advanced: k-mer methods"
linkTitle: "Advanced"
weight: 3
math: true
---

| Task | Tools |
|---|---|
| Counting | Jellyfish ([Marçais and Kingsford 2011](https://doi.org/10.1093/bioinformatics/btr011)), KMC3 ([Kokot et al. 2017](https://doi.org/10.1093/bioinformatics/btx304)), Meryl |
| Sketching and genome distance | Mash, sourmash ([Brown and Irber 2016](https://doi.org/10.21105/joss.00027)), skani ([Shaw and Yu 2023](https://doi.org/10.1038/s41592-023-02018-3)) |
| Genome profiling from reads | GenomeScope 2.0 ([Ranallo-Benavidez et al. 2020](https://doi.org/10.1038/s41467-020-14998-3)): genome size, heterozygosity, repeat content |
| Assembly evaluation | Merqury ([Rhie et al. 2020](https://doi.org/10.1186/s13059-020-02134-9)) |
| Taxonomic classification | Kraken2, Bracken: k-mer to lowest common ancestor |
| Genotyping from a pangenome | PanGenie ([Ebler et al. 2022](https://doi.org/10.1038/s41588-022-01043-w)) |
| Association without variant calling | k-mer GWAS ([Voichek and Weigel 2020](https://doi.org/10.1038/s41588-020-0612-7)) |

> **Worked example: Merqury QV.** Count k-mers in the assembly that never occur in the reads; each is assumed to contain an error. If $K_{\text{asm-only}} = 1{,}000$ of $K_{\text{total}} = 3 \times 10^9$ assembly k-mers and $k = 21$:
> $$ P(\text{k-mer correct}) = 1 - \frac{1000}{3\times 10^9} = 1 - 3.33\times10^{-7}, $$
> $$ E = 1 - \big(1 - 3.33\times10^{-7}\big)^{1/21} \approx \frac{3.33\times10^{-7}}{21} = 1.59 \times 10^{-8}, $$
> $$ \mathrm{QV} = -10 \log_{10} E \approx 78 . $$
> A QV of 78 means about one error per 60 Mb; T2T-quality assemblies report QVs in this range. Merqury's second number, **completeness**, is the fraction of reliable read k-mers found in the assembly, and it catches missing sequence that QV cannot.

**Try it: QV of a real assembly with Meryl (the calculation behind Merqury).** Reads and reference are the *E. coli* files from section 1.5. The collision-rate formula above gives $k = 16.05$ for $G = 4{,}629{,}812$ (`best_k.sh 4629812`), so $k = 17$. About 2 min of CPU time on a shared 2-core machine; a few GB of memory.

```bash
k=17
meryl count k=$k threads=2 memory=4 output r1.meryl r1.fq            # reads
meryl count k=$k threads=2 memory=4 output ref.meryl ref.fa          # assembly
meryl greater-than 11 output r1.solid.meryl r1.meryl                 # drop error k-mers (valley at count 11)
meryl difference output asm_only.meryl ref.meryl r1.solid.meryl      # assembly k-mers absent from the reads
meryl intersect  output shared.meryl   r1.solid.meryl ref.meryl      # solid read k-mers found in the assembly
for d in asm_only ref shared r1.solid; do echo $d; meryl statistics $d.meryl | grep distinct | head -1; done
# merqury.sh r1.meryl ref.fa out   # wraps these steps and draws spectra plots; its R plotting step failed in this sandbox
```

```python
import math
asm_only, total, solid_shared, solid_reads, k = 17538, 4512590, 4495052, 4515317, 17
E = 1 - (1 - asm_only / total) ** (1 / k)
print(round(-10 * math.log10(E), 1), round(100 * solid_shared / solid_reads, 2))   # QV 36.4, completeness 99.55 %
```

The distinct counts from this run were 17,538 (assembly-only), 4,512,590 (assembly), 4,495,052 (shared) and 4,515,317 (solid read k-mers), giving **QV 36.4 and 99.55% completeness**. A QV this low for a finished genome is expected here: the reads come from a descendant clone (section 1.5), so every true difference from REL606 is counted as an "error" of the reference. With reads from the very individual that was assembled, the same calculation is how QV values of 60 and above are obtained for high-quality assemblies.

k-mer GWAS tests presence or absence of each k-mer across samples. It captures SVs and sequence absent from the reference, at the cost of many correlated tests and harder interpretation: a significant k-mer must be assembled and placed before it means anything. It has been most useful in plants and bacteria, where reference genomes miss much of the variation.

**Why k-mers scale.** Comparing two bacterial genomes by alignment is seconds; comparing 500,000 of them pairwise is not. A MinHash sketch of a few thousand hashes makes each comparison a set intersection, and skani extends the idea to accurate average nucleotide identity on fragmented metagenome-assembled genomes.

**Try it: Mash sketches, distances and the formula.** Reproduces the Jaccard and distance relations of section 3.5 on real genomes (Mash 1.1; seconds on any machine). The second genome is *E. coli* K-12 MG1655 (GCF_000005845.2, NC_000913.3).

```bash
curl -L -o k12.fna.gz https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_genomic.fna.gz && zcat k12.fna.gz > k12.fa
mash sketch -k 21 -s 10000 -o ref ref.fa            # REL606 genome
mash sketch -k 21 -s 10000 -o k12 k12.fa
mash sketch -r -m 2 -k 21 -s 10000 -o r1 r1.fq      # reads: -r read set, -m 2 drops singleton (mostly error) k-mers
mash dist ref.msh r1.msh                            # reference vs reads
mash dist ref.msh k12.msh                           # strain vs strain
```

Output columns are reference, query, distance, P-value and shared hashes. Observed: REL606 against the reads, $D = 0.00262$ with 8985/10000 shared hashes (Mash estimated 37.6x coverage for the reads); REL606 against K-12, $D = 0.00939$ with 6965/10000. Check the formula $D = -\ln\!\big(2j/(1+j)\big)/k$ by hand:

```python
import math
for shared, name in [(8985, "reads"), (6965, "K-12")]:
    j = shared / 10000
    print(name, round(-math.log(2 * j / (1 + j)) / 21, 5))   # 0.00262 and 0.00939
```

The strain pair differs by under 1%, a reminder that Mash distance is an estimate of the per-base mutation rate, and that two strains of one species can share only 70% of their sketch hashes at $k = 21$.

## 3.1 Canonical k-mers, hashing, minimizers and syncmers

Take the sequence `ACGTTGCATG` and $k = 4$. It has $10 - 4 + 1 = 7$ k-mers. For each, the canonical form is the smaller of the k-mer and its reverse complement:

| Position | k-mer | Reverse complement | Canonical |
|---|---|---|---|
| 0 | ACGT | ACGT | ACGT |
| 1 | CGTT | AACG | AACG |
| 2 | GTTG | CAAC | CAAC |
| 3 | TTGC | GCAA | GCAA |
| 4 | TGCA | TGCA | TGCA |
| 5 | GCAT | ATGC | ATGC |
| 6 | CATG | CATG | CATG |

Three of the seven (ACGT, TGCA and CATG) are **palindromic**: each equals its own reverse complement, so its strand of origin cannot be told. This can only happen when $k$ is even, which is one reason odd $k$ (21, 31) is standard.

Real tools do not compare strings; they compute a numeric **hash** with a rolling update (each new k-mer reuses the previous hash in $O(1)$) and keep the smaller of the forward and reverse-complement hashes. Hashing also avoids a bias of lexicographic order, which would always prefer low-complexity k-mers such as `AAAA`.

**Minimizers** ([Roberts et al. 2004](https://doi.org/10.1093/bioinformatics/bth408); the same idea as winnowing in [Schleimer et al. 2003](https://doi.org/10.1145/872757.872770)) reduce the number of k-mers stored: in every window of $w$ consecutive k-mers, keep the smallest. With $w = 3$ on the table above (canonical k-mers, lexicographic order for clarity) the five windows select AACG (position 1) twice, CAAC (position 2) once, and ATGC (position 5) twice. That is 3 distinct minimizers for 7 k-mers; two sequences sharing a window share its minimizer, so matching minimizers act as seeds. For a random ordering the expected density is $2/(w+1)$ (here 0.5; the toy gives 3/7 = 0.43).

**Syncmers** ([Edgar 2021](https://doi.org/10.7717/peerj.10805)) select a k-mer by its own content: an *open syncmer* is a k-mer whose smallest $s$-mer sits at a fixed offset $t$ inside it. For $s = 2$ and $t = 1$ (forward strand, lexicographic order), only `CATG` qualifies in the table above (its $s$-mers are CA, AT, TG, and the smallest, AT, is at offset 1). Because selection does not depend on neighbouring k-mers, a mutation elsewhere cannot change whether a given k-mer is chosen, so syncmers are more conserved between related sequences than minimizers at the same density ([Edgar 2021](https://doi.org/10.7717/peerj.10805)).

## 3.2 Bloom filters and k-mer counting

A **Bloom filter** is a bit array of $m$ bits with $h$ hash functions. Adding a k-mer sets $h$ bits; a query says "present" if all $h$ bits are set. It never gives a false negative, but it gives false positives at rate

$$
\mathrm{FPR} \approx \left(1 - e^{-hn/m}\right)^h ,
$$

where $n$ is the number of stored k-mers. The best $h$ is $(m/n)\ln 2$.

> **Worked example: memory for a human k-mer set.** Store $n = 3\times10^9$ distinct canonical k-mers with 10 bits per k-mer ($m = 3\times10^{10}$ bits). The best $h = 10 \ln 2 = 6.93$, so $h = 7$, giving FPR $= (1 - e^{-0.7})^7 = 0.0082$ (0.82%) and memory $3\times10^{10}/8 = 3.75$ GB. With 8 bits per k-mer and $h = 5$ the memory falls to 3.0 GB and FPR rises to 2.17%. A Bloom filter holds presence only, never counts.

Why counting is not trivial: with a per-base error rate of 1%, the probability that a 21-mer from a read is error-free is $0.99^{21} = 0.81$, so about 19% of all read k-mers contain an error, and most of those occur once. A hash table holding all of them wastes memory. Counters respond differently: Jellyfish keeps one concurrent hash table; KMC3 splits k-mers into disk bins by their minimizer and counts each bin separately, trading disk for RAM; BFCounter ([Melsted and Pritchard 2011](https://doi.org/10.1186/1471-2105-12-333)) inserts a k-mer into the exact table only when a Bloom filter says it has been seen once before, so singletons (mostly errors) never enter the table. Count-min sketches give approximate counts in fixed memory when exact counts are not needed.

## 3.3 Choosing k for assembly evaluation

Merqury's `best_k.sh` follows [Fofanov et al. 2004](https://doi.org/10.1093/bioinformatics/bth266): choose $k$ so that a random k-mer collides with a true genome k-mer with probability at most $\epsilon$:

$$
k = \log_4\!\left(\frac{G\,(1-\epsilon)}{\epsilon}\right),
$$

where $G$ is the genome size and the script's default tolerable collision rate is $\epsilon = 0.001$ (in homopolymer-compressed mode the base 4 becomes 3). Round up.

| Genome | $G$ | $k$ at $\epsilon = 0.001$ | Choice | Collision rate $G/4^k$ |
|---|---|---|---|---|
| Human | $3.1\times10^9$ | 20.75 | 21 | $7.0\times10^{-4}$ |
| Bacterium | $5\times10^6$ | 16.11 | 17 | $5\times10^6/4^{17}=2.9\times10^{-4}$ |
| 120 Mb genome | $1.2\times10^8$ | 18.40 | 19 | $4.4\times10^{-4}$ |

Why the choice matters for QV: a larger $k$ lowers chance matches (the assembly error is more often detected), but each error destroys $k$ k-mers, so errors closer together than $k$ are counted as fewer independent events and QV is slightly over-estimated; a smaller $k$ lets erroneous k-mers match elsewhere by chance and over-estimates QV. Use the same $k$ when comparing assemblies, and prefer the Merqury recommendation to a default.

## 3.4 k-mer-based sample QC

k-mer profiles of raw reads give reference-free QC before any alignment.

- **Contamination.** Assign read k-mers with Kraken2 ([Wood et al. 2019](https://doi.org/10.1186/s13059-019-1891-0)) and look for a second organism; or compute containment of the reads in candidate genomes with Mash Screen ([Ondov et al. 2019](https://doi.org/10.1186/s13059-019-1841-x)). In the spectrum, extra peaks away from the homozygous and heterozygous coverage that do not fit a repeat series suggest contamination.
- **Sample identity and relatedness.** A Mash distance between two sequencing runs of the same person should be near the sequencing-error floor; a large value flags a swap.
- **Sex check.** Count k-mers that occur once in the reference and lie only on X or only on Y (not the pseudo-autosomal regions), take median counts, and divide by the median count of autosomal single-copy k-mers.

> **Worked example: sex check from k-mer counts.** Median count of autosomal unique k-mers = 30. A sample shows X-unique median 15.5 and Y-unique median 14. Ratios: X/auto = 15.5/30 = 0.52, Y/auto = 14/30 = 0.47. Expected values: XY ≈ (0.5, 0.5), XX ≈ (1.0, ~0), X0 (Turner) ≈ (0.5, ~0), XXY ≈ (1.0, 0.5). This sample is XY. Thresholds should be calibrated on your own cohort (mapping noise gives XX samples a small non-zero Y ratio); a sample falling between classes (for example X/auto of 0.75) suggests mosaicism or contamination by a sample of the other sex.

> **Worked example: expected k-mer coverage.** Reads of length $L = 150$ at 30× coverage give each genome position a k-mer coverage $\lambda_k = 30\times(150-21+1)/150 = 26.0$, because a read contributes $L-k+1$ k-mers per $L$ bases. This is the position of the homozygous peak, not 30. If counts are Poisson with mean 26.0, the chance a given single-copy k-mer is never sequenced is $e^{-26} = 5.1\times10^{-12}$, so for a 3 Gb genome essentially none are missed by chance; real gaps come from GC bias or mapping-like biases, not sampling.

**Try it: profile the reads with Jellyfish and GenomeScope 2.0.** From the *E. coli* reads (section 1.5), count canonical 21-mers, export the histogram and fit the model. The reference is haploid, so ploidy is set to 1 with `-p 1` (GenomeScope 2.0 as packaged in Bioconda, binary `genomescope2`). Jellyfish took about 2 min of CPU time and 0.5 GB for this run; GenomeScope 14 s.

```bash
jellyfish count -C -m 21 -s 100M -t 2 -o r1.jf r1.fq      # -C canonical k-mers
jellyfish stats r1.jf                                      # Distinct: 12,609,460  Total: 201,895,951
jellyfish histo -t 2 r1.jf > r1.k21.histo
sort -k2,2nr r1.k21.histo | head -3                        # 1 7608292 / 39 172749 / 2 312554
genomescope2 -i r1.k21.histo -o gs_out -k 21 -p 1
cat gs_out/summary.txt
```

What to expect: 7,608,292 of the 12,609,460 distinct k-mers occur once (sequencing errors), and the homozygous peak sits at a count of about 39 (GenomeScope fits 40.7). The expected position from section 3.4 is $\lambda_k = C\,(L-k+1)/L$; with roughly 50x coverage by 150 bp reads that predicts about 43, a little above the observed peak because some reads are shorter than 150 bp and some k-mers contain errors. GenomeScope reports a haploid length of 4.54 Mb (true genome 4.63 Mb, 1.8% lower), a read error rate of 0.29% and a model fit of 95.2-98.6%. The `kmc` equivalent of the count step is `kmc -k21 -t2 -m4 -ci1 -cs10000 r1.fq r1_kmc tmp/` followed by `kmc_tools transform r1_kmc histogram r1.histo` (not executed here).

## 3.5 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| MinHash / Jaccard estimator | The $s$ smallest hashes of the union are a uniform sample, so the shared fraction estimates $j$ with standard error $\sqrt{j(1-j)/s}$ | Genome distance, clustering | Mash ([Ondov et al. 2016](https://doi.org/10.1186/s13059-016-0997-x)), sourmash | Biased when sets differ greatly in size; the Mash distance formula assumes random sequence and a simple mutation model, and saturates at high divergence |
| Containment (fractional MinHash) | The fraction of A's hashes found in B estimates $\lvert A\cap B\rvert/\lvert A\rvert$ | Is genome A inside metagenome B? contamination | Mash Screen, sourmash | Depends on sketch scale; sequencing errors in B lower it |
| Poisson / overdispersed k-mer coverage mixture | k-mers of copy number $c$ have counts around $c\lambda$; heterozygous and polyploid structure add peaks at fractions of $\lambda$ | Genome size, heterozygosity, ploidy | GenomeScope ([Vurture et al. 2017](https://doi.org/10.1093/bioinformatics/btx153)), GenomeScope 2.0, Smudgeplot | Uniform coverage assumed; GC bias, contamination and high error distort the fit |
| Merqury QV | Assembly-only k-mers are errors; errors are independent and isolated | Reference-free assembly accuracy | Merqury | Capped by the error rate of the read k-mer set; sensitive to $k$ and to low-coverage regions |
| k-mer lowest-common-ancestor (LCA) | Each k-mer maps to the LCA of the genomes containing it; a read gets the best root-to-leaf path | Taxonomy, contamination screening | Kraken2, Bracken | Database-limited; low-abundance hits can be false positives |
| k-mer presence/absence association | Presence of a k-mer is a proxy for a variant; test with regression plus kinship control | Association without a reference | k-mer GWAS ([Voichek and Weigel 2020](https://doi.org/10.1038/s41588-020-0612-7)) | Many correlated tests; significant k-mers must be assembled and placed |

**Which to use.** Jaccard (Mash) for many similar-size genomes; containment when one set is much smaller than the other (a genome in a metagenome); the coverage mixture before assembly to decide sequencing depth and expected heterozygosity; Merqury after assembly, with $k$ from section 3.3.

> **Worked example: Jaccard versus containment.** A 4.0 M k-mer genome A and a 1.0 M k-mer plasmid B share 0.9 M k-mers. Jaccard $j = 0.9/(4.0+1.0-0.9) = 0.220$, which looks like distant relatives (Mash $D = -\ln(2\times0.220/1.220)/21 = 0.049$, about 4.9%). Containment of B in A is $0.9/1.0 = 0.90$ and of A in B is $0.9/4.0 = 0.225$. The high containment shows B is almost entirely inside A; Jaccard hides it because the sets differ in size. A sketch of $s = 1000$ hashes has standard error $\sqrt{0.5\times0.5/1000} = 0.016$ at $j = 0.5$, and 0.005 at $s = 10{,}000$.
