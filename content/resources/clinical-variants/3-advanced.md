---
title: "3. Advanced"
linkTitle: "Advanced"
weight: 3
math: true
---

## 3.1 ClinGen refinements of the 2015 rules

ClinGen's Sequence Variant Interpretation (SVI) working group has tightened criteria one at a time.

- **PVS1.** [Abou Tayoun et al. 2018](https://doi.org/10.1002/humu.23626) replaced "any null variant is very strong" with a decision tree. First, is LoF a known disease mechanism for the gene? Then, for a nonsense or frameshift variant, is the transcript predicted to be degraded by nonsense-mediated decay (NMD)? A premature stop more than about 50 nucleotides upstream of the last exon–exon junction triggers NMD; one in the last exon or the last 50 bases of the penultimate exon escapes it. If NMD is predicted: PVS1 at very strong. If not: strong if the lost region is functionally critical or more than 10% of the protein, moderate otherwise. Canonical ±1 and ±2 splice variants follow a similar tree. In their test, seven disease-specific groups agreed with the tree for 89% of 56 variants.
- **PM2** was lowered from moderate to supporting in 2020 because rarity alone is weak evidence: in ExAC, 99% of high-quality variants have a frequency below 1% and 54% are seen once ([ClinGen SVI 2020](https://clinicalgenome.org/site/assets/files/5182/pm2_-_svi_recommendation_-_approved_sept2020.pdf)). The same document adds a combining rule: one very strong plus one supporting is likely pathogenic.
- **BA1** ([Ghosh et al. 2018](https://doi.org/10.1002/humu.23642)): above 5% is benign on its own, except for nine variants that were common in some dataset yet had some evidence of pathogenicity.
- **PS3/BS3** ([Brnich et al. 2019](https://doi.org/10.1186/s13073-019-0690-2)): a four-step assay evaluation. With a formal odds of pathogenicity (OddsPath), supporting is above 2.1, moderate above 4.3, strong above 18.7 and very strong above 350, the same numbers as the points model.
- **PP5/BP6** ("a reputable source says so") should not be used: ClinGen SVI recommended retiring them ([Biesecker et al. 2018](https://doi.org/10.1038/gim.2018.42)), because ClinVar now exposes the underlying evidence and a citation to a laboratory's classification adds no new evidence.
- **PP1/BS4 and PP4** ([Biesecker et al. 2023](https://doi.org/10.1016/j.ajhg.2023.11.009)): co-segregation and phenotype specificity are tied together; the paper gives a points-based system for both and treats recessive and X-linked inheritance.
- **Gene-specific rules.** Variant Curation Expert Panels publish disease-specific versions of each criterion (for example the thresholds in *PTEN* or RASopathy genes). Use the expert-panel version where it exists.
- **A new version is coming.** ACMG/AMP/CAP/ClinGen sequence-variant classification "v4", which is Bayesian and points-based, was reported in March 2026 to be in pilot testing ([Tempus ACMG 2026 abstract page](https://www.tempus.com/publications/piloting-the-forthcoming-acmg-amp-cap-clingen-standards-for-sequence-variant-classification/)). Until it is published, use the 2015 rules with the SVI refinements and record which version you applied.

## 3.2 Calibrated computational predictors (PP3 and BP4)

Developers' cut-offs ("deleterious above 0.5") say nothing about evidence strength. [Pejaver et al. 2022](https://doi.org/10.1016/j.ajhg.2022.10.013) calibrated 13 predictors on a reference set with ClinVar pathogenic and benign variants and gnomAD variants (estimated prior probability of pathogenicity 4.41%, against the 10% assumed in the points model). For each score they estimated a local posterior and mapped it to the strength categories. Main results: all tools reached supporting evidence, many reached moderate, a few strong, and one reached very strong for benignity on a subset. [Bergquist et al. 2025](https://doi.org/10.1016/j.gim.2025.101402) added AlphaMissense, ESM1b and VARITY:

| Tool | BP4 moderate | BP4 supporting | Indeterminate | PP3 supporting | PP3 moderate | PP3 strong |
|---|---|---|---|---|---|---|
| REVEL ([Ioannidis et al. 2016](https://doi.org/10.1016/j.ajhg.2016.08.016)) | 0.053–0.183 | 0.184–0.290 | 0.291–0.643 | 0.644–0.772 | 0.773–0.878 | 0.932 or more |
| AlphaMissense ([Cheng et al. 2023](https://doi.org/10.1126/science.adg7492)) | 0.071–0.099 | 0.100–0.169 | 0.170–0.791 | 0.792–0.905 | 0.906–0.971 | 0.990 or more |

(Between moderate and strong the points model also defines a 3-point band, for REVEL 0.879 to 0.931 and for AlphaMissense 0.972 to 0.989.) Four consequences:

1. The developers' own AlphaMissense threshold of 0.564 for "likely pathogenic" does not reach even supporting evidence under this calibration. "Likely pathogenic" in a predictor's output is not a clinical classification.
2. A prediction scores 1 to 4 points at most. Computational evidence alone cannot make a variant likely pathogenic, and PP3 must not be used together with PVS1 or a splice-specific criterion for the same effect.
3. Tools trained on ClinVar can leak: calibrate on variants held out from training.
4. In 300 probands with suspected rare disease, the median proband had 75.5 rare missense variants in disease genes, of which a median of one reached PP3 strong ([Stenton et al. 2024](https://doi.org/10.1016/j.gim.2024.101213)); applied to clinically reported missense VUS, recalibrated predictors reclassified a median of only about 5% ([Dubé et al. 2026](https://doi.org/10.1016/j.gimo.2026.104395)).

The banding in the table is easy to apply in code. This function returns the evidence label and points for a REVEL score using the bounds of Bergquist et al. above (the gaps between bands are closed at the upper bound, and the lowest band is "moderate or stronger" because the table lists only its upper edge):

```python
# (upper bound, label, points) for REVEL, from the table above
REVEL = [(0.183, "BP4 moderate or stronger", -2), (0.290, "BP4 supporting", -1),
         (0.643, "indeterminate", 0), (0.772, "PP3 supporting", 1),
         (0.878, "PP3 moderate", 2), (0.931, "PP3 (3-point band)", 3), (1.0, "PP3 strong", 4)]

def revel_evidence(score):
    for upper, label, points in REVEL:
        if score <= upper:
            return label, points

for s in (0.05, 0.25, 0.50, 0.70, 0.80, 0.90, 0.95):
    print(s, *revel_evidence(s))
```

Run here, it prints, in order, BP4 moderate or stronger (−2), BP4 supporting (−1), indeterminate (0), PP3 supporting (+1), PP3 moderate (+2), the 3-point band (+3) and PP3 strong (+4). A REVEL of 0.50, a value near the 0.5 cut-off often used as a default, contributes nothing.

## 3.3 Population frequency logic

Frequency evidence has two directions. High frequency argues against a rare dominant or fully penetrant disease (BA1, BS1, the test of section 1.5). Absence argues weakly for pathogenicity (PM2 at supporting), and the weakness is a sampling problem.

If a variant has true frequency $p$ and a reference holds $n$ chromosomes, the chance that it is absent is $(1-p)^n \approx e^{-pn}$. And if the variant is *seen zero times*, the largest frequency still compatible with that at 95% confidence is about $3/n$ (the rule of three).

> **Worked example: what can a small local reference say?** VN1K has 1,011 individuals, so $n = 2{,}022$ chromosomes.
>
> 1. Rule of three: $3/2022 = 0.148\%$. A variant absent from VN1K could still have a frequency up to about 0.15% in Kinh people, which is far above the maximum credible frequency of $6.25 \times 10^{-6}$ in the illustration of section 1.5. So absence in VN1K cannot establish rarity for a dominant gene.
> 2. A variant of frequency 0.1% is absent from VN1K with probability $(1-0.001)^{2022} = 0.13$; at 0.3% the chance is 0.0023; at 0.5% it is $4 \times 10^{-5}$.
> 3. The opposite direction works well: a variant seen at 0.5% in VN1K has 10 expected copies, so for any rare disease it can already be flagged as too common, even if gnomAD (which has no Southeast Asian group among its genetic ancestry groups) shows it as rare or absent.
>
> Presence is informative from a small sample, absence is not. This is why a local panel is valuable for excluding false candidates, and why it should be combined with larger resources rather than replacing them.

Practical rules:

- Use the *highest* ancestry-group frequency for exclusion criteria, and require enough alleles in that group (BA1 guidance asks for a large dataset).
- gnomAD v4 draws most of its exomes from European-ancestry cohorts, so European-ancestry numbers are large; a "singleton" in European groups is not equally informative for other groups.
- If the patient's ancestry has no matching group, say so in the report; it weakens PM2 and BA1 evidence alike.

The tolerated allele count in section 1.5 is a one-line Poisson quantile. This reproduces the worked example (expected count 8.75, tolerated count 14) and applies it to two observed counts:

```python
from scipy.stats import poisson

prevalence, contribution, penetrance, allele_number = 1 / 5000, 0.05, 0.8, 1_400_000
af_max = prevalence * 0.5 * contribution / penetrance          # 6.25e-06
expected = af_max * allele_number                              # 8.75 copies
k_max = int(poisson.ppf(0.95, expected))                       # smallest k with P(X <= k) >= 0.95
print(af_max, expected, k_max, poisson.cdf(13, expected), poisson.cdf(14, expected))
for observed in (3, 40):
    print(observed, "BS1 candidate" if observed > k_max else "compatible with the disease")
```

It prints `6.25e-06 8.75 14`, the two cumulative probabilities (0.938 and 0.966, unrounded), then "compatible" for 3 copies and "BS1 candidate" for 40. To apply it per ancestry group, replace `allele_number` with that group's allele number from gnomAD and take the highest result.

## 3.4 Segregation and de novo evidence

**Co-segregation.** If a variant causes a dominant, fully penetrant disease, every affected relative carries it and the unaffected relatives usually do not. Each transmission of the variant that travels with the disease, among relatives who are genotyped, is one informative meiosis. If the variant is unrelated, the chance that it follows the disease by chance in one meiosis is 1/2. The likelihood ratio for $n$ concordant meioses is $2^n$ and the LOD score (log10 of the ratio, at recombination fraction $\theta = 0$) is $n \log_{10} 2 = 0.301\,n$ ([Jarvik and Browning 2016](https://doi.org/10.1016/j.ajhg.2016.04.003)). The proband is excluded from the count, because the family was ascertained through that person.

> **Worked example: LOD from a family.** After excluding the proband, a dominant family has 5 informative meioses, all concordant.
>
> 1. Likelihood ratio $= 2^5 = 32$.
> 2. LOD $= 5 \times 0.301 = 1.51$.
> 3. On the points scale, $8 \times \log_{350}(32) = 8 \times 3.466/5.858 = 4.73$ points: nominally strong. Four meioses give LR 16, LOD 1.20, 3.79 points; seven give LR 128, LOD 2.11, 6.63 points.
>
> Treat this as an upper bound. Real penetrance below 1, phenocopies, a non-specific phenotype, and a candidate chosen *because* it fits the family all inflate the raw ratio. The ClinGen points heuristic of [Biesecker et al. 2023](https://doi.org/10.1016/j.ajhg.2023.11.009) is the version to apply. For diseases with several causal genes, a relative who is affected but does not carry the variant argues against this locus.

**De novo evidence (PS2, PM6).** A confirmed de novo variant (parentage confirmed) in a gene with a matching phenotype is strong evidence because new coding mutations are rare. The exome-wide expected number of de novo coding variants is small (about one per exome), so a *gene* hit by several de novo variants in unrelated patients is itself evidence. Developmental-disorder cohorts show this at scale: the Deciphering Developmental Disorders study found 94 genes enriched in damaging de novo mutations in 4,293 families plus a meta-analysis, and estimated that 42% of its cohort carried pathogenic de novo coding mutations ([DDD 2017](https://doi.org/10.1038/nature21062)); combining healthcare and research trios, 31,058 in all, identified 285 significant genes, 28 of them new ([Kaplanis et al. 2020](https://doi.org/10.1038/s41586-020-2832-5)).

> **Worked example: how many de novo variants make a gene significant?** *Illustrative mutation rate.* Suppose protein-damaging mutations arise in a gene at a rate of $\mu = 1.5 \times 10^{-5}$ per chromosome per generation. In $N = 1{,}000$ trios the expected number of de novo damaging variants in that gene by chance is $\lambda = 2 \mu N = 0.03$. The probability of observing at least $k$ is the Poisson tail:
>
> | Observed $k$ | $P(X \ge k)$ |
> |---|---|
> | 1 | 0.030 |
> | 2 | $4.4 \times 10^{-4}$ |
> | 3 | $4.4 \times 10^{-6}$ |
> | 4 | $3.3 \times 10^{-8}$ |
>
> With about 18,000 genes tested, a Bonferroni threshold is $0.05/18000 = 2.8 \times 10^{-6}$. Three hits ($4.4 \times 10^{-6}$) are not enough; four are. Real tests use gene-specific mutation rates and also test separately for loss-of-function and missense classes, which is why [Kaplanis et al. 2020](https://doi.org/10.1038/s41586-020-2832-5) used a simulation-based test.

## 3.5 Splicing

Variants far from an exon boundary, including missense and synonymous changes, can still alter splicing, so splice effect is checked for every candidate, not just those at the canonical dinucleotides. SpliceAI ([Jaganathan et al. 2019](https://doi.org/10.1016/j.cell.2018.12.015)) predicts, for each variant, delta scores for acceptor gain, acceptor loss, donor gain and donor loss, within a window around it.

[Walker et al. 2023](https://doi.org/10.1016/j.ajhg.2023.06.002) (ClinGen SVI splicing subgroup) recommend:

- Variants at the canonical ±1 and ±2 positions are assessed with the PVS1 decision tree, not with PP3.
- Elsewhere, SpliceAI of 0.2 or more supports PP3 (78% sensitivity overall, 91% within the donor/acceptor region) and 0.1 or less supports BP4 (87% specificity); the zone between is uninformative. The authors calibrate both as moderate but recommend applying them at **supporting** strength. The developers' own cut-off of 0.5 would leave many spliceogenic variants without evidence.
- PS1 can be used when a variant is predicted to cause the same splice change as a known pathogenic variant (at moderate if the comparator is only likely pathogenic); PM5 is not applicable to splicing.
- If an RNA assay shows the effect (section 3.9), use that evidence (PS3) and drop PP3.

Example from Vietnam: a Vietnamese osteogenesis imperfecta cohort had the *P3H1* variant c.1170+5G\>C in 12 of 14 families with *P3H1* variants, about 10.3% of 146 patients ([Zhytnik et al. 2022](https://doi.org/10.3390/genes13030407)). A +5 position lies outside the ±1,2 dinucleotides, so such a variant is classified from splice prediction, frequency and functional or clinical evidence rather than from PVS1 alone.

To annotate a VCF with the splice and missense scores used above, run Ensembl VEP with the SpliceAI and REVEL plugins. The plugin arguments are those documented in the plugin files (Ensembl VEP plugins, release 115); the score files are not distributed with VEP: download the SpliceAI precomputed scores and the REVEL table from their authors and index the REVEL table with tabix as described in the plugin header.

```bash
# not executed here: needs a VEP cache, FASTA and the two score files
vep -i case.vcf.gz --vcf --offline --cache --assembly GRCh38 \
    --fasta GRCh38.primary_assembly.fa --hgvs --mane \
    --plugin SpliceAI,snv=spliceai_scores.raw.snv.hg38.vcf.gz,indel=spliceai_scores.raw.indel.hg38.vcf.gz,cutoff=0.1 \
    --plugin REVEL,file=new_tabbed_revel.tsv.gz \
    -o case.vep.vcf
```

`cutoff=0.1` keeps SpliceAI scores of 0.1 or more, so both the BP4 and the PP3 thresholds of Walker et al. can be read from the `SpliceAI_pred` field (delta scores for acceptor gain, acceptor loss, donor gain and donor loss). Variants at the ±1 and ±2 positions still go through the PVS1 decision tree, not through this score.

## 3.6 Copy-number variants

CNVs are scored on a different, additive scale ([Riggs et al. 2020](https://doi.org/10.1038/s41436-019-0686-8)). Evidence in five sections (overlap with established dosage-sensitive genes, gene content, published literature, case evidence, inheritance) gives points; the totals map to the five classes (pathogenic 0.99 or more, likely pathogenic 0.90 to 0.98, VUS between −0.89 and 0.89, and the mirror image for benign).

Selected values: complete overlap of an established haploinsufficient gene or region, +1.00 (section 2A); gene count for losses, 0 for 0–24 genes, +0.45 for 25–34, +0.90 for 35 or more (section 3); confirmed de novo with a highly specific, unique phenotype, +0.45 per case (4A), assumed de novo +0.30; inherited from an unaffected parent with a specific phenotype, −0.30.

> **Worked example: scoring two deletions.**
>
> *A.* A 1.2 Mb loss removes all of an established haploinsufficient gene: $2A = +1.00$. Total $1.00 \ge 0.99$: **pathogenic**, with no other evidence needed.
>
> *B.* A 3 Mb loss containing 30 genes, none established as dosage sensitive: $3B = +0.45$. The deletion is confirmed de novo in a child with a highly specific phenotype: $4A = +0.45$. Total $0.45 + 0.45 = 0.90$: **likely pathogenic**.
>
> *B′.* The same deletion inherited from an unaffected parent: $0.45 - 0.30 = 0.15$: **VUS**.

Tools such as ClassifyCNV and AnnotSV automate this; always check the gene-level dosage evidence in ClinGen, because the largest single term depends on it.

## 3.7 Phenotype-driven prioritisation

A genome gives many candidate genes; the phenotype ranks them. HPO terms describe the patient, and **semantic similarity** measures how closely the patient's term set matches the term set annotated to each known disease.

- **Exomiser** ([Smedley et al. 2015](https://doi.org/10.1038/nprot.2015.124)) combines a variant score (rarity, predicted pathogenicity, inheritance fit) with a phenotype score (similarity to human disease and to model-organism phenotypes of the gene, including protein-interaction neighbours).
- **LIRICAL** ([Robinson et al. 2020](https://doi.org/10.1016/j.ajhg.2020.06.021)) is a likelihood-ratio method: each HPO term in the patient, and each phenotype absent from the patient, multiplies the pre-test odds of a disease by its likelihood ratio; the genotype adds a further ratio, and the result is a post-test probability for each disease.

The benefit is large and measurable. In 134 exomes from patients with retinal disease and known diagnoses, Exomiser v12 ranked the true variant first in 74% and in the top five in 94%; with variants only, no phenotype, the numbers fell to 3% and 27% ([Cipriani et al. 2020](https://doi.org/10.3390/genes11040460)). Quality of the HPO list matters as much as the software: specific terms (for example "infantile spasms") beat general ones ("seizure"), and the *absence* of a feature is informative in LIRICAL.

## 3.8 Diagnostic yield, exome versus genome, and reanalysis

A pooled analysis of 37 studies of 20,068 children found diagnostic utility of 0.41 (95% CI 0.34 to 0.48) for genome sequencing, 0.36 (0.33 to 0.40) for exome and 0.10 (0.08 to 0.12) for chromosomal microarray; trios were twice as likely to give a diagnosis as singletons ([Clark et al. 2018](https://doi.org/10.1038/s41525-018-0053-8)). A later meta-analysis of 108 studies with 24,631 probands compared genome and exome *within* cohorts: 30.6% versus 23.2%, odds ratio 1.7 but with a confidence interval of 0.94 to 2.92 (P = 0.13), so the genome advantage was suggestive rather than proven ([Pandey et al. 2025](https://doi.org/10.1016/j.gim.2025.101398)). After a negative exome, genome sequencing of 744 families gave a diagnosis in 218 (29.3%); only 8.2% of the families needed genome sequencing for the variant itself, and 63.5% of those diagnosed after the earlier negative test had variants detectable by re-analysing the exome data or by further analysis of it (such as CNV calling) ([Wojcik et al. 2024](https://doi.org/10.1056/nejmoa2314761)). The UK 100,000 Genomes pilot diagnosed 25% of probands, 35% for disorders likely monogenic against 11% for complex ones ([Smedley et al. 2021](https://doi.org/10.1056/NEJMoa2035790)).

Reanalysis of unsolved cases is cheap and effective. A meta-analysis of 29 studies reported a pooled yield of 0.10 (95% CI 0.06 to 0.13), with literature updates (new gene–disease links) the main reason ([Dai et al. 2022](https://doi.org/10.1016/j.gim.2022.04.021)).

> **Worked example: a diagnostic funnel (illustrative).** Take 1,000 children with suspected genetic disease, and chain published yields (they come from different cohorts, so the result is a planning estimate, not a measurement).
>
> | Step | Yield used | Source of the yield | Newly solved | Left unsolved |
> |---|---|---|---|---|
> | Exome | 0.36 | Clark 2018 | 360 | 640 |
> | Reanalysis | 0.10 of the unsolved | Dai 2022 | 64 | 576 |
> | Genome after a negative exome | 0.082 of families | Wojcik 2024 | 47 | 529 |
>
> Total diagnosed $= 360 + 64 + 47 = 471$, or 47%; 53% remain unsolved. Each later step finds fewer cases (64 and 47 against 360), yet each is cheaper per diagnosis than a new project because the data already exist. The step that reanalysis cannot replace is a different assay, which is the next section.

Fig. 14.2 follows the same 1,000 children through the three steps.

{{< figure src="images/guide/g14_funnel.png" caption="**Fig. 14.2 | A diagnostic funnel for 1,000 children with suspected genetic disease.** Published yields from different cohorts are chained, so the result is a planning estimate rather than a measurement: exome 0.36, reanalysis of the unsolved 0.10, genome after a negative exome 0.082. Each later step returns fewer diagnoses but reuses data that already exist; just over half of the children remain unsolved, which is where a different assay comes in. Schematic with values from the worked example." >}}

## 3.9 RNA-seq and long reads as second-tier tests

**RNA-seq** tests the *consequence* of a variant in the patient's own tissue: three readouts are outlier expression (gene much lower or higher than other samples; OUTRIDER, [Brechtmann et al. 2018](https://doi.org/10.1016/j.ajhg.2018.10.025)), aberrant splicing (FRASER, [Mertes et al. 2021](https://doi.org/10.1038/s41467-020-20573-7)) and mono-allelic expression. The statistics are those of [bulk RNA-seq](../../bulk-rnaseq/3-advanced/#36-isoforms-and-splicing), applied to one patient against a control cohort. Pioneering diagnostic studies used fibroblasts ([Kremer et al. 2017](https://doi.org/10.1038/ncomms15824)) and muscle ([Cummings et al. 2017](https://doi.org/10.1126/scitranslmed.aal5209)), and the Undiagnosed Diseases Network used blood transcriptomes with large control cohorts ([Frésard et al. 2019](https://doi.org/10.1038/s41591-019-0457-8)). Yields:

- In 205 individuals with suspected mitochondrial disease and inconclusive exomes, skin-fibroblast RNA-seq gave a diagnosis in 16% ([Yépez et al. 2022](https://doi.org/10.1186/s13073-022-01019-9)).
- In 115 undiagnosed patients (with 67 relatives) the transcriptome-directed approach yielded 12% of the cohort, 17% after excluding cases solved on exome or genome alone; in solved cases with both tissues, the cause was missed in blood in half of them and in fibroblasts in none ([Murdock et al. 2021](https://doi.org/10.1172/JCI141500)).

The lesson is that RNA must come from a tissue where the gene is expressed; a blood sample cannot test a gene expressed only in muscle or brain.

**Long reads** resolve what short reads cannot: repeat expansions, SVs in segmental duplications, phasing of compound heterozygous variants, and methylation (imprinting disorders, epivariations) in one assay. A systematic review of 9 studies with 646 previously unresolved cases reported a yield of 4.5% (29 cases), mostly SVs, combined SV and SNV events, and methylation changes in regions poorly covered by exome sequencing ([Ibrahim et al. 2026](https://doi.org/10.3389/fgene.2026.1809097)). The small yield, from a few small and heterogeneous studies, is the honest summary: long reads add a few percent, not a doubling. Complete genomes and graph references are covered in [telomere-to-telomere and pangenomes](../../t2t-pangenome/3-advanced/#34-clinical-relevance).

## 3.10 Ancestry bias, VUS rates and population-matched references

When reference data come mostly from European people, two errors follow: variants common in other populations look rare (so PM2 and PP3 push them toward pathogenic), and clinically relevant variation in underrepresented populations is called uncertain.

- **Misclassification.** In hypertrophic cardiomyopathy, several variants originally reported as pathogenic were common in people of African ancestry and were reclassified as benign; the patients who had received positive reports were of African or unspecified ancestry, and simulations showed that even a small number of Black Americans in control cohorts would have prevented the errors ([Manrai et al. 2016](https://doi.org/10.1056/NEJMsa1507092)).
- **VUS burden.** In 1,689,845 people tested with hereditary-disease panels, 41.0% had at least one VUS, and more VUS were found per sequenced gene in people who were not European White; of 37,699 unique VUS later reclassified, 80.2% became benign or likely benign ([Chen et al. 2023](https://doi.org/10.1001/jamanetworkopen.2023.39571)). Separately, a hereditary-cancer laboratory reclassified 24.9% of its reported VUS over about a decade, 91.2% of reclassified unique VUS being downgraded ([Mersch et al. 2018](https://doi.org/10.1001/jama.2018.13152)).
- **What fixes it.** Local reference data ([Chapter 1 on Asian and Vietnamese reference data](../../genetic-variation/3-advanced/#38-asian-and-vietnamese-reference-data)): VN1K ([Tran et al. 2026](https://doi.org/10.1038/s41467-026-75375-0)) for Kinh frequencies, gnomAD East Asian only as a proxy (section 3.3 shows the limits of both), and sharing classifications of local variants to ClinVar.

## 3.11 ClinVar conflicts and VUS reclassification

ClinVar ([Landrum et al. 2018](https://doi.org/10.1093/nar/gkx1153)) aggregates submissions; a variant with different classifications from different laboratories is "conflicting". Causes are different evidence (one laboratory had a family another did not), different guideline versions, and different application of the same criterion. In a four-laboratory comparison of 6,169 variants, 88.3% were initially concordant; of 242 reassessed discordant variants, 87.2% were resolved by re-evaluation with current criteria and data sharing, raising concordance to 91.7% ([Harrison et al. 2017](https://doi.org/10.1038/gim.2017.14)).

Prefer expert-panel (3-star) or practice-guideline (4-star) entries, check the date (an old classification predates the SVI refinements) and re-score rather than copy.

## 3.12 Secondary findings and newborn genome sequencing

**Secondary findings.** When exome or genome sequencing is done for another reason, ACMG recommends actively looking in a defined list of genes whose pathogenic variants have actionable consequences (cancer predisposition, cardiomyopathy and arrhythmia, familial hypercholesterolaemia, others). The current list is SF v3.3 ([Lee et al. 2025](https://doi.org/10.1016/j.gim.2025.101454)), which added three genes (*ABCD1*, *CYP27A1*, *PLN*) to the 81 of v3.2 ([Miller et al. 2023](https://doi.org/10.1016/j.gim.2023.100866)). Only pathogenic and likely pathogenic variants are returned; consent for secondary findings is a separate decision. Tumour–normal sequencing raises the same issue ([cancer genomics](../../cancer-genomics/)).

**Newborn genome sequencing.** The GUARDIAN study screened newborns for 156 early-onset conditions with established interventions: in its first 4,000 infants, 3.7% were screen-positive, and treatable conditions not on conventional screening were found ([Ziegler et al. 2025](https://doi.org/10.1001/jama.2024.19662)). Whether this improves outcomes is not yet known; see [new directions, section 11](../../new-directions/#10-newborn-genome-sequencing). For interpretation the stakes differ from diagnostic testing: the prior probability that a variant in an unselected infant is disease-causing is far below the 10% of the points model, so evidence thresholds, penetrance data and gene lists have to be set for screening, not for referral.

## 3.13 Gene discovery: burden tests and enrichment

When no known gene explains a family, the question changes from classifying a variant to *proving a gene*. Gene–disease validity is graded with the ClinGen framework ([Strande et al. 2017](https://doi.org/10.1016/j.ajhg.2017.04.015)), which scores genetic evidence (case-level variants, segregation, case–control) and experimental evidence (function, models, rescue) into the classes definitive, strong, moderate, limited, no reported evidence and conflicting. Statistical support comes from three designs:

- **De novo enrichment** in trios (section 3.4).
- **Rare-variant burden tests**: collapse qualifying rare variants in a gene (for example LoF and predicted-damaging missense below a frequency cut) and compare carrier counts between cases and controls. Burden testing across 57,000 genomes in the 100,000 Genomes pilot found three new disease genes and 19 new associations ([Smedley et al. 2021](https://doi.org/10.1056/NEJMoa2035790)); in 394,841 exomes from a large population cohort, gene-based tests across 4,529 phenotypes show that discovery is tightly linked to allele frequency and deleteriousness ([Karczewski et al. 2022](https://doi.org/10.1016/j.xgen.2022.100168)).
- **Segregation** in large families, then functional work.

## 3.14 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Bayesian evidence combination (points) | Evidence types are independent; odds scale exponentially; prior $\pi = 0.10$ | Final classification from many criteria | ACMG/AMP with [Tavtigian et al. 2020](https://doi.org/10.1002/humu.24088); ClinGen specifications | Prior is fixed; dependent evidence (PM2 and PP4) double counts |
| Calibrated predictor (local posterior) | Scores map to likelihood ratios on a labelled reference set | PP3/BP4 strength | REVEL, AlphaMissense, VARITY, BayesDel with [Pejaver et al. 2022](https://doi.org/10.1016/j.ajhg.2022.10.013) | Training leakage; reference prior differs from clinical prior |
| Maximum credible allele frequency | Disease prevalence, heterogeneity and penetrance bound a causal allele's frequency | Frequency filters; BS1 | [Whiffin et al. 2017](https://doi.org/10.1038/gim.2017.26); gnomAD filtering AF | Inputs (prevalence, penetrance) often uncertain; ancestry-group coverage |
| Gene–disease validity curation | Semi-quantitative scoring of genetic and experimental evidence | Which genes can be reported | ClinGen framework ([Strande et al. 2017](https://doi.org/10.1016/j.ajhg.2017.04.015)) | Expert time; lags the literature |
| Phenotype similarity and likelihood ratio | HPO annotations are complete and specific; disease profiles are accurate | Ranking genes in a patient | Exomiser, LIRICAL | Poor phenotyping, rare diseases with no profile |
| LOD / co-segregation likelihood ratio | Mendelian inheritance; known penetrance | PP1/BS4 | [Jarvik and Browning 2016](https://doi.org/10.1016/j.ajhg.2016.04.003); ClinGen points heuristic | Ascertainment bias; needs several genotyped relatives |
| De novo enrichment (Poisson with mutation-rate model) | Gene-specific mutability is known | Gene discovery; PS2/PM6 | [Kaplanis et al. 2020](https://doi.org/10.1038/s41586-020-2832-5) | Needs trios; incomplete penetrance weakens signal |
| Rare-variant burden tests | Cases carry more qualifying variants than controls | Gene discovery | SKAT-O, REGENIE gene tests, Exomiser burden | Matching controls; ancestry confounding |
| Expression outlier / splicing outlier tests (negative binomial, autoencoder) | Controls define normal expression and splicing | Functional evidence from RNA | OUTRIDER, FRASER | Tissue must express the gene; needs controls from the same tissue |
| CNV point scoring | Additive evidence in five sections | Constitutional CNVs | ClassifyCNV, AnnotSV | Depends on dosage-gene curation; exome CNVs are noisy |

**Which to choose.** For a single variant, score with the points model and the ClinGen specification for that gene; choose the predictor from a calibrated list, not by a developer's default. For a patient with a candidate list, rank with Exomiser or LIRICAL first and classify only the top few. For an unsolved case, ask whether the *assay* or the *knowledge* is missing: reanalysis fixes the second, RNA-seq or long reads the first. For gene discovery, show de novo enrichment or burden *and* functional evidence; one without the other rarely reaches "definitive".
