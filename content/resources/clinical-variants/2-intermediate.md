---
title: "2. Intermediate: the workflow"
linkTitle: "Intermediate"
weight: 2
math: true
---

## 2.1 From phenotype to report

| Step | Tool | Why | Pitfall |
|---|---|---|---|
| 1. Describe the patient | HPO terms (clinician curation), pedigree | Phenotype is the strongest filter for the candidate list | Free-text notes are lost; two or three vague terms add little |
| 2. Sequence | Exome or genome (ideally trio) | In within-cohort comparisons trios were about twice as likely to give a diagnosis as singletons ([Clark et al. 2018](https://doi.org/10.1038/s41525-018-0053-8): odds ratio 2.04) | A singleton cannot confirm de novo or phase compound heterozygotes |
| 3. Call variants | GATK HaplotypeCaller or DeepVariant; CNV callers on depth; SV callers on genomes | SNVs, indels, CNVs and SVs need different callers | Exome CNV calls are noisier than array or genome calls; validate before reporting |
| 4. Annotate | Ensembl VEP; gnomAD; ClinVar; REVEL or AlphaMissense; SpliceAI | Consequence, frequency, prior assertions, predicted impact | Use one transcript policy (MANE Select); a wrong transcript changes PVS1 |
| 5. Filter | Frequency from section 1.5; inheritance model; quality | Cuts millions of variants to tens | A global-frequency filter keeps variants that are common only in the patient's ancestry group; a too-loose filter floods the list, a too-strict one removes true alleles |
| 6. Prioritise | Exomiser, LIRICAL | Ranks genes by phenotype match | Poor HPO input gives poor ranking (section 3.7) |
| 7. Classify | ACMG/AMP criteria and points; ClinGen gene-specific rules | Reproducible class and evidence record | Double counting (PP3 with PVS1; PM2 and PP4 from the same source) |
| 8. Check the gene | ClinGen gene–disease validity | A pathogenic variant in a "limited" gene is not a diagnosis | Old gene lists contain disputed genes |
| 9. Second-tier tests | RNA-seq, long reads, methylation arrays | Resolves VUS and finds what exomes miss (section 3.9) | Sample tissue and expression of the gene must fit |
| 10. Report and re-analyse | Laboratory report; scheduled reanalysis | Knowledge changes every year (section 3.8) | One-time analysis leaves about a tenth of unsolved cases unsolved |

## 2.2 Thresholds that have published sources

Numeric cut-offs in this field are mostly set by laboratories and expert panels. The ones with a citable source are:

| Quantity | Threshold | Source |
|---|---|---|
| BA1 | Allele frequency above 0.05 in a large population dataset; nine named exceptions | [Ghosh et al. 2018](https://doi.org/10.1002/humu.23642) |
| PM2 | Apply at supporting, not moderate | [ClinGen SVI, 2020](https://clinicalgenome.org/site/assets/files/5182/pm2_-_svi_recommendation_-_approved_sept2020.pdf) |
| PP3/BP4 predictors | REVEL, AlphaMissense and others: bands in section 3.2 | [Pejaver et al. 2022](https://doi.org/10.1016/j.ajhg.2022.10.013); [Bergquist et al. 2025](https://doi.org/10.1016/j.gim.2025.101402) |
| Splicing prediction (SpliceAI) | PP3 at 0.2 or more; BP4 at 0.1 or less; applied at supporting | [Walker et al. 2023](https://doi.org/10.1016/j.ajhg.2023.06.002) |
| Functional assay (PS3/BS3) | At least 11 total pathogenic and benign controls for moderate; 10 or fewer for supporting | [Brnich et al. 2019](https://doi.org/10.1186/s13073-019-0690-2) |
| CNV class | Pathogenic 0.99 or more; likely pathogenic 0.90 to 0.98; VUS −0.89 to 0.89 | [Riggs et al. 2020](https://doi.org/10.1038/s41436-019-0686-8) |

Sequencing quality thresholds (depth, genotype quality, allele balance) are not universal: set them from your own validation against a truth set such as GIAB.

## 2.3 Decision rules

- Never classify from a single database entry: read ClinVar's review status and the underlying evidence.
- Test BA1, BS1 and PM2 on the highest-frequency ancestry group, not the global frequency.
- Count each piece of evidence once: PP3 is not combined with PVS1, and rarity should not be counted again through PP4.
- A VUS is a result, not a failure. Report it with the evidence that would move it (an RNA study, a second family) and put it on a reanalysis schedule.

## 2.4 Try it on real data

**Goal.** From the public ClinVar release, count how many assertions would count as reliable (pathogenic or likely pathogenic with at least two stars), check which of them lie in genes with ClinGen gene–disease validity, and then annotate one well-known variant end to end (ClinVar, Ensembl VEP, gnomAD). The variant is HBB c.79G>A (p.Glu27Lys, the haemoglobin E allele, rs33950507, GRCh38 11:5226943 C>T), a well-known haemoglobinopathy allele in Southeast Asia, which makes it a good test of the advice to look at the highest-frequency group.

**Data and machine.** Four files from section 1.6: ClinVar GRCh38 VCF (202 MB) and its index, ClinGen gene–disease validity CSV (1.1 MB) and dosage TSV (0.25 MB). Python 3.10 or later with `pysam` 0.22 or later and `requests`. Any laptop works; streaming the 4.6 million ClinVar records used about 15 MB of memory (steps 2 and 3 were run on 8 December 2026 against the 2026-11-29 release; the ClinVar pass took about 30 s of CPU time and 4 min of wall time on a shared, network-backed disk).

**Step 1: download.**

```bash
mkdir -p clinvar_demo && cd clinvar_demo
BASE=https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38
wget -q $BASE/clinvar.vcf.gz $BASE/clinvar.vcf.gz.tbi
wget -q -O dosage.tsv https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv
wget -q -O validity.csv https://search.clinicalgenome.org/kb/gene-validity/download
```

**Step 2: summarise ClinVar and join the ClinGen tables.** Save as `summarise.py` and run `python3 -I summarise.py`.

```python
import csv, gzip
from collections import Counter

STARS = {"practice_guideline": 4, "reviewed_by_expert_panel": 3,
         "criteria_provided,_multiple_submitters,_no_conflicts": 2,
         "criteria_provided,_single_submitter": 1}
PLP = {"Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"}

# genes with a Definitive, Strong or Moderate ClinGen gene-disease curation
with open("validity.csv", newline="") as fh:
    valid = {r[0] for r in csv.reader(fh) if len(r) > 6 and r[6] in {"Definitive", "Strong", "Moderate"}}
# genes with haploinsufficiency score 3 (sufficient evidence)
with open("dosage.tsv") as fh:
    hi3 = {r[0] for r in csv.reader(fh, delimiter="\t") if r and not r[0].startswith("#") and r[4] == "3"}

n, sig, plp = 0, Counter(), Counter()
with gzip.open("clinvar.vcf.gz", "rt") as fh:
    for line in fh:
        if line[0] == "#":
            continue
        info = dict(kv.split("=", 1) for kv in line.split("\t", 8)[7].split(";") if "=" in kv)
        n += 1
        sig[info.get("CLNSIG", "")] += 1
        if info.get("CLNSIG") in PLP and STARS.get(info.get("CLNREVSTAT"), 0) >= 2:
            plp[info.get("GENEINFO", "").split(":")[0]] += 1   # first gene listed

print("records:", n, "| top classes:", sig.most_common(4))
print("P/LP, >=2 stars:", sum(plp.values()), "in", len(plp), "genes")
print("  in genes with Definitive/Strong/Moderate validity:", sum(v for g, v in plp.items() if g in valid))
print("ClinGen HI score 3 genes:", len(hi3), "| with a P/LP >=2-star record:", len(hi3 & set(plp)))
```

**Step 3: annotate one variant.** Save as `hbe.py` in the same folder.

```python
import pysam, requests

chrom, pos, ref, alt = "11", 5226943, "C", "T"      # GRCh38; rs33950507, HBB c.79G>A

for line in pysam.TabixFile("clinvar.vcf.gz").fetch(chrom, pos - 1, pos):      # 1. ClinVar
    f = line.split("\t")
    if f[3] == ref and f[4] == alt:
        info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
        print("ClinVar:", info["CLNSIG"], "|", info["CLNREVSTAT"])

vep = requests.post("https://rest.ensembl.org/vep/human/region",                # 2. Ensembl VEP
                    json={"variants": [f"{chrom} {pos} . {ref} {alt} . . ."], "hgvs": 1, "mane": 1},
                    headers={"Accept": "application/json"}, timeout=60).json()[0]
for t in vep["transcript_consequences"]:
    if t.get("mane_select"):
        print("VEP:", t["transcript_id"], t["consequence_terms"], t["hgvsc"], t["hgvsp"])

q = '{ variant(variantId: "11-5226943-C-T", dataset: gnomad_r4) { exome { ac an populations { id ac an } } } }'
ex = requests.post("https://gnomad.broadinstitute.org/api", json={"query": q}, timeout=60).json()["data"]["variant"]["exome"]
print("gnomAD v4 exomes global AF: %.5f" % (ex["ac"] / ex["an"]))                # 3. gnomAD
for p in ex["populations"]:
    if p["id"] in ("eas", "sas", "nfe", "afr"):
        print("  ", p["id"], p["ac"], p["an"], "%.5f" % (p["ac"] / p["an"]))
```

**What to expect (as run in December 2026; counts change with each monthly release).**

- Step 2 reads 4,621,475 records; about 2.39 million are `Uncertain_significance` and 1.14 million `Likely_benign`, which is the typical shape of ClinVar. 105,756 records are pathogenic or likely pathogenic with at least two stars, of which 94,133 (89%) fall in genes with a Definitive, Strong or Moderate ClinGen curation. The dosage file lists 1,542 genes, 425 with haploinsufficiency score 3, and 417 of those 425 have at least one such ClinVar record.
- Step 3 prints `Pathogenic | criteria_provided,_multiple_submitters,_no_conflicts`; the MANE Select transcript ENST00000335295 with `c.79G>A` and `p.Glu27Lys`; and a gnomAD exome allele frequency of 0.00020 globally, 0.00225 in South Asian (194 of 86,248 chromosomes), 0.00058 in East Asian (23 of 39,690) and 0.00001 in non-Finnish European (8 of 1,111,578) groups.
- Reading the result: the variant is far below any BA1 or BS1 threshold even in its highest-frequency group, so frequency does not argue against it, yet the gnomAD East Asian group is not a Southeast Asian reference and says little about Vietnamese frequency. This is the gap that local references such as VN1K fill (section 3.10).
- If the numbers differ by a few percent from those above, the release has changed; if step 3 fails with an HTTP error, the public APIs are rate limited, so wait a minute and re-run.
