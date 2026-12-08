---
title: "2. Intermediate: the workflow"
linkTitle: "Intermediate"
weight: 2
math: true
---

{{< figure src="images/guide/g9_workflow.png" caption="**Fig. 9.3 | A tumour–normal analysis workflow.** Tumour and normal reads are aligned, deduplicated and recalibrated together (nf-core/sarek). SNVs and indels (Mutect2 with a panel of normals and a germline resource), structural variants (GRIDSS2, Manta) and copy number, purity and ploidy (ASCAT, FACETS, PURPLE) are called separately. They meet again in mutational signatures (SigProfiler; COSMIC v3.5), clonality (cancer cell fractions from VAF and copy number; PyClone-VI) and annotation (VEP), ending in clinical tiers (OncoKB, CIViC; AMP/ASCO/CAP). Schematic." >}}

| Step | Tools | Notes |
|---|---|---|
| Pipeline | nf-core/sarek ([Hanssen et al. 2024](https://doi.org/10.1093/nargab/lqae031)) | Germline and somatic, WGS/WES/panels |
| SNV/indel | Mutect2 with a panel of normals and a germline resource; Strelka2 ([Kim et al. 2018](https://doi.org/10.1038/s41592-018-0051-x)) | Strelka2 has had few recent releases |
| SV | GRIDSS2 ([Cameron et al. 2021](https://doi.org/10.1186/s13059-021-02423-x)), Manta | |
| Copy number and purity | ASCAT ([Van Loo et al. 2010](https://doi.org/10.1073/pnas.1009843107)), FACETS ([Shen and Seshan 2016](https://doi.org/10.1093/nar/gkw520)), PURPLE ([Priestley et al. 2019](https://doi.org/10.1038/s41586-019-1689-y)) | Fit purity and ploidy jointly |
| Signatures | SigProfiler, against COSMIC ([Alexandrov et al. 2020](https://doi.org/10.1038/s41586-020-1943-3)) | COSMIC v3.5 is current (2025) |
| HRD | HRDetect ([Davies et al. 2017](https://doi.org/10.1038/nm.4292)), CHORD | Combine SBS3, deletions at microhomology and rearrangement signatures |
| Truth sets | SEQC2 HCC1395 ([Fang et al. 2021](https://doi.org/10.1038/s41587-021-00993-6)); GIAB HG008 tumour–normal | Benchmark before deploying |

**Filters that matter.** A panel of normals (PoN) removes recurrent artefacts and common germline variants; a germline resource (gnomAD) supplies the prior that a variant is inherited; orientation-bias filters remove FFPE (C>T) and oxidation (G>T) artefacts; contamination estimates (GATK CalculateContamination) adjust for cross-sample DNA.

**Pitfalls.**

- Tumour-in-normal contamination (common in leukaemia and when "normal" tissue is adjacent) removes true calls.
- Clonal haematopoiesis puts somatic mutations (*DNMT3A*, *TET2*) in the "normal" blood.
- Tumour-only sequencing leaves rare germline variants in the call set, more so for ancestries underrepresented in gnomAD.
- A purity/ploidy fit can land on a wrong solution with all copy numbers doubled; check it against the VAF of clonal mutations.

## 2.1 Try it on real data

**Dataset.** SEQC2 WES replicate `FD_T_1` (HCC1395 tumour) and `FD_N_1` (HCC1395BL normal), GRCh38 (`GRCh38.d1.vd1`) BWA alignments, BioProject PRJNA489865. The two BAMs are 3.6 GB and 3.4 GB. To keep the run small, only chr20 and chr22 are sliced out of the remote files: within those two chromosomes the exome targets (covered by the SEQC2 exome BED) and the high-confidence regions contain 69 truth SNVs; the whole exome has 1,159 (counted from the v1.2.1 SNV truth VCF, December 2026). Assumed tools: GATK 4.6, samtools 1.19, bcftools 1.19, bedtools 2.31. Assumed machine: 8 cores, 32 GB, about 15 GB of free disk; the downloads are about 6.5 GB (reference 2.9 GB, gnomAD resource 3.2 GB, slices a few hundred MB) and the calling takes roughly 20–40 minutes. None of the commands below were executed here: check every output against the sanity checks.

**Step 1: download references and truth.**

```bash
B=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG
G=https://storage.googleapis.com/gatk-best-practices/somatic-hg38
mkdir -p ref truth slices && cd ref
wget $B/technical/reference_genome/GRCh38/GRCh38.d1.vd1.{fa,fa.fai,dict}
wget $G/af-only-gnomad.hg38.vcf.gz{,.tbi} $G/1000g_pon.hg38.vcf.gz{,.tbi} \
     $G/small_exac_common_3.hg38.vcf.gz{,.tbi}
wget $B/technical/reference_genome/Exome_Target_bed/S07604624_Covered_human_all_v6_plus_UTR.liftover.to.hg38.bed6.gz
cd ../truth
wget $B/release/latest/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz \
     $B/release/latest/High-Confidence_Regions_v1.2.bed
```

**Step 2: slice two chromosomes from the remote BAMs.** The index files are named `*.bai` (without `.bam`), so they are downloaded and passed explicitly with `-X`.

```bash
cd ../slices
for S in T N; do
  wget $B/data/WES/WES_FD_${S}_1.bwa.dedup.bai
  samtools view -b -X $B/data/WES/WES_FD_${S}_1.bwa.dedup.bam \
      WES_FD_${S}_1.bwa.dedup.bai chr20 chr22 > FD_${S}.bam
  samtools index FD_${S}.bam
done
# sample names (SM tags) are needed by Mutect2
NSM=$(samtools view -H FD_N.bam | grep -m1 '^@RG' | tr '\t' '\n' | sed -n 's/^SM://p')
echo "normal sample name: $NSM"
```

**Step 3: call and filter (tumour–normal, PoN, germline resource, orientation bias, contamination).**

```bash
R=../ref/GRCh38.d1.vd1.fa; G=../ref
gatk Mutect2 -R $R -I FD_T.bam -I FD_N.bam -normal "$NSM" \
  --germline-resource $G/af-only-gnomad.hg38.vcf.gz \
  --panel-of-normals $G/1000g_pon.hg38.vcf.gz \
  --f1r2-tar-gz f1r2.tar.gz -L chr20 -L chr22 -O unfiltered.vcf.gz
gatk LearnReadOrientationModel -I f1r2.tar.gz -O read-orientation-model.tar.gz
for S in T N; do
  gatk GetPileupSummaries -I FD_$S.bam -V $G/small_exac_common_3.hg38.vcf.gz \
    -L chr20 -L chr22 -O $S.pileups.table
done
gatk CalculateContamination -I T.pileups.table -matched N.pileups.table \
  -O contamination.table
gatk FilterMutectCalls -R $R -V unfiltered.vcf.gz \
  --contamination-table contamination.table \
  --ob-priors read-orientation-model.tar.gz -O filtered.vcf.gz
```

**Step 4: score against the truth set.** The evaluation region is the intersection of the exome targets, the SEQC2 high-confidence regions and the two chromosomes.

```bash
zcat ../ref/S07604624*.bed6.gz | cut -f1-3 \
  | bedtools intersect -a - -b ../truth/High-Confidence_Regions_v1.2.bed \
  | awk '$1=="chr20" || $1=="chr22"' | sort -k1,1 -k2,2n > eval.bed
bcftools view -f PASS -v snps -T eval.bed filtered.vcf.gz -Oz -o calls.snv.vcf.gz
bcftools view -v snps -T eval.bed ../truth/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz \
  -Oz -o truth.snv.vcf.gz
bcftools index -t calls.snv.vcf.gz; bcftools index -t truth.snv.vcf.gz
bcftools isec -p isec calls.snv.vcf.gz truth.snv.vcf.gz
FP=$(grep -vc '^#' isec/0000.vcf); FN=$(grep -vc '^#' isec/0001.vcf)
TP=$(grep -vc '^#' isec/0002.vcf)
echo "TP=$TP FP=$FP FN=$FN"
awk -v tp=$TP -v fp=$FP -v fn=$FN 'BEGIN{printf "precision %.3f recall %.3f\n", tp/(tp+fp), tp/(tp+fn)}'
```

**Step 5: cohort context from cBioPortal.** This block was run (December 2026) and prints the sequenced-sample count and mutation frequencies for three genes in TCGA-BRCA.

```python
import requests, pandas as pd
API = "https://www.cbioportal.org/api"
study = "brca_tcga_pan_can_atlas_2018"
prof, slist = f"{study}_mutations", f"{study}_sequenced"
n = len(requests.get(f"{API}/sample-lists/{slist}/sample-ids").json())
rows = []
for sym, eid in {"TP53": 7157, "PIK3CA": 5290, "CDH1": 999}.items():
    m = requests.get(f"{API}/molecular-profiles/{prof}/mutations",
        params={"sampleListId": slist, "entrezGeneId": eid,
                "projection": "SUMMARY"}).json()
    rows.append((sym, len({x["sampleId"] for x in m}), len(m)))
df = pd.DataFrame(rows, columns=["gene", "mutated_samples", "mutations"])
df["freq_pct"] = (100 * df.mutated_samples / n).round(1)
print(n); print(df)
```

**Step 6: refit COSMIC signatures on a public catalogue.** The 21-genome breast cancer catalogue ships inside SigProfilerExtractor; SigProfilerAssignment refits it against COSMIC v3.4. Installed with `pip install SigProfilerAssignment SigProfilerExtractor` (run in December 2026, two worker processes, a few minutes).

```python
from SigProfilerAssignment import Analyzer as Analyze
from SigProfilerExtractor import sigpro as sig
import pandas as pd

matrix = sig.importdata("matrix")          # Samples_SBS.txt, 96 rows x 21 samples
Analyze.cosmic_fit(matrix, "sbs_fit", input_type="matrix", genome_build="GRCh37",
                   cosmic_version=3.4, make_plots=False)
act = pd.read_csv("sbs_fit/Assignment_Solution/Activities/Assignment_Solution_Activities.txt",
                  sep="\t", index_col=0)    # samples x signatures
print(act.sum().sort_values(ascending=False).head(5))
```

In the run, the largest total activities were SBS13 (about 44,700 mutations), SBS2 (40,600), SBS5 (29,000) and SBS3 (22,700): the two APOBEC signatures, the clock-like SBS5 and the homologous-recombination-deficiency signature SBS3, which is the pattern expected in breast cancer (section 1.5). For de novo extraction of new signatures replace `cosmic_fit` with `sig.sigProfilerExtractor("matrix", "sbs_extract", matrix, minimum_signatures=1, maximum_signatures=5)`; this takes much longer and needs many samples to be stable (not executed here).

**Sanity checks.**

- Step 4: `TP + FN` should be close to 69 (the truth SNVs in the evaluation region). Recall is limited by the exome depth of this replicate; a recall near zero means a contig-naming or sample-name mismatch, not a weak caller. Report precision and recall for SNVs only: the indel truth set needs its own evaluation (left-aligned, normalised).
- Step 5 output at the time of writing: 1,066 sequenced samples; *TP53* in 347 samples (32.6%), *PIK3CA* in 347 (32.6%), *CDH1* in 130 (12.2%).
