---
title: "9. Cancer genomics"
linkTitle: "9. Cancer genomics"
weight: 9
math: true
---

Somatic variants, tumour purity and copy number, mutational signatures, clonal evolution, actionability and liquid biopsy.

## 1. Beginner

### 1.1 What is measured

{{< figure src="images/guide/g9_overview.jpg" caption="**Fig. 9.1 | Tumour–normal sequencing, clonal evolution and liquid biopsy.** **a**, A tumour biopsy mixes tumour, stromal and immune cells (purity) and is sequenced together with a matched normal blood sample; somatic mutations are specific to the tumour, whereas germline variants are inherited and present in both. **b**, Truncal mutations arise in the founding clone and are present in every tumour cell; subclonal mutations mark later branches. **c**, Circulating tumour DNA (ctDNA; red) is a small fraction of the cell-free DNA in plasma." >}}

A **somatic** variant is present in tumour cells but absent from the person's normal tissue. Sequencing a tumour and a matched normal (usually blood) and subtracting is the standard design. Three numbers shape every somatic call:

- **Purity** $p$: the fraction of cells in the sample that are tumour.
- **Copy number** $CN_t$ of the locus in tumour cells (2 in a diploid region).
- **Multiplicity** $m$: how many of those copies carry the mutation.

### 1.2 Worked example: expected VAF and cancer cell fraction

A heterozygous clonal mutation ($m = 1$) in a diploid region ($CN_t = 2$), purity 0.6. The fraction of all DNA copies that carry the mutation is

$$
\mathrm{VAF} = \frac{p \, m}{p \, CN_t + 2(1 - p)} = \frac{0.6 \times 1}{0.6 \times 2 + 2 \times 0.4} = \frac{0.6}{2.0} = 0.30 .
$$

Reversing the formula gives the **cancer cell fraction** (CCF), the share of tumour cells that carry the mutation:

$$
\mathrm{CCF} = \frac{\mathrm{VAF}\,\big[p\, CN_t + 2(1-p)\big]}{p\, m}.
$$

An observed VAF of 0.15 at the same locus gives CCF = $0.15 \times 2.0 / 0.6 = 0.5$: the mutation is subclonal, present in half of the tumour cells.

{{< figure src="images/guide/g9_vaf_sig.png" caption="**Fig. 9.2 | Variant allele fractions and a mutational signature.** **a**, Variant allele fractions (VAF) of 1,200 clonal and 600 subclonal (cancer cell fraction 0.4) heterozygous mutations in a diploid tumour of purity 0.6; dashed lines, expected VAFs of 0.30 (clonal) and 0.12 (subclonal). **b**, 96-channel substitution profile dominated by C>T changes at CpG contexts, the shape of the clock-like signature SBS1. Data are simulated and are not taken from COSMIC." >}}

The clonal peak also estimates purity: in a diploid region, $p = 2 \times \mathrm{VAF}_{\text{clonal}} = 0.6$. Copy-number callers do the same jointly across the genome.

### 1.3 Worked example: can we detect it? (depth and power)

A caller needs, say, at least 3 reads with the alternate allele. With a true VAF of 0.10, the number of ALT reads at depth $n$ is binomial, so

| Depth | P(≥ 3 ALT reads), VAF 0.10 | VAF 0.05 |
|---|---|---|
| 30× | 0.59 | 0.19 |
| 60× | 0.95 | 0.58 |
| 100× | 1.00 | 0.88 |

At purity 0.2, a clonal heterozygous mutation has VAF 0.10, so a 30× tumour genome misses four in ten of them. Tumour depth should be chosen from the expected purity and the smallest clone you care about.

### 1.4 Worked example: reading copy number from logR and BAF

Copy-number callers use two signals over germline heterozygous SNPs: **logR** (total depth relative to normal) and **BAF** (fraction of reads carrying the B allele). At purity 0.6:

- **Single-copy loss** ($CN_t = 1$): total copies $0.6 \times 1 + 0.4 \times 2 = 1.4$, so logR $= \log_2(1.4/2) = -0.51$; the retained allele has BAF $= (0.6 + 0.4)/1.4 = 0.71$, so heterozygous SNPs split into bands at 0.29 and 0.71.
- **Copy-neutral LOH** ($CN_t = 2$, both copies from one parent): logR $= 0$, but BAF splits to 0.20 and 0.80, because only the normal cells still carry the lost allele.
- **Gain to 4 copies**: a mutation's VAF depends on how many copies carry it: $m = 1, 2, 3$ give 0.19, 0.38, 0.56. Mutations on 2 of 4 copies arose before the gain; those on 1 copy arose after it. This is how mutations are timed against copy-number events ([Gerstung et al. 2020](https://doi.org/10.1038/s41586-019-1907-7)).

ASCAT, FACETS and PURPLE fit purity and ploidy so that all segments land on integer copy numbers at once.

### 1.5 Mutational signatures

Each single-base substitution is classified by its change (C>A, C>G, C>T, T>A, T>C, T>G) and the two flanking bases: $6 \times 4 \times 4 = 96$ classes. A tumour's 96-class count vector is modelled as a non-negative mixture of signatures,

$$
M \approx S \cdot E,
$$

where $S$ holds the signatures (96 × k) and $E$ the exposures (k × tumours). Signatures point to causes: SBS1 cell-division clock (C>T at CpG; Fig. 9.2b), SBS4 tobacco, SBS7 ultraviolet light, SBS3 homologous-recombination deficiency, SBS22 aristolochic acid, which is widespread in liver cancers in Taiwan and elsewhere in Asia through herbal remedies ([Ng et al. 2017](https://doi.org/10.1126/scitranslmed.aan6446)).

> **Worked example: fitting exposures.** Use three channels to keep the arithmetic small. Signature S1 = (0.7, 0.2, 0.1) and S2 = (0.1, 0.3, 0.6). A tumour has counts (40, 25, 35). Solving $40 = 0.7a + 0.1b$ and $35 = 0.1a + 0.6b$ gives $a = 50$, $b = 50$; the middle channel checks: $0.2 \times 50 + 0.3 \times 50 = 25$. With 96 channels and many signatures, the same problem is solved by non-negative least squares, and with too few mutations (under a few hundred) exposures become unstable: restrict the fit to signatures plausible for the tissue.

### 1.6 Tumour mutational burden

TMB is mutations per megabase of sequence examined. A panel covering 1.1 Mb with 12 qualifying mutations gives $12/1.1 = 10.9$ mutations/Mb, above the 10 mutations/Mb threshold used for pembrolizumab in TMB-high solid tumours ([Marabelle et al. 2020](https://doi.org/10.1016/S1470-2045%2820%2930445-9)). TMB is not comparable across panels without calibration: footprint, germline filtering and which variants count all change it.

### 1.7 Public datasets for practice

| Dataset | Accession | What it is | Size | Good for |
|---|---|---|---|---|
| SEQC2 HCC1395 tumour and HCC1395BL normal | BioProject PRJNA489865; data and truth sets at `ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG` | Breast cancer cell line and a matched B-lymphoblastoid line, sequenced by several centres as WGS, WES and panels; truth release v1.2.1 lists 39,447 SNVs and 1,625 indels (counted from the VCFs, December 2026) | WES BAMs 3.4–35 GB each; WGS BAMs 60–110 GB; truth VCFs under 5 MB | Benchmarking somatic SNV/indel callers and filters |
| GIAB HG008 (and HG009) | `ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data_somatic/HG008` | Pancreatic cancer cell line with matched normal tissue; multi-technology data and ongoing somatic benchmark work (see the `README_HG008.md` in that directory) | Tens to hundreds of GB; choose a sub-directory | Tumour–normal benchmarking beyond short reads |
| TCGA-BRCA, PanCancer Atlas | cBioPortal study `brca_tcga_pan_can_atlas_2018` | 1,066 breast tumours in the sequenced sample list, with mutation, copy-number and clinical data | Queried through the API; no download | Cohort-level mutation frequencies |
| GDC open-access somatic data | `api.gdc.cancer.gov` (data release 46.0, 10 August 2026, from the `/status` endpoint) | Masked somatic mutation (MAF) files for TCGA and other programmes | Per file, megabytes | Building your own mutation catalogue per cancer type |
| SigProfiler example catalogue | `Samples_SBS.txt`, shipped inside the SigProfilerExtractor Python package | 21 breast cancer genomes × 96 substitution classes (the file also exists as `21_breast_WGS_substitutions.mat`) | Under 100 kB | Signature refitting and extraction in minutes |

## 2. Intermediate: the workflow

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

### 2.1 Try it on real data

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

## 3. Advanced

### 3.1 Calling across technologies

DeepSomatic ([Park et al. 2025](https://doi.org/10.1038/s41587-025-02839-x)) extends DeepVariant to tumour–normal and tumour-only calling on Illumina, PacBio and ONT data, including FFPE. Rankings of somatic callers depend on purity, depth and region; benchmark on a truth set close to your samples. Calling on CHM13 reduces false-positive somatic SVs in regions that GRCh38 represents badly.

### 3.2 Clonal evolution

Cluster mutations by CCF to infer clones (PyClone-VI, [Gillis and Roth 2020](https://doi.org/10.1186/s12859-020-03919-2)), then order clones into a tree using the pigeonhole rule: a child clone's CCF cannot exceed its parent's, and two sibling clones' CCFs cannot sum to more than their parent's. Multi-region sequencing, as in TRACERx ([Jamal-Hanjani et al. 2017](https://doi.org/10.1056/NEJMoa1616288)), separates mutations shared by all regions (truncal) from regional ones. Pan-cancer whole genomes: PCAWG ([2020](https://doi.org/10.1038/s41586-020-1969-6)); timing of driver mutations and whole-genome doubling across PCAWG: [Gerstung et al. 2020](https://doi.org/10.1038/s41586-019-1907-7).

### 3.3 Actionability

Variants are tiered by clinical evidence using the AMP/ASCO/CAP guideline ([Li et al. 2017](https://doi.org/10.1016/j.jmoldx.2016.10.002)): tier I strong clinical significance, II potential, III unknown, IV benign or likely benign. Evidence comes from OncoKB ([Chakravarty et al. 2017](https://doi.org/10.1200/PO.17.00011)) and CIViC ([Griffith et al. 2017](https://doi.org/10.1038/ng.3774)). Germline findings in a tumour–normal pair need their own consent and reporting pathway.

### 3.4 Liquid biopsy

Tumour DNA circulates in plasma (ctDNA), often below 1% of cell-free DNA. Three families of methods:

- **Targeted mutation detection** with error suppression: CAPP-Seq ([Newman et al. 2014](https://doi.org/10.1038/nm.3519)) with unique molecular identifiers and consensus reads.
- **Fragmentomics**: fragment-size and position patterns genome-wide, as in DELFI ([Cristiano et al. 2019](https://doi.org/10.1038/s41586-019-1272-6)).
- **Methylation** of cfDNA, which also reveals tissue of origin (see [DNA methylation](../dna-methylation/#34-reference-atlases-and-cfdna)).

> **Worked example: why minimal residual disease tests track many mutations.** 10 ng of cfDNA holds about $10\,\text{ng} / 3.3\,\text{pg} \approx 3{,}000$ haploid genome copies. At a tumour fraction of 0.1%, a heterozygous mutation is present on about $3000 \times 0.001 \times 0.5 = 1.5$ molecules, so with Poisson sampling there is a $e^{-1.5} = 22\%$ chance that not a single mutant molecule is in the tube, whatever the sequencing depth. Tracking 20 patient-specific mutations raises the expected count to 30 molecules and makes a complete miss essentially impossible. This is the logic of tumour-informed assays ([Reinert et al. 2019](https://doi.org/10.1001/jamaoncol.2019.0528)) and of integrating thousands of mutations genome-wide ([Zviran et al. 2020](https://doi.org/10.1038/s41591-020-0915-3)).

Sequence matched white blood cells to remove clonal haematopoiesis variants, which otherwise look like tumour mutations in plasma ([Razavi et al. 2019](https://doi.org/10.1038/s41591-019-0652-7)).

### 3.5 Long-read tumour genomes

Short reads (150 bp) cannot span most repeats, so somatic SVs in repetitive or highly rearranged regions are called from indirect evidence (split reads, read-pair distance, depth). A 15–30 kb PacBio HiFi or ONT read crosses a breakpoint together with the sequence on both sides, which brings four gains:

- **Breakpoint resolution and complex events.** Calling is done with tumour–normal-aware callers such as Sniffles2 in mosaic mode ([Smolka et al. 2024](https://doi.org/10.1038/s41587-023-02024-y)) and nanomonsv, which targets somatic SVs including insertions and retrotransposition ([Shiraishi et al. 2023](https://doi.org/10.1093/nar/gkad526)). A multi-platform benchmark of somatic SV calling in COLO829 gives a reference set and shows how much each platform misses ([Espejo Valle-Inclán et al. 2022](https://doi.org/10.1016/j.xgen.2022.100139)). Review of long-read SV detection in cancer: [Sakamoto et al. 2021](https://doi.org/10.1016/j.csbj.2021.07.030).
- **Chromothripsis.** Here one catastrophic event shatters a chromosome and rejoins the pieces at random ([Stephens et al. 2011](https://doi.org/10.1016/j.cell.2010.11.055)). The signature is tens to hundreds of clustered breakpoints with the copy number oscillating between two states. In PCAWG it was found in more than half of the tumours of several cancer types ([Cortés-Ciriano et al. 2020](https://doi.org/10.1038/s41588-019-0576-7)). Short reads give the breakpoints but not their order; long reads can link several breakpoints on one molecule and so order the fragments.
- **Phased methylation.** A single ONT or HiFi read carries both the SV and the 5mC calls, so methylation can be assigned to the tumour haplotype. In a nanopore cohort of 189 tumours with 41 matched normals, phasing exposed allele-specific methylation (including recurrent regions at *RET* and *CDKN2A*), germline *MLH1* promoter methylation in Lynch syndrome, and *BRCA1* or *RAD51C* promoter methylation as a likely route to homologous-recombination deficiency where no coding driver was found ([O'Neill et al. 2024](https://doi.org/10.1016/j.xgen.2024.100674)).
- **Extrachromosomal DNA (ecDNA).** Circular, acentric amplified DNA drives high-copy oncogene amplification, uneven segregation and rapid resistance. ecDNA-type amplifications are found in a large fraction of tumours across types and carry a worse prognosis ([Kim et al. 2020](https://doi.org/10.1038/s41588-020-0678-2)). AmpliconArchitect builds a breakpoint graph from short-read WGS and searches it for cyclic paths ([Deshpande et al. 2019](https://doi.org/10.1038/s41467-018-08200-y)); CoRAL does the same from long reads with quadratic programming and resolves structures that short reads leave ambiguous ([Zhu et al. 2024](https://doi.org/10.1101/gr.279131.124)). A circular structure is a hypothesis: confirm with a read that spans the head-to-tail junction, or with FISH or Circle-seq.

**Decision rule.** Use short reads for SNVs, indels and CNV at 60–100× in the tumour: long reads are still costlier per base and have a higher indel error rate. Add long reads when the question is an SV or rearrangement (a fusion, an amplicon, a suspected chromothripsis), phased methylation or haplotype, and the sample has enough high-molecular-weight DNA, which FFPE usually does not.

### 3.6 Single-cell copy number and spatial clonal maps

Bulk sequencing returns an average over cells, so a 20% subclone with a one-copy gain is a small shift in logR. Single cells resolve it directly.

- **Single-cell DNA (scDNA).** Shallow whole-genome sequencing of thousands of cells (about 0.01–0.1× each) gives copy number in bins of hundreds of kb ([Navin et al. 2011](https://doi.org/10.1038/nature09807)). Each cell is too sparse for SNVs, so cells are grouped by copy-number profile and clones are phased by tree building. With DLP+ and similar libraries, clone sizes can be tracked through time ([Salehi et al. 2021](https://doi.org/10.1038/s41586-021-03648-3); decomposition and replication state: [Laks et al. 2019](https://doi.org/10.1016/j.cell.2019.10.026)). The main artefacts are doublets (two cells look like a tumour with ploidy 4) and S-phase cells, whose partly replicated genome mimics gains.
- **Copy number from scRNA-seq.** inferCNV ([Tirosh et al. 2016](https://doi.org/10.1126/science.aad0501)) and CopyKAT ([Gao et al. 2021](https://doi.org/10.1038/s41587-020-00795-2)) smooth expression along chromosomal position and call runs of up- or down-regulation relative to normal cells (T cells, fibroblasts) as gains and losses. Numbat adds haplotype-aware allele counts, so that an allelic imbalance supports a copy-number call and copy-neutral LOH becomes visible ([Gao et al. 2022](https://doi.org/10.1038/s41587-022-01468-y)). Expression-only methods cannot call small events, copy-neutral LOH or low-amplitude changes, and a gene-dense region with strong expression programmes can mimic a gain: always include a diploid reference population and check against matched WGS where possible.
- **Spatial maps.** CalicoST infers allele-specific copy number from spatial transcriptomics spots and clusters spots into clones that can be drawn on the tissue ([Ma et al. 2024](https://doi.org/10.1038/s41592-024-02438-9)). Visium-type spots hold several cells, so the signal is a mixture, and the model must estimate spot purity too. The single-cell and spatial chapters cover the expression side.

### 3.7 Germline testing and microsatellite instability in tumour–normal workflows

A tumour–normal pair is also a germline test. About 8% of adults with cancer in a pan-cancer study of 10,389 tumours carried a pathogenic or likely pathogenic germline variant in a cancer-predisposition gene ([Huang et al. 2018](https://doi.org/10.1016/j.cell.2018.03.039)); *BRCA1/2*, *ATM*, *CHEK2*, *PALB2* and the mismatch-repair genes are the usual findings.

- **What to report.** Pathogenic variants in the ACMG secondary findings list (v3.3 is the current version, [Lee et al. 2025](https://doi.org/10.1016/j.gim.2025.101454); v3.2: [Miller et al. 2023](https://doi.org/10.1016/j.gim.2023.100866)) are returned only with consent. Variants in genes that guide treatment (*BRCA1/2* for PARP inhibitors) are reported as part of the clinical indication.
- **How to find them.** Call germline variants from the *normal* BAM (GATK HaplotypeCaller or DeepVariant) and classify with ACMG/AMP criteria. A somatic variant with VAF near 0.5 or 1.0 in both samples is germline; a "somatic" call in a gene with a known germline hotspot deserves a check of the normal.
- **Second hits.** Check the tumour for loss of the other allele (LOH or a somatic mutation). A germline *BRCA2* variant with biallelic loss in the tumour is a stronger biomarker than the variant alone, and the SBS3/HRDetect score gives independent support.
- **Lynch syndrome** (*MLH1*, *MSH2*, *MSH6*, *PMS2*) leaves microsatellite instability (MSI) in the tumour. Constitutional *MLH1* promoter methylation or tumour-only somatic *MLH1* hypermethylation can produce the same MSI pattern: the long-read cohort above saw germline promoter methylation directly.

**MSI calling.** Microsatellites (short tandem repeats) are copied by polymerase that slips; the mismatch-repair system fixes the slips. Without repair, repeat lengths in tumour reads become variable. MSIsensor-pro compares the distribution of repeat lengths at each homopolymer or short-repeat site against a baseline and works without a matched normal ([Jia et al. 2020](https://doi.org/10.1016/j.gpb.2020.02.001)).

> **Worked example: an MSI score.** A WES run evaluates 1,000 microsatellite sites with enough reads. 48 are flagged unstable. The score is the percentage of unstable sites: $48/1000 = 4.8\%$. A score is meaningful only against a threshold calibrated for your assay with IHC or PCR results on the same tumour type; do not borrow a cut-off from another capture kit. Low purity pushes the score down, because normal cells contribute stable repeat lengths, so report purity next to MSI.

### 3.8 Worked example: PPV and NPV of a multi-cancer early detection test

A multi-cancer early detection (MCED) test looks for ctDNA signals (methylation, fragment size) in the plasma of people without symptoms. Its value is set by the **positive predictive value** (PPV), the chance that a positive result is a cancer, and PPV depends strongly on how common cancer is in the tested group.

Take the prospective Vietnamese study of the SPOT-MAS test, with 9,024 eligible asymptomatic adults aged 40 or over: sensitivity 70.83% and specificity 99.71%, with an observed PPV of 39.53% (17 of 43 positives had a cancer confirmed) and NPV of 99.92% ([Nguyen et al. 2025](https://doi.org/10.1186/s12916-025-03929-y)). Let $\mathrm{Se}$ be sensitivity, $\mathrm{Sp}$ specificity and $\pi$ prevalence. Bayes' rule gives

$$
\mathrm{PPV} = \frac{\mathrm{Se}\,\pi}{\mathrm{Se}\,\pi + (1-\mathrm{Sp})(1-\pi)}, \qquad
\mathrm{NPV} = \frac{\mathrm{Sp}\,(1-\pi)}{\mathrm{Sp}\,(1-\pi) + (1-\mathrm{Se})\,\pi}.
$$

For $\pi = 0.005$ (500 cancers per 100,000 people): true positives $= 0.7083 \times 0.005 = 0.003542$; false positives $= 0.0029 \times 0.995 = 0.002886$; PPV $= 0.003542/(0.003542 + 0.002886) = 0.551$. Per 100,000 people that is 354 true positives, 289 false positives and 146 missed cancers. Repeating the arithmetic across prevalences (computed in Python):

| Prevalence | PPV | NPV |
|---|---|---|
| 0.05% | 10.9% | 99.985% |
| 0.1% | 19.7% | 99.971% |
| 0.5% | 55.1% | 99.853% |
| 1% | 71.2% | 99.705% |
| 5% | 92.8% | 98.484% |

The false-positive count barely changes (about 275 to 290 per 100,000) because it is set by specificity, while the true-positive count rises with prevalence. The study's own PPV of 39.5% corresponds to roughly 0.27% prevalence (24 cancers in 9,024 people is implied by 17 detected out of a sensitivity of 70.83%), where the same formula returns 39.8%. Three cautions: sensitivity is much lower for stage I than for later stages in most MCED reports, and confidence intervals here are wide (sensitivity 95% CI 50.8–85.1% on 24 cancers); a positive MCED result needs imaging work-up, whose cost and harm count against the test; and tissue-of-origin accuracy was only 52.9% in this study, so a positive result does not say where to look. SPOT-MAS is a commercial test, and the conflict of interest is real: read the competing-interests statement of the paper and prefer independent replication before generalising. For a comparison with a methylation-based MCED test in a large case–control study, see [Klein et al. 2021](https://doi.org/10.1016/j.annonc.2021.05.806). Fig. 9.4 shows the whole curve and the split of results at 0.5% prevalence.

{{< figure src="images/guide/g9_mced_ppv.png" caption="**Fig. 9.4 | The positive predictive value of a screening test depends on prevalence.** Computed from Bayes' rule with sensitivity 70.83% (the SPOT-MAS value used in the worked example). **a**, PPV against cancer prevalence for four specificities; black point, the observed PPV of 39.5%, which corresponds to a prevalence of about 0.27% at specificity 99.71%. **b**, Expected results per 100,000 people tested at 0.5% prevalence and specificity 99.71%: 354 true positives, 289 false positives and 146 missed cancers (PPV 55.1%). Curves are computed from the formula, not simulated." >}}

### 3.9 Analysis models

| Model | Key assumption | Used for | Tools | Limits |
|---|---|---|---|---|
| Binomial likelihood of ALT reads | Reads are independent draws with probability equal to VAF | Somatic SNV/indel detection, power calculations | Mutect2 (log-odds of somatic vs. error), VarScan | Real noise is overdispersed; the binomial is overconfident |
| Beta-binomial | VAF varies from site to site (Beta prior) | Error-aware SNV calls, panel-of-normals noise, CCF clustering | Mutect2 prior, PyClone-VI, SciClone | Needs a concentration parameter estimated from data |
| CNN on read pileups | Artefacts and true variants have learnable image patterns | Somatic SNV/indel calls across short and long reads | DeepSomatic, NeuSomatic | Training data must resemble your platform and purity |
| HMM or segmentation of logR/BAF | Copy number is piecewise constant between breakpoints | Allele-specific copy number | ASCAT, FACETS, TITAN, PURPLE, circular binary segmentation ([Olshen et al. 2004](https://doi.org/10.1093/biostatistics/kxh008); [Ha et al. 2014](https://doi.org/10.1101/gr.180281.114)) | Short segments, low purity, high ploidy |
| Non-negative matrix factorisation (NMF) | Spectra are non-negative sums of a few processes | De novo signature extraction ([Alexandrov et al. 2013](https://doi.org/10.1016/j.celrep.2012.12.008)); SigProfilerExtractor ([Islam et al. 2022](https://doi.org/10.1016/j.xgen.2022.100179)) | SigProfiler, SignatureAnalyzer | Needs many samples; rank selection is unstable |
| Dirichlet-process mixture (clustering of CCF) | Mutations fall into an unknown number of clones | Clonal architecture ([Roth et al. 2014](https://doi.org/10.1038/nmeth.2883)) | PyClone, PyClone-VI, SciClone | Depends on correct copy number and purity |
| Bayesian purity/ploidy fitting | Copy-number segments sit on integers once purity and ploidy are right | Joint purity/ploidy estimate | ASCAT, PURPLE, Battenberg ([Nik-Zainal et al. 2012](https://doi.org/10.1016/j.cell.2012.04.024)) | Multiple solutions; check with clonal VAF |

**Which to choose.** For SNV calling at low VAF use a beta-binomial or learned model (not a plain binomial); for clones, run a Dirichlet-process or variational mixture on CCFs after copy number is fixed; for signatures, use NMF only for discovery with at least dozens of samples and refit against COSMIC with non-negative least squares for single tumours.

> **Worked example: why the beta-binomial matters.** At depth 60 and a true error rate of 0.002, the chance of at least 3 ALT reads under a binomial is $2.5 \times 10^{-4}$. Allow the error rate to vary between sites as Beta(0.2, 99.8) (same mean 0.002, concentration 100), and the same probability becomes $5.9 \times 10^{-3}$, 24 times higher. Over a 30 Mb exome-sized target that is the difference between a handful and thousands of false candidates, which is why the panel of normals and an overdispersed noise model matter.

### 3.10 Code: cancer cell fraction with an explicit multiplicity

Section 1.2 gave $\mathrm{CCF} = \mathrm{VAF}\,[p\,CN_t + 2(1-p)]/(p\,m)$ and section 1.4 the multiplicity $m$ (copies carrying the mutation). In practice $m$ is unknown; a common choice is the integer $1 \le m \le CN_t$ whose expected VAF makes the observed ALT count most likely, with CCF then capped at 1. This runs as is (NumPy and SciPy).

```python
import numpy as np
from scipy.stats import binom

def expected_vaf(p, cn_t, m):
    return p * m / (p * cn_t + 2 * (1 - p))

def ccf_best_multiplicity(alt, depth, p, cn_t):
    ms = np.arange(1, max(cn_t, 1) + 1)
    loglik = binom.logpmf(alt, depth, expected_vaf(p, cn_t, ms))
    m = int(ms[np.argmax(loglik)])
    ccf = (alt / depth) * (p * cn_t + 2 * (1 - p)) / (p * m)
    return m, min(ccf, 1.0)

# purity 0.6, tumour copy number 4, 19 ALT reads of 100
print([round(expected_vaf(0.6, 4, m), 3) for m in (1, 2, 3)])   # [0.187, 0.375, 0.562]
print(ccf_best_multiplicity(19, 100, 0.6, 4))                   # (1, 1.0)
```

The expected VAFs for $m = 1, 2, 3$ match the 0.19, 0.38, 0.56 of section 1.4. An observed VAF of 0.19 at a 4-copy locus is best explained by one mutant copy, with CCF about 1: a clonal mutation that arose after the gain. Choosing $m$ by maximum likelihood is a point estimate; PyClone-VI instead keeps the uncertainty in $m$ and in CCF.

### 3.11 Code: why a plain binomial under-counts false candidates

The beta-binomial example in section 3.9 can be reproduced with SciPy. The mean error rate is 0.002 in both models; only the between-site spread differs.

```python
from scipy.stats import binom, betabinom

depth, err, conc = 60, 0.002, 100
p_binom = binom.sf(2, depth, err)                              # P(ALT >= 3)
p_bb = betabinom.sf(2, depth, err * conc, (1 - err) * conc)    # Beta(0.2, 99.8)
print(f"binomial {p_binom:.2e}  beta-binomial {p_bb:.2e}  ratio {p_bb / p_binom:.0f}")
# binomial 2.51e-04  beta-binomial 5.95e-03  ratio 24
```

Output (run, December 2026): $2.51\times10^{-4}$ and $5.95\times10^{-3}$, a ratio of 24, the same as the worked example in section 3.9.

### 3.12 Code: microsatellite instability with MSIsensor-pro

This is the workflow behind the MSI score of section 3.7. Flags follow the MSIsensor-pro documentation; not executed here, so confirm with `msisensor-pro --help` for your version.

```bash
# 1. list microsatellite sites once per reference (homopolymers and short repeats)
msisensor-pro scan -d GRCh38.d1.vd1.fa -o microsatellites.list

# 2a. tumour with matched normal
msisensor-pro msi -d microsatellites.list -n normal.bam -t tumor.bam -o msi_pair

# 2b. tumour only, against a baseline built from normals of the SAME assay
msisensor-pro baseline -d microsatellites.list -i normals_config.txt -o baseline_dir
msisensor-pro pro -d baseline_dir/microsatellites.list_baseline   # file name inside baseline_dir may differ by version -t tumor.bam -o msi_tonly
```

The first lines of the output file give the number of evaluated sites, the number of unstable sites and the percentage (the score of the worked example in 3.7). Interpret it only against a threshold calibrated on your capture kit, and report purity beside it.

## 4. Future directions (2024–2026)

- Long-read tumour genomes with phased methylation and complex SVs resolved in one assay.
- Tumour-only calling that uses population pangenomes to remove germline variants without a matched normal.
- Minimal residual disease tests built from a patient's own tumour WGS.
- Signature catalogues from Asian cohorts, where exposures such as aristolochic acid differ from European cohorts.

### 4.1 Research directions

- Haplotype-resolved tumour genomes: joint SV, ecDNA structure and allele-specific methylation from one nanopore run, with open data to benchmark analysis methods ([O'Neill et al. 2024](https://doi.org/10.1016/j.xgen.2024.100674)).
- ecDNA as a therapeutic target and as a longitudinal marker; long-read reconstruction (CoRAL) of its structure and heterogeneity between cells.
- Joint calling of copy number across scDNA, scRNA and spatial data so that one clone tree explains all three layers.
- Prospective MCED trials that report stage-specific sensitivity, PPV at real screening prevalence and the harm of work-up for false positives.
- Population-specific germline filters and predisposition variant catalogues for tumour-only calling in Asian cohorts.

### 4.2 Applications

- **Clinical reporting.** Tumour–normal WGS or panels with AMP tiers, TMB, MSI and HRD, plus germline findings returned under consent.
- **Residual disease and relapse.** Tumour-informed ctDNA assays after surgery, using the arithmetic of section 3.4.
- **Screening in Vietnam.** SPOT-MAS (section 3.8) is a prospective study of an MCED test in a lower-middle-income setting with 9,024 participants: it shows feasibility, but its PPV of 39.53% and the 12-month follow-up illustrate how much depends on prevalence and work-up ([Nguyen et al. 2025](https://doi.org/10.1186/s12916-025-03929-y)).
- **Aristolochic acid in Asia.** SBS22 liver and urothelial signatures ([Ng et al. 2017](https://doi.org/10.1126/scitranslmed.aan6446)) show how a population-specific exposure leaves a measurable mutational signature.

## 5. Bridge to statistical genetics

Germline variants shape somatic evolution: inherited risk alleles (*BRCA1/2*, Lynch syndrome genes) change signatures, and germline polygenic scores for cancer risk are now combined with screening. Somatic calling also depends on the germline: a population-matched panel of normals removes more ancestry-specific germline variants from tumour-only calls, which is one practical reason for Vietnamese and other Asian reference panels (see [Asian and Vietnamese reference data](../genetic-variation/#38-asian-and-vietnamese-reference-data)).

## 6. Exercises

<details>
<summary>1. Purity 0.4, diploid region. What VAF do you expect for a clonal heterozygous mutation, and for one with CCF 0.5?</summary>

Clonal: $0.4/(0.8 + 1.2) = 0.20$. CCF 0.5: 0.10.
</details>

<details>
<summary>2. A segment has logR ≈ 0 and BAF bands at 0.25 and 0.75 in a tumour of purity 0.5. What is it?</summary>

Copy-neutral LOH: no change in total copies, but only normal cells keep both alleles, so BAF = 0.5 × 1 / 2 = 0.25 for the lost allele.
</details>

<details>
<summary>3. Why might a tumour-only panel report higher TMB for a Vietnamese patient than a tumour–normal assay would?</summary>

Rare germline variants not in the population databases used for filtering are counted as somatic. Fewer Vietnamese genomes in those databases means more such variants slip through.
</details>

<details>
<summary>4. Two subclones have CCF 0.6 and 0.5. Can they be siblings under the same clonal parent with CCF 1.0?</summary>

No: siblings must sum to at most their parent's CCF, and 0.6 + 0.5 = 1.1. One must descend from the other.
</details>

<details>
<summary>5. An MCED test has sensitivity 70.83% and specificity 99.71%. What is its PPV in a group with cancer prevalence 0.2%?</summary>

True positives $= 0.7083 \times 0.002 = 0.0014166$. False positives $= (1 - 0.9971) \times 0.998 = 0.0028942$. PPV $= 0.0014166/(0.0014166 + 0.0028942) = 0.329$, about 33%. Two out of three positives would be false.
</details>

<details>
<summary>6. A tumour-only WES run evaluates 900 microsatellite sites and flags 36 as unstable. What is the MSI score, and what two things must you know before calling the tumour MSI-high?</summary>

$36/900 = 4.0\%$. You need the assay-specific threshold, calibrated against IHC or PCR for this tumour type and capture kit, and the tumour purity, because low purity dilutes the instability signal and can turn a true MSI-high tumour into a score below the cut-off.
</details>

<details>
<summary>7. A scRNA-seq inferCNV plot shows a gain on chromosome 7 in all tumour cells, but matched WGS shows no gain. Give two explanations.</summary>

A highly expressed gene-dense region or a strong cell-state programme (for example a proliferation signature) can raise average expression along the chromosome without a copy-number change, and an unsuitable reference set (a cell type that expresses chromosome 7 genes less than the tumour's cell of origin) shifts the baseline. Checking haplotype-specific allele counts, as Numbat does, separates a true gain from an expression shift: a real gain unbalances the alleles.
</details>

<details>
<summary>8. Why is the false-positive count of a screening test roughly constant across prevalences, while PPV changes a lot?</summary>

False positives come from healthy people, $(1-\mathrm{Sp})(1-\pi)$, which changes little when $\pi$ is small. True positives are $\mathrm{Se}\,\pi$, and these scale with prevalence. PPV is the share of true positives among all positives, so it rises when $\pi$ rises even though the false-positive count stays about the same.
</details>
