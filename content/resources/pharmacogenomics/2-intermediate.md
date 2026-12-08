---
title: "2. Intermediate: the workflow"
linkTitle: "Intermediate"
weight: 2
math: true
---

## 2.1 Choosing a genotyping technology

| Technology | Detects | Strengths | Blind spots |
|---|---|---|---|
| Genotyping array or PCR panel | A fixed list of SNVs and indels; sometimes CYP2D6 copy number by a separate assay | Cheap, fast, clinically validated | Rare and novel alleles are missed and silently read as \*1; unphased |
| Imputed array data | Untyped SNVs in a reference-panel haplotype | Re-uses existing GWAS data | Poor for structural and rare alleles; panel must match ancestry ([Chapter 1, imputation](../../genetic-variation/2-intermediate/#24-phasing-and-imputation)) |
| Short-read WGS or WES | All SNVs and indels; copy number from depth | Finds rare alleles; one assay for all genes | Paralogues (*CYP2D6*/*CYP2D7*, *CYP2A6*/*2A7*) and phasing; exome often lacks introns and flanks |
| Long-read WGS or targeted amplicon | Haplotypes, structural variants, novel alleles | Direct phasing, full-length alleles | Cost, DNA quality; callers still maturing |

Imputation helps more than expected. In a benchmark of four open star-allele callers across data types, imputation "greatly improved" SNP-chip and low-pass sequencing results to a level comparable with sequencing data ([Gros-La-Faige et al. 2026](https://doi.org/10.1002/cpt.70365)). The caveat is that imputation recovers SNV-defined alleles but does not see copy number.

## 2.2 The step table

| Step | Tool | Why | Pitfall |
|---|---|---|---|
| Align and call variants | BWA-MEM or DRAGEN; GATK or DeepVariant | Input for star-allele calling | Aligner and reference build change the rare *CYP2D6* alleles reported ([Halman et al. 2024](https://doi.org/10.1111/cts.13911)) |
| Copy number and structural variants | Cyrius, Aldy, StellarPGx, PyPGx | Needed for \*5, duplications, hybrids | General SV callers (Manta, GRIDSS) do not know paralog logic |
| Star-allele calling | PharmCAT, PyPGx, Aldy, StellarPGx, Stargazer | Map variants to PharmVar definitions | Outdated allele tables; record version ([van der Maas et al. 2025](https://doi.org/10.3389/fphar.2025.1584658)) |
| Phasing | Statistical (Beagle, SHAPEIT) or read-backed (WhatsHap) | Resolve cis/trans | Statistical phasing fails for rare haplotypes |
| Diplotype to phenotype | CPIC or DPWG tables, PharmCAT | Standard terms | Use the consensus *CYP2D6* AS cut-offs, not older ones |
| Report | Gene, diplotype, phenotype, guideline, PharmVar and guideline versions | Reproducibility | Reporting only a drug recommendation hides the gene result |

## 2.3 Quality control: what the sources support

Few universal numerical cut-offs exist in PGx; many come from tool defaults. The sources in this chapter support the following:

- **Depth.** For *CYP2D6* from WGS, concordance with a consensus changed little between 20× and higher depths but fell at 5× ([Halman et al. 2024](https://doi.org/10.1111/cts.13911)). Plan at least 20× on the gene.
- **Truth materials.** Test every pipeline on the GeT-RM reference samples, which carry consensus diplotypes from several assays, and report concordance per gene.
- **Imputation.** Apply the same quality filters as for GWAS ([Chapter 1](../../genetic-variation/)), then require that each clinically important variant is either typed or has a high imputation score, because a single misimputed SNV such as \*2 changes the phenotype.
- **Version control.** Record PharmVar, CPIC allele-function table, caller and reference build for every result.

## 2.4 Pitfalls and decision rules

- **Absent is not reference.** An array that does not probe a variant returns "\*1" by default; a report must say which variants were tested.
- **Phenoconversion.** A strong inhibitor drug (for example of *CYP2D6*) can make an NM behave as a PM. The phenotype from DNA is a prediction of capacity, not a measurement of current enzyme activity.
- **Ancestry.** Guideline allele tables were built mainly on European data; alleles specific to other populations may be missing or have unassigned function.
- **Decision rule.** If the question is one drug in one cohort, use a targeted assay for the guideline variants. If you already have WGS or want future-proofing, call all pharmacogenes from sequence and spend the extra effort on *CYP2D6*, *HLA* and the other structurally complex genes. For reporting, follow the guideline; for discovery, keep the raw haplotypes.

## 2.5 Try it on real data

**Goal.** Take one Kinh Vietnamese genome from the 1000 Genomes 30x panel (HG01595, population KHV; ENA run ERR3242062), cut out seven pharmacogenes, call star alleles with PharmCAT, turn the diplotype into a CPIC phenotype and drug recommendation, and read the allele definitions from PharmVar.

**Data and machine.** The 30x phased panel of 3,202 people (section 1.8), read remotely: only the gene regions are transferred, about 1.4 MB for this sample. Python 3.10 or later with `pysam` 0.22 or later, `requests`; Docker for PharmCAT. A laptop is enough; step 1 took about 50 s on a stable connection, mostly network latency, with negligible memory.

**Step 1: extract the seven genes for one sample.** Gene spans are Ensembl GRCh38 coordinates with 2 kb flanks (*CYP2C19*, *CYP2C9*, *SLCO1B1*, *TPMT*, *NUDT15*, *VKORC1*, *CYP2D6*; *DPYD* is left out to keep the download small). Save as `slice.py` and run `python3 -I slice.py HG01595 HG01595.pgx.vcf.gz`.

```python
import sys
import pysam

SAMPLE, OUT = sys.argv[1], sys.argv[2]
URL = ("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/"
       "working/20220422_3202_phased_SNV_INDEL_SV/"
       "1kGP_high_coverage_Illumina.{c}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz")
GENES = {"TPMT": ("chr6", 18128311, 18155348), "CYP2C19": ("chr10", 94762536, 94922264),
         "CYP2C9": ("chr10", 94938544, 94990149), "SLCO1B1": ("chr12", 21127862, 21298065),
         "NUDT15": ("chr13", 48037514, 48054196), "VKORC1": ("chr16", 31090000, 31110000),
         "CYP2D6": ("chr22", 42120962, 42131727)}      # contig order keeps the output sorted

out = None
for gene, (chrom, start, end) in GENES.items():
    vcf = pysam.VariantFile(URL.format(c=chrom))        # remote bgzip + tbi: only the region is read
    vcf.subset_samples([SAMPLE])
    out = out or pysam.VariantFile(OUT, "wz", header=vcf.header)
    n = 0
    for rec in vcf.fetch(chrom, start - 2000, end + 2000):
        out.write(rec)
        n += 1
    print(gene, chrom, n, "records")
out.close()
pysam.tabix_index(OUT, preset="vcf", force=True)
```

**Step 2: sanity check the genotypes.** The panel is phased, so genotypes print as allele pairs; `(1, 1)` is homozygous alternative.

```python
import pysam
CHECK = {("chr10", 94781859): "rs4244285 CYP2C19*2", ("chr16", 31096368): "rs9923231 VKORC1",
         ("chr12", 21178615): "rs4149056 SLCO1B1", ("chr13", 48045719): "rs116855232 NUDT15"}
for rec in pysam.VariantFile("HG01595.pgx.vcf.gz"):
    if (rec.chrom, rec.pos) in CHECK:
        print(CHECK[(rec.chrom, rec.pos)], rec.ref, rec.alts, rec.samples["HG01595"]["GT"])
```

Expected output, as run in December 2026: 765, 5,434, 1,599, 4,785, 492, 577 and 572 records for *TPMT*, *CYP2C19*, *CYP2C9*, *SLCO1B1*, *NUDT15*, *VKORC1* and *CYP2D6*; then rs4244285 `G ('A',) (1, 1)` (two copies of *CYP2C19*\*2), rs9923231 `C ('T',) (1, 0)` (one copy of the *VKORC1* −1639A allele), and reference genotypes at rs4149056 and rs116855232. If the record counts differ, the panel files have been replaced.

**Step 3: call star alleles with PharmCAT.** The panel lists only sites that vary in the cohort, so positions absent from the file are assumed reference; PharmCAT flags that option as dangerous because on a clinical VCF it would silently turn untested positions into \*1. It is acceptable here for a demonstration and not for patient data (use a gVCF or a VCF that records all PharmCAT positions).

```bash
# not executed here (no Docker daemon in the build environment); command and flags from the PharmCAT documentation
docker run --rm -v "$PWD":/pharmcat/data pgkb/pharmcat \
    pharmcat_pipeline /pharmcat/data/HG01595.pgx.vcf.gz \
    --absent-to-ref -o /pharmcat/data/results -reporterJson
```

Expected, not observed: the pipeline writes `.preprocessed`, `.match`, `.phenotype` and `.report` files for the sample; *CYP2C19* should be called \*2/\*2 (poor metaboliser) because rs4244285 is homozygous and no other *CYP2C19* allele-defining variant is expected to differ, while *CYP2D6* copy number cannot be read from a VCF, so an outside call from a copy-number-aware caller is needed before it is reportable (section 3.1). Record the PharmCAT and PharmVar versions printed in the report.

**Step 4: from diplotype to guideline text with the CPIC API.** Save as `cpic.py`.

```python
import requests
API = "https://api.cpicpgx.org/v1"
get = lambda path, **p: requests.get(f"{API}/{path}", params=p, timeout=60).json()

print(get("diplotype", genesymbol="eq.CYP2C19", diplotype="eq.*2/*2", select="genesymbol,diplotype,generesult")[0])
drug = get("drug", name="eq.clopidogrel", select="drugid,name")[0]
for r in get("recommendation", drugid=f"eq.{drug['drugid']}",
             lookupkey='cs.{"CYP2C19":"Poor Metabolizer"}', select="drugrecommendation,classification,population"):
    print(r["population"], "|", r["classification"], "|", r["drugrecommendation"][:110])
```

Observed output: `{'genesymbol': 'CYP2C19', 'diplotype': '*2/*2', 'generesult': 'Poor Metabolizer'}`, then recommendations in three clinical settings (for example, for ACS/PCI cardiovascular indications, strength Strong: "Avoid clopidogrel if possible. Use prasugrel or ticagrelor at standard dose if no contraindication."). The CPIC tables are updated; check the printed text against the guideline version you cite.

**Step 5: read PharmVar definitions as variants.** Save as `pharmvar.py`.

```python
import io, urllib.request, zipfile
URL = "https://www.pharmvar.org/get-download-file?name=CYP2D6&refSeq=ALL&fileType=zip&version=current"
z = zipfile.ZipFile(io.BytesIO(urllib.request.urlopen(URL, timeout=120).read()))
root = z.namelist()[0].split("/")[0]                      # folder name carries the PharmVar version
heads = [l[1:].split()[0] for l in z.read(f"{root}/CYP2D6.haplotypes.fasta").decode().splitlines() if l.startswith(">")]
print(root, "|", len(heads), "named haplotypes |", len({h.split('*')[1].split('.')[0] for h in heads}),
      "distinct core numbers |", sum("." in h for h in heads), "with a suballele suffix")
for line in z.read(f"{root}/GRCh38/CYP2D6_4.001.vcf").decode().splitlines():
    if not line.startswith("#"):
        print(*line.split("\t")[:5], line.split("\t")[7])
```

Observed output (December 2026): `CYP2D6-6.2.29 | 568 named haplotypes | 172 distinct core numbers | 396 with a suballele suffix`, then the 16 GRCh38 variants that define *CYP2D6*\*4.001, among them rs3892097 (`C>T`, annotated `splice_defect`) at chr22:42128945. The numbers move with each PharmVar release, which is why the folder name (the PharmVar version) belongs in every report.
