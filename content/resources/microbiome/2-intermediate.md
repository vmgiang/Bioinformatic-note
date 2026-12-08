---
title: "2. Intermediate: the workflow"
linkTitle: "Intermediate"
weight: 2
math: true
---

## 2.1 Amplicon and shotgun pipelines

| Step | Tool | Why | Pitfall |
|---|---|---|---|
| Primer/adapter removal, quality filter | cutadapt, DADA2 `filterAndTrim` | Marker-gene reads must start at the primer | Overlap of paired reads must survive truncation |
| ASV inference | DADA2 ([Callahan et al. 2016](https://doi.org/10.1038/nmeth.3869)), Deblur, via QIIME 2 ([Caporaso et al. 2010](https://doi.org/10.1038/nmeth.f.303) describes the original QIIME) | Learns a run-specific error model; exact variants | Run each sequencing run separately, then merge |
| Chimera removal | DADA2 `removeBimeraDenovo` | PCR chimeras look like new taxa | |
| Taxonomy | Naive Bayes or exact-match classifier against SILVA, UNITE or GTDB | Names the ASVs | Database version changes names |
| Tree, filtering | MAFFT + FastTree/IQ-TREE; prevalence filter | Needed for Faith PD, UniFrac | Filter by prevalence, not by total abundance alone |
| Host removal (shotgun) | Bowtie2/minimap2 to human reference | Privacy and efficiency; stool is mostly microbial, tissue and saliva are not | Use a current reference, including the T2T genome ([Chapter 2](../../t2t-pangenome/)) |
| Taxonomic profiling | Kraken2 + Bracken, MetaPhlAn 4, mOTUs3 | Species-level relative abundance | Different references give different answers |
| Functional profiling | HUMAnN 3 | Gene-family and pathway abundance, stratified by species | Depends on the database of pangenomes |
| Assembly and binning | MEGAHIT, metaSPAdes, MetaBAT2 | Recovers new genomes | Strain mixtures fragment assemblies |
| Genome quality, taxonomy | CheckM2, GTDB-Tk | Completeness and contamination; placement | See 2.2 |
| Strain tracking | StrainPhlAn, inStrain | Transmission, within-host evolution | Needs coverage |

## 2.2 Choosing a profiler and recovering genomes

- **Kraken2** ([Wood et al. 2019](https://doi.org/10.1186/s13059-019-1891-0)) assigns each read by matching k-mers to the lowest common ancestor in a database; it is fast but the output is read assignment, not abundance of organisms. **Bracken** ([Lu et al. 2017](https://doi.org/10.7717/peerj-cs.104)) redistributes reads from higher ranks to estimate species abundance.
- **MetaPhlAn 4** ([Blanco-Míguez et al. 2023](https://doi.org/10.1038/s41587-023-01688-w)) maps reads to clade-specific marker genes and includes species-level genome bins that have no cultured representative; it reports relative abundance of cells and is fast and conservative. **mOTUs3** ([Ruscheweyh et al. 2022](https://doi.org/10.1186/s40168-022-01410-z)) uses single-copy marker genes and likewise adds uncharacterised genomes.
- **HUMAnN 3**, part of bioBakery 3 ([Beghini et al. 2021](https://doi.org/10.7554/eLife.65088)), maps reads first to species pangenomes and then to a protein database, reporting gene families and pathways in total and stratified by species.

Rule of thumb: k-mer classifiers with a large database find more taxa but include more false positives at low abundance; marker-gene profilers are more precise but see only what their references contain. Use the same tool and database for every sample in a study, and filter on prevalence and abundance.

**Genome recovery.** Assemble each sample (or co-assemble) with MEGAHIT ([Li et al. 2015](https://doi.org/10.1093/bioinformatics/btv033)) or metaSPAdes ([Nurk et al. 2017](https://doi.org/10.1101/gr.213959.116)), map reads back to get per-contig coverage across samples, and bin contigs by tetranucleotide frequency and coverage with MetaBAT2 ([Kang et al. 2019](https://doi.org/10.7717/peerj.7359)). Assess each bin with CheckM2 ([Chklovski et al. 2023](https://doi.org/10.1038/s41592-023-01940-w)) and classify it with GTDB-Tk ([Chaumeil et al. 2022](https://doi.org/10.1093/bioinformatics/btac672)). The community standard for reporting is MIMAG ([Bowers et al. 2017](https://doi.org/10.1038/nbt.3893)), which defines high-quality drafts by high completeness and very low contamination (together with the presence of rRNA and tRNA genes); read the exact thresholds from the paper when you cite a quality tier.

**Strains.** StrainPhlAn ([Truong et al. 2017](https://doi.org/10.1101/gr.216242.116)) builds a phylogeny of one species from marker-gene SNVs across samples; inStrain ([Olm et al. 2021](https://doi.org/10.1038/s41587-020-00797-0)) compares samples by population microdiversity against a shared genome, and so detects shared strains between mother and infant, or before and after a treatment, with high sensitivity. Both need enough coverage of the species in each sample.

## 2.3 Depth, rarefying and what is lost

> **Worked example: depth and detection.** A taxon makes up 0.1% of a community. The chance of seeing at least one read at depth $n$ is $1 - (1 - 0.001)^n$: 63.2% at 1,000 reads, 99.3% at 5,000, essentially 100% at 50,000. For a taxon at 0.01% the chances are 9.5% (1,000), 39.4% (5,000) and 99.3% (50,000). Richness therefore rises with depth, and comparing samples sequenced at 5,000 and 50,000 reads compares depth, not biology.

**Rarefying** randomly subsamples each sample to a common depth. Rarefying a 50,000-read sample to 5,000 discards 90% of its reads. [McMurdie and Holmes (2014)](https://doi.org/10.1371/journal.pcbi.1003531) argued that rarefying is "inadmissible" for differential abundance because it throws away information and inflates variance, and recommended count-based mixture models. For *diversity* metrics the debate has since partly reversed: [Schloss (2024)](https://doi.org/10.1128/msphere.00354-23), in simulations based on 12 published datasets, found rarefaction the only approach that controlled for uneven sequencing effort in alpha and beta diversity, with the highest power. [Weiss et al. (2017)](https://doi.org/10.1186/s40168-017-0237-y) had earlier shown that no normalisation wins everywhere: performance depends on sample size, effect size and library-size variation. A defensible recipe is to rarefy (or rarefy repeatedly and average) for alpha and beta diversity, and not to rarefy before a model that can handle library size or compositionality for differential abundance. State the depth, and check that conclusions do not change with another depth.

## 2.4 Contamination and low-biomass samples

Reagents contain bacterial DNA. When the sample holds little DNA (blood, tissue, placenta, lung, a dilute swab), contaminant reads can dominate. [Salter et al. (2014)](https://doi.org/10.1186/s12915-014-0087-z) showed this with serial dilutions of a pure culture, where the contaminant share rose as input fell, and that contaminants differed between extraction-kit lots. [Eisenhofer et al. (2019)](https://doi.org/10.1016/j.tim.2018.11.003) give practical recommendations.

> **Worked example: why contaminant fraction rises as input falls (illustrative).** A kit adds a fixed 0.01 ng of contaminant DNA to every tube. Samples contain 10, 1, 0.1 and 0.01 ng of true DNA. Contaminant share = 0.01 / (0.01 + input) = 0.10%, 0.99%, 9.09% and 50%. The true community did not change; only the signal-to-contaminant ratio did. This inverse relation between a taxon's frequency and total DNA concentration is exactly what the frequency method of decontam tests for.

**decontam** ([Davis et al. 2018](https://doi.org/10.1186/s40168-018-0605-2)) flags taxa either by their inverse relation to DNA concentration (frequency) or by higher prevalence in negative controls than in true samples (prevalence). Practical rules: include extraction blanks and PCR (no-template) blanks on every plate; include a mock community of known composition; randomise sample order across plates; and never interpret a taxon present in the blanks without a decontam step. For stool (high biomass) contamination is rarely the main problem; batch effects are.

## 2.5 Decision rules

| Question | Do this |
|---|---|
| Low biomass sample? | Controls on every plate; decontam; report negative-control reads |
| Samples differ ten-fold in depth? | Rarefy for diversity; use compositional model for taxa |
| Many zeros? | Prevalence filter (for example keep taxa seen in at least 10% of samples; choose and justify the threshold before looking at the outcome), then pseudocount or zero-aware model |
| Strain-level question? | Shotgun with high depth; not 16S |
| Case–control across several cohorts? | Model cohort as a random or fixed effect, or meta-analyse per cohort (3.5) |
| Need absolute counts? | Add spike-in, quantitative PCR or flow cytometry |

## 2.6 Try it on real data

Two routes, matching the two designs of section 1.1: **A**, 16S amplicon reads to an ASV table and a phyloseq object (this was run, and the later code blocks of section 3 run on its output); **B**, a shotgun stool run to species and pathway profiles (these commands were **not executed here**, because the databases are 6 to 40 GB).

**A. Amplicon: the MiSeq SOP mouse gut data to an ASV table**

*Dataset.* The MiSeq SOP data of [Kozich et al. (2013)](https://doi.org/10.1128/AEM.01043-13) as used in the DADA2 tutorial: 20 samples (19 faecal samples from mouse F3 on days 0–9 and 141–150 after weaning, "Early" and "Late", plus a mock community of known strains), V4 region, MiSeq 2×250. Download is 37 MB (164 MB unpacked). *Reference:* the SILVA 138.2 training set formatted for DADA2 ([Zenodo 14169026](https://zenodo.org/records/14169026), 140 MB). GTDB is the alternative (`https://data.gtdb.ecogenomic.org/releases/latest/`, taxonomy tables such as `bac120_taxonomy.tsv.gz`, 9.9 MB, release 232 of April 2026); its taxonomy needs a classifier-formatted copy before DADA2 can use it, which was not prepared here.

*Software, machine, time.* R 4.3.3, dada2 1.30.0, phyloseq 1.46.0, vegan 2.6-4. On 2 cores with 8 GB the whole of steps 1 to 4 took 6 min 9 s, of which the taxonomy step takes about 3 min and sets the memory peak (4.2 GB measured; a 4 GB machine will fail).

```bash
mkdir mb && cd mb
wget https://mothur.s3.us-east-2.amazonaws.com/wiki/miseqsopdata.zip && unzip -q miseqsopdata.zip   # creates MiSeq_SOP/
wget https://zenodo.org/records/14169026/files/silva_nr99_v138.2_toGenus_trainset.fa.gz
```

Step 1, trim and filter (the V4 amplicon is about 253 nt, so truncating to 240 and 160 leaves roughly 150 nt of overlap; if you change the lengths, keep their sum at least 12 nt above the amplicon length so that `mergePairs` can still join the reads):

```r
library(dada2)
path <- "MiSeq_SOP"                                    # unzipped miseqsopdata.zip
fnFs <- sort(list.files(path, pattern = "_R1_001.fastq", full.names = TRUE))
fnRs <- sort(list.files(path, pattern = "_R2_001.fastq", full.names = TRUE))
sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)    # F3D0, F3D1, ..., Mock
filtFs <- file.path("filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path("filtered", paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- names(filtRs) <- sample.names
out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, truncLen = c(240, 160),
                     maxN = 0, maxEE = c(2, 2), truncQ = 2, rm.phix = TRUE,
                     compress = TRUE, multithread = TRUE)
head(out)                                              # reads.in vs reads.out per sample
```

Step 2, learn errors, denoise, merge, remove chimeras:

```r
errF <- learnErrors(filtFs, multithread = TRUE)        # run-specific error model, forward reads
errR <- learnErrors(filtRs, multithread = TRUE)
dadaFs <- dada(filtFs, err = errF, multithread = TRUE) # denoise: exact sequence variants per sample
dadaRs <- dada(filtRs, err = errR, multithread = TRUE)
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs)  # overlap forward and reverse
seqtab <- makeSequenceTable(mergers)                   # samples x ASVs
dim(seqtab)
table(nchar(getSequences(seqtab)))                     # lengths should cluster at 252-253 nt
seqtab.nochim <- removeBimeraDenovo(seqtab, method = "consensus", multithread = TRUE)
sum(seqtab.nochim) / sum(seqtab)                       # fraction of reads kept after chimera removal
saveRDS(seqtab.nochim, "seqtab_nochim.rds")           # checkpoint before the memory-hungry taxonomy step
```

Step 3, track reads and assign taxonomy:

```r
getN <- function(x) sum(getUniques(x))
track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN), sapply(mergers, getN), rowSums(seqtab.nochim))
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
head(track)
taxa <- assignTaxonomy(seqtab.nochim, "silva_nr99_v138.2_toGenus_trainset.fa.gz", multithread = TRUE)
# Optional species level (exact matches only): taxa <- addSpecies(taxa, "silva_v138.2_assignSpecies.fa.gz")
unname(head(taxa, 3))
```

Step 4, build the phyloseq object used in section 3:

```r
library(phyloseq)
# Sample names encode mouse, sex and day: F3D141 = female 3, day 141
samdf <- data.frame(Subject = substr(sample.names, 1, 2),
                    Day = as.integer(sub("^F3D", "", sub("Mock", "F3D0", sample.names))),
                    row.names = rownames(seqtab.nochim))
samdf$When <- ifelse(samdf$Day > 100, "Late", "Early")
ps <- phyloseq(otu_table(seqtab.nochim, taxa_are_rows = FALSE), sample_data(samdf), tax_table(taxa))
ps <- prune_samples(sample_names(ps) != "Mock", ps)       # drop the mock community
dna <- Biostrings::DNAStringSet(taxa_names(ps)); names(dna) <- taxa_names(ps)
ps <- merge_phyloseq(ps, dna); taxa_names(ps) <- paste0("ASV", seq(ntaxa(ps)))
ps
plot_richness(ps, x = "Day", measures = c("Shannon", "Simpson"), color = "When")
saveRDS(ps, "ps_miseq.rds")
```

*Sanity checks.* The read-tracking table keeps most reads (for sample F3D0, 7,793 input reads, 7,113 after filtering and 6,528 non-chimeric); the sequence table has dimension 20 × 293 before and 20 × 232 after chimera removal, with 96.4% of reads kept; merged lengths cluster at 252 to 253 nt (196 and 88 ASVs of 293 at 253 and 252 nt). The final object has 232 ASVs in 19 samples, taxonomy is mostly Bacillota (191 ASVs) and Bacteroidota (20), and many Muribaculaceae ASVs have no genus label in SILVA. Then run the two mock-community and ordination checks:

```r
# Sanity check 1: the mock community. Every mock ASV should be an exact substring of a reference 16S.
unqs.mock <- seqtab.nochim["Mock", ]; unqs.mock <- sort(unqs.mock[unqs.mock > 0], decreasing = TRUE)
length(unqs.mock)                                                       # 20 ASVs
mock.ref <- getSequences(file.path(path, "HMP_MOCK.v35.fasta"))
sum(sapply(names(unqs.mock), function(x) any(grepl(x, mock.ref))))     # 20: all exact matches
# Sanity check 2: Early and Late samples separate on the first axis of a Bray-Curtis PCoA
ps.prop <- transform_sample_counts(ps, function(x) x / sum(x))
ord <- ordinate(ps.prop, method = "PCoA", distance = "bray")
round(100 * ord$values$Relative_eig[1:2], 1)                            # percent variance, axes 1 and 2
plot_ordination(ps.prop, ord, color = "When")
```

Expected: the mock sample yields 20 ASVs and all 20 are exact matches to the reference sequences; the PCoA axes explain 47.7% and 17.3% of the variation, with every Late sample at a negative position on axis 1 and Early samples positive (day 0 sits near zero). The `plot_richness` call of step 4 warns that no singletons are present: DADA2 removes them by design, so richness estimators that rely on singletons (Chao1, ACE) are unreliable on ASV tables; use observed ASVs and Shannon.

**B. Shotgun: a stool metagenome to species and pathways (not executed here)**

*Dataset.* ENA run `SRR12672290` (project `PRJNA660883`, stool metagenome from an acute COVID-19 study): Illumina HiSeq 4000, 2 × 150 bp, 2,293,904 read pairs, 172 MB + 201 MB gzipped FASTQ. Reads begin `@SRR12672290.1 1/1` and are 150 nt long. The index and databases below are large: Kraken2 Standard-8 index 5.96 GB ([index list](https://benlangmead.github.io/aws-indexes/k2)), MetaPhlAn `mpa_vJan25_CHOCOPhlAnSGB_202503` 4.8 GB, HUMAnN full ChocoPhlAn 16.5 GB, UniRef90 DIAMOND 20.6 GB and utility mapping 2.7 GB (file sizes from the servers, December 2026).

```bash
# Data: stool shotgun run SRR12672290 (2 x 150 bp, 2.29 M read pairs, 372 MB)
mkdir -p shotgun && cd shotgun
for r in 1 2; do
  wget -c https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR126/090/SRR12672290/SRR12672290_${r}.fastq.gz
done
# Kraken2 + Bracken index (Standard-8: RefSeq archaea, bacteria, viruses, plasmids, human, UniVec_Core,
# capped at 8 GB; the package includes Bracken files for 50-300-mers). 5.96 GB download.
wget -c https://genome-idx.s3.amazonaws.com/kraken/k2_standard_08gb_20250402.tar.gz
mkdir k2_standard_08 && tar -xzf k2_standard_08gb_20250402.tar.gz -C k2_standard_08
```

Kraken2 and Bracken (section 2.2):

```bash
# Environment (assumed, not executed here): Kraken 2.1.x, Bracken 3.x, 8 cores, 16 GB RAM
conda create -n kb -c conda-forge -c bioconda kraken2 bracken && conda activate kb
kraken2 --db k2_standard_08 --threads 8 --paired --gzip-compressed \
        --report s.k2report --output s.k2out \
        SRR12672290_1.fastq.gz SRR12672290_2.fastq.gz       # prints "N sequences classified (x%)"
# Bracken re-estimates species-level read counts from the report; 150 = read length of this run
bracken -d k2_standard_08 -i s.k2report -o s.bracken -w s.bracken.report -r 150 -l S -t 10
sort -t$'\t' -k6,6nr s.bracken | head -10 | cut -f1,6,7   # name, reads, fraction of total
```

MetaPhlAn 4 (marker-gene profile, relative abundance of cells):

```bash
# Environment (assumed, not executed here): MetaPhlAn 4.2+ with bowtie2 and samtools
metaphlan --install --index mpa_vJan25_CHOCOPhlAnSGB_202503 --db_dir mpa_db   # 4.8 GB tar
metaphlan SRR12672290_1.fastq.gz,SRR12672290_2.fastq.gz --input_type fastq \
          --index mpa_vJan25_CHOCOPhlAnSGB_202503 --db_dir mpa_db \
          --mapout s.mapout.bz2 --nproc 8 -o s_metaphlan.txt
grep -v '^#' s_metaphlan.txt | awk -F'\t' '$1 ~ /s__[^|]*$/' | sort -t$'\t' -k3,3nr | head -10   # top species
# Several samples: merge the profiles into one table (utility installed with MetaPhlAn)
merge_metaphlan_tables.py *_metaphlan.txt > merged_abundance_table.txt
```

HUMAnN (gene families and pathways, stratified by species):

```bash
# Environment (assumed, not executed here): HUMAnN 3.9 with its MetaPhlAn dependency, DIAMOND, 8 cores
humann_databases --download chocophlan full humann_db            # 16.5 GB
humann_databases --download uniref uniref90_diamond humann_db    # 20.6 GB
humann_databases --download utility_mapping full humann_db       # 2.7 GB
cat SRR12672290_1.fastq.gz SRR12672290_2.fastq.gz > SRR12672290_cat.fastq.gz   # HUMAnN takes one file
humann --input SRR12672290_cat.fastq.gz --output humann_out --threads 8 \
       --nucleotide-database humann_db/chocophlan --protein-database humann_db/uniref
humann_renorm_table --input humann_out/SRR12672290_cat_pathabundance.tsv \
                    --output pathabundance_cpm.tsv --units cpm --update-snames
```

*What to expect (not measured here).* Kraken2 with the 8 GB index reports the share of read pairs classified on standard error; the top Bracken species for a stool sample should be gut bacteria (Bacteroidota and Bacillota), and a large human share would mean host reads were not removed (map to the human reference first, section 2.1). MetaPhlAn reports only species with marker evidence, so it lists fewer taxa than Kraken2 and relative abundances from the two tools will not agree numerically; compare ranks and presence. Check that the HUMAnN and MetaPhlAn releases are a supported pair in the HUMAnN manual before downloading 40 GB, because the pangenome database and the MetaPhlAn index must correspond. One sample cannot show differential abundance: use `curatedMetagenomicData` (table in 1.6) for cohorts, for example `curatedMetagenomicData("AsnicarF_2017.relative_abundance", dryrun = FALSE, rownames = "short")` (not executed here).
