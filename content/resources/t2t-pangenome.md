---
title: "T2T genomes and pangenomes"
weight: 1
---

A telomere-to-telomere (T2T) assembly has no gaps and resolves centromeres, segmental duplications and rDNA arrays. A pangenome stores many such haplotypes in one graph. Both change what "the reference" means for variant calling.

## Human T2T

| Work | What it adds |
|---|---|
| [Nurk et al., Science 2022](https://doi.org/10.1126/science.abj6987) | First complete human genome (CHM13): about 3.05 Gb, all autosomes and X gap-free, including rDNA and centromeric satellites. Preprint: [bioRxiv 2021](https://doi.org/10.1101/2021.05.26.445798). |
| [Rhie et al., Nature 2023](https://doi.org/10.1038/s41586-023-06457-y) | Complete Y chromosome. Preprint version: [bioRxiv 2022](https://doi.org/10.1101/2022.12.01.518724). |
| [Vollger et al., Science 2022](https://doi.org/10.1126/science.abj6965) | Segmental duplications in the complete genome and their variation. |
| [Yang et al., Genome Biology 2023](https://doi.org/10.1186/s13059-023-02995-w) | Large-scale differences between GRCh38 and CHM13, found with LASTZ, minigraph and PBSV. |
| [Jarvis et al., Nature 2022](https://doi.org/10.1038/s41586-022-05325-5) | Semi-automated assembly of diploid human reference genomes from several long-read and scaffolding technologies. |

**Practical effect on analysis.** [Cherchi et al., iScience 2026](https://doi.org/10.1016/j.isci.2026.117283) report that mapping to T2T-CHM13 reduces reference bias and improves alignment accuracy around disease-associated variants compared with GRCh38. Read the paper for the exact variant set and thresholds before relying on a number from it.

## Pangenomes

- [Liao et al., Nature 2023](https://doi.org/10.1038/s41586-023-05896-x): the first draft human pangenome reference from the Human Pangenome Reference Consortium (HPRC), built from 47 phased diploid assemblies.
- **HPRC release 2**: a preprint, [Lucas et al. 2026](https://doi.org/10.64898/2026.07.21.739710), describes a larger reference with near-complete coverage of common variation. This is a preprint and may change on publication.
- [Lin et al., medRxiv 2026](https://doi.org/10.64898/2026.08.21.26361050): a pangenome structural-variant resource aimed at disease association (preprint).

## Other species

- Mouse: [Liu et al., Science 2024](https://doi.org/10.1126/science.adq8191) on a complete T2T mouse genome from haploid embryonic stem cells.
- Great apes: [Yoo et al., Nature 2025](https://doi.org/10.1038/s41586-025-08816-3) on complete ape genomes, with [Makova et al., Nature 2024](https://doi.org/10.1038/s41586-024-07473-2) on ape sex chromosomes.
- Naked mole-rat: [Sokolowski et al., bioRxiv 2026](https://doi.org/10.64898/2026.10.14.758906), a T2T diploid assembly (preprint).

## Assembly quality

[Merqury](https://github.com/marbl/merqury) ([Rhie et al., Genome Biology 2020](https://doi.org/10.1186/s13059-020-02134-9)) scores completeness, base-level accuracy and phasing from k-mers, without a reference. The CHM13 project resources are at [marbl/CHM13](https://github.com/marbl/CHM13).

## Background reading

[Giani et al., CSBJ 2019](https://doi.org/10.1016/j.csbj.2019.11.002) is a readable history of sequencing and assembly, from Sanger and shotgun to long-read assemblers.
