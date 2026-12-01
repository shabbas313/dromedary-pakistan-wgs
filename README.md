# Pilot whole-genome analysis of six Pakistani dromedary types

Analysis data/scripts for:

> Pervez MT, Abbas SH, Babar ME, Hussain T. A pilot whole-genome analysis of genetic diversity in six major dromedary types of Pakistan. (under revision).

This pilot study sequenced one individual from each of six traditional Pakistani dromedary types (Mareecha, Cambelpuri, Lassi, Kharani, Kala-Chitta and Thari) and compared them with ten public Arabian Peninsula genomes. The repository contains the scripts/data for the downstream analyses reported in the paper: SNP partitioning, population structure (ADMIXTURE), diversity, runs of homozygosity (ROH), selection scans, functional annotation and the supplementary figures.

## Sampling

<p align="center">
  <img src="docs/Fig1_sampling_map.png" alt="Sampling localities of the six Pakistani dromedary types" width="750">
</p>

<p align="center"><sub><b>Fig. 1.</b> Sampling localities of the six Pakistani dromedary types (one individual per type). Inset photos 2 and 4 © Dr. Abdul Raziq Kakar; inset photo 6 © Asim Faraz; reproduced with permission. Other photos: the authors.</sub></p>

| Type | Sampling site | ENA sample |
|---|---|---|
| Mareecha | Bahawalpur (Cholistan), Punjab | ERS27185615 |
| Cambelpuri | Chakwal (Pothohar), Punjab | ERS27185616 |
| Lassi | Lasbela, Balochistan | ERS27185617 |
| Kharani | Kharan, Balochistan | ERS27185618 |
| Kala-Chitta | Attock (Fateh Jang), Punjab | ERS27185619 |
| Thari | Tharparkar, Sindh | ERS27185620 |

## Workflow

<p align="center">
  <img src="docs/workflow.png" alt="Analysis workflow" width="750">
</p>

## Data

Raw sequence data are **not** stored in this repository.

| Data | Source |
|---|---|
| Six Pakistani genomes (this study) | ENA study [PRJEB102364](https://www.ebi.ac.uk/ena/browser/view/PRJEB102364) |
| Ten Arabian Peninsula genomes | ENA run accessions listed in Table S2 of the paper |
| Reference genome | CamDro3, NCBI RefSeq GCF_000803125.2 |

## Scripts

All scripts are in `scripts/` and are numbered in the order they are run.

Steps marked **on request** are standard procedures described in the Methods; their scripts are available from the corresponding author on reasonable request.

| Script | Step | Paper output |
|---|---|---|
| 01–03 *(on request)* | Read QC (FastQC), alignment (BWA-MEM), duplicate marking, joint variant calling and hard filtering (GATK) | Table 1, Table 2 |
| `04_depth_filter.sh` | Site-depth filter (2 ≤ DP ≤ mean + 3 SD) | Table 2 |
| 05 *(on request)* | PLINK site filters (call rate, MAF, HWE) and LD pruning | Table 2 |
| `06_snp_partition_figS2.sh` | SNPs polymorphic in each group | Fig. S2 |
| 07–08 *(on request)* | PCA (PLINK) and NJ tree (ape, phangorn) | Fig. 2A, 2B |
| `09_admixture.sh` | ADMIXTURE K = 1–5, cross-validation, bootstrap | Fig. 2C, Table S3 |
| `10_heterozygosity.sh` | Observed heterozygosity and F (VCFtools) | Fig. 3B |
| `11_nucleotide_diversity.sh` | Per-individual windowed π | Fig. 3A |
| `12_roh.sh` | ROH (PLINK, BCFtools) and F_ROH | Fig. 3C, 3D |
| `13_plot_roh_classes_figS4.R` | ROH length classes | Fig. S4 |
| `14_fst_windows.sh` | Windowed Weir and Cockerham F_ST | Fig. 4A |
| `15_pi_windows_by_group.sh` | Windowed π per group | Fig. 4B |
| `16_selection_intersection.sh` | π ratio, top-1% thresholds, intersection, candidate genes | Table S4 |
| `17_fst_outlier_annotation.sh` | Genes in top-1% and F_ST > 0.5 windows | Results |
| `18_candidate_intervals.sh` | Candidate gene intervals (± 50 kb) | |
| `19_snpeff_annotation.sh` | SnpEff annotation | |
| `20_impact_summary.sh` | Effect counts and HIGH-impact variants | Results |
| `21_high_impact_af.sh` | Group allele frequencies of HIGH-impact variants | Results |
| `22_candidate_missense_table5.sh` | MODERATE variants with ΔAF ≥ 0.5 | Table 5 |
| `23_map_gene_symbols.sh` | Transcript IDs to gene symbols; removal of LOC genes | Table 5 |
| `24_fisher_table5.R` | Fisher's exact tests with Bonferroni correction | Table 5 |
| `25_plot_cv_figS3.py` | ADMIXTURE cross-validation plot | Fig. S3 |

## Analysis datasets

| Dataset | SNPs | Used for |
|---|---|---|
| Depth-filtered autosomal SNPs | 5,061,804 | SNP partitioning, functional annotation |
| No LD pruning (call rate ≥ 90%, MAF > 5%, HWE P > 1e-6) | 3,866,240 | F_ST, π, heterozygosity, F, ROH |
| LD-pruned (`--indep-pairwise 50 10 0.2`) | 198,207 | PCA, NJ tree, ADMIXTURE |

## Software

| Tool | Version |
|---|---|
| FastQC | 0.11.9 |
| BWA-MEM | 0.7.17 |
| SAMtools | 1.14 |
| GATK | 4.5.0.0 |
| PLINK | 1.9.0-b.8 |
| VCFtools | 0.1.16 |
| BCFtools | 1.10.2 |
| ADMIXTURE | 1.3.0 |
| BEDTools | 2.27.1 |
| SnpEff | 5.0 |
| R | 4.4.1 (ggplot2 4.0.3) |
| Python | 3 (matplotlib) |

## Notes

- Variants in uncharacterized genes (NCBI "LOC" identifiers) are removed from Table 5 by `23_map_gene_symbols.sh`.
- ADMIXTURE was run once per K (default seed 43) with 5-fold cross-validation; standard errors for K = 2 and K = 3 come from 200 bootstrap replicates.
- Sample names in the VCF files differ from the type names in the paper: `Camelpuri` = Cambelpuri, `KalaChitta` = Kala-Chitta, `mareecha` = Mareecha.

## Citation

If you use our dataset/scripts, please cite the article above.

## License

Code: MIT License (see `LICENSE`). The photographs in Fig. 1 are not covered by this license and may not be reused without permission from their copyright holders.

## Contact

Syed Hassan Abbas (hassan.abbas@vu.edu.pk)
