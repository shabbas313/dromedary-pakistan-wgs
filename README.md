# Pilot whole-genome analysis of six Pakistani dromedary types

Analysis scripts for:

> Pervez MT, Abbas SH, Babar ME, Hussain T. A pilot whole-genome analysis of genetic diversity in six major dromedary types of Pakistan. *Tropical Animal Health and Production* (under revision).

The scripts reproduce variant filtering, population structure, diversity, runs of homozygosity (ROH), selection scans, functional annotation, and the supplementary figures reported in the paper.

## Data

Raw sequence data are **not** stored in this repository.

| Data | Source |
|---|---|
| Six Pakistani genomes (this study) | ENA study [PRJEB102364](https://www.ebi.ac.uk/ena/browser/view/PRJEB102364); sample accessions in Table S1 |
| Ten Arabian Peninsula genomes | ENA run accessions listed in Table S2 |
| Reference genome | CamDro3, NCBI RefSeq GCF_000803125.2 |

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
| R | 4.4.1 (ggplot2 4.0.3, ape, phangorn, ggtree) |
| Python | 3 (matplotlib) |

## Repository structure

```
scripts/
  01_qc_alignment/        FastQC, BWA-MEM, SAMtools, MarkDuplicates
  02_variant_calling/     HaplotypeCaller (gVCF), CombineGVCFs, GenotypeGVCFs
  03_filtering/           Hard filters, depth filter, PLINK QC, LD pruning (Table 2)
  04_population_structure/  PCA, NJ tree, ADMIXTURE (Fig. 2, Table S3)
  05_diversity_roh/       pi, heterozygosity, ROH (Fig. 3)
  06_selection_scan/      Windowed FST and pi ratio, outlier intersection (Fig. 4, Table 3, Table S4)
  07_annotation/          SnpEff annotation, candidate missense variants, Fisher tests (Table 5)
  figures/                Supplementary figures (Fig. S3 ADMIXTURE CV, Fig. S4 ROH length classes)
sample_lists/
  pakistani_samples.txt
  arabian_samples.txt
```

## Analysis datasets

| Dataset | SNPs | Used for |
|---|---|---|
| Depth-filtered autosomal SNPs | 5,061,804 | Functional annotation |
| Without LD pruning (call rate >= 90%, MAF > 5%, HWE P > 1e-6) | 3,866,240 | FST, pi, heterozygosity, F, ROH |
| LD-pruned (`--indep-pairwise 50 10 0.2`) | 198,207 | PCA, NJ tree, ADMIXTURE |

## Notes

- `cohort.selection.vcf.gz` was exported from PLINK; its REF/ALT alleles follow allele frequency, not the reference genome. Allele-specific results (Table 5) were computed from the GATK-based annotated VCF, in which alleles are defined relative to CamDro3.
- Variants in uncharacterized genes (NCBI "LOC" identifiers) were removed from Table 5 after mapping transcripts to gene symbols with the CamDro3 GFF.
- ADMIXTURE was run once per K (default seed 43) with 5-fold cross-validation; standard errors for K = 2 and K = 3 come from 200 bootstrap replicates.

## Citation

If you use these scripts, please cite the article above. The archived version of this repository is available at Zenodo: https://doi.org/10.5281/zenodo.XXXXXXX

## License

MIT License. See `LICENSE`.

## Contact

Tanveer Hussain (tanveer.hussain@vu.edu.pk)
