#!/bin/bash
# 10_heterozygosity.sh
# Purpose: Observed heterozygosity and inbreeding coefficient F per individual (Fig. 3B)
# Input:   vcf/cohort.selection.vcf.gz (3,866,240 SNPs, no LD pruning)
# Output:  diversity_stats/individual_het.het
# Run from the project root (folder containing vcf/, plink/, qc/).

mkdir -p diversity_stats
vcftools --gzvcf vcf/cohort.selection.vcf.gz --het --out diversity_stats/individual_het
# H_O = (N_SITES - O(HOM)) / N_SITES
awk 'NR>1 {printf "%s\tHO=%.4f\tF=%.5f\n", $1, ($4-$2)/$4, $5}' diversity_stats/individual_het.het
