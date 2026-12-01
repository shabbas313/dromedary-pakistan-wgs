#!/bin/bash
# 09_admixture.sh
# Purpose: ADMIXTURE v1.3.0, K = 1-5, 5-fold CV, default seed 43; 200 bootstraps for K = 2 and 3 (Fig. 2C, Fig. S3, Table S3)
# Input:   plink/cohort.diversity.{bed,bim,fam} (LD-pruned, 198,207 SNPs)
# Output:  admixture/*.Q, *.Q_se, log_K*.txt, cv_errors.txt
# Run from the project root (folder containing vcf/, plink/, qc/).

mkdir -p admixture
cd admixture

# 1. ADMIXTURE requires integer chromosome codes
awk '{ if (!($1 in seen)) { seen[$1]=++count } $1=seen[$1]; print $0 }' \
    ../plink/cohort.diversity.bim > cohort.diversity.numchr.bim
cp ../plink/cohort.diversity.bed cohort.diversity.numchr.bed
cp ../plink/cohort.diversity.fam cohort.diversity.numchr.fam

# 2. Cross-validation runs, K = 1-5 (one run per K, default seed 43)
for K in 1 2 3 4 5; do
  admixture --cv=5 -j8 cohort.diversity.numchr.bed $K | tee log_K${K}.txt
done

# 3. Standard errors of ancestry proportions, K = 2 and K = 3 (200 block-bootstrap replicates)
for K in 2 3; do
  admixture -B200 -j8 cohort.diversity.numchr.bed $K | tee log_K${K}_final.txt
done

# 4. Extract CV errors (Table S3)
grep "CV error" log_K?.txt | sed 's/log_K//g; s/.txt:CV error (K=//g; s/)://g' > cv_errors.txt
echo "K | CV error"; cat cv_errors.txt
