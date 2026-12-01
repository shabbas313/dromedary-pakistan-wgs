#!/bin/bash
mkdir -p roh
REF_FAI="/media/tariq/big-data/camel_project/ref-genome/GCF_000803125.fa.fai"

# 1. Calculate Autosomal Genome Length accurately for F_ROH
# We extract length in BP for bcftools and KB for PLINK
AUTO_LEN_BP=$(awk 'NR<=36 {sum+=$2} END {print sum}' $REF_FAI)
AUTO_LEN_KB=$(awk 'NR<=36 {sum+=$2} END {print sum/1000}' $REF_FAI)
AUTO_LEN_GB=$(awk 'NR<=36 {sum+=$2} END {printf "%.3f", sum/1e9}' $REF_FAI)

echo "Autosomal Genome Length: $AUTO_LEN_GB Gb ($AUTO_LEN_KB Kb)"

# RUN 1: Strict (Matches Ceballos 2018)
plink --bfile plink/cohort.selection --allow-extra-chr --chr-set 36 \
      --homozyg --homozyg-window-snp 50 --homozyg-window-het 1 \
      --homozyg-window-missing 5 --homozyg-snp 100 --homozyg-kb 1000 \
      --out roh/cohort.roh_strict

# RUN 2: WGS-appropriate
plink --bfile plink/cohort.selection --allow-extra-chr --chr-set 36 \
      --homozyg --homozyg-window-snp 50 --homozyg-window-het 3 \
      --homozyg-window-missing 5 --homozyg-snp 50 --homozyg-kb 500 \
      --out roh/cohort.roh_wgs

# Compute F_ROH for PLINK runs
# Note: $9 in .hom file is length in KB. We divide by AUTO_LEN_KB.
for SUFFIX in strict wgs; do
  awk -v auto="${AUTO_LEN_KB}" 'NR>1 {sum[$2]+=$9; n[$2]++}
       END {for (s in sum) printf "%s\t%d\t%.4f\n", s, n[s], sum[s]/auto}' \
       roh/cohort.roh_${SUFFIX}.hom | sort -k3,3nr > roh/F_ROH_${SUFFIX}.tsv
done

# RUN 3: bcftools roh (HMM method)
# Using -G30
bcftools roh -G 30 --AF-dflt 0.4 -o roh/cohort.bcftools.roh.txt vcf/cohort.selection.vcf.gz

# Compute F_ROH for bcftools
# Note: $6 in bcftools output is length in BP. We divide by AUTO_LEN_BP.
awk -v auto="${AUTO_LEN_BP}" '$1=="RG" && $6>=500000 {sum[$2]+=$6}
     END {for (s in sum) printf "%s\t%.4f\n", s, sum[s]/auto}' \
    roh/cohort.bcftools.roh.txt | sort -k2,2nr > roh/F_ROH_bcftools.tsv

echo "ROH Analysis Complete."
