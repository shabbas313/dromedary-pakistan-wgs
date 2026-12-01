#!/bin/bash
# 11c.sh - Calculate Pi
mkdir -p pi

# Pi for Pakistani group
# --keep tells vcftools to only use the samples listed in that file
vcftools --gzvcf vcf/cohort.selection.vcf.gz \
  --keep qc/pakistani_samples.txt \
  --window-pi 100000 --window-pi-step 25000 \
  --out pi/pakistani

# Pi for Arabian group
vcftools --gzvcf vcf/cohort.selection.vcf.gz \
  --keep qc/arabian_samples.txt \
  --window-pi 100000 --window-pi-step 25000 \
  --out pi/arabian
