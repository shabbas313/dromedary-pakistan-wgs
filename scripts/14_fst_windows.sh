#!/bin/bash
# 11.sh - Calculate FST
mkdir -p fst

# Sliding-window FST (100 kb window, 25 kb step)
vcftools --gzvcf vcf/cohort.selection.vcf.gz \
  --weir-fst-pop qc/pakistani_samples.txt \
  --weir-fst-pop qc/arabian_samples.txt \
  --fst-window-size 100000 --fst-window-step 25000 \
  --out fst/pak_vs_arabian.window
