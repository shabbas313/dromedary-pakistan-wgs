#!/bin/bash
# 22_candidate_missense_table5.sh
# Purpose: Per-group ALT allele frequencies of MODERATE-impact variants and selection of
#          variants with |dAF| >= 0.5, with HGVS notation (Table 5)
# Input:   annot/candidate_regions.ann.vcf.gz; qc/pakistani_samples.txt; qc/arabian_samples.txt
# Output:  supp_tables/candidate_missense_raw.tsv (gene field = transcript ID; see script 23)
# Run from the project root (folder containing vcf/, plink/, qc/).
# Note: alleles follow the CamDro3 reference (GATK-based VCF, not the PLINK export).

mkdir -p supp_tables
ANN_VCF="annot/candidate_regions.ann.vcf.gz"
PAK_LIST="qc/pakistani_samples.txt"
ARB_LIST="qc/arabian_samples.txt"

# Step 1: per-group allele frequencies
bcftools view -S "$PAK_LIST" "$ANN_VCF" | bcftools +fill-tags -- -t AF | \
  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/AF\t%INFO/ANN\n' > supp_tables/pak_af_ann.tsv
bcftools view -S "$ARB_LIST" "$ANN_VCF" | bcftools +fill-tags -- -t AF | \
  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/AF\t%INFO/ANN\n' > supp_tables/arab_af_ann.tsv

# Step 2: MODERATE variants with |dAF| >= 0.5; first MODERATE annotation per site
echo -e "Chr\tPos\tRef\tAlt\tTranscript\tEffect\tImpact\tHGVS_cDNA\tHGVS_protein\tAF_Pakistani\tAF_Arabian\tDelta_AF" \
  > supp_tables/candidate_missense_raw.tsv

paste supp_tables/pak_af_ann.tsv supp_tables/arab_af_ann.tsv | awk '
BEGIN { FS="\t"; OFS="\t" }
{
  af_pak = $5; af_arab = $11
  diff = af_pak - af_arab; if (diff < 0) diff = -diff
  if (diff < 0.5) next
  if ($6 !~ /MODERATE/) next
  n_ann = split($6, anns, ",")
  for (i = 1; i <= n_ann; i++) {
    split(anns[i], f, "|")
    if (f[3] != "MODERATE") continue
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%.3f\t%.3f\t%.3f\n",
           $1, $2, $3, $4, f[4], f[2], f[3], f[10], f[11], af_pak, af_arab, diff
    break
  }
}' | sort -k12,12gr >> supp_tables/candidate_missense_raw.tsv

rm supp_tables/pak_af_ann.tsv supp_tables/arab_af_ann.tsv
column -t supp_tables/candidate_missense_raw.tsv
