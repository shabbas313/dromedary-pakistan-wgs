#!/bin/bash
# Specifically check the frequency of the HIGH impact variants

ANN_VCF="annot/candidate_regions.ann.vcf.gz"
HIGH_POS="annot/HIGH_impact_in_candidates.tsv"
PAK_LIST="qc/pakistani_samples.txt"
ARB_LIST="qc/arabian_samples.txt"

echo "Checking frequencies for HIGH impact variants..."
echo -e "Chr\tPos\tRef\tAlt\tAF_Pak\tAF_Arab\tDelta_AF"

# Create a temporary list of positions to look up
awk '{print $1"\t"$2}' "$HIGH_POS" > annot/high_positions.txt

while read -r CHR POS; do
    # 1. Get AF for Pakistan for this specific position
    AF_PAK=$(bcftools view -r "${CHR}:${POS}-${POS}" -S "$PAK_LIST" "$ANN_VCF" | \
             bcftools +fill-tags -- -t AF | bcftools query -f '%INFO/AF')
    
    # 2. Get AF for Arabia for this specific position
    AF_ARB=$(bcftools view -r "${CHR}:${POS}-${POS}" -S "$ARB_LIST" "$ANN_VCF" | \
             bcftools +fill-tags -- -t AF | bcftools query -f '%INFO/AF')

    # Default to 0 if empty (in case variant is missing in a group)
    AF_PAK=${AF_PAK:-0}
    AF_ARB=${AF_ARB:-0}

    # 3. Calculate Delta
    DIFF=$(echo "$AF_PAK - AF_ARB" | bc | sed 's/^-//')

    # 4. Get Ref/Alt
    VAR=$(bcftools query -f '%REF\t%ALT' -r "${CHR}:${POS}-${POS}" "$ANN_VCF")

    echo -e "${CHR}\t${POS}\t${VAR}\t${AF_PAK}\t${AF_ARB}\t${DIFF}"

done < annot/high_positions.txt
