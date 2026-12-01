# 4f. Site-depth filter (2 ≤ DP ≤ mean + 3 SD)
bcftools query -f '%INFO/DP\n' vcf/cohort.snps.pass.vcf.gz \
  | awk 'BEGIN{n=0;s=0;ss=0} {n++; s+=$1; ss+=$1*$1}
         END {m=s/n; sd=sqrt(ss/n - m*m); printf "%d\t%.2f\n", m, sd}' \
  > counts/depth_stats.tsv
read MEAN_DP SD_DP < counts/depth_stats.tsv
MAX_DP=$(echo "$MEAN_DP + 3*$SD_DP" | bc -l)
echo "Mean DP: $MEAN_DP | SD: $SD_DP | Max DP: $MAX_DP" | tee counts/depth_filter.log

bcftools view -e "INFO/DP < 2 || INFO/DP > $MAX_DP" \
  vcf/cohort.snps.pass.vcf.gz -Oz -o vcf/cohort.snps.dp.vcf.gz
bcftools index -t vcf/cohort.snps.dp.vcf.gz

echo "=== STAGE 3: After depth filter ===" >> counts/marker_counts.tsv
bcftools view -H vcf/cohort.snps.dp.vcf.gz | wc -l \
  | awk '{print "Depth-filtered SNPs (master VCF)\t"$1}' \
  >> counts/marker_counts.tsv
