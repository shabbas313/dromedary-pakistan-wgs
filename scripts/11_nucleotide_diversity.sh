mkdir -p pi diversity_stats

# (A) Per-group GROUP MEAN π
vcftools --gzvcf vcf/cohort.selection.vcf.gz \
  --keep qc/pakistani_samples.txt --site-pi \
  --out diversity_stats/pak_global

vcftools --gzvcf vcf/cohort.selection.vcf.gz \
  --keep qc/arabian_samples.txt --site-pi \
  --out diversity_stats/arabian_global

echo "Pakistani group mean per-site π:"
awk 'NR>1 {sum+=$3; n++} END {if (n>0) print sum/n}' diversity_stats/pak_global.sites.pi
echo "Arabian group mean per-site π:"
awk 'NR>1 {sum+=$3; n++} END {if (n>0) print sum/n}' diversity_stats/arabian_global.sites.pi

# (B) Per-group WINDOWED π
# These files exist: pi/pakistani.windowed.pi, pi/arabian.windowed.pi

# (C) Per-INDIVIDUAL WINDOWED π (for Table 3 per-sample mean π)
for s in $(bcftools query -l vcf/cohort.selection.vcf.gz); do
  vcftools --gzvcf vcf/cohort.selection.vcf.gz \
    --indv ${s} \
    --window-pi 100000 --window-pi-step 25000 \
    --out pi/${s}.pi
done

# Per-individual genome-wide mean π
> pi/mean_pi.tsv
for s in $(bcftools query -l vcf/cohort.selection.vcf.gz); do
  awk -v sample="${s}" 'NR>1 {sum+=$5; n++} END {printf "%s\t%.6f\n", sample, sum/n}' \
      pi/${s}.pi.windowed.pi >> pi/mean_pi.tsv
done

cat pi/mean_pi.tsv | column -t
