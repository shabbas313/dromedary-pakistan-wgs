# Pakistani-only and Arabian-only polymorphic sites
bcftools view -S qc/pakistani_samples.txt vcf/cohort.snps.dp.vcf.gz \
  | bcftools view -e 'AC=0 || AC=AN' -Oz -o counts/per_source/pakistani.vcf.gz
bcftools view -S qc/arabian_samples.txt vcf/cohort.snps.dp.vcf.gz \
  | bcftools view -e 'AC=0 || AC=AN' -Oz -o counts/per_source/arabian.vcf.gz
bcftools index -t counts/per_source/pakistani.vcf.gz
bcftools index -t counts/per_source/arabian.vcf.gz

PAK=$(bcftools view -H counts/per_source/pakistani.vcf.gz | wc -l)
ARB=$(bcftools view -H counts/per_source/arabian.vcf.gz   | wc -l)

bcftools isec -p counts/per_source/isec \
  counts/per_source/pakistani.vcf.gz counts/per_source/arabian.vcf.gz

PAK_ONLY=$(grep -v "^#" counts/per_source/isec/0000.vcf | wc -l)
ARB_ONLY=$(grep -v "^#" counts/per_source/isec/0001.vcf | wc -l)
SHARED=$(grep -v "^#"   counts/per_source/isec/0002.vcf | wc -l)

echo -e "\n=== Variant catalog by source group (16 samples) ==="
echo -e "Pakistani total:\t${PAK}"
echo -e "Arabian total:\t${ARB}"
echo -e "Pakistani-only:\t${PAK_ONLY}"
echo -e "Arabian-only:\t${ARB_ONLY}"
echo -e "Shared:\t${SHARED}"
