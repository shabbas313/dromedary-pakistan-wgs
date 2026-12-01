# Subset master VCF to candidate regions | Extract variants in candidate regions and run SnpEff
bcftools view -R annot/candidate_gene_intervals_merged.bed \
  vcf/cohort.snps.dp.vcf.gz \
  -Oz -o annot/candidate_regions.vcf.gz
bcftools index -t annot/candidate_regions.vcf.gz

N_VARIANTS=$(bcftools view -H annot/candidate_regions.vcf.gz | wc -l)
echo "Variants in 52 candidate gene regions: ${N_VARIANTS}"

# Run SnpEff
snpEff -c ~/snpeff_db/snpeff.config CamDro3 \
  annot/candidate_regions.vcf.gz > annot/candidate_regions.ann.vcf

bgzip annot/candidate_regions.ann.vcf
bcftools index -t annot/candidate_regions.ann.vcf.gz

# Move SnpEff reports
mv snpEff_summary.html annot/snpEff_summary_candidates.html
mv snpEff_genes.txt    annot/snpEff_genes_candidates.txt
