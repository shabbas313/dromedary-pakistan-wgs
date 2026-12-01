# Impact distribution
echo "=== Impact distribution in 52 candidate regions ==="
bcftools view annot/candidate_regions.ann.vcf.gz | grep -v "^#" | \
  grep -oE "\|HIGH\||\|MODERATE\||\|LOW\||\|MODIFIER\|" | \
  sort | uniq -c

# Top effect types
echo ""
echo "=== Top effect types ==="
bcftools view annot/candidate_regions.ann.vcf.gz | grep -v "^#" | \
  grep -oE "ANN=[^;]*" | awk -F'|' '{print $2}' | \
  sort | uniq -c | sort -rn | head -20

# Extract HIGH-impact variants (these are the most interesting)
echo ""
echo "=== HIGH impact variants per gene ==="
bcftools view annot/candidate_regions.ann.vcf.gz | grep -v "^#" | \
  awk -F'\t' '{
    info=$8
    if (match(info, /ANN=[^;]*/)) {
      ann = substr(info, RSTART+4, RLENGTH-4)
      n = split(ann, fields, ",")
      for (i=1; i<=n; i++) {
        m = split(fields[i], parts, "|")
        if (parts[3] == "HIGH") {
          print $1"\t"$2"\t"parts[2]"\t"parts[4]
          break
        }
      }
    }
  }' > annot/HIGH_impact_in_candidates.tsv

echo "HIGH impact variants by gene:"
cut -f4 annot/HIGH_impact_in_candidates.tsv | sort | uniq -c | sort -rn
