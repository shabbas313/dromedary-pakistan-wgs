#!/bin/bash
# 23_map_gene_symbols.sh
# Purpose: Replace SnpEff transcript IDs (e.g. exon-XM_010988600.2-1) with gene symbols from the
#          CamDro3 GFF and remove uncharacterized genes (LOC); produces the six rows of Table 5
# Input:   supp_tables/candidate_missense_raw.tsv (script 22); CamDro3 GFF
# Output:  supp_tables/Table5_candidate_missense.tsv; supp_tables/excluded_LOC_variants.tsv
# Run from the project root.

GFF_GZ=${GFF_GZ:-../ref-genome/GCF_000803125.2_CamDro3_genomic.gff.gz}

# Transcript ID -> gene symbol, from mRNA/transcript features (ID=rna-XM_...;gene=SYMBOL)
gunzip -c "$GFF_GZ" | awk -F'\t' '$3=="mRNA" || $3=="transcript" {
    tid=""; gn=""; n=split($9, a, ";")
    for (i=1; i<=n; i++) {
      if (a[i] ~ /^ID=rna-/) tid=substr(a[i], 8)
      if (a[i] ~ /^gene=/)   gn=substr(a[i], 6)
    }
    if (tid != "" && gn != "") print tid "\t" gn
  }' | sort -u > supp_tables/transcript_to_gene.tsv

awk -F'\t' -v OFS='\t' '
  NR==FNR { map[$1]=$2; next }
  FNR==1  { $5="Gene"; print > "supp_tables/Table5_candidate_missense.tsv";
            print > "supp_tables/excluded_LOC_variants.tsv"; next }
  {
    t=$5; sub(/^exon-/, "", t); sub(/-[0-9]+$/, "", t)     # exon-XM_xxx.2-1 -> XM_xxx.2
    $5 = (t in map) ? map[t] : t
    if ($5 ~ /^LOC/) print > "supp_tables/excluded_LOC_variants.tsv"
    else             print > "supp_tables/Table5_candidate_missense.tsv"
  }' supp_tables/transcript_to_gene.tsv supp_tables/candidate_missense_raw.tsv

echo "Table 5 variants:"; column -t supp_tables/Table5_candidate_missense.tsv
echo; echo "Excluded (LOC genes):"; column -t supp_tables/excluded_LOC_variants.tsv
