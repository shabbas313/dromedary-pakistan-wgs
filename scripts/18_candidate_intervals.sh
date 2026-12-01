cd /media/tariq/big-data/camel_project/public_reads

mkdir -p annot

# Extract gene coordinates from GFF for the 52 candidates
GFF_GZ="/media/tariq/big-data/camel_project/ref-genome/GCF_000803125.2_CamDro3_genomic.gff.gz"

> annot/candidate_gene_intervals.bed
while read GENE; do
  gunzip -c "$GFF_GZ" | \
    awk -v g="${GENE}" 'BEGIN{OFS="\t"}
        $3=="gene" && $0 ~ "gene="g";" {
          start = $4 - 50000;
          if (start < 0) start = 0;
          end = $5 + 50000;
          print $1, start, end, g;
          exit
        }'
done < selection/final_candidate_genes.txt >> annot/candidate_gene_intervals.bed

# Sort and merge overlapping intervals
sort -k1,1 -k2,2n annot/candidate_gene_intervals.bed | \
  bedtools merge -i - -c 4 -o distinct > annot/candidate_gene_intervals_merged.bed

echo "Number of merged candidate intervals:"
wc -l annot/candidate_gene_intervals_merged.bed
