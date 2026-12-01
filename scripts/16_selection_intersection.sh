#!/bin/bash
# 11d.sh - Intersection and Selection Scan
mkdir -p selection

# 1. Calculate Log2 Pi Ratio: log2(Arabian_Pi / Pakistani_Pi)
# We use paste to join the two files. 
# col 5 is Arabian Pi, col 10 is Pakistani Pi (from the pasted files)
paste pi/arabian.windowed.pi pi/pakistani.windowed.pi | \
  awk 'NR>1 {
    ratio = ($5 + 0.000001) / ($10 + 0.000001); 
    log2ratio = log(ratio)/log(2);
    print $1"\t"$2"\t"$3"\t"log2ratio
  }' > selection/pi_ratio_results.bed

# 2. Find 99th Percentile Thresholds (Top 1%)
# For FST
FST_THRESH=$(tail -n +2 fst/pak_vs_arabian.window.windowed.weir.fst | cut -f 5 | sort -n | awk '{all[NR]=$1} END {print all[int(NR*0.99)]}')
# For Pi Ratio
PI_THRESH=$(sort -k4,4n selection/pi_ratio_results.bed | awk '{all[NR]=$4} END {print all[int(NR*0.99)]}')

echo "FST 99th Percentile: $FST_THRESH"
echo "Pi Ratio 99th Percentile: $PI_THRESH"

# 3. Create BED files for Top 1% windows
awk -v t="$FST_THRESH" 'NR>1 && $5 >= t {print $1"\t"$2"\t"$3"\t"$5}' fst/pak_vs_arabian.window.windowed.weir.fst > selection/top_fst.bed
awk -v t="$PI_THRESH"  '$4 >= t {print $1"\t"$2"\t"$3"\t"$4}' selection/pi_ratio_results.bed > selection/top_pi.bed

# 4. INTERSECT (Standard way to find high-confidence sweeps)
# This finds regions that are outliers in BOTH FST and Pi-Ratio
bedtools intersect -a selection/top_fst.bed -b selection/top_pi.bed > selection/high_confidence_sweeps.bed

# 5. ANNOTATE (Find genes within 50kb of these high-confidence regions)
GFF_GZ="/media/tariq/big-data/camel_project/ref-genome/GCF_000803125.2_CamDro3_genomic.gff.gz"

gunzip -c "$GFF_GZ" | awk '$3=="gene"' | \
bedtools window -w 50000 -a selection/high_confidence_sweeps.bed -b stdin > selection/annotated_sweeps.txt

# 6. CLEAN GENE LIST (Remove predicted LOC/tRNA/MIR genes)
grep -o "gene=[^;]*" selection/annotated_sweeps.txt | cut -d'=' -f2 | \
grep -v -E "^LOC|^TRN|^MIR" | sort -u > selection/final_candidate_genes.txt

echo "Analysis complete. Candidate genes saved in selection/final_candidate_genes.txt"
