#!/bin/bash
# 11e.sh - Annotate FST top 1% and FST > 0.5 windows separately

mkdir -p fst/annotation

GFF_GZ="/media/tariq/big-data/camel_project/ref-genome/GCF_000803125.2_CamDro3_genomic.gff.gz"

# === 1. Annotate FST top 1% windows (broader signal) ===
gunzip -c "$GFF_GZ" | awk '$3=="gene"' | \
  bedtools window -w 50000 \
    -a selection/top_fst.bed \
    -b stdin > fst/annotation/top_fst_annotated.txt

# Extract clean gene list (excluding predicted/non-coding)
grep -o "gene=[^;]*" fst/annotation/top_fst_annotated.txt | cut -d'=' -f2 | \
  grep -v -E "^LOC|^TRN|^MIR" | sort -u > fst/annotation/top_fst_genes.txt

N_TOP_FST_WINDOWS=$(wc -l < selection/top_fst.bed)
N_TOP_FST_GENES=$(wc -l < fst/annotation/top_fst_genes.txt)

echo "=== FST top 1% summary ==="
echo "Total top 1% FST windows: ${N_TOP_FST_WINDOWS}"
echo "Annotated non-LOC genes:  ${N_TOP_FST_GENES}"

# === 2. Extreme FST windows (> 0.5) ===
awk 'NR>1 && $5 > 0.5 {print $1"\t"$2"\t"$3"\t"$5}' \
    fst/pak_vs_arabian.window.windowed.weir.fst \
    > fst/annotation/extreme_fst_windows.bed

# Annotate
gunzip -c "$GFF_GZ" | awk '$3=="gene"' | \
  bedtools window -w 50000 \
    -a fst/annotation/extreme_fst_windows.bed \
    -b stdin > fst/annotation/extreme_fst_annotated.txt

# Clean gene list
grep -o "gene=[^;]*" fst/annotation/extreme_fst_annotated.txt | cut -d'=' -f2 | \
  grep -v -E "^LOC|^TRN|^MIR" | sort -u > fst/annotation/extreme_fst_genes.txt

N_EXTREME_WINDOWS=$(wc -l < fst/annotation/extreme_fst_windows.bed)
N_EXTREME_GENES=$(wc -l < fst/annotation/extreme_fst_genes.txt)

echo ""
echo "=== Extreme FST (> 0.5) summary ==="
echo "Total windows with FST > 0.5: ${N_EXTREME_WINDOWS}"
echo "Annotated non-LOC genes:      ${N_EXTREME_GENES}"
echo ""
echo "Extreme FST genes:"
cat fst/annotation/extreme_fst_genes.txt

# === 3. Also report which chromosomes the extreme windows are on ===
echo ""
echo "=== Chromosomes with FST > 0.5 windows ==="
cut -f1 fst/annotation/extreme_fst_windows.bed | sort | uniq -c
