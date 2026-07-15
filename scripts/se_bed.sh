#!/bin/bash
# Usage: bash scripts/se_bed.sh <Project_code> <Reference_BED_path>

Project_code=$1

Ref_BED=${2:-"data/metadata/Human_sorted_pooled_gene_lnc_flank.bed"}

echo "Using Reference BED: ${Ref_BED}"

#  Ensure that the output directory exists
mkdir -p ./results/Serna_bed
mkdir -p ./results/Serna_count

# Generate a temporary BED
awk 'OFS="\t" {print $2, $3, $4, $1}' ./results/Serna_count/${Project_code}_SeRNA_filter_count.tsv > ./results/Serna_bed/tmp.bed

# Delete the header
sed '1d' ./results/Serna_bed/tmp.bed > ./results/Serna_bed/${Project_code}_SeRNA_genome.bed
rm ./results/Serna_bed/tmp.bed

# Use bedtools for filtering
bedtools intersect -v -a ./results/Serna_bed/${Project_code}_SeRNA_genome.bed \
    -b ${Ref_BED} \
    > ./results/Serna_bed/${Project_code}_SeRNA.bed

rm ./results/Serna_bed/${Project_code}_SeRNA_genome.bed

# Match and restore the expression matrix
awk 'NR==FNR{a[$4];next}$1 in a' ./results/Serna_bed/${Project_code}_SeRNA.bed ./results/Serna_count/${Project_code}_SeRNA_filter_count.tsv \
    > ./results/Serna_count/${Project_code}_SeRNA_Anno_count.tsv

echo "Filtered seRNA region count: "
wc -l ./results/Serna_bed/${Project_code}_SeRNA.bed