#!/bin/bash
# Usage: bash scripts/genome_filter.sh <Project_code> <Reference_BED_path>

Project_code=$1
# By default, the human reference file is used. If a second parameter is provided when running the script, the file provided by the user will be used
Ref_BED=${2:-"data/metadata/Human_sorted_pooled_gene_lnc_flank.bed"}

echo "Using Reference BED: ${Ref_BED}"

# Make sure the output and intermediate file directories exist
mkdir -p ./results/erna_bed
mkdir -p ./results/erna_count

# Extract the first four columns (Chr, Start, End, Geneid) to generate a temporary BED
awk 'OFS="\t" {print $2, $3, $4, $1}' ./results/erna_count/${Project_code}_eRNA_filter_count.tsv > ./results/erna_bed/tmp.bed

# Delete the header
sed '1d' ./results/erna_bed/tmp.bed > ./results/erna_bed/${Project_code}_eRNA_genome.bed
rm ./results/erna_bed/tmp.bed

# Use bedtools to filter out areas that overlap with known transcripts
bedtools intersect -v -a ./results/erna_bed/${Project_code}_eRNA_genome.bed \
    -b ${Ref_BED} \
    > ./results/erna_bed/${Project_code}_eRNA.bed

rm ./results/erna_bed/${Project_code}_eRNA_genome.bed

# Switch back to TSV and use AWK to match the Index to restore the expression matrix
awk 'NR==FNR{a[$4];next}$1 in a' ./results/erna_bed/${Project_code}_eRNA.bed ./results/erna_count/${Project_code}_eRNA_filter_count.tsv \
    > ./results/erna_count/${Project_code}_eRNA_Anno_count.tsv

echo "Filtered eRNA region count: "
wc -l ./results/erna_bed/${Project_code}_eRNA.bed