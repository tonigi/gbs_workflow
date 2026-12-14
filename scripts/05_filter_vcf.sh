#!/bin/bash
# Filters the SNPs from denovo_map.pl as in the paper (vcftools v0.1.16).
# How to use: ./05_filter_vcf.sh 04_denovo/populations.snps.vcf [out_prefix]
# Run from the repo root. Output: <out_prefix>.recode.vcf (default 05_filter_vcf/filtered)
vcf=$1;
out=${2:-05_filter_vcf/filtered};
mkdir -p "$(dirname "$out")";
vcftools --vcf "$vcf" \
  --max-missing 0.9 \
  --maf 0.005 \
  --minDP 5 \
  --min-meanDP 5 \
  --thin 1000 \
  --recode --recode-INFO-all \
  --out "$out";
