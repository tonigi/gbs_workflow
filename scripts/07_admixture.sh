#!/bin/bash
# plink (v1.9) conversion, then ADMIXTURE (v1.3.0) with 5-fold cross-validation over K = 1..30 as in the paper.
# How to use: ./07_admixture.sh filtered.vcf [max_k]
# Run from the repo root. Output: 07_admixture/ (cv_errors.txt lists K and CV error)
vcf=$1;
maxk=${2:-30};
mkdir -p 07_admixture;
plink --vcf "$vcf" --allow-extra-chr --double-id --set-missing-var-ids @:# --make-bed --out 07_admixture/snps;
cd 07_admixture;
: > cv_errors.txt;
for k in $(seq 1 "$maxk")
do
    admixture --cv=5 -j4 snps.bed "$k" | tee "log_K${k}.out";
    echo -e "$k\t$(grep 'CV error' "log_K${k}.out" | awk '{print $4}')" >> cv_errors.txt;
done
