#!/bin/bash
# Maximum likelihood tree as in the paper: vcf2phylip (v2.0) then IQ-TREE 2 (ModelFinder Plus, UFBoot 3000).
# How to use: ./06_phylogeny.sh filtered.vcf outgroup_sample1[,outgroup_sample2,...]
# Run from the repo root. vcf2phylip.py must be on the PATH. Output: 06_phylogeny/
# The ASC model is used because a SNP alignment has no invariant sites (the paper's best model was TVM+F+ASC+R3).
vcf=$1;
outgroup=$2;
mkdir -p 06_phylogeny;
vcf2phylip.py -i "$vcf" --output-folder 06_phylogeny/ --output-prefix snps;
iqtree2 -s 06_phylogeny/snps.min4.phy -m MFP+ASC -B 3000 -T AUTO --prefix 06_phylogeny/snps ${outgroup:+-o "$outgroup"};
