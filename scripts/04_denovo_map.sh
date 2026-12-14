#!/bin/bash
# Expects a path to a folder (the one with the filtered, renamed runs) and a populations.txt file
# Example: 03_filter/ populations.txt
# Parameters follow the paper: -m 4 (min stack depth), -M 1 (mismatches within an individual), -n 1 (mismatches between individuals).
mypath=$1;
populations=$2;

mkdir -p 04_denovo; # creates the 04_denovo folder if not already created

denovo_map.pl --samples "$mypath" --popmap ./"$populations" --out-path 04_denovo/ --paired -m 4 -M 1 -n 1 -X "ustacks: --force-diff-len" -X "populations: --vcf --fstats" --threads 4;

