#!/bin/bash
# Drops samples with too few retained read pairs after 03_filter.sh and writes a reduced popmap.
# How to use: ./03b_filter_samples.sh 03_filter/ populations.txt [min_pairs]
# min_pairs defaults to 1000000 (the paper discarded samples with < 1M pairs).
# Run from the repo root. Output: populations_filtered.txt; excluded samples are listed on stdout.
mypath=$1;
popmap=$2;
min_pairs=${3:-1000000};
out=populations_filtered.txt;
: > "$out";
while IFS=$'\t' read -r sample group
do
    [ -z "$sample" ] && continue;
    file="$mypath""$sample"".1.fq.gz";
    if [ ! -f "$file" ]; then
        echo "EXCLUDED $sample (missing $file)";
        continue;
    fi
    pairs=$(( $(zcat "$file" | wc -l) / 4 ));
    if [ "$pairs" -lt "$min_pairs" ]; then
        echo "EXCLUDED $sample ($pairs pairs < $min_pairs)";
    else
        printf '%s\t%s\n' "$sample" "$group" >> "$out";
    fi
done < "$popmap"
echo "Kept $(wc -l < "$out") samples, written to $out";
