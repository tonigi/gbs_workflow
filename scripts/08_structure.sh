#!/bin/bash
# Exports a .structure file with Stacks populations, then runs Structure (v2.3.4) for K = 1..20,
# 200,000 burn-in, 800,000 MCMC, 5 iterations, as in the paper.
# How to use: ./08_structure.sh filtered.vcf populations_filtered.txt [max_k]
# Run from the repo root. Output: 08_structure/
# Choosing K (Evanno deltaK, Puechmaille MedMeanK/MaxMeanK/MedMedK/MaxMedK) is done afterwards on the
# results, e.g. with pophelper (Evanno) and StructureSelector (Puechmaille). Not automated here.
vcf=$1;
popmap=$2;
maxk=${3:-20};
mkdir -p 08_structure;
populations --in-vcf "$vcf" --popmap "$popmap" --structure -O 08_structure/ --threads 4;
sfile=$(ls 08_structure/*.structure | head -1);
# Stacks writes comment lines (#), optionally a locus-name header (empty first field), then two rows per sample.
nrows=$(grep -v '^#' "$sfile" | awk -F'\t' '$1!=""' | wc -l);
numinds=$(( nrows / 2 ));
numloci=$(grep -v '^#' "$sfile" | awk -F'\t' '$1!=""{print NF-2; exit}');
header=$(grep -v '^#' "$sfile" | head -1 | awk -F'\t' '$1=="" {print 1}');
cat > 08_structure/mainparams <<PARAMS
#define BURNIN 200000
#define NUMREPS 800000
#define INFILE $(basename "$sfile")
#define NUMINDS $numinds
#define NUMLOCI $numloci
#define PLOIDY 2
#define MISSING -9
#define ONEROWPERIND 0
#define LABEL 1
#define POPDATA 1
#define POPFLAG 0
#define LOCDATA 0
#define PHENOTYPE 0
#define EXTRACOLS 0
#define MARKERNAMES ${header:-0}
#define RECESSIVEALLELES 0
#define MAPDISTANCES 0
PARAMS
touch 08_structure/extraparams;
cd 08_structure;
for k in $(seq 1 "$maxk")
do
    for rep in 1 2 3 4 5
    do
        structure -m mainparams -e extraparams -K "$k" -o "out_K${k}_rep${rep}" -D "${k}${rep}$RANDOM";
    done
done
