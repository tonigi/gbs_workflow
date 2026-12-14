# gbs_workflow: overview

There is no `gbs` directory. This describes `gbs_workflow/`.

## What it is
`gbs_workflow/` is a small git repo (origin `palenic/gbs_workflow`) with a teaching-style pipeline for **genotyping-by-sequencing (GBS)** data. The data are paired-end Illumina reads from an ApeKI digest. The samples look like plant populations, with labels such as `pratensis` and `saccardiana`, and codes like `PR.PN.4.10` and `SA.HR.1.1`. The pipeline uses Stacks, fastp and FastQC. The `.gitpod.yml` shows it was built to run in Gitpod. That file installs mamba, fastp, multiqc, FastQC and Stacks 2.68. It also downloads a 3M-read subsample (`Sal_subsample_3M.tar.gz`) into `00_fastq/`.

## Layout
The numbered folders are the pipeline stages. Each has only a `.gitignore` that ignores its contents, so the repo has no data in it.

| Stage | Folder | Script | What it does |
|---|---|---|---|
| 0 | `00_fastq/` | n/a | Holds the raw reads. |
| 1 | `01_demulti/` | `01_demultiplex.sh` | Runs Stacks `process_radtags` with `-e apeKI -r`. It splits reads by `barcodes_4.txt` and moves the `*rem*` (orphan) reads into `unpaired_reads/`. |
| 2 | `02_clean/` | `02_trim_fastp.sh` | Trims each pair listed in `readpairs.txt` with fastp. It uses the adapters in `adapters.txt`, a minimum length of 50, poly-G trimming, and a Q30 sliding window on both ends. |
| 2 | `02_clean/` | `02_trim.sh` | An older version of the trimming step that uses `fastq-mcf`. |
| 3 | `03_filter/` | `03_filter.sh` | Runs `process_radtags -c -q` with hard-coded Illumina adapters. It then collects the logs and builds `summary_total.txt` of raw read counts per sample. |
| 4 | `04_denovo/` | `04_denovo_map.sh` | Runs `denovo_map.pl` (paired, `--force-diff-len`) with a popmap. It writes a VCF and F-statistics through `populations`. |
| 4 | `04_mapping/` | `04_ref_mapping.sh` | The reference-mapping alternative. **Empty stub.** |
| 5 | n/a | `05_variant_calling.sh` | **Empty stub.** |

## Input files
- **`barcodes_4.txt`** maps about 90 barcodes (4 to 8 bp) to sample IDs. Barcode length varies, which is why `--force-diff-len` is used.
- **`readpairs.txt`** lists the 20 sample prefixes that scripts 02 and 03 loop over.
- **`populations.txt`** is a popmap with four groups: `pratensis_it_1`, `pratensis_it_2`, `saccardiana_it` and `saccardiana_hr`.
- **`populations_2.txt`** is a popmap with two groups, `pratensis` and `saccardiana`.
- **`adapters.txt`** holds the Illumina adapter sequences, forward and reverse-complement, for fastp. It has two versions of the P5 index adapter, the original and a `_correct` one, which suggests a fix to an earlier typo.

## Things to be aware of
- **The scripts expect to run from the repo root.** They use relative paths such as `./01_demulti/` and `02_clean/`.
- **`process_radtags` is used for both demultiplexing and filtering.** Script 03 re-runs it with `-c -q` and adapter flags, but its `-e apeKI -r` will try to rescue cut sites again. Script 01 already did that.
- **`02_trim_fastp.sh` writes outputs without the `_clean` suffix.** The `fwname` it builds is `basename -s .fq.gz` applied to `X.1.fq.gz.fq.gz`, which gives `X.1.fq.gz`. Script 03 then reads `X.1.fq.gz` from whatever folder you pass it. This works, but it is fragile.
- **`02_trim.sh` looks broken.** It passes `-o` twice and puts the adapters in the wrong position for `fastq-mcf`. It also isn't referenced anywhere, so it's probably legacy.
- **The `for pair in $(cat ...)` loops** would break on sample names with spaces. The current names don't have any.
- **The reference-mapping and variant-calling branch is unfinished.**

## Comparison with the paper
The parent folder holds `literature/AOBP-2026-192_Proof_hi.pdf` (*Campanula thyrsoides* subsp. *carniolica*, AoB PLANTS submission AOBP-2026-192). I compared its "Bioinformatic analyses" section with the scripts. The repo covers the paper's pipeline up to SNP calling. It stops before SNP filtering and everything after.

### What matches
| Step | Paper | Repo |
|---|---|---|
| Library | GBS (Elshire 2011), ApeKI, inline barcodes, 96 samples | `barcodes_4.txt` (about 90 barcodes of 4-8 bp), `-e apeKI` |
| Demultiplexing | Stacks 2.68 | `01_demultiplex.sh` runs `process_radtags -e apeKI -r`; `.gitpod.yml` installs Stacks 2.68 |
| Trimming | fastp: adapters, low quality, poly-G, mean Q30, minimum length 50 | `02_trim_fastp.sh` uses `--adapter_fasta`, `--trim_poly_g`, a Q30 sliding window and `--length_required 50` |
| Adapter cleanup | `process_radtags` with adapters, `-e apeKI`, `-r`, `-c`, `-q` | `03_filter.sh` uses the same flags plus `--adapter-1` and `--adapter-2` |
| SNP calling | `denovo_map.pl` | `04_denovo_map.sh` |

### Differences and gaps
1. **`denovo_map.pl` parameters.** The paper uses `-m 4`, `-M 1` and `-n 1`. It chose them by testing random combinations with a custom scoring function that rewarded coverage and number of loci and penalised SNPs per locus. `04_denovo_map.sh` sets none of these, so it runs with the Stacks defaults and would not reproduce the paper's catalog. The tuning step is not in the repo.
2. **`ustacks --force-diff-len`.** The repo uses it because barcode lengths vary. The paper doesn't say whether it was used.
3. **Sample exclusion.** The paper dropped 3 samples with fewer than 1 million retained read pairs and ran `denovo_map` on 103 samples. The repo only builds `summary_total.txt` of read counts and does not filter on it. `populations.txt` and `readpairs.txt` list about 20 samples, which looks like the teaching subset rather than the paper's data.
4. **`populations` step.** The repo runs it through `denovo_map` with `--vcf --fstats`. The paper uses it only after filtering, for pi, private alleles, HWE and the `.structure` export.
5. **Not in the repo (everything downstream of the VCF):**
   - vcftools filtering: `--max-missing 0.9`, `--maf 0.005`, `--minDP 5`, `--min-meanDP 5`, `--thin 1000`.
   - `vcf2phylip` (v2.0), then IQ-TREE 2.4.0 with ModelFinder Plus and UFBoot (3000 replicates), rooted on the outgroup (CTT).
   - PCA in R.
   - plink, then ADMIXTURE with `--cv` over K = 1-30.
   - Structure (K = 1-20, 200k burn-in, 800k MCMC, 5 iterations) with the Evanno and Puechmaille methods.
   - FIS (hierfstat), pairwise FST (StAMPP, 9999 bootstraps) and a Mantel test (vegan).
   - Flow cytometry for genome size is wet-lab work, unrelated to the pipeline.
6. **Reference mapping and variant calling.** These are empty stubs. The paper uses only the de novo route.
7. **Minor points.**
   - The paper says "mean Phred score of 30" for fastp. The repo uses front and tail sliding windows of size 2, and the paper gives no window size.
   - The repo runs `process_radtags` twice, in `01` and in `03`. The paper's wording could be read as one pass.

### Suggested minimum changes to reproduce the paper
- Add `-m 4 -M 1 -n 1` to `04_denovo_map.sh`.
- Add a read-count filter that drops samples below 1M pairs.
- Add a `05_filter_vcf.sh` with the vcftools command from the paper.
