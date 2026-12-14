# GBS workflow

This tutorial explains how to perform GBS data analysis on the Asimina server (or any server) starting from raw reads in fastq format up to the variant calling (vcf format).

- complete list of commands
    
    ```bash
    
    ```
    

## Step 0. Setup

### Step 0.1. Where to run this tutorial

Ideally, you run all of this in a Linux server or a HPC cluster (a cluster of servers) with high computing power. I run most of everything on the department’s Asimina server, which is powerful enough that a few users can use it simultaneously. Since we are doing a tutorial, we will run stuff on our own computing resources. We will need a Linux environment and to install some pieces of software. There are a few options:

- flavia is actually getting an account on asimina.
- install the windows subsystem for linux (wsl) to have a small linux operating system inside your regular windows operating system.
- for mac: you have a unix-like terminal that runs most things already.

We are going to try another option, which is to use Gitpod ([https://www.gitpod.io/](https://www.gitpod.io/)). 

> “***Gitpod is a platform for automated and standardized development environments***.”
> 

In practice this means we can all work on the same environment independently through the browser. I have set up a workspace on Gitpod for us with all the packages and software we need. To use it, though, you will need to sign up to Gitpod with a GitHub or LinkedIn account, which will give you 50 free hours of usage. Make sure to stop all workspaces when you are not using them so you don’t consume your free hours.

Once you have an account, open this link. leave everything as default and click continue. wait until setup is finished (it will take a few minutes)

[https://gitpod.io/new#https://github.com/palenic/gbs_workflow](https://gitpod.io/new#https://github.com/palenic/gbs_workflow)

![image.png](GBS%20workflow/image.png)

![image.png](GBS%20workflow/image%201.png)

this will be the final line, at this point the space is ready for you to use.

A gitpod workspace has a linux terminal, but also other windows. feel free to use or ignore them. we will be working on the terminal.

on the LEFT side there is a file explorer. on the RIGHT UPPER side there is a window to visualize text files. on the RIGHT BOTTOM side there is the terminal. you can open more than one terminal. to stop the workspace once you are done for the day/need a break, click on the orange Gitpod button (bottom left) and press STOP WORKSPACE.

![image.png](GBS%20workflow/image%202.png)

### Step 0.1. Folder structure and software

It is important to keep folders organized. This is the structure I am using to organize GBS projects. The gbs_workflow is the main folder: for most steps, you will run scripts from this folder.

![image.png](GBS%20workflow/image%203.png)

- explanation of different folders
    - 00_fastq : contains raw files
    - 01_demulti : contains demultiplexed samples
    - 02_clean : contains results of adapter and quality trimming
    - 03_filter : contains results of further read cleaning and filtering
    - 04_mapping : contains mapped reads
    - 04_denovo: contains results of stacks’ de novo mapping pipeline (when you don’t have a reference genome)
    - 05_variantcalling : contains variant calling results
    - scripts : contains the scripts we are going to use for the pipeline.
        
        ![image.png](GBS%20workflow/image%204.png)
        
    - software : you can install relevant software here, but i recommend making a different folder in your home directory.

### Step 0.2. Screens and threads

This toy example will run very fast. However, for real data, it will take a long time, up to several hours or even overnight. Thus, always remember to run the main analysis steps on a **screen**. IMPORTANT: if the software you need is in a conda environment, deactivate any environments, open the screen, and then open the environment while in the screen before running your commands.

For large files, try to use multithreading whenever possible; if the program allows it, this speeds up analysis by a lot by parallelising the computations. It is usually specified by a -t or -n or -p argument, but check each program’s specific instructions. 20 to 40 cores/threads is ok, try not to use too many to avoid taking up all the memory in the server (the total n° of threads is 160). You can use `htop` to check how many threads are active.

### Step 0.3. Software

We will use a lot of software. The more general-purpose software is already installed on asimina, but some require installation on your account:

- STACKS
- MultiQC
- FastQC
- R

I recommend installing Miniconda and creating a gbs environment with relevant software.

We will use custom scripts, their filenames usually end with .sh. Make sure you can execute the .sh files, otherwise run this command to make them executable: `chmod 755 <scriptname.sh>`

### Step 0.3. Raw data

Follow instructions from the sequencing provider to download your real data in the `00_fastq` directory. DO NOT decompress (gunzip) the fastq.gz (it is not necessary). Make sure to control the md5 checksums. For this example, the example data should already be there.

### Step 0.4. Library structure

Here is the library structure we expect to find. 

![image.png](GBS%20workflow/image%205.png)

I have reversed and complemented the read 2.

![image.png](GBS%20workflow/image%206.png)

- Blue: inline barcode
- Yellow: ApeKI restriction site
- Other colors: adapters/primers

If the fragment is long, the read2 might not “reach” the beginning of read1 and viceversa. The ONLY PLACE you are guaranteed to find the barcode is on READ 1.

## Step 1. Raw read quality assessment

We are running this example on a small subset of GBS reads. We will download the raw data in the `00_fastq` directory.

First, we will check quality of the raw reads. To do this, we will move in the `00_fastq` directory and run fastqc and multiqc.

Fastqc needs as input the filenames to analyse while Multiqc takes a folder and scans the whole folder for Fastqc results. We also specify an output filename (-n).

```bash
cd 00_fastq
fastqc *.fq.gz
multiqc ./ -n multiqc_raw
```

Now you will have the following files.

![image.png](GBS%20workflow/image%207.png)

Download `multiqc_raw.html`. We will do a more thorough QC later. If you are on the server, you can download with scp command or filezilla. If you are on gitpod, you can download a file by right-clicking on it in the file explorer (left side). Open the multiqc report and check that:

- The number of reads is consistent with your expectations

![image.png](GBS%20workflow/image%208.png)

- The N content is low
- There is adapter contamination

![image.png](GBS%20workflow/image%209.png)

- There is a high level of duplicate reads
    - it is only about 12% because this is a subset, but normally it is much higher, even 80% is normal.

## Step 2. Demultiplexing

### Step 2.1 Reading barcodes

We need to separate the reads based on the internal barcode. We need to move in the main folder before running. We will run the script `01_demultiplex.sh` which is a wrapper of STACKS’ `process_radtags` program.

- relevant `process_radtags` arguments
    - -1 read1 file
    - -2 read2 file
    - -o output folder
    - -b barcode file
    - -e restriction enzyme (in this case apeKI)
    - -r : rescue cut sites and barcodes up to a 1bp mismatch
    - —threads number of threads (I set 4 because the gitpod environment is small, i usually set it to 20 or 40 on the server)
    - —inline-null barcode is inline on read 1 (this is the default behaviour)

We need a barcode file, which is a tab-separated list of barcodes and their associated sample names.

![image.png](GBS%20workflow/image%2010.png)

We call 01_demultiplex.sh and provide in order the read1 file, read2 file and barcodes file.

```bash
# print working directory to make sure you are in gbs_workflow
pwd
# if you are in 00_fastq: move up a directory
# cd ..
# now you can demultiplex
./scripts/01_demultiplex.sh 00_fastq/Sal_subsample_3M_r1.fq.gz 00_fastq/Sal_subsample_3M_r2.fq.gz barcodes_4.txt

```

STACKS will print a log on the screen.

![image.png](GBS%20workflow/image%2011.png)

In this step, STACKS will read the barcode and make sure that the restriction site is present. You can check on the success by looking at the percentage of retained reads. 

Now let’s go inside the 01_demulti folder. 

```bash
cd 01_demulti
ls
```

We will have three main things to look for:

- for each sample, a `<sample>.1.fq.gz` and `<sample>.2.fq.gz` file with the forward and reverse reads. Here we have HA.AQ.1.1 and HA.AQ.1.2.

![image.png](GBS%20workflow/image%2012.png)

- folder `unpaired_reads` contains the reads that were left unpaired after the demultiplexing step. Ideally they should be very small and not contain many reads.
- a `process_tadtags.00_fastq.log` file which is STACKS’ log file.

Let us inspect the log file.

- Go to the `total_raw_read_counts` section and make sure that the Retained Reads and Properly Paired reads percentages are close to 100%.

![image.png](GBS%20workflow/image%2013.png)

- in the `per_barcode_raw_read_counts` section of the file you will have statistics for each sample. You can extract this section with:

```bash
stacks-dist-extract process_radtags.log per_barcode_raw_read_counts > demulti_stats.txt
# note that depending on the version of STACKS this file might be called process_radtags.00_fastq.log
```

- download `demulti_stats`, open it in Excel and do some analysis on it.
- We have 3M pairs of reads in the raw data. How many reads per sample would you expect? What is the average number of actual reads per sample and are they evenly distributed?
    - answer
        
        Theoretical average: 6,000,000 / 96 = 62,500
        Real average: MEAN(Total) = 62,799.25
        std. dev.: 49,652.86
        
        ---
        
- For example, here I can see that sample SA.HR.2.1 is exceptionally bad, as it has a low percentage of retained and paired reads.

![image.png](GBS%20workflow/image%2014.png)

- if this was a real analysis, you would want to have at least 5 M of properly paired reads for each sample. You can start to keep track of what samples are failing step by step. You don’t expect all samples to have the same amount of reads, there will be a large variation, but you should have as many samples as possible with at least 5M reads.
- We will now proceed with a much smaller set of samples for simplicity. Run the following set of command to delete most of the data we have used until now and only keep the [PR.VI](http://PR.VI) samples.

```bash
# make sure you are in 01_demulti
cd /workspace/gbs_workflow/01_demulti
# move files in a temporary dir
mkdir temp
mv PR.VI.9* temp/
mv PR.VI.6* temp/
mv PR.PN.4* temp/
mv SA.HR.1* temp/
# remove unwanted
rm *.fq.gz
# put them back in 01_demulti and remove dir
mv temp/*.fq.gz .
rm -rf temp
# get a list of the files we kept
ls *1.fq.gz | sed 's/.1.fq.gz//g' > ../readpairs.txt
cd ..
```

### Step 2.2. QC after demultiplexing

While in `01_demulti`, we run Fastqc. It is better to create a `stats` folder to store the result files.

```bash
cd /workspace/gbs_workflow/01_demulti
mkdir stats
fastqc *.fq.gz -o stats/
cd stats
multiqc . -n multiqc_demulti --interactive
# we add interactive because with a lot of files 
# it is disabled by default
```

Notice these things:

- The length of reads now differs between read1 and read2, because the barcode was removed from read1.

![image.png](GBS%20workflow/image%2015.png)

- Normally, for GBS, the % of duplicated sequences is very high. This is expected as this is a reduced representation method. Because in this example we use very little reads, we do not have this warning.
- Quality scores will be lowering at the end of the read. They will also be low at the start of read2.
- The % of G highly increases at the end of the read. This is because our fragments are very small and sometimes shorter than what the sequencer can sequence. An absence of signal is interpreted as a G. We will discard these “G tails” later.
- Download any one file for a read1, go in the “Per base sequence content” section. Can you tell why the first few letters have a super skewed frequency distribution in favor of C[A/T]GC?

![image.png](GBS%20workflow/image%2016.png)

- hint
    
    ![image.png](GBS%20workflow/image%2017.png)
    
- Look in the “Adapter content” section

![image.png](GBS%20workflow/image%2018.png)

In the next steps we will take care of all these issues.

## Step 3. Cleaning

### Step 3.1 Trimming

Make sure you are in the main directory, then run `02_trim_fastp.sh` by specifying the path to raw, demultiplexed files, the read pairs and the adapter sequences. The script is a wrapper for `fastp` and we supply it the folder with raw files, a readpairs file and a file with adapter sequences to remove.

- relevant `fastp` parameters
    - —in1, —in2 input files
    - —dont-eval-duplication
    - —length-required 50 discard reads shorter than 50bp after trimming
    - —trim-poly-g cut the polyG tails
    - —poly_g_min_len 5 minimum number of consecutive Gs for polyG trimming
    - —cut_tail / —cut_front cut bases of low quality starting from the end / beginning of the read with a sliding window method
    - —cut_*_window_size size for the sliding window
    - —cut_*_mean_quality minimum mean quality for sliding window trimming (cut bases if the mean quality in the window is lower than this value)

`readpairs.txt` is a txt file with one sample name per line: we will do this on a subset of the samples so it runs faster, normally you would have all of your samples.

![image.png](GBS%20workflow/image%2019.png)

```bash
cd /workspace/gbs_workflow
./scripts/02_trim_fastp.sh 01_demulti/ readpairs.txt adapters.txt
```

### Step 3.2 QC after trimming

Once it is done running, enter folder `02_clean` and run statistics as [before](GBS%20workflow%20b9af8e84cf418308ac860197267a9323.md), then download the multiqc report.

Now for the QC.

- length has been reduced
- quality should be high all across the read
- there should be no adapter contamination detected
- the reads should not have “G tails” anymore.

![image.png](GBS%20workflow/image%2020.png)

![image.png](GBS%20workflow/image%2021.png)

## Step 4. Filtering

We apply another quality filter with STACKS. We will run script `03_filter.sh` which is another wrapper for `process_radtags` by providing the clean files folder and read pairs. It will also extract staticd stics from the logs.

- `process_radtags` relevant parameters
    - reads -1 and -2
    - -e apeKI
    - -r : rescue 1 bp mismatch
    - -c : clean data; remove reads with N
    - -q : remove low quality reads
    - —adapter-1 and —adapter-2 : custom adapters
    - — threads 20
    - —prefix to change the file prefix and remove some clutter

```bash
cd /workspace/gbs_workflow
<u>./scripts/03_filter.sh 02_clean/ readpairs.txt
cd 03_filter</u>
```

What you will find:

- paired, filtered reads
- unpaired reads folder
- logs folder with the `process_radtags` log for each file
- summary_transp.txt

Download `summary_transp.txt` and import it in excel. Transpose the table and give it colnames:

| sample | total_clean | Adapter | Barcode not found | Low quality | RAD cutsite not found | Retained | Properly Paired |
| --- | --- | --- | --- | --- | --- | --- | --- |

As before, check that the number of Retained and Paired reads is high enough. Ideally you want at least 5M reads per sample. You can remove from the following analysis steps samples with too little reads. For this example the numbers will still be super low.

Inside `03_filter` you will have your clean, filtered, paired reads, ready for mapping.

## Step 5. De novo mapping

The next steps depend on whether you are doing a reference-based or a *de novo* analysis (=without a reference genome).

Let us try with STACKS’ built-in *de novo* mode, which has the following phases:

- Identical reads are grouped in *stacks*
- Similar stacks are grouped into *loci*
- Corresponding loci of all the individuals are grouped in a catalog
- Corresponding loci of each individual are compared to the catalog to determine the allelic variants present in each site in each individual. The list of variants can be written to a vcf file.
- Population genetics statistics (Fst, Ho, He….) can be computed.
    - To compute statistics, a file providing a classification of each sample in several populations can be provided.

Remember this distinction:

- a **locus** is a short sequence that results from the *de novo* assembly. GBS loci should be a few 100’s of bp long, this number depends on the size of your library,
- a **site** is an individual base in a locus. if the locus is 100 bp long, it has 100 sites.

These steps are all integrated in the denovo_map.pl pipeline. We will run script 04_denovo_map.sh which is a wrapper for denovo_map.pl by providing the folder with filtered reads and a list connecting each sample to a population (populations.txt):

![image.png](GBS%20workflow/image%2022.png)

- `denovo_map` relevant parameters
    - --samples folder with read files
    - --popmap population map linking samples to populations
    - --out-path output folder
    - -- paired we have paired-end reads
    - -m, -M, -n: parameters to optimize de novo stack assembly. we are not using them here.
    - -- force-diff-len: stacks expects reads with uniform length, but the trimming we performed before means the reads may be different lengths depending on sequencing quality
    - --vcf: produce a vcf file with variants
    - --min-samples-per-pop: minimum % of samples per population that need to have genotyping data for a variant in order for that variant to be kept. we are not using it here, generally it is good practice to set this at 80% ore more (stacks manual says 65% but i don’t like it)
    - --fstats: compute f statistics
    - **--write-single-snp** — restrict data analysis to only the first SNP per locus. this is common practice for GBS, we are not doing it for now

```bash
./scripts/04_denovo_map.sh 03_filter populations.txt
```

We will have a ton of output files. Let us extract some useful statistics with these commands:

```bash
stacks-dist-extract gstacks.log.distribs effective_coverages_per_sample > coverage_per_sample.txt
```

Open the newly created file.

![image.png](GBS%20workflow/image%2023.png)

This will tell us the number of loci per sample and the average coverage per sample over the assembled loci. We want this to be above 10 ideally. N_used_fw_reads is the number of read1 that were used for that sample. If it is a lot lower than the available reads, something is wrong.

Open gstacks.log and scroll to the end:

![image.png](GBS%20workflow/image%2024.png)

We got 693 GBS loci in total. On each locus on average 102 sites were genotyped. 

Run the following command and open the new file:

```bash
stacks-dist-extract populations.log.distribs loci_per_sample > loci_per_sample.txt
```

![image.png](GBS%20workflow/image%2025.png)

This will tell us, of the 693 total loci, how many were absent in each sample. It is normal to have quite high percentages here. Normally, we would put a filter upstream so that only sites that are present in a good amount of samples are kept.

Now run this and open the file.

```bash
stacks-dist-extract populations.log.distribs variant_sites_per_sample > varsites_per_sample.txt
```

![image.png](GBS%20workflow/image%2026.png)

This is the same statistic, but we are only talking about the **variant** sites (=polymorphic). This means there are 75 SNPs for which at least one sample has a different genotype than the others. 

Open populations.log and scroll to this section:

![image.png](GBS%20workflow/image%2027.png)

As we saw before, of the >70k genotyped sites, only 75 are variant between different samples. It is normal that only a small fraction of sites are variable. For a real analysis you would like at the very least 1000 variant sites. And as you can see the loci are 92 bp on average.

Scroll a little more:

![image.png](GBS%20workflow/image%2028.png)

![image.png](GBS%20workflow/image%2029.png)

Here are summary statistics for the populations we specified as well as pariwise Fst. Here we have grouped the samples in populations. But what if I want to group the samples according to the species, or a different classification? You can re-run only the last step of the analysis, which is very fast, and it is called “**populations**”.

> Stacks is designed so that you run the core pipeline once (or several times to optimize parameters, then complete the final run), but once it is complete, the core information (assembled loci, genotyped and phased into haplotypes across the meta-population) is complete and does not need to be further modified. It is common to then run the **populations** program multiple times. **populations** will read the core pipeline outputs and can then be used to filter the data in many ways, to export the data in different formats, or to apply different population maps so the population genetics statistics are calculated according to those different maps (e.g. by geography, phenotype, or environmental variable).
> 

Additionally, populations can also export the data in a number of different formats to perform various types of analyses.

![image.png](GBS%20workflow/image%2030.png)

Let us try to run populations with this alternative map:

![image.png](GBS%20workflow/image%2031.png)

```bash
cd /workspace/gbs_workflow/04_denovo
mkdir populations_spp
populations -P . -O populations_spp/ --fstats -M ../populations_2.txt
```

## Step 5.b Reference-based mapping

The steps to perform a reference-based analysis are as follows:

- prepare an index for your reference genome
- align the reads to the reference and obtain a sorted .bam file for each sample
- merge all the .bam files into one big file and add read-group information to distinguish between the different samples
    - get information on the number of sites sequenced per sample and in total, and the number of shared sites
- call the variants
- filter the .vcf of variants to only keep high quality variants
- analyze the vcf (i.e. missing data, coverage, etc)

First let us prepare the reference genome index.

```bash
## Index the reference genome
bwa index my_reference_genome.fasta
samtools faidx my_reference_genome.fasta
```

Then we map using a custom script that calls bwa.

```bash
./scripts/map_bwa.sh 03_filter genome_references/my_reference_genome.fasta readpairs.txt
## sort the files and keep only the mapped reads (-F 4)
for x in $(cat readpairs.txt); do samtools view -F 4 -o "$x"".bam" "$x"".bam" | samtools sort -@40 -o "$x"".bam" -; done
```

Now we merge the bams (the -s argument is optional; if you omit it, the read group will be named the same as the file name)

p.s. to have a list of files to put in the command i usually do an ls and then process the output in notepad++ to replace newlines with -b so i have a mostly ok list to copy and paste

```bash
bamaddrg -b sample1.bam -s sample1 -b sample2.bam -s sample2 ... > all_samples.bam
samtools index all_samples.bam
```

Now we get an estimate of the number of sites sequenced in total and for each sample, and then we intersect the sites to see the percentage of shared sites btw all samples. The "" mess up the colors for me but it should still work

```bash
bedtools bamtobed -i <all_samples.bam> | bedtools merge -i - > all_samples.sites.bed
for x in $(cat readpairs.txt); do bedtools bamtobed -i "$x"".bam" | bedtools merge -i - > "$x"".sites.bed"; done
touch shared.sites.txt; for x in *.sites.bed; do nx=$(bedtools intersect -wa -a all_samples.sites.bed -b "$x" | wc -l); echo "$x"" ""$nx" >> shared.sites.txt; done
```

Finally we can use FreeBayes for variant calling

```bash
freebayes -b all_samples.bam -f my_reference_genome.fasta -v all_samples.vcf -m 30 -q 30 --min-coverage 10 --limit-coverage 10000

## For big files, it is recommended to use a Perl script to split the BAM files
## and run parallel processes
/data/00_software/GenoToolBox/SNPTools/MultiThreadFreeBayes -b all_samples.bam -f my_reference_genome.fasta -o all_samples.variant_call -t 24 -p '-u;-m=30;-q=30;--limit-coverage=10000;--min-coverage=10'
# if you cannot find it: its here
# https://github.com/aubombarely/GenoToolBox/blob/master/SNPTools/MultiThreadFreeBayes

## Get the variant call metrics
bgzip --threads 24 all_samples.vcf
tabix all_samples.vcf.gz
vcf-stats -p all_samples.variant_stats/ all_samples.vcf.gz
```

then you can use vcftools to get various stats with options —site-quality, —depth, —site-mean-depth, —missing-indv, —missing-site, —quality etc etc and either vcftools or bcftools to filter the vcf for high quality variants, distance thinning, low coverage, etc. you can check out aure’s tutorial on Simple Variant Calling for Short Reads for details (or see the code i usually run)

```bash
bcftools view --types snps ../salvia_pools134_mapped.vcf.gz | vcftools --vcf - --keep pratensis_list --minQ 30 --minDP 5 --min-meanDP 5 --out pratensis_snps_q30_dp5 --recode --recode-INFO-all
vcftools --vcf pratensis_snps_q30_dp5.recode.vcf --remove ../../remove_conservative.txt --max-missing 0.98  --maf 0.0035 --min-alleles 2 --max-alleles 2 --thin 1000 --recode --recode-INFO-all --out pratensis_q30_dp5_removecons_m0.98_bp_1kb 
```

you can even filter vcf files in R 

you can use populations on a vcf obtained this way to get population genetics statistics, Ho, He, Fis, Fst etc…