# sraTOvcf_hg38_or_T2T-CHM13
Step-by-step code for converting SRA files to FASTQ format, followed by trimming, alignment, and variant calling—including quality checks, sorting, and GATK-based processing. This workflow utilizes the best tools available for human genome alignment and variant calling.

This pipeline utilizes certain scripts to operate on the HPC system at coaraci.ifi.unicamp—such as those for using `tmux` and allocating compute resources—but the remainder of the pipeline can be run on any Linux terminal, provided that Miniconda and the necessary tools are installed.

### This command creates and starts a new tmux terminal manager session named jobs.
```
tmux new -s jobs
```
### Opens an interactive shell on node r1n52 of the serial partition with 1 CPU, 110 GB of RAM and a 12-hour time limit in coaraci.ifi.unicamp HPC. Request more CPUs (e.g. `-p par48-x -c 16 --mem=64G`) for the alignment and variant-calling steps.
```
srun -p serial -w r1n52 -c 1 --mem=110G -t 12:00:00 --pty bash
```

### This code configures your terminal session environment (in Bash) so that you can use the Conda (Miniconda) package and virtual environment manager on a high-performance computing (HPC) cluster such as those that employ a module system. Run it again in every new shell, including inside `srun` sessions and `sbatch` jobs.
```
module load miniconda3/24.7.1-gcc-12.2.0-ejsbpa4
eval "$(conda shell.bash hook)"
```
### This code creates a Conda environment configuration file named bioinfo2_coaraci.yml in your home directory (~), containing a list of bioinformatics tools ready for installation.
```
cat > ~/bioinfo2_coaraci.yml << 'EOF'
name: bioinfo2
channels:
  - conda-forge
  - bioconda
dependencies:
  - python=3.11
  - sra-tools
  - parallel-fastq-dump
  - fastqc
  - fastp
  - multiqc
  - bwa
  - bwa-mem2
  - samtools
  - bcftools
  - htslib
  - gatk4
  - freebayes
  - beagle
  - parallel
EOF
```

### These commands globally configure how Conda searches for and downloads packages on your system, by adjusting repository channels and the priority order for searches.

```
conda config --add channels bioconda
conda config --add channels conda-forge
```

### These two commands, when combined, are used to create and activate a new virtual environment in Conda based on a configuration file.

```
conda env create -f ~/bioinfo2_coaraci.yml
conda activate bioinfo2
```
## Download the human genome you will use; for hg38, download:
```
# Illumina iGenomes UCSC hg38 (contains Sequence/WholeGenomeFasta/genome.fa)
wget http://igenomes.illumina.com.s3-website-us-east-1.amazonaws.com/Homo_sapiens/UCSC/hg38/Homo_sapiens_UCSC_hg38.tar.gz
```
### GATK hg38 known sites (SNPs, indels, dbSNP) + tabix indexes: used by BaseRecalibrator (BQSR) to mask real variants when recalibrating base qualities
```
wget https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/1000G_phase1.snps.high_confidence.hg38.vcf.gz
wget https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/1000G_phase1.snps.high_confidence.hg38.vcf.gz.tbi
wget https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz
wget https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz.tbi
wget https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.dbsnp138.vcf.gz
wget https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.dbsnp138.vcf.gz.tbi
```

## Download the human genome you will use; for T2T-CHM13v2.0, download:
### T2T-CHM13v2.0 analysis set for short reads: chrY PARs hard-masked, chrM replaced by rCRS
```
wget -c https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0_maskedY_rCRS.fa.gz
```
### README of the analysis set files, with their md5 checksums
```
wget -c https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/README.txt
```
### Verifies the FASTA download against the md5 listed in the README
```
expected=$(grep 'chm13v2.0_maskedY_rCRS.fa.gz' README.txt | grep -oE '[0-9a-f]{32}' | head -n 1)
observed=$(md5sum chm13v2.0_maskedY_rCRS.fa.gz | cut -d' ' -f1)
[ -n "$expected" ] && [ "$expected" = "$observed" ] && echo "md5 OK" || echo "md5 MISMATCH or not found in README"
```
### Build the reference indexes (not included in the download)
```
gunzip -k chm13v2.0_maskedY_rCRS.fa.gz
samtools faidx chm13v2.0_maskedY_rCRS.fa
gatk CreateSequenceDictionary -R chm13v2.0_maskedY_rCRS.fa -O chm13v2.0_maskedY_rCRS.dict
bwa-mem2 index chm13v2.0_maskedY_rCRS.fa   # needs ~100 GB RAM: run on a compute node, not on the login node
```
### T2T known sites: dbSNP 155 lifted over from GRCh38 by the T2T consortium (SNPs and indels): used by BaseRecalibrator (BQSR) to mask real variants when recalibrating base qualities
```
wget -c https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/annotation/liftover/chm13v2.0_dbSNPv155.vcf.gz
# create the index (not provided with the download); ~40 min on 1 CPU
gatk IndexFeatureFile -I chm13v2.0_dbSNPv155.vcf.gz
```
### Optional (not needed by the pipeline): GRCh38 -> T2T chain, to lift over hg38 files (e.g. Mills and 1000G known sites, or results for hg38-only databases) to T2T coordinates
```
wget -c https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/chain/v1_nflo/grch38-chm13v2.chain
```
### Sets the sample, threads, reference genome and known sites used by all the steps below. Choose T2T-CHM13v2.0 or hg38 (commented lines); REF and KNOWN_SITES must come from the same genome build. Run this block again in every new shell (new tmux window, srun session or sbatch job).
### Note: since `S` is defined here (`S=SRR999581`), the sample ID is replaced by `${S}` in all the following commands. To process another sample, change only this line.
```
S=SRR999581
THREADS="${SLURM_CPUS_PER_TASK:-16}"
```
# Exome target regions (+/- 100 bp padding); the BED must be in the same build as REF (to be run if the sample is WXS)
```
INTERVALS="-L $HOME/hg38/exome_calling_regions.bed -ip 100"
```

# T2T-CHM13v2.0
``` 
REF=$HOME/t2t/chm13v2.0_maskedY_rCRS.fa
KNOWN_SITES="--known-sites $HOME/t2t/chm13v2.0_dbSNPv155.vcf.gz"
```
# hg38 (GRCh38 no-alt analysis set)
```
REF=$HOME/hg38/genome.fa
KNOWN_SITES="--known-sites $HOME/hg38/gatk_resources/Homo_sapiens_assembly38.dbsnp138.vcf.gz --known-sites $HOME/hg38/gatk_resources/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz --known-sites $HOME/hg38/gatk_resources/1000G_phase1.snps.high_confidence.hg38.vcf.gz"
```
# Check that the variables are set
```
echo "S=$S | THREADS=$THREADS | REF=$REF"
echo "$KNOWN_SITES"
```
### Converts the local SRA file into paired FASTQ files (_1.fastq and _2.fastq, with unpaired reads in a separate file), using as many threads as CPUs allocated by Slurm (default 1), showing progress and writing temporary files to the current directory. For WGS this can take many hours on 1 CPU: request more CPUs and enough time.
```
fasterq-dump --split-3 --threads "${SLURM_CPUS_PER_TASK:-1}" --progress --temp . ./${S}/${S}.sra
```
### Checks that the FASTQ files are complete: the number of reads in each file must equal the number of spots in the SRA file.
```
sra-stat --quick --xml ./${S}/${S}.sra | grep -oP 'spot_count="\K[0-9]+' | head -n 1
echo $(( $(wc -l < ${S}_1.fastq) / 4 ))
echo $(( $(wc -l < ${S}_2.fastq) / 4 ))
```
### Compresses every FASTQ file matching SRR999581_*.fastq into .fastq.gz with pigz, a parallel version of gzip.
```
pigz -p "${SLURM_CPUS_PER_TASK:-4}" ${S}_*.fastq
```
### Runs FastQC with 2 threads to generate quality-control reports for the paired-end reads.
```
fastqc -t 2 ${S}_1.fastq.gz ${S}_2.fastq.gz
```
### Generalizable minimal trimming: adapters, low-quality 3' tail (Q20) and very short reads
```
fastp -i "${S}_1.fastq.gz" -I "${S}_2.fastq.gz" \
  -o "${S}_trim_1.fastq.gz" -O "${S}_trim_2.fastq.gz" \
  --detect_adapter_for_pe \
  --cut_tail --cut_tail_window_size 4 --cut_tail_mean_quality 20 \
  --length_required 36 -q 15 -u 40 \
  -j "${S}.fastp.json" -h "${S}.fastp.html" --thread "$THREADS"
```
### Visualizes the read quality again to check if it improved after trimming.
```
fastqc -t 2 ${S}_trim_1.fastq.gz ${S}_trim_2.fastq.gz
```
### Aligns the trimmed paired-end reads with bwa-mem2 (adding a read group), sorts the output by coordinate with samtools.
```
bwa-mem2 mem -t "$THREADS" \
  -R "@RG\tID:${S}\tSM:${S}\tPL:ILLUMINA\tLB:${S}" \
  "$REF" "${S}_trim_1.fastq.gz" "${S}_trim_2.fastq.gz" \
  | samtools sort -@ 4 -m 2G -T "${S}.sorttmp" -o "${S}.sorted.bam" -
```
### ...then indexes the sorted BAM and prints mapping statistics. Uses the `REF` set above; its bwa-mem2 index files must be in the same folder. No intermediate SAM file is written.
```  
samtools index "${S}.sorted.bam"
samtools flagstat "${S}.sorted.bam"
```
### Marks PCR and optical duplicate reads (same start positions), so they are not counted as independent evidence in variant calling, and writes duplication metrics.
```
gatk --java-options "-Xmx48g" MarkDuplicates \
  -I ${S}.sorted.bam \
  -O ${S}.dedup.bam \
  -M ${S}.dedup.metrics.txt
```
### Indexes the deduplicated BAM so GATK can access any region quickly.
```
samtools index ${S}.dedup.bam
```
### Optional: removes the sorted BAM and its index, no longer used after MarkDuplicates.
```
rm ${S}.sorted.bam ${S}.sorted.bam.bai
```
### Builds the base quality recalibration model (BQSR): measures systematic sequencing errors outside known variant sites, using the known sites set above.
```
gatk --java-options "-Xmx48g" BaseRecalibrator \
  -R "$REF" \
  -I ${S}.dedup.bam \
  $KNOWN_SITES \
# $INTERVALS \ # remove the '#' from the beginning of this line when the sample is WXS
  -O ${S}.recal.table
```
# Other option:
```
gatk --java-options "-Xmx40g" BaseRecalibrator \
  -R "$REF" \
  -I ${S}.dedup.bam \
  $KNOWN_SITES \
  -L exome_calling_regions.bed -ip 100 \
  -O ${S}.recal.table
```
### Applies the recalibration model, writing a BAM with corrected base quality scores.
```
gatk --java-options "-Xmx48g" ApplyBQSR \
  -R "$REF" \
  -I ${S}.dedup.bam \
  --bqsr-recal-file ${S}.recal.table \
  -O ${S}.bqsr.bam
```
### Calls variants for this sample in GVCF mode: records variant sites and reference-confidence blocks, so that samples can later be genotyped together.
```
gatk --java-options "-Xmx48g" HaplotypeCaller \
  -R "$REF" \
  -I ${S}.bqsr.bam \
 # $INTERVALS \ # remove the '#' from the beginning of this line when the sample is WXS
  -O ${S}.g.vcf.gz \
  -ERC GVCF \
  --native-pair-hmm-threads "$THREADS"
```
# Other option:
```
gatk --java-options "-Xmx40g" HaplotypeCaller \
  -R "$REF" \
  -I ${S}.bqsr.bam \
  -L exome_calling_regions.bed -ip 100 \
  -O ${S}.g.vcf.gz \
  -ERC GVCF \
  --native-pair-hmm-threads "$THREADS"
```

### Optional: genotypes the single-sample GVCF into a regular per-sample VCF (variant sites only).
```
gatk --java-options "-Xmx48g" GenotypeGVCFs \
  -R "$REF" \
  -V ${S}.g.vcf.gz \
 # -D chm13v2.0_dbSNPv155.vcf.gz \ # -D fills the ID column of the VCF with the rsID for each known variant. This provides in Layer 1 (hs1) what avsnp151 would only provide after the liftover to hg38.
 # -D Homo_sapiens_assembly38.dbsnp138.vcf.gz \ # or this file to hg38
  -O ${S}.vcf.gz
```
# Run the pipeline for more samples, then combine their GVCFs into a single multi-sample .g.vcf.gz file
### Combines the per-sample GVCFs into one multi-sample GVCF (all made with the same reference), ready for joint genotyping with GenotypeGVCFs.
```
gatk --java-options "-Xmx48g" CombineGVCFs \
  -R "$REF" \
  -V SRR999581.g.vcf.gz \
  -V SRR999555.g.vcf.gz \
  -V SRR999568.g.vcf.gz \
  -O AD_WGS_YES_3samples.g.vcf.gz
```
