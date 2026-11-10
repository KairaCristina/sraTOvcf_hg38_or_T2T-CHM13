# sraTOvcf_hg38_or_T2T-CHM13
Step-by-step code for converting SRA files to FASTQ format, followed by trimming, alignment, and variant calling—including quality checks, sorting, and GATK-based processing. This workflow utilizes the best tools available for human genome alignment and variant calling.

This pipeline utilizes certain scripts to operate on the HPC system at coaraci.ifi.unicamp—such as those for using `tmux` and allocating compute resources—but the remainder of the pipeline can be run on any Linux terminal, provided that Miniconda and the necessary tools are installed.

### This command creates and starts a new tmux terminal manager session named jobs.
```
tmux new -s jobs
```
### Opens an interactive shell on node r1n52 of the serial partition with 1 CPU, 110 GB of RAM and a 12-hour time limit in coaraci.ifi.unicamp HPC
```
srun -p serial -w r1n52 -c 1 --mem=110G -t 12:00:00 --pty bash
```

### This code configures your terminal session environment (in Bash) so that you can use the Conda (Miniconda) package and virtual environment manager on a high-performance computing (HPC) cluster such as those that employ a module system.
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
### Download the human genome you will use; for hg38, download:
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

### Download the human genome you will use; for T2T-CHM13v2.0, download:
### T2T-CHM13v2.0 analysis set for short reads: chrY PARs hard-masked, chrM replaced by rCRS
```
wget -c https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0_maskedY_rCRS.fa.gz
```
### README: the analysis set files
```
wget -c https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/README.txt
```
### Build the reference indexes (not included in the download)
```
gunzip -k chm13v2.0_maskedY_rCRS.fa.gz
samtools faidx chm13v2.0_maskedY_rCRS.fa
gatk CreateSequenceDictionary -R chm13v2.0_maskedY_rCRS.fa -O chm13v2.0_maskedY_rCRS.dict
bwa-mem2 index chm13v2.0_maskedY_rCRS.fa   # needs ~100 GB RAM: run as a cluster job
```
### T2T known sites: dbSNP 155 lifted over from GRCh38 by the T2T consortium (SNPs and indels): used by BaseRecalibrator (BQSR) to mask real variants when recalibrating base qualities
```
wget -c https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/annotation/liftover/chm13v2.0_dbSNPv155.vcf.gz
# create the index (not provided with the download)
gatk IndexFeatureFile -I chm13v2.0_dbSNPv155.vcf.gz
```
### optional (not needed by the pipeline): GRCh38 -> T2T chain, to lift over hg38 files (e.g. Mills and 1000G known sites, or results for hg38-only databases) to T2T coordinates
```
wget -c https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/chain/v1_nflo/grch38-chm13v2.chain
```
### Converts the local SRA file into paired FASTQ files (_1.fastq and _2.fastq, with unpaired reads in a separate file), using as many threads as CPUs allocated by Slurm (default 1), showing progress and writing temporary files to the current directory.
```
fasterq-dump --split-3 --threads "${SLURM_CPUS_PER_TASK:-1}" --progress --temp . ./SRR999581/SRR999581.sra
```
### It compresses every FASTQ file matching SRR999581_*.fastq into .fastq.gz with pigz, a parallel version of gzip.
```
pigz -p "${SLURM_CPUS_PER_TASK:-4}" SRR999581_*.fastq
```
### Runs FastQC with 2 threads to generate quality-control reports for the paired-end reads.
```
fastqc -t 2 SRR999581_1.fastq.gz SRR999581_2.fastq.gz
```
### Generalizable minimal trimming: adapters, low-quality 3' tail (Q20) and very short reads
```
fastp -i "${S}_1.fastq.gz" -I "${S}_2.fastq.gz" \
  -o "${S}_trim_1.fastq.gz" -O "${S}_trim_2.fastq.gz" \
  --detect_adapter_for_pe \
  --cut_tail --cut_tail_window_size 4 --cut_tail_mean_quality 20 \
  --length_required 36 -q 15 -u 40 \
  -j "${S}.fastp.json" -h "${S}.fastp.html" --thread 16
```
### Visualize the read quality again to check if it improved after trimming.
```
fastqc -t 2 SRR999581_trim_1.fastq.gz SRR999581_trim_2.fastq.gz
```
### Aligns the trimmed paired-end reads with bwa-mem2 (adding a read group), sorts the output by coordinate with samtools, then indexes the sorted BAM and prints mapping statistics. Set `REF` to the reference genome you want to use, e.g. T2T-CHM13v2.0 (`chm13v2.0_maskedY_rCRS.fa`) or hg38 (`genome.fa`); its bwa-mem2 index files must be in the same folder.
```
S=SRR999581
REF= chm13v2.0_maskedY_rCRS.fa # or ~/Homo_sapiens/UCSC/hg38/Sequence/WholeGenomeFasta
/genome.fa
THREADS="${SLURM_CPUS_PER_TASK:-16}"

bwa-mem2 mem -t "$THREADS" \
  -R "@RG\tID:${S}\tSM:${S}\tPL:ILLUMINA\tLB:${S}" \
  "$REF" "${S}_trim_1.fastq.gz" "${S}_trim_2.fastq.gz" \
  | samtools sort -@ 4 -m 2G -T "${S}.sorttmp" -o "${S}.sorted.bam" -

samtools index "${S}.sorted.bam"
samtools flagstat "${S}.sorted.bam"
```
### Optional: removes intermediate files that will no longer be used
```
rm SRR999581.sam SRR999581.bam
```
###
```
gatk --java-options "-Xmx48g" MarkDuplicates \
  -I SRR999581.sorted.bam \
  -O SRR999581.dedup.bam \
  -M SRR999581.dedup.metrics.txt
```
###
```
samtools index SRR999581.dedup.bam
```
###
```
rm SRR999581.sorted.bam SRR999581.sorted.bam.bai
```
###
```
gatk --java-options "-Xmx48g" BaseRecalibrator \
  -R genome.fa \
  -I SRR1427279.dedup.bam \
  --known-sites gatk_resources/Homo_sapiens_assembly38.dbsnp138.vcf.gz \
  --known-sites gatk_resources/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz \
  --known-sites gatk_resources/1000G_phase1.snps.high_confidence.hg38.vcf.gz \
  -O SRR1427279.recal.table
```
###
```
gatk --java-options "-Xmx48g" ApplyBQSR \
  -R genome.fa \
  -I SRR1427279.dedup.bam \
  --bqsr-recal-file SRR1427279.recal.table \
  -O SRR1427279.bqsr.bam
```
###
```
gatk --java-options "-Xmx48g" HaplotypeCaller \
  -R genome.fa \
  -I SRR1427279.bqsr.bam \
  -O SRR1427279.g.vcf.gz \
  -ERC GVCF \
  --native-pair-hmm-threads 16
```
###
```
gatk --java-options "-Xmx48g" GenotypeGVCFs \
  -R genome.fa \
  -V SRR1427279.g.vcf.gz \
  -O SRR1427279.vcf.gz
```
# Rode o pipeline com mais samples e depois pode junta-los em um unico arquivo .g..vcf
###
```
gatk --java-options "-Xmx48g" CombineGVCFs \
  -R genome.fa \
  -V SRR1427279.g.vcf.gz \
  -V SRR1451498.g.vcf.gz \
  -V SRR1438802.g.vcf.gz \
  -O AD_WXS_YES_3amostras.g.vcf.gz
```
###
```
```
###
```
```
###
```
```



