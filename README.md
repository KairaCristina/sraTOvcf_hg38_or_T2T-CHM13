# sraTOvcf_hg38
Step-by-step code for converting SRA files to FASTQ format, followed by trimming, alignment, and variant calling—including quality checks, sorting, and GATK-based processing. This workflow utilizes the best tools available for human genome alignment and variant calling.

This pipeline utilizes certain scripts to operate on the HPC system at coaraci.ifi.unicamp—such as those for using `tmux` and allocating compute resources—but the remainder of the pipeline can be run on any Linux terminal, provided that Miniconda and the necessary tools are installed.

### This command creates and starts a new tmux terminal manager session named jobs.
```
tmux new -s jobs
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
### download the human genome you will use; for hg38, download:
```
```


