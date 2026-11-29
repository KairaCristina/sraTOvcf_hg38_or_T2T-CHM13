# sraTOvcf_hg38_or_T2T-CHM13

Pipeline that takes Illumina paired-end runs (WGS or WXS) from a local `.sra` file (or raw FASTQ) to a per-sample gVCF, aligned to **T2T-CHM13v2.0 (hs1)** or **GRCh38 (hg38)**:

`fasterq-dump` → `fastp` (trimming) → `bwa-mem2` + `samtools sort` → `MarkDuplicates` → `BaseRecalibrator` / `ApplyBQSR` (BQSR) → `HaplotypeCaller -ERC GVCF` (sharded per chromosome) → `MergeVcfs`

Every sample is processed with **the same tools, the same versions and the same parameters**: versions are pinned in `environment.yml`, recorded in `versions.tsv` and checked by `check_env.sh` before any sample is processed.

The scripts were written for the Unicamp HPC clusters **Coaraci** (Slurm) and **Cenapad/Lovelace** (PBS), but run on any Linux system with conda.

## Repository contents

| File | What it does |
|---|---|
| `environment.yml` | Conda environment `sra2gvcf` with every tool pinned to the validated version |
| `versions.tsv` | Expected version of each package (read by `check_env.sh`) |
| `check_env.sh` | Checks tool versions and reference files before running |
| `sra2gvcf_config.sh` | Settings: data type (WGS/WXS), genome (hs1/hg38), paths, resources |
| `sra2gvcf_sample.sh` | Processes one run from `.sra`/FASTQ to gVCF; resumes from the last completed step |
| `sra2gvcf_submit_slurm.sh` | Slurm job array (Coaraci): one task per manifest line |
| `sra2gvcf_submit_pbs.sh` | PBS job array (Cenapad/Lovelace): one task per manifest line |
| `make_manifest.py` | Builds the manifest (run, folder, sample) from a list of SRR accessions |

## Outputs

Results go to `$OUT_BASE/<data type>_<genome>/<run>/` (for example `sra2gvcf_out/wgs_hs1/SRR1578844/`), so runs with different settings never mix. Only these files are kept:

| File | Content |
|---|---|
| `<run>_trim_1.fastq.gz`, `<run>_trim_2.fastq.gz` | Trimmed reads (independent of the reference) |
| `<run>_<genome>.g.vcf.gz` (+ `.tbi`) | Per-sample gVCF; the name says the reference build, e.g. `SRR1578844_hs1.g.vcf.gz` or `SRR1578844_hg38.g.vcf.gz` |
| `logs/` | `pipeline.log` (steps, versions, read-count check), fastp report, duplicate metrics, flagstat, HaplotypeCaller logs |

Intermediate BAM files are deleted once the next step has finished. Joint genotyping of all samples is a separate step (see [Joint genotyping](#7-joint-genotyping)).

---

## 1. Get a compute node

Do not run the pipeline on the login node. Start a `tmux` session first, so the work survives a lost connection (`tmux attach -t jobs` to come back):
```
tmux new -s jobs
```
Coaraci (Slurm): interactive node with 16 CPUs and 64 GB.
```
srun -p par48-x -c 16 --mem=64G -t 24:00:00 --pty bash
```
Cenapad/Lovelace (PBS): interactive node in `par16` (16 CPUs, at most 60 GB).
```
qsub -I -q par16 -l select=1:ncpus=16:mem=60gb -l walltime=24:00:00
```

## 2. Create the pinned conda environment (once per cluster)

Load conda. Run this again in every new shell, `srun` session or job.
```
# Coaraci
module load miniconda3/24.7.1-gcc-12.2.0-ejsbpa4
eval "$(conda shell.bash hook)"
# Cenapad/Lovelace
source ~/.bashrc
```
Get the repository and create the environment from `environment.yml` (every package with a fixed version):
```
git clone https://github.com/KairaCristina/sraTOvcf_hg38_or_T2T-CHM13.git
cd sraTOvcf_hg38_or_T2T-CHM13
conda env create -f environment.yml
conda activate sra2gvcf
```

## 3. Check the environment, tools and versions

With the environment active, from the repository folder:
```
bash check_env.sh
```
It compares every package installed in the active environment with `versions.tsv`, checks that each command (`gatk`, `bwa-mem2`, `samtools`...) comes from this environment and not from a cluster module, and checks the reference files for the genome chosen in `sra2gvcf_config.sh`. To check another genome or data type without editing the config:
```
GENOME=hg38 DATA_TYPE=WXS bash check_env.sh
```
Expected output (abridged):
```
== tools (environment: /home/.../envs/sra2gvcf)
package    expected     found        command        status
fastp      1.4.0        1.4.0        fastp          OK
bwa-mem2   2.2.1        2.2.1        bwa-mem2       OK
samtools   1.25         1.25         samtools       OK
gatk4      4.6.2.0      4.6.2.0      gatk           OK
...
== references (DATA_TYPE=WGS, GENOME=hs1)
OK     /home/.../t2t/chm13v2.0_maskedY_rCRS.fa
...
RESULT: OK, environment matches versions.tsv
```
If a line says `VERSION DIFFERS`, install the expected version (`conda install -n sra2gvcf <package>=<version>`) or recreate the environment from `environment.yml`. If it says `COMMAND NOT FROM ENV`, a module or another installation comes first in `PATH`: `module purge`, then activate the environment again.

`sra2gvcf_sample.sh` runs the same tool check (`check_env.sh --tools-only`) before every sample and stops if a version differs. The table goes to the sample's `pipeline.log`, which keeps a record of the versions used. `CHECK_VERSIONS=0` skips the check (not recommended).

For maintainers only: `versions.tsv` and `environment.yml` were recorded with `bash check_env.sh --record` in the environment used for the validation run. Running it again overwrites both files with the active environment's versions.

## 4. Download and index the reference genomes (once per cluster)

The config expects the files in `$HOME/t2t` and `$HOME/hg38` (change `BASE` or the paths in `sra2gvcf_config.sh` otherwise).

### T2T-CHM13v2.0 (hs1)
Analysis set for short reads: chrY PARs hard-masked, chrM replaced by rCRS.
```
mkdir -p ~/t2t && cd ~/t2t
wget -c https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0_maskedY_rCRS.fa.gz
wget -c https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/README.txt
```
Verify the FASTA download against the md5 listed in the README:
```
expected=$(grep 'chm13v2.0_maskedY_rCRS.fa.gz' README.txt | grep -oE '[0-9a-f]{32}' | head -n 1)
observed=$(md5sum chm13v2.0_maskedY_rCRS.fa.gz | cut -d' ' -f1)
[ -n "$expected" ] && [ "$expected" = "$observed" ] && echo "md5 OK" || echo "md5 MISMATCH or not found in README"
```
Build the indexes (`bwa-mem2 index` needs ~100 GB RAM: run it on a compute node):
```
gunzip -k chm13v2.0_maskedY_rCRS.fa.gz
samtools faidx chm13v2.0_maskedY_rCRS.fa
gatk CreateSequenceDictionary -R chm13v2.0_maskedY_rCRS.fa -O chm13v2.0_maskedY_rCRS.dict
bwa-mem2 index chm13v2.0_maskedY_rCRS.fa
```
Known sites for BQSR: dbSNP 155 lifted over to T2T by the T2T consortium (SNPs and indels). The index is not provided with the download (~40 min on 1 CPU):
```
wget -c https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/annotation/liftover/chm13v2.0_dbSNPv155.vcf.gz
gatk IndexFeatureFile -I chm13v2.0_dbSNPv155.vcf.gz
```
Optional (not used by the pipeline): GRCh38 → T2T chain, to lift over hg38 files to T2T coordinates.
```
wget -c https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/chain/v1_nflo/grch38-chm13v2.chain
```
There is no exome target BED in T2T coordinates yet, so WXS on hs1 is called genome-wide.

### GRCh38 (hg38)
Illumina iGenomes UCSC hg38 (GRCh38 no-alt analysis set; contains `Sequence/WholeGenomeFasta/genome.fa`, `.fai` and `.dict`):
```
mkdir -p ~/hg38 && cd ~/hg38
wget -c http://igenomes.illumina.com.s3-website-us-east-1.amazonaws.com/Homo_sapiens/UCSC/hg38/Homo_sapiens_UCSC_hg38.tar.gz
tar -xzf Homo_sapiens_UCSC_hg38.tar.gz Homo_sapiens/UCSC/hg38/Sequence/WholeGenomeFasta
cp Homo_sapiens/UCSC/hg38/Sequence/WholeGenomeFasta/genome.* .
bwa-mem2 index genome.fa      # ~100 GB RAM: run it on a compute node
```
GATK known sites for BQSR (dbSNP, Mills indels, 1000G SNPs) with their indexes:
```
mkdir -p ~/hg38/gatk_resources && cd ~/hg38/gatk_resources
G=https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0
for f in Homo_sapiens_assembly38.dbsnp138.vcf.gz Mills_and_1000G_gold_standard.indels.hg38.vcf.gz 1000G_phase1.snps.high_confidence.hg38.vcf.gz; do
  wget -c "$G/$f" "$G/$f.tbi"
done
```
Exome target regions for WXS (Broad exome calling regions), converted from interval_list to BED:
```
cd ~/hg38
wget -c https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/exome_calling_regions.v1.1.interval_list
grep -v '^@' exome_calling_regions.v1.1.interval_list | awk 'BEGIN{OFS="\t"} {print $1, $2 - 1, $3}' > exome_calling_regions.bed
```
Run `bash check_env.sh` again (step 3) to confirm that every reference file is in place.

## 5. Configure

Edit `sra2gvcf_config.sh`. The two main choices:

| Variable | Values | Effect |
|---|---|---|
| `DATA_TYPE` | `WGS` or `WXS` | WXS with an exome BED: BQSR and HaplotypeCaller only look at the targets ± `INTERVAL_PADDING` (100 bp) |
| `GENOME` | `hs1` or `hg38` | Sets the reference FASTA, the known sites and the exome BED |

Both can also be given when running or submitting, without editing the file (`DATA_TYPE=WXS GENOME=hg38 ...`). Other options: `BASE` (default `$HOME`), `OUT_BASE`, `DELETE_SOURCE` (1 = delete the `.sra` and raw FASTQ after trimming, only if the read count matches the SRA), and the CPU/memory settings (`THREADS`, `JAVA_MEM`, `HC_JOBS`, `HC_MEM`). On PBS `par16` (60 GB), use `JAVA_MEM=24` and `HC_JOBS=4`.

Trimming parameters are fixed in `sra2gvcf_sample.sh`, so every sample gets the same trimming: `--detect_adapter_for_pe --cut_tail --cut_tail_window_size 4 --cut_tail_mean_quality 20 --length_required 36 -q 15 -u 40`.

## 6. Run

### Manifest
List the SRR accessions (one per line) in a text file and build the manifest from the folder that holds the `.sra` files (`<run>.sra` or `<run>/<run>.sra`):
```
python3 make_manifest.py runs.txt /path/to/sra_folder > manifest.tsv
```
The manifest is tab-separated with a header: `run  source_dir  sample`. `sample` becomes the read-group `SM` tag; replace it with the subject ID when several runs belong to the same person.

### Test one sample first
On a compute node (step 1), with the environment active:
```
cd ~/sraTOvcf_hg38_or_T2T-CHM13
bash check_env.sh
DATA_TYPE=WXS GENOME=hs1 bash sra2gvcf_sample.sh SRR1578844 ~/wxs_from_sra/SRR1578844
```
Follow the progress in `$OUT_BASE/<data type>_<genome>/<run>/logs/pipeline.log`.

### All samples: Slurm (Coaraci)
From the repository folder:
```
mkdir -p logs
N=$(($(wc -l < manifest.tsv) - 1))
DATA_TYPE=WGS GENOME=hs1 sbatch --array=1-${N}%5 sra2gvcf_submit_slurm.sh manifest.tsv
```
`%5` limits how many samples run at once. Monitor with `squeue -u $USER` and `sacct -j <jobid> --format=JobID,State,Elapsed,MaxRSS`.

### All samples: PBS (Cenapad/Lovelace)
```
N=$(($(wc -l < manifest.tsv) - 1))
qsub -J 1-$N -v MANIFEST=$PWD/manifest.tsv,DATA_TYPE=WGS,GENOME=hs1 sra2gvcf_submit_pbs.sh
```
Monitor with `qstat -u $USER`. For a single sample, use `-v TASK=1,...` without `-J`.

Both submit scripts activate the `sra2gvcf` environment (another name: `CONDA_ENV=<name>`).

### Resuming
A task that fails or reaches the time limit can be resubmitted (e.g. `--array=7`): the script checks the files from the last step backwards and continues from the last completed step. Each step writes to a temporary name and renames it only after success, so an existing final file is always complete. A gVCF made with another reference makes the script stop instead of overwriting it.

## 7. Joint genotyping

All gVCFs must come from the same reference and the same environment. Combine them and genotype jointly:
```
GENOME=hs1
REF=$HOME/t2t/chm13v2.0_maskedY_rCRS.fa
gatk --java-options "-Xmx48g" CombineGVCFs -R "$REF" \
  -V SRR999581_${GENOME}.g.vcf.gz \
  -V SRR999555_${GENOME}.g.vcf.gz \
  -V SRR999568_${GENOME}.g.vcf.gz \
  -O cohort_${GENOME}.g.vcf.gz
gatk --java-options "-Xmx48g" GenotypeGVCFs -R "$REF" \
  -V cohort_${GENOME}.g.vcf.gz \
  -O cohort_${GENOME}.vcf.gz
```
For hundreds of samples, use `GenomicsDBImport` instead of `CombineGVCFs`. `-D <dbSNP VCF>` in GenotypeGVCFs fills the ID column with rsIDs (`chm13v2.0_dbSNPv155.vcf.gz` for hs1, `Homo_sapiens_assembly38.dbsnp138.vcf.gz` for hg38).

---

## Appendix: manual step-by-step

The same steps and parameters as `sra2gvcf_sample.sh`, run by hand for one sample (useful to understand or debug the pipeline). Use the same `sra2gvcf` environment and run `bash check_env.sh` first. The only difference from the script is HaplotypeCaller, which here runs on the whole genome at once instead of per chromosome; variant sites are the same, but a few reference-confidence blocks at the shard boundaries may differ.

Define the sample, threads and genome. Run this block again in every new shell:
```
S=SRR999581
THREADS="${SLURM_CPUS_PER_TASK:-16}"
GENOME=hs1                                            # hs1 or hg38
if [ "$GENOME" = hs1 ]; then
  REF=$HOME/t2t/chm13v2.0_maskedY_rCRS.fa
  KNOWN_SITES=(--known-sites "$HOME/t2t/chm13v2.0_dbSNPv155.vcf.gz")
else
  REF=$HOME/hg38/genome.fa
  KNOWN_SITES=(--known-sites "$HOME/hg38/gatk_resources/Homo_sapiens_assembly38.dbsnp138.vcf.gz"
               --known-sites "$HOME/hg38/gatk_resources/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz"
               --known-sites "$HOME/hg38/gatk_resources/1000G_phase1.snps.high_confidence.hg38.vcf.gz")
fi
INTERVALS=()                                          # WGS: whole genome
# INTERVALS=(-L "$HOME/hg38/exome_calling_regions.bed" -ip 100)   # WXS on hg38: exome targets +/- 100 bp
echo "S=$S | THREADS=$THREADS | GENOME=$GENOME | REF=$REF"
echo "${KNOWN_SITES[@]}" "${INTERVALS[@]}"
```
Convert the SRA file into paired FASTQ files (unpaired reads go to a separate file, not used):
```
fasterq-dump ./${S}/${S}.sra --split-3 --skip-technical --threads "$THREADS" --temp . --progress
```
Check that the FASTQ files are complete: the number of reads in each file must equal the number of spots in the SRA file.
```
sra-stat --quick --xml ./${S}/${S}.sra | grep -oP 'spot_count="\K[0-9]+' | head -n 1
echo $(( $(wc -l < ${S}_1.fastq) / 4 ))
echo $(( $(wc -l < ${S}_2.fastq) / 4 ))
```
Compress the FASTQ files and check their quality:
```
pigz -p "$THREADS" ${S}_1.fastq ${S}_2.fastq
fastqc -t 2 ${S}_1.fastq.gz ${S}_2.fastq.gz
```
Trim adapters, the low-quality 3' tail (Q20) and very short reads, then check the quality again:
```
fastp -i ${S}_1.fastq.gz -I ${S}_2.fastq.gz \
  -o ${S}_trim_1.fastq.gz -O ${S}_trim_2.fastq.gz \
  --detect_adapter_for_pe \
  --cut_tail --cut_tail_window_size 4 --cut_tail_mean_quality 20 \
  --length_required 36 -q 15 -u 40 \
  -j ${S}.fastp.json -h ${S}.fastp.html --thread "$THREADS"
fastqc -t 2 ${S}_trim_1.fastq.gz ${S}_trim_2.fastq.gz
```
Align with bwa-mem2 (with a read group) and sort by coordinate. `-K 100000000` processes the reads in batches of a fixed size, so the alignment is identical whatever the number of threads:
```
bwa-mem2 mem -t "$THREADS" -K 100000000 \
  -R "@RG\tID:${S}\tSM:${S}\tPL:ILLUMINA\tLB:${S}\tPU:${S}" \
  "$REF" ${S}_trim_1.fastq.gz ${S}_trim_2.fastq.gz \
  | samtools sort -@ 4 -m 2G -T ${S}.sorttmp -o ${S}.sorted.bam -
samtools index ${S}.sorted.bam
```
Mark PCR and optical duplicates, so they are not counted as independent evidence, then index and summarise:
```
gatk --java-options "-Xmx32g" MarkDuplicates \
  -I ${S}.sorted.bam -O ${S}.dedup.bam -M ${S}.dedup.metrics.txt
samtools index ${S}.dedup.bam
samtools flagstat ${S}.dedup.bam > ${S}.flagstat.txt
rm ${S}.sorted.bam ${S}.sorted.bam.bai        # optional: no longer needed
```
Base quality score recalibration: build the model outside the known variant sites, then apply it:
```
gatk --java-options "-Xmx32g" BaseRecalibrator \
  -R "$REF" -I ${S}.dedup.bam "${KNOWN_SITES[@]}" "${INTERVALS[@]}" \
  -O ${S}.recal.table
gatk --java-options "-Xmx32g" ApplyBQSR \
  -R "$REF" -I ${S}.dedup.bam --bqsr-recal-file ${S}.recal.table \
  -O ${S}.bqsr.bam
```
Call variants in GVCF mode (variant sites plus reference-confidence blocks, for joint genotyping later). The output name carries the reference build:
```
gatk --java-options "-Xmx32g" HaplotypeCaller \
  -R "$REF" -I ${S}.bqsr.bam "${INTERVALS[@]}" \
  -O ${S}_${GENOME}.g.vcf.gz -ERC GVCF \
  --native-pair-hmm-threads "$THREADS"
```
Optional: genotype the single-sample gVCF into a regular VCF (variant sites only):
```
gatk --java-options "-Xmx32g" GenotypeGVCFs \
  -R "$REF" -V ${S}_${GENOME}.g.vcf.gz -O ${S}_${GENOME}.vcf.gz
```
