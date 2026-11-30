# shellcheck shell=bash
# sra2gvcf_config.sh -- settings for sra2gvcf_sample.sh and the submit scripts
# Edit the two main choices below; everything else follows from them.
# They can also be set when submitting, without editing this file, e.g.:
#   DATA_TYPE=WXS GENOME=hg38 sbatch --array=1-10%5 sra2gvcf_submit_slurm.sh manifest.tsv
BASE=${BASE:-$HOME}             # folder holding t2t/ and hg38/ (default: your home)

# === Main choices ==========================================================
DATA_TYPE=${DATA_TYPE:-WGS}     # WGS (whole genome) or WXS (whole exome)
GENOME=${GENOME:-hs1}           # hs1 (T2T-CHM13v2.0) or hg38 (GRCh38 no-alt analysis set)

# === Genome resources (FASTA needs .fai, .dict and bwa-mem2 index next to it) ===
# hs1 / T2T-CHM13v2.0 analysis set (chrY PARs masked, chrM = rCRS)
HS1_REF=$BASE/t2t/chm13v2.0_maskedY_rCRS.fa
HS1_KNOWN_SITES=(
    "$BASE/t2t/chm13v2.0_dbSNPv155.vcf.gz"
)
HS1_EXOME_BED=""                # no exome BED in T2T coordinates yet

# hg38 / GRCh38 no-alt analysis set (iGenomes UCSC hg38 genome.fa)
HG38_REF=$BASE/hg38/genome.fa
HG38_KNOWN_SITES=(
    "$BASE/hg38/gatk_resources/Homo_sapiens_assembly38.dbsnp138.vcf.gz"
    "$BASE/hg38/gatk_resources/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz"
    "$BASE/hg38/gatk_resources/1000G_phase1.snps.high_confidence.hg38.vcf.gz"
)
HG38_EXOME_BED=$BASE/hg38/exome_calling_regions.bed

# === Output ================================================================
# Results go to $OUT_BASE/<data type>_<genome>/<run>/ (e.g. wgs_hs1, wxs_hg38),
# so runs made with different settings never mix.
OUT_BASE=${OUT_BASE:-$BASE/sra2gvcf_out}

# === Other options ===========================================================
INTERVAL_PADDING=100            # WXS: bp added on each side of the exome targets
EXCLUDE_BED=""                  # optional regions to skip in HaplotypeCaller
DELETE_SOURCE=0                 # 1 = delete the .sra and raw FASTQ after trimming (keep 0 for pilots)
CHECK_VERSIONS=${CHECK_VERSIONS:-1}  # 1 = stop if tool versions differ from versions.tsv (check_env.sh)

# === Resources (16 CPUs / 54 GB Slurm job; PBS par16: 16 CPUs / 60 GB) ======
THREADS=${SLURM_CPUS_PER_TASK:-${NCPUS:-16}}
ALIGN_THREADS=${ALIGN_THREADS:-$THREADS}  # bwa-mem2 threads
ALIGN_BATCH=${ALIGN_BATCH:-10000000}      # bwa-mem2 -K (bp per batch): sets its memory; keep it fixed for all samples
SORT_THREADS=4
SORT_MEM=2G
JAVA_MEM=${JAVA_MEM:-32}        # GB for MarkDuplicates and BQSR
HC_JOBS=${HC_JOBS:-6}           # HaplotypeCaller shards running in parallel
HC_MEM=${HC_MEM:-6}             # GB per shard (6 x 6 = 36 GB)
HC_PAIRHMM=2                    # PairHMM threads per shard

# === Derived settings (do not edit below this line) ==========================
case "$GENOME" in
    hs1)  REF=$HS1_REF;  KNOWN_SITES=("${HS1_KNOWN_SITES[@]}");  EXOME_BED=$HS1_EXOME_BED ;;
    hg38) REF=$HG38_REF; KNOWN_SITES=("${HG38_KNOWN_SITES[@]}"); EXOME_BED=$HG38_EXOME_BED ;;
    *)    echo "ERROR: GENOME must be hs1 or hg38 (got '$GENOME')" >&2; exit 1 ;;
esac
case "$DATA_TYPE" in
    WGS) INTERVALS_BED="" ;;
    WXS) INTERVALS_BED=$EXOME_BED ;;   # empty = genome-wide calling (exome kit unknown)
    *)   echo "ERROR: DATA_TYPE must be WGS or WXS (got '$DATA_TYPE')" >&2; exit 1 ;;
esac
OUT_ROOT=$OUT_BASE/$(echo "$DATA_TYPE" | tr '[:upper:]' '[:lower:]')_$GENOME
