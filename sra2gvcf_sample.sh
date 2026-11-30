#!/bin/bash
# Process one Illumina paired-end run (WGS or WXS) from a local .sra or FASTQ
# files to a per-sample gVCF, resuming from the latest valid file.
# Usage: sra2gvcf_sample.sh <run> <source_dir> [sample_name]
#   run          SRR accession
#   source_dir   folder holding the .sra (or FASTQ) files of this run
#   sample_name  SM tag in the read group (default: run). Use the subject ID.
#
# Settings come from sra2gvcf_config.sh (or the file in $PIPELINE_CONFIG):
#   DATA_TYPE  WGS or WXS. For WXS with an exome BED, BaseRecalibrator and
#              HaplotypeCaller only look at the targets (+/- INTERVAL_PADDING bp).
#   GENOME     hs1 (T2T-CHM13v2.0) or hg38; sets REF and KNOWN_SITES.
#
# No download step: the .sra (as <run>.sra or <run>/<run>.sra) or the raw FASTQ
# pair (<run>_1/_2.fastq[.gz], in source_dir or its parent) must already exist.
#
# Before the .sra and raw FASTQ are deleted (DELETE_SOURCE=1), the read count
# seen by fastp is compared with the spot count of the .sra (when available);
# on a mismatch nothing is deleted and the run stops.
#
# Each step writes to a temporary name and renames it only after success, so an
# existing final file is always complete. Kept at the end in $OUT_ROOT/<run>/:
#   <run>_trim_1.fastq.gz, <run>_trim_2.fastq.gz   trimmed reads
#   <run>_<genome>.g.vcf.gz (+ .tbi)                per-sample gVCF, e.g. SRR1578844_hs1.g.vcf.gz
# Logs and small QC reports (fastp, duplicate metrics, flagstat) go to logs/.
# Joint genotyping of all samples is done afterwards, in a separate step.
set -euo pipefail

RUN=${1:?run accession required}
SRC=$(readlink -f "${2:?source folder required}")
SM=${3:-$RUN}
SCRIPT_DIR=$(dirname "$(readlink -f "$0")")
# shellcheck source=sra2gvcf_config.sh
source "${PIPELINE_CONFIG:-${WGS_CONFIG:-$SCRIPT_DIR/sra2gvcf_config.sh}}"

# Generalizable minimal trimming for ~5000 public samples: adapters, low-quality
# 3' tail (Q20) and very short reads. Fixed here so every sample gets the same
# trimming, whatever the config says.
FASTP_PARAMS=(--detect_adapter_for_pe
              --cut_tail --cut_tail_window_size 4 --cut_tail_mean_quality 20
              --length_required 36 -q 15 -u 40)

OUT="$OUT_ROOT/$RUN"
TMP="$OUT/tmp"
LOGS="$OUT/logs"
mkdir -p "$LOGS" "$TMP"
LOG="$LOGS/pipeline.log"
exec > >(tee -a "$LOG") 2>&1

log() { echo "[$(date '+%F %T')] $RUN: $*"; }
die() { log "ERROR: $*"; exit 1; }

# Prevent two jobs from processing the same run at the same time
exec 9>"$OUT/.lock"
flock -n 9 || die "another job is already processing this run"

# --- Pre-flight checks -----------------------------------------------------
for tool in fasterq-dump fastp bwa-mem2 samtools gatk bcftools python3; do
    command -v "$tool" >/dev/null || die "$tool not found in PATH"
done
# Same tools and versions for every sample: compare with versions.tsv
if [ "${CHECK_VERSIONS:-1}" = 1 ]; then
    [ -s "$SCRIPT_DIR/versions.tsv" ] || die "versions.tsv not found in $SCRIPT_DIR (CHECK_VERSIONS=0 skips this check)"
    bash "$SCRIPT_DIR/check_env.sh" --tools-only || die "tool versions differ from versions.tsv (see table above)"
fi
[ -s "$REF" ] || die "reference not found: $REF"
[ -s "$REF.fai" ] || die "missing $REF.fai (samtools faidx)"
[ -s "${REF%.*}.dict" ] || die "missing ${REF%.*}.dict (gatk CreateSequenceDictionary)"
for ext in 0123 amb ann bwt.2bit.64 pac; do
    [ -s "$REF.$ext" ] || die "missing bwa-mem2 index $REF.$ext"
done
for vcf in "${KNOWN_SITES[@]}"; do
    [ -s "$vcf" ] || die "known sites not found: $vcf"
    [ -s "$vcf.tbi" ] || die "missing index $vcf.tbi"
done
[ -z "$EXCLUDE_BED" ] || [ -s "$EXCLUDE_BED" ] || die "exclude BED not found: $EXCLUDE_BED"
INTERVALS_BED=${INTERVALS_BED:-}
INTERVAL_PADDING=${INTERVAL_PADDING:-100}
INTERVALS=()                     # extra GATK arguments; empty for WGS
if [ -n "$INTERVALS_BED" ]; then
    [ -s "$INTERVALS_BED" ] || die "intervals BED not found: $INTERVALS_BED"
    case "$INTERVALS_BED" in *.gz) die "INTERVALS_BED must be plain text: $INTERVALS_BED";; esac
    # Every contig in the BED must exist in the reference (same genome build)
    bad=$(cut -f1 "$INTERVALS_BED" | grep -v -e '^#' -e '^track' -e '^browser' | sort -u \
          | grep -vxFf <(cut -f1 "$REF.fai") | head -n 5 | tr '\n' ' ' || true)
    [ -z "$bad" ] || die "INTERVALS_BED contigs not in the reference (wrong build?): $bad"
    INTERVALS=(-L "$INTERVALS_BED" -ip "$INTERVAL_PADDING")
fi

# --- File names ------------------------------------------------------------
TRIM1="$OUT/${RUN}_trim_1.fastq.gz"
TRIM2="$OUT/${RUN}_trim_2.fastq.gz"
SORTED="$OUT/$RUN.sorted.bam"
DEDUP="$OUT/$RUN.dedup.bam"
RECAL="$OUT/$RUN.recal.table"
BQSR="$OUT/$RUN.bqsr.bam"
GVCF="$OUT/${RUN}_${GENOME}.g.vcf.gz"    # reference build in the name (hs1 or hg38)

# --- Helpers -----------------------------------------------------------------
# First existing, non-empty file among the candidate paths
first_file() { for f in "$@"; do [ -s "$f" ] && { echo "$f"; return 0; }; done; return 1; }

# BAM is complete and was aligned to the current REF
bam_ok() {
    [ -s "$1" ] && [ -s "$1.bai" ] && samtools quickcheck "$1" || return 1
    local bam_sq ref_sq
    bam_sq=$(samtools view -H "$1" | awk -F'\t' '$1=="@SQ"{n++; if(n==1)print $2,$3} END{print n}' | tr '\n' ' ')
    ref_sq=$(awk -F'\t' 'NR==1{print "SN:"$1,"LN:"$2} END{print NR}' "$REF.fai" | tr '\n' ' ')
    [ "$bam_sq" = "$ref_sq" ]
}

vcf_ok() { [ -s "$1" ] && [ -s "$1.tbi" ]; }

# gVCF is complete and its header matches the current REF (first contig and length)
gvcf_ok() {
    vcf_ok "$1" || return 1
    local contig length
    read -r contig length < <(cut -f1,2 "$REF.fai" | head -n 1)
    bcftools view -h "$1" | grep -qF "##contig=<ID=$contig,length=$length" \
        || die "$1 was made with another reference; use a different OUT_BASE or remove it"
}

# Trimmed pair exists in <dir> and the fastp report (first existing of the
# candidate paths) shows the current trimming parameters
trim_ok() {
    local dir=$1 json; shift
    [ -s "$dir/${RUN}_trim_1.fastq.gz" ] && [ -s "$dir/${RUN}_trim_2.fastq.gz" ] || return 1
    json=$(first_file "$@") || return 1
    python3 - "$json" "${FASTP_PARAMS[@]}" <<'PY'
import json, shlex, sys
command = " ".join(shlex.split(json.load(open(sys.argv[1])).get("command", "")))
sys.exit(0 if " ".join(sys.argv[2:]) in command else 1)
PY
}
trim_ok_out() { trim_ok "$OUT" "$LOGS/$RUN.fastp.json" "$OUT/$RUN.fastp.json"; }
trim_ok_src() { trim_ok "$SRC" "$SRC/$RUN.fastp.json"; }

raw_pair() {
    local r1 r2
    r1=$(first_file "$OUT/${RUN}_1.fastq" "$SRC/${RUN}_1.fastq" "$SRC/${RUN}_1.fastq.gz" \
        "$(dirname "$SRC")/${RUN}_1.fastq.gz" "$(dirname "$SRC")/${RUN}_1.fastq") || return 1
    r2=$(first_file "${r1/_1.fastq/_2.fastq}") || return 1
    echo "$r1 $r2"
}

sra_file() { first_file "$SRC/$RUN.sra" "$SRC/$RUN/$RUN.sra"; }

# fastp must have seen every read of the .sra: reads before filtering = 2 x spots
reads_match_sra() {
    local sra spots reads
    sra=$(sra_file) || { log "no .sra to compare read counts with"; return 0; }
    command -v sra-stat >/dev/null || { log "sra-stat not found, read count not checked"; return 0; }
    spots=$(sra-stat --quick --xml "$sra" | grep -oP 'spot_count="\K[0-9]+' | head -n 1)
    reads=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["summary"]["before_filtering"]["total_reads"])' "$LOGS/$RUN.fastp.json")
    log "read check | SRA spots $spots | fastp reads $reads (expected $((2 * spots)))"
    [ -n "$spots" ] && [ "$reads" -eq $((2 * spots)) ]
}

# Delete the .sra and raw FASTQ of this run (only if DELETE_SOURCE=1)
remove_sources() {
    [ "$DELETE_SOURCE" = 1 ] || return 0
    reads_match_sra || die "fastp read count differs from the SRA spot count; sources kept"
    local f
    for f in "$OUT/${RUN}_1.fastq" "$OUT/${RUN}_2.fastq" \
             "$SRC/${RUN}_1.fastq" "$SRC/${RUN}_2.fastq" "$SRC/${RUN}_1.fastq.gz" "$SRC/${RUN}_2.fastq.gz" \
             "$(dirname "$SRC")/${RUN}_1.fastq.gz" "$(dirname "$SRC")/${RUN}_2.fastq.gz" \
             "$SRC/$RUN.sra" "$SRC/$RUN.sra.vdbcache" "$SRC/$RUN/$RUN.sra" "$SRC/$RUN/$RUN.sra.vdbcache"; do
        [ -e "$f" ] && { rm -f "$f"; log "deleted $f"; }
    done
    rmdir "$SRC/$RUN" 2>/dev/null || true
    rm -rf "${SRC:?}"/fasterq.tmp.*
}

# Leave only the trimmed FASTQ and the gVCF in OUT; QC reports go to logs/
final_cleanup() {
    local f
    # QC files written by the previous version of this script
    for f in "$OUT/$RUN.fastp.json" "$OUT/$RUN.fastp.html" \
             "$OUT/$RUN.dedup.metrics.txt" "$OUT/$RUN.flagstat.txt"; do
        [ -e "$f" ] && mv "$f" "$LOGS/"
    done
    for f in "$RECAL" "$SORTED" "$SORTED.bai" "$DEDUP" "$DEDUP.bai" "$BQSR" "$BQSR.bai" \
             "$OUT/${RUN}_1.fastq" "$OUT/${RUN}_2.fastq"; do
        [ -e "$f" ] && { rm -f "$f"; log "deleted $f"; }
    done
    rm -rf "$TMP"
}

# --- Steps -------------------------------------------------------------------
step_fasterq() {
    local sra
    sra=$(sra_file) || die "SRA file not found in $SRC"
    log "fasterq-dump from $sra"
    rm -rf "$TMP/fq" && mkdir -p "$TMP/fq"
    # Run next to the .sra so local reference sequences (NC_*, GL*) are found
    (cd "$(dirname "$sra")" && fasterq-dump "$sra" --split-3 --skip-technical \
        --threads "$THREADS" --temp "$TMP" -O "$TMP/fq")
    [ -s "$TMP/fq/${RUN}_1.fastq" ] && [ -s "$TMP/fq/${RUN}_2.fastq" ] || die "fasterq-dump gave no read pairs"
    rm -f "$TMP/fq/$RUN.fastq"          # unpaired reads are not used
    mv "$TMP/fq/${RUN}_1.fastq" "$TMP/fq/${RUN}_2.fastq" "$OUT/"
}

step_fastp() {
    local pair r1 r2
    pair=$(raw_pair) || die "raw FASTQ pair not found"
    read -r r1 r2 <<<"$pair"
    log "fastp on $r1 $r2"
    fastp -i "$r1" -I "$r2" \
        -o "$OUT/${RUN}_trim_1.tmp.fastq.gz" -O "$OUT/${RUN}_trim_2.tmp.fastq.gz" \
        "${FASTP_PARAMS[@]}" \
        -j "$LOGS/$RUN.fastp.tmp.json" -h "$LOGS/$RUN.fastp.tmp.html" --thread "$THREADS"
    mv "$LOGS/$RUN.fastp.tmp.json" "$LOGS/$RUN.fastp.json"
    mv "$LOGS/$RUN.fastp.tmp.html" "$LOGS/$RUN.fastp.html"
    mv "$OUT/${RUN}_trim_1.tmp.fastq.gz" "$TRIM1"
    mv "$OUT/${RUN}_trim_2.tmp.fastq.gz" "$TRIM2"
    reads_match_sra || log "WARNING: fastp read count differs from the SRA spot count (check the raw FASTQ)"
    remove_sources
}

step_align() {
    local dir t1 t2
    # Prefer trimmed files in OUT; accept older ones in SRC only if made with the same parameters
    if trim_ok_out; then dir=$OUT
    elif trim_ok_src; then dir=$SRC
    else die "no trimmed FASTQ made with the current parameters"
    fi
    t1="$dir/${RUN}_trim_1.fastq.gz"; t2="$dir/${RUN}_trim_2.fastq.gz"
    rm -f "$TMP/sort.$RUN".*          # leftovers of an interrupted sort
    local at=${ALIGN_THREADS:-$THREADS}
    log "bwa-mem2 ($at threads, -K ${ALIGN_BATCH:-10000000}) + samtools sort on $t1"
    bwa-mem2 mem -t "$at" -K "${ALIGN_BATCH:-10000000}" \
        -R "@RG\tID:$RUN\tSM:$SM\tPL:ILLUMINA\tLB:$RUN\tPU:$RUN" \
        "$REF" "$t1" "$t2" \
        | samtools sort -@ "$SORT_THREADS" -m "$SORT_MEM" -T "$TMP/sort.$RUN" -o "$OUT/$RUN.sorted.tmp.bam" -
    samtools index -@ "$SORT_THREADS" "$OUT/$RUN.sorted.tmp.bam"
    mv "$OUT/$RUN.sorted.tmp.bam.bai" "$SORTED.bai"
    mv "$OUT/$RUN.sorted.tmp.bam" "$SORTED"
}

step_markdup() {
    log "MarkDuplicates"
    gatk --java-options "-Xmx${JAVA_MEM}g" MarkDuplicates \
        -I "$SORTED" -O "$OUT/$RUN.dedup.tmp.bam" \
        -M "$LOGS/$RUN.dedup.metrics.txt" --TMP_DIR "$TMP"
    samtools index -@ "$SORT_THREADS" "$OUT/$RUN.dedup.tmp.bam"
    samtools flagstat -@ "$SORT_THREADS" "$OUT/$RUN.dedup.tmp.bam" > "$LOGS/$RUN.flagstat.txt"
    mv "$OUT/$RUN.dedup.tmp.bam.bai" "$DEDUP.bai"
    mv "$OUT/$RUN.dedup.tmp.bam" "$DEDUP"
    rm -f "$SORTED" "$SORTED.bai"
}

step_baserecal() {
    local args=()
    for vcf in "${KNOWN_SITES[@]}"; do args+=(--known-sites "$vcf"); done
    log "BaseRecalibrator"
    gatk --java-options "-Xmx${JAVA_MEM}g" BaseRecalibrator \
        -R "$REF" -I "$DEDUP" "${args[@]}" "${INTERVALS[@]}" -O "$RECAL.tmp" --tmp-dir "$TMP"
    mv "$RECAL.tmp" "$RECAL"
}

step_applybqsr() {
    log "ApplyBQSR"
    gatk --java-options "-Xmx${JAVA_MEM}g" ApplyBQSR \
        -R "$REF" -I "$DEDUP" --bqsr-recal-file "$RECAL" \
        -O "$OUT/$RUN.bqsr.tmp.bam" --create-output-bam-index false --tmp-dir "$TMP"
    samtools index -@ "$SORT_THREADS" "$OUT/$RUN.bqsr.tmp.bam"
    mv "$OUT/$RUN.bqsr.tmp.bam.bai" "$BQSR.bai"
    mv "$OUT/$RUN.bqsr.tmp.bam" "$BQSR"
    rm -f "$DEDUP" "$DEDUP.bai"
}

step_haplotypecaller() {
    local shards="$TMP/hc" exclude=() list name merge=() pids=() pid
    [ -n "$EXCLUDE_BED" ] && exclude=(-XL "$EXCLUDE_BED")
    mkdir -p "$shards"
    # One shard per main chromosome; all remaining contigs go to one extra shard.
    # Shards are listed longest first so the slowest ones start early.
    # With INTERVALS_BED (WXS), only contigs that have targets get a shard
    python3 - "$REF.fai" "$shards" "$INTERVALS_BED" <<'PY'
import re, sys
fai, out, bed = sys.argv[1], sys.argv[2], sys.argv[3]
main = re.compile(r"^(chr)?([0-9]+|X|Y|M|MT)$")
contigs = [line.split("\t")[:2] for line in open(fai)]
if bed:
    targeted = {l.split("\t")[0] for l in open(bed) if l.strip() and not l.startswith(("#", "track", "browser"))}
    contigs = [c for c in contigs if c[0] in targeted]
others = [name for name, _ in contigs if not main.match(name)]
shards = [(name, int(length), [name]) for name, length in contigs if main.match(name)]
if others:
    shards.append(("others", sum(int(l) for n, l in contigs if n in others), others))
with open(f"{out}/order.txt", "w") as order:
    for i, (name, _, _) in enumerate(shards):
        order.write(f"{i:03d}_{name}\n")
with open(f"{out}/launch.txt", "w") as launch:
    for i, (name, _, members) in sorted(enumerate(shards), key=lambda s: -s[1][1]):
        with open(f"{out}/{i:03d}_{name}.list", "w") as handle:
            handle.write("\n".join(members) + "\n")
        launch.write(f"{i:03d}_{name}\n")
PY
    log "HaplotypeCaller in $(wc -l < "$shards/order.txt") shards, $HC_JOBS at a time"
    while read -r name; do
        list="$shards/$name.list"
        [ -e "$shards/$name.done" ] && continue          # shard finished in an earlier run
        (
            gatk --java-options "-Xmx${HC_MEM}g -XX:ParallelGCThreads=1" HaplotypeCaller \
                -R "$REF" -I "$BQSR" -L "$list" "${INTERVALS[@]}" "${exclude[@]}" \
                --interval-set-rule INTERSECTION \
                -O "$shards/$name.g.vcf.gz" -ERC GVCF \
                --native-pair-hmm-threads "$HC_PAIRHMM" --tmp-dir "$TMP" \
                > "$LOGS/hc_$name.log" 2>&1 && touch "$shards/$name.done"
        ) &
        pids+=($!)
        # Plain "wait" would also wait for the log tee, so poll the running shards
        while [ "$(jobs -rp | wc -l)" -ge "$HC_JOBS" ]; do sleep 20; done
    done < "$shards/launch.txt"
    for pid in "${pids[@]}"; do wait "$pid" || true; done
    while read -r name; do
        [ -e "$shards/$name.done" ] || die "HaplotypeCaller shard $name failed (see logs/hc_$name.log)"
        merge+=(-I "$shards/$name.g.vcf.gz")
    done < "$shards/order.txt"
    log "MergeVcfs (shards -> per-sample gVCF)"
    gatk MergeVcfs "${merge[@]}" -O "$OUT/$RUN.tmp.g.vcf.gz"
    gzip -t "$OUT/$RUN.tmp.g.vcf.gz"
    mv "$OUT/$RUN.tmp.g.vcf.gz.tbi" "$GVCF.tbi"
    mv "$OUT/$RUN.tmp.g.vcf.gz" "$GVCF"
    rm -rf "$shards"
    rm -f "$BQSR" "$BQSR.bai"
}

# --- Find the starting step, checking from the last file backwards ----------
STEPS=(fasterq fastp align markdup baserecal applybqsr haplotypecaller)
# gVCF made by an earlier version of this script (no genome in the name): rename it
OLD_GVCF="$OUT/$RUN.g.vcf.gz"
if [ ! -e "$GVCF" ] && gvcf_ok "$OLD_GVCF"; then
    mv "$OLD_GVCF.tbi" "$GVCF.tbi"
    mv "$OLD_GVCF" "$GVCF"
    log "renamed $(basename "$OLD_GVCF") to $(basename "$GVCF")"
fi
if gvcf_ok "$GVCF"; then
    log "gVCF already complete, only cleaning up"
    final_cleanup
    exit 0
elif bam_ok "$BQSR";                     then START=haplotypecaller
elif bam_ok "$DEDUP" && [ -s "$RECAL" ]; then START=applybqsr
elif bam_ok "$DEDUP";                    then START=baserecal
elif bam_ok "$SORTED";                   then START=markdup
elif trim_ok_out || trim_ok_src;         then START=align
elif raw_pair >/dev/null;                then START=fastp
elif sra_file >/dev/null;                then START=fasterq
else die "no .sra or FASTQ for $RUN found in $SRC"
fi

[ "${DATA_TYPE:-}" = WXS ] && [ -z "$INTERVALS_BED" ] && log "note: WXS without an exome BED, calling genome-wide"
targets="genome-wide"
[ -n "$INTERVALS_BED" ] && targets="$(basename "$INTERVALS_BED") +/-${INTERVAL_PADDING}bp"
log "start | ${DATA_TYPE:-?} | genome ${GENOME:-?} ($(basename "$REF")) | targets $targets | sample $SM | step $START | source $SRC | host $(hostname)"
log "versions | $(gatk --version 2>/dev/null | grep -m1 -oE 'v[0-9.]+') | bwa-mem2 $(bwa-mem2 version 2>/dev/null | tail -n 1) | $(samtools --version | head -n 1) | $(fastp --version 2>&1 | head -n 1)"

run=0
for step in "${STEPS[@]}"; do
    [ "$step" = "$START" ] && run=1
    [ "$run" = 1 ] || continue
    "step_$step"
    log "finished $step"
done

final_cleanup
log "complete | kept: $(find "$OUT" -maxdepth 1 -type f ! -name .lock -printf '%f ')"
