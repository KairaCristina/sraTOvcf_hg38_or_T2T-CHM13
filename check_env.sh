#!/bin/bash
# check_env.sh -- record or check the tool versions and reference files used by sra2gvcf
#
# Run inside the activated conda environment:
#   bash check_env.sh --record      write versions.tsv and environment.yml from the active
#                                   environment (done once, in the validated reference env)
#   bash check_env.sh               compare the active environment with versions.tsv and
#                                   check the reference files chosen in sra2gvcf_config.sh
#   bash check_env.sh --tools-only  compare tool versions only (used by sra2gvcf_sample.sh)
#
# Versions are read from the conda package records ($CONDA_PREFIX/conda-meta), so they
# are the exact package versions installed, not the text printed by each tool.
# Exit status: 0 if everything matches, 1 otherwise.
set -euo pipefail

SCRIPT_DIR=$(dirname "$(readlink -f "$0")")
VERSIONS=${VERSIONS_FILE:-$SCRIPT_DIR/versions.tsv}
ENV_YML=$SCRIPT_DIR/environment.yml
ENV_NAME=sra2gvcf
MODE=${1:---check}

# conda package -> command that must come from the same environment
PACKAGES=(python openjdk sra-tools fastp fastqc multiqc bwa-mem2 samtools bcftools htslib gatk4 pigz)
declare -A CMD=(
    [python]=python3 [openjdk]=java [sra-tools]=fasterq-dump [fastp]=fastp
    [fastqc]=fastqc [multiqc]=multiqc [bwa-mem2]=bwa-mem2 [samtools]=samtools
    [bcftools]=bcftools [htslib]=tabix [gatk4]=gatk [pigz]=pigz
)

[ -n "${CONDA_PREFIX:-}" ] && [ -d "$CONDA_PREFIX/conda-meta" ] \
    || { echo "ERROR: no conda environment is active (conda activate $ENV_NAME)"; exit 1; }

# "name version" for every package installed in the active environment
installed=$(python3 - "$CONDA_PREFIX/conda-meta" <<'PY'
import glob, json, os, sys
for path in glob.glob(os.path.join(sys.argv[1], "*.json")):
    with open(path) as handle:
        meta = json.load(handle)
    print(meta.get("name", ""), meta.get("version", ""))
PY
)
version_of() { awk -v p="$1" '$1 == p {print $2; exit}' <<<"$installed"; }

# --- Record mode: write versions.tsv and environment.yml ---------------------
if [ "$MODE" = --record ]; then
    {
        printf 'package\tversion\n'
        for p in "${PACKAGES[@]}"; do
            v=$(version_of "$p")
            [ -n "$v" ] || { echo "ERROR: package $p is not installed in $CONDA_PREFIX" >&2; exit 1; }
            printf '%s\t%s\n' "$p" "$v"
        done
    } > "$VERSIONS.tmp"
    mv "$VERSIONS.tmp" "$VERSIONS"
    {
        echo "# Pinned environment for sra2gvcf, recorded from $(basename "$CONDA_PREFIX") on $(hostname) ($(date +%F))"
        echo "# Create with: conda env create -f environment.yml"
        echo "name: $ENV_NAME"
        echo "channels:"
        echo "  - conda-forge"
        echo "  - bioconda"
        echo "dependencies:"
        tail -n +2 "$VERSIONS" | while IFS=$'\t' read -r p v; do echo "  - $p=$v"; done
    } > "$ENV_YML"
    echo "written: $VERSIONS"
    echo "written: $ENV_YML"
    cat "$VERSIONS"
    exit 0
fi

case "$MODE" in --check|--tools-only) ;; *) echo "usage: $0 [--record|--check|--tools-only]"; exit 1;; esac

# --- Tool versions -------------------------------------------------------------
[ -s "$VERSIONS" ] || { echo "ERROR: $VERSIONS not found (run --record in the reference environment)"; exit 1; }
problems=0
echo "== tools (environment: $CONDA_PREFIX)"
printf '%-10s %-12s %-12s %-14s %s\n' package expected found command status
while IFS=$'\t' read -r p expected; do
    [ "$p" = package ] && continue
    found=$(version_of "$p"); found=${found:-missing}
    cmd=${CMD[$p]:-}
    path=$(command -v "$cmd" 2>/dev/null || true)
    status=OK
    if [ "$found" != "$expected" ]; then
        status="VERSION DIFFERS"
    elif [ -n "$cmd" ] && [ "${path%/*}" != "$CONDA_PREFIX/bin" ]; then
        status="COMMAND NOT FROM ENV (${path:-not found})"   # e.g. a module shadowing the env
    fi
    [ "$status" = OK ] || problems=$((problems + 1))
    printf '%-10s %-12s %-12s %-14s %s\n' "$p" "$expected" "$found" "$cmd" "$status"
done < "$VERSIONS"

# --- Reference files (same checks as sra2gvcf_sample.sh) ------------------------
if [ "$MODE" = --check ]; then
    # shellcheck source=sra2gvcf_config.sh
    source "${PIPELINE_CONFIG:-$SCRIPT_DIR/sra2gvcf_config.sh}"
    echo
    echo "== references (DATA_TYPE=$DATA_TYPE, GENOME=$GENOME)"
    check_file() {
        if [ -s "$1" ]; then printf '%-6s %s\n' OK "$1"
        else printf '%-6s %s\n' MISSING "$1"; problems=$((problems + 1)); fi
    }
    check_file "$REF"
    check_file "$REF.fai"
    check_file "${REF%.*}.dict"
    for ext in 0123 amb ann bwt.2bit.64 pac; do check_file "$REF.$ext"; done
    for vcf in "${KNOWN_SITES[@]}"; do check_file "$vcf"; check_file "$vcf.tbi"; done
    if [ "$DATA_TYPE" = WXS ]; then
        if [ -n "$INTERVALS_BED" ]; then check_file "$INTERVALS_BED"
        else echo "NOTE   WXS without an exome BED for $GENOME: calling will be genome-wide"; fi
    fi
    echo
    echo "== output folder: $OUT_ROOT"
fi

echo
if [ "$problems" -eq 0 ]; then
    echo "RESULT: OK, environment matches $(basename "$VERSIONS")"
else
    echo "RESULT: $problems problem(s) found"
    exit 1
fi
