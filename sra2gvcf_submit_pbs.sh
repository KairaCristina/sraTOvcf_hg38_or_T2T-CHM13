#!/bin/bash
#PBS -N sra2gvcf
#PBS -q par16
#PBS -l select=1:ncpus=16:mem=60gb
#PBS -l walltime=240:00:00
#PBS -j oe
# PBS job array (Cenapad/Lovelace): one task per manifest line (header excluded).
# par16 allows at most 60 GB: set JAVA_MEM=24 and HC_JOBS=4 in the config.
# Submit from the scripts folder:
#   N=$(($(wc -l < manifest.tsv) - 1))
#   qsub -J 1-$N -v MANIFEST=$PWD/manifest.tsv,DATA_TYPE=WGS,GENOME=hs1 sra2gvcf_submit_pbs.sh
# Single sample (no array): add TASK=1 to -v and leave out -J.
# Conda environment: CONDA_ENV in -v (default sra2gvcf, created from environment.yml).
# Manifest columns (tab-separated, with header): run  source_dir  sample
set -euo pipefail
cd "$PBS_O_WORKDIR"

TASK=${PBS_ARRAY_INDEX:-${TASK:-1}}
LINE=$(awk -v n="$TASK" 'NR == n + 1' "$MANIFEST")
[ -n "$LINE" ] || { echo "no manifest line for task $TASK"; exit 1; }
read -r RUN SRC SM <<<"$LINE"

eval "$(conda shell.bash hook)"
set +u; conda activate "${CONDA_ENV:-sra2gvcf}"; set -u   # conda scripts may use unset variables

export DATA_TYPE GENOME PIPELINE_CONFIG
bash "$PBS_O_WORKDIR/sra2gvcf_sample.sh" "$RUN" "$SRC" "${SM:-$RUN}"
