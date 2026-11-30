#!/bin/bash
#SBATCH --job-name=sra2gvcf
#SBATCH --partition=par48-x
#SBATCH --cpus-per-task=16
#SBATCH --mem=54G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs/sra2gvcf_%A_%a.out
#SBATCH --error=logs/sra2gvcf_%A_%a.err
# Slurm job array (Coaraci): one task per manifest line (header excluded).
# Submit from the scripts folder, limiting how many samples run at once (%5):
#   mkdir -p logs
#   N=$(($(wc -l < manifest.tsv) - 1))
#   sbatch --array=1-${N}%5 sra2gvcf_submit_slurm.sh manifest.tsv
# Choose data type and genome in sra2gvcf_config.sh, or at submission:
#   DATA_TYPE=WXS GENOME=hg38 sbatch --array=1-${N}%5 sra2gvcf_submit_slurm.sh manifest.tsv
# Conda environment: CONDA_ENV (default sra2gvcf, created from environment.yml).
# A task that hits the time limit can be resubmitted (e.g. --array=7): it
# resumes from the last completed step.
# Manifest columns (tab-separated, with header): run  source_dir  sample
set -euo pipefail

MANIFEST=${1:?manifest required}
LINE=$(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR == n + 1' "$MANIFEST")
[ -n "$LINE" ] || { echo "no manifest line for task $SLURM_ARRAY_TASK_ID"; exit 1; }
read -r RUN SRC SM <<<"$LINE"

module load miniconda3/24.7.1-gcc-12.2.0-ejsbpa4
eval "$(conda shell.bash hook)"
set +u; conda activate "${CONDA_ENV:-sra2gvcf}"; set -u   # conda scripts may use unset variables

bash "$SLURM_SUBMIT_DIR/sra2gvcf_sample.sh" "$RUN" "$SRC" "${SM:-$RUN}"
