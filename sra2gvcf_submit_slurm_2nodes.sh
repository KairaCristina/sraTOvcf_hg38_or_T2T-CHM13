#!/bin/bash
#SBATCH --job-name=sra2gvcf2n
#SBATCH --partition=par480-x
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=44G
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/sra2gvcf2n_%A_%a.out
#SBATCH --error=logs/sra2gvcf2n_%A_%a.err
# Two samples per job, one on each node, for partitions that require at least
# two nodes per job (Coaraci par480-x). --mem is per node.
# Array task k runs manifest lines 2k-1 and 2k (header excluded):
#   mkdir -p logs
#   N=$(($(wc -l < manifest.tsv) - 1))
#   DATA_TYPE=WGS GENOME=hs1 sbatch --array=1-$(( (N + 1) / 2 )) sra2gvcf_submit_slurm_2nodes.sh manifest.tsv
# A task that hits the time limit can be resubmitted: each sample resumes from
# its last completed step. Per-sample output: logs/sra2gvcf2n_<job>_<k>_<run>.log
# Manifest columns (tab-separated, with header): run  source_dir  sample
set -euo pipefail

MANIFEST=${1:?manifest required}
K=${SLURM_ARRAY_TASK_ID:-1}
JOB=${SLURM_ARRAY_JOB_ID:-$SLURM_JOB_ID}

module load miniconda3/24.7.1-gcc-12.2.0-ejsbpa4
eval "$(conda shell.bash hook)"
set +u; conda activate "${CONDA_ENV:-sra2gvcf}"; set -u   # conda scripts may use unset variables

pids=()
for t in $((2 * K - 1)) $((2 * K)); do
    LINE=$(awk -v n="$t" 'NR == n + 1' "$MANIFEST")
    [ -n "$LINE" ] || continue                      # odd number of samples: last task runs one
    read -r RUN SRC SM <<<"$LINE"
    # One job step per sample, each on its own node
    srun --nodes=1 --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" --exclusive \
        bash "$SLURM_SUBMIT_DIR/sra2gvcf_sample.sh" "$RUN" "$SRC" "${SM:-$RUN}" \
        > "logs/sra2gvcf2n_${JOB}_${K}_${RUN}.log" 2>&1 &
    pids+=("$!")
done
[ "${#pids[@]}" -gt 0 ] || { echo "no manifest lines for task $K"; exit 1; }

rc=0
for p in "${pids[@]}"; do wait "$p" || rc=1; done
exit "$rc"
