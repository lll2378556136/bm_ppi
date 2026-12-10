#!/bin/bash -l
#SBATCH --job-name=cc4470_pmsa_assemble
#SBATCH --partition=compute
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --output=/share/home/lll/projects/bm_ppi/logs/%x_%j.out
#SBATCH --error=/share/home/lll/projects/bm_ppi/logs/%x_%j.err
set -euo pipefail
cd /share/home/lll/projects/bm_ppi
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
run="$1"
mode="$2"
shift 2
if [[ "$mode" == block && $# -eq 0 ]]; then
  set -- --block "${SLURM_ARRAY_TASK_ID:?}"
fi
python3 "$run/code/assemble_store.py" "$mode" "$run" "$@"
