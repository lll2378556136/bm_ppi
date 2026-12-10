#!/bin/bash -l
#SBATCH --job-name=cc4470_dca45_score
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/%x_%j.out

set -euo pipefail
cd /share/home/lll/projects/bm_ppi
source_dir="$1"
dest="$2"
batch="${SLURM_ARRAY_TASK_ID:-${3:?Provide the score batch ID}}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" PYTHONUNBUFFERED=1
nvidia-smi --query-gpu=name,memory.total --format=csv
exec /share/home/lll/.pixi/bin/pixi run --manifest-path envs/dca_m53/pixi.toml --frozen \
    python3 "$source_dir/prefix45_dca.py" batch "$PWD" "$dest" --batch "$batch" --threads "$SLURM_CPUS_PER_TASK"
