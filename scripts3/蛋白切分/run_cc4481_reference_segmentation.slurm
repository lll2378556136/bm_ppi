#!/bin/bash -l
#SBATCH --job-name=cc4481_segment
#SBATCH --partition=compute
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --chdir=/share/home/lll/projects/bm_ppi
#SBATCH --output=logs/%x_%j.out

set -euo pipefail
export PYTHONPATH="/share/home/lll/projects/bm_ppi${PYTHONPATH:+:$PYTHONPATH}"
export POLARS_MAX_THREADS=4
export OMP_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=1
pixi run --frozen python scratch/run_cc4481_reference_segmentation.py "$@"
