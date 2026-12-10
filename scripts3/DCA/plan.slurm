#!/bin/bash -l
#SBATCH --job-name=cc4470_dca45_plan
#SBATCH --partition=compute
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:20:00
#SBATCH --output=logs/%x_%j.out

set -euo pipefail
cd /share/home/lll/projects/bm_ppi
"$PWD/.pixi/envs/default/bin/python" "$1/prefix45_dca.py" "${3:-plan}" "$PWD" "$2"
