#!/bin/bash
# Stage 5 on Reaction: one SLURM array task classifies one part of reactions/4_clean (ADR 043).
# About 107 tasks of about one minute and 0.4 GB each (docs/design/rebuild.md, "Stage 5").
#
# Usage (from the repository on Reaction; N = number of 4_clean parts - 1):
#   mkdir -p scratch/classify_logs && ROOT=~/University/Phd/Dataset/Datasets/derived \
#     sbatch --array=0-N%32 --export=ALL scripts/classify.slurm
# then, as its own step (about 2 GB, one part at a time):
#   srun -p CPU_Express,CPU -c 2 --mem=8G .venv/bin/python scripts/classify.py --reactions "$ROOT" --check
#SBATCH --job-name=classify
#SBATCH --partition=CPU_Express,CPU
#SBATCH --cpus-per-task=2
#SBATCH --mem=3G
#SBATCH --time=00:30:00
#SBATCH --output=scratch/classify_logs/classify_%A_%a.log

set -euo pipefail
: "${ROOT:?set ROOT to the output root}"
export PYTHONPATH="$PWD/src:$PWD/scripts"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
.venv/bin/python -W ignore scripts/classify.py --reactions "$ROOT" --task "$SLURM_ARRAY_TASK_ID"
