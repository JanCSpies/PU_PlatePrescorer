#!/bin/bash
# Stage 6 on Reaction: one SLURM array task standardises one part of reactions/5_classified (ADR 043).
# About 107 tasks of about one minute and well under 1 GB each (docs/design/rebuild.md, "Stage 6 at
# full scale"; pilot on part 0: 10,494 rows in 53 s, 2026-11-24).
#
# Usage (from the repository on Reaction; N = number of 5_classified parts - 1):
#   mkdir -p scratch/standardise_logs && ROOT=~/University/Phd/Dataset/Datasets/derived \
#     sbatch --array=0-N%32 --export=ALL scripts/standardise.slurm
# then, as its own step:
#   srun -p CPU_Express,CPU -c 2 --mem=8G .venv/bin/python scripts/standardise.py --reactions "$ROOT" --check
#SBATCH --job-name=standardise
#SBATCH --partition=CPU_Express,CPU
#SBATCH --cpus-per-task=2
#SBATCH --mem=3G
#SBATCH --time=00:30:00
#SBATCH --output=scratch/standardise_logs/standardise_%A_%a.log

set -euo pipefail
: "${ROOT:?set ROOT to the output root}"
export PYTHONPATH="$PWD/src:$PWD/scripts"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
.venv/bin/python -W ignore scripts/standardise.py --reactions "$ROOT" --task "$SLURM_ARRAY_TASK_ID"
