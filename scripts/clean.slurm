#!/bin/bash
# Stage 4 on Reaction: one SLURM array task cleans one row range of reactions/3_mapped.
# One core per task with no concurrency cap lets small tasks fill gaps in the CPU queue.
# At 49-72 reactions/s, each of about 107 tasks of 100,000 rows takes about 30 minutes.
#
# Usage (from the repository on Reaction; N = ceil(rows of 3_mapped / ROWS) - 1):
#   mkdir -p scratch/clean_logs && ROOT=/path/to/derived ROWS=100000 \
#     sbatch --array=0-N --export=ALL scripts/clean.slurm
# then: .venv/bin/python scripts/clean.py --reactions "$ROOT" --check
#SBATCH --job-name=clean
#SBATCH --partition=CPU_Express,CPU
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=04:00:00
#SBATCH --output=scratch/clean_logs/clean_%A_%a.log

set -euo pipefail
: "${ROOT:?set ROOT to the output root}"
: "${ROWS:?set ROWS to the rows per task}"
export PYTHONPATH="$PWD/src:$PWD/scripts"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
.venv/bin/python -W ignore scripts/clean.py --reactions "$ROOT" --task "$SLURM_ARRAY_TASK_ID" --rows "$ROWS"
