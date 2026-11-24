#!/bin/bash
# Mapping, step 2 on Reaction: one SLURM array task maps one shard with map_shard.py.
# Task i maps <cache>/todo/shard-(FIRST + i); map_missing.py prints FIRST and the array range.
# A40 only: measured 2026-11-19 on 10,000 Pistachio rows, A40 (worker.product_2) 178 reactions/s,
# A6000 and 3090 (worker.product_1) 32-33 reactions/s, so a 100,000-row shard exceeds TIMEOUT there.
# SLURM enforces --mem per task; the 64 GB per-user cgroup applies to the login node, not to jobs.
#
# Usage (from the repository on Reaction): copy the sbatch line map_missing.py prints, which sets
# FIRST, CACHE and --array from the run itself; logs go to the git-ignored scratch/map_logs/.
#   mkdir -p scratch/map_logs && FIRST=... CACHE=... sbatch --array=0-N%6 --export=ALL scripts/map_shard.slurm
#SBATCH --job-name=map_shard
#SBATCH --partition=GPU
#SBATCH --gres=gpu:a40:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=scratch/map_logs/map_shard_%A_%a.log

set -euo pipefail
: "${FIRST:?set FIRST to the first shard number printed by map_missing.py}"
: "${CACHE:?set CACHE to the mapping cache folder}"
export PYTHONPATH="$PWD/src:$PWD/scripts"
export OMP_NUM_THREADS=4 HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1
shard=$(printf "%s/todo/shard-%05d.parquet" "$CACHE" $((FIRST + SLURM_ARRAY_TASK_ID)))
nvidia-smi --query-gpu=name,memory.used,memory.total --format=csv,noheader
.venv/bin/python scripts/map_shard.py "$shard" --paths configs/paths/cluster.yml
