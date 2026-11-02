#!/usr/bin/env bash
#SBATCH --job-name=station-forcing
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --array=0-9%10
#SBATCH --time=01:00:00
#SBATCH --output=forcing-%A_%a.log
set -euo pipefail

# Edit the array range to match the number of configs. Configure your Python
# environment and partition/account on your own cluster before submission.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mapfile -t configs < configs.txt
python -m fluxnet_clm_forcing prepare "${configs[$SLURM_ARRAY_TASK_ID]}"
