#!/bin/bash
#SBATCH --job-name=windsim
#SBATCH --partition=compute
#SBATCH --array=1-500%64
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=3G
#SBATCH --time=02:00:00
#SBATCH --output=logs/windsim_%A_%a.out
#SBATCH --error=logs/windsim_%A_%a.err
#SBATCH --account=research-ceg-he

set -e

module load matlab
mkdir -p logs

# Which case to run
CASE_INDEX=${CASE_INDEX:-1}

# Where the case folders live
CASES_ROOT_PATH=${CASES_ROOT_PATH:-/scratch/mmendozalugo/BN_building/Analysis cases}

# One global output root for all cases
GLOBAL_OUTPUT_ROOT=${GLOBAL_OUTPUT_ROOT:-/scratch/mmendozalugo/BN_building/simulation_results}

# Slurm task id = simulation number
KK=${SLURM_ARRAY_TASK_ID}

matlab -batch "run_case_by_index(${CASE_INDEX}, ${KK}, '${CASES_ROOT_PATH}', '${GLOBAL_OUTPUT_ROOT}')"