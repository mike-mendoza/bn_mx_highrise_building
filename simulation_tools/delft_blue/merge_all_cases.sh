#!/bin/bash
#SBATCH --job-name=merge_all_cases
#SBATCH --partition=compute
#SBATCH --array=1-32
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
#SBATCH --time=00:30:00
#SBATCH --output=logs/merge_case_%A_%a.out
#SBATCH --error=logs/merge_case_%A_%a.err
#SBATCH --account=research-ceg-he

set -e

mkdir -p logs

module load 2025
module load python
module load py-pandas


CASE_INDEX=${SLURM_ARRAY_TASK_ID}

SIMULATION_RESULTS_ROOT=${SIMULATION_RESULTS_ROOT:-/scratch/mmendozalugo/BN_building/simulation_results}
CASE_RESULTS_ROOT=${CASE_RESULTS_ROOT:-/scratch/mmendozalugo/BN_building/case_results}
PYTHON_SCRIPT=${PYTHON_SCRIPT:-/scratch/mmendozalugo/BN_building/merge_results.py}

python3 "$PYTHON_SCRIPT" \
    --case-index "$CASE_INDEX" \
    --input-root "$SIMULATION_RESULTS_ROOT" \
    --output-root "$CASE_RESULTS_ROOT"