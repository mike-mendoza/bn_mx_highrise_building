#!/bin/bash
#SBATCH --job-name=windsim_chunk
#SBATCH --partition=compute
#SBATCH --array=1-1000%64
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

CASES_ROOT_PATH=${CASES_ROOT_PATH:-/scratch/mmendozalugo/BN_building/Analysis cases}
GLOBAL_OUTPUT_ROOT=${GLOBAL_OUTPUT_ROOT:-/scratch/mmendozalugo/BN_building/simulation_results}

SIMS_PER_CASE=500
TOTAL_CASES=32
TOTAL_TASKS=$((SIMS_PER_CASE * TOTAL_CASES))

TASK_OFFSET=${TASK_OFFSET:-0}
TASK_ID=$((TASK_OFFSET + SLURM_ARRAY_TASK_ID))

if [ "${TASK_ID}" -gt "${TOTAL_TASKS}" ]; then
  echo "TASK_ID ${TASK_ID} exceeds TOTAL_TASKS=${TOTAL_TASKS}. Exiting."
  exit 0
fi

CASE_INDEX=$(( (TASK_ID - 1) / SIMS_PER_CASE + 1 ))
KK=$(( (TASK_ID - 1) % SIMS_PER_CASE + 1 ))

echo "TASK_ID=${TASK_ID} CASE_INDEX=${CASE_INDEX} KK=${KK}"

matlab -batch "run_case_by_index(${CASE_INDEX}, ${KK}, '${CASES_ROOT_PATH}', '${GLOBAL_OUTPUT_ROOT}')"