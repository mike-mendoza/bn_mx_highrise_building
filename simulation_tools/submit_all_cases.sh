#!/bin/bash

TOTAL_TASKS=16000
CHUNK_SIZE=1000
MAX_CONCURRENT=64

for OFFSET in $(seq 0 ${CHUNK_SIZE} $((TOTAL_TASKS - 1))); do
  REMAINING=$((TOTAL_TASKS - OFFSET))

  if [ "${REMAINING}" -ge "${CHUNK_SIZE}" ]; then
    ARRAY_END=${CHUNK_SIZE}
  else
    ARRAY_END=${REMAINING}
  fi

  sbatch --array=1-${ARRAY_END}%${MAX_CONCURRENT} \
    --export=TASK_OFFSET=${OFFSET} \
    submit_all_cases_chunk.sh
done