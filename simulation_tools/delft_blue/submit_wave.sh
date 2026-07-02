#!/bin/bash

TOTAL_TASKS=16000
CHUNK_SIZE=1000
MAX_CONCURRENT=64
MAX_CHUNKS_PER_WAVE=9

STATE_DIR=".wave_state"
STATE_FILE="${STATE_DIR}/next_offset.txt"

mkdir -p logs
mkdir -p "${STATE_DIR}"

submit_wave_from_offset() {
  local START_OFFSET=$1
  local submitted_job_ids=()
  local submitted_chunks=0
  local last_submitted_offset=""

  if [ "${START_OFFSET}" -ge "${TOTAL_TASKS}" ]; then
    echo "All waves already submitted."
    return 0
  fi

  for OFFSET in $(seq "${START_OFFSET}" "${CHUNK_SIZE}" $((TOTAL_TASKS - 1))); do
    if [ "${submitted_chunks}" -ge "${MAX_CHUNKS_PER_WAVE}" ]; then
      break
    fi

    REMAINING=$((TOTAL_TASKS - OFFSET))

    if [ "${REMAINING}" -ge "${CHUNK_SIZE}" ]; then
      ARRAY_END=${CHUNK_SIZE}
    else
      ARRAY_END=${REMAINING}
    fi

    submit_output=$(sbatch \
      --job-name="windsim_off_${OFFSET}" \
      --array=1-${ARRAY_END}%${MAX_CONCURRENT} \
      --export=TASK_OFFSET=${OFFSET} \
      submit_all_cases_chunk.sh 2>&1)

    submit_status=$?

    if [ ${submit_status} -ne 0 ]; then
      echo "Submission failed for offset ${OFFSET}"
      echo "${submit_output}"
      break
    fi

    job_id=$(echo "${submit_output}" | awk '{print $4}')

    if [ -z "${job_id}" ]; then
      echo "Could not parse job id for offset ${OFFSET}"
      echo "${submit_output}"
      break
    fi

    echo "Submitted offset ${OFFSET} as job ${job_id}"

    submitted_job_ids+=("${job_id}")
    submitted_chunks=$((submitted_chunks + 1))
    last_submitted_offset=${OFFSET}
  done

  if [ "${#submitted_job_ids[@]}" -eq 0 ]; then
    echo "No chunk jobs submitted."
    return 1
  fi

  next_offset=$((last_submitted_offset + CHUNK_SIZE))
  echo "${next_offset}" > "${STATE_FILE}"

  dependency=$(IFS=:; echo "${submitted_job_ids[*]}")

  notify_output=$(sbatch \
    --dependency=afterany:${dependency} \
    --job-name="notify_wave_${START_OFFSET}" \
    notify_wave_done.sh 2>&1)
  notify_status=$?

  if [ ${notify_status} -ne 0 ]; then
    echo "Notify job submission failed."
    echo "${notify_output}"
    echo "Next offset saved as ${next_offset}"
    return 1
  fi

  notify_job_id=$(echo "${notify_output}" | awk '{print $4}')
  echo "Submitted notify job ${notify_job_id}"
  echo "Next offset saved as ${next_offset}"
}

show_status() {
  if [ -f "${STATE_FILE}" ]; then
    echo "Next offset: $(cat "${STATE_FILE}")"
  else
    echo "No state file yet."
  fi
}

reset_state() {
  rm -f "${STATE_FILE}"
  echo "State reset."
}

case "${1:-start}" in
  start)
    echo "0" > "${STATE_FILE}"
    submit_wave_from_offset 0
    ;;
  next)
    if [ ! -f "${STATE_FILE}" ]; then
      echo "No state file found. Use: ./submit_wave.sh start"
      exit 1
    fi
    submit_wave_from_offset "$(cat "${STATE_FILE}")"
    ;;
  status)
    show_status
    ;;
  reset)
    reset_state
    ;;
  *)
    echo "Usage: $0 {start|next|status|reset}"
    exit 1
    ;;
esac