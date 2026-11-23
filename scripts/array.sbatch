#!/bin/bash
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=04:00:00
set -euo pipefail
# Supply account/partition/array limits to sbatch; there are no site-specific defaults.
: "${PAPER_ROOT:?Set PAPER_ROOT}"
: "${PYTHON:?Set PYTHON to the chosen environment's python}"
: "${PREPARED:?Set PREPARED}"
: "${OUTPUT:?Set OUTPUT}"
cd "$PAPER_ROOT"
"$PYTHON" -m paper "${STAGE:-fit}" --prepared "$PREPARED" --output "$OUTPUT"     --workers "${SLURM_CPUS_PER_TASK:-1}" --task-index "$(( ${TASK_OFFSET:-0} + SLURM_ARRAY_TASK_ID ))" "$@"
