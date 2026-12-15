#!/usr/bin/env bash
# The scheduler copies this file. KS_CODE is the original absolute source path.
set -euo pipefail
export PATH="$KS_ENV/bin:$PATH" PYTHONNOUSERSITE=1
unset PYTHONPATH
if [[ -n "${SLURM_ARRAY_TASK_ID:-}" ]]; then
    sample="$(awk -F '\t' -v row="$((SLURM_ARRAY_TASK_ID+2))" 'NR == row {print $1}' "$KS_CODE/design/runs.tsv")"
    [[ -n "$sample" ]] || { echo "Unknown Slurm array index" >&2; exit 2; }
    set -- "$@" --sample "$sample"
fi
exec "$KS_ENV/bin/python" "$KS_CODE/run.py" "$@"
