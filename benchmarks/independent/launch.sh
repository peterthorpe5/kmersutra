#!/usr/bin/env bash
# Run locally, or submit one Slurm dependency chain with separate sample jobs.
set -euo pipefail
export KS_CODE
KS_CODE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mode=slurm
root=
prefix="${KS_ENV:-$HOME/.conda/envs/ks-independent-v1}"
account=barton
partition=barton
threads=8
memory=192G
walltime=72:00:00
limit=2
offline=false
while (($#)); do
    case "$1" in
        --mode) mode="${2:?}"; shift 2 ;;
        --root) root="${2:?}"; shift 2 ;;
        --prefix) prefix="${2:?}"; shift 2 ;;
        --account) account="${2:?}"; shift 2 ;;
        --partition) partition="${2:?}"; shift 2 ;;
        --threads) threads="${2:?}"; shift 2 ;;
        --memory) memory="${2:?}"; shift 2 ;;
        --time) walltime="${2:?}"; shift 2 ;;
        --parallel) limit="${2:?}"; shift 2 ;;
        --offline) offline=true; shift ;;
        --help)
            echo "bash launch.sh --root /absolute/work [--mode slurm|local|fetch|smoke|check]"
            echo "  [--prefix DIR] [--account barton] [--partition barton] [--threads 8]"
            echo "  [--time 72:00:00] [--memory 192G] [--parallel 2] [--offline]"
            exit 0 ;;
        *) echo "Unknown argument $1" >&2; exit 2 ;;
    esac
done
[[ "$root" = /* && "$root" != *[[:space:]]* ]] || { echo "Set --root to an absolute work path without spaces" >&2; exit 2; }
[[ "$threads" =~ ^[1-9][0-9]*$ && "$limit" =~ ^[1-4]$ ]] || { echo "Use positive threads and 1 to 4 parallel samples" >&2; exit 2; }
[[ -x "$prefix/bin/python" ]] || { echo "Run install.sh first or set --prefix" >&2; exit 2; }
export KS_ENV="$prefix" PATH="$prefix/bin:$PATH" PYTHONNOUSERSITE=1
unset PYTHONPATH
mkdir -p "$root/logs"
cmd=("$prefix/bin/python" "$KS_CODE/run.py" --root "$root" --threads "$threads")
case "$mode" in
    check|fetch|smoke) exec "${cmd[@]}" --stage "$mode" ;;
    local)
        "${cmd[@]}" --stage smoke
        if ! "$offline"; then "${cmd[@]}" --stage fetch; fi
        for task in build analyse report; do "${cmd[@]}" --stage "$task"; done
        exit 0 ;;
    slurm) ;;
    *) echo "Unknown mode $mode" >&2; exit 2 ;;
esac
command -v sbatch >/dev/null
"${cmd[@]}" --stage check
job_file="$root/logs/jobs_$(date -u +%Y%m%dT%H%M%SZ)_$$.tsv"
printf 'stage\tjob_id\n' > "$job_file"
submit_benchmark_step() {
    local task="$1" cpu="$2" mem="$3" duration="$4" prior="$5" response
    shift 5
    # Bash 3.2 treats an empty array as unbound under set -u. Use the
    # function's argument list so the first job has no dependency argument.
    if [[ -n "$prior" ]]; then
        set -- "--dependency=afterok:$prior" --kill-on-invalid-dep=yes "$@"
    fi
    response="$(sbatch --parsable --account="$account" --partition="$partition" \
        --job-name="KS_$task" --cpus-per-task="$cpu" --mem="$mem" --time="$duration" \
        --export=ALL --output="$root/logs/%x_%A_%a.out" --error="$root/logs/%x_%A_%a.err" \
        "$@" "$KS_CODE/job.sh" --root "$root" --stage "$task" --threads "$cpu")"
    latest="${response%%;*}"
    [[ "$latest" =~ ^[0-9]+$ ]] || { echo "Unexpected sbatch reply $response" >&2; exit 1; }
    printf '%s\t%s\n' "$task" "$latest" | tee -a "$job_file"
}
submit_benchmark_step smoke 2 12G 01:00:00 ""
if ! "$offline"; then submit_benchmark_step fetch 1 4G 24:00:00 "$latest"; fi
submit_benchmark_step build "$threads" "$memory" "$walltime" "$latest"
submit_benchmark_step analyse "$threads" "$memory" "$walltime" "$latest" --array="0-3%$limit"
submit_benchmark_step report 1 4G 01:00:00 "$latest"
echo "Submission list in $job_file"
echo "When complete, retrieve $root/results/evidence.zip"
