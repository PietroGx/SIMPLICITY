#!/usr/bin/env bash
# ============================================================================
# orchestrator_job.sh -- the batch script of an orchestrator job (GLOSSARY.md).
# run_pipeline_and_grid.sh submits it; nothing else should.
#
#     sbatch ... scripts/launchers/orchestrator_job.sh [--cancel-stamp S] -- CMD...
#
# Runs CMD from the repo root ($SIMPLICITY_ROOT) on the compute node:
# unbuffered, one BLAS/OpenMP thread per process (the calibration fits use
# processes, SIMPLICITY_CALIBRATION_WORKERS or SLURM_CPUS_PER_TASK of them),
# exit code passed through.
#
# --cancel-stamp S: when CMD exits non-zero or the job is cancelled or hits
# its time limit (SIGTERM), every other job of this user whose name holds
# impact_long_shedders and #S -- the stage arrays CMD submitted, smoke ones too
# -- is scancelled. Otherwise their held tasks would sit in the queue forever,
# and a resume would race the tasks still running. Completed simulations stay
# on disk; relaunching with --stamp S resumes from them.
# ============================================================================
set -o pipefail
CANCEL=""
while [ $# -gt 0 ]; do
    case "$1" in
        --cancel-stamp) CANCEL="$2"; shift 2 ;;
        --) shift; break ;;
        *) echo "orchestrator_job.sh: unknown argument $1" >&2; exit 2 ;;
    esac
done
[ $# -gt 0 ] || { echo "orchestrator_job.sh: no command" >&2; exit 2; }
cd "${SIMPLICITY_ROOT:?the launcher sets SIMPLICITY_ROOT}" || exit 2

export PYTHONUNBUFFERED=1
for v in OPENBLAS_NUM_THREADS OMP_NUM_THREADS MKL_NUM_THREADS; do
    export "$v=${!v:-1}"
done

stamp_jobs() {
    squeue -u "$USER" -h -o '%A %j' 2>/dev/null \
        | awk -v s="#$CANCEL" -v me="${SLURM_JOB_ID:-}" \
              '$1 != me && index($2, "impact_long_shedders") && index($2, s) { print $1 }' | sort -u
}
cancel_stamp() {
    [ -n "$CANCEL" ] || return 0
    local ids
    ids=$(stamp_jobs | tr '\n' ' ')
    if [ -n "${ids// /}" ]; then
        echo "[$(date -Is)] cancelling the arrays of #$CANCEL: $ids"
        # shellcheck disable=SC2086
        scancel $ids
    fi
}

echo "[$(date -Is)] job ${SLURM_JOB_ID:-?} on $(hostname), ${SLURM_CPUS_PER_TASK:-1} CPU(s), BLAS threads $OPENBLAS_NUM_THREADS"
echo "[$(date -Is)] \$ $*"
"$@" &
CHILD=$!
trap 'echo "[$(date -Is)] SIGTERM (scancel or time limit)"; kill -TERM "$CHILD" 2>/dev/null; cancel_stamp; wait "$CHILD"; exit 143' TERM
wait "$CHILD"
RC=$?
[ "$RC" -eq 0 ] || cancel_stamp
echo "[$(date -Is)] exit $RC"
exit "$RC"
