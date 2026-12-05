#!/usr/bin/env bash
# ============================================================================
# stage2_check.sh -- stage 2 of a run, and its verdict. run_pipeline_and_grid.sh
# runs it inside the prepare job, production and --smoke alike:
#
#     stage2_check.sh STAMP LOG [--finalize ARGS...] -- PREPARE_CMD...
#
# Runs PREPARE_CMD (prepare.py --slurm), reads the job ids run_precompute.sh
# prints (array, tx, explore, runs, warm, fig1_model, pack) and the stage-1
# pack job (pack_job=N in LOG), and submits check_#STAMP (test_smoke_check_#STAMP
# under SIMPLICITY_SMOKE=1) after all of them (afterany). That job runs
# `stage2_check.sh --check STAMP LOG IDS...`: sacct state of every job and
# array task, "===== stage 2 summary #STAMP: PASS|FAIL =====" appended to LOG
# (the pipeline log), PASS only if every one COMPLETED; exit 1 on FAIL.
#
# --finalize ARGS: after the check job (afterany) the finalize job,
# finalize_#STAMP (test_smoke_finalize_#STAMP), runs
# `scripts/run_export.py finalize --stamp STAMP --log LOG ARGS` (ARGS:
# --consensus M --store B [--keep-data]): records, verification and MANIFEST.txt
# of the run export, then the run's Data/ deleted only if both summaries are
# PASS and the export verified; "===== export summary #STAMP =====" in LOG.
# ============================================================================
set -o pipefail
summary() {   # verdict lines... -> LOG and stdout
    { echo; printf '%s\n' "$@"; } | tee -a "$LOG"
}

if [ "$1" = "--check" ]; then
    STAMP="$2"; LOG="$3"; shift 3
    IDS=$(IFS=,; echo "$*")
    ROWS=$(sacct -j "$IDS" -X -n -P -o JobID,JobName,State,ExitCode 2>&1) || {
        summary "===== stage 2 summary #$STAMP: FAIL =====" "  sacct failed: $ROWS"; exit 1; }
    BAD=$(printf '%s\n' "$ROWS" | awk -F'|' 'NF >= 3 && $3 != "COMPLETED"')
    N=$(printf '%s\n' "$ROWS" | awk -F'|' 'NF >= 3' | wc -l)
    PER=$(printf '%s\n' "$ROWS" | awk -F'|' 'NF >= 3 { n[$2]++; if ($3 == "COMPLETED") ok[$2]++ }
        END { for (k in n) printf "  %-32s %d/%d completed\n", k, ok[k], n[k] }' | sort)
    if [ "$N" -gt 0 ] && [ -z "$BAD" ]; then
        summary "===== stage 2 summary #$STAMP: PASS =====" "$PER"
        exit 0
    fi
    summary "===== stage 2 summary #$STAMP: FAIL =====" "$PER" \
        "$(printf '%s\n' "$BAD" | head -20 | sed 's/^/  not completed: /')"
    exit 1
fi

STAMP="$1"; LOG="$2"; shift 2
FIN=()
if [ "$1" = "--finalize" ]; then
    shift
    while [ $# -gt 0 ] && [ "$1" != "--" ]; do FIN+=("$1"); shift; done
fi
[ "$1" = "--" ] && shift
OUT=$("$@" 2>&1 | tee /dev/stderr)
RC=$?
if [ "$RC" -ne 0 ]; then
    summary "===== stage 2 summary #$STAMP: FAIL =====" "  prepare.py exited $RC (its output: the prepare job's .out)" \
        "  Data/ kept: no finalize job"
    exit "$RC"
fi
IDS=$(printf '%s\n' "$OUT" | grep -E '^  (array|tx|explore|runs|warm|fig1_model|pack) ' \
      | sed 's/(.*//' | grep -oE '\b[0-9]+\b' | tr '\n' ' ')
PACK1=$(grep -oE 'pack_job=[0-9]+' "$LOG" 2>/dev/null | tail -1 | cut -d= -f2)
IDS="$IDS $PACK1"
if [ -z "${IDS// /}" ]; then
    summary "===== stage 2 summary #$STAMP: FAIL =====" "  no job ids in prepare.py's output"
    exit 1
fi
PFX=""; [ "${SIMPLICITY_SMOKE:-}" != 1 ] || PFX="test_smoke_"
Q="${SIMPLICITY_SLURM_QOS:-${SBATCH_QOS:-}}"
QOS=(); [ -z "$Q" ] || QOS=(--qos="$Q")
DEP="afterany:$(echo $IDS | tr ' ' ':')"
J=$(sbatch --parsable "${QOS[@]}" --job-name="${PFX}check_#$STAMP" --dependency="$DEP" \
        --time=00:10:00 --mem=1G --cpus-per-task=1 --chdir="$PWD" --open-mode=append \
        --output="${LOG%.log}_check.out" \
        --wrap="bash scripts/launchers/stage2_check.sh --check '$STAMP' '$LOG' $IDS") || {
    summary "===== stage 2 summary #$STAMP: FAIL =====" "  sbatch refused the check job"; exit 1; }
echo "stage 2 check job ${J%%;*} after: $IDS"
[ "${#FIN[@]}" -gt 0 ] || exit 0
FCMD=$(printf '%q ' "$(command -v python)" -I scripts/run_export.py finalize --stamp "$STAMP" --log "$LOG" "${FIN[@]}")
F=$(sbatch --parsable "${QOS[@]}" --job-name="${PFX}finalize_#$STAMP" --dependency="afterany:${J%%;*}" \
        --time=06:00:00 --mem=8G --cpus-per-task=4 --chdir="$PWD" --open-mode=append \
        --output="${LOG%.log}_finalize.out" --wrap="$FCMD") || {
    summary "===== export summary #$STAMP: FAIL =====" "  sbatch refused the finalize job; Data/ kept"; exit 1; }
echo "finalize job ${F%%;*} after the check job: $FCMD"
