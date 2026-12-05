#!/bin/bash
#SBATCH --job-name=restore
#SBATCH --time=06:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=8
#SBATCH --output=Data/logs/packaging/restore_%j.out
# ============================================================================
# restore_run.sh -- a run export back into Data/ (scripts/run_export.py restore).
#
#     bash scripts/restore_run.sh Data_Export/<run> [calibration|experiment|figures|all] [--force-hash] [--here]
#
# Checks every archive against MANIFEST.txt first, refuses anything that would
# overwrite a file in Data/ (a shared file already there and identical is left
# as it is), then unpacks: calibration/ and experiment/ into Data/<experiment>/,
# figures/ into Data/figures/<name>_<stamp>/ (layout.py unpack; --force-hash for
# a pack made at another build hash). Default: all.
#
# On a login node (sbatch on PATH, not inside a job) it submits itself and
# prints the job id: unpacking GBs is computation. --here runs it in this shell.
# --qos from $SIMPLICITY_SLURM_QOS, else $SBATCH_QOS. $SIMPLICITY_PYTHON names
# the interpreter, else the simplicity conda env is activated.
# ============================================================================
set -eo pipefail
# sbatch runs a copy of this script, so inside the job the checkout comes from
# SIMPLICITY_REPO, set at submission. SIMPLICITY_ROOT: the directory holding
# Data/ and Data_Export/ [the checkout].
if [ -n "$SLURM_JOB_ID" ]; then REPO="${SIMPLICITY_REPO:-$SLURM_SUBMIT_DIR}"
else REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"; fi
ROOT="${SIMPLICITY_ROOT:-$REPO}"
cd "$ROOT"
[ -f "$REPO/scripts/run_export.py" ] || { echo "[restore] not a SIMPLICITY checkout: $REPO" >&2; exit 1; }

HERE=0; ARGS=()
for a in "$@"; do
    case "$a" in
        --here) HERE=1 ;;
        -h|--help) sed -n '8,22p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
        *) ARGS+=("$a") ;;
    esac
done
[ "${#ARGS[@]}" -ge 1 ] || { echo "usage: bash scripts/restore_run.sh Data_Export/<run> [calibration|experiment|figures|all]" >&2; exit 2; }
[ -f "${ARGS[0]}/MANIFEST.txt" ] || { echo "[restore] no ${ARGS[0]}/MANIFEST.txt" >&2; exit 1; }

if [ -z "$SLURM_JOB_ID" ] && [ "$HERE" -eq 0 ] && command -v sbatch >/dev/null 2>&1; then
    mkdir -p Data/logs/packaging
    Q="${SIMPLICITY_SLURM_QOS:-${SBATCH_QOS:-}}"
    QOS=(); [ -n "$Q" ] && QOS=(--qos="$Q")
    JOB=$(SIMPLICITY_REPO="$REPO" SIMPLICITY_ROOT="$ROOT" sbatch "${QOS[@]}" --parsable "$REPO/scripts/restore_run.sh" "${ARGS[@]}")
    echo "[restore] submitted job ${JOB%%;*}: log Data/logs/packaging/restore_${JOB%%;*}.out"
    exit 0
fi

if [ -z "$SIMPLICITY_PYTHON" ]; then
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate simplicity
fi
"${SIMPLICITY_PYTHON:-python}" -I "$REPO/scripts/run_export.py" restore "${ARGS[@]}"
