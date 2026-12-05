#!/bin/bash
#SBATCH --job-name=repack
#SBATCH --time=24:00:00
#SBATCH --mem=48G
#SBATCH --cpus-per-task=16
#SBATCH --output=Data/logs/packaging/repack_%j.out
# ============================================================================
# repack_run.sh -- a run already in Data/ packed into its run export,
# Data_Export/<run>/ (scripts/run_export.py repack), for runs packed in the
# layout before v2.6.33.
#
#     bash scripts/repack_run.sh --stamp S [--consensus M] [--delete-data] [--no-warm] [--here]
#
# calibration/ and experiment/ from Data/, then figures/ through
# figures_data_processing/pack_cache.sh --here, whose warm pass first computes
# what a failed warm shard left (--no-warm skips it), and which refuses a
# partial grid. Then records, verification and MANIFEST.txt, and with
# --delete-data the run's Data/ directories and figure store are deleted, only
# if the export verified and the run's stage 1 summary is PASS. Packs in the old
# layout (Data_Export/simplicity_export_*, Data_Export/figures/) are never touched.
#
# On a login node it submits itself (16 CPUs, 48G, 24 h; sbatch's input
# environment overrides them, e.g. SBATCH_TIMELIMIT=48:00:00) and prints the
# job id; --here runs it in this shell. --qos from $SIMPLICITY_SLURM_QOS, else
# $SBATCH_QOS.
# ============================================================================
set -eo pipefail
# sbatch runs a copy of this script, so inside the job the checkout comes from
# SIMPLICITY_REPO, set at submission. SIMPLICITY_ROOT: the directory holding
# Data/ and Data_Export/ [the checkout].
if [ -n "$SLURM_JOB_ID" ]; then REPO="${SIMPLICITY_REPO:-$SLURM_SUBMIT_DIR}"
else REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"; fi
ROOT="${SIMPLICITY_ROOT:-$REPO}"
cd "$ROOT"
[ -f "$REPO/scripts/run_export.py" ] || { echo "[repack] not a SIMPLICITY checkout: $REPO" >&2; exit 1; }

HERE=0; ARGS=()
for a in "$@"; do
    case "$a" in
        --here) HERE=1 ;;
        -h|--help) sed -n '7,25p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
        *) ARGS+=("$a") ;;
    esac
done
[[ " ${ARGS[*]} " == *" --stamp "* ]] || { echo "usage: bash scripts/repack_run.sh --stamp S [--consensus M] [--delete-data] [--no-warm]" >&2; exit 2; }

if [ -z "$SLURM_JOB_ID" ] && [ "$HERE" -eq 0 ] && command -v sbatch >/dev/null 2>&1; then
    mkdir -p Data/logs/packaging
    Q="${SIMPLICITY_SLURM_QOS:-${SBATCH_QOS:-}}"
    QOS=(); [ -n "$Q" ] && QOS=(--qos="$Q")
    JOB=$(SIMPLICITY_REPO="$REPO" SIMPLICITY_ROOT="$ROOT" sbatch "${QOS[@]}" --parsable "$REPO/scripts/repack_run.sh" "${ARGS[@]}")
    echo "[repack] submitted job ${JOB%%;*}: log Data/logs/packaging/repack_${JOB%%;*}.out"
    exit 0
fi

if [ -z "$SIMPLICITY_PYTHON" ]; then
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate simplicity
fi
"${SIMPLICITY_PYTHON:-python}" -I "$REPO/scripts/run_export.py" repack "${ARGS[@]}"
