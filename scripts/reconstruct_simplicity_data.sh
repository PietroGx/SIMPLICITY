#!/bin/bash
# ==============================================================================
# SIMPLICITY RECONSTRUCTION (SLURM + HIGH-SPEED + AUTO-VERIFY)
# ==============================================================================
# Extracts one set of package_simplicity_data.sh archives into the cwd (members
# are Data/<experiment>/...), then checks that every member of every archive is
# on disk. Exit 1 on any failure.
#
#   reconstruct_simplicity_data.sh [SET | ARCHIVE ...] [--all] [--slurm [--sbatch "ARGS"]]
#
# SET is an archive name without _partN.tar.xz (the packer prints it), or any
# part of one, e.g. a tag: impact_long_shedders_#20261203-1412. Without one,
# every Data_Export/simplicity_export_*.tar.xz -- refused when they come from
# more than one set unless --all, since an older set extracted after a newer one
# overwrites it.
#
# --slurm passes --qos=$SIMPLICITY_SLURM_QOS, else --qos=$SBATCH_QOS, else no
# --qos, ahead of --sbatch's ARGS (which win): Curta's job_submit.lua refuses a
# job without --qos on the command line.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPT_PATH="$SCRIPT_DIR/$(basename "${BASH_SOURCE[0]}")"
REPO_DIR="$(dirname "$SCRIPT_DIR")"
EXPORT_DIR="Data_Export"
set -o pipefail

ORIGINAL_ARGS=("$@")
USE_SLURM=0
ALL=0
SLURM_EXTRAS=""
SELECT=()
while [[ $# -gt 0 ]]; do
    case "$1" in
        --slurm)    USE_SLURM=1; shift ;;
        --sbatch)   SLURM_EXTRAS="$2"; shift 2 ;;
        --all)      ALL=1; shift ;;
        --internal) shift ;;
        -*)         echo "Unknown option: $1"; exit 1 ;;
        *)          SELECT+=("$1"); shift ;;
    esac
done

if [[ "$USE_SLURM" == "1" ]]; then
    echo "Submitting reconstruction job to SLURM..."
    WRAPPED="cd $(printf '%q' "$PWD") && $(printf '%q' "$SCRIPT_PATH")"
    for arg in "${ORIGINAL_ARGS[@]}"; do
        [[ "$arg" == "--slurm" ]] && continue
        WRAPPED+=" $(printf '%q' "$arg")"
    done
    LOG_DIR="$REPO_DIR/Data/logs/packaging"
    mkdir -p "$LOG_DIR"
    Q="${SIMPLICITY_SLURM_QOS:-${SBATCH_QOS:-}}"
    QOS=(); [[ -n "$Q" ]] && QOS=(--qos="$Q")
    # shellcheck disable=SC2086
    if ! sbatch "${QOS[@]}" ${SLURM_EXTRAS} --job-name="simp_rec" --cpus-per-task=16 --mem=64G --time=02:00:00 \
           --output="$LOG_DIR/reconstruct_%j.out" \
           --error="$LOG_DIR/reconstruct_%j.err" \
           --mail-type=END --wrap="$WRAPPED"; then
        echo "ERROR: sbatch failed; nothing was submitted."
        exit 1
    fi
    exit 0
fi

if ! command -v pixz &> /dev/null; then echo "Error: pixz not found."; exit 1; fi

set_of() { local b; b=$(basename "$1"); echo "${b%_part*.tar.xz}"; }

shopt -s nullglob
ARCHIVES=()
if [[ ${#SELECT[@]} -eq 0 ]]; then
    ARCHIVES=("$EXPORT_DIR"/simplicity_export_*.tar.xz)
else
    for s in "${SELECT[@]}"; do
        if [[ -f "$s" ]]; then ARCHIVES+=("$s"); continue; fi
        m=("$EXPORT_DIR"/*"$s"*.tar.xz)
        [[ ${#m[@]} -eq 0 ]] && { echo "Error: no archive in $EXPORT_DIR/ matches $s"; exit 1; }
        ARCHIVES+=("${m[@]}")
    done
fi
shopt -u nullglob
if [ ${#ARCHIVES[@]} -eq 0 ]; then echo "No archives found."; exit 1; fi
mapfile -t ARCHIVES < <(printf '%s\n' "${ARCHIVES[@]}" | sort -u)

mapfile -t SETS < <(for a in "${ARCHIVES[@]}"; do set_of "$a"; done | sort -u)
if [[ ${#SETS[@]} -gt 1 ]]; then
    echo "WARNING: these archives come from ${#SETS[@]} sets:"
    printf '  %s\n' "${SETS[@]}"
    if [[ "$ALL" != "1" ]]; then
        echo "Name one (e.g. $0 ${SETS[-1]}), or pass --all to extract them all in this order."
        exit 1
    fi
fi

echo "--- STEP 1: MULTI-CORE EXTRACTION ---"
ERRORS=0
for archive in "${ARCHIVES[@]}"; do
    echo " -> Extracting $(basename "$archive")"
    if ! pixz -d -i "$archive" | tar -x -C .; then
        echo "    FAILED"
        ERRORS=$((ERRORS+1))
    fi
done

echo "--- STEP 2: DATA VERIFICATION ---"
for archive in "${ARCHIVES[@]}"; do
    n=0; missing=0
    while IFS= read -r m; do
        n=$((n+1))
        m="${m%/}"
        if [[ ! -e "$m" && ! -L "$m" ]]; then
            missing=$((missing+1))
            (( missing <= 5 )) && echo "    missing: $m"
        fi
    done < <(tar -I pixz -tf "$archive" || echo "//unreadable archive//")
    if (( missing > 0 )); then
        echo " -> $(basename "$archive"): $missing of $n members not on disk"
        ERRORS=$((ERRORS+1))
    else
        echo " -> $(basename "$archive"): all $n members on disk"
    fi
done

echo "=========================================================="
if [ "$ERRORS" -eq 0 ]; then
    echo "SUCCESS: Reconstruction and verification complete."
else
    echo "ERROR: $ERRORS archive(s) failed to extract or verify!"
fi
echo "=========================================================="
[ "$ERRORS" -eq 0 ]
