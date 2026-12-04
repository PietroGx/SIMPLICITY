#!/bin/bash
# ==============================================================================
# SIMPLICITY PACKAGING (SLURM + MULTI-CORE + AUTO-VERIFY)
# ==============================================================================
# Two ways to say what to pack:
#
#   package_simplicity_data.sh SOURCE_DIR SUFFIX [--slurm]
#       Every directory under SOURCE_DIR matching *SUFFIX. Used by
#       archive_paper_runs.sh and nsr_sensitivity_analysis.py, which build a
#       staging directory or own their whole name -- the match is safe there.
#
#   package_simplicity_data.sh --dir D [--dir D ...] [--tag TAG] [--slurm]
#       Exactly these directories. The pipeline uses this: a run's output
#       directories are knowable (impact_long_shedders_config.run_export_dirs),
#       and `Data/*_#2` also matched anything else ending in the same number --
#       a range-finder probe, a scratch experiment -- which then rode along in
#       the export.
#
# TAG goes into the archive name. Without it two runs packed on the same day
# both write simplicity_export_<date>_part1.tar.xz and the second overwrites
# the first.
#
# Parts hold ~1 GB uncompressed (SIMPLICITY_PACK_PART_BYTES); a directory larger
# than that is split across parts, each a complete tar that extracts on its own.
# Every part is verified by decompressing it in full and counting its members
# against the source. Exit 1 on any failure.
#
# slurm/ directories are archived with the rest; unless
# SIMPLICITY_KEEP_SLURM_LOGS=1 they are then deleted from the source, but only
# once every part holding that directory has verified.
#
# --slurm passes --qos=$SIMPLICITY_SLURM_QOS, else --qos=$SBATCH_QOS, else no
# --qos: Curta's job_submit.lua refuses a job without --qos on the command line.
#
# Refuses to pack patient data (patient_global_clock.csv) or Figure 1 output
# (fig1/, fig1.png, Figure_1_*, storyline/).
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPT_PATH="$SCRIPT_DIR/$(basename "${BASH_SOURCE[0]}")"
REPO_DIR="$(dirname "$SCRIPT_DIR")"
EXPORT_DIR="Data_Export"
DATE_STAMP=$(date +%Y%m%d)
MAX_SIZE_BYTES=${SIMPLICITY_PACK_PART_BYTES:-$((1024 * 1024 * 1024))}

USAGE="Usage: ./scripts/package_simplicity_data.sh [SOURCE_DIR] [SUFFIX] [--slurm]
       ./scripts/package_simplicity_data.sh --dir D [--dir D ...] [--tag TAG] [--slurm]
       --slurm adds --qos=\$SIMPLICITY_SLURM_QOS, else --qos=\$SBATCH_QOS, if set"

ORIGINAL_ARGS=("$@")
SOURCE_DIR=""
SUFFIX=""
TAG=""
USE_SLURM=0
EXPLICIT_DIRS=()

while [[ $# -gt 0 ]]; do
    case "$1" in
        --dir)   [[ -n "$2" ]] || { echo "--dir needs a directory"; exit 1; }
                 EXPLICIT_DIRS+=("$2"); shift 2 ;;
        --tag)   [[ -n "$2" ]] || { echo "--tag needs a value"; exit 1; }
                 TAG="$2"; shift 2 ;;
        --slurm) USE_SLURM=1; shift ;;
        -*)      echo "Unknown option: $1"; echo "$USAGE"; exit 1 ;;
        *)       if [[ -z "$SOURCE_DIR" ]]; then SOURCE_DIR="$1"
                 elif [[ -z "$SUFFIX" ]]; then SUFFIX="$1"
                 else echo "Unexpected argument: $1"; echo "$USAGE"; exit 1; fi
                 shift ;;
    esac
done

if [[ ${#EXPLICIT_DIRS[@]} -gt 0 ]]; then
    if [[ -n "$SOURCE_DIR" ]]; then
        echo "--dir and SOURCE_DIR/SUFFIX are different modes; pick one."
        echo "$USAGE"; exit 1
    fi
elif [[ -z "$SOURCE_DIR" || -z "$SUFFIX" ]]; then
    echo "$USAGE"; exit 1
fi

if [[ "$USE_SLURM" == "1" ]]; then
    echo "Submitting packaging job to SLURM..."
    # Rebuilt from the real arguments rather than re-spelled, so a new flag
    # cannot be dropped on the way to the compute node. Absolute script and
    # log paths; relative --dir and Data_Export resolve against this cwd.
    WRAPPED="cd $(printf '%q' "$PWD") && $(printf '%q' "$SCRIPT_PATH")"
    for arg in "${ORIGINAL_ARGS[@]}"; do
        [[ "$arg" == "--slurm" ]] && continue
        WRAPPED+=" $(printf '%q' "$arg")"
    done
    LOG_DIR="$REPO_DIR/Data/logs/packaging"
    mkdir -p "$LOG_DIR"
    Q="${SIMPLICITY_SLURM_QOS:-${SBATCH_QOS:-}}"
    QOS=(); [[ -n "$Q" ]] && QOS=(--qos="$Q")
    if ! sbatch "${QOS[@]}" --job-name="simp_pkg" --cpus-per-task=16 --mem=32G --time=04:00:00 \
           --output="$LOG_DIR/pack_%j.out" \
           --error="$LOG_DIR/pack_%j.err" \
           --mail-type=END --export=ALL,SIMPLICITY_KEEP_SLURM_LOGS="${SIMPLICITY_KEEP_SLURM_LOGS:-0}" \
           --wrap="$WRAPPED"; then
        echo "ERROR: sbatch failed; nothing was submitted."
        exit 1
    fi
    exit 0
fi

if ! command -v pixz &> /dev/null; then echo "Error: pixz not found."; exit 1; fi

if [[ ${#EXPLICIT_DIRS[@]} -gt 0 ]]; then
    TARGET_FOLDERS=()
    for folder in "${EXPLICIT_DIRS[@]}"; do
        if [[ -d "$folder" ]]; then
            TARGET_FOLDERS+=("${folder%/}")
        else
            echo " -> [skip] not on disk: $folder"
        fi
    done
    if [[ ${#TARGET_FOLDERS[@]} -eq 0 ]]; then
        echo "Error: none of the requested directories exist; nothing to pack."
        exit 1
    fi
    echo "--- PACKING ${#TARGET_FOLDERS[@]} named director(ies) ---"
    printf '  %s\n' "${TARGET_FOLDERS[@]}"
else
    mapfile -t TARGET_FOLDERS < <(find "$SOURCE_DIR" -maxdepth 1 -type d -name "*$SUFFIX" | sort)
    if [[ ${#TARGET_FOLDERS[@]} -eq 0 ]]; then
        echo "Error: no directory under $SOURCE_DIR matches *$SUFFIX; nothing to pack."
        exit 1
    fi
fi

echo "--- STEP 1: CHECKING FOR DATA THAT MAY NOT LEAVE THIS MACHINE ---"
mapfile -t FORBIDDEN < <(find "${TARGET_FOLDERS[@]}" \( -name patient_global_clock.csv \
    -o -name fig1 -o -name fig1.png -o -name 'Figure_1_*' -o \( -type d -name storyline \) \) -print)
if [[ ${#FORBIDDEN[@]} -gt 0 ]]; then
    echo "ERROR: REFUSING to pack: patient data or Figure 1 output in the selection:"
    printf '  %s\n' "${FORBIDDEN[@]}"
    exit 1
fi

mkdir -p "$EXPORT_DIR"
if [[ -n "$TAG" ]]; then
    ARCHIVE_PREFIX="$EXPORT_DIR/simplicity_export_${TAG}_${DATE_STAMP}"
else
    ARCHIVE_PREFIX="$EXPORT_DIR/simplicity_export_${DATE_STAMP}"
fi
shopt -s nullglob
PRIOR=("${ARCHIVE_PREFIX}"_part*.tar.xz)
shopt -u nullglob

echo "--- STEP 2: MULTI-CORE COMPRESSION ---"
# Member names must not depend on how the caller spelled the folder: run_dir
# builds on dm.get_data_dir(), which is absolute, and `tar` stores whatever it
# is handed. Members are Data/<experiment>/..., read from the folder's
# grandparent; each part gets an explicit NUL-separated entry list.
LISTS=$(mktemp -d "${TMPDIR:-/tmp}/simp_pack_lists.XXXXXX")
trap 'rm -rf "$LISTS"' EXIT
ERRORS=0
declare -A BAD_DIR
PART_BASE=()     # grandparent directory of part p's entries
PART_DIRS=()     # indices of the folders part p holds entries of
n_parts=0
cur_size=0
cur_base=""
new_part() { n_parts=$((n_parts + 1)); : > "$LISTS/$n_parts"; cur_size=0; cur_base="$1"
             PART_BASE[$n_parts]="$1"; PART_DIRS[$n_parts]=""; }
for i in "${!TARGET_FOLDERS[@]}"; do
    folder="${TARGET_FOLDERS[$i]}"
    parent=$(dirname "$folder")
    if [[ "$parent" == "." ]]; then base="."; rel="$folder"
    else base=$(dirname "$parent"); rel="$(basename "$parent")/$(basename "$folder")"; fi
    if ! (cd "$base" && find "$rel" -printf '%s %p\0') > "$LISTS/scan"; then
        echo "    ERROR: could not read all of $folder (permissions?); not packed"
        ERRORS=$((ERRORS + 1)); BAD_DIR[$i]=1
        continue
    fi
    folder_size=$(du -sb "$folder" | cut -f1)
    if (( n_parts == 0 )) || [[ "$base" != "$cur_base" ]] \
        || { (( cur_size > 0 )) && (( cur_size + folder_size > MAX_SIZE_BYTES )); }; then
        new_part "$base"
    fi
    PART_DIRS[$n_parts]+=" $i"
    while IFS=' ' read -r -d '' size path; do
        if (( cur_size > 0 )) && (( cur_size + size > MAX_SIZE_BYTES )); then
            new_part "$base"
            PART_DIRS[$n_parts]+=" $i"
        fi
        printf '%s\0' "$path" >> "$LISTS/$n_parts"
        cur_size=$((cur_size + size))
    done < "$LISTS/scan"
done

MADE=()
for p in $(seq 1 "$n_parts"); do
    archive="${ARCHIVE_PREFIX}_part${p}.tar.xz"
    echo " -> Creating $archive..."
    if ! tar -I pixz -cf "$archive" -C "${PART_BASE[$p]}" --no-recursion --null -T "$LISTS/$p"; then
        echo "    FAILED: tar exited nonzero (an unreadable file?); renamed to $(basename "$archive").FAILED"
        mv -f "$archive" "$archive.FAILED" 2>/dev/null
        ERRORS=$((ERRORS + 1))
        for i in ${PART_DIRS[$p]}; do BAD_DIR[$i]=1; done
        continue
    fi
    MADE+=("$p")
done

echo "--- STEP 3: INTEGRITY VERIFICATION ---"
# A full decompression of every part (tar -t reads the whole xz stream, which
# checks every block's CRC) and its member count against the entry list taken
# from the source.
#
# This used to be `pixz -t`, which is NOT a test flag -- in pixz, -t means
# "don't assume input is in tar format", i.e. it COMPRESSES. Then `pixz -l`,
# which reads only the index.
if [[ ${#MADE[@]} -eq 0 ]]; then
    echo " -> No archives produced; nothing to verify."
    ERRORS=$((ERRORS + 1))
fi
for p in "${MADE[@]}"; do
    archive="${ARCHIVE_PREFIX}_part${p}.tar.xz"
    want=$(tr -cd '\0' < "$LISTS/$p" | wc -c)
    echo -n " -> Verifying $(basename "$archive") ($want members)... "
    if got=$(set -o pipefail; tar -I pixz -tf "$archive" | wc -l) && [[ "$got" -eq "$want" ]]; then
        echo "OK"
    else
        echo "FAILED (read ${got:-?} members)"
        ERRORS=$((ERRORS + 1))
        for i in ${PART_DIRS[$p]}; do BAD_DIR[$i]=1; done
    fi
done

if [[ "${SIMPLICITY_KEEP_SLURM_LOGS:-0}" == "1" ]]; then
    echo "--- STEP 4: KEEPING slurm/ LOGS (SIMPLICITY_KEEP_SLURM_LOGS=1) ---"
else
    # The only record of why a task failed: deleted from the source only once
    # it is in an archive that verified.
    echo "--- STEP 4: REMOVING ARCHIVED slurm/ LOGS FROM THE SOURCE ---"
    for i in "${!TARGET_FOLDERS[@]}"; do
        folder="${TARGET_FOLDERS[$i]}"
        [ -d "$folder/slurm" ] || continue
        if [[ -n "${BAD_DIR[$i]}" ]]; then
            echo " -> kept $folder/slurm: its archive did not verify"
        else
            rm -rf "$folder/slurm"
        fi
    done
fi

for a in "${PRIOR[@]}"; do
    n="${a##*_part}"; n="${n%.tar.xz}"
    [[ "$n" =~ ^[0-9]+$ ]] && (( n > n_parts )) \
        && echo "WARNING: $a is left from an earlier pack under this name, not this set: delete it before downloading."
done

echo "=========================================================="
if [ "$ERRORS" -eq 0 ]; then
    echo "SUCCESS: ${#MADE[@]} archive(s) packed and verified."
    echo "Extract with:  ./scripts/reconstruct_simplicity_data.sh $(basename "$ARCHIVE_PREFIX")"
else
    echo "ERROR: $ERRORS failure(s) packing or verifying; see above."
fi
echo "=========================================================="
[ "$ERRORS" -eq 0 ]
