#!/bin/bash
#SBATCH --job-name=fig2_pack
#SBATCH --time=08:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=8
#SBATCH --partition=main
#SBATCH --qos=standard
#SBATCH --output=Data/logs/precompute/pack_%j.log
#SBATCH --error=Data/logs/precompute/pack_%j.err

# ============================================================================
# pack_cache.sh -- one experiment's studio data, archived into
# Data_Export/<name>_#<stamp>/figures/ (the run export's figures folder,
# scripts/run_export.py; DEST=DIR elsewhere): one tar.gz per section (exploration,
# fig3..fig5, fig1_model; never fig1/, which holds patient-derived values), split into parts of at most 1 GB that each
# unpack on their own (figures_data_processing/layout.py pack).
#
# `run_precompute.sh` submits this with --dependency=afterany on the array
# (through the warm array) and on the tx, runs and fig1_model jobs, so
# it runs even when tasks failed and SAYS which builds are missing. It used to
# be afterok, which cancelled this job on any failure: the only sign of a
# broken grid was an archive that never appeared. It can also be run by hand.
#
# It REFUSES to pack a partial grid: an archive holding 130 of 144 builds looks
# the same from the outside and would be found out later, on the wrong machine.
#
# Completeness comes from `sweep.py --missing`, which is the same `done()` test
# that makes a resubmitted array skip finished work. It is NOT a directory
# count: a build that died halfway leaves a directory with a missing or partial
# index.json, and a directory count calls that present.
#
# Exit codes, so a refusal is not just "FAILED" in sacct:
#     0  packed  (or, on a self-submit, submitted -- the pack job's own
#                 exit code is then in sacct, not here)
#     3  refused, the grid is incomplete
#     1  something else broke
#
# It packs ONE experiment's store, named by STAMP/EXP_NAME and resolved by
# `sweep.py --print-paths` -- the same resolution run_precompute.sh and
# slurm_precompute.sh use. The manifest records which experiment the runs came
# from: nothing inside a build does, because compute.params_key and index.json
# hold the clade parameters and the code hash and no experiment identity.
#
# Packing is minutes of CPU and a few hundred MB of I/O, so it belongs on a
# compute node. A hand run on a login node SUBMITS ITSELF and prints the job
# id; --here does the work in the calling shell instead.
#
# Usage, from the repo root:
#     bash   figures_data_processing/pack_cache.sh            # submits itself to SLURM
#     bash   figures_data_processing/pack_cache.sh --here     # packs in this shell
#     bash   figures_data_processing/pack_cache.sh --partial  # pack what exists anyway
#     bash   figures_data_processing/pack_cache.sh --no-warm  # skip the panel warm-up
#     STAMP=3 bash figures_data_processing/pack_cache.sh    # another experiment's store
#     sbatch figures_data_processing/pack_cache.sh            # submit explicitly
#     SIMPLICITY_SLURM_QOS=Q bash figures_data_processing/pack_cache.sh   # --qos=Q (else $SBATCH_QOS)
#
# No 'set -u': conda's activate.d hooks are not nounset-safe.
# ============================================================================
set -eo pipefail

# sbatch copies this script to the node's spool dir, so BASH_SOURCE points
# there, not at the repo. SLURM_SUBMIT_DIR is the repo root under sbatch;
# BASH_SOURCE is the right answer when the script is run by hand.
ROOT="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
cd "$ROOT"
[ -f figures_data_processing/compute.py ] || { echo "[pack] not a SIMPLICITY checkout: $ROOT" >&2; exit 1; }

STORE="${STORE:-$ROOT/Data/figures}"
SEEDS="${SEEDS:-50}"
STAMP="${STAMP:-1}"
EXP_NAME="${EXP_NAME:-}"
DEST="${DEST:-}"
PARTIAL=0
HERE=0
WARM=1
for a in "$@"; do
    case "$a" in
        --partial) PARTIAL=1 ;;
        --here)    HERE=1 ;;
        --no-warm) WARM=0 ;;
        *) echo "[pack] unknown argument: $a" >&2; exit 1 ;;
    esac
done

# Not already inside a job, and sbatch is reachable: submit rather than pack
# here. Done before conda, which costs seconds and is only needed for the work.
if [ -z "$SLURM_JOB_ID" ] && [ "$HERE" -eq 0 ] && command -v sbatch >/dev/null 2>&1; then
    mkdir -p Data/logs/precompute
    Q="${SIMPLICITY_SLURM_QOS:-${SBATCH_QOS:-}}"
    QOS=(); [ -n "$Q" ] && QOS=(--qos="$Q")
    JOB=$(STORE="$STORE" SEEDS="$SEEDS" STAMP="$STAMP" EXP_NAME="$EXP_NAME" DEST="$DEST" \
          sbatch "${QOS[@]}" --parsable figures_data_processing/pack_cache.sh "$@")
    echo "[pack] submitted job $JOB"
    echo "[pack]   watch   squeue -j $JOB"
    echo "[pack]   log     Data/logs/precompute/pack_$JOB.log"
    echo "[pack]   errors  Data/logs/precompute/pack_$JOB.err"
    echo "[pack]   --here would have packed in this shell instead"
    exit 0
fi

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate simplicity

# records keyed by an unledgered digest (dev-<digest>) are packed by no one
if ! python -I figures_data_processing/versions.py check 2>&1 | sed -u 's/^/[pack] /'; then
    echo "[pack] REFUSING: a record kind's digest is not ledgered (above); nothing packed." >&2
    exit 1
fi
mapfile -t CLOSURE < <(python -I figures_data_processing/versions.py files)
CLOSURE+=(figures_data_processing/versions.json)

HASH=$(python - <<'PY'
import sys
sys.path.insert(0, "figures_data_processing")
import compute
print(compute.code_hash())
PY
)
PATHS=$(python -I figures_data_processing/sweep.py --print-paths --store "$STORE" \
        --stamp "$STAMP" ${EXP_NAME:+--exp-name "$EXP_NAME"})
read -r EXP_NAME STAMP EXP_REL EXP_STORE CACHE EXP_ROOT <<<"$PATHS"

WANT=$(python -I figures_data_processing/sweep.py --list | wc -l)
MISS=$(python -I figures_data_processing/sweep.py --missing \
       --out "$CACHE" --seeds "$SEEDS" \
       --stamp "$STAMP" --exp-name "$EXP_NAME")
NMISS=$(printf '%s' "$MISS" | grep -c . || true)
HAVE=$(( WANT - NMISS ))
DIRS=$(find "$CACHE" -maxdepth 1 -type d -name "*__${HASH}" 2>/dev/null | wc -l || true)

echo "[pack] build hash   $HASH"
echo "[pack] experiment   $EXP_NAME #$STAMP"
echo "[pack] cache        $CACHE"
echo "[pack] grid expects $WANT builds, $HAVE finished ($DIRS directories)"

if [ "$NMISS" -ne 0 ]; then
    IDS=$(printf '%s' "$MISS" | tr '\n' ' ')
    if [ "$PARTIAL" -eq 0 ]; then
        STATUS=$(python -I figures_data_processing/sweep.py --status \
            --out "$CACHE" --seeds "$SEEDS" \
            --stamp "$STAMP" --exp-name "$EXP_NAME" 2>&1 || true)
        NSHORT=$(printf '%s\n' "$STATUS" | grep -c '^ *[0-9]\+ short-runs ' || true)
        {
        echo "[pack] REFUSING: the grid is incomplete ($HAVE of $WANT)."
        printf '%s\n' "$STATUS" | sed 's/^/[pack] /'
        echo "[pack] $NMISS missing: $IDS"
        if [ "$NSHORT" -eq "$NMISS" ]; then
            # every missing build finished but read fewer than SEEDS runs per
            # scenario: the run output, not the tasks, is short
            echo "[pack] every missing build is short-runs: it ran, but some of the first"
            echo "[pack] $SEEDS seed directories of a scenario are unfinished or unreadable"
            echo "[pack] (no final_time.csv; each build's index.json 'failed' names them)."
            echo "[pack] Rebuilding reads the same seeds: finish them, or set SEEDS lower."
        else
            # the array is indexed by (k, m_T) group, not by build
            MISSG=$(python -I figures_data_processing/sweep.py --missing-groups \
                --out "$CACHE" --seeds "$SEEDS" \
                --stamp "$STAMP" --exp-name "$EXP_NAME" 2>/dev/null | paste -sd, - || true)
            echo "[pack] why each task died, one file per task (k, m_T group):"
            echo "[pack]     Data/logs/precompute/failed/group_<IDX>.txt"
            echo "[pack] resubmit ONLY those groups, then this packs itself:"
            echo "[pack]     bash figures_data_processing/run_precompute.sh --resubmit"
            echo "[pack] or by hand:"
            echo "[pack]     STAMP=$STAMP EXP_NAME=$EXP_NAME sbatch --array=${MISSG:-?} figures_data_processing/slurm_precompute.sh $CACHE"
        fi
        echo "[pack] or pass --partial to pack anyway."
        } >&2
        exit 3
    fi
    echo "[pack] --partial: packing anyway, $NMISS missing: $IDS"
fi

# Warm the panels BEFORE packing, so the archive carries them. The grid is the
# expensive precomputation but not the whole of it: panel 4 walks every build
# and memoises a row per (build, m_T, burn-in), ~200 s per m_T value on a
# 144-build grid. Warming here, where the data already is, costs one core-hour
# of a compute node and saves that wait on every machine the archive reaches.
# Under run_precompute.sh the slurm_warm.sh array has already done it, so this
# pass plans only the jobs whose saved record is absent (--missing: a stat per
# job) and computes only what a failed shard left.
WARMED=no
if [ "$WARM" -eq 1 ]; then
    echo "[pack] warming panels before packing"
    # --stamp matters: the daily kind reads the RAW run output, and its memo
    # key does not name the experiment, so warm_panels' default of 1 would
    # read experiment 1's runs into experiment 2's store, or fail where there
    # is no experiment 1
    if python -I figures_data_processing/warm_panels.py --store "$EXP_STORE" \
             --stamp "$STAMP" ${EXP_NAME:+--exp-name "$EXP_NAME"} \
             --procs "${SLURM_CPUS_PER_TASK:-4}" --missing 2>&1 | sed -u 's/^/[pack] /'; then
        WARMED=yes
    else
        echo "[pack] WARNING: the warm-up failed; packing the grid anyway" >&2
        WARMED=partial
    fi
fi

# Stale builds, caches and stray sections go before packing, so the archive
# carries only what the current code reads; pack then deletes older sets.
python -I figures_data_processing/layout.py prune --base "$STORE" --stamp "$STAMP" --exp-name "$EXP_NAME" \
    --apply 2>&1 | sed -u 's/^/[pack] /'
[ -f "$EXP_STORE/tx/index.json" ] \
    || echo "[pack] WARNING: no $EXP_STORE/tx -- Figures 3 and 4 will lack transmissions" >&2
[ -f "$EXP_STORE/runs/index.json" ] \
    || echo "[pack] WARNING: no $EXP_STORE/runs -- Figure 2 and the Clustering tab will be empty" >&2
[ -f "$EXP_ROOT/fig1_model/index.json" ] \
    || echo "[pack] WARNING: no $EXP_ROOT/fig1_model -- Figure 1 will have no model series without the simulation output" >&2
python -I figures_data_processing/layout.py pack --base "$STORE" --stamp "$STAMP" --exp-name "$EXP_NAME" \
    ${DEST:+--dest "$DEST"} --note "builds=$HAVE of $WANT finished (sweep.py done(), not a directory count)" \
    --note "panels=$WARMED" \
    --note "dirty=$(git status --porcelain -- "${CLOSURE[@]}" | wc -l) of the ${#CLOSURE[@]} files in the record kinds' closures and the ledger"
