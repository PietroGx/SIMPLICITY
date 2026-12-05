#!/bin/bash
#SBATCH --job-name=refresh_runs
#SBATCH --time=01:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4
#SBATCH --partition=main
#SBATCH --output=Data/logs/precompute/refresh_runs_%j.log
#SBATCH --error=Data/logs/precompute/refresh_runs_%j.err
# ============================================================================
# slurm_refresh_runs.sh -- re-export ONLY runs/ (export_clade_explorer.py) for
# an experiment whose raw output is still in Data/, into the store the repack
# packs from: Data/figures/<name>_<stamp>/exploration/runs (sweep.py
# --print-paths, as slurm_runs.sh and pack_cache.sh resolve it). For runs
# exported before v2.6.42, which lack `sib_rank`. Run it BEFORE
# scripts/repack_run.sh, which may delete Data/. From the repo root:
#
#     bash figures_data_processing/slurm_refresh_runs.sh --stamp 20261204-2136
#     bash figures_data_processing/slurm_refresh_runs.sh --stamp <BIG stamp>
#
# On the login node it only checks that the run's directory is in Data/ and
# submits itself (sized as stage 2's runs job, slurm_runs.sh: 1 h, 16G, 4 cpu;
# sbatch's input environment overrides, e.g. SBATCH_TIMELIMIT=03:00:00). --qos
# from $SIMPLICITY_SLURM_QOS, else $SBATCH_QOS (start_simplicity_session.sh
# exports SBATCH_QOS=standard). Seeds: the run's recorded
# seeds.exp, else 50; SEEDS=N overrides. The job exports into runs.refresh/
# and swaps it in only if every seed exported; otherwise runs/ is untouched.
# ============================================================================
set -eo pipefail
if [ -n "$SLURM_JOB_ID" ]; then REPO="${SIMPLICITY_REPO:-$SLURM_SUBMIT_DIR}"
else REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"; fi
cd "$REPO"

STAMP=""
while [ $# -gt 0 ]; do
    case "$1" in
        --stamp) STAMP="$2"; shift ;;
        -h|--help) sed -n '10,26p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
        *) echo "[refresh] unknown argument: $1" >&2; exit 2 ;;
    esac
    shift
done
[ -n "$STAMP" ] || { echo "usage: bash figures_data_processing/slurm_refresh_runs.sh --stamp S" >&2; exit 2; }

RUN="Data/impact_long_shedders_#$STAMP"
if [ ! -d "$RUN/04_Output" ] || [ -z "$(ls -A "$RUN/04_Output" 2>/dev/null)" ]; then
    echo "[refresh] REFUSING: no raw run output at $REPO/$RUN/04_Output." >&2
    echo "[refresh] runs/ is exported from the raw output; restore it first:" >&2
    echo "[refresh]     bash scripts/restore_run.sh Data_Export/impact_long_shedders_#$STAMP experiment" >&2
    exit 1
fi

if [ -z "$SLURM_JOB_ID" ]; then
    command -v sbatch >/dev/null 2>&1 || { echo "[refresh] no sbatch here: this script only submits" >&2; exit 1; }
    mkdir -p Data/logs/precompute
    Q="${SIMPLICITY_SLURM_QOS:-${SBATCH_QOS:-}}"
    QOS=(); [ -n "$Q" ] && QOS=(--qos="$Q")
    JOB=$(SIMPLICITY_REPO="$REPO" sbatch "${QOS[@]}" --parsable --chdir="$REPO" \
          "$REPO/figures_data_processing/slurm_refresh_runs.sh" --stamp "$STAMP")
    echo "[refresh] submitted job ${JOB%%;*}: log Data/logs/precompute/refresh_runs_${JOB%%;*}.log"
    exit 0
fi

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate simplicity

PATHS=$(python -I figures_data_processing/sweep.py --print-paths --store "$REPO/Data/figures" --stamp "$STAMP" | tail -n 1)
read -r EXP_NAME STAMP _REL EXP_STORE _CACHE _ROOT <<<"$PATHS"
SEEDS="${SEEDS:-$(python -I - "$STAMP" <<'PY'
import json, os, sys
sys.path[:0] = [os.path.join(os.getcwd(), "scripts", "experiments_pipeline"), os.getcwd()]
import impact_long_shedders_config as cfg
try:
    print(json.load(open(os.path.join(cfg.setup_dir(sys.argv[1]), "experiment_settings.json")))["seeds"]["exp"])
except (OSError, ValueError, KeyError):
    print(50)
PY
)}"
OUT="$EXP_STORE/runs.refresh"
trap 'rm -rf "$OUT"' EXIT TERM
echo "refresh runs: $EXP_NAME #$STAMP, $SEEDS seeds -> $EXP_STORE/runs"
rm -rf "$OUT"
python -I figures_data_processing/export_clade_explorer.py --stamp "$STAMP" \
    --exp-name "$EXP_NAME" --seeds "$SEEDS" \
    --procs "${SLURM_CPUS_PER_TASK:-4}" --out "$OUT" || {
    rc=$?
    rm -rf "$OUT"
    echo "refresh runs: FAILED (exit $rc), $EXP_STORE/runs left as it was; failed seeds above as [export][warn]" >&2
    exit "$rc"
}
rm -rf "$EXP_STORE/runs.old"
[ -d "$EXP_STORE/runs" ] && mv "$EXP_STORE/runs" "$EXP_STORE/runs.old"
mv "$OUT" "$EXP_STORE/runs"
rm -rf "$EXP_STORE/runs.old"
echo "refresh runs: done, $(ls "$EXP_STORE/runs" | wc -l) files in $EXP_STORE/runs"
