#!/bin/bash
#SBATCH --job-name=fig2_precompute
#SBATCH --array=0-17
#SBATCH --time=12:00:00
#SBATCH --mem=48G
#SBATCH --cpus-per-task=4
#SBATCH --partition=main
#SBATCH --qos=standard
#SBATCH --output=Data/logs/precompute/%A_%a.log
#SBATCH --error=Data/logs/precompute/%A_%a.err

# ============================================================================
# slurm_precompute.sh -- the figure-2 clade-build grid, one (k, m_T) group
# of builds per array task.
#
# Why this is an HPC job and not a local one. Rule B designation makes m_T part
# of the clade definition: a lineage founds a clade only if its subtree carries
# at least m_T of the run's own transmission events, so moving m_T moves the
# PARTITION and cannot be applied over an existing build. The grid therefore
# gains m_T as an axis:
#
#     3 k  x  6 m_T  x  4 smoothing windows  x  2 prominences  =  144 builds
# (m_T = 0 left the grid in v2.7.24)
#
# Clustering depends only on (k, m_T); the window and prominence only change
# the episodes. So one task is one (k, m_T) GROUP: it reads and clusters each
# run once and writes the group's 8 builds (win x prom). 18 tasks, not 144.
#
# The grid is NOT restated here. `sweep.py --groups` prints the groups and
# `sweep.py --group N` runs group N, so the axes live in one place and the
# array index is the contract between them. Check before submitting:
#
#     python -I figures_data_processing/sweep.py --groups | wc -l    # must equal 18
#
# Usage, from the REPO ROOT:
#
#     mkdir -p Data/logs/precompute
#     sbatch figures_data_processing/slurm_precompute.sh                      # all 18
#     sbatch --array=0-5 figures_data_processing/slurm_precompute.sh          # one k block
#     sbatch figures_data_processing/slurm_precompute.sh /scratch/$USER/cache # another out dir
#     STAMP=3 sbatch figures_data_processing/slurm_precompute.sh            # another experiment
#
# --time: one task is about one build of reading and clustering plus 7 more
# builds of episode detection (on a tiny fixture a group cost 1.15x a build);
# 12 h: at N=10000 (run #20261211-1730) 3 of 21 tasks passed 3 h. Or run
# `run_precompute.sh --calibrate`.
#
# A task runs only the builds of its group that are not finished (current code
# hash, full run count), so a resubmission after a partial failure is cheap.
# `run_precompute.sh --resubmit` submits an array of just the groups holding an
# unfinished build. A task that dies writes
# Data/logs/precompute/failed/group_<IDX>.txt naming itself, its group and its
# log, so the cause is findable without reading 21 logs.
#
# What it needs: the run output for the experiment (Data/impact_long_shedders_#1
# by default) readable from the compute node, and the `simplicity` conda env.
#
# STAMP/EXP_NAME are FORWARDED to sweep.py, which forwards them to
# compute.py. They used to be read and printed here and nowhere else: sweep.py
# had no --stamp, so compute.py took its own default of 1 and the line above
# was a claim about a build that read experiment 1. Because
# compute.params_key holds no experiment identity, each experiment also gets
# its own store ($STORE/exp_<name>_<num>/cache); $1 still overrides, and
# sweep.py refuses an out directory belonging to a different experiment.
#
# Disk, measured per build extrapolated to 250 runs: m_T=0 is 52 MB (that value
# is divergence alone), 0.005 is 6.9 MB, 0.05 is 3.9 MB, 1.0 is 1.7 MB. The
# whole grid is about 2.9 GB -- the low values dominate.
#
# No 'set -u': conda's activate.d hooks are not nounset-safe.
# ============================================================================
set -eo pipefail

# sbatch runs this from the node spool dir, so SLURM_SUBMIT_DIR is the repo
# root; BASH_SOURCE is the right answer for a hand run.
ROOT="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"

OUT="${1:-}"
SEEDS="${SEEDS:-50}"
STAMP="${STAMP:-1}"
EXP_NAME="${EXP_NAME:-}"
STORE="${STORE:-$ROOT/Data/figures}"
PROCS="${SLURM_CPUS_PER_TASK:-2}"
IDX="${SLURM_ARRAY_TASK_ID:-0}"

LOGS="Data/logs/precompute"
TIMES="$LOGS/timings"
FAILED="$LOGS/failed"
STEM="${SLURM_ARRAY_JOB_ID:-local}_${IDX}"
mkdir -p "$TIMES" "$FAILED"

# One file per task, never a shared append: 21 tasks appending to one file is
# a race. A task that dies leaves $FAILED/group_<IDX>.txt naming itself and its
# log. A rerun clears it first. group_ keeps these apart from the files of the
# one-build-per-task array before v2.6.10.
rm -f "$FAILED/group_${IDX}.txt"
trap 'rc=$?; [ "$rc" -eq 0 ] || {
        echo "group   $IDX"
        echo "rc      $rc"
        echo "job     $STEM"
        echo "host    $(hostname -s)"
        echo "when    $(date -Is)"
        echo "params  ${PARAMS:-unread}"
        echo "out     $OUT"
        st=$(python -I figures_data_processing/sweep.py --status --out "$OUT" \
             --seeds "$SEEDS" --stamp "$STAMP" \
             ${EXP_NAME:+--exp-name "$EXP_NAME"} 2>/dev/null \
             | awk -v g="$IDX" "\$(NF-1)==\"group\" && \$NF==g {print \$2}" \
             | sort | uniq -c | awk "{printf \"%s%s x%s\", s, \$2, \$1; s=\", \"}" || true)
        echo "state   ${st:-every build of the group done}"
        echo "log     $LOGS/${STEM}.log"
        echo "err     $LOGS/${STEM}.err"
      } > "$FAILED/group_${IDX}.txt"' EXIT

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate simplicity

# The out directory, resolved the same way run_precompute.sh and pack_cache.sh
# resolve it -- `sweep.py --print-paths`, needing the env above. $1 wins.
PATHS=$(python -I figures_data_processing/sweep.py --print-paths --store "$STORE" \
        --stamp "$STAMP" ${EXP_NAME:+--exp-name "$EXP_NAME"})
read -r EXP_NAME STAMP _REL _STORE CACHE _ROOT <<<"$PATHS"
OUT="${OUT:-$CACHE}"

mkdir -p "$OUT"

PARAMS=$(python -I figures_data_processing/sweep.py --groups | sed -n "$((IDX + 1))p" \
    | awk '{print "k="$1" m_T="$2", every win x prom"}')

echo "fig2 precompute: group $IDX -> $OUT"
echo "  seeds=$SEEDS procs=$PROCS"
echo "  experiment $EXP_NAME #$STAMP  (forwarded to compute.py)"
echo "  $PARAMS"
date

T0=$SECONDS
python -I figures_data_processing/sweep.py \
    --group "$IDX" \
    --out "$OUT" \
    --procs "$PROCS" \
    --seeds "$SEEDS" \
    --stamp "$STAMP" \
    --exp-name "$EXP_NAME"
ELAPSED=$(( SECONDS - T0 ))

# The point of this record is to replace a guessed rate with a measured one.
# run_precompute.sh averages the group_*.txt files.
printf '%s %s %s %s\n' "$IDX" "$ELAPSED" "$PROCS" "$(hostname -s)" \
    > "$TIMES/group_${IDX}.txt"

echo "fig2 precompute: group $IDX done in ${ELAPSED}s on $PROCS cpus"
date
