#!/usr/bin/env bash
# ============================================================================
# run_precompute.sh -- one command for the whole clade-build grid: check, ask,
# submit, pack.
#
# Runs on the LOGIN node. It submits eight jobs and returns:
#
#   1. the array, one task per (k, m_T) group of builds: each run is clustered
#      once and the group's 8 builds written from it (figures_data_processing/slurm_precompute.sh)
#   2. the transmission table panel 2 reads, alongside 1 -- it needs only the
#      run output (figures_data_processing/slurm_tx.sh)
#   2b. the per-seed export runs/, alongside 1 (figures_data_processing/slurm_runs.sh)
#   2c. Figure 1's model frames fig1_model/, alongside 1
#      (figures_data_processing/slurm_fig1_model.sh). Figure 1 itself (fig1/) is not built
#      here: it reads patient data that is not on the cluster, and the studio
#      builds it locally from fig1_model/ when its tab is opened
#   2d. explore (slurm_explore.sh, ten tasks), afterany on 2 and 2b: it reads
#      tx/ and runs/index.json, which those two rewrite; then explore_panel,
#      afterany on it
#   3. the warm array, WARM_SHARDS tasks (default 32, --warm-shards N) that
#      memoise every panel answer, afterany on 1, 2, 2b and explore_panel
#      (figures_data_processing/slurm_warm.sh)
#   4. a pack job, afterany on 3, 2b and 2c (--no-pack: none), which archives the experiment into
#      Data_Export/<name>_#<stamp>/figures/, the run export's figures folder
#      (figures_data_processing/pack_cache.sh, layout.py pack). Its own warm pass then
#      reads from disk and computes only what a failed shard left.
#      --warm-shards 0 skips 3 and leaves the warming to the pack job alone.
#
# pack_cache.sh still refuses a partial grid, so a partial grid cannot quietly
# become a file you download. The dependency is afterany, not afterok, because
# afterok CANCELLED the pack job whenever a task failed and nothing said so:
# the only symptom was an archive that never appeared. Under afterany the pack
# job runs, refuses, and prints which grid indices are missing.
#
# Before submitting it runs the checks that are cheap on a login node and
# expensive to get wrong 144 builds in, then shows what it found and asks. The
# clade-rule check is the one that matters: if the clade definition is broken,
# every build in the grid is wrong in the same way and nothing downstream will
# say so.
#
# Usage, from the repo root:
#     bash figures_data_processing/run_precompute.sh                # check, ask, submit
#     bash figures_data_processing/run_precompute.sh --yes           # no prompt
#     bash figures_data_processing/run_precompute.sh --limit 24      # at most 24 at once
#     bash figures_data_processing/run_precompute.sh --check-only     # checks, submit nothing
#     bash figures_data_processing/run_precompute.sh --calibrate      # time ONE group, then stop
#     bash figures_data_processing/run_precompute.sh --resubmit        # only groups with unfinished builds
#     bash figures_data_processing/run_precompute.sh --warm-shards 32  # warm on 32 tasks
#     bash figures_data_processing/run_precompute.sh --no-pack        # no pack job
#     bash figures_data_processing/run_precompute.sh --dry-run        # print the sbatch chain
#     STAMP=3 bash figures_data_processing/run_precompute.sh         # another experiment
#     bash figures_data_processing/run_precompute.sh --slurm-qos standard
#     bash figures_data_processing/run_precompute.sh --explore-time 06:00:00 --panel-time 12:00:00
#
# --explore-time T (default $EXPLORE_TIME, else 12:00:00) is the time limit of
# each of the ten explore tasks (slurm_explore.sh), which cluster every run at
# every (k, m_T): on BIG (#20261204-2137, N=10000, T=1825, 50 seeds) they took
# 42-104 min. --panel-time T (default $PANEL_TIME, else 12:00:00) is the
# explore_panel job's, which reads those memos back on 4 processes and then
# measures the Figure 5 panels one after another: about 30 s a panel on BIG
# with the memos on disk, 131 panels. A run whose memos are missing is
# clustered again (about 20 s a run on BIG); a memo that cannot be written
# (disk full) fails the task instead of passing silently.
#
# --slurm-qos Q (default $SIMPLICITY_SLURM_QOS, else $SBATCH_QOS) passes --qos=Q
# to every sbatch here and in pack_cache.sh; none set passes none. Curta's
# job_submit.lua refuses a job without --qos on its command line.
#
# STAMP/EXP_NAME (or --stamp/--exp-name) pick the run output the builds
# read, and reach compute.py through sweep.py. They used to be printed and
# gated on but never forwarded, so STAMP=3 checked experiment 3 and built
# experiment 1. Since compute.params_key holds no experiment identity, each
# experiment gets its OWN STORE -- $STORE/<name>_<stamp>/exploration/cache,
# see figures_data_processing/layout.py -- and
# sweep.py refuses an --out belonging to another experiment. The resolution is
# `sweep.py --print-paths`, in one place, and the gate/build agreement is
# printed rather than assumed.
#
# --resubmit submits an array covering just the groups that sweep.py
# --missing-groups reports as holding a build not done; each task then runs only
# its unfinished builds. Slurm takes an explicit index list
# but not an unbounded one, so the list is cut into arrays of at most
# RESUBMIT_CHUNK (default 100, or --chunk N) indices and the pack job depends
# on all of them with afterany. Note --limit throttles EACH array, so with 3
# chunks and --limit 24 the ceiling is 72 tasks at once, not 24.
#
# --dry-run runs the checks, then prints each sbatch with its resources and
# dependencies instead of submitting; `sbatch` is shadowed so nothing can
# reach Slurm. A failed check does not stop it.
#
# --calibrate submits a single task (one group, 8 builds), waits for it, and
# reports what a task actually costs on THIS cluster. Until it has been run the
# cost line is an assumption: the one-build-per-task array was timed at 6 min a
# build at --procs 2 on a developer box, which is the wrong machine with the
# wrong core count. Run it once before committing to 18.
#     STAMP=3 SEEDS=50 bash figures_data_processing/run_precompute.sh
#
# The env: this activates `simplicity` itself. scripts/launchers/start_simplicity_session.sh
# is the interactive way in (tmux + env + SBATCH_QOS) and cannot be called from
# here -- it ends in `exec tmux attach`, which would replace this process.
#
# No 'set -u': conda's activate.d hooks are not nounset-safe.
# ============================================================================
set -eo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

YES=0
LIMIT=""
CHECK_ONLY=0
CALIBRATE=0
CAL_IDX=0
RESUBMIT=0
CHUNK="${RESUBMIT_CHUNK:-100}"
TIMES="Data/logs/precompute/timings"   # group_<IDX>.txt, one per task
STAMP="${STAMP:-1}"
EXP_NAME="${EXP_NAME:-}"
SEEDS="${SEEDS:-50}"
STORE="${STORE:-$ROOT/Data/figures}"
WARM_SHARDS="${WARM_SHARDS:-32}"
EXPLORE_TIME="${EXPLORE_TIME:-12:00:00}"
PANEL_TIME="${PANEL_TIME:-12:00:00}"
PACK=1
DRY_RUN=0
SIMPLICITY_SLURM_QOS="${SIMPLICITY_SLURM_QOS:-${SBATCH_QOS:-}}"

while [ $# -gt 0 ]; do
    case "$1" in
        --yes|-y)     YES=1 ;;
        --limit)      LIMIT="$2"; shift ;;
        --check-only) CHECK_ONLY=1 ;;
        --calibrate)  CALIBRATE=1 ;;
        --calibrate-index) CAL_IDX="$2"; shift ;;
        --resubmit)   RESUBMIT=1 ;;
        --chunk)      CHUNK="$2"; shift ;;
        --stamp)    STAMP="$2"; shift ;;
        --exp-name)   EXP_NAME="$2"; shift ;;
        --seeds)      SEEDS="$2"; shift ;;
        --warm-shards) WARM_SHARDS="$2"; shift ;;
        --explore-time) EXPLORE_TIME="$2"; shift ;;
        --panel-time) PANEL_TIME="$2"; shift ;;
        --no-fig1)    ;;   # Figure 1 left this chain in v2.5.27; fig1_model/ joined it in v2.6.17
        --no-pack)    PACK=0 ;;
        --dry-run)    DRY_RUN=1; YES=1 ;;
        --slurm-qos)  SIMPLICITY_SLURM_QOS="$2"; shift ;;
        *) echo "unknown argument: $1" >&2; exit 2 ;;
    esac
    shift
done
case "$WARM_SHARDS" in
    ''|*[!0-9]*) echo "--warm-shards wants a whole number, got '$WARM_SHARDS'" >&2; exit 2 ;;
esac
for t in "$EXPLORE_TIME" "$PANEL_TIME"; do
    case "$t" in
        ''|*[!0-9:-]*) echo "--explore-time/--panel-time want a Slurm time (e.g. 04:00:00), got '$t'" >&2; exit 2 ;;
    esac
done

export SIMPLICITY_SLURM_QOS
QOS=(); [ -n "$SIMPLICITY_SLURM_QOS" ] && QOS=(--qos="$SIMPLICITY_SLURM_QOS")

# shadowed, not just skipped: no path below can submit under --dry-run
[ "$DRY_RUN" -eq 1 ] && sbatch() { echo "[dry-run] sbatch blocked" >&2; exit 9; }

if [ "${CONDA_DEFAULT_ENV:-}" != "simplicity" ]; then
    echo "[env] activating the simplicity env"
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate simplicity
fi

echo
echo "================================================================"
echo " fig2 clade-build grid -- checks"
echo "================================================================"

fail=0
note() { printf "  %-54s %s\n" "$1" "$2"; }
bad()  { printf "  %-54s %s\n" "$1" "$2"; fail=1; }

# --- which experiment, and where its grid goes ---------------------------
# One implementation of the cache location, shared with slurm_precompute.sh
# and pack_cache.sh. EXP_NAME unset means sweep.py's default.
PATHS=$(python -I figures_data_processing/sweep.py --print-paths --store "$STORE" \
        --stamp "$STAMP" ${EXP_NAME:+--exp-name "$EXP_NAME"})
read -r EXP_NAME STAMP EXP_REL EXP_STORE CACHE EXP_ROOT <<<"$PATHS"
note "experiment to build" "$EXP_NAME #$STAMP"
note "cache directory" "$CACHE"
[ -d "$ROOT/Data/figures_studio" ] && bad "old store Data/figures_studio" \
    "still there -- mv Data/figures_studio/* Data/figures/ && rmdir Data/figures_studio"
ls -d "$STORE"/exp_* "$STORE/cache" >/dev/null 2>&1 && bad "pre-v2.5.21 layout in $STORE" \
    "python -I figures_data_processing/layout.py migrate --apply"

# --- the grid, and the hash the builds will carry ------------------------
WANT=$(python -I figures_data_processing/sweep.py --list | wc -l)
NGROUPS=$(python -I figures_data_processing/sweep.py --groups | wc -l)
[ "$WANT" -gt 0 ] && [ "$NGROUPS" -gt 0 ] \
    && note "grid size" "$WANT builds in $NGROUPS (k, m_T) groups, one task each" \
    || bad  "grid size" "sweep.py --list or --groups printed nothing"

HASH=$(python - <<'PY'
import sys
sys.path.insert(0, "figures_data_processing")
import compute
print(compute.code_hash())
PY
)
note "build hash" "$HASH"

# Every saved record is keyed by its record kind's version from the ledger
# (versions.json). An unledgered digest would key every record of its kind as
# dev-<digest>, which no other checkout reproduces: refused here. The files in
# any kind's closure (versions.py files) and the ledger must also be tracked
# and clean, or the cluster's records come from code nobody can check out.
# "unmodified" is not enough: an UNTRACKED file is not in the repo at all, and
# git status says nothing about ignored files.
if VCHECK=$(python -I figures_data_processing/versions.py check 2>&1); then
    note "record kinds (versions.py check)" "$(printf '%s\n' "$VCHECK" | tail -1 | sed 's/^\[versions\] //')"
else
    bad "record kinds (versions.py check)" "UNLEDGERED -- records would key as dev-<digest>"
    printf '%s\n' "$VCHECK" | sed 's/^/      /'
fi
CLOSURE=()
if FILES=$(python -I figures_data_processing/versions.py files); then
    mapfile -t CLOSURE <<<"$FILES"
fi
CLOSURE+=(figures_data_processing/versions.json)
UNTRACKED=()
for f in "${CLOSURE[@]}"; do
    git ls-files --error-unmatch "$f" >/dev/null 2>&1 || UNTRACKED+=("$f")
done
DIRTY=$(git status --porcelain -- "${CLOSURE[@]}" | wc -l)
if [ "${#CLOSURE[@]}" -lt 2 ]; then
    bad "files in the record kinds' closures" "versions.py files printed nothing"
elif [ "${#UNTRACKED[@]}" -gt 0 ]; then
    bad "files in the record kinds' closures" "${#UNTRACKED[@]} NOT IN THE REPO"
    for f in "${UNTRACKED[@]}"; do echo "      untracked: $f"; done
elif [ "$DIRTY" -ne 0 ]; then
    bad "files in the record kinds' closures" "$DIRTY MODIFIED -- not reproducible from the repo"
    git status --short -- "${CLOSURE[@]}" | sed 's/^/      /'
else
    note "files in the record kinds' closures" "${#CLOSURE[@]}, tracked and clean at $(git rev-parse --short HEAD)"
fi

# --- is the run output there, and complete? -----------------------------
# It must be the experiment the array will BUILD, not merely the one printed:
# the gate reports the identity it resolved and the note below sets it beside
# the build's. It prints that line FIRST, so a gate that then dies on
# unreadable output still says what it was looking at.
GATE=$(python - "$STAMP" "$SEEDS" "$EXP_NAME" <<'PY'
import sys, os
sys.path.insert(0, "figures_data_processing")
import compute
import simplicity.dir_manager as dm
stamp, seeds, exp_name = sys.argv[1], int(sys.argv[2]), sys.argv[3]
print(f"gate-exp {exp_name} {stamp}")
try:
    present, _ = compute.resolve_scenarios(exp_name, stamp,
                                           required=compute.SCEN_ORDER)
except Exception as exc:
    print(f"  {'run output':54} UNREADABLE: {exc}")
    raise SystemExit(1)
missing = [s for s in compute.SCEN_ORDER if s not in present]
if missing:
    print(f"  {'run output':54} MISSING {missing}")
    raise SystemExit(1)
# compute.py builds from the first `seeds` seed directories, finished or not;
# an unfinished one (no final_time.csv: killed, or a save that raised) fails
# its read and leaves every build short-runs.
import simplicity.output_manager as om
short, unfinished = [], []
for sc in compute.SCEN_ORDER:
    dirs = dm.get_seeded_simulation_output_dirs(
        compute.one_sod(exp_name, sc, stamp))[:seeds]
    bad = []
    for d in dirs:
        try:
            om.read_final_time(d)
        except Exception:
            bad.append(d)
    unfinished += bad
    if len(dirs) - len(bad) < seeds:
        short.append(f"{sc}={len(dirs) - len(bad)}")
print(f"  {'run output':54} 5/5 scenarios, "
      + ("all >= %d finished seeds" % seeds if not short else "SHORT: " + ", ".join(short)))
for d in unfinished:
    print(f"      unfinished (no readable final_time.csv): {d}")
if unfinished:
    print("      compute.py reads them, so every build would come out short: finish them, or lower --seeds.")
raise SystemExit(1 if short else 0)
PY
) || fail=1
printf '%s\n' "$GATE" | grep -v '^gate-exp ' || true
read -r GATE_NAME GATE_NUM \
    <<<"$(printf '%s\n' "$GATE" | sed -n 's/^gate-exp //p')" || true
if [ "$GATE_NAME" = "$EXP_NAME" ] && [ "$GATE_NUM" = "$STAMP" ]; then
    note "experiment, gate == build" "$GATE_NAME #$GATE_NUM  ->  $CACHE"
else
    bad "experiment, gate vs build" \
        "gate ${GATE_NAME:-?} #${GATE_NUM:-?} != build $EXP_NAME #$STAMP"
fi

# --- changes staged for the next rebuild ---------------------------------
# a pending_*.patch still applying cleanly has not been applied: building
# without it would cost a whole grid to redo
for pp in figures_data_processing/pending_*.patch; do
    [ -e "$pp" ] || continue
    if git apply --check -p1 "$pp" 2>/dev/null; then
        bad "staged change $(basename "$pp")" "NOT applied: git apply -p1 $pp"
    else
        note "staged change $(basename "$pp")" "applied (or no longer applies: check, then delete it)"
    fi
done

# --- the clade rules themselves -----------------------------------------
if python -I tests/check_clustering_module.py --stamp "$STAMP" ${EXP_NAME:+--exp-name "$EXP_NAME"} > /tmp/fig2_clade_check.$$ 2>&1; then
    note "clade rules (check_clustering_module.py)" "$(tail -1 /tmp/fig2_clade_check.$$)"
else
    bad "clade rules (check_clustering_module.py)" "$(tail -1 /tmp/fig2_clade_check.$$)"
    sed 's/^/      /' /tmp/fig2_clade_check.$$ | grep FAIL | head -5
fi
rm -f /tmp/fig2_clade_check.$$

# --- how long a task actually takes, if anything has measured it --------
# Only group_*.txt: the files without the prefix timed one build per task.
RATE_MIN=8
RATE_SRC="assumed, scaled from the one-build tasks -- run --calibrate"
if compgen -G "$TIMES/group_*.txt" >/dev/null; then
    read -r RATE_MIN NTIME <<<"$(cat "$TIMES"/group_*.txt 2>/dev/null | awk \
        '{s+=$2; n++} END {if (n) printf "%.1f %d", s/n/60, n; else printf "8 0"}')"
    [ "${NTIME:-0}" -gt 0 ] && RATE_SRC="measured on $NTIME task(s) here"
fi
note "minutes per task (8 builds)" "$RATE_MIN  ($RATE_SRC)"

# --- what is left to build, and what it costs ---------------------------
# sweep.py --missing is the same done() test the array and pack_cache.sh use,
# so all three agree on what a finished build is. Captured whole, then read --
# NOT piped into `head`. `head` closes the pipe after one line, sweep.py dies
# on SIGPIPE, pipefail turns that into a failed pipeline and `set -e` exits the
# script silently, AFTER every check has printed green. It won that race on one
# box and lost it on the cluster.
MISS=$(python -I figures_data_processing/sweep.py --missing \
       --out "$CACHE" --seeds "$SEEDS" \
       --stamp "$STAMP" --exp-name "$EXP_NAME") || MISS="__err__"
MISSG=$(python -I figures_data_processing/sweep.py --missing-groups \
       --out "$CACHE" --seeds "$SEEDS" \
       --stamp "$STAMP" --exp-name "$EXP_NAME") || MISS="__err__"
if [ "$MISS" = "__err__" ]; then
    bad "builds still to run" "could not read sweep.py --missing"
    TODO=0
    TODOG=0
    MISS=""
    MISSG=""
else
    TODO=$(printf '%s' "$MISS" | grep -c . || true)
    TODOG=$(printf '%s' "$MISSG" | grep -c . || true)
    note "builds still to run" "$TODO of $WANT, in $TODOG of $NGROUPS tasks  (a finished build is skipped)"
    # `|| true`: a new experiment's cache does not exist yet, find exits 1 and
    # pipefail would kill the script after every check had printed green.
    DIRS=$(find "$CACHE" -maxdepth 1 -type d -name "*__${HASH}" 2>/dev/null | wc -l || true)
    note "directories at this hash" "$DIRS  (not the same question as done())"
    COST=$(awk -v t="$TODOG" -v r="$RATE_MIN" 'BEGIN {printf "%.0f", t*r/60}')
    note "rough cost" "${COST}h of task time, about $(( TODO * 8 / 1000 )).$(( TODO * 8 % 1000 / 100 )) GB"
fi
note "archive afterwards" "Data_Export/${EXP_NAME}_#${STAMP}/figures/, one tar.gz per section, parts of <= 1 GB"

echo
if [ "$fail" -ne 0 ] && [ "$DRY_RUN" -eq 1 ]; then
    echo "  One or more checks FAILED. --dry-run: printing the chain anyway."
elif [ "$fail" -ne 0 ]; then
    echo "  One or more checks FAILED. Nothing submitted."
    echo "  Fix the above, or re-run with --check-only to re-check."
    exit 1
else
    echo "  All checks passed."
fi

[ "$CHECK_ONLY" -eq 1 ] && { echo "  --check-only: submitting nothing."; exit 0; }

if [ "$CALIBRATE" -eq 1 ] && [ "$DRY_RUN" -eq 1 ]; then
    echo "  --dry-run: would run: sbatch ${QOS[*]} --wait --array=${CAL_IDX}-${CAL_IDX}" \
         "figures_data_processing/slurm_precompute.sh $CACHE"
    exit 0
fi
if [ "$CALIBRATE" -eq 1 ]; then
    mkdir -p Data/logs/precompute
    echo
    echo "  timing ONE task (group $CAL_IDX, its 8 builds). sbatch --wait blocks"
    echo "  until it finishes, including any queue time -- expect minutes."
    rm -f "$TIMES/group_${CAL_IDX}.txt"
    STAMP="$STAMP" EXP_NAME="$EXP_NAME" SEEDS="$SEEDS" \
        sbatch "${QOS[@]}" --wait --array="${CAL_IDX}-${CAL_IDX}" \
        figures_data_processing/slurm_precompute.sh "$CACHE" || true
    if [ ! -f "$TIMES/group_${CAL_IDX}.txt" ]; then
        echo "  no timing was written. Either the task failed -- check"
        echo "  Data/logs/precompute/ -- or that group was already built,"
        echo "  in which case pass --calibrate-index N for one not yet built."
        exit 1
    fi
    read -r _i SECS CPUS HOST < "$TIMES/group_${CAL_IDX}.txt"
    echo
    awk -v s="$SECS" -v c="$CPUS" -v h="$HOST" -v n="$NGROUPS" 'BEGIN {
        printf "  one task (8 builds) took %d s (%.1f min) on %s cpus, node %s\n", s, s/60, c, h
        printf "  the whole grid is therefore about %.1f h of task time, %d tasks\n", n*s/3600, n
        printf "  with all %d at once, about %.1f h of wall clock\n", n, s/3600
    }'
    echo
    echo "  Re-run without --calibrate to submit; the cost line now uses this."
    exit 0
fi

# --- which groups go in, and in how many arrays --------------------------
# One spec per sbatch. The full grid is a range; --resubmit is an explicit list
# cut into chunks, because Slurm takes `--array=12,45,97` but not a list of any
# length. Each chunk is its own array job and the pack job waits on all of them.
SPECS=()
if [ "$RESUBMIT" -eq 1 ]; then
    n=0; cur=""
    for i in $MISSG; do
        cur="${cur:+$cur,}$i"; n=$(( n + 1 ))
        [ "$n" -ge "$CHUNK" ] && { SPECS+=("$cur"); cur=""; n=0; }
    done
    [ -n "$cur" ] && SPECS+=("$cur")
    echo
    if [ "${#SPECS[@]}" -eq 0 ]; then
        echo "  --resubmit: nothing is missing. Submitting tx, runs, explore, warm and pack only."
    else
        echo "  --resubmit: $TODO missing build(s) in $TODOG group(s)," \
             "${#SPECS[@]} array(s) of at most $CHUNK"
        printf '  groups:    %s\n' "$(printf '%s' "$MISSG" | tr '\n' ' ')"
    fi
else
    SPECS=("0-$(( NGROUPS - 1 ))")
fi

PKTXT=" and the packing job"
[ "$PACK" -eq 1 ] || PKTXT=", no packing (--no-pack)"
if [ "$YES" -ne 1 ]; then
    echo
    read -r -p "Submit ${#SPECS[@]} array job(s) covering $TODO builds in $TODOG tasks, the transmission table, the per-seed export, Figure 1's model frames, $WARM_SHARDS warm task(s)$PKTXT? [y/N] " reply
    case "$reply" in
        y|Y|yes|YES) ;;
        *) echo "  Nothing submitted."; exit 0 ;;
    esac
fi

export STORE SEEDS STAMP EXP_NAME
# sub NAME ARGS...: sbatch --parsable ARGS, printing the job id. Under --dry-run
# it prints the command and the script's #SBATCH resources and returns <NAME>.
sub() {
    local name="$1" a sh=""
    shift
    if [ "$DRY_RUN" -eq 1 ]; then
        for a in "$@"; do case "$a" in *.sh) sh="$a" ;; esac; done
        echo "  [dry-run] <$name> = sbatch ${QOS[*]} --parsable $*" >&2
        echo "  [dry-run]     $(grep -oE '^#SBATCH --(time|mem|cpus-per-task)=[^ ]+' "$sh" \
             | sed 's/^#SBATCH --//' | paste -sd' ' -)" >&2
        echo "<$name>"
        return 0
    fi
    sbatch "${QOS[@]}" --parsable "$@"
}

if [ "$DRY_RUN" -eq 1 ]; then
    echo
    echo "  [dry-run] env STORE=$STORE SEEDS=$SEEDS STAMP=$STAMP EXP_NAME=$EXP_NAME"
else
    mkdir -p Data/logs/precompute
fi

JOBS=()
echo
n=0
for spec in "${SPECS[@]}"; do
    [ -n "$LIMIT" ] && spec="${spec}%${LIMIT}"
    JOB=$(sub "array$n" --array="$spec" figures_data_processing/slurm_precompute.sh "$CACHE")
    n=$(( n + 1 ))
    JOBS+=("$JOB")
    SHOWN="$spec"
    [ "${#spec}" -gt 72 ] && SHOWN="${spec:0:72} ..."
    echo "  array      $JOB   ($SHOWN)"
done

TXJ=$(sub tx figures_data_processing/slurm_tx.sh)
echo "  tx         $TXJ   (transmission table, alongside the grid)"
RUNSJ=$(sub runs figures_data_processing/slurm_runs.sh)
echo "  runs       $RUNSJ   (per-seed export for Figure 2 and the Clustering tab, alongside the grid)"
# the Sweep tab's and Figure 5's live detection: daily records and anchors
# per run at every (k, m_T) of the grid (S2), then the Figure 5 panels at each
# pair and at S3's levels (warm_explore.py). After tx and runs: it reads their
# index files, which they rewrite (v2.6.51)
EXJ=$(sub explore --dependency="afterany:$TXJ:$RUNSJ" --time="$EXPLORE_TIME" \
      --export=ALL,PAIRS=all figures_data_processing/slurm_explore.sh)
EXPJ=$(sub explore_panel --dependency="afterany:$EXJ" --array=0-0 --time="$PANEL_TIME" \
       --export=ALL,PAIRS=all,PANEL_ONLY=1 figures_data_processing/slurm_explore.sh)
echo "  explore    $EXJ / $EXPJ   (afterany on tx and runs: detection inputs at every (k, m_T), $EXPLORE_TIME a task; then the Figure 5 panels, $PANEL_TIME)"
JOBS+=("$TXJ" "$RUNSJ" "$EXPJ")
DEP="afterany:$(IFS=:; echo "${JOBS[*]}")"
WARMJ=""
if [ "$WARM_SHARDS" -gt 0 ]; then
    WARMJ=$(sub warm --dependency="$DEP" --array="0-$(( WARM_SHARDS - 1 ))" \
            figures_data_processing/slurm_warm.sh)
    echo "  warm       $WARMJ   ($WARM_SHARDS shards, afterany on the grid, tx, runs and explore)"
    DEP="afterany:$WARMJ:$TXJ:$RUNSJ"
    JOBS+=("$WARMJ")
fi
F1J=$(sub fig1_model figures_data_processing/slurm_fig1_model.sh)
echo "  fig1_model $F1J   (Figure 1's model frames, alongside the grid)"
DEP="$DEP:$F1J"; JOBS+=("$F1J")
PACKJ=""
if [ "$PACK" -eq 1 ]; then
    # after the warm array the pack job's own warm pass only re-reads; at N=10000
    # that re-read was ~10 h (CHANGELOG 2.7.12). The stage 2 check fails on a lost shard.
    PACKJ=$(sub pack --dependency="$DEP" figures_data_processing/pack_cache.sh ${WARMJ:+--no-warm})
    echo "  pack       $PACKJ  (afterany: runs even if tasks fail, and says which)"
fi
echo
if [ "$DRY_RUN" -eq 1 ]; then
    echo "  --dry-run: nothing submitted."
    exit 0
fi
WATCH="$(IFS=,; echo "${JOBS[*]}")${PACKJ:+,$PACKJ}"
echo "  watch:     squeue -j $WATCH"
echo "  logs:      Data/logs/precompute/"
echo "  failures:  Data/logs/precompute/failed/group_<IDX>.txt"
echo "  result:    Data_Export/${EXP_NAME}_#${STAMP}/figures/*_${HASH}_<date>*.tar.gz + .manifest.txt"
echo "  if the grid is short the pack job exits 3 and names the indices;"
echo "  then: bash figures_data_processing/run_precompute.sh --resubmit"
