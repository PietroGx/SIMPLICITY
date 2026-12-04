#!/usr/bin/env bash
# Every NSR range probe a run needs, in one job: the three cal_1 cohorts and
# the single cal_2 sweep.
#
#   bash tests/run_nsr_range_finder.sh                  # all four
#   bash tests/run_nsr_range_finder.sh --base 10        # number them #10..#13
#   (default: a stamp, the minute it was launched, e.g. #20261204-0015;
#    several probes get #<stamp>-1, -2, ...)
#   bash tests/run_nsr_range_finder.sh --only stage1
#   bash tests/run_nsr_range_finder.sh --steps 8 --seeds 20
#   bash tests/run_nsr_range_finder.sh --no-watch       # submit and return
#   bash tests/run_nsr_range_finder.sh --dry-run        # print the probes only
#   bash tests/run_nsr_range_finder.sh --settings scripts/experiments_settings/X.json
#
# Without --auto this is manual calibration: the four probes, each once over
# its group's range in the settings file (cal_1.nsr_long_groups, else
# cal_1.nsr_long). --auto is auto calibration: ONE probe running the
# pipeline's range-finder loops (scripts/experiments_pipeline/nsr_range_finder.py)
# over every cal_1 group, then cal_2, each group on its own range, until
# confirmed or --max-loops (default 3); loop 1 spans --wide-orders (default 3)
# orders of magnitude around the group's settings range. Prints
# cal_1.nsr_long_groups and cal_2.nsr_std ready for the settings file. Both
# modes run at each stage's own population from --settings (default
# $SIMPLICITY_EXPERIMENT_SETTINGS, else the default file); only seeds and sweep
# points are cut. The pipeline's own auto calibration is the settings file's
# auto_calibration.enabled (or the pipeline's --auto).
#
#   bash tests/run_nsr_range_finder.sh --auto --settings scripts/experiments_settings/X.json
#
# Anything after `--` goes to test_nsr_range_finder.py unchanged, e.g. a
# cheap shakedown:  --runner serial --steps 2 --seeds 1 -- --population-size 60
#
# WHY THESE FOUR
#
# cal_1 probes ONE (tau_3_long, R_long) group per run and there are three,
# each over its own range and a DIFFERENT window, so one probe cannot speak
# for the others:
#
#                        tau_3_long   infection   cal_1 sim window
#     SOT                     48.23       63 d             365 d
#     HIV_low/HIV_high        94.23      109 d             365 d
#     edge_case              350.23      365 d            1095 d
#
# Stage 1 measures the INTRA-HOST clock, so its saturation window is one
# infection (tau_3_long + phase_offset), not the simulated window: d =
# mean_osr * infection / 365.25. edge_case's infection is 5.8x SOT's, so it
# reaches the d>0.1 ceiling at roughly a SIXTH of SOT's NSR -- probing only
# SOT would recommend a max already saturated for edge_case.
#
# HIV_low and HIV_high are ONE cohort (same tau, same R_long), so only
# HIV_low is probed. `control` has no long side, so cal_1 has no group for it.
#
# cal_2 is the 0%-long-shedder sweep: one group, one standard rate shared by
# every scenario, nothing scenario-specific to probe.
#
# The sweep bounds are READ FROM THE SETTINGS FILE by the test, not typed
# here, so each probe spans exactly the range a run would currently use and
# the recap answers "is this group's range right?" rather than "is some range
# right?".
#
# Each probe BLOCKS -- the Slurm runner polls its own array to completion --
# so they run one after another inside a single job. This script submits
# itself with sbatch; nothing runs on the login node. A failing probe does not
# stop the rest.
set -uo pipefail

BASE=""
STEPS=6
SEEDS=10
ONLY=""
RUNNER="slurm"
DRY=0
EXTRA=()
WATCH=0
AUTO=0
MAX_LOOPS=3
WIDE_ORDERS=3
SETTINGS=""
[ -t 1 ] && WATCH=1
while [ $# -gt 0 ]; do
    case "$1" in
        --base)     BASE="$2"; shift 2 ;;
        --steps)    STEPS="$2"; shift 2 ;;
        --seeds)    SEEDS="$2"; shift 2 ;;
        --only)     ONLY="$2"; shift 2 ;;
        --runner)   RUNNER="$2"; shift 2 ;;
        --dry-run)  DRY=1; shift ;;
        --auto)     AUTO=1; shift ;;
        --max-loops)   MAX_LOOPS="$2"; shift 2 ;;
        --wide-orders) WIDE_ORDERS="$2"; shift 2 ;;
        --settings) SETTINGS="$2"; shift 2 ;;
        --watch)    WATCH=1; shift ;;
        --no-watch) WATCH=0; shift ;;
        --)         shift; EXTRA=("$@"); break ;;
        *) echo "unknown option: $1" >&2; exit 2 ;;
    esac
done
[ -z "$BASE" ] && BASE="$(date +%Y%m%d-%H%M)"
if [[ ! "$BASE" =~ ^[0-9]+$ && ! "$BASE" =~ ^[0-9]{8}-[0-9]{4}$ ]]; then
    echo "--base takes a test number or a stamp YYYYMMDD-HHMM, got '$BASE'" >&2; exit 2
fi
case "$ONLY" in ""|stage1|stage2) ;;
    *) echo "--only takes stage1 or stage2, got '$ONLY'" >&2; exit 2 ;;
esac

if [ -n "$SETTINGS" ]; then              # before the cd: relative to the caller
    [ -f "$SETTINGS" ] || { echo "no settings file: $SETTINGS" >&2; exit 2; }
    SETTINGS="$(cd "$(dirname "$SETTINGS")" && pwd)/$(basename "$SETTINGS")"
    export SIMPLICITY_EXPERIMENT_SETTINGS="$SETTINGS"
fi
cd "$(dirname "$0")/.." || exit 1      # the repo root; running from tests/
REPO="$PWD"                            # would scatter a stray Data/
. tests/_suite.sh
resolve_python
mkdir -p Data/logs/tests

# --------------------------------------------------------------- submit path
if [ -z "${SLURM_JOB_ID:-}" ] && [ "$RUNNER" = "slurm" ] && [ "$DRY" = "0" ]; then
    if ! command -v sbatch >/dev/null 2>&1; then
        echo "error: no sbatch here. This probe needs a real Slurm controller;" >&2
        echo "       pass --runner serial to run it on this machine instead." >&2
        exit 1
    fi
    STAMP="$(date +%Y%m%d_%H%M%S)"
    OUT="$REPO/Data/logs/tests/nsr_range_${STAMP}_%j.log"
    FORWARD="--base $BASE --steps $STEPS --seeds $SEEDS"
    [ -n "$ONLY" ] && FORWARD="$FORWARD --only $ONLY"
    [ -n "$SETTINGS" ] && FORWARD="$FORWARD --settings '$SETTINGS'"
    [ "$AUTO" = "1" ] && FORWARD="$FORWARD --auto --max-loops $MAX_LOOPS --wide-orders $WIDE_ORDERS"
    # auto calibration blocks loop after loop, each a full Slurm array
    TIME_DEFAULT="12:00:00"; [ "$AUTO" = "1" ] && TIME_DEFAULT="3-00:00:00"
    [ "${#EXTRA[@]}" -gt 0 ] && FORWARD="$FORWARD -- ${EXTRA[*]}"
    resolve_slurm_qos
    JOB=$(sbatch --parsable "${QOS[@]}" \
        --job-name=nsr_range_finder \
        --time="${SIMPLICITY_RANGE_TIME:-$TIME_DEFAULT}" \
        --mem="${SIMPLICITY_RANGE_MEM:-8G}" \
        --cpus-per-task=1 \
        --output="$OUT" --error="$OUT" \
        --wrap "cd '$REPO' && SIMPLICITY_PYTHON='$PY' \
                bash tests/run_nsr_range_finder.sh $FORWARD")
    rc=$?
    if [ "$rc" -ne 0 ] || [ -z "$JOB" ]; then
        echo "error: sbatch refused the job (exit $rc)." >&2
        exit 1
    fi
    LOGFILE="${OUT/\%j/$JOB}"
    echo "submitted as job $JOB"
    echo "log    : $LOGFILE"
    echo "watch  : tail -f $LOGFILE"
    echo "cancel : scancel $JOB"
    if [ "$WATCH" = "1" ]; then
        echo
        echo "waiting for it to start (Ctrl-C stops watching, not the job)..."
        # An empty squeue reply is not proof the job died: squeue fails
        # transiently, and the shared filesystem can lag the log a compute
        # node just wrote. Four tries before believing it, then say what
        # sacct says.
        gone=0
        while [ ! -f "$LOGFILE" ]; do
            if [ -n "$(squeue -j "$JOB" -h -o %T 2>/dev/null)" ]; then
                gone=0
            else
                gone=$((gone + 1))
                if [ "$gone" -ge 4 ]; then
                    echo
                    echo "job $JOB is no longer queued and no log appeared at"
                    echo "  $LOGFILE"
                    command -v sacct >/dev/null 2>&1 && sacct -j "$JOB" \
                        --format=JobID,JobName%20,State,ExitCode,Reason%30,Start,End
                    exit 1
                fi
            fi
            sleep 5
        done
        exec tail -f "$LOGFILE"
    fi
    exit 0
fi

# ------------------------------------------------------------------ run path
# The ranges a run would actually use, straight from the settings file.
RANGES="$("$PY" - <<'PY'
import sys
sys.path[:0] = ['.', 'scripts', 'scripts/experiments_pipeline']
import simplicity.settings_manager as sm
import nsr_range_finder as rf
from impact_long_shedders_config import SETTINGS_PATH
sp = sm.read_standard_parameters_values()
print(f"settings    : {SETTINGS_PATH}")
for stage, key in ((1, 'cal_1'), (2, 'cal_2')):
    for l, r in rf.stage_ranges(stage, sp).items():
        print(f"{key:12s}: {l}: {r['min']:g} .. {r['max']:g}")
PY
)" || { echo "error: could not read the NSR ranges from the settings file." >&2; exit 1; }

# stage|scenario   -- scenario is unused by stage 2 and not passed.
# auto calibration: one probe; stage "both"/1/2, every cal_1 group.
if [ "$AUTO" = "1" ]; then
    AUTO_STAGE=both
    [ "$ONLY" = "stage1" ] && AUTO_STAGE=1
    [ "$ONLY" = "stage2" ] && AUTO_STAGE=2
    PROBES=("$AUTO_STAGE|auto calibration")
else
    PROBES=("1|SOT" "1|HIV_low" "1|edge_case" "2|")
fi

echo "interpreter : $PY"
echo "node        : $(hostname)"
echo "slurm job   : ${SLURM_JOB_ID:-none}"
echo "runner      : $RUNNER"
echo "$RANGES"
echo "grid        : $STEPS sweep points, $SEEDS seeds/sweep point"
if [ "$AUTO" = "1" ]; then
    echo "mode        : auto calibration, up to $MAX_LOOPS loops, loop 1 $WIDE_ORDERS orders of magnitude"
else
    echo "mode        : manual calibration"
fi
echo "started     : $(date -Is)"

OK=(); BAD=(); RECAPS=()
NPROBE=0; NRUN=0
for probe in "${PROBES[@]}"; do
    IFS='|' read -r stage _ <<<"$probe"
    [ "$ONLY" = "stage1" ] && [ "$stage" = "2" ] && continue
    [ "$ONLY" = "stage2" ] && [ "$stage" = "1" ] && continue
    NRUN=$((NRUN + 1))
done
for probe in "${PROBES[@]}"; do
    IFS='|' read -r stage scenario <<<"$probe"
    [ "$ONLY" = "stage1" ] && [ "$stage" = "2" ] && continue
    [ "$ONLY" = "stage2" ] && [ "$stage" = "1" ] && continue

    label="stage $stage${scenario:+ / $scenario}"
    NPROBE=$((NPROBE + 1))
    if [[ "$BASE" =~ ^[0-9]+$ ]]; then N=$((BASE + NPROBE - 1))
    elif [ "$NRUN" -gt 1 ]; then N="$BASE-$NPROBE"
    else N="$BASE"; fi
    if [ "$DRY" = "0" ] && compgen -G "Data/nsr_range_finder_test_*_#$N" >/dev/null; then
        echo "error: Data/nsr_range_finder_test_*_#$N already exists; pass another --base" >&2
        BAD+=("#$N  $label  (name taken)"); continue
    fi
    args=(tests/test_nsr_range_finder.py "$N" --stage "$stage"
          --runner "$RUNNER" --steps "$STEPS" --n-seeds "$SEEDS")
    if [ "$scenario" = "auto calibration" ]; then
        args+=(--auto --max-loops "$MAX_LOOPS" --wide-orders "$WIDE_ORDERS")
    else
        [ -n "$scenario" ] && args+=(--scenario "$scenario")
    fi
    [ -n "$SETTINGS" ] && args+=(--settings "$SETTINGS")
    [ "${#EXTRA[@]}" -gt 0 ] && args+=("${EXTRA[@]}")

    echo
    echo "================================================================"
    echo "  #$N  $label   $(date -Is)"
    echo "================================================================"
    if [ "$DRY" = "1" ]; then
        echo "  would run: $PY ${args[*]}"
        "$PY" "${args[@]}" --dry-run | sed 's/^/  | /'
        rc=${PIPESTATUS[0]}
        if [ "$rc" -eq 0 ]; then OK+=("#$N  $label  (dry run)")
        else BAD+=("#$N  $label  (dry run, exit $rc)"); fi
        RECAPS+=("Data/tests/test_nsr_range_out_#$N.txt")
        continue
    fi
    start=$SECONDS
    if "$PY" "${args[@]}"; then
        OK+=("#$N  $label  ($((SECONDS - start))s)")
    else
        BAD+=("#$N  $label  (exit $?, $((SECONDS - start))s)")
    fi
    RECAPS+=("Data/tests/test_nsr_range_out_#$N.txt")
done

echo
echo "================================================================"
echo "  summary"
echo "================================================================"
for line in "${OK[@]}";  do echo "  PASS  $line"; done
for line in "${BAD[@]}"; do echo "  FAIL  $line"; done
echo
echo "recaps:"
for f in "${RECAPS[@]}"; do
    [ -f "$f" ] && echo "  $f" || echo "  $f   (missing)"
done
echo
echo "finished    : $(date -Is)"
echo "${#OK[@]} ok, ${#BAD[@]} failed"

# The point of the run: every recommendation side by side.
[ "$DRY" = "1" ] && exit 0
for f in "${RECAPS[@]}"; do
    [ -f "$f" ] || continue
    echo
    echo "---------------------------------------------------------------- $f"
    cat "$f"
done

[ "${#BAD[@]}" -eq 0 ]
