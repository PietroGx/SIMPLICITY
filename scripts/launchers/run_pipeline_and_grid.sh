#!/usr/bin/env bash
# ============================================================================
# run_pipeline_and_grid.sh -- one command for a production run: the
# impact_long_shedders pipeline, then the clade-build grid over its output.
#
# Runs on the LOGIN node, from the repo root, and only checks and submits:
#
#     bash scripts/launchers/run_pipeline_and_grid.sh F --check-only
#     bash scripts/launchers/run_pipeline_and_grid.sh F            # check, ask, submit
#     bash scripts/launchers/run_pipeline_and_grid.sh F --seeds 2  # a short test
#     bash scripts/launchers/run_pipeline_and_grid.sh F --stamp S  # resume run S
#
# F is an experiment settings file in scripts/experiments_settings/ (--settings F
# works too), written by hand or by the SIMPLICITY-suite settings tool. The file
# is the run: population, scenarios, NSR ranges, targets, seeds, consensus,
# auto_calibration, Slurm resources. The flags below override single values for
# one run; the pipeline records what it ran with in the experiment's setup_data/.
# The experiment is named by its stamp, the minute this launcher started
# (GLOSSARY.md: stamp).
#
# Two sbatch calls, then it exits. Nothing computational runs here.
# job 1  the orchestrator job (GLOSSARY.md): scripts/launchers/orchestrator_job.sh
#        running stage 1, scripts/experiments_pipeline/run_impact_long_shedders_pipeline.py
#        --settings F --stamp S --runner slurm plus only the overrides typed
#        here. It submits each stage's array from the compute node and blocks
#        until done; the fits, health reports, plots and packing run in it.
#        slurm.orchestrator_cpus/_mem/_time in F (default 4, 8G, 3-00:00:00;
#        Curta allows 14 days). Its console (progress lines) goes to
#        Data/logs/pipeline/impact_long_shedders_orchestrator_#<stamp>.out,
#        everything to Data/logs/pipeline/impact_long_shedders_pipeline_#<stamp>.log.
# job 2  figures_data_processing/prepare.py --slurm --yes for THIS run's stamp and
#        experiment, in a 1-CPU job with --dependency=afterok:<job 1>: so only
#        if stage 1 exits 0. run_precompute.sh's checks, then the grid array,
#        tx, runs, explore, warm and (unless --no-compress) the pack job.
#        Console in Data/logs/pipeline/impact_long_shedders_prepare_#<stamp>.out.
#        It runs under scripts/launchers/stage2_check.sh, which submits
#        check_#<stamp> after every stage-2 job and the stage-1 pack job
#        (afterany): "===== stage 2 summary #<stamp>: PASS|FAIL =====" is
#        appended to the pipeline log, after stage 1's run summary. Then
#        finalize_#<stamp> (afterany on the check job, unless --no-compress)
#        completes the run export (GLOSSARY.md), Data_Export/<experiment>/:
#        calibration/ and experiment/ (stage 1's pack job), figures/ (stage 2's
#        pack job) plus records/, and MANIFEST.txt with every checksum.
#
# The run's Data/ is deleted at the end: its experiment directories and its
# figure store Data/figures/<name>_<stamp>/ (Data/logs/ stays), only if the
# run summary and the stage 2 summary are PASS and every archive of the export
# verified (scripts/run_export.py finalize); otherwise it is kept and the
# pipeline log's "===== export summary" says why. --keep-data keeps it anyway.
# Back from the export: bash scripts/restore_run.sh Data_Export/<experiment>.
#
# Resume: --stamp S naming a run that exists continues it (stage 1 gets
# --resume): completed simulations are kept, the rest re-run, every phase
# refused if it would now build other parameters. Refused while any job of
# #S is still queued, when the run is sealed, or when the typed overrides
# differ from what S recorded. scancel <job 1> stops the run: the job cancels
# the arrays it submitted, job 2 is dropped (never satisfied), and what
# completed stays for a resume.
#
# Every check runs before anything is submitted; one failure submits nothing.
# The screen shows a summary: passing checks as a count, a failing or warning
# check in full. The full checks table, the resolved settings, both stage
# commands and both sbatch lines go to this launcher's log,
# Data/logs/pipeline/<name>_pipeline_and_grid_#<stamp>_<time>.log, <name> the
# experiment name, test_smoke_impact_long_shedders under --smoke (--verbose
# prints them on screen too). --check-only writes no log.
#
# --no-compress packs nothing and so deletes nothing. --drop-slurm-logs has no
# effect since v2.6.33.
#
# No 'set -u': conda's activate.d hooks are not nounset-safe.
# ============================================================================
set -eo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"

PIPELINE="scripts/experiments_pipeline/run_impact_long_shedders_pipeline.py"
DEFAULT_STORE="$ROOT/Data/figures"

# empty = take it from the settings file
SETTINGS=""
STAMP=""
STAMP_TYPED=0
RESUME=0
SMOKE=0
BEGIN=""
SEEDS_ALL=""
CAL_SEEDS=""
EXP_SEEDS=""
CONSENSUS=""
SLURM_MEM=""
SLURM_MEM_CAL2=""
SLURM_TIME=""
SLURM_QOS=""
SLURM_QOS_SET=0
CAL_WORKERS=""
GRID_SEEDS=""
STORE="${STORE:-$DEFAULT_STORE}"
LIMIT=""
LOG=""
YES=0
CHECK_ONLY=0
VERBOSE=0
NO_COMPRESS=0
KEEP_DATA=0
DROP_SLURM_LOGS=0
AUTO=""
AUTO_SEEDS_ARG=""
TYPED=()      # the overrides as typed, for the screen
PASS1=()      # the typed overrides stage 1 takes as they are

usage() {
    sed -n '2,69p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
    cat <<'EOF2'
Usage: run_pipeline_and_grid.sh F [flags]       (or --settings F)

  --check-only          run every check, launch nothing
  --smoke               the smoke test: F shrunk (experiment_settings.smoke),
                        every name test_smoke_*, store Data/test_smoke_figures,
                        ~10-15 min (CHANGELOG 2.6.26)
  --yes, -y             skip the confirmation prompt
  --verbose             print the full checks table, resolved settings and
                        stage commands on screen too (always in the log)
  --begin TIME          start the orchestrator job no earlier than TIME
                        (sbatch --begin: 04:00, 2026-12-05T13:00, now+2hours)
  --stamp S             names the experiment [now, YYYYMMDD-HHMM]; a stamp
                        whose run exists is resumed (see above)
  --seeds N             a short test: calibration, experiment, range-finder
                        and grid-gate seeds all N (each flag below wins over it)

Single-value overrides (default: the settings file):
  --cal-seeds N         seeds per calibration grid point
  --exp-seeds N         seeds per production scenario
  --auto, --no-auto     auto / manual calibration   (auto_calibration.enabled)
  --auto-seeds N        seeds per NSR point in each range-finder loop, >= 2
  --consensus MODE      distribution | argmax, one mode
  --slurm-mem SPEC      per-task memory, cal_1 + experiment
  --slurm-mem-cal2 SPEC per-task memory, cal_2 only
  --slurm-time SPEC     per-task walltime       [file, else SIMPLICITY_SLURM_TIME]
  --slurm-qos QOS       --qos on every sbatch, both stages [file, else $SBATCH_QOS]

Launcher behaviour:
  --cal-workers N       SIMPLICITY_CALIBRATION_WORKERS, the per-seed fit's
                        processes in job 1, ~1.6 GB each [its CPUs, cap 4]
  --grid-seeds N        seeds run_precompute.sh's gate demands  [experiment seeds]
  --store PATH          figure store for the grid               [<repo>/Data/figures]
  --limit N             throttle the grid array                 [none]
  --log PATH            this launcher's log                     [Data/logs/pipeline/...]
  --no-compress         no run export (Data_Export/<experiment>/), so no deletion
  --keep-data           keep the run's Data/ after a verified run export
  --drop-slurm-logs     no effect since v2.6.33
EOF2
}

typed() { TYPED+=("$@"); }
while [ $# -gt 0 ]; do
    case "$1" in
        --settings)         SETTINGS="$2"; shift ;;
        --stamp)            STAMP="$2"; STAMP_TYPED=1; shift ;;
        --seeds)            SEEDS_ALL="$2"; typed "$1" "$2"; shift ;;
        --cal-seeds)        CAL_SEEDS="$2"; typed "$1" "$2"; shift ;;
        --exp-seeds)        EXP_SEEDS="$2"; typed "$1" "$2"; shift ;;
        --consensus)        CONSENSUS="$2"; typed "$1" "$2"; PASS1+=("$1" "$2"); shift ;;
        --slurm-mem)        SLURM_MEM="$2"; typed "$1" "$2"; PASS1+=("$1" "$2"); shift ;;
        --slurm-mem-cal2)   SLURM_MEM_CAL2="$2"; typed "$1" "$2"; PASS1+=("$1" "$2"); shift ;;
        --slurm-time)       SLURM_TIME="$2"; typed "$1" "$2"; PASS1+=("$1" "$2"); shift ;;
        --slurm-qos)        SLURM_QOS="$2"; SLURM_QOS_SET=1; typed "$1" "'$2'"; PASS1+=("$1" "$2"); shift ;;
        --cal-workers)      CAL_WORKERS="$2"; typed "$1" "$2"; shift ;;
        --grid-seeds)       GRID_SEEDS="$2"; typed "$1" "$2"; shift ;;
        --store)            STORE="$2"; typed "$1" "$2"; shift ;;
        --limit)            LIMIT="$2"; typed "$1" "$2"; shift ;;
        --log)              LOG="$2"; shift ;;
        --no-compress)      NO_COMPRESS=1; typed "$1" ;;
        --keep-data)        KEEP_DATA=1; typed "$1" ;;
        --drop-slurm-logs)  DROP_SLURM_LOGS=1; typed "$1" ;;
        --auto)             AUTO=1; typed "$1"; PASS1+=("$1") ;;
        --no-auto)          AUTO=0; typed "$1"; PASS1+=("$1") ;;
        --auto-seeds)       AUTO_SEEDS_ARG="$2"; typed "$1" "$2"; shift ;;
        --yes|-y)           YES=1 ;;
        --check-only)       CHECK_ONLY=1 ;;
        --smoke)            SMOKE=1; typed "$1" ;;
        --begin)            BEGIN="$2"; typed "$1" "$2"; shift ;;
        --verbose)          VERBOSE=1 ;;
        -h|--help)          usage; exit 0 ;;
        -*) echo "unknown argument: $1" >&2; exit 2 ;;
        *)  [ -z "$SETTINGS" ] || { echo "two settings files: $SETTINGS and $1" >&2; exit 2; }
            SETTINGS="$1" ;;
    esac
    shift
done
[ -n "$SETTINGS" ] || { usage >&2; echo >&2; echo "error: name a settings file" >&2; exit 2; }
int_ge() {   # flag value floor
    { [[ "$2" =~ ^[0-9]+$ ]] && [ "$((10#$2))" -ge "$3" ]; } \
        || { echo "$1: an integer >= $3, got '$2'" >&2; exit 2; }
}
# the auto-seeds floor is the pipeline's AUTO_MIN_SEEDS (experiment_settings.py)
[ -z "$SEEDS_ALL" ]      || { int_ge --seeds "$SEEDS_ALL" 1; SEEDS_ALL=$((10#$SEEDS_ALL)); }
[ -z "$AUTO_SEEDS_ARG" ] || { int_ge --auto-seeds "$AUTO_SEEDS_ARG" 2; AUTO_SEEDS_ARG=$((10#$AUTO_SEEDS_ARG)); }
if [[ "$SLURM_QOS" =~ [[:space:]] ]]; then
    echo "--slurm-qos: a QOS name without whitespace, got '$SLURM_QOS'" >&2; exit 2
fi
# --seeds fills every seed count no single flag set
CAL_SEEDS="${CAL_SEEDS:-$SEEDS_ALL}"; CAL_OVR="$CAL_SEEDS"
EXP_SEEDS="${EXP_SEEDS:-$SEEDS_ALL}"; EXP_OVR="$EXP_SEEDS"

# The settings file, through the pipeline's own loader: a file it would
# refuse is refused here, before anything else runs.
SETTINGS_ORIG="$SETTINGS"
SMOKE_ENV=(); JPFX=""
if [ "$SMOKE" -eq 1 ]; then
    export SIMPLICITY_SMOKE=1
    SMOKE_ENV=(env SIMPLICITY_SMOKE=1); JPFX="test_smoke_"
    [ "$STORE" != "$DEFAULT_STORE" ] || STORE="$ROOT/Data/test_smoke_figures"
fi
RESOLVED=$(python - "$SETTINGS" "$STAMP" "$SMOKE" <<'PY'
import os, sys
sys.path.insert(0, "scripts/experiments_pipeline")
import experiment_settings as es
import impact_long_shedders_config as cfg
s = es.load(sys.argv[1])
stamp = cfg.check_stamp(sys.argv[2]) if sys.argv[2] else cfg.new_stamp()
path = sys.argv[1]
if sys.argv[3] == "1":
    s = es.smoke(s)
    path = os.path.join("Data", "logs", "pipeline", f"{cfg.SMOKE_PREFIX}settings_"
                        f"{os.path.splitext(os.path.basename(sys.argv[1]))[0]}_#{stamp}.json")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    es.write(s, path)
blank = lambda v: "" if v is None else v
for v in (os.path.relpath(os.path.abspath(path)), stamp,
          s["seeds"]["cal"], s["seeds"]["exp"], s["consensus"],
          s["slurm"]["mem"], blank(s["slurm"]["mem_cal2"]), blank(s["slurm"]["time"]),
          blank(s["slurm"]["qos"]),
          int(s["auto_calibration"]["enabled"]), s["auto_calibration"]["max_loops"],
          s["auto_calibration"]["steps"], s["auto_calibration"]["seeds"],
          len(es.cal1_groups(s["scenarios"])),
          *(s["slurm"][k] for k in es.ORCHESTRATOR_KEYS), int(s["keep_calibration_data"])):
    print(v)
PY
) || { echo "error: the settings file or --stamp was refused (above). Nothing launched." >&2; exit 2; }
mapfile -t S <<<"$RESOLVED"
SETTINGS="${S[0]}"
STAMP="${S[1]}"
CAL_SEEDS="${CAL_SEEDS:-${S[2]}}"
EXP_SEEDS="${EXP_SEEDS:-${S[3]}}"
CONSENSUS="${CONSENSUS:-${S[4]}}"
SLURM_MEM="${SLURM_MEM:-${S[5]}}"
SLURM_MEM_CAL2="${SLURM_MEM_CAL2:-${S[6]}}"
SLURM_TIME="${SLURM_TIME:-${S[7]}}"
[ "$SLURM_QOS_SET" -eq 1 ] || SLURM_QOS="${S[8]:-${SBATCH_QOS:-}}"
AUTO="${AUTO:-${S[9]}}"
AUTO_LOOPS="${S[10]}"; AUTO_STEPS="${S[11]}"; N_GROUPS="${S[13]}"
ORCH_CPUS="${S[14]}"; ORCH_MEM="${S[15]}"; ORCH_TIME="${S[16]}"
KEEP_CAL="${S[17]}"
CAL_DATA="deleted after each phase"; [ "$KEEP_CAL" = "1" ] && CAL_DATA="kept (keep_calibration_data)"
QOS=(); [ -z "$SLURM_QOS" ] || QOS=(--qos="$SLURM_QOS")
if [ -z "$AUTO_SEEDS_ARG" ] && [ -n "$SEEDS_ALL" ] && [ "$AUTO" = "1" ]; then
    [ "$SEEDS_ALL" -ge 2 ] || { echo "--seeds $SEEDS_ALL: the range finder needs >= 2 (auto calibration is on); pass --seeds 2 or --no-auto" >&2; exit 2; }
    AUTO_SEEDS_ARG="$SEEDS_ALL"
fi
AUTO_SEEDS="${AUTO_SEEDS_ARG:-${S[12]}}"
# every python below, and both stages, read the config through this file
export SIMPLICITY_EXPERIMENT_SETTINGS="$ROOT/$SETTINGS"

GRID_SEEDS="${GRID_SEEDS:-$EXP_SEEDS}"
LOG_TIME="$(date +%Y%m%d_%H%M%S)"

log_line() { printf '[%s] %s\n' "$(date -Is)" "$*"; }

# Checks: every line goes to DETAIL (the log); a failing or warning one is
# also printed now, a passing one only counted.
DETAIL=""
fail=0; npass=0; nwarn=0
row()  { printf -v r "  %-54s %s" "$1" "$2"; DETAIL+="$r"$'\n'; }
note() { row "$1" "$2"; npass=$((npass + 1)); }
loud() { row "$1" "$2"; printf "  %-22s %s\n" "$1" "$2"; }
bad()  { loud "$1" "$2"; fail=1; }
warn() { loud "$1" "$2"; nwarn=$((nwarn + 1)); }
more() { DETAIL+="$1"$'\n'; echo "$1"; }

# --- the session: not needed for the run, which is a Slurm job -----------
if [ -n "${TMUX:-}" ]; then
    note "tmux" "$(tmux display-message -p '#S' 2>/dev/null || echo yes) (not needed: the run is a job)"
else
    note "tmux" "not in tmux (not needed: the run is a job)"
fi

# --- the env and the tools ----------------------------------------------
if [ "${CONDA_DEFAULT_ENV:-}" = "simplicity" ]; then
    note "conda env" "simplicity"
else
    bad "conda env" "'${CONDA_DEFAULT_ENV:-none}', not simplicity"
    more "      conda activate simplicity   (the system python has no numpy)"
fi
PY="$(command -v python || true)"
if [ -n "$PY" ]; then note "python" "$PY"; else bad "python" "not on PATH"; fi
SBATCH="$(command -v sbatch || true)"
if [ -n "$SBATCH" ]; then note "sbatch" "$SBATCH"; else bad "sbatch" "not on PATH -- this is not a login node"; fi

# --- the tree that will produce the output ------------------------------
# Tracked modifications are refused: an overnight run whose code is not in the
# repo cannot be attributed afterwards. Untracked files are counted, not
# refused -- they are not on any read path here, and the files whose content
# keys a saved record are checked for tracking separately below.
HEAD_SHA="$(git rev-parse --short HEAD)"
MODIFIED=$(git status --porcelain --untracked-files=no | wc -l)
TREE="clean"
if [ "$MODIFIED" -eq 0 ]; then
    note "tracked files" "clean at $HEAD_SHA"
else
    TREE="$MODIFIED modified"
    bad "tracked files" "$MODIFIED MODIFIED -- the run would not be attributable"
    while read -r l; do more "      $l"; done < <(git status --short --untracked-files=no)
fi
UNTRACKED=$(git status --porcelain --untracked-files=normal | grep -c '^??' || true)
note "untracked files" "$UNTRACKED (not part of the run's provenance)"

if UPSTREAM="$(git rev-parse --abbrev-ref '@{u}' 2>/dev/null)"; then
    if [ "$(git rev-parse HEAD)" = "$(git rev-parse '@{u}')" ]; then
        note "HEAD == pushed commit" "$UPSTREAM at $HEAD_SHA"
        TREE+=", pushed"
    else
        TREE+=", NOT pushed"
        bad "HEAD vs pushed commit" \
            "$HEAD_SHA != $(git rev-parse --short '@{u}') ($UPSTREAM)"
        more "      (the comparison is against the last fetch; git pull first)"
    fi
else
    TREE+=", no upstream"
    bad "HEAD vs pushed commit" "this branch has no upstream"
fi

# --- the record kinds' closures and the ledger, as run_precompute.sh checks them ----
if VCHECK=$(python -I figures_data_processing/versions.py check 2>&1); then
    note "record kinds (versions.py check)" "$(printf '%s\n' "$VCHECK" | tail -1 | sed 's/^\[versions\] //')"
else
    bad "record kinds (versions.py check)" "UNLEDGERED -- records would key as dev-<digest>"
    while read -r l; do more "      $l"; done <<<"$VCHECK"
fi
CLOSURE=()
if FILES=$(python -I figures_data_processing/versions.py files); then mapfile -t CLOSURE <<<"$FILES"; fi
CLOSURE+=(figures_data_processing/versions.json)
MISSING_CLOSURE=()
for f in "${CLOSURE[@]}"; do
    git ls-files --error-unmatch "$f" >/dev/null 2>&1 || MISSING_CLOSURE+=("$f")
done
DIRTY=$(git status --porcelain -- "${CLOSURE[@]}" | wc -l)
if [ "${#CLOSURE[@]}" -lt 2 ]; then
    bad "files in the record kinds' closures" "versions.py files printed nothing"
elif [ "${#MISSING_CLOSURE[@]}" -gt 0 ]; then
    bad "files in the record kinds' closures" "${#MISSING_CLOSURE[@]} NOT IN THE REPO"
    for f in "${MISSING_CLOSURE[@]}"; do more "      untracked: $f"; done
elif [ "$DIRTY" -ne 0 ]; then
    bad "files in the record kinds' closures" "$DIRTY MODIFIED -- not reproducible from the repo"
    while read -r l; do more "      $l"; done < <(git status --short -- "${CLOSURE[@]}")
else
    note "files in the record kinds' closures" "${#CLOSURE[@]}, tracked and clean at $HEAD_SHA"
fi

HASH=$(python - <<'PY' || true
import sys
sys.path.insert(0, "figures_data_processing")
import compute
print(compute.code_hash())
PY
)
if [ -n "$HASH" ]; then note "build hash" "$HASH"; else bad "build hash" "compute.code_hash() printed nothing"; fi

# --- is the stamp free? --------------------------------------------------
# The names come from the config's own helpers (run_exp_name/EXP_NAME), not
# from a second spelling here: the pipeline writes exactly these.
IDENT=$(python - "$STAMP" "$CONSENSUS" <<'PY'
import os, sys
sys.path.insert(0, "scripts/experiments_pipeline")
import simplicity.dir_manager as dm
import impact_long_shedders_config as cfg
num, mode = sys.argv[1], sys.argv[2]
writes = list(dict.fromkeys([f"{cfg.EXP_NAME}_#{num}",
                             cfg.run_exp_name(num, mode)]))
taken = [n for n in writes
         if os.path.exists(os.path.join(dm.get_data_dir(), n))]
print("ident", cfg.EXP_NAME, cfg.exp_name(mode), len(cfg.SCENARIOS))
print("writes", " ".join(writes))
print("taken", " ".join(taken))
raise SystemExit(1 if taken else 0)
PY
) || ident_fail=1
read -r RUN_NAME GRID_EXP_NAME N_SCEN \
    <<<"$(printf '%s\n' "$IDENT" | sed -n 's/^ident //p')"
NAME="${RUN_NAME:-${JPFX}impact_long_shedders}"
[ "$CHECK_ONLY" -eq 1 ] || LOG="${LOG:-Data/logs/pipeline/${NAME}_pipeline_and_grid_#${STAMP}_${LOG_TIME}.log}"
WRITES=$(printf '%s\n' "$IDENT" | sed -n 's/^writes //p')
TAKEN=$(printf '%s\n' "$IDENT" | sed -n 's/^taken //p')
if [ -z "$RUN_NAME" ]; then
    bad "stamp $STAMP free" "could not resolve the names to write"
    while read -r l; do more "      $l"; done <<<"$IDENT"
elif { [ -n "${ident_fail:-}" ] || [ -n "$TAKEN" ]; } && [ "$STAMP_TYPED" -eq 1 ]; then
    RESUME=1
    warn "RESUME #$STAMP" "exists ($TAKEN): completed simulations kept, the rest re-run"
elif [ -n "${ident_fail:-}" ] || [ -n "$TAKEN" ]; then
    bad "stamp $STAMP free" "TAKEN: $TAKEN"
    more "      Launched twice this minute? Wait a minute, or pass --stamp."
else
    note "stamp $STAMP free" "will write: $WRITES"
fi

# --- the settings file ---------------------------------------------------
# Not clean is a warning, not a refusal: the pipeline records the file it ran
# with in the run's setup_data/, which is what attributes the run.
SETTINGS_STATE="clean"
if ! git ls-files --error-unmatch "$SETTINGS_ORIG" >/dev/null 2>&1; then
    SETTINGS_STATE="untracked"
    warn "settings file" "$SETTINGS_ORIG untracked (recorded in the run's setup_data/)"
elif [ -n "$(git status --porcelain -- "$SETTINGS_ORIG")" ]; then
    SETTINGS_STATE="modified"
    warn "settings file" "$SETTINGS_ORIG modified (recorded in the run's setup_data/)"
else
    note "settings file" "$SETTINGS_ORIG (tracked, clean)"
fi
if [ "$SMOKE" -eq 1 ]; then
    note "smoke settings" "$SETTINGS (shrunk from $SETTINGS_ORIG)"
fi

# --- the grid that follows ----------------------------------------------
WANT=$(python -I figures_data_processing/sweep.py --list | wc -l)
if [ "$WANT" -gt 0 ]; then note "grid size" "$WANT builds"; else bad "grid size" "sweep.py --list printed nothing"; fi

# --- the plan: only what the file does not already say --------------------
STAGE1=(python "$PIPELINE" --settings "$SETTINGS" --stamp "$STAMP" --runner slurm)
[ -z "$CAL_OVR" ] || STAGE1+=(--cal-seeds "$CAL_OVR")
[ -z "$EXP_OVR" ] || STAGE1+=(--exp-seeds "$EXP_OVR")
[ -z "$AUTO_SEEDS_ARG" ] || STAGE1+=(--auto-seeds "$AUTO_SEEDS_ARG")
STAGE1+=("${PASS1[@]}")
[ "$NO_COMPRESS" -eq 1 ] || STAGE1+=(--pack-results)
[ "$RESUME" -eq 0 ] || STAGE1+=(--resume)

# --- a resume: nothing of #S still queued, not sealed, same settings ------
if [ "$RESUME" -eq 1 ]; then
    if ! command -v squeue >/dev/null 2>&1; then
        bad "queue of #$STAMP" "squeue not on PATH: cannot tell whether #$STAMP still runs"
    elif ! QUEUED=$(squeue -u "$USER" -h -o '%A %j' 2>/dev/null); then
        bad "queue of #$STAMP" "squeue failed: cannot tell whether #$STAMP still runs"
    else
        QUEUED=$(printf '%s\n' "$QUEUED" | awk -v s="#$STAMP" 'index($2, s)')
        if [ -n "$QUEUED" ]; then
            bad "queue of #$STAMP" "$(printf '%s\n' "$QUEUED" | wc -l) job(s) of this run still queued"
            while read -r l; do more "      $l"; done <<<"$QUEUED"
            more "      Wait for them, or: scancel $(printf '%s\n' "$QUEUED" | awk '{printf "%s ", $1}')"
        else
            note "queue of #$STAMP" "no job of this run queued"
        fi
    fi
    RES=$(python - "${STAGE1[@]:2}" 2>&1 <<'PY'
import sys
sys.path.insert(0, "scripts/experiments_pipeline")
import simplicity.dir_manager as dm
import run_impact_long_shedders_pipeline as p
a = p.parse_args(sys.argv[1:])
mode = a.consensus[0]
for name in dict.fromkeys([f"{p.EXP_NAME}_#{a.stamp}", p.run_exp_name(a.stamp, mode)]):
    try:
        dm.assert_experiment_writable(name)
    except RuntimeError:
        print(f"sealed {name} is complete and sealed: nothing to resume")
        raise SystemExit(1)
diff = p.settings_conflict(p.effective_settings(a, mode), a.stamp, mode)
if diff:
    print(f"settings differ from {p.recorded_settings_path(a.stamp, mode)} in: {', '.join(diff)}"
          " (type the first launch's overrides, or pass that file as F)")
    raise SystemExit(1)
print(f"ok {p.recorded_settings_path(a.stamp, mode)}")
PY
) && rc=0 || rc=$?
    LAST="${RES##*$'\n'}"
    if [ "$rc" -eq 0 ]; then note "resume settings" "match ${LAST#ok }"; else bad "resume" "$LAST"; fi
fi

# --- the two jobs: stage 1 in the orchestrator job, stage 2 after it -------
ORCH_OUT="$ROOT/Data/logs/pipeline/${NAME}_orchestrator_#$STAMP.out"
PREP_OUT="$ROOT/Data/logs/pipeline/${NAME}_prepare_#$STAMP.out"
JOB=(--chdir="$ROOT" --export="ALL,SIMPLICITY_ROOT=$ROOT" --open-mode=append)
SB1=(sbatch --parsable "${QOS[@]}" --job-name="${JPFX}orchestrator_#$STAMP"
     --cpus-per-task="$ORCH_CPUS" --mem="$ORCH_MEM" --time="$ORCH_TIME"
     --output="$ORCH_OUT" "${JOB[@]}" ${BEGIN:+--begin="$BEGIN"}
     scripts/launchers/orchestrator_job.sh --cancel-stamp "$STAMP" --)
SB2=(sbatch --parsable "${QOS[@]}" --job-name="${JPFX}prepare_#$STAMP"
     --dependency=afterok:JOB1 --kill-on-invalid-dep=yes
     --cpus-per-task=1 --mem="$ORCH_MEM" --time=04:00:00
     --output="$PREP_OUT" "${JOB[@]}"
     scripts/launchers/orchestrator_job.sh --)

STAGE2=(python -I figures_data_processing/prepare.py --slurm --yes --stamp "$STAMP"
        --exp-name "$GRID_EXP_NAME" --seeds "$GRID_SEEDS")
[ "$STORE" = "$DEFAULT_STORE" ] || STAGE2+=(--store "$STORE")
[ "$SLURM_QOS_SET" -eq 0 ] || STAGE2+=(--slurm-qos "$SLURM_QOS")
[ "$NO_COMPRESS" -eq 1 ] || STAGE2+=(--pack)
EXTRA2=()
[ "$SMOKE" -eq 0 ] || EXTRA2+=(--warm-shards 4)
[ -z "$LIMIT" ] || EXTRA2+=(--limit "$LIMIT")
[ "${#EXTRA2[@]}" -eq 0 ] || STAGE2+=(-- "${EXTRA2[@]}")
PIPE_LOG="Data/logs/pipeline/${NAME}_pipeline_#$STAMP.log"
# what job 2 runs: prepare.py, then the check job and the finalize job
FIN=()
[ "$NO_COMPRESS" -eq 1 ] || FIN=(--finalize --consensus "$CONSENSUS" --store "$STORE")
[ "$NO_COMPRESS" -eq 1 ] || [ "$KEEP_DATA" -eq 0 ] || FIN+=(--keep-data)
JOB2=(env SIMPLICITY_SLURM_QOS="$SLURM_QOS" "${SMOKE_ENV[@]:1}"
      bash scripts/launchers/stage2_check.sh "$STAMP" "$ROOT/$PIPE_LOG" "${FIN[@]}" -- "${STAGE2[@]}")

# --- what was resolved: the log, and the screen with --verbose -----------
DETAIL+=$'\n'"  resolved settings"$'\n'
row "settings" "$SETTINGS"
row "experiment" "${RUN_NAME:-?}_#$STAMP  (consensus: $CONSENSUS)"
row "calibration seeds" "$CAL_SEEDS per calibration grid point"
row "experiment seeds" "$EXP_SEEDS per scenario, ${N_SCEN:-?} scenarios"
row "slurm mem (cal_1 + experiment)" "$SLURM_MEM  (edge_case peaks ~1.57 GB)"
row "slurm mem cal_2" "${SLURM_MEM_CAL2:-as cal_1}  (floor ~1.05 GB at N=10000; slurm.mem_cal2)"
row "slurm time" "${SLURM_TIME:-pipeline default (SIMPLICITY_SLURM_TIME)}"
row "slurm qos (every sbatch)" "${SLURM_QOS:-none (no --qos passed)}"
row "orchestrator job" "$ORCH_CPUS CPUs, $ORCH_MEM, $ORCH_TIME  (slurm.orchestrator_*)"
row "fit workers (in the job)" "${CAL_WORKERS:-its CPUs, cap 4}  (~1.6 GB each, edge_case seeds)"
row "resume" "$([ "$RESUME" -eq 1 ] && echo "YES: #$STAMP exists, stage 1 --resume" || echo no)"
if [ "$AUTO" = "1" ]; then
    row "calibration" "auto: up to $AUTO_LOOPS range-finder loops per group, $AUTO_STEPS NSR points x $AUTO_SEEDS seeds each"
    row "" "$N_GROUPS cal_1 groups + cal_2: at most $(( (N_GROUPS + 1) * AUTO_LOOPS * AUTO_STEPS * AUTO_SEEDS )) loop simulations, before the sweeps"
else
    row "calibration" "manual: the settings file's NSR ranges (cal_1.nsr_long, nsr_long_groups, cal_2.nsr_std)"
fi
row "calibration data" "$CAL_DATA  (simulation output; the fits, table and records stay)"
row "grid experiment" "${GRID_EXP_NAME:-?} #$STAMP, gate at $GRID_SEEDS seeds"
row "grid store" "$STORE${LIMIT:+  (array throttled to $LIMIT)}"
row "run export" "$([ "$NO_COMPRESS" -eq 1 ] && echo 'SKIPPED (--no-compress)' || echo "Data_Export/${GRID_EXP_NAME:-?}_#$STAMP/")"
row "Data/ after the export" "$([ "$NO_COMPRESS" -eq 1 ] || [ "$KEEP_DATA" -eq 1 ] && echo 'kept' || echo 'deleted if both summaries PASS and the export verified')"
row "overrides" "${TYPED[*]:-none}"
DETAIL+=$'\n'"  plan"$'\n'
DETAIL+="    stage 1  PYTHONUNBUFFERED=1 ${STAGE1[*]}"$'\n'
DETAIL+="    stage 2  SIMPLICITY_SLURM_QOS=$SLURM_QOS ${STAGE2[*]}   (only if stage 1 exits 0)"$'\n'
DETAIL+="    job 1    ${SB1[*]} ${SMOKE_ENV[*]} ${STAGE1[*]}"$'\n'
DETAIL+="    job 2    ${SB2[*]} ${JOB2[*]}"$'\n'

# --- the screen ------------------------------------------------------------
SCREEN="$(
    [ "$VERBOSE" -eq 0 ] || printf '%s\n' "$DETAIL"
    printf '%-10s %s\n' "${RUN_NAME:-?} #$STAMP" "  $(basename "$SETTINGS_ORIG") ($TREE)"
    [ "$SMOKE" -eq 0 ] || printf '%-10s %s\n' SMOKE "shrunk copy ${SETTINGS#Data/logs/pipeline/}, figure store ${STORE#$ROOT/}"
    printf '%-10s %s\n' run "${N_SCEN:-?} scenarios x $EXP_SEEDS seeds, consensus $CONSENSUS"
    if [ "$AUTO" = "1" ]; then
        printf '%-10s %s\n' calib "$N_GROUPS cal_1 groups + cal_2 x $CAL_SEEDS seeds; auto (<=$AUTO_LOOPS loops of $AUTO_STEPS NSR points x $AUTO_SEEDS seeds)"
    else
        printf '%-10s %s\n' calib "$N_GROUPS cal_1 groups + cal_2 x $CAL_SEEDS seeds; manual (the file's NSR ranges)"
    fi
    printf '%-10s %s\n' "" "calibration data $CAL_DATA"
    printf '%-10s %s\n' slurm "$SLURM_MEM${SLURM_MEM_CAL2:+ (cal_2 $SLURM_MEM_CAL2)}${SLURM_TIME:+, time $SLURM_TIME}, qos ${SLURM_QOS:-none}"
    printf '%-10s %s\n' figures "$WANT builds, gate $GRID_SEEDS seeds, $([ "$NO_COMPRESS" -eq 1 ] && echo 'NO pack, Data/ kept' || { echo -n "pack after, Data/ "; [ "$KEEP_DATA" -eq 1 ] && echo 'kept (--keep-data)' || echo 'deleted once verified'; })"
    printf '%-10s %s\n' jobs "orchestrator $ORCH_CPUS CPUs, $ORCH_MEM, $ORCH_TIME${BEGIN:+, begins $BEGIN}; prepare after it (afterok), then ${JPFX}check_#$STAMP"
    [ "$RESUME" -eq 0 ] || printf '%-10s %s\n' RESUME "#$STAMP: completed simulations kept, the rest re-run"
    [ "${#TYPED[@]}" -eq 0 ] || printf '%-10s %s\n' overrides "${TYPED[*]}"
    printf '%-10s %s\n' checks "$npass passed$([ "$nwarn" -eq 0 ] || echo ", $nwarn warning(s) above")$([ "$fail" -eq 0 ] || echo ', FAILED above: nothing will launch')"
    if [ "$CHECK_ONLY" -eq 1 ]; then
        printf '%-10s %s\n' log "none (--check-only)"
    else
        printf '%-10s %s\n' log "$LOG"
        printf '%-10s %s\n' "" "progress: ${ORCH_OUT#$ROOT/}"
        printf '%-10s %s\n' "" "stage 1 detail: $PIPE_LOG"
    fi
)"
echo
echo "$SCREEN"

if [ "$CHECK_ONLY" -eq 0 ]; then
    mkdir -p "$(dirname "$LOG")"
    { echo "  checks"; printf '%s\n' "$DETAIL"; echo "$SCREEN"; } >> "$LOG"
fi
[ "$fail" -eq 0 ] || exit 1
[ "$CHECK_ONLY" -eq 0 ] || exit 0

if [ "$YES" -ne 1 ]; then
    read -r -p "Submit? [y/N] " reply
    echo "Submit? [y/N] $reply" >> "$LOG"
    case "$reply" in
        y|Y|yes|YES) ;;
        *) echo "Nothing launched." | tee -a "$LOG"; exit 0 ;;
    esac
fi

# from here on everything goes to the screen and the log
exec > >(tee -a "$LOG") 2>&1
[ -z "$CAL_WORKERS" ] || export SIMPLICITY_CALIBRATION_WORKERS="$CAL_WORKERS"
mkdir -p "$(dirname "$ORCH_OUT")"

echo
log_line "job 1 (orchestrator, stage 1): ${SB1[*]} ${SMOKE_ENV[*]} ${STAGE1[*]}"
if ! OUT1=$("${SB1[@]}" "${SMOKE_ENV[@]}" "${STAGE1[@]}"); then
    log_line "sbatch refused the orchestrator job. Nothing submitted."
    exit 1
fi
J1="${OUT1%%;*}"
SB2=("${SB2[@]/afterok:JOB1/afterok:$J1}")
log_line "job 1 = $J1"
log_line "job 2 (prepare, stage 2): ${SB2[*]} ${JOB2[*]}"
if ! OUT2=$("${SB2[@]}" "${JOB2[@]}"); then
    log_line "sbatch refused the prepare job. Stage 1 runs anyway (job $J1); submit stage 2"
    log_line "after it, or scancel $J1."
    exit 1
fi
J2="${OUT2%%;*}"
log_line "job 2 = $J2"

echo
echo "  orchestrator job $J1   stage 1${BEGIN:+, held until $BEGIN}$([ "$RESUME" -eq 0 ] || echo ", resuming #$STAMP")"
echo "  prepare job      $J2   stage 2, starts only if $J1 succeeds"
echo "  progress:  tail -f ${ORCH_OUT#$ROOT/}"
echo "  full log:  tail -f $PIPE_LOG"
echo "  queue:     squeue -u $USER"
echo "  stop:      scancel $J1   (cancels its arrays, drops $J2; resume: --stamp $STAMP)"
echo "  verdict:   sed -n '/===== run summary/,\$p' $PIPE_LOG"
echo "             (stage 1's PASS/FAIL, then stage 2's from ${JPFX}check_#$STAMP)"
echo "  launcher log: $LOG"
